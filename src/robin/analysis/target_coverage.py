"""Serial interval-based coverage for ordinary coordinate-sorted BAMs.

The Target workflow uses the default samtools coverage and bedcov metrics,
plus primary alignment counts. Unsupported inputs are handled by the legacy
samtools path in target_analysis.
"""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict
from functools import lru_cache
from heapq import heappop, heappush
from io import StringIO
from itertools import accumulate
from pathlib import Path

import pandas as pd
import pysam


_COVERAGE_EXCLUDE = 0x704  # unmapped, secondary, QC-failed, duplicate
_NON_PRIMARY = 0x900      # secondary, supplementary
_MAX_COVERAGE_DEPTH = 1_000_000  # samtools coverage default
_MAX_PENDING_BLOCKS = 100_000
_TARGET_KEYS = ["chrom", "startpos", "endpos", "name"]
_GENOME_KEYS = ["#rname", "startpos", "endpos"]
_GENOME_VALUES = ["numreads", "covbases", "meandepth"]


class UnsupportedCoverageInput(ValueError):
    """The samtools implementation is required for this input."""


def _parse_bed(path: str) -> tuple[tuple[str, int, int, str], ...]:
    rows = []
    with open(path, encoding="utf-8") as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split("\t")
            if (
                len(parts) != 4
                or any(not part or part.strip() != part for part in parts)
                or '"' in line
            ):
                raise UnsupportedCoverageInput("BED requires legacy parsing")
            chrom, start, end, name = parts
            start, end = int(start), int(end)
            if start < 0 or end <= start or any(c.isspace() for c in chrom):
                raise UnsupportedCoverageInput("Invalid or empty BED interval")
            rows.append((chrom, start, end, name))
    if not rows:
        raise UnsupportedCoverageInput("Empty BED")
    return tuple(rows)


@lru_cache(maxsize=4)
def _cached_bed(path: str, mtime_ns: int, size: int, inode: int):
    return _parse_bed(path)


def _bed_rows(bedfile: str):
    path = Path(bedfile).resolve()
    stat = path.stat()
    # Do not retain large custom panels in the process cache.
    if stat.st_size > 2_000_000:
        return _parse_bed(str(path))
    return _cached_bed(str(path), stat.st_mtime_ns, stat.st_size, stat.st_ino)


class _TargetEndpoints:
    """Difference arrays for independent BED rows, including overlaps/duplicates."""

    def __init__(self, intervals: list[tuple[int, int, int]]):
        self.start_order = sorted((start, index) for start, _, index in intervals)
        self.end_order = sorted((end, index) for _, end, index in intervals)
        self.starts = [start for start, _ in self.start_order]
        self.ends = [end for end, _ in self.end_order]
        self.boundaries = sorted(set(self.starts) | set(self.ends))
        self.start_counts = [0] * (len(self.starts) + 1)
        self.end_counts = [0] * (len(self.ends) + 1)
        self.slopes = [0] * (len(self.boundaries) + 1)
        self.intercepts = [0] * (len(self.boundaries) + 1)

    def add_count(self, start: int, end: int) -> None:
        # An overlap is a read starting before the target ends, minus reads
        # ending before or at the target start.
        self.end_counts[bisect_right(self.ends, start)] += 1
        self.start_counts[bisect_left(self.starts, end)] += 1

    def add_coverage(self, start: int, end: int) -> None:
        # Integral of a read's reference span at target boundary x:
        # max(0, x - start) - max(0, x - end).
        first = bisect_right(self.boundaries, start)
        last = bisect_right(self.boundaries, end)
        self.slopes[first] += 1
        self.intercepts[first] -= start
        self.slopes[last] -= 1
        self.intercepts[last] += end

    def finish(self, rows, counts: list[int], bases: list[int]) -> None:
        for (_, index), count in zip(self.end_order, accumulate(self.end_counts)):
            counts[index] += count
        for (_, index), count in zip(self.start_order, accumulate(self.start_counts)):
            counts[index] -= count
        integrals = {
            boundary: slope * boundary + intercept
            for boundary, slope, intercept in zip(
                self.boundaries, accumulate(self.slopes), accumulate(self.intercepts)
            )
        }
        for _, index in self.start_order:
            _, start, end, _ = rows[index]
            bases[index] = integrals[end] - integrals[start]


class _GenomeBreadth:
    """Union of aligned blocks, with a bounded heap for blocks after read start."""

    def __init__(self):
        self.pending: list[tuple[int, int]] = []
        self.left = self.right = self.covered = self.depth_sum = 0

    def _absorb(self, start: int, end: int) -> None:
        if start <= self.right:
            self.right = max(self.right, end)
        else:
            self.covered += self.right - self.left
            self.left, self.right = start, end

    def add(self, read, start: int) -> None:
        while self.pending and self.pending[0][0] <= start:
            self._absorb(*heappop(self.pending))
        blocks = read.get_blocks()
        if len(blocks) + len(self.pending) > _MAX_PENDING_BLOCKS:
            raise UnsupportedCoverageInput("Too many pending CIGAR blocks")
        for block_start, block_end in blocks:
            self.depth_sum += block_end - block_start
            if block_start <= start:
                self._absorb(block_start, block_end)
            else:
                heappush(self.pending, (block_start, block_end))

    def finish(self) -> tuple[int, int]:
        while self.pending:
            self._absorb(*heappop(self.pending))
        return self.covered + self.right - self.left, self.depth_sum


def scan_target_coverage(bamfile: str, bedfile: str):
    """Calculate the three existing Target metrics in a single BAM scan.

    Memory grows with panel size, reference count and a capped number of
    pending CIGAR blocks. The caller retains the original fallback path.
    """
    rows = _bed_rows(bedfile)
    intervals_by_chrom = defaultdict(list)
    for index, (chrom, start, end, _) in enumerate(rows):
        intervals_by_chrom[chrom].append((start, end, index))
    counts = [0] * len(rows)
    bases = [0] * len(rows)
    path = Path(bamfile)
    index_paths = (
        Path(f"{path}.bai"), path.with_suffix(".bai"),
        Path(f"{path}.csi"), path.with_suffix(".csi"),
    )
    index_timestamps = [index.stat().st_mtime_ns for index in index_paths if index.is_file()]
    if not index_timestamps or min(index_timestamps) < path.stat().st_mtime_ns:
        raise UnsupportedCoverageInput("Missing or potentially stale BAM index")

    with pysam.AlignmentFile(bamfile, "rb", threads=1) as bam:
        if not bam.is_bam or not bam.has_index() or not bam.check_index():
            raise UnsupportedCoverageInput("Indexed BAM required")
        references, lengths = bam.references, bam.lengths
        if not references or any(length <= 0 for length in lengths):
            raise UnsupportedCoverageInput("Missing reference lengths")
        targets = {}
        for chrom, intervals in intervals_by_chrom.items():
            tid = bam.get_tid(chrom)
            if tid < 0:
                raise UnsupportedCoverageInput("BED contig not in BAM header")
            targets[tid] = _TargetEndpoints(intervals)

        nref = len(references)
        numreads = [0] * nref
        breadth = [0] * nref
        depth_sums = [0] * nref
        pileup = [False] * nref
        indexed_mapped = [0] * nref
        indexed_unmapped = [0] * nref
        unplaced_count = 0
        tid = previous_start = -1
        unplaced = False
        genome = _GenomeBreadth()

        # Do not skip corrupt records here. A failed scan must take the existing
        # samtools/corrupt-record fallback, whose semantics differ deliberately.
        for read in bam.fetch(until_eof=True):
            flag = read.flag
            ref_id, start = read.reference_id, read.reference_start
            if ref_id < 0:
                if not flag & 4:
                    raise UnsupportedCoverageInput("Mapped read without reference")
                unplaced = True
                unplaced_count += 1
                continue
            if unplaced or ref_id >= nref or ref_id < tid or start < 0:
                raise UnsupportedCoverageInput("Unsorted or invalid BAM coordinates")
            if ref_id != tid:
                if tid >= 0:
                    breadth[tid], depth_sums[tid] = genome.finish()
                genome = _GenomeBreadth()
                tid, previous_start = ref_id, -1
            if start < previous_start:
                raise UnsupportedCoverageInput("BAM is not coordinate sorted")
            previous_start = start
            if flag & 4:
                indexed_unmapped[tid] += 1
            else:
                indexed_mapped[tid] += 1

            target = targets.get(tid)
            end = read.reference_end
            # htslib's indexed overlap uses a one-base span for placed unmapped
            # and zero-reference-length records.
            if end is None or end <= start:
                end = start + 1
            if target is not None and not flag & _NON_PRIMARY:
                target.add_count(start, end)
            if flag & _COVERAGE_EXCLUDE:
                continue

            numreads[tid] += 1
            if numreads[tid] > _MAX_COVERAGE_DEPTH:
                raise UnsupportedCoverageInput("Coverage depth cap may apply")
            cigar = read.cigartuples
            if (
                not cigar
                or not read.query_length
                or any(op not in (0, 1, 2, 3, 4, 5, 7, 8) or length <= 0 for op, length in cigar)
                or not any(op in (0, 7, 8) for op, _ in cigar)
                or end > lengths[tid]
            ):
                raise UnsupportedCoverageInput("Unusual CIGAR or alignment bounds")
            pileup[tid] = True
            # bedcov includes deletions and skipped reference regions by default.
            if target is not None:
                target.add_coverage(start, end)
            # coverage excludes deletions/skips and counts unique covered bases.
            genome.add(read, start)

        if tid >= 0:
            breadth[tid], depth_sums[tid] = genome.finish()
        if (
            unplaced_count != bam.nocoordinate
            or [(stat.mapped, stat.unmapped) for stat in bam.get_index_statistics()]
            != list(zip(indexed_mapped, indexed_unmapped))
        ):
            raise UnsupportedCoverageInput("BAM and index alignment counts differ")
        for target in targets.values():
            target.finish(rows, counts, bases)

    # Match samtools coverage's contig order and its six significant-digit
    # formatting, including pandas' existing numeric conversion on readback.
    order = [i for i in range(nref) if pileup[i]] + [i for i in range(nref) if not pileup[i]]
    genome_lines = ["\t".join(_GENOME_KEYS + _GENOME_VALUES)]
    for i in order:
        genome_lines.append(
            f"{references[i]}\t1\t{lengths[i]}\t{numreads[i]}\t"
            f"{breadth[i]}\t{depth_sums[i] / lengths[i]:.6g}"
        )
    genome_df = pd.read_csv(StringIO("\n".join(genome_lines)), sep="\t")
    # bedcov preserves text fields and pandas may infer numeric/NA gene names.
    bed_lines = ("\t".join(map(str, (*row, value))) for row, value in zip(rows, bases))
    bed_df = pd.read_csv(StringIO("\n".join(bed_lines)), sep="\t", names=_TARGET_KEYS + ["bases"])
    read_df = pd.DataFrame(
        [(*row, count) for row, count in zip(rows, counts)],
        columns=_TARGET_KEYS + ["reads"],
    )
    return genome_df, bed_df, read_df


class StagedGroupSum:
    """Incremental groupby(sum) in first-seen order, with compensated float sums.

    Only one accumulator per coordinate is retained, independent of batch size.
    pandas groupby uses compensated summation for float64 columns, so preserve
    that order for mean depth instead of summing pre-aggregated subtotals.
    """

    def __init__(self, keys, values):
        self.keys = list(keys)
        self.values = list(values)
        self.columns = self.keys + self.values
        self.groups = {}
        self.seen = False
        self.float_columns = set()
        self.object_keys = set()
        self.empty = None

    def add(self, frame: pd.DataFrame) -> None:
        selected = frame[self.columns]
        if self.empty is None:
            self.empty = selected.iloc[:0].copy()
        self.seen = True
        self.float_columns.update(
            col for col in self.values if pd.api.types.is_float_dtype(selected[col].dtype)
        )
        self.object_keys.update(
            col for col in self.keys if pd.api.types.is_object_dtype(selected[col].dtype)
        )
        key_count = len(self.keys)
        for row in selected.itertuples(index=False, name=None):
            key = row[:key_count]
            if any(pd.isna(value) for value in key):
                continue  # pandas groupby(dropna=True)
            entry = self.groups.get(key)
            if entry is None:
                entry = ([0] * len(self.values), [0.0] * len(self.values))
                self.groups[key] = entry
            sums, corrections = entry
            for i, value in enumerate(row[key_count:]):
                if pd.isna(value):
                    continue
                if isinstance(value, int) and isinstance(sums[i], int) and self.values[i] not in self.float_columns:
                    sums[i] += value
                else:
                    adjusted = value - corrections[i]
                    total = sums[i] + adjusted
                    correction = (total - sums[i]) - adjusted
                    corrections[i] = 0.0 if pd.isna(correction) else correction
                    sums[i] = total

    def finish(self, *, sort: bool = False) -> pd.DataFrame | None:
        if not self.seen:
            return None
        if not self.groups:
            return self.empty
        frame = pd.DataFrame(
            [(*key, *sums) for key, (sums, _) in self.groups.items()],
            columns=self.columns,
        )
        for col in self.float_columns:
            frame[col] = frame[col].astype("float64")
        for col in self.object_keys:
            frame[col] = frame[col].astype(object)
        if sort:
            frame = frame.sort_values(self.keys, ignore_index=True, kind="stable")
        return frame
