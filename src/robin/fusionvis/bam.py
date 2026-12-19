from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import pysam


@dataclass(slots=True)
class AlignmentSegment:
    read_name: str
    chrom: str
    start: int
    end: int
    strand: str
    mapq: int
    query_start: int
    query_end: int
    cigar: str
    source: str
    is_supplementary: bool = False
    is_secondary: bool = False

    def to_dict(self) -> dict:
        return {
            "read": self.read_name,
            "chrom": self.chrom,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "mapq": self.mapq,
            "queryStart": self.query_start,
            "queryEnd": self.query_end,
            "cigar": self.cigar,
            "source": self.source,
            "supplementary": self.is_supplementary,
            "secondary": self.is_secondary,
        }


@dataclass(slots=True)
class DeletionSupport:
    read_name: str
    chrom: str
    alignment_start: int
    alignment_end: int
    deletion_start: int
    deletion_end: int
    strand: str
    mapq: int
    query_pos: int
    cigar: str

    def to_dict(self) -> dict:
        return {
            "read": self.read_name,
            "chrom": self.chrom,
            "alignmentStart": self.alignment_start,
            "alignmentEnd": self.alignment_end,
            "deletionStart": self.deletion_start,
            "deletionEnd": self.deletion_end,
            "deletionSize": self.deletion_end - self.deletion_start + 1,
            "strand": self.strand,
            "mapq": self.mapq,
            "queryPos": self.query_pos,
            "cigar": self.cigar,
        }


@dataclass(slots=True)
class InsertionSupport:
    read_name: str
    chrom: str
    alignment_start: int
    alignment_end: int
    insertion_pos: int
    insertion_size: int
    strand: str
    mapq: int
    query_start: int
    query_end: int
    cigar: str

    def to_dict(self) -> dict:
        return {
            "read": self.read_name,
            "chrom": self.chrom,
            "alignmentStart": self.alignment_start,
            "alignmentEnd": self.alignment_end,
            "insertionPos": self.insertion_pos,
            "insertionSize": self.insertion_size,
            "strand": self.strand,
            "mapq": self.mapq,
            "queryStart": self.query_start,
            "queryEnd": self.query_end,
            "cigar": self.cigar,
        }


@dataclass(slots=True)
class InversionSupport:
    read_name: str
    chrom: str
    segments: list[AlignmentSegment]

    def to_dict(self) -> dict:
        return {
            "read": self.read_name,
            "chrom": self.chrom,
            "segments": [segment.to_dict() for segment in self.segments],
        }


@dataclass(slots=True)
class DuplicationSupport:
    read_name: str
    chrom: str
    segments: list[AlignmentSegment]

    def to_dict(self) -> dict:
        return {
            "read": self.read_name,
            "chrom": self.chrom,
            "segments": [segment.to_dict() for segment in self.segments],
        }


def read_alignment_segments(
    path: str | Path, region: str | None = None, limit: int = 20000
) -> list[AlignmentSegment]:
    path = Path(path).expanduser()
    segments: list[AlignmentSegment] = []
    regions = parse_regions(region)
    with pysam.AlignmentFile(str(path), alignment_mode(path)) as bam:
        iterators: Iterable[Iterable[pysam.AlignedSegment]]
        iterators = (
            (bam.fetch(region=item) for item in regions)
            if regions
            else (bam.fetch(until_eof=True),)
        )
        for iterator in iterators:
            for record in iterator:
                if record.is_unmapped:
                    continue
                segments.append(segment_from_record(record, bam, "record"))
                segments.extend(sa_segments(record, bam))
                if len(segments) >= limit:
                    return dedupe_segments(segments)
    return dedupe_segments(segments)


def read_deletion_support(
    path: str | Path,
    chrom: str,
    start: int,
    end: int,
    flank: int = 1000,
    min_mapq: int = 20,
    limit: int = 250,
) -> list[DeletionSupport]:
    path = Path(path).expanduser()
    left = max(1, min(start, end) - flank)
    right = max(start, end) + flank
    event_start = min(start, end)
    event_end = max(start, end)
    event_len = max(event_end - event_start + 1, 1)
    supports: list[DeletionSupport] = []
    seen: set[tuple[str, int, int]] = set()

    with pysam.AlignmentFile(str(path), alignment_mode(path)) as bam:
        for record in bam.fetch(chrom, left - 1, right):
            if record.is_unmapped or record.mapping_quality < min_mapq:
                continue
            for deletion in deletion_support_from_record(
                record, bam, event_start, event_end, event_len
            ):
                key = (
                    deletion.read_name,
                    deletion.deletion_start,
                    deletion.deletion_end,
                )
                if key in seen:
                    continue
                seen.add(key)
                supports.append(deletion)
                if len(supports) >= limit:
                    return sorted_deletion_support(supports, event_start, event_end)

    return sorted_deletion_support(supports, event_start, event_end)


def deletion_support_from_record(
    record: pysam.AlignedSegment,
    bam: pysam.AlignmentFile,
    event_start: int,
    event_end: int,
    event_len: int,
) -> list[DeletionSupport]:
    if record.cigartuples is None:
        return []
    chrom = bam.get_reference_name(record.reference_id)
    ref_pos = record.reference_start + 1
    query_pos = 0
    supports: list[DeletionSupport] = []

    for op, length in record.cigartuples:
        if op == 2:
            deletion_start = ref_pos
            deletion_end = ref_pos + length - 1
            if deletion_matches_event(
                deletion_start, deletion_end, event_start, event_end, event_len
            ):
                supports.append(
                    DeletionSupport(
                        read_name=record.query_name,
                        chrom=chrom,
                        alignment_start=record.reference_start + 1,
                        alignment_end=record.reference_end
                        or record.reference_start + 1,
                        deletion_start=deletion_start,
                        deletion_end=deletion_end,
                        strand="-" if record.is_reverse else "+",
                        mapq=record.mapping_quality,
                        query_pos=query_pos,
                        cigar=record.cigarstring or "*",
                    )
                )
        if op in {0, 2, 3, 7, 8}:
            ref_pos += length
        if op in {0, 1, 4, 7, 8}:
            query_pos += length

    return supports


def deletion_matches_event(
    deletion_start: int,
    deletion_end: int,
    event_start: int,
    event_end: int,
    event_len: int,
) -> bool:
    deletion_len = deletion_end - deletion_start + 1
    overlap = max(
        0, min(deletion_end, event_end) - max(deletion_start, event_start) + 1
    )
    if overlap < max(10, min(deletion_len, event_len) * 0.5):
        return False
    size_ratio = deletion_len / max(event_len, 1)
    return 0.5 <= size_ratio <= 1.5


def sorted_deletion_support(
    supports: list[DeletionSupport], event_start: int, event_end: int
) -> list[DeletionSupport]:
    event_len = event_end - event_start + 1
    return sorted(
        supports,
        key=lambda item: (
            abs((item.deletion_end - item.deletion_start + 1) - event_len),
            abs(item.deletion_start - event_start),
            item.read_name,
        ),
    )


def read_insertion_support(
    path: str | Path,
    chrom: str,
    pos: int,
    size: int | None = None,
    flank: int = 1000,
    min_mapq: int = 20,
    limit: int = 250,
) -> list[InsertionSupport]:
    path = Path(path).expanduser()
    left = max(1, pos - flank)
    right = pos + flank
    supports: list[InsertionSupport] = []
    seen: set[tuple[str, int, int]] = set()

    with pysam.AlignmentFile(str(path), alignment_mode(path)) as bam:
        for record in bam.fetch(chrom, left - 1, right):
            if record.is_unmapped or record.mapping_quality < min_mapq:
                continue
            for insertion in insertion_support_from_record(record, bam, pos, size):
                key = (
                    insertion.read_name,
                    insertion.insertion_pos,
                    insertion.insertion_size,
                )
                if key in seen:
                    continue
                seen.add(key)
                supports.append(insertion)
                if len(supports) >= limit:
                    return sorted_insertion_support(supports, pos, size)

    return sorted_insertion_support(supports, pos, size)


def insertion_support_from_record(
    record: pysam.AlignedSegment,
    bam: pysam.AlignmentFile,
    event_pos: int,
    event_size: int | None,
) -> list[InsertionSupport]:
    if record.cigartuples is None:
        return []
    chrom = bam.get_reference_name(record.reference_id)
    ref_pos = record.reference_start + 1
    query_pos = 0
    supports: list[InsertionSupport] = []

    for op, length in record.cigartuples:
        if op == 1:
            insertion_pos = max(ref_pos - 1, 1)
            if insertion_matches_event(insertion_pos, length, event_pos, event_size):
                supports.append(
                    InsertionSupport(
                        read_name=record.query_name,
                        chrom=chrom,
                        alignment_start=record.reference_start + 1,
                        alignment_end=record.reference_end
                        or record.reference_start + 1,
                        insertion_pos=insertion_pos,
                        insertion_size=length,
                        strand="-" if record.is_reverse else "+",
                        mapq=record.mapping_quality,
                        query_start=query_pos,
                        query_end=query_pos + length,
                        cigar=record.cigarstring or "*",
                    )
                )
        if op in {0, 2, 3, 7, 8}:
            ref_pos += length
        if op in {0, 1, 4, 7, 8}:
            query_pos += length

    return supports


def insertion_matches_event(
    insertion_pos: int, insertion_size: int, event_pos: int, event_size: int | None
) -> bool:
    if abs(insertion_pos - event_pos) > 50:
        return False
    if event_size is None or event_size <= 0:
        return True
    size_ratio = insertion_size / max(event_size, 1)
    return 0.5 <= size_ratio <= 1.5


def sorted_insertion_support(
    supports: list[InsertionSupport], event_pos: int, event_size: int | None
) -> list[InsertionSupport]:
    expected_size = event_size or 0
    return sorted(
        supports,
        key=lambda item: (
            abs(item.insertion_size - expected_size) if expected_size else 0,
            abs(item.insertion_pos - event_pos),
            item.read_name,
        ),
    )


def read_inversion_support(
    path: str | Path,
    chrom: str,
    start: int,
    end: int,
    flank: int = 1000,
    min_mapq: int = 20,
    limit: int = 250,
) -> list[InversionSupport]:
    event_start = min(start, end)
    event_end = max(start, end)
    region = f"{chrom}:{max(1, event_start - flank)}-{event_end + flank}"
    segments = [
        segment
        for segment in read_alignment_segments(
            path, region=region, limit=max(limit * 20, 20000)
        )
        if segment.chrom == chrom and segment.mapq >= min_mapq
    ]
    by_read: dict[str, list[AlignmentSegment]] = {}
    for segment in segments:
        by_read.setdefault(segment.read_name, []).append(segment)

    supports: list[InversionSupport] = []
    for read_name, read_segments in by_read.items():
        candidate = inversion_segments_for_read(
            read_segments, event_start, event_end, flank
        )
        if candidate:
            supports.append(
                InversionSupport(read_name=read_name, chrom=chrom, segments=candidate)
            )
            if len(supports) >= limit:
                break

    return sorted_inversion_support(supports, event_start, event_end)


def inversion_segments_for_read(
    segments: list[AlignmentSegment],
    event_start: int,
    event_end: int,
    flank: int,
) -> list[AlignmentSegment]:
    nearby = [
        segment
        for segment in segments
        if segment.end >= event_start - flank and segment.start <= event_end + flank
    ]
    if len(nearby) < 2 or len({segment.strand for segment in nearby}) < 2:
        return []
    breakpoint_tolerance = max(100, min(flank, 1000))
    touches_start = any(
        abs(segment.start - event_start) <= breakpoint_tolerance
        or abs(segment.end - event_start) <= breakpoint_tolerance
        for segment in nearby
    )
    touches_end = any(
        abs(segment.start - event_end) <= breakpoint_tolerance
        or abs(segment.end - event_end) <= breakpoint_tolerance
        for segment in nearby
    )
    overlaps_interval = any(
        segment.end >= event_start and segment.start <= event_end for segment in nearby
    )
    if not overlaps_interval or not (touches_start or touches_end):
        return []
    return sorted(
        nearby,
        key=lambda segment: (segment.query_start, segment.query_end, segment.start),
    )


def sorted_inversion_support(
    supports: list[InversionSupport], event_start: int, event_end: int
) -> list[InversionSupport]:
    return sorted(
        supports,
        key=lambda item: (
            min(abs(segment.start - event_start) for segment in item.segments),
            min(abs(segment.end - event_end) for segment in item.segments),
            item.read_name,
        ),
    )


def read_duplication_support(
    path: str | Path,
    chrom: str,
    start: int,
    end: int,
    flank: int = 1000,
    min_mapq: int = 20,
    limit: int = 250,
) -> list[DuplicationSupport]:
    event_start = min(start, end)
    event_end = max(start, end)
    region = f"{chrom}:{max(1, event_start - flank)}-{event_end + flank}"
    segments = [
        segment
        for segment in read_alignment_segments(
            path, region=region, limit=max(limit * 20, 20000)
        )
        if segment.chrom == chrom and segment.mapq >= min_mapq
    ]
    by_read: dict[str, list[AlignmentSegment]] = {}
    for segment in segments:
        by_read.setdefault(segment.read_name, []).append(segment)

    supports: list[DuplicationSupport] = []
    for read_name, read_segments in by_read.items():
        candidate = duplication_segments_for_read(
            read_segments, event_start, event_end, flank
        )
        if candidate:
            supports.append(
                DuplicationSupport(read_name=read_name, chrom=chrom, segments=candidate)
            )
            if len(supports) >= limit:
                break

    return sorted_duplication_support(supports, event_start, event_end)


def duplication_segments_for_read(
    segments: list[AlignmentSegment],
    event_start: int,
    event_end: int,
    flank: int,
) -> list[AlignmentSegment]:
    nearby = [
        segment
        for segment in segments
        if segment.end >= event_start - flank and segment.start <= event_end + flank
    ]
    if len(nearby) < 2:
        return []
    by_strand: dict[str, list[AlignmentSegment]] = {}
    for segment in nearby:
        by_strand.setdefault(segment.strand, []).append(segment)

    breakpoint_tolerance = max(100, min(flank, 1000))
    for strand_segments in by_strand.values():
        if len(strand_segments) < 2:
            continue
        ordered = sorted(
            strand_segments,
            key=lambda segment: (segment.query_start, segment.query_end, segment.start),
        )
        touches_breakpoint = any(
            abs(segment.start - event_start) <= breakpoint_tolerance
            or abs(segment.end - event_start) <= breakpoint_tolerance
            or abs(segment.start - event_end) <= breakpoint_tolerance
            or abs(segment.end - event_end) <= breakpoint_tolerance
            for segment in ordered
        )
        overlaps_interval = any(
            segment.end >= event_start and segment.start <= event_end
            for segment in ordered
        )
        discordant_order = any(
            right.start <= left.end + breakpoint_tolerance
            for left, right in zip(ordered, ordered[1:])
        )
        if touches_breakpoint and overlaps_interval and discordant_order:
            return ordered
    return []


def sorted_duplication_support(
    supports: list[DuplicationSupport], event_start: int, event_end: int
) -> list[DuplicationSupport]:
    return sorted(
        supports,
        key=lambda item: (
            min(abs(segment.start - event_start) for segment in item.segments),
            min(abs(segment.end - event_end) for segment in item.segments),
            item.read_name,
        ),
    )


def parse_regions(region: str | None) -> list[str]:
    if not region:
        return []
    return [item for item in region.split() if item]


def alignment_mode(path: Path) -> str:
    suffix = path.suffix.lower()
    if suffix in {".bam"}:
        return "rb"
    if suffix in {".cram"}:
        return "rc"
    return "r"


def dedupe_segments(segments: list[AlignmentSegment]) -> list[AlignmentSegment]:
    seen: dict[tuple, int] = {}
    deduped: list[AlignmentSegment] = []
    for segment in segments:
        key = (
            segment.read_name,
            segment.chrom,
            segment.start,
            segment.end,
            segment.strand,
        )
        if key in seen:
            existing_index = seen[key]
            if (
                deduped[existing_index].source != "record"
                and segment.source == "record"
            ):
                deduped[existing_index] = segment
            continue
        seen[key] = len(deduped)
        deduped.append(segment)
    return deduped


def segment_from_record(
    record: pysam.AlignedSegment, bam: pysam.AlignmentFile, source: str
) -> AlignmentSegment:
    qstart, qend = query_span(record)
    return AlignmentSegment(
        read_name=record.query_name,
        chrom=bam.get_reference_name(record.reference_id),
        start=record.reference_start + 1,
        end=record.reference_end or record.reference_start + 1,
        strand="-" if record.is_reverse else "+",
        mapq=record.mapping_quality,
        query_start=qstart,
        query_end=qend,
        cigar=record.cigarstring or "*",
        source=source,
        is_supplementary=record.is_supplementary,
        is_secondary=record.is_secondary,
    )


def sa_segments(
    record: pysam.AlignedSegment, bam: pysam.AlignmentFile
) -> list[AlignmentSegment]:
    if not record.has_tag("SA"):
        return []
    read_name = record.query_name
    segments: list[AlignmentSegment] = []
    for item in record.get_tag("SA").rstrip(";").split(";"):
        parts = item.split(",")
        if len(parts) < 6:
            continue
        chrom, pos_s, strand, cigar, mapq_s, _nm = parts[:6]
        start = int(pos_s)
        ref_len, query_len, qstart, qend = cigar_lengths(cigar)
        read_len = record.query_length or query_len
        if strand == "-":
            qstart, qend = max(read_len - qend, 0), max(read_len - qstart, 0)
        segments.append(
            AlignmentSegment(
                read_name=read_name,
                chrom=chrom,
                start=start,
                end=start + max(ref_len, 1) - 1,
                strand=strand,
                mapq=int(mapq_s),
                query_start=qstart,
                query_end=qend or query_len,
                cigar=cigar,
                source="SA",
                is_supplementary=True,
            )
        )
    return segments


def query_span(record: pysam.AlignedSegment) -> tuple[int, int]:
    if record.cigartuples is None:
        return 0, record.query_length or 0

    qpos = 0
    qstart: int | None = None
    qend = 0
    for op, length in record.cigartuples:
        consumes_query = op in {0, 1, 4, 7, 8}
        aligned_query = op in {0, 1, 7, 8}
        if consumes_query and aligned_query and qstart is None:
            qstart = qpos
        if consumes_query:
            qpos += length
            if aligned_query:
                qend = qpos
    return qstart or 0, qend or qpos


def cigar_lengths(cigar: str) -> tuple[int, int, int, int]:
    number = ""
    ref_len = 0
    query_len = 0
    qpos = 0
    qstart: int | None = None
    qend = 0
    for char in cigar:
        if char.isdigit():
            number += char
            continue
        length = int(number or "0")
        number = ""
        if char in "MDN=X":
            ref_len += length
        if char in "MIS=X":
            query_len += length
        if char in "MI=X" and qstart is None:
            qstart = qpos
        if char in "MIS=X":
            qpos += length
            if char in "MI=X":
                qend = qpos
    return ref_len, query_len, qstart or 0, qend
