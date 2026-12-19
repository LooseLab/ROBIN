from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field

from robin.fusionvis.annotation import (
    AnnotationIndex,
    Exon,
    Gene,
    exon_to_dict,
    unique_exons,
)
from robin.fusionvis.bam import AlignmentSegment
from robin.fusionvis.models import build_fusion_model_bundle


@dataclass(slots=True)
class AnnotatedSegment:
    segment: AlignmentSegment
    gene: Gene | None
    overlap: int

    def to_dict(self) -> dict:
        data = self.segment.to_dict()
        data["gene"] = self.gene.to_dict() if self.gene else None
        data["overlap"] = self.overlap
        data["exons"] = [exon_to_dict(exon) for exon in self.overlapping_exons()]
        return data

    def overlapping_exons(self) -> list[Exon]:
        if self.gene is None:
            return []
        hits = [
            exon
            for exon in self.gene.exons
            if max(
                0,
                min(exon.end, self.segment.end)
                - max(exon.start, self.segment.start)
                + 1,
            )
            > 0
        ]
        return best_transcript_exons(hits, self.segment.start, self.segment.end)


@dataclass(slots=True)
class Structure:
    left_gene: Gene
    right_gene: Gene
    left_alignment_strand: str
    right_alignment_strand: str
    reads: set[str] = field(default_factory=set)
    evidence: list[list[AnnotatedSegment]] = field(default_factory=list)

    @property
    def key(self) -> tuple[str, str, str, str]:
        return (
            self.left_gene.gene_id,
            self.left_alignment_strand,
            self.right_gene.gene_id,
            self.right_alignment_strand,
        )

    def to_dict(self) -> dict:
        return {
            "id": f"{self.left_gene.gene_id}{self.left_alignment_strand}>{self.right_gene.gene_id}{self.right_alignment_strand}",
            "support": len(self.reads),
            "reads": sorted(self.reads),
            "left": {
                "gene": self.left_gene.to_dict(),
                "alignmentStrand": self.left_alignment_strand,
            },
            "right": {
                "gene": self.right_gene.to_dict(),
                "alignmentStrand": self.right_alignment_strand,
            },
            "label": (
                f"{self.left_gene.name} {self.left_gene.chrom}{self.left_gene.strand} "
                f"read {self.left_alignment_strand} -> "
                f"{self.right_gene.name} {self.right_gene.chrom}{self.right_gene.strand} "
                f"read {self.right_alignment_strand}"
            ),
            "evidence": [
                [segment.to_dict() for segment in chain] for chain in self.evidence[:20]
            ],
        }


@dataclass(slots=True)
class Candidate:
    gene_a: Gene
    gene_b: Gene
    reads: set[str] = field(default_factory=set)
    evidence: list[list[AnnotatedSegment]] = field(default_factory=list)
    structures: dict[tuple[str, str, str, str], Structure] = field(default_factory=dict)
    breakpoint_support: dict | None = None

    @property
    def key(self) -> tuple[str, str]:
        return tuple(sorted((self.gene_a.gene_id, self.gene_b.gene_id)))

    def to_dict(self) -> dict:
        structures = sorted(
            self.structures.values(),
            key=lambda item: (
                -len(item.reads),
                item.left_gene.name,
                item.right_gene.name,
            ),
        )
        return {
            "id": f"{self.gene_a.gene_id}--{self.gene_b.gene_id}",
            "geneA": self.gene_a.to_dict(),
            "geneB": self.gene_b.to_dict(),
            "support": len(self.reads),
            "reads": sorted(self.reads),
            "evidence": [
                [segment.to_dict() for segment in chain] for chain in self.evidence[:50]
            ],
            "structures": [structure.to_dict() for structure in structures],
            "breakpointSupport": self.breakpoint_support,
        }


def analyse_segments(
    segments: list[AlignmentSegment],
    annotation: AnnotationIndex,
    min_mapq: int = 20,
    min_support: int = 2,
) -> dict:
    by_read: dict[str, list[AnnotatedSegment]] = defaultdict(list)
    warnings: list[str] = []

    for segment in segments:
        if segment.mapq < min_mapq:
            continue
        hits = annotation.overlapping_genes(segment.chrom, segment.start, segment.end)
        gene, overlap = hits[0] if hits else (None, 0)
        by_read[segment.read_name].append(
            AnnotatedSegment(segment=segment, gene=gene, overlap=overlap)
        )

    candidates: dict[tuple[str, str], Candidate] = {}
    informative_reads: list[dict] = []
    used_gene_ids: set[str] = set()

    for read_name, read_segments in by_read.items():
        ordered = sorted(
            read_segments,
            key=lambda item: (
                item.segment.query_start,
                item.segment.query_end,
                item.segment.chrom,
            ),
        )
        breakpoint_pairs = []
        for index, (left_item, right_item) in enumerate(zip(ordered, ordered[1:])):
            left = (
                breakpoint_gene(annotation, left_item.segment, side="end")
                or left_item.gene
            )
            right = (
                breakpoint_gene(annotation, right_item.segment, side="start")
                or right_item.gene
            )
            if left is None or right is None:
                continue
            if left.gene_id == right.gene_id:
                continue
            breakpoint_pairs.append((index, left_item, right_item, left, right))

        if not breakpoint_pairs:
            continue

        informative_reads.append(
            {"read": read_name, "segments": [item.to_dict() for item in ordered]}
        )
        for index, left_item, right_item, left, right in breakpoint_pairs:
            key = tuple(sorted((left.gene_id, right.gene_id)))
            if key not in candidates:
                gene_a, gene_b = sorted((left, right), key=lambda gene: gene.gene_id)
                candidates[key] = Candidate(gene_a=gene_a, gene_b=gene_b)
            candidate = candidates[key]
            evidence_chain = chain_with_breakpoint_genes(
                ordered, {index: left, index + 1: right}
            )
            candidate.reads.add(read_name)
            candidate.evidence.append(evidence_chain)
            structure_key = (
                left.gene_id,
                left_item.segment.strand,
                right.gene_id,
                right_item.segment.strand,
            )
            if structure_key not in candidate.structures:
                candidate.structures[structure_key] = Structure(
                    left_gene=left,
                    right_gene=right,
                    left_alignment_strand=left_item.segment.strand,
                    right_alignment_strand=right_item.segment.strand,
                )
            candidate.structures[structure_key].reads.add(read_name)
            candidate.structures[structure_key].evidence.append(evidence_chain)
            used_gene_ids.update(key)

    filtered_candidates = suppress_proxy_candidates(list(candidates.values()))
    ranked = sorted(
        (
            candidate
            for candidate in filtered_candidates
            if len(candidate.reads) >= min_support
        ),
        key=lambda candidate: (
            -len(candidate.reads),
            candidate.gene_a.name,
            candidate.gene_b.name,
        ),
    )
    for candidate in ranked:
        candidate.breakpoint_support = breakpoint_support_summary(candidate, by_read)
    genes = [
        annotation.by_id[gene_id].to_dict()
        for gene_id in sorted(used_gene_ids)
        if gene_id in annotation.by_id
    ]

    if not segments:
        warnings.append(
            "No alignments were read from the BAM. Check the path, index, and optional region."
        )
    if not ranked:
        warnings.append(
            f"No multi-gene split-read candidates were found with at least {min_support} supporting reads and MAPQ >= {min_mapq}."
        )

    candidate_dicts: list[dict] = []
    for candidate in ranked:
        payload = candidate.to_dict()
        payload["modelBundle"] = build_fusion_model_bundle(
            payload, min_support=min_support
        )
        candidate_dicts.append(payload)

    return {
        "summary": {
            "segments": len(segments),
            "reads": len(by_read),
            "informativeReads": len(informative_reads),
            "candidates": len(ranked),
            "minSupport": min_support,
            "minMapq": min_mapq,
        },
        "candidates": candidate_dicts,
        "genes": genes,
        "reads": informative_reads[:250],
        "warnings": warnings,
    }


def suppress_proxy_candidates(candidates: list[Candidate]) -> list[Candidate]:
    return [
        candidate
        for candidate in candidates
        if not is_proxy_candidate(candidate, candidates)
    ]


def breakpoint_support_summary(
    candidate: Candidate, by_read: dict[str, list[AnnotatedSegment]]
) -> dict:
    breakpoints = candidate_breakpoints(candidate)
    buckets = {
        "fiveToThree": support_bucket(),
        "threeToFive": support_bucket(),
        "unknown": support_bucket(),
    }
    supporting_reads = set(candidate.reads)
    informative_read_ids: set[str] = set()

    for read_name, read_segments in by_read.items():
        observation = breakpoint_observation_for_read(read_segments, breakpoints)
        if observation is None:
            continue
        informative_read_ids.add(read_name)
        direction = read_direction_bucket(observation)
        bucket = buckets[direction]
        bucket["total"] += 1
        if read_name in supporting_reads:
            bucket["support"] += 1
        else:
            bucket["nonSupport"] += 1

    total = support_bucket()
    for bucket in buckets.values():
        total["total"] += bucket["total"]
        total["support"] += bucket["support"]
        total["nonSupport"] += bucket["nonSupport"]

    return {
        "breakpoints": [
            {
                "gene": item["gene"].to_dict(),
                "position": item["position"],
            }
            for item in breakpoints
        ],
        "windowBases": 0,
        "total": add_fraction(total),
        "fiveToThree": add_fraction(buckets["fiveToThree"]),
        "threeToFive": add_fraction(buckets["threeToFive"]),
        "unknown": add_fraction(buckets["unknown"]),
        "supportingReads": len(supporting_reads),
        "informativeReads": len(informative_read_ids),
        "excludedSupportingReads": max(len(supporting_reads - informative_read_ids), 0),
    }


def support_bucket() -> dict:
    return {"total": 0, "support": 0, "nonSupport": 0}


def add_fraction(bucket: dict) -> dict:
    total = bucket["total"]
    support = bucket["support"]
    return {
        **bucket,
        "fraction": support / total if total else None,
    }


def candidate_breakpoints(candidate: Candidate) -> list[dict]:
    positions: dict[str, list[int]] = defaultdict(list)
    genes = {
        candidate.gene_a.gene_id: candidate.gene_a,
        candidate.gene_b.gene_id: candidate.gene_b,
    }

    for chain in candidate.evidence:
        ordered = sorted(
            chain,
            key=lambda item: (
                item.segment.query_start,
                item.segment.query_end,
                item.segment.chrom,
            ),
        )
        for left_item, right_item in zip(ordered, ordered[1:]):
            left_gene = left_item.gene
            right_gene = right_item.gene
            if (
                left_gene is None
                or right_gene is None
                or left_gene.gene_id == right_gene.gene_id
            ):
                continue
            if left_gene.gene_id in genes and right_gene.gene_id in genes:
                positions[left_gene.gene_id].append(
                    breakpoint_position(left_item.segment, "end")
                )
                positions[right_gene.gene_id].append(
                    breakpoint_position(right_item.segment, "start")
                )

    breakpoints = []
    for gene_id, gene in genes.items():
        values = positions.get(gene_id, [])
        if values:
            breakpoints.append({"gene": gene, "position": int(round(median(values)))})
    return breakpoints


def breakpoint_observation_for_read(
    read_segments: list[AnnotatedSegment], breakpoints: list[dict]
) -> tuple[AnnotatedSegment, Gene, int] | None:
    observations: list[tuple[int, AnnotatedSegment, Gene, int]] = []
    for item in read_segments:
        segment = item.segment
        for breakpoint in breakpoints:
            gene = breakpoint["gene"]
            position = breakpoint["position"]
            if segment.chrom != gene.chrom:
                continue
            if segment.start <= position <= segment.end:
                query_distance = min(abs(segment.query_start), abs(segment.query_end))
                observations.append((query_distance, item, gene, position))
    if not observations:
        return None
    _distance, item, gene, position = sorted(
        observations,
        key=lambda value: (
            value[0],
            value[1].segment.query_start,
            value[1].segment.query_end,
        ),
    )[0]
    return item, gene, position


def read_direction_bucket(observation: tuple[AnnotatedSegment, Gene, int]) -> str:
    item, gene, _position = observation
    if gene.strand not in {"+", "-"} or item.segment.strand not in {"+", "-"}:
        return "unknown"
    return "fiveToThree" if item.segment.strand == gene.strand else "threeToFive"


def is_proxy_candidate(candidate: Candidate, candidates: list[Candidate]) -> bool:
    for other in candidates:
        if other is candidate:
            continue
        shared = shared_candidate_gene(candidate, other)
        if shared is None:
            continue
        candidate_unique = candidate_other_gene(candidate, shared.gene_id)
        other_unique = candidate_other_gene(other, shared.gene_id)
        if candidate_unique is None or other_unique is None:
            continue
        if len(other.reads) < len(candidate.reads) * 0.75:
            continue
        if gene_overlap(candidate_unique, other_unique) <= 0:
            continue
        if (
            candidate_unique.strand == shared.strand
            and other_unique.strand != shared.strand
        ):
            return True
    return False


def shared_candidate_gene(left: Candidate, right: Candidate) -> Gene | None:
    for gene in (left.gene_a, left.gene_b):
        if gene.gene_id in {right.gene_a.gene_id, right.gene_b.gene_id}:
            return gene
    return None


def candidate_other_gene(candidate: Candidate, shared_gene_id: str) -> Gene | None:
    if candidate.gene_a.gene_id == shared_gene_id:
        return candidate.gene_b
    if candidate.gene_b.gene_id == shared_gene_id:
        return candidate.gene_a
    return None


def gene_overlap(left: Gene, right: Gene) -> int:
    if left.chrom != right.chrom:
        return 0
    return max(0, min(left.end, right.end) - max(left.start, right.start) + 1)


def median(values: list[int]) -> float:
    sorted_values = sorted(values)
    if not sorted_values:
        return float("nan")
    middle = len(sorted_values) // 2
    if len(sorted_values) % 2:
        return float(sorted_values[middle])
    return (sorted_values[middle - 1] + sorted_values[middle]) / 2


def best_transcript_exons(exons: list[Exon], start: int, end: int) -> list[Exon]:
    if not exons:
        return []

    by_transcript: dict[str, list[Exon]] = defaultdict(list)
    unassigned: list[Exon] = []
    for exon in exons:
        if exon.transcript_id:
            by_transcript[exon.transcript_id].append(exon)
        else:
            unassigned.append(exon)

    if not by_transcript:
        return unique_exons(unassigned)

    def score(items: list[Exon]) -> tuple[int, int]:
        overlap = sum(
            max(0, min(exon.end, end) - max(exon.start, start) + 1) for exon in items
        )
        return overlap, len({(exon.start, exon.end) for exon in items})

    _transcript_id, selected = sorted(
        by_transcript.items(), key=lambda item: score(item[1]), reverse=True
    )[0]
    return unique_exons(selected)


def breakpoint_gene(
    annotation: AnnotationIndex, segment: AlignmentSegment, side: str
) -> Gene | None:
    point = breakpoint_position(segment, side)
    hits = annotation.overlapping_genes(segment.chrom, point, point)
    if not hits:
        return None
    return sorted(
        hits,
        key=lambda item: (
            exon_overlap(item[0], segment.chrom, point, point),
            item[1],
            -abs(gene_center(item[0]) - point),
        ),
        reverse=True,
    )[0][0]


def breakpoint_position(segment: AlignmentSegment, side: str) -> int:
    if side == "end":
        return segment.end if segment.strand == "+" else segment.start
    return segment.start if segment.strand == "+" else segment.end


def exon_overlap(gene: Gene, chrom: str, start: int, end: int) -> int:
    if gene.chrom != chrom:
        return 0
    return sum(
        max(0, min(exon.end, end) - max(exon.start, start) + 1)
        for exon in unique_exons(gene.exons)
    )


def gene_center(gene: Gene) -> float:
    return (gene.start + gene.end) / 2


def chain_with_breakpoint_genes(
    chain: list[AnnotatedSegment], replacements: dict[int, Gene]
) -> list[AnnotatedSegment]:
    updated = []
    for index, item in enumerate(chain):
        gene = replacements.get(index, item.gene)
        updated.append(
            AnnotatedSegment(segment=item.segment, gene=gene, overlap=item.overlap)
        )
    return updated
