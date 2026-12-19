from __future__ import annotations

import gzip
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, TextIO


@dataclass(slots=True)
class Exon:
    start: int
    end: int
    number: str | None = None
    exon_id: str | None = None
    transcript_id: str | None = None


@dataclass(slots=True)
class Gene:
    gene_id: str
    name: str
    chrom: str
    start: int
    end: int
    strand: str = "."
    exons: list[Exon] = field(default_factory=list)

    def overlap_bases(self, chrom: str, start: int, end: int) -> int:
        if self.chrom != chrom:
            return 0
        return max(0, min(self.end, end) - max(self.start, start) + 1)

    def to_dict(self) -> dict:
        exons = primary_transcript_exons(self.exons)
        return {
            "id": self.gene_id,
            "name": self.name,
            "chrom": self.chrom,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "exons": [exon_to_dict(exon) for exon in exons],
        }


class AnnotationIndex:
    def __init__(self, genes: Iterable[Gene]):
        self.genes = list(genes)
        self.by_id = {gene.gene_id: gene for gene in self.genes}
        self.by_chrom: dict[str, list[Gene]] = {}
        for gene in self.genes:
            self.by_chrom.setdefault(gene.chrom, []).append(gene)
        for chrom_genes in self.by_chrom.values():
            chrom_genes.sort(key=lambda gene: gene.start)

    def overlapping_genes(
        self, chrom: str, start: int, end: int
    ) -> list[tuple[Gene, int]]:
        hits: list[tuple[Gene, int]] = []
        for gene in self.by_chrom.get(chrom, []):
            if gene.start > end:
                break
            if gene.end < start:
                continue
            overlap = gene.overlap_bases(chrom, start, end)
            if overlap:
                hits.append((gene, overlap))
        return sorted(hits, key=lambda item: item[1], reverse=True)

    def search_genes(
        self, query: str, limit: int = 20, flank: int = 10000
    ) -> list[dict]:
        return search_annotation_genes(self, query=query, limit=limit, flank=flank)


def parse_annotation(path: str | Path) -> AnnotationIndex:
    path = Path(path).expanduser()
    genes: dict[str, Gene] = {}
    transcript_to_gene: dict[str, str] = {}

    with open_annotation(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue

            chrom, _source, feature, start_s, end_s, _score, strand, _phase, attrs_s = (
                fields[:9]
            )
            start, end = int(start_s), int(end_s)
            attrs = parse_attributes(attrs_s)
            feature_l = feature.lower()

            gene_id = attrs.get("gene_id") or attrs.get("gene") or attrs.get("ID")
            gene_name = (
                attrs.get("gene_name")
                or attrs.get("Name")
                or attrs.get("gene")
                or gene_id
            )
            transcript_id = attrs.get("transcript_id") or attrs.get("Parent")

            if feature_l == "gene" and gene_id:
                genes[gene_id] = Gene(
                    gene_id=gene_id,
                    name=gene_name or gene_id,
                    chrom=chrom,
                    start=start,
                    end=end,
                    strand=strand,
                )
                continue

            parent_gene = gene_id
            if transcript_id and gene_id:
                transcript_to_gene[transcript_id] = gene_id
            if not parent_gene and transcript_id:
                parent_gene = transcript_to_gene.get(transcript_id) or transcript_id
            if not parent_gene:
                continue

            gene = genes.get(parent_gene)
            if gene is None:
                gene = Gene(
                    gene_id=parent_gene,
                    name=gene_name or parent_gene,
                    chrom=chrom,
                    start=start,
                    end=end,
                    strand=strand,
                )
                genes[parent_gene] = gene
            else:
                gene.start = min(gene.start, start)
                gene.end = max(gene.end, end)
                if gene.name == gene.gene_id and gene_name:
                    gene.name = gene_name

            if feature_l == "exon":
                gene.exons.append(
                    Exon(
                        start=start,
                        end=end,
                        number=attrs.get("exon_number"),
                        exon_id=attrs.get("exon_id") or attrs.get("ID"),
                        transcript_id=transcript_id,
                    )
                )

    return AnnotationIndex(genes.values())


def open_annotation(path: Path) -> TextIO:
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("rt", encoding="utf-8")


def parse_attributes(raw: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    if "=" in raw and ";" in raw:
        for part in raw.split(";"):
            if not part.strip() or "=" not in part:
                continue
            key, value = part.strip().split("=", 1)
            attrs[key] = value.strip().strip('"')
        return attrs

    for part in raw.split(";"):
        part = part.strip()
        if not part:
            continue
        pieces = part.split(None, 1)
        if len(pieces) == 2:
            attrs[pieces[0]] = pieces[1].strip().strip('"')
    return attrs


def unique_exons(exons: Iterable[Exon]) -> list[Exon]:
    unique: dict[tuple[int, int], Exon] = {}
    for exon in exons:
        key = (exon.start, exon.end)
        current = unique.get(key)
        if current is None:
            unique[key] = exon
            continue
        if current.number is None and exon.number is not None:
            current.number = exon.number
        if current.exon_id is None and exon.exon_id is not None:
            current.exon_id = exon.exon_id
        if current.transcript_id is None and exon.transcript_id is not None:
            current.transcript_id = exon.transcript_id
    return [unique[key] for key in sorted(unique)]


def primary_transcript_exons(exons: Iterable[Exon]) -> list[Exon]:
    items = list(exons)
    if not items:
        return []

    by_transcript: dict[str, list[Exon]] = {}
    unassigned: list[Exon] = []
    for exon in items:
        if exon.transcript_id:
            by_transcript.setdefault(exon.transcript_id, []).append(exon)
        else:
            unassigned.append(exon)

    if not by_transcript:
        return unique_exons(unassigned)

    def score(transcript_items: list[Exon]) -> tuple[int, int, int]:
        unique = unique_exons(transcript_items)
        span = max(exon.end for exon in unique) - min(exon.start for exon in unique)
        numbered = sum(1 for exon in unique if exon.number is not None)
        return len(unique), span, numbered

    _transcript_id, selected = sorted(
        by_transcript.items(), key=lambda item: score(item[1]), reverse=True
    )[0]
    return unique_exons(selected)


def exon_to_dict(exon: Exon) -> dict:
    return {
        "start": exon.start,
        "end": exon.end,
        "number": exon.number,
        "id": exon.exon_id,
        "transcriptId": exon.transcript_id,
    }


def search_annotation_genes(
    annotation: AnnotationIndex, query: str, limit: int = 20, flank: int = 10000
) -> list[dict]:
    term = query.strip().lower()
    if not term:
        return []

    limit = max(1, limit)
    flank = max(0, flank)
    matches: list[tuple[int, str, str, int, Gene]] = []
    for gene in annotation.genes:
        name = gene.name or ""
        gene_id = gene.gene_id or ""
        haystacks = [name.lower(), gene_id.lower()]
        rank = search_rank(term, haystacks)
        if rank is None:
            continue
        matches.append((rank, name.lower(), gene.chrom, gene.start, gene))

    matches.sort(key=lambda item: item[:4])
    hits = []
    for _rank, _name, _chrom, _start, gene in matches[:limit]:
        item = gene.to_dict()
        item["region"] = gene_region(gene, flank=flank)
        item["label"] = gene_label(gene)
        hits.append(item)
    return hits


def search_rank(term: str, haystacks: list[str]) -> int | None:
    if any(value == term for value in haystacks):
        return 0
    if any(value.startswith(term) for value in haystacks):
        return 1
    if any(term in value for value in haystacks):
        return 2
    return None


def gene_region(gene: Gene, flank: int = 10000) -> str:
    start = max(1, gene.start - max(0, flank))
    end = gene.end + max(0, flank)
    return f"{gene.chrom}:{start}-{end}"


def gene_label(gene: Gene) -> str:
    return f"{gene.name} ({gene.gene_id}) {gene.chrom}:{gene.start}-{gene.end} {gene.strand}"
