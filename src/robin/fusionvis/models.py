from __future__ import annotations

import math
from typing import Any


def build_fusion_model_bundle(
    candidate: dict[str, Any], min_support: int = 2
) -> dict[str, Any]:
    groups = normalized_fusion_groups(candidate.get("evidence", []), candidate)
    raw_models: list[dict[str, Any]] = []

    for group in groups:
        for variant in group["variants"]:
            model = consensus_fusion_model(variant["observations"], variant["tokens"])
            if len(model["parts"]) < 2:
                continue
            oriented = orient_model_by_retained_transcript_side(
                model, variant["tokens"]
            )
            tokens = oriented["tokens"]
            raw_models.append(
                {
                    "key": f"{group['key']}|{fusion_token_key(tokens)}",
                    "label": " -> ".join(
                        f"{token['gene'].get('name', token['gene'].get('id', 'gene'))} "
                        f"{'gene-forward' if token['orientation'] == '+' else 'gene-reverse'}"
                        for token in tokens
                    )
                    + " fusion-forward",
                    "support": unique_read_count(oriented["evidence"]),
                    "parts": oriented["parts"],
                    "evidence": oriented["evidence"],
                    "observations": oriented["observations"],
                }
            )

    merged = merge_redundant_models(raw_models, candidate, min_support=min_support)
    merged = [
        model for model in merged if int(model.get("support") or 0) >= min_support
    ]
    merged.sort(
        key=lambda model: (
            -int(model.get("support") or 0),
            str(model.get("label") or ""),
        )
    )
    for model in merged:
        annotate_model_parts_for_display(model)

    resolved_read_ids = {
        chain[0].get("read")
        for model in merged
        for chain in model.get("evidence", [])
        if chain and isinstance(chain[0], dict) and chain[0].get("read")
    }
    total_read_ids = {
        chain[0].get("read")
        for chain in candidate.get("evidence", [])
        if chain and isinstance(chain[0], dict) and chain[0].get("read")
    }
    total_reads = (
        len(total_read_ids)
        or len(candidate.get("reads", []))
        or int(candidate.get("support") or 0)
    )
    unresolved_read_ids = sorted(total_read_ids - resolved_read_ids)

    return {
        "models": merged,
        "resolvedReads": len(resolved_read_ids),
        "unresolvedReads": max(total_reads - len(resolved_read_ids), 0),
        "unresolvedReadIds": unresolved_read_ids,
        "totalReads": total_reads,
    }


def normalized_fusion_groups(
    chains: list[list[dict[str, Any]]], candidate: dict[str, Any]
) -> list[dict[str, Any]]:
    candidate_genes = {
        candidate["geneA"]["id"]: candidate["geneA"],
        candidate["geneB"]["id"]: candidate["geneB"],
    }
    groups: dict[str, dict[str, Any]] = {}
    for chain in chains:
        junction = primary_junction(chain, candidate_genes)
        if junction is None:
            continue
        canonical = canonical_junction(junction, candidate)
        group = groups.setdefault(canonical["key"], {"chains": [], "variants": {}})
        group["chains"].append(chain)
        variant_tokens = canonical["tokens"]
        variant_key = fusion_token_key(variant_tokens)
        variant = group["variants"].get(variant_key) or {
            "count": 0,
            "tokens": variant_tokens,
            "observations": [],
        }
        variant["count"] += 1
        variant["observations"].append(
            {"chain": chain, "junction": canonical["junction"]}
        )
        group["variants"][variant_key] = variant

    packed: list[dict[str, Any]] = []
    for key, group in groups.items():
        variants = []
        for variant in group["variants"].values():
            variant_support = unique_read_count(
                [entry["chain"] for entry in variant["observations"]]
            )
            variants.append({**variant, "support": variant_support})
        variants.sort(
            key=lambda item: (-int(item["support"]), fusion_token_key(item["tokens"]))
        )
        packed.append({"key": key, "chains": group["chains"], "variants": variants})
    packed.sort(key=lambda item: unique_read_count(item["chains"]), reverse=True)
    return packed


def primary_junction(
    chain: list[dict[str, Any]], candidate_genes: dict[str, dict[str, Any]]
) -> dict[str, Any] | None:
    segments = deduped_candidate_segments(chain, candidate_genes)
    junctions: list[dict[str, Any]] = []
    for left, right in zip(segments, segments[1:]):
        left_gene = left["gene"]
        right_gene = right["gene"]
        if left_gene.get("id") == right_gene.get("id"):
            continue
        junctions.append(
            {
                "left": left,
                "right": right,
                "tokens": [token_from_segment(left), token_from_segment(right)],
                "breakpoints": [
                    breakpoint_at_read_end(left),
                    breakpoint_at_read_start(right),
                ],
                "score": segment_size(left) + segment_size(right),
            }
        )
    if not junctions:
        return None
    junctions.sort(key=lambda item: item["score"], reverse=True)
    return junctions[0]


def deduped_candidate_segments(
    chain: list[dict[str, Any]], candidate_genes: dict[str, dict[str, Any]]
) -> list[dict[str, Any]]:
    segments: list[dict[str, Any]] = []
    seen: set[str] = set()
    ordered = sorted(chain, key=lambda item: int(item.get("queryStart") or 0))
    for item in ordered:
        item_gene = item.get("gene") or {}
        gene = candidate_genes.get(item_gene.get("id"))
        if not gene:
            continue
        key = f"{gene['id']}:{item.get('start')}:{item.get('end')}:{item.get('strand')}"
        if key in seen:
            continue
        seen.add(key)
        segment = dict(item)
        segment["gene"] = gene
        segments.append(segment)
    return segments


def token_from_segment(segment: dict[str, Any]) -> dict[str, Any]:
    gene = segment["gene"]
    orientation = "+" if segment.get("strand") == gene.get("strand") else "-"
    return {"gene": gene, "orientation": orientation}


def breakpoint_at_read_end(segment: dict[str, Any]) -> int:
    return (
        int(segment.get("end") or 0)
        if segment.get("strand") == "+"
        else int(segment.get("start") or 0)
    )


def breakpoint_at_read_start(segment: dict[str, Any]) -> int:
    return (
        int(segment.get("start") or 0)
        if segment.get("strand") == "+"
        else int(segment.get("end") or 0)
    )


def canonical_junction(
    junction: dict[str, Any], candidate: dict[str, Any]
) -> dict[str, Any]:
    opposite_gene_strands = (
        bool(candidate["geneA"].get("strand"))
        and bool(candidate["geneB"].get("strand"))
        and candidate["geneA"].get("strand") != candidate["geneB"].get("strand")
    )
    if opposite_gene_strands:
        grouping_views = [
            oriented_junction(junction, reverse=False, flip=False),
            oriented_junction(junction, reverse=True, flip=True),
        ]
        display_views = grouping_views
    else:
        grouping_views = [
            oriented_junction(junction, reverse=False, flip=False),
            oriented_junction(junction, reverse=True, flip=False),
        ]
        display_views = grouping_views + [
            oriented_junction(junction, reverse=False, flip=True),
            oriented_junction(junction, reverse=True, flip=True),
        ]
    folded_key = sorted(view["key"] for view in grouping_views)[0]
    preferred = preferred_display_junction(display_views, candidate)
    return {**preferred, "key": folded_key}


def oriented_junction(
    junction: dict[str, Any], reverse: bool = False, flip: bool = False
) -> dict[str, Any]:
    base_tokens = (
        list(reversed(junction["tokens"])) if reverse else list(junction["tokens"])
    )
    if flip:
        tokens = [
            {
                "gene": token["gene"],
                "orientation": flip_orientation(token["orientation"]),
            }
            for token in base_tokens
        ]
    else:
        tokens = base_tokens
    breakpoints = (
        list(reversed(junction["breakpoints"]))
        if reverse
        else list(junction["breakpoints"])
    )
    if reverse:
        oriented = {
            "left": junction["right"],
            "right": junction["left"],
            "tokens": tokens,
            "breakpoints": breakpoints,
            "score": junction["score"],
        }
    else:
        oriented = {**junction, "tokens": tokens}
    return {
        "key": junction_key(tokens, breakpoints),
        "tokens": tokens,
        "junction": oriented,
    }


def preferred_display_junction(
    views: list[dict[str, Any]], candidate: dict[str, Any]
) -> dict[str, Any]:
    ranked = sorted(
        views,
        key=lambda view: (-display_order_score(view["tokens"], candidate), view["key"]),
    )
    return ranked[0]


def display_order_score(tokens: list[dict[str, Any]], candidate: dict[str, Any]) -> int:
    opposite_gene_strands = (
        bool(candidate["geneA"].get("strand"))
        and bool(candidate["geneB"].get("strand"))
        and candidate["geneA"].get("strand") != candidate["geneB"].get("strand")
    )
    forward_count = sum(1 for token in tokens if token.get("orientation") == "+")
    first_forward = 1 if tokens and tokens[0].get("orientation") == "+" else 0
    gene_a_id = candidate["geneA"]["id"]
    gene_b_id = candidate["geneB"]["id"]
    if opposite_gene_strands:
        if (
            len(tokens) >= 2
            and tokens[0]["gene"]["id"] == gene_b_id
            and tokens[1]["gene"]["id"] == gene_a_id
        ):
            return 30 + forward_count + first_forward
        if (
            len(tokens) >= 2
            and tokens[0]["gene"]["id"] == gene_a_id
            and tokens[1]["gene"]["id"] == gene_b_id
        ):
            return 20 + forward_count + first_forward
    if (
        len(tokens) >= 2
        and tokens[0]["gene"]["id"] == gene_a_id
        and tokens[1]["gene"]["id"] == gene_b_id
    ):
        return 20 + forward_count + first_forward
    if tokens and tokens[0]["gene"]["id"] == gene_a_id:
        return 10 + forward_count
    return forward_count


def flip_orientation(orientation: str) -> str:
    return "-" if orientation == "+" else "+"


def junction_key(tokens: list[dict[str, Any]], breakpoints: list[int]) -> str:
    return ">".join(
        f"{token['gene']['id']}:{token['orientation']}:{breakpoint_bin(breakpoints[index])}"
        for index, token in enumerate(tokens)
    )


def breakpoint_bin(position: int) -> int:
    value = float(position or 0)
    return int(math.floor((value / 1000.0) + 0.5) * 1000)


def fusion_token_key(tokens: list[dict[str, Any]]) -> str:
    return ">".join(f"{token['gene']['id']}:{token['orientation']}" for token in tokens)


def consensus_fusion_model(
    observations: list[dict[str, Any]], tokens: list[dict[str, Any]]
) -> dict[str, Any]:
    model_parts: dict[str, dict[str, Any]] = {}
    evidence: list[list[dict[str, Any]]] = []
    selected_observations: list[dict[str, Any]] = []

    for observation in observations:
        chain = observation.get("chain") or []
        parts = fusion_parts_for_observation(observation, tokens)
        if len(parts) != 2:
            continue
        evidence.append(chain)
        selected_observations.append({"chain": chain, "parts": parts})
        for part in parts:
            gene = part.get("gene") or {}
            gene_id = gene.get("id")
            orientation = part.get("orientation")
            if not gene_id or orientation not in {"+", "-"}:
                continue
            key = f"{gene_id}:{orientation}"
            model_parts[key] = (
                merge_fusion_parts(model_parts[key], part)
                if key in model_parts
                else part
            )

    parts = [
        model_parts[token_key(token)]
        for token in tokens
        if token_key(token) in model_parts
    ]
    return {"parts": parts, "evidence": evidence, "observations": selected_observations}


def fusion_parts_for_observation(
    observation: dict[str, Any], tokens: list[dict[str, Any]]
) -> list[dict[str, Any]]:
    if len(tokens) < 2:
        return []
    junction = observation.get("junction") or {}
    left_part = part_from_junction_segment(junction.get("left"), tokens[0])
    right_part = part_from_junction_segment(junction.get("right"), tokens[1])
    if left_part and right_part:
        return [left_part, right_part]
    return fusion_parts_for_chain(observation.get("chain") or [], tokens)


def part_from_junction_segment(
    segment: dict[str, Any] | None, token: dict[str, Any]
) -> dict[str, Any] | None:
    if not segment:
        return None
    gene = token.get("gene") or {}
    segment_gene = segment.get("gene") or {}
    if segment_gene.get("id") != gene.get("id"):
        return None
    part = dict(segment)
    part["gene"] = gene
    part["strand"] = effective_strand(gene.get("strand"), token.get("orientation"))
    part["segmentStrand"] = segment.get("strand")
    part["orientation"] = token.get("orientation")
    part["exons"] = segment.get("exons") or []
    return part


def fusion_parts_for_chain(
    chain: list[dict[str, Any]], tokens: list[dict[str, Any]]
) -> list[dict[str, Any]]:
    parts = []
    for token in tokens:
        gene = token.get("gene")
        if not gene:
            continue
        part = fusion_part_for_gene(chain, gene, token.get("orientation"))
        if part:
            parts.append(part)
    return parts


def fusion_part_for_gene(
    chain: list[dict[str, Any]],
    gene: dict[str, Any],
    model_orientation: str | None = None,
) -> dict[str, Any] | None:
    matches = [
        item for item in chain if (item.get("gene") or {}).get("id") == gene.get("id")
    ]
    if not matches:
        return None
    matches.sort(key=segment_size, reverse=True)
    top = matches[0]
    orientation = model_orientation or (
        "+" if top.get("strand") == gene.get("strand") else "-"
    )
    part = dict(top)
    part["gene"] = gene
    part["strand"] = effective_strand(gene.get("strand"), orientation)
    part["segmentStrand"] = top.get("strand")
    part["orientation"] = orientation
    part["exons"] = merge_exons(*[(item.get("exons") or []) for item in matches])
    return part


def token_key(token: dict[str, Any]) -> str:
    return f"{token['gene']['id']}:{token['orientation']}"


def effective_strand(gene_strand: str | None, orientation: str | None) -> str:
    strand = gene_strand if gene_strand in {"+", "-"} else "+"
    if orientation == "+":
        return strand
    return "-" if strand == "+" else "+"


def merge_fusion_parts(left: dict[str, Any], right: dict[str, Any]) -> dict[str, Any]:
    left_start = int(left.get("start") or right.get("start") or 0)
    right_start = int(right.get("start") or left.get("start") or 0)
    left_end = int(left.get("end") or right.get("end") or left_start)
    right_end = int(right.get("end") or left.get("end") or right_start)
    left_query_start = int(left.get("queryStart") or right.get("queryStart") or 0)
    right_query_start = int(right.get("queryStart") or left.get("queryStart") or 0)
    left_query_end = int(
        left.get("queryEnd") or right.get("queryEnd") or left_query_start
    )
    right_query_end = int(
        right.get("queryEnd") or left.get("queryEnd") or right_query_start
    )
    merged = {
        **left,
        "start": min(left_start, right_start),
        "end": max(left_end, right_end),
        "queryStart": min(left_query_start, right_query_start),
        "queryEnd": max(left_query_end, right_query_end),
        "strand": left.get("strand"),
        "mapq": max(int(left.get("mapq") or 0), int(right.get("mapq") or 0)),
        "source": f"{left.get('source') or 'alignment'} + {right.get('source') or 'alignment'}",
        "exons": merge_exons(left.get("exons") or [], right.get("exons") or []),
    }
    return merged


def merge_exons(*groups: list[dict[str, Any]]) -> list[dict[str, Any]]:
    seen: set[str] = set()
    merged: list[dict[str, Any]] = []
    for exon in [item for group in groups for item in group]:
        key = exon_key(exon)
        if key in seen:
            continue
        seen.add(key)
        merged.append(exon)
    merged.sort(key=lambda exon: int(exon.get("start") or 0))
    return merged


def exon_key(exon: dict[str, Any]) -> str:
    return f"{exon.get('start')}-{exon.get('end')}"


def orient_model_by_retained_transcript_side(
    model: dict[str, Any], tokens: list[dict[str, Any]]
) -> dict[str, Any]:
    parts = list(model.get("parts", []))
    if len(parts) != 2 or len(tokens) != 2:
        return {**model, "tokens": tokens}
    if all(part.get("orientation") == "-" for part in parts):
        return {
            **model,
            "parts": [parts[1], parts[0]],
            "tokens": [tokens[1], tokens[0]],
        }
    sides = [retained_transcript_side(part) for part in parts]
    if sides[0] != "five-prime" and sides[1] == "five-prime":
        return {
            **model,
            "parts": [parts[1], parts[0]],
            "tokens": [tokens[1], tokens[0]],
        }
    return {**model, "tokens": tokens}


def retained_transcript_side(part: dict[str, Any]) -> str:
    gene = part.get("gene") or {}
    gene_start = gene.get("start")
    gene_end = gene.get("end")
    if gene_start is None or gene_end is None:
        return "unknown"
    gene_start_i = int(gene_start)
    gene_end_i = int(gene_end)
    part_start = int(part.get("start") or gene_start_i)
    part_end = int(part.get("end") or gene_end_i)
    center = (max(part_start, gene_start_i) + min(part_end, gene_end_i)) / 2
    model_strand = part.get("strand") or gene.get("strand")
    five_prime = gene_end_i if model_strand == "-" else gene_start_i
    three_prime = gene_start_i if model_strand == "-" else gene_end_i
    return (
        "five-prime"
        if abs(center - five_prime) <= abs(center - three_prime)
        else "three-prime"
    )


def merge_redundant_models(
    models: list[dict[str, Any]], candidate: dict[str, Any], min_support: int
) -> list[dict[str, Any]]:
    merged: list[dict[str, Any]] = []
    opposite_gene_strands = (
        bool(candidate["geneA"].get("strand"))
        and bool(candidate["geneB"].get("strand"))
        and candidate["geneA"].get("strand") != candidate["geneB"].get("strand")
    )
    for model in sorted(
        models, key=lambda item: int(item.get("support") or 0), reverse=True
    ):
        existing = next(
            (
                item
                for item in merged
                if (
                    (
                        item.get("key") == model.get("key")
                        and model_is_subset(model, item)
                    )
                    or (
                        (
                            opposite_gene_strands
                            or int(item.get("support") or 0) >= min_support
                            or int(model.get("support") or 0) >= min_support
                        )
                        and model_is_subset_by_gene(model, item)
                    )
                    or model_is_complementary_subset(model, item, candidate)
                )
            ),
            None,
        )
        if existing is None:
            merged.append(dict(model))
            continue
        updated_parts = []
        for part in existing.get("parts", []):
            part_gene_id = (part.get("gene") or {}).get("id")
            matching = next(
                (
                    candidate_part
                    for candidate_part in model.get("parts", [])
                    if (candidate_part.get("gene") or {}).get("id") == part_gene_id
                ),
                None,
            )
            updated_parts.append(
                merge_fusion_parts(part, matching) if matching else part
            )
        existing["parts"] = updated_parts
        existing["evidence"] = unique_chains(
            [*existing.get("evidence", []), *model.get("evidence", [])]
        )
        existing["observations"] = unique_observations(
            [*existing.get("observations", []), *model.get("observations", [])]
        )
        existing["support"] = unique_read_count(existing.get("evidence", []))
    return merged


def model_is_complementary_subset(
    candidate_model: dict[str, Any],
    reference_model: dict[str, Any],
    candidate: dict[str, Any],
) -> bool:
    opposite_gene_strands = (
        bool(candidate["geneA"].get("strand"))
        and bool(candidate["geneB"].get("strand"))
        and candidate["geneA"].get("strand") != candidate["geneB"].get("strand")
    )
    if not opposite_gene_strands:
        return False
    candidate_parts = candidate_model.get("parts", [])
    reference_parts = reference_model.get("parts", [])
    if len(candidate_parts) != len(reference_parts):
        return False
    for left, right in zip(candidate_parts, reference_parts):
        if (left.get("gene") or {}).get("id") != (right.get("gene") or {}).get("id"):
            return False
        if left.get("orientation") == right.get("orientation"):
            return False
    flipped_reference = {
        **reference_model,
        "parts": [
            {**part, "orientation": flip_orientation(part.get("orientation", "+"))}
            for part in reference_parts
        ],
    }
    return model_is_subset(candidate_model, flipped_reference)


def model_is_subset(
    candidate_model: dict[str, Any],
    reference_model: dict[str, Any],
    tolerance: int = 2500,
) -> bool:
    candidate_parts = candidate_model.get("parts", [])
    reference_parts = reference_model.get("parts", [])
    if len(candidate_parts) != len(reference_parts):
        return False
    for left, right in zip(candidate_parts, reference_parts):
        if (left.get("gene") or {}).get("id") != (right.get("gene") or {}).get("id"):
            return False
        if left.get("orientation") != right.get("orientation"):
            return False
        left_start = int(left.get("start") or 0)
        right_start = int(right.get("start") or 0)
        left_end = int(left.get("end") or left_start)
        right_end = int(right.get("end") or right_start)
        if left_start < right_start - tolerance or left_end > right_end + tolerance:
            return False
    return True


def model_is_subset_by_gene(
    candidate_model: dict[str, Any],
    reference_model: dict[str, Any],
    tolerance: int = 2500,
) -> bool:
    candidate_parts = candidate_model.get("parts", [])
    reference_parts = reference_model.get("parts", [])
    if len(candidate_parts) != len(reference_parts):
        return False
    for left in candidate_parts:
        left_gene_id = (left.get("gene") or {}).get("id")
        left_orientation = left.get("orientation")
        right = next(
            (
                part
                for part in reference_parts
                if (part.get("gene") or {}).get("id") == left_gene_id
                and part.get("orientation") == left_orientation
            ),
            None,
        )
        if right is None:
            return False
        left_start = int(left.get("start") or 0)
        right_start = int(right.get("start") or 0)
        left_end = int(left.get("end") or left_start)
        right_end = int(right.get("end") or right_start)
        if left_start < right_start - tolerance or left_end > right_end + tolerance:
            return False
    return True


def unique_chains(chains: list[list[dict[str, Any]]]) -> list[list[dict[str, Any]]]:
    seen: set[str] = set()
    unique: list[list[dict[str, Any]]] = []
    for chain in chains:
        read = chain[0].get("read") if chain else None
        if not read or read in seen:
            continue
        seen.add(read)
        unique.append(chain)
    return unique


def unique_observations(observations: list[dict[str, Any]]) -> list[dict[str, Any]]:
    seen: set[str] = set()
    unique: list[dict[str, Any]] = []
    for observation in observations:
        chain = observation.get("chain") or []
        read = chain[0].get("read") if chain else None
        if not read or read in seen:
            continue
        seen.add(read)
        unique.append(observation)
    return unique


def unique_read_count(chains: list[list[dict[str, Any]]]) -> int:
    return len(
        {chain[0].get("read") for chain in chains if chain and chain[0].get("read")}
    )


def segment_size(segment: dict[str, Any]) -> int:
    return max(
        int(segment.get("queryEnd") or 0) - int(segment.get("queryStart") or 0), 0
    )


def annotate_model_parts_for_display(model: dict[str, Any]) -> None:
    parts = model.get("parts", [])
    part_count = len(parts)
    for index, part in enumerate(parts):
        product_exons = retained_exons_for_product_part(part, index, part_count)
        part["productExons"] = product_exons
        part["retainedExons"] = product_exons


def retained_exons_for_product_part(
    part: dict[str, Any], _index: int, _part_count: int
) -> list[dict[str, Any]]:
    gene = part.get("gene") or {}
    source_exons = dominant_transcript_exons(
        (gene.get("exons") or part.get("exons") or [])
    )
    if not source_exons:
        return product_ordered_exons(part.get("exons") or [], part)
    part_start = int(part.get("start") or 0)
    part_end = int(part.get("end") or part_start)
    if part_start > part_end:
        part_start, part_end = part_end, part_start
    retained = [
        exon
        for exon in source_exons
        if interval_overlap(
            int(exon.get("start") or 0),
            int(exon.get("end") or 0),
            part_start,
            part_end,
        )
        > 0
    ]
    if retained:
        return product_ordered_exons(retained, part)
    return product_ordered_exons(part.get("exons") or [], part)


def product_ordered_exons(
    exons: list[dict[str, Any]], part: dict[str, Any]
) -> list[dict[str, Any]]:
    items = dominant_transcript_exons(exons)
    return sorted(items, key=lambda exon: exon_sort_key_for_part(exon, part))


def exon_sort_key_for_part(
    exon: dict[str, Any], part: dict[str, Any]
) -> tuple[int, int]:
    strand = ((part.get("gene") or {}).get("strand")) or part.get("strand") or "+"
    start = int(exon.get("start") or 0)
    end = int(exon.get("end") or start)
    if strand == "-":
        return (-end, -start)
    return (start, end)


def dominant_transcript_exons(exons: list[dict[str, Any]]) -> list[dict[str, Any]]:
    if not exons:
        return []
    by_transcript: dict[str, list[dict[str, Any]]] = {}
    unassigned: list[dict[str, Any]] = []
    for exon in exons:
        transcript_id = str(exon.get("transcriptId") or "")
        if not transcript_id:
            unassigned.append(exon)
            continue
        by_transcript.setdefault(transcript_id, []).append(exon)
    if not by_transcript:
        return exons

    def transcript_score(items: list[dict[str, Any]]) -> tuple[int, int]:
        return (unique_exon_count(items), exon_group_span(items))

    selected = sorted(by_transcript.values(), key=transcript_score, reverse=True)[0]
    return selected


def unique_exon_count(exons: list[dict[str, Any]]) -> int:
    keys = {
        f"{int(exon.get('start') or 0)}-{int(exon.get('end') or 0)}" for exon in exons
    }
    return len(keys)


def exon_group_span(exons: list[dict[str, Any]]) -> int:
    if not exons:
        return 0
    starts = [int(exon.get("start") or 0) for exon in exons]
    ends = [int(exon.get("end") or 0) for exon in exons]
    return max(ends) - min(starts)


def interval_overlap(start_a: int, end_a: int, start_b: int, end_b: int) -> int:
    return max(0, min(end_a, end_b) - max(start_a, start_b) + 1)
