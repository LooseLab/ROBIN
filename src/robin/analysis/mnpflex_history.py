"""History records and ECharts options for MNP-Flex's four native levels."""

from __future__ import annotations

import json
import logging
import math
from pathlib import Path
from typing import Any
import zlib

from robin.analysis.mnpflex_hierarchy import (
    best_mnpflex_hierarchy_path,
    iter_mnpflex_hierarchy_nodes,
)

HISTORY_FILENAME = "mnpflex_history.jsonl"
LEVELS = (
    ("molecular_subclass", "Subclass"),
    ("molecular_class", "Class"),
    ("molecular_family", "Family"),
    ("molecular_superfamily", "Superfamily"),
)
_DARK_COLORS = (
    "#38bdf8",
    "#a78bfa",
    "#fb923c",
    "#f472b6",
    "#2dd4bf",
    "#eab308",
    "#818cf8",
    "#c084fc",
)
_COLORS = (
    "#0369a1",
    "#6d28d9",
    "#c2410c",
    "#be185d",
    "#0f766e",
    "#a16207",
    "#4338ca",
    "#7e22ce",
)


def valid_score(value: Any) -> float | None:
    try:
        result = float(value)
        return result if math.isfinite(result) and 0 <= result <= 1 else None
    except (ValueError, TypeError):
        return None


def _finite_json(value: Any):
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {key: _finite_json(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_finite_json(item) for item in value]
    return value


def history_record(summary: dict, *, timestamp_ms: float, run_mode: str) -> dict:
    classifier = summary.get("classifier_summary") or {}
    levels = {key: {"label": "", "score": None} for key, _ in LEVELS}
    predictions = classifier.get("hierarchy_predictions") or {}
    # Older/API summaries can carry the same scores in the hierarchy tree.
    nodes = classifier.get("summary_hierarchical") or []
    _, path = best_mnpflex_hierarchy_path(nodes)
    depth_keys = [key for key, _ in reversed(LEVELS)]
    for depth, breadcrumb, node in iter_mnpflex_hierarchy_nodes(nodes):
        if depth < 4 and breadcrumb == path[: depth + 1]:
            levels[depth_keys[depth]] = {
                "label": str(node.get("group") or ""),
                "score": valid_score(node.get("score")),
            }
    for key, _ in LEVELS:
        native = predictions.get(key)
        if isinstance(native, dict):
            levels[key] = {
                "label": str(native.get("label") or ""),
                "score": valid_score(native.get("score")),
            }
    subclass_scores = {}
    for item in classifier.get("scores") or []:
        ref = item.get("reference_group") or {}
        label = ref.get("molecular_subclass") or ref.get("name")
        score = valid_score(item.get("score"))
        if label and score is not None:
            subclass_scores[str(label)] = score
    return {
        "schema_version": 1,
        "timestamp": timestamp_ms,
        "run_mode": run_mode,
        "backend": summary.get("source"),
        "levels": levels,
        "subclass_scores": subclass_scores,
        "classifier": classifier.get("classifier") or {},
        "qc": _finite_json(summary.get("qc") or {}),
    }


def read_history(sample_dir: Path) -> list[dict]:
    path = sample_dir / HISTORY_FILENAME
    records = []
    try:
        with path.open(encoding="utf-8") as handle:
            for line in handle:
                try:
                    record = json.loads(line)
                    stamp = float(record["timestamp"])
                    if (
                        math.isfinite(stamp)
                        and stamp >= 0
                        and isinstance(record.get("levels"), dict)
                    ):
                        record["timestamp"] = stamp
                        records.append(record)
                except (ValueError, TypeError, KeyError):
                    # A reader can observe a partial final append; retry next refresh.
                    continue
    except FileNotFoundError:
        return []
    except OSError as exc:
        logging.getLogger(__name__).warning("Could not read MNP-Flex history: %s", exc)
    return sorted(records, key=lambda item: float(item["timestamp"]))


def chart_options(records: list[dict], level: str, *, dark: bool = False) -> dict:
    if level not in dict(LEVELS):
        raise ValueError(f"Unknown MNP-Flex hierarchy level: {level}")
    records = sorted(records, key=lambda item: float(item["timestamp"]))
    labels = {
        str(item.get("levels", {}).get(level, {}).get("label") or "")
        for item in records
    }
    labels.discard("")
    if level == "molecular_subclass" and records:
        latest = records[-1].get("subclass_scores") or {}
        labels.update(sorted(latest, key=lambda key: latest[key], reverse=True)[:5])
    series = []
    for label in sorted(labels):
        points = []
        for item in records:
            prediction = (item.get("levels") or {}).get(level) or {}
            score = (
                prediction.get("score") if prediction.get("label") == label else None
            )
            if level == "molecular_subclass":
                calibrated = (item.get("subclass_scores") or {}).get(label)
                if prediction.get("label") != label or valid_score(score) is None:
                    score = calibrated
            points.append([item["timestamp"], valid_score(score)])
        palette = _DARK_COLORS if dark else _COLORS
        color = palette[zlib.crc32(label.encode()) % len(palette)]
        series.append(
            {
                "id": label,
                "name": label,
                "type": "line",
                "data": points,
                "connectNulls": False,
                "smooth": False,
                "showSymbol": True,
                "symbolSize": 5,
                "sampling": "lttb",
                "itemStyle": {"color": color},
                "lineStyle": {"color": color, "width": 2},
            }
        )
    text = "#e2e8f0" if dark else "#334155"
    return {
        "backgroundColor": "transparent",
        "animation": False,
        "title": {
            "text": dict(LEVELS)[level],
            "left": "center",
            "textStyle": {"fontSize": 15, "color": text},
        },
        "tooltip": {"trigger": "axis", "renderMode": "richText"},
        "legend": {"type": "scroll", "bottom": 0, "textStyle": {"color": text}},
        "grid": {
            "left": 45,
            "right": 20,
            "top": 50,
            "bottom": 100,
            "containLabel": True,
        },
        "xAxis": {
            "type": "time",
            "name": "Result time",
            "nameLocation": "middle",
            "nameGap": 28,
            "axisLabel": {"hideOverlap": True, "color": text},
            "nameTextStyle": {"color": text},
        },
        "yAxis": {
            "type": "value",
            "min": 0,
            "max": 1,
            "name": "Score",
            "axisLabel": {"color": text},
            "nameTextStyle": {"color": text},
        },
        "dataZoom": [
            {"type": "inside"},
            {"type": "slider", "bottom": 45, "height": 18},
        ],
        "series": series,
    }
