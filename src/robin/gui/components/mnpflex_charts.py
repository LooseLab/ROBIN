"""MNP-Flex rankings and history using the shared classifier chart style."""
from __future__ import annotations

import json
import re
import textwrap
import zlib

from robin.analysis.mnpflex_history import LEVELS, chart_options, valid_score
from robin.gui.components import classification as style
from robin.gui.chart_theme import chart_palette


def display_label(label: str) -> str:
    """Compact presentation only; never use this as a result or series key."""
    label = re.sub(r"\bGlioblastoma\b", "GBM", label, flags=re.IGNORECASE)
    label = re.sub(r"\bIDH[- ]Wildtype\b", "IDH-wt", label, flags=re.IGNORECASE)
    label = re.sub(r"\bIDH[- ]Mutant\b", "IDH-mut", label, flags=re.IGNORECASE)
    return "\n".join(textwrap.wrap(label, width=28, max_lines=3, placeholder="…"))


def _display_formatter(labels) -> str:
    # JSON quoting keeps classifier names out of executable JavaScript.
    mapping = json.dumps({label: display_label(label) for label in labels}, ensure_ascii=True)
    return f"function(name) {{ const labels = {mapping}; return labels[name] ?? name; }}"


def prediction_summary(records: list[dict], level: str) -> str:
    """Full native name and score of the latest reported prediction."""
    title = dict(LEVELS)[level]
    if not records:
        return f"{title} prediction: Not reported"
    latest = max(records, key=lambda item: float(item["timestamp"]))
    prediction = (latest.get("levels") or {}).get(level) or {}
    label = prediction.get("label")
    if not label:
        return f"{title} prediction: Not reported"
    score = valid_score(prediction.get("score"))
    suffix = f" ({score:.2f})" if score is not None else " (score not reported)"
    return f"{title} prediction: {label}{suffix}"


def ranking(records: list[dict], level: str) -> list[tuple[str, float]]:
    """Latest measured scores only; parent-level alternatives are not supplied."""
    if not records:
        return []
    latest = max(records, key=lambda item: float(item["timestamp"]))
    scores = {}
    if level == "molecular_subclass":
        scores = {str(k): s for k, v in (latest.get("subclass_scores") or {}).items()
                  if (s := valid_score(v)) is not None}
    prediction = (latest.get("levels") or {}).get(level) or {}
    score = valid_score(prediction.get("score"))
    if prediction.get("label") and score is not None:
        scores[str(prediction["label"])] = score
    return sorted(scores.items(), key=lambda item: (-item[1], item[0]))[:10]


def classifier_chart_options(records: list[dict], level: str, *, dark=False) -> tuple[dict, dict]:
    """Pair a latest ranking with fractional confidence history."""
    title = f"MNP-Flex {dict(LEVELS)[level]}"
    ranked = ranking(records, level)
    palette = style._CLASS_TUMOUR_PALETTE_DARK if dark else style._CLASS_TUMOUR_PALETTE_LIGHT
    chrome = chart_palette(dark)
    text = chrome["axis"]
    heading = chrome["title"]
    axis = chrome["axis_line"]

    def color(label):
        return palette[(zlib.adler32(label.encode("utf-8", errors="replace")) & 0xFFFFFFFF) % len(palette)]

    tooltip = {"trigger": "axis", "backgroundColor": chrome["tooltip_bg"],
               "borderColor": chrome["tooltip_border"], "borderWidth": 1,
               "textStyle": {"color": chrome["tooltip_text"]}}
    bar = {
        "backgroundColor": "transparent", "animation": False,
        "title": {"text": f"{title} (Top classes)", "left": "center", "top": 8,
                  "textStyle": {"fontSize": 15, "fontWeight": 600, "color": heading}},
        "tooltip": {**tooltip, "axisPointer": {"type": "shadow"},
                    "formatter": "{b}\nScore: {c}"},
        "grid": {"left": "3%", "right": "12%", "bottom": "5%", "top": 60, "containLabel": True},
        "xAxis": {"type": "value", "min": 0, "max": 1, "interval": 0.2,
                  "axisLabel": {"formatter": "{value}", "color": text}},
        "yAxis": {"type": "category", "inverse": True, "data": [name for name, _ in ranked],
                  "triggerEvent": True,
                  "tooltip": {"show": True},
                  "axisLabel": {"fontSize": 11, "color": text, "lineHeight": 14, "interval": 0,
                                ":formatter": _display_formatter(name for name, _ in ranked)}},
        "series": [{"type": "bar", "barWidth": style._BAR_WIDTH_PX,
                    "barMaxWidth": style._BAR_WIDTH_PX + 10,
                    "itemStyle": {"borderRadius": style._BAR_RADIUS},
                    "label": {"show": True, "position": "right", "formatter": "{c}", "color": text},
                    "data": [{"value": round(score, 4), "itemStyle": {"color": chrome["positive"] if index == 0 else color(name)}}
                             for index, (name, score) in enumerate(ranked)]}],
        "media": [{"query": {"maxWidth": 420}, "option": {
            "yAxis": {"axisLabel": {"fontSize": 10}},
            "title": {"textStyle": {"fontSize": 12}},
        }}],
    }
    ts = chart_options(records, level, dark=dark)
    ts["title"] = {"text": f"{title} (scores over time)", "left": "center", "top": 6,
                   "textStyle": {"fontSize": 15, "fontWeight": 600, "color": heading}}
    ts["tooltip"] = {**tooltip,
                     "axisPointer": {"type": "line", "lineStyle": {"color": axis}}}
    ts["legend"] = {"type": "scroll", "orient": "horizontal", "left": 8, "right": 8, "bottom": 0,
                    "itemGap": 12, "itemWidth": 10, "itemHeight": 10,
                    "tooltip": {"show": True},
                    ":formatter": _display_formatter(s["name"] for s in ts["series"]),
                    "textStyle": {"fontSize": 11, "lineHeight": 14, "color": text}}
    ts["grid"] = {"left": "5%", "right": "5%", "bottom": 100, "top": 60, "containLabel": True}
    ts["xAxis"] = {"type": "time", "splitNumber": 4, "axisLabel": {"hideOverlap": True, "color": text}}
    ts["yAxis"] = {"type": "value", "min": 0, "max": 1,
                   "axisLabel": {"formatter": "{value}", "color": text},
                   "splitLine": {"lineStyle": {"type": "dashed", "color": chrome["split"]}}}
    ts.pop("dataZoom", None)
    # Keep legends below the plot at every width, including narrow panels.
    ts["media"] = [{"query": {"maxWidth": 420}, "option": {
        "title": {"textStyle": {"fontSize": 12}},
        "legend": {"textStyle": {"fontSize": 10}},
    }}]
    leader = ranked[0][0] if ranked else None
    for series in ts["series"]:
        name = series["name"]
        leading = name == leader
        hue = chrome["positive"] if leading else color(name)
        series.update({"color": hue, "smooth": True, "symbol": "circle", "showSymbol": len(records) == 1 or level != "molecular_subclass",
                       "z": 10 if leading else 3,
                       "itemStyle": {"color": hue},
                       "lineStyle": {"color": hue, "width": 3.5 if leading else 1.5,
                                     "type": "solid" if leading else "dashed"}})
        series["data"] = [[stamp, value] for stamp, value in series["data"]]
    return bar, ts
