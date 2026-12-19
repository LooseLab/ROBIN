"""Shared scientific chart colours for the ROBIN light and dark interfaces.

Data series retain their meaning across themes. These palettes style the
surrounding plot, reference marks and annotations independently of the shell.
"""

from __future__ import annotations

from typing import Any


def chart_palette(dark: bool) -> dict[str, str]:
    """Return a fresh palette for ECharts and Matplotlib consumers."""
    if dark:
        surface, title, text, muted = "#0f172a", "#f1f5f9", "#e2e8f0", "#94a3b8"
        axis, axis_line = "#cbd5e1", "#64748b"
        split, tooltip_bg, tooltip_border = (
            "rgba(148, 163, 184, 0.38)",
            "rgba(15, 23, 42, 0.96)",
            "#475569",
        )
        tooltip_text, annotation_bg, grid = "#f8fafc", "#15354a", "#334155"
        gain, loss, neutral, positive = "#60a5fa", "#fb7185", "#94a3b8", "#22c55e"
    else:
        surface, title, text, muted = "#ffffff", "#0f172a", "#0f172a", "#475569"
        axis, axis_line = "#1e293b", "#94a3b8"
        split, tooltip_bg, tooltip_border = (
            "rgba(71, 85, 105, 0.33)",
            "rgba(255, 255, 255, 0.98)",
            "#e2e8f0",
        )
        tooltip_text, annotation_bg, grid = "#0f172a", "#e0f2fe", "#cbd5e1"
        gain, loss, neutral, positive = "#007aff", "#ff3b30", "#64748b", "#059669"
    return {
        "surface": surface,
        "title": title,
        "text": text,
        "muted": muted,
        "axis": axis,
        "axis_muted": muted,
        "axis_line": axis_line,
        "split": split,
        "split_line": split,
        "legend": axis,
        "bar_label": text,
        "mark_line": muted,
        "mark_label": axis,
        "axis_pointer": muted,
        "tooltip_bg": tooltip_bg,
        "tooltip_border": tooltip_border,
        "tooltip_text": tooltip_text,
        "annotation_bg": annotation_bg,
        "grid": grid,
        "gain": gain,
        "loss": loss,
        "neutral": neutral,
        "positive": positive,
    }


def apply_matplotlib_theme(fig: Any, dark: bool) -> None:
    """Theme a GUI figure's chrome, retaining scientific line and patch colours."""
    if fig is None:
        return

    from matplotlib.colors import to_rgba

    palette = chart_palette(dark)
    surface = palette["surface"]
    text = palette["text"]
    muted = palette["muted"]

    def rgb(color):
        try:
            return to_rgba(color)[:3]
        except (TypeError, ValueError):
            return None

    light = chart_palette(False)
    midnight = chart_palette(True)
    neutral_colors = {
        rgb(color)
        for color in (
            "black",
            "gray",
            "grey",
            light["text"],
            light["muted"],
            light["axis"],
            midnight["text"],
            midnight["muted"],
            midnight["axis"],
        )
    }
    annotation_colors = {
        rgb("lightblue"),
        rgb(light["annotation_bg"]),
        rgb(midnight["annotation_bg"]),
    }

    def theme_annotation(artist):
        # Retain explicitly coloured scientific labels. Only ordinary neutral
        # text and the information annotation surface are theme-dependent.
        box = artist.get_bbox_patch()
        if box is not None and rgb(box.get_facecolor()) in annotation_colors:
            box.set_facecolor(palette["annotation_bg"])
            box.set_edgecolor(palette["grid"])
            artist.set_color(text)
        elif rgb(artist.get_color()) in neutral_colors:
            artist.set_color(text)

    fig.patch.set_facecolor(surface)
    for ax in fig.get_axes():
        ax.set_facecolor(surface)
        ax.tick_params(colors=muted)
        ax.xaxis.label.set_color(muted)
        ax.yaxis.label.set_color(muted)
        ax.title.set_color(text)
        for spine in ax.spines.values():
            spine.set_color(palette["axis_line"])
        for line in [*ax.get_xgridlines(), *ax.get_ygridlines()]:
            line.set_color(palette["grid"])
        legend = ax.get_legend()
        if legend is not None:
            legend.get_frame().set_facecolor(surface)
            legend.get_frame().set_edgecolor(palette["tooltip_border"])
            for label in legend.get_texts():
                label.set_color(text)
            legend.get_title().set_color(text)
        for annotation in ax.texts:
            theme_annotation(annotation)
    for annotation in fig.texts:
        theme_annotation(annotation)
