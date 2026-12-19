from __future__ import annotations

import asyncio
from pathlib import Path
from typing import Any, Dict, List, Optional
import base64
import json
import logging
import queue
import threading
import time

try:
    from nicegui import ui
except ImportError:  # pragma: no cover
    ui = None

from robin.analysis.mnpflex_bed import (
    build_subset_bed_from_parquet,
)
from robin.analysis.mnpflex_history import LEVELS, history_record, read_history
from robin.gui.components.mnpflex_charts import classifier_chart_options, prediction_summary
from robin.analysis.mnpflex_config import load_mnpflex_config
from robin.analysis.mnpflex_results import workflow_manages_mnpflex
from robin.analysis.mnpflex_docker import (
    format_mnpflex_runtime_error,
    hierarchy_aggregate_display,
)
from robin.analysis.mnpflex_hierarchy import (
    format_mnpflex_hierarchy_score,
    mnpflex_hierarchy_has_content,
)
from robin.analysis.mnpflex_eligibility import (
    sample_ready_for_mnpflex_auto_run_from_dir,
)
from robin.analysis.mnpflex_runner import preflight_mnpflex_runtime, run_mnpflex_analysis
from robin.gui.theme import (
    styled_table, client_timer, stop_timer, get_user_dark_mode,
    register_theme_sync_callback,
)


def add_mnpflex_section(launcher: Any, sample_dir: Path, sample_id: str) -> None:
    """Display and refresh MNP-Flex results for the sample."""
    if ui is None:
        return
    mnpflex_config = load_mnpflex_config()
    analysis_available = (
        mnpflex_config.is_enabled() and mnpflex_config.validation_error() is None
    )
    analysis_config_error = mnpflex_config.validation_error()

    state: Dict[str, Any] = {
        "running": False,
        "building_bed": False,
        "last_error": "",
        "last_updated": None,
        "auto_fetch_attempted": False,
        "bed_build_queue": queue.Queue(),
    }

    def _find_results_dir() -> Optional[Path]:
        candidates = [
            sample_dir / f"mnpflex_results_{sample_id}",
            sample_dir / "mnpflex_results",
            sample_dir,
        ]
        for candidate in candidates:
            if (candidate / "bundle_summary.json").exists():
                return candidate
        for candidate in sorted(sample_dir.glob("mnpflex_results_*")):
            if (candidate / "bundle_summary.json").exists():
                return candidate
        return None

    def _build_subset_bed_from_parquet_local() -> Path:
        return build_subset_bed_from_parquet(sample_dir, sample_id)

    def _read_image_base64(path: Path) -> Optional[str]:
        if not path.exists():
            return None
        try:
            encoded = base64.b64encode(path.read_bytes()).decode("ascii")
            return f"data:image/png;base64,{encoded}"
        except Exception:
            logging.exception(f"[MNPFlex] Failed to load image: {path}")
            return None

    def _execute_mnpflex_analysis(output_dir: Path) -> None:
        run_mnpflex_analysis(
            sample_dir=sample_dir,
            sample_id=sample_id,
            output_dir=output_dir,
            config=mnpflex_config,
        )

    with ui.element("div").classes("classification-insight-shell w-full min-w-0").props(
        "id=mnpflex-results"
    ):
        ui.label("MNP-Flex results").classes(
            "classification-insight-heading text-headline-small"
        )
        with ui.column().classes("w-full min-w-0 gap-3"):
            with ui.row().classes("mnpflex-notice"):
                ui.icon("schedule", size="sm").classes(
                    "mnpflex-notice-icon mt-0.5"
                )
                ui.label(
                    "Live MNP-Flex predictions update as data accumulate; early results are provisional. "
                    if workflow_manages_mnpflex(sample_dir, getattr(launcher, "workflow_steps", [])) else
                    "MNP-Flex is recommended only after at least 12 hours of "
                    "sequencing data have been generated for this sample."
                ).classes("mnpflex-notice-text")

            with ui.row().classes(
                "w-full justify-between items-start gap-3 flex-wrap"
            ):
                with ui.column().classes("gap-1 min-w-0"):
                    last_updated_label = ui.label("Last updated: --").classes(
                        "classification-insight-meta"
                    )
                    backend_label = ui.label(
                        f"Backend: {mnpflex_config.describe_backend()}"
                    ).classes("classification-insight-meta")
                    if analysis_config_error:
                        backend_label.set_text(
                            f"Backend: {mnpflex_config.describe_backend()} "
                            f"({analysis_config_error})"
                        )
                with ui.row().classes("items-center gap-2 flex-shrink-0"):
                    status_badge = ui.badge("Idle").classes(
                        "mnpflex-toolbar-badge mnpflex-toolbar-badge--idle"
                    )
                    error_label = ui.label("").classes("mnpflex-error-text")

            with ui.row().classes("w-full items-center gap-3 flex-wrap"):
                fetch_button = ui.button(
                    "Run MNP-Flex analysis", color="primary"
                ).props("no-caps dense")
                if not analysis_available:
                    fetch_button.set_visibility(False)
                build_button = ui.button("Generate MNP-Flex subset BED").props(
                    "outline no-caps dense"
                )
                empty_state_label = ui.label(
                    "No MNP-Flex results yet. Run the analysis to populate results."
                    if analysis_available
                    else (
                        "MNP-Flex analysis is not configured. Set MNPFLEX_BACKEND and "
                        "the required local, Docker or API settings to enable runs."
                    )
                ).classes("classification-insight-foot")

        results_container = ui.column().classes("w-full min-w-0")
        with results_container:
            with ui.element("div").classes("classification-insight-card w-full min-w-0"):
                with ui.column().classes("w-full gap-2 p-2 md:p-3"):
                    with ui.row().classes("items-center gap-2 min-w-0"):
                        ui.icon("psychology").classes("classification-insight-icon")
                        ui.label("Classifier").classes(
                            "classification-insight-model flex-1 min-w-0"
                        )
                    classifier_name = ui.label("Classifier: --").classes(
                        "classification-insight-meta"
                    )
                    classifier_version = ui.label("Version: --").classes(
                        "classification-insight-meta"
                    )
                    classifier_type = ui.label("Type: --").classes(
                        "classification-insight-meta"
                    )
            with ui.element("div").classes("classification-insight-card w-full min-w-0"):
                with ui.column().classes("w-full gap-2 p-2 md:p-3"):
                    with ui.row().classes("items-center gap-2 min-w-0"):
                        ui.icon("account_tree").classes("classification-insight-icon")
                        ui.label("Classifier prediction").classes(
                            "classification-insight-model flex-1 min-w-0"
                        )
                    hierarchy_tree_container = ui.element("div").classes(
                        "mnpflex-hierarchy-tree w-full min-w-0"
                    )
                with ui.row().classes(
                    "w-full items-center gap-2 mt-4 flex-wrap"
                ):
                    ui.label("Top path").classes("classification-insight-meta")
                    top_path_badge = ui.badge("--").classes(
                        "mnpflex-score-badge mnpflex-score-badge--neutral"
                    )
                top_path_value = ui.label("--").classes(
                    "classification-insight-foot w-full leading-relaxed"
                )
                no_classification_notice = ui.row().classes("mnpflex-notice")
                with no_classification_notice:
                    ui.icon("warning", size="sm").classes("mnpflex-notice-icon mt-0.5")
                    ui.label(
                        "This is not a confirmed classification. No hierarchical summary is available from the classifier. Information on the top 10 classifications returned can be viewed below."
                    ).classes("mnpflex-notice-text")
                no_classification_notice.set_visibility(False)
                main_aggregates_section = ui.column().classes("w-full mt-3 gap-2")
                with main_aggregates_section:
                    ui.label("Hierarchy aggregates (top entry)").classes(
                        "classification-insight-meta"
                    )
                    main_aggregates_container = ui.element("div").classes(
                        "classification-insight-grid w-full"
                    )
                    with main_aggregates_container:
                        with ui.element("div").classes(
                            "classification-insight-card w-full min-w-0"
                        ):
                            with ui.column().classes("gap-2 p-3 md:p-4"):
                                ui.label("Subclass").classes("classification-insight-model")
                                agg_subclass_name = ui.label("--").classes(
                                    "classification-insight-result text-sm"
                                )
                                agg_subclass_badge = ui.badge("--").classes(
                                    "mnpflex-score-badge mnpflex-score-badge--neutral"
                                )
                        with ui.element("div").classes(
                            "classification-insight-card w-full min-w-0"
                        ):
                            with ui.column().classes("gap-2 p-3 md:p-4"):
                                ui.label("Class").classes("classification-insight-model")
                                agg_class_name = ui.label("--").classes(
                                    "classification-insight-result text-sm"
                                )
                                agg_class_badge = ui.badge("--").classes(
                                    "mnpflex-score-badge mnpflex-score-badge--neutral"
                                )
                        with ui.element("div").classes(
                            "classification-insight-card w-full min-w-0"
                        ):
                            with ui.column().classes("gap-2 p-3 md:p-4"):
                                ui.label("Family").classes("classification-insight-model")
                                agg_family_name = ui.label("--").classes(
                                    "classification-insight-result text-sm"
                                )
                                agg_family_badge = ui.badge("--").classes(
                                    "mnpflex-score-badge mnpflex-score-badge--neutral"
                                )
                        with ui.element("div").classes(
                            "classification-insight-card w-full min-w-0"
                        ):
                            with ui.column().classes("gap-2 p-3 md:p-4"):
                                ui.label("Superfamily").classes(
                                    "classification-insight-model"
                                )
                                agg_superfamily_name = ui.label("--").classes(
                                    "classification-insight-result text-sm"
                                )
                                agg_superfamily_badge = ui.badge("--").classes(
                                    "mnpflex-score-badge mnpflex-score-badge--neutral"
                                )
                with ui.expansion("Top 10 classifier scores", value=False).classes(
                    "w-full mt-2"
                ):
                    expansion_aggregates_container = ui.column().classes("w-full gap-2")
                    expansion_aggregates_container.set_visibility(False)
                    with expansion_aggregates_container:
                        ui.label("Hierarchy aggregates (top entry)").classes(
                            "classification-insight-meta"
                        )
                        with ui.element("div").classes(
                            "classification-insight-grid w-full"
                        ):
                            with ui.element("div").classes(
                                "classification-insight-card w-full min-w-0"
                            ):
                                with ui.column().classes("gap-2 p-3 md:p-4"):
                                    ui.label("Subclass").classes("classification-insight-model")
                                    agg_subclass_name_exp = ui.label("--").classes(
                                        "classification-insight-result text-sm"
                                    )
                                    agg_subclass_badge_exp = ui.badge("--").classes(
                                        "mnpflex-score-badge mnpflex-score-badge--neutral"
                                    )
                            with ui.element("div").classes(
                                "classification-insight-card w-full min-w-0"
                            ):
                                with ui.column().classes("gap-2 p-3 md:p-4"):
                                    ui.label("Class").classes("classification-insight-model")
                                    agg_class_name_exp = ui.label("--").classes(
                                        "classification-insight-result text-sm"
                                    )
                                    agg_class_badge_exp = ui.badge("--").classes(
                                        "mnpflex-score-badge mnpflex-score-badge--neutral"
                                    )
                            with ui.element("div").classes(
                                "classification-insight-card w-full min-w-0"
                            ):
                                with ui.column().classes("gap-2 p-3 md:p-4"):
                                    ui.label("Family").classes("classification-insight-model")
                                    agg_family_name_exp = ui.label("--").classes(
                                        "classification-insight-result text-sm"
                                    )
                                    agg_family_badge_exp = ui.badge("--").classes(
                                        "mnpflex-score-badge mnpflex-score-badge--neutral"
                                    )
                            with ui.element("div").classes(
                                "classification-insight-card w-full min-w-0"
                            ):
                                with ui.column().classes("gap-2 p-3 md:p-4"):
                                    ui.label("Superfamily").classes(
                                        "classification-insight-model"
                                    )
                                    agg_superfamily_name_exp = ui.label("--").classes(
                                        "classification-insight-result text-sm"
                                    )
                                    agg_superfamily_badge_exp = ui.badge("--").classes(
                                        "mnpflex-score-badge mnpflex-score-badge--neutral"
                                    )
                    ui.label(
                        "Detailed scores for reference (non-primary view)."
                    ).classes("classification-insight-foot")
                    _, classifier_scores_table = styled_table(
                        columns=[
                            {"name": "score", "label": "Score", "field": "score"},
                            {"name": "subclass", "label": "Subclass", "field": "subclass"},
                            {"name": "class", "label": "Class", "field": "class"},
                            {"name": "family", "label": "Family", "field": "family"},
                            {
                                "name": "superfamily",
                                "label": "Superfamily",
                                "field": "superfamily",
                            },
                        ],
                        rows=[],
                        pagination=0,
                        class_size="table-xs",
                    )
            ui.separator().classes("my-4")

            with ui.element("div").classes(
                "classification-insight-grid--2 w-full"
            ):
                with ui.element("div").classes(
                    "classification-insight-card w-full min-w-0"
                ):
                    with ui.column().classes("gap-2 p-2 md:p-3"):
                        with ui.row().classes("items-center gap-2 min-w-0"):
                            ui.icon("verified").classes("classification-insight-icon")
                            ui.label("Quality control").classes(
                                "classification-insight-model flex-1 min-w-0"
                            )
                        with ui.row().classes("items-center gap-2 mt-1 flex-wrap"):
                            ui.label("Status").classes("classification-insight-meta")
                            qc_status_badge = ui.badge("--").classes(
                                "mnpflex-status-badge mnpflex-status-badge--neutral"
                            )
                        qc_status_detail = ui.label("--").classes(
                            "classification-insight-foot"
                        )
                        qc_coverage = ui.label("Average coverage: --").classes(
                            "classification-insight-meta"
                        )
                        qc_missing = ui.label("Missing sites: --").classes(
                            "classification-insight-meta"
                        )
                        with ui.expansion("QC plots", value=False).classes("w-full mt-3"):
                            qc_plots_container = ui.row().classes("w-full gap-3 mt-2")
                with ui.element("div").classes(
                    "classification-insight-card w-full min-w-0"
                ):
                    with ui.column().classes("gap-2 p-2 md:p-3"):
                        with ui.row().classes("items-center gap-2 min-w-0"):
                            ui.icon("science").classes("classification-insight-icon")
                            ui.label("MGMT methylation").classes(
                                "classification-insight-model flex-1 min-w-0"
                            )
                        with ui.row().classes("items-center gap-2 mt-1 flex-wrap"):
                            ui.label("Status").classes("classification-insight-meta")
                            mgmt_status_badge = ui.badge("--").classes(
                                "mnpflex-status-badge mnpflex-status-badge--neutral"
                            )
                        mgmt_average = ui.label("MGMT average: --").classes(
                            "classification-insight-meta"
                        )
                        mgmt_sites = ui.label("MGMT sites: --").classes(
                            "classification-insight-meta"
                        )
                        with ui.expansion("MGMT plot", value=False).classes("w-full mt-3"):
                            mgmt_plot_container = ui.row().classes("w-full gap-3 mt-2")

        
        
            
            

        with results_container:
            with ui.element("div").classes("classification-insight-card w-full min-w-0 p-3"):
                ui.label("MNP-Flex predictions").classes("classification-insight-model")
                ui.label(
                    "Subclass curves include calibrated scores. Class, family and superfamily "
                    "show reported leading predictions; gaps mean a score was not reported."
                ).classes("classification-insight-meta")
                history_notice = ui.label("History starts with the next classification.").classes("classification-insight-meta")
                history_charts = {}
                ranking_charts = {}
                prediction_labels = {}

                def _add_level_chart(level: str, title: str, *, history: bool) -> None:
                    subclass = level == "molecular_subclass"
                    with ui.element("div").classes(
                        "classification-insight-card w-full min-w-0 p-3 flex flex-col"
                        + (" h-full" if subclass else "")
                    ):
                        ui.label(f"MNP-Flex {title}").classes("classification-insight-model")
                        if not history:
                            prediction_labels[level] = ui.label(prediction_summary([], level)).classes(
                                "classification-insight-foot whitespace-normal break-words w-full"
                            )
                            ui.label(
                                "Top 10 subclass scores" if subclass
                                else "Reported leading prediction; alternative scores are not supplied."
                            ).classes("classification-insight-meta")
                        bar_options, time_options = classifier_chart_options(
                            [], level, dark=get_user_dark_mode(default=False)
                        )
                        if history:
                            history_charts[level] = ui.echart(time_options).classes(
                                "w-full min-w-0 flex-1 min-h-[360px]" if subclass
                                else "w-full min-w-0 h-[240px]"
                            )
                        else:
                            ranking_charts[level] = ui.echart(bar_options).classes(
                                "w-full min-w-0 flex-1 min-h-[560px]" if subclass
                                else "w-full min-w-0 h-[180px]"
                            )

                for is_history, heading in ((False, "Latest scores"), (True, "Scores over time")):
                    ui.label(heading).classes("classification-insight-model mt-3")
                    with ui.element("div").classes("classification-insight-grid--2 w-full"):
                        _add_level_chart(*LEVELS[0], history=is_history)
                        with ui.column().classes("w-full min-w-0 gap-3"):
                            for level, title in LEVELS[1:]:
                                _add_level_chart(level, title, history=is_history)

        def _format_score(value: Optional[float]) -> str:
            try:
                return f"{float(value):.4f}"
            except Exception:
                return "--"

        def _score_badge_classes(value: Optional[float]) -> str:
            try:
                score = float(value)
            except Exception:
                return "mnpflex-score-badge mnpflex-score-badge--neutral"
            if score >= 0.8:
                return "mnpflex-score-badge mnpflex-score-badge--5"
            if score >= 0.6:
                return "mnpflex-score-badge mnpflex-score-badge--4"
            if score >= 0.4:
                return "mnpflex-score-badge mnpflex-score-badge--3"
            if score >= 0.2:
                return "mnpflex-score-badge mnpflex-score-badge--2"
            return "mnpflex-score-badge mnpflex-score-badge--1"

        def _status_badge_classes(status: Optional[str]) -> str:
            if not status:
                return "mnpflex-status-badge mnpflex-status-badge--neutral"
            normalized = str(status).strip().lower()
            if any(key in normalized for key in ["pass", "ok", "success"]):
                return "mnpflex-status-badge mnpflex-status-badge--pass"
            if "warning" in normalized or "warn" in normalized:
                return "mnpflex-status-badge mnpflex-status-badge--warn"
            if any(key in normalized for key in ["fail", "error", "invalid"]):
                return "mnpflex-status-badge mnpflex-status-badge--fail"
            if "methylated" in normalized:
                return "mnpflex-status-badge mnpflex-status-badge--meth"
            if "unmethylated" in normalized:
                return "mnpflex-status-badge mnpflex-status-badge--unmeth"
            return "mnpflex-status-badge mnpflex-status-badge--neutral"

        def _set_badge_value(badge, value: Optional[float]) -> None:
            badge.set_text(_format_score(value))
            classes = _score_badge_classes(value)
            try:
                badge.classes(replace=classes)
            except Exception:
                badge.classes(classes)

        def _extract_classifier_rows(classifier_summary: Dict[str, Any], limit: int = 10):
            scores = classifier_summary.get("scores") or []
            rows = []
            for item in scores:
                group = item.get("reference_group") or {}
                rows.append(
                    {
                        "score": _format_score(item.get("score")),
                        "subclass": group.get("molecular_subclass")
                        or group.get("name")
                        or "",
                        "class": group.get("molecular_class") or "",
                        "family": group.get("molecular_family") or "",
                        "superfamily": group.get("molecular_superfamily") or "",
                    }
                )
            rows.sort(
                key=lambda r: float(r["score"]) if r["score"] != "--" else -1,
                reverse=True,
            )
            return rows[:limit]

        def _sum_scores_by_field(scores, field_name, match_value):
            if not match_value:
                return None
            total = 0.0
            for item in scores:
                ref = item.get("reference_group") or {}
                if ref.get(field_name) == match_value:
                    total += float(item.get("score", 0) or 0)
            return total

        def _flatten_hierarchy(nodes, path=None):
            if path is None:
                path = []
            flat = []
            for node in nodes or []:
                group = node.get("group", "Unknown")
                score = node.get("score")
                current = path + [group]
                members = node.get("members") or []
                if members:
                    flat.extend(_flatten_hierarchy(members, current))
                else:
                    flat.append((score, current))
            return flat

        def _render_hierarchy_nodes(
            nodes: List[Dict[str, Any]],
            *,
            depth: int = 0,
        ) -> None:
            for node in nodes or []:
                group = (node.get("group") or "Unknown").strip() or "Unknown"
                score = node.get("score")
                description = (node.get("description") or "").strip()
                members = node.get("members") or []
                depth_class = f"mnpflex-hierarchy-node--depth-{min(depth, 3)}"
                with ui.element("div").classes(
                    f"mnpflex-hierarchy-node {depth_class} w-full min-w-0"
                ).style(f"padding-left: {depth * 1.25}rem"):
                    with ui.row().classes(
                        "mnpflex-hierarchy-node__row items-start w-full min-w-0"
                    ):
                        ui.label(group).classes(
                            "mnpflex-hierarchy-node__label flex-1 min-w-0"
                        )
                        ui.badge(format_mnpflex_hierarchy_score(score)).classes(
                            f"{_score_badge_classes(score)} flex-shrink-0"
                        )
                    if description:
                        ui.label(description).classes(
                            "mnpflex-hierarchy-node__description"
                        )
                if members:
                    _render_hierarchy_nodes(members, depth=depth + 1)

        def _populate_hierarchy_tree(nodes: List[Dict[str, Any]]) -> None:
            hierarchy_tree_container.clear()
            has_nodes = mnpflex_hierarchy_has_content(nodes)
            hierarchy_tree_container.set_visibility(has_nodes)
            if not has_nodes:
                return
            with hierarchy_tree_container:
                _render_hierarchy_nodes(nodes)

        def _update_labels(summary: Optional[Dict[str, Any]], summary_path: Optional[Path]) -> None:
            has_results = summary is not None
            try:
                results_container.visible = has_results
                empty_state_label.visible = not has_results
                last_updated_label.visible = has_results
            except Exception:
                pass

            if summary is None:
                qc_status_badge.set_text("--")
                qc_status_badge.classes(replace=_status_badge_classes(None))
                qc_status_detail.set_text("--")
                qc_coverage.set_text("Average coverage: --")
                qc_missing.set_text("Missing sites: --")
                mgmt_status_badge.set_text("--")
                mgmt_status_badge.classes(replace=_status_badge_classes(None))
                mgmt_average.set_text("MGMT average: --")
                mgmt_sites.set_text("MGMT sites: --")
                classifier_name.set_text("Classifier: --")
                classifier_version.set_text("Version: --")
                classifier_type.set_text("Type: --")

                classifier_scores_table.rows = []
                classifier_scores_table.update()
                _populate_hierarchy_tree([])
                top_path_value.set_text("--")
                _set_badge_value(top_path_badge, None)
                agg_subclass_name.set_text("--")
                agg_class_name.set_text("--")
                agg_family_name.set_text("--")
                agg_superfamily_name.set_text("--")
                _set_badge_value(agg_subclass_badge, None)
                _set_badge_value(agg_class_badge, None)
                _set_badge_value(agg_family_badge, None)
                _set_badge_value(agg_superfamily_badge, None)
                no_classification_notice.set_visibility(False)
                main_aggregates_section.set_visibility(True)
                expansion_aggregates_container.set_visibility(False)
                return

            qc = summary.get("qc", {}) or {}
            mgmt = summary.get("mgmt", {}) or {}
            classifier_summary = summary.get("classifier_summary", {}) or {}
            classifier = classifier_summary.get("classifier", {}) or {}
            qc_status_value = qc.get("status", "Unknown")
            qc_status_label = str(qc_status_value or "Unknown")
            if ":" in qc_status_label:
                status_part, detail_part = qc_status_label.split(":", 1)
                qc_status_badge.set_text(status_part.strip())
                qc_status_detail.set_text(detail_part.strip())
            else:
                qc_status_badge.set_text(qc_status_label)
                if qc_status_label.strip().lower() in {"unknown", "--"}:
                    qc_status_detail.set_text("--")
                else:
                    qc_status_detail.set_text("No issues detected.")
            qc_status_badge.classes(replace=_status_badge_classes(qc_status_value))
            qc_coverage.set_text(
                f"Average coverage: {qc.get('avg_coverage', 'Unknown')}"
            )
            qc_missing.set_text(
                f"Missing sites: {qc.get('missing_site_count', 'Unknown')}"
            )
            mgmt_status_value = mgmt.get("status", "Unknown")
            mgmt_status_badge.set_text(mgmt_status_value)
            mgmt_status_badge.classes(replace=_status_badge_classes(mgmt_status_value))
            mgmt_average.set_text(
                f"MGMT average: {mgmt.get('average', 'Unknown')}"
            )
            mgmt_sites.set_text(f"MGMT sites: {mgmt.get('site_count', 'Unknown')}")
            classifier_name.set_text(
                f"Classifier: {classifier.get('name', 'Unknown')}"
            )
            classifier_version.set_text(
                f"Version: {classifier.get('version', 'Unknown')}"
            )
            classifier_type.set_text(
                f"Type: {classifier.get('classifier_type', 'Unknown')}"
            )
            scores = classifier_summary.get("scores") or []
            subclass_sum = class_sum = family_sum = superfamily_sum = None
            disp_subclass = disp_class = disp_family = disp_superfamily = "--"
            classifier_scores_table.rows = _extract_classifier_rows(classifier_summary)
            classifier_scores_table.update()

            hierarchy_preds = hierarchy_aggregate_display(classifier_summary)
            if hierarchy_preds:
                disp_subclass = (
                    hierarchy_preds.get("molecular_subclass", {}).get("label") or "N/A"
                )
                subclass_sum = hierarchy_preds.get("molecular_subclass", {}).get("score")
                disp_class = (
                    hierarchy_preds.get("molecular_class", {}).get("label") or "N/A"
                )
                class_sum = hierarchy_preds.get("molecular_class", {}).get("score")
                disp_family = (
                    hierarchy_preds.get("molecular_family", {}).get("label") or "N/A"
                )
                family_sum = hierarchy_preds.get("molecular_family", {}).get("score")
                disp_superfamily = (
                    hierarchy_preds.get("molecular_superfamily", {}).get("label")
                    or "N/A"
                )
                superfamily_sum = hierarchy_preds.get(
                    "molecular_superfamily", {}
                ).get("score")
                agg_subclass_name.set_text(disp_subclass)
                agg_class_name.set_text(disp_class)
                agg_family_name.set_text(disp_family)
                agg_superfamily_name.set_text(disp_superfamily)
                _set_badge_value(agg_subclass_badge, subclass_sum)
                _set_badge_value(agg_class_badge, class_sum)
                _set_badge_value(agg_family_badge, family_sum)
                _set_badge_value(agg_superfamily_badge, superfamily_sum)
            elif scores:
                top = sorted(
                    scores,
                    key=lambda item: float(item.get("score", 0) or 0),
                    reverse=True,
                )[:10]
                top_ref = top[0].get("reference_group") or {}
                top_subclass = top_ref.get("molecular_subclass") or top_ref.get("name")
                top_class = top_ref.get("molecular_class")
                top_family = top_ref.get("molecular_family")
                top_superfamily = top_ref.get("molecular_superfamily")

                subclass_sum = _sum_scores_by_field(
                    scores, "molecular_subclass", top_subclass
                )
                class_sum = _sum_scores_by_field(scores, "molecular_class", top_class)
                family_sum = _sum_scores_by_field(scores, "molecular_family", top_family)
                superfamily_sum = _sum_scores_by_field(
                    scores, "molecular_superfamily", top_superfamily
                )

                disp_subclass = top_subclass or "N/A"
                disp_class = top_class or "N/A"
                disp_family = top_family or "N/A"
                disp_superfamily = top_superfamily or "N/A"
                agg_subclass_name.set_text(disp_subclass)
                agg_class_name.set_text(disp_class)
                agg_family_name.set_text(disp_family)
                agg_superfamily_name.set_text(disp_superfamily)
                _set_badge_value(agg_subclass_badge, subclass_sum)
                _set_badge_value(agg_class_badge, class_sum)
                _set_badge_value(agg_family_badge, family_sum)
                _set_badge_value(agg_superfamily_badge, superfamily_sum)
            else:
                disp_subclass = disp_class = disp_family = disp_superfamily = "--"
                agg_subclass_name.set_text("--")
                agg_class_name.set_text("--")
                agg_family_name.set_text("--")
                agg_superfamily_name.set_text("--")
                _set_badge_value(agg_subclass_badge, None)
                _set_badge_value(agg_class_badge, None)
                _set_badge_value(agg_family_badge, None)
                _set_badge_value(agg_superfamily_badge, None)

            hierarchy = classifier_summary.get("summary_hierarchical", []) or []
            _populate_hierarchy_tree(hierarchy)
            has_hierarchical_summary = mnpflex_hierarchy_has_content(hierarchy)
            flat = _flatten_hierarchy(hierarchy)
            if flat:
                best_score, best_path = max(flat, key=lambda x: x[0] or 0)
                top_path_value.set_text(" > ".join(best_path))
                _set_badge_value(top_path_badge, best_score)
            else:
                top_path_value.set_text("--")
                _set_badge_value(top_path_badge, None)

            if has_hierarchical_summary:
                no_classification_notice.set_visibility(False)
                main_aggregates_section.set_visibility(True)
                expansion_aggregates_container.set_visibility(False)
            else:
                no_classification_notice.set_visibility(True)
                main_aggregates_section.set_visibility(False)
                expansion_aggregates_container.set_visibility(True)
                agg_subclass_name_exp.set_text(disp_subclass)
                agg_class_name_exp.set_text(disp_class)
                agg_family_name_exp.set_text(disp_family)
                agg_superfamily_name_exp.set_text(disp_superfamily)
                _set_badge_value(agg_subclass_badge_exp, subclass_sum if scores else None)
                _set_badge_value(agg_class_badge_exp, class_sum if scores else None)
                _set_badge_value(agg_family_badge_exp, family_sum if scores else None)
                _set_badge_value(
                    agg_superfamily_badge_exp, superfamily_sum if scores else None
                )

            if summary_path and summary_path.exists():
                updated = time.strftime(
                    "%Y-%m-%d %H:%M:%S", time.localtime(summary_path.stat().st_mtime)
                )
                last_updated_label.set_text(f"Last updated: {updated}")

        def _load_mnpflex_disk_payload() -> Dict[str, Any]:
            """Read summary JSON and image bytes (no UI). Safe for asyncio.to_thread."""
            results_dir = _find_results_dir()
            summary_path: Optional[Path] = None
            summary = None
            if results_dir:
                summary_path = results_dir / "bundle_summary.json"
                if summary_path.exists():
                    try:
                        summary = json.loads(summary_path.read_text())
                    except Exception:
                        logging.exception(
                            f"[MNPFlex] Failed to parse summary: {summary_path}"
                        )
                        summary = None
            plots: List[Dict[str, Any]] = []
            if results_dir:
                image_specs = [
                    ("qc", "QC coverage plot", results_dir / "qc_coverage_plot.png"),
                    (
                        "qc",
                        "QC methylation density plot",
                        results_dir / "qc_methylation_density_plot.png",
                    ),
                    ("mgmt", "MGMT region plot", results_dir / "mgmt_region_plot.png"),
                ]
                for which, title, img_path in image_specs:
                    data_url = _read_image_base64(img_path)
                    if data_url:
                        plots.append(
                            {"which": which, "title": title, "data_url": data_url}
                        )
            return {
                "summary": summary,
                "history": read_history(sample_dir),
                "summary_path": summary_path,
                "plots": plots,
            }

        chart_state = {"history": [], "ranking": [], "dark": None}

        def _update_mnpflex_charts() -> None:
            dark = get_user_dark_mode(default=False)
            history = chart_state["history"]
            ranking_history = chart_state["ranking"]
            for level, chart in history_charts.items():
                prediction_labels[level].set_text(prediction_summary(ranking_history, level))
                if ranking_history is history:
                    bar_options, time_options = classifier_chart_options(history, level, dark=dark)
                else:
                    bar_options, _ = classifier_chart_options(ranking_history, level, dark=dark)
                    _, time_options = classifier_chart_options(history, level, dark=dark)
                ranking_charts[level].options.update(bar_options)
                ranking_charts[level].update()
                chart.options.update(time_options)
                chart.update()
            chart_state["dark"] = dark

        def _sync_mnpflex_theme() -> None:
            if chart_state["dark"] != get_user_dark_mode(default=False):
                _update_mnpflex_charts()

        def _apply_mnpflex_disk_payload(payload: Dict[str, Any]) -> None:
            """Apply preloaded MNPFlex summary and images to the UI."""
            _update_labels(payload.get("summary"), payload.get("summary_path"))
            history = payload.get("history") or []
            history_notice.set_text(
                f"{len(history)} recorded classifications. Scores are shown as percentages."
                if history else "History starts with the next classification."
            )
            ranking_history = history
            if not history and payload.get("summary"):
                # Show the current ranking for older results without inventing history.
                ranking_history = [history_record(payload["summary"], timestamp_ms=0, run_mode="manual")]
            chart_state.update(history=history, ranking=ranking_history)
            _update_mnpflex_charts()
            qc_plots_container.clear()
            mgmt_plot_container.clear()
            for p in payload.get("plots") or []:
                container = (
                    qc_plots_container
                    if p.get("which") == "qc"
                    else mgmt_plot_container
                )
                with container:
                    with ui.column().classes("w-full gap-3"):
                        ui.label(p["title"]).classes("classification-insight-meta")
                        ui.image(p["data_url"]).classes("w-full")

        def _notify_mnpflex_error(message: str) -> None:
            """Surface an error toast and inline message on the UI thread."""
            alert = (message or "MNP-Flex failed.").strip()
            state["last_error"] = alert
            if len(alert) > 320:
                toast = alert[:317] + "..."
            else:
                toast = alert
            try:
                ui.timer(0.05, lambda m=alert: error_label.set_text(m), once=True)
                ui.timer(
                    0.05,
                    lambda: ui.notify(
                        toast,
                        type="negative",
                        timeout=12000,
                        multi_line=True,
                    ),
                    once=True,
                )
            except Exception:
                pass

        def _audit_mnpflex_failure(
            *,
            acting_user_id: Any,
            auto: bool,
            error_message: str,
        ) -> None:
            try:
                launcher._audit_log(
                    event_type="run.started",
                    result="failure",
                    user_id=acting_user_id,
                    target_type="sample",
                    target_id=sample_id,
                    details={
                        "run_type": "mnpflex",
                        "trigger": "auto" if auto else "manual",
                        "error": error_message[:500],
                    },
                    error_code="mnpflex_failed",
                )
            except Exception:
                pass

        def _run_fetch(auto: bool = False) -> None:
            if state["running"]:
                return

            preflight_err = preflight_mnpflex_runtime(mnpflex_config)
            acting_user_id = launcher._get_current_user_id()
            if preflight_err:
                _notify_mnpflex_error(preflight_err)
                _audit_mnpflex_failure(
                    acting_user_id=acting_user_id,
                    auto=auto,
                    error_message=preflight_err,
                )
                return

            try:
                launcher._audit_log(
                    event_type="run.started",
                    user_id=acting_user_id,
                    target_type="sample",
                    target_id=sample_id,
                    details={
                        "run_type": "mnpflex",
                        "trigger": "auto" if auto else "manual",
                    },
                )
            except Exception:
                pass
            state["running"] = True
            state["last_error"] = ""
            status_badge.set_text("Running")
            status_badge.classes(
                replace="mnpflex-toolbar-badge mnpflex-toolbar-badge--running"
            )
            error_label.set_text("")
            fetch_button.disable()
            build_button.disable()

            def _worker() -> None:
                try:
                    output_dir = sample_dir / f"mnpflex_results_{sample_id}"
                    output_dir.mkdir(parents=True, exist_ok=True)
                    _execute_mnpflex_analysis(output_dir)
                    state["last_updated"] = time.time()
                except Exception as exc:
                    friendly = format_mnpflex_runtime_error(str(exc))
                    logging.error(f"[MNPFlex] Fetch failed: {exc}")
                    _notify_mnpflex_error(friendly)
                    _audit_mnpflex_failure(
                        acting_user_id=acting_user_id,
                        auto=auto,
                        error_message=friendly,
                    )
                finally:
                    state["running"] = False

            thread = threading.Thread(target=_worker, daemon=True)
            thread.start()

        def _handle_fetch_click() -> None:
            _run_fetch(auto=False)

        def _apply_bed_build_outcome(outcome: Dict[str, Any]) -> None:
            state["building_bed"] = False
            status_badge.set_text("Idle")
            status_badge.classes(
                replace="mnpflex-toolbar-badge mnpflex-toolbar-badge--idle"
            )
            fetch_button.enable()
            build_button.enable()

            if outcome.get("ok"):
                state["last_error"] = ""
                error_label.set_text("")
                subset_path = outcome.get("subset_path")
                full_bed_path = outcome.get("full_bed_path")
                message = (
                    f"MNP-Flex BED files written to the sample directory: "
                    f"{full_bed_path.name} and {subset_path.name}"
                )
                logging.info("[MNPFlex] %s", message)
                try:
                    ui.notify(message, type="positive")
                except Exception:
                    pass
                return

            error = (
                outcome.get("error")
                or "MNP-Flex BED generation failed for an unknown reason."
            )
            state["last_error"] = error
            error_label.set_text(error)
            logging.error("[MNPFlex] BED generation failed: %s", error)
            try:
                ui.notify(error, type="negative")
            except Exception:
                pass

        def _process_bed_build_queue() -> None:
            try:
                while True:
                    outcome = state["bed_build_queue"].get_nowait()
                    _apply_bed_build_outcome(outcome)
            except queue.Empty:
                pass

        def _handle_build_click() -> None:
            if state["running"] or state["building_bed"]:
                return
            state["building_bed"] = True
            state["last_error"] = ""
            status_badge.set_text("Preparing subset")
            status_badge.classes(
                replace="mnpflex-toolbar-badge mnpflex-toolbar-badge--busy"
            )
            error_label.set_text("")
            fetch_button.disable()
            build_button.disable()

            def _worker() -> None:
                outcome: Dict[str, Any]
                try:
                    subset_path = _build_subset_bed_from_parquet_local()
                    full_bed_path = sample_dir / f"{sample_id}.mnpflex.bed"
                    if not full_bed_path.exists():
                        raise RuntimeError(
                            f"Full BED file was not created at {full_bed_path}"
                        )
                    if full_bed_path.stat().st_size == 0:
                        raise RuntimeError(
                            f"Full BED file is empty at {full_bed_path}"
                        )
                    if not subset_path.exists():
                        raise RuntimeError(
                            f"Subset BED file was not created at {subset_path}"
                        )
                    if subset_path.stat().st_size == 0:
                        raise RuntimeError(
                            f"Subset BED file is empty at {subset_path}"
                        )
                    state["last_updated"] = time.time()
                    outcome = {
                        "ok": True,
                        "subset_path": subset_path,
                        "full_bed_path": full_bed_path,
                    }
                except Exception as exc:
                    logging.exception("[MNPFlex] BED generation failed")
                    outcome = {
                        "ok": False,
                        "error": str(exc) or repr(exc),
                    }
                state["bed_build_queue"].put(outcome)

            thread = threading.Thread(target=_worker, daemon=True)
            thread.start()

        def _set_toolbar_status() -> None:
            if state["building_bed"]:
                status_badge.set_text("Preparing subset")
                status_badge.classes(
                    replace="mnpflex-toolbar-badge mnpflex-toolbar-badge--busy"
                )
                fetch_button.disable()
                build_button.disable()
            elif state["running"]:
                status_badge.set_text("Running")
                status_badge.classes(
                    replace="mnpflex-toolbar-badge mnpflex-toolbar-badge--running"
                )
                fetch_button.disable()
                build_button.disable()
            else:
                status_badge.set_text(
                    "Live workflow" if workflow_manages_mnpflex(sample_dir, getattr(launcher, "workflow_steps", [])) else "Idle"
                )
                status_badge.classes(
                    replace="mnpflex-toolbar-badge mnpflex-toolbar-badge--idle"
                )
                fetch_button.enable()
                build_button.enable()

        def _poll_status_sync() -> None:
            _process_bed_build_queue()
            _set_toolbar_status()

            if state["last_error"]:
                error_label.set_text(state["last_error"])
            else:
                error_label.set_text("")

            if (not state["auto_fetch_attempted"] and analysis_available
                    and not workflow_manages_mnpflex(sample_dir, getattr(launcher, "workflow_steps", []))):
                results_dir = _find_results_dir()
                if results_dir is None and sample_ready_for_mnpflex_auto_run_from_dir(
                    sample_dir
                ):
                    state["auto_fetch_attempted"] = True
                    _run_fetch(auto=True)
            _apply_mnpflex_disk_payload(_load_mnpflex_disk_payload())

        async def _poll_status_async() -> None:
            _process_bed_build_queue()
            _set_toolbar_status()

            if state["last_error"]:
                error_label.set_text(state["last_error"])
            else:
                error_label.set_text("")

            if (not state["auto_fetch_attempted"] and analysis_available
                    and not workflow_manages_mnpflex(sample_dir, getattr(launcher, "workflow_steps", []))):
                results_dir = _find_results_dir()
                if results_dir is None and sample_ready_for_mnpflex_auto_run_from_dir(
                    sample_dir
                ):
                    state["auto_fetch_attempted"] = True
                    _run_fetch(auto=True)
            payload = await asyncio.to_thread(_load_mnpflex_disk_payload)
            _apply_mnpflex_disk_payload(payload)

        def _poll_status() -> None:
            try:
                asyncio.get_running_loop()
            except RuntimeError:
                _poll_status_sync()
                return
            asyncio.create_task(_poll_status_async())

        fetch_button.on_click(_handle_fetch_click)
        build_button.on_click(_handle_build_click)
        bed_build_timer = client_timer(0.25, _process_bed_build_queue, active=True)
        refresh_timer = client_timer(30.0, _poll_status, active=True, immediate=False)
        client_timer(0.5, _poll_status, once=True)

        unregister_theme_sync = register_theme_sync_callback(
            _sync_mnpflex_theme,
            element=next(iter(history_charts.values()), None),
            immediate=True,
        )

        def _on_disconnect_cleanup() -> None:
            unregister_theme_sync()
            stop_timer(refresh_timer)
            stop_timer(bed_build_timer)

        try:
            ui.context.client.on_disconnect(_on_disconnect_cleanup)
        except Exception:
            pass
