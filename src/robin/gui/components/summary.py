from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional
import asyncio
import threading
import json
import csv
import time
from datetime import datetime
import hashlib
import logging
from collections import OrderedDict

try:
    from nicegui import ui, background_tasks
except ImportError:  # pragma: no cover
    ui = None
    background_tasks = None

from robin.classification_config import get_confidence_ui_tier
from robin.analysis.cnv_classification import (
    detect_cnv_events_for_sample,
    format_cnv_events_card_lines,
)
from robin.analysis.bam_preprocessor import (
    _get_modbase_model_warning,
    _get_modbase_model_warning_level,
    _is_unresolved_modbase_model,
)
from robin.gui.config import (
    get_confidence_level as get_classifier_confidence_level,
    is_section_visible,
    get_enabled_classification_steps,
    get_visible_classification_steps,
    any_classification_visible,
    launcher_visibility_context,
    CLASSIFICATION_STEPS,
)
from robin.gui.coverage_metrics import (
    coverage_quality_name,
    coverage_read_length_export_fields,
    read_length_summary_line,
)
from robin.coverage_metrics import calculate_coverage_metrics
from robin.gui.plotting_preferences import resolve_plotting_reference_contig_scope
from robin.analysis.bam_preprocessor import load_on_off_target_length_stats


_SUMMARY_CACHE: "OrderedDict[str, Dict[str, Any]]" = OrderedDict()
_SUMMARY_CACHE_LOCK = threading.Lock()
_SUMMARY_CACHE_MAX_SAMPLES = 64
_SUMMARY_CACHE_MAX_AGE_SECONDS = 15 * 60


def _evict_summary_cache_locked(now_ts: Optional[float] = None) -> None:
    now_ts = now_ts or time.time()
    stale_keys = [
        key
        for key, payload in _SUMMARY_CACHE.items()
        if (now_ts - float(payload.get("_cached_at", 0.0))) > _SUMMARY_CACHE_MAX_AGE_SECONDS
    ]
    for key in stale_keys:
        _SUMMARY_CACHE.pop(key, None)
    while len(_SUMMARY_CACHE) > _SUMMARY_CACHE_MAX_SAMPLES:
        _SUMMARY_CACHE.popitem(last=False)


def _get_summary_cache(sample_dir: Path) -> Dict[str, Any]:
    key = str(sample_dir)
    with _SUMMARY_CACHE_LOCK:
        payload = _SUMMARY_CACHE.get(key)
        if not payload:
            return {}
        now_ts = time.time()
        if (now_ts - float(payload.get("_cached_at", 0.0))) > _SUMMARY_CACHE_MAX_AGE_SECONDS:
            _SUMMARY_CACHE.pop(key, None)
            return {}
        _SUMMARY_CACHE.move_to_end(key)
        return {k: v for k, v in payload.items() if k != "_cached_at"}


def _set_summary_cache(sample_dir: Path, data: Dict[str, Any]) -> None:
    key = str(sample_dir)
    with _SUMMARY_CACHE_LOCK:
        payload = dict(data)
        payload["_cached_at"] = time.time()
        _SUMMARY_CACHE[key] = payload
        _SUMMARY_CACHE.move_to_end(key)
        _evict_summary_cache_locked()


def _clear_summary_cache(sample_dir: Path) -> None:
    key = str(sample_dir)
    with _SUMMARY_CACHE_LOCK:
        _SUMMARY_CACHE.pop(key, None)


def _run_summary_cell(
    icon: str,
    label: str,
    value: str,
    *,
    col_class: str = "",
    hint: str = "",
) -> None:
    """One Run Summary grid cell; colors from pages.css (§7, .body--dark — not Tailwind dark:)."""
    cell = ("run-summary-cell min-w-0 " + col_class).strip()
    with ui.element("div").classes(cell):
        with ui.element("div").classes("run-summary-cell-inner"):
            ui.icon(icon).classes("run-summary-icon")
            with ui.element("div").classes("run-summary-stack"):
                ui.label(label).classes("run-summary-label")
                vl = ui.label(value).classes("run-summary-value")
                if hint:
                    safe = hint.replace('"', "'")
                    vl.props(f'title="{safe}"')


@ui.refreshable
def _run_info_section(sample_dir: Path, sample_id: str):
    """Run Summary block (design.md §7): responsive grid, light/dark tokens."""
    cache = _get_summary_cache(sample_dir)
    run_info = cache.get(
        "run_info",
        {
            "run_time": "Loading...",
            "model": "Loading...",
            "modbase_model": "Loading...",
            "device": "Loading...",
            "flow_cell": "Loading...",
            "panel": "Loading...",
            "bam_passed": "Not available",
            "bam_failed": "Not available",
            "total_bases": "Not available",
            "mapped_reads": "Not available",
            "unmapped_reads": "Not available",
            "bam_batches": "Not available",
        },
    )

    rt = run_info.get("run_time", "Not available")
    model = run_info.get("model", "Missing")
    modbase_model = run_info.get("modbase_model", "Missing")
    modbase_display = (
        "Unknown"
        if _is_unresolved_modbase_model(modbase_model)
        else modbase_model
    )
    device = run_info.get("device", "Not available")
    flow = run_info.get("flow_cell", "Not available")
    panel = run_info.get("panel", "Not available")

    # (icon, label, value, col_span); optional tooltip text via hints map
    hints = {
        "Run time": "run_info_run_time (from master.csv; shown in local time with seconds)",
        "Device": "run_info_device",
        "Flow cell": "run_info_flow_cell",
        "Analysis panel": "analysis_panel",
        "Basecall model": "run_info_model",
        "Modbase model": "modbase_models",
        "Sample ID": "Unique sample identifier",
        "BAM passed": "counter_bam_passed",
        "BAM failed": "counter_bam_failed",
        "Total bases": "counter_bases_count",
        "Mapped reads": "counter_mapped_count",
        "Unmapped reads": "counter_unmapped_count",
        "BAM batches": "bam_tracking_counter / bam_tracking_total_files",
    }
    cells: List[tuple] = [
        ("schedule", "Run time", rt, ""),
        ("smartphone", "Device", device, ""),
        ("tag", "Flow cell", flow, ""),
        ("science", "Analysis panel", panel, ""),
        ("settings", "Basecall model", model, "run-summary-cell--basecall"),
        ("biotech", "Modbase model", modbase_display, "run-summary-cell--basecall"),
        ("pin", "Sample ID", sample_id, "run-summary-cell--sample"),
    ]
    for icn, lab, key in (
        ("check_circle", "BAM passed", "bam_passed"),
        ("cancel", "BAM failed", "bam_failed"),
        ("analytics", "Total bases", "total_bases"),
        ("map", "Mapped reads", "mapped_reads"),
        ("link_off", "Unmapped reads", "unmapped_reads"),
        ("layers", "BAM batches", "bam_batches"),
    ):
        val = run_info.get(key, "Not available")
        if val != "Not available":
            cells.append((icn, lab, val, ""))

    # §7.2 / §7.3 — shell is flex column + full-width grid (see pages.css; avoid ui.column shrink)
    with ui.element("div").classes("run-summary-shell w-full min-w-0"):
        ui.label("Run summary").classes("run-summary-title text-headline-small")
        with ui.element("div").classes("run-summary-grid"):
            for icn, lab, val, span in cells:
                ht = hints.get(lab, "")
                _run_summary_cell(
                    icn, lab, val, col_class=span, hint=ht
                )
        modbase_warning = _get_modbase_model_warning(
            None if modbase_model == "Missing" else modbase_model
        )
        if modbase_warning:
            warning_level = _get_modbase_model_warning_level(
                None if modbase_model == "Missing" else modbase_model
            )
            if warning_level == "info":
                box_classes = (
                    "w-full flex items-start gap-2 rounded-lg border border-slate-300 "
                    "robin-bg-neutral px-4 py-3 robin-text-muted"
                )
                icon_classes = "robin-text-muted mt-0.5"
                icon_name = "info"
                title = "Methylation model"
            else:
                box_classes = (
                    "w-full flex items-start gap-2 rounded-lg border border-amber-400 "
                    "robin-bg-warning px-4 py-3 robin-text-warning"
                )
                icon_classes = "robin-text-warning mt-0.5"
                icon_name = "warning"
                title = "Methylation model warning"
            with ui.element("div").classes(box_classes):
                ui.icon(icon_name).classes(icon_classes)
                with ui.column().classes("gap-0"):
                    ui.label(title).classes("font-semibold")
                    ui.label(modbase_warning).classes("text-sm")


@ui.refreshable
def _classification_section(sample_dir: Path, launcher: Any = None):
    """Create refreshable classification section."""
    cache = _get_summary_cache(sample_dir)
    classification_data = cache.get(
        "classification_data",
        {
            "sturgeon": {
                "classification": "Loading...",
                "confidence": 0.0,
                "confidence_level": "Loading...",
                "features": 0,
            },
            "sturgeon_v2": {
                "classification": "Loading...",
                "confidence": 0.0,
                "confidence_level": "Loading...",
                "features": 0,
            },
            "nanodx": {
                "classification": "Loading...",
                "confidence": 0.0,
                "confidence_level": "Loading...",
                "features": 0,
            },
            "pannanodx": {
                "classification": "Loading...",
                "confidence": 0.0,
                "confidence_level": "Loading...",
                "features": 0,
            },
            "random_forest": {
                "classification": "Loading...",
                "confidence": 0.0,
                "confidence_level": "Loading...",
                "features": 0,
            },
            "marlin": {
                "classification": "Loading...",
                "confidence": 0.0,
                "confidence_level": "Loading...",
                "features": 0,
            },
            "lamprey": {
                "classification": "Loading...",
                "confidence": 0.0,
                "confidence_level": "Loading...",
                "features": 0,
            },
            "tucan": {
                "classification": "Loading...",
                "confidence": 0.0,
                "confidence_level": "Loading...",
                "features": 0,
            },
        },
    )
    
    # Get workflow steps from launcher if available
    workflow_steps, display_config, viewer_role = launcher_visibility_context(launcher)
    enabled_classification_steps = get_visible_classification_steps(
        workflow_steps, display_config, viewer_role=viewer_role
    )
    
    if not any_classification_visible(workflow_steps, display_config, viewer_role=viewer_role):
        return
    
    with ui.element("div").classes("classification-insight-shell w-full min-w-0"):
        ui.label("Classification details").classes(
            "classification-insight-heading text-headline-small"
        )
        with ui.element("div").classes("classification-insight-grid"):
            # Sturgeon
            if "sturgeon" in enabled_classification_steps:
                sturgeon_data = classification_data.get("sturgeon", {})
                _create_classification_dashboard_card_with_data(
                    "Sturgeon",
                    sturgeon_data.get("classification", "Not available"),
                    sturgeon_data.get("confidence", 0.0),
                    sturgeon_data.get("confidence_level", "Not available"),
                    sturgeon_data.get("features", 0),
                    "psychology",
                    "CNS tumor classification",
                    "sturgeon",
                )

            # Sturgeon v2 (independent of Sturgeon v1)
            if "sturgeon_v2" in enabled_classification_steps:
                sturgeon_v2_data = classification_data.get("sturgeon_v2", {})
                _create_classification_dashboard_card_with_data(
                    "Sturgeon v2",
                    sturgeon_v2_data.get("classification", "Not available"),
                    sturgeon_v2_data.get("confidence", 0.0),
                    sturgeon_v2_data.get("confidence_level", "Not available"),
                    sturgeon_v2_data.get("features", 0),
                    "psychology",
                    "CNS tumor classification (v2)",
                    "sturgeon_v2",
                )

            # CrossNN
            if "nanodx" in enabled_classification_steps:
                nanodx_data = classification_data.get("nanodx", {})
                _create_classification_dashboard_card_with_data(
                    "CrossNN",
                    nanodx_data.get("classification", "Not available"),
                    nanodx_data.get("confidence", 0.0),
                    nanodx_data.get("confidence_level", "Not available"),
                    nanodx_data.get("features", 0),
                    "biotech",
                    "CNS tumor classification",
                    "nanodx",
                )

            # PanCrossNN
            if "pannanodx" in enabled_classification_steps:
                pannanodx_data = classification_data.get("pannanodx", {})
                _create_classification_dashboard_card_with_data(
                    "PanCrossNN",
                    pannanodx_data.get("classification", "Not available"),
                    pannanodx_data.get("confidence", 0.0),
                    pannanodx_data.get("confidence_level", "Not available"),
                    pannanodx_data.get("features", 0),
                    "science",
                    "Pan-cancer tumor classification",
                    "pannanodx",
                )

            # Random Forest
            if "random_forest" in enabled_classification_steps:
                rf_data = classification_data.get("random_forest", {})
                _create_classification_dashboard_card_with_data(
                    "Random Forest",
                    rf_data.get("classification", "Not available"),
                    rf_data.get("confidence", 0.0),
                    rf_data.get("confidence_level", "Not available"),
                    rf_data.get("features", 0),
                    "forest",
                    "CNS Machine learning classification",
                    "random_forest",
                )

            # MARLIN
            if "marlin" in enabled_classification_steps:
                marlin_data = classification_data.get("marlin", {})
                _create_classification_dashboard_card_with_data(
                    "MARLIN",
                    marlin_data.get("classification", "Not available"),
                    marlin_data.get("confidence", 0.0),
                    marlin_data.get("confidence_level", "Not available"),
                    marlin_data.get("features", 0),
                    "bloodtype",
                    "Acute leukemia methylation classification",
                    "marlin",
                )

            # Lamprey (research / evaluation only)
            if "lamprey" in enabled_classification_steps:
                lamprey_data = classification_data.get("lamprey", {})
                _create_classification_dashboard_card_with_data(
                    "Lamprey (research)",
                    lamprey_data.get("classification", "Not available"),
                    lamprey_data.get("confidence", 0.0),
                    lamprey_data.get("confidence_level", "Not available"),
                    lamprey_data.get("features", 0),
                    "biotech",
                    "Hematological methylation classification (research only)",
                    "lamprey",
                )

            # Tucan (pediatric solid tumors / lymphomas)
            if "tucan" in enabled_classification_steps:
                tucan_data = classification_data.get("tucan", {})
                _create_classification_dashboard_card_with_data(
                    "Tucan",
                    tucan_data.get("classification", "Not available"),
                    tucan_data.get("confidence", 0.0),
                    tucan_data.get("confidence_level", "Not available"),
                    tucan_data.get("features", 0),
                    "pets",
                    "Pediatric solid tumor / lymphoma classification",
                    "tucan",
                )


@ui.refreshable
def _analysis_section(sample_dir: Path, launcher: Any = None):
    """Create refreshable analysis section."""
    # Get workflow steps from launcher if available
    workflow_steps, display_config, viewer_role = launcher_visibility_context(launcher)
    cache = _get_summary_cache(sample_dir)
    analysis_data = cache.get("analysis_data", {})
    _vis = lambda sid: is_section_visible(sid, workflow_steps=workflow_steps, display_config=display_config, viewer_role=viewer_role)
    coverage_data = analysis_data.get("coverage", {}) if _vis("target") else {}
    cnv_data = analysis_data.get("cnv", {}) if _vis("cnv") else {}
    mgmt_data = analysis_data.get("mgmt", {}) if _vis("mgmt") else {}
    fusion_data = analysis_data.get("fusion", {}) if _vis("fusion") else {}
    
    should_show_target = _vis("target")
    should_show_cnv = _vis("cnv")
    should_show_mgmt = _vis("mgmt")
    should_show_fusion = _vis("fusion")
    
    if not any([should_show_target, should_show_cnv, should_show_mgmt, should_show_fusion]):
        return

    with ui.element("div").classes("classification-insight-shell w-full min-w-0"):
        ui.label("Analysis details").classes(
            "classification-insight-heading text-headline-small"
        )
        with ui.element("div").classes("classification-insight-grid"):
            # Coverage Analysis (target)
            if should_show_target:
                _create_coverage_dashboard_card_with_data(
                    coverage_data.get("quality", "Not available"),
                    coverage_data.get("target_coverage", "Not available"),
                    coverage_data.get("global_coverage", "Not available"),
                    coverage_data.get("enrichment", "Not available"),
                    coverage_data.get("read_length_summary", ""),
                    anchor_key="coverage",
                )

            # CNV Analysis
            if should_show_cnv:
                _create_cnv_dashboard_card_with_data(
                    cnv_data.get("genetic_sex", "Not available"),
                    cnv_data.get("bin_width", "Not available"),
                    cnv_data.get("variance", "Not available"),
                    cnv_data.get(
                        "whole_chromosome_summary", "Whole chromosome: none detected"
                    ),
                    cnv_data.get("arm_summary", "Arm-level: none detected"),
                    int(cnv_data.get("whole_chromosome_count", 0)),
                    int(cnv_data.get("arm_count", 0)),
                    anchor_key="cnv",
                )

            # MGMT Analysis
            if should_show_mgmt:
                _create_mgmt_dashboard_card_with_data(
                    mgmt_data.get("status", "Not available"),
                    mgmt_data.get("methylation_percent", "Not available"),
                    mgmt_data.get("average_methylation", "Not available"),
                    mgmt_data.get("prediction_score", "Not available"),
                    mgmt_data.get("cpg_sites", "Not available"),
                    anchor_key="mgmt",
                )

            # Fusion Analysis
            if should_show_fusion:
                panel = _get_analysis_panel(sample_dir)
                _create_fusion_dashboard_card_with_data(
                    panel,
                    fusion_data.get("target_fusions", 0),
                    fusion_data.get("genome_fusions", 0),
                    fusion_data.get("target_pairs", 0),
                    fusion_data.get("target_groups", 0),
                    fusion_data.get("genome_pairs", 0),
                    fusion_data.get("genome_groups", 0),
                    anchor_key="fusion",
                )


def add_summary_section(sample_dir: Path, sample_id: str, launcher: Any = None) -> None:
    """Build the Summary section at the top of the sample detail page using ui.refreshable."""

    # Create refreshable sections synchronously for immediate rendering
    _run_info_section(sample_dir, sample_id)
    _classification_section(sample_dir, launcher)
    _analysis_section(sample_dir, launcher)

    async def _refresh_summary_cache_async() -> None:
        try:
            data = await asyncio.to_thread(
                _refresh_summary_cache_sync, sample_dir, sample_id, launcher
            )
            _set_summary_cache(sample_dir, data)
            _run_info_section.refresh()
            _classification_section.refresh()
            _analysis_section.refresh()
        except Exception as e:
            logging.debug(f"[Summary] Async refresh failed: {e}")

    def _schedule_refresh() -> None:
        try:
            if background_tasks is None:
                raise RuntimeError("NiceGUI background tasks unavailable")
            background_tasks.create(
                _refresh_summary_cache_async(),
                name="summary-refresh",
            )
        except RuntimeError:
            # If no running loop, fall back to sync refresh (still updates cache)
            data = _refresh_summary_cache_sync(sample_dir, sample_id, launcher)
            _set_summary_cache(sample_dir, data)
            _run_info_section.refresh()
            _classification_section.refresh()
            _analysis_section.refresh()

    # Initial async load shortly after page render
    from robin.gui.theme import client_timer, stop_timer

    client_timer(0.2, _refresh_summary_cache_async, once=True)
    # Periodic refresh timer (every 30 seconds)
    refresh_timer = client_timer(
        30.0, _refresh_summary_cache_async, active=True, immediate=False
    )
    try:
        def _on_disconnect_cleanup() -> None:
            stop_timer(refresh_timer)
            _clear_summary_cache(sample_dir)

        ui.context.client.on_disconnect(_on_disconnect_cleanup)
    except Exception:
        pass


def _refresh_summary_cache_sync(
    sample_dir: Path, sample_id: str, launcher: Any = None
) -> Dict[str, Any]:
    """Compute summary data in a background thread."""
    workflow_steps, display_config, viewer_role = launcher_visibility_context(launcher)
    data: Dict[str, Any] = {
        "run_info": _extract_run_information(sample_dir, sample_id),
        "classification_data": _extract_classification_data(
            sample_dir,
            active_classifiers=get_enabled_classification_steps(workflow_steps),
        ),
        "analysis_data": {},
    }

    # Analysis data (only compute enabled sections)
    analysis_data: Dict[str, Any] = {}
    if is_section_visible("target", workflow_steps=workflow_steps, display_config=display_config, viewer_role=viewer_role):
        analysis_data["coverage"] = _extract_coverage_data(sample_dir)
    if is_section_visible("cnv", workflow_steps=workflow_steps, display_config=display_config, viewer_role=viewer_role):
        analysis_data["cnv"] = _extract_cnv_data(sample_dir)
    if is_section_visible("mgmt", workflow_steps=workflow_steps, display_config=display_config, viewer_role=viewer_role):
        analysis_data["mgmt"] = _extract_mgmt_data(sample_dir)
    if is_section_visible("fusion", workflow_steps=workflow_steps, display_config=display_config, viewer_role=viewer_role):
        analysis_data["fusion"] = _extract_fusion_data(sample_dir)
    if is_section_visible("itd", workflow_steps=workflow_steps, display_config=display_config, viewer_role=viewer_role):
        analysis_data["itd"] = _extract_itd_data(sample_dir)

    data["analysis_data"] = analysis_data
    return data


def _scroll_to_classification_detail(anchor_key: str) -> None:
    """Scroll to the detailed classification panel for this tool (design.md §8)."""
    safe = "".join(c for c in anchor_key if c.isalnum() or c in "_-")
    if not safe:
        return
    try:
        ui.run_javascript(
            f'document.getElementById("classification-detail-{safe}")'
            f'?.scrollIntoView({{behavior:"smooth",block:"start"}})'
        )
    except Exception:
        pass


def _scroll_to_analysis_detail(anchor_key: str) -> None:
    """Scroll to the detailed analysis section (coverage, CNV, MGMT, fusion). design.md §9."""
    safe = "".join(c for c in anchor_key if c.isalnum() or c in "_-")
    if not safe:
        return
    try:
        ui.run_javascript(
            f'document.getElementById("analysis-detail-{safe}")'
            f'?.scrollIntoView({{behavior:"smooth",block:"start"}})'
        )
    except Exception:
        pass


def _create_classification_dashboard_card_with_data(
    title: str,
    classification: str,
    confidence: float,
    confidence_level: str,
    features: int,
    icon: str,
    description: str,
    anchor_key: str,
) -> None:
    """Classification Insight card — design.md §8; click scrolls to detail expansion."""
    fraction = max(0.0, min(1.0, float(confidence)))
    tier = get_confidence_ui_tier(anchor_key, fraction)

    def _on_card_click() -> None:
        _scroll_to_classification_detail(anchor_key)

    with (
        ui.element("div")
        .classes(
            "robin-card robin-card--informational robin-card--interactive "
            "classification-insight-card w-full min-w-0 select-none"
        )
        .on("click", _on_card_click)
    ):
        with ui.column().classes("w-full min-w-0 gap-2 p-2 md:p-3"):
            with ui.row().classes("items-center gap-2 min-w-0"):
                ui.icon(icon).classes("classification-insight-icon")
                ui.label(title).classes("classification-insight-model flex-1 min-w-0")
            _cls_title = classification.replace('"', "'")
            ui.label(classification).classes(
                "classification-insight-result w-full"
            ).props(f'title="{_cls_title}"')
            with ui.element("div").classes("classification-insight-track w-full"):
                ui.element("div").classes(
                    f"classification-insight-bar classification-insight-bar--{tier}"
                ).style(f"width: {fraction * 100.0}%")
            with ui.row().classes(
                "w-full justify-between items-baseline gap-2 flex-wrap"
            ):
                ui.label(f"Confidence: {fraction:.2f}").classes(
                    "classification-insight-meta"
                )
                ui.label(f"Features: {features:,}").classes(
                    "classification-insight-meta"
                )
            ui.label(confidence_level).classes(
                f"classification-insight-level classification-insight-level--{tier}"
            )
            ui.label(description).classes("classification-insight-foot")


def _create_classification_dashboard_card(title: str, classification: str, icon: str, description: str) -> Dict[str, Any]:
    """Create a compact classification dashboard card with detailed information. Returns labels for updating."""
    with ui.card().classes("robin-card flex-1"):
        with ui.row().classes("flex items-center justify-between mb-2"):
            # Title
            ui.label(title).classes("robin-card__title")
            
            # Icon in circular background
            with ui.row().classes("w-7 h-7 robin-bg-info rounded-full flex items-center justify-center"):
                ui.icon(icon).classes("w-3.5 h-3.5 robin-text-info")
        
        # Main classification result with confidence badge
        with ui.row().classes("flex items-center justify-between mb-1"):
            classification_label = ui.label(classification).classes("text-xl font-bold robin-text")
            # Confidence level badge
            confidence_badge = ui.label("Loading...").classes("px-2 py-1 text-xs font-medium rounded-full robin-bg-neutral robin-text-muted")
        
        # Compact details in a single row
        with ui.row().classes("flex items-center justify-between mb-1"):
            confidence_label = ui.label("Confidence: Loading...").classes("text-xs font-medium robin-text-muted")
            features_label = ui.label("Features: Loading...").classes("text-xs robin-text-muted")
        
        # Description
        ui.label(description).classes("robin-card__description")
        
        return {
            "classification": classification_label,
            "confidence": confidence_label,
            "confidence_badge": confidence_badge,
            "features": features_label
        }


def _create_classification_card(
    title: str,
    classification: str,
    confidence: str,
    confidence_level: str,
    features: str = "",
    features_label: str = "",
    model: str = "",
) -> Dict[str, Any]:
    """Create a classification summary card. Returns labels for updating."""
    labels = {}
    with ui.card().classes("flex-1 elevation-4 rounded-xl robin-bg-info border-l-4 border-blue-500"):
        ui.label(f"{title}").classes("font-bold robin-text-info mb-2")
        ui.separator().classes().style("border: 1px solid var(--md-primary)")
        labels["classification"] = ui.label(f"Class: {classification}").classes("font-bold text-medium robin-text-info")
        confidence_color = _get_confidence_color(confidence_level)
        labels["confidence"] = ui.label(f"Confidence: {confidence}").classes(f"text-sm {confidence_color}")
        labels["confidence_level"] = ui.label(confidence_level).classes(f"text-sm {confidence_color}")
        if model:
            ui.label(f"Model: {model}").classes("text-sm robin-text-info")
        if features and features_label:
            labels["features"] = ui.label(f"Features: {features_label}").classes("text-sm robin-text-info")

    return labels


def _parse_target_coverage_x(target_coverage: str) -> float | None:
    try:
        return float(str(target_coverage).replace("x", "").strip())
    except (ValueError, AttributeError, TypeError):
        return None


def _coverage_depth_tier(coverage_num: float) -> str:
    if coverage_num >= 30:
        return "high"
    if coverage_num >= 20:
        return "medium"
    return "low"


def _create_coverage_dashboard_card_with_data(
    quality: str,
    target_coverage: str,
    global_coverage: str,
    enrichment: str,
    read_length_summary: str = "",
    anchor_key: str = "coverage",
) -> None:
    """Coverage insight card — same shell as classification (design.md §9)."""
    cov_num = _parse_target_coverage_x(target_coverage)
    if cov_num is not None:
        tier = _coverage_depth_tier(cov_num)
    else:
        tier = "low"

    def _on_click() -> None:
        _scroll_to_analysis_detail(anchor_key)

    _q = quality.replace('"', "'")
    with (
        ui.element("div")
        .classes(
            "robin-card robin-card--informational robin-card--interactive "
            "classification-insight-card w-full min-w-0 select-none"
        )
        .on("click", _on_click)
    ):
        with ui.column().classes("w-full min-w-0 gap-2 p-2 md:p-3"):
            with ui.row().classes("items-center gap-2 min-w-0"):
                ui.icon("analytics").classes("classification-insight-icon")
                ui.label("Coverage analysis").classes(
                    "classification-insight-model flex-1 min-w-0"
                )
            ui.label(quality).classes("classification-insight-result w-full").props(
                f'title="{_q}"'
            )
            with ui.row().classes(
                "w-full justify-between items-baseline gap-2 flex-wrap"
            ):
                ui.label(f"Target: {target_coverage}").classes(
                    f"classification-insight-level classification-insight-level--{tier}"
                )
            with ui.column().classes("w-full gap-1"):
                ui.label(f"Global: {global_coverage}").classes(
                    "classification-insight-meta"
                )
                ui.label(f"Targets: {target_coverage}").classes(
                    "classification-insight-meta"
                )
                ui.label(f"Enrichment: {enrichment}").classes(
                    "classification-insight-meta"
                )
                if read_length_summary:
                    ui.label(read_length_summary).classes("classification-insight-meta")
            with ui.row().classes("gap-1 flex-wrap"):
                ui.label("≥30x").classes(
                    "analysis-insight-pill analysis-insight-pill--emerald"
                )
                ui.label("≥20x").classes("analysis-insight-pill analysis-insight-pill--sky")
                ui.label("≥10x").classes(
                    "analysis-insight-pill analysis-insight-pill--amber"
                )
                ui.label("<10x").classes("analysis-insight-pill analysis-insight-pill--rose")
            ui.label("Target panel coverage quality and depth").classes(
                "classification-insight-foot"
            )


def _create_coverage_dashboard_card() -> Dict[str, Any]:
    """Create a compact coverage analysis dashboard card. Returns labels for updating."""
    with ui.card().classes("robin-card flex-1"):
        with ui.row().classes("flex items-center justify-between mb-2"):
            # Title
            ui.label("Coverage Analysis").classes("robin-card__title")
            
            # Icon in circular background
            with ui.row().classes("w-7 h-7 robin-bg-info rounded-full flex items-center justify-center"):
                ui.icon("analytics").classes("w-3.5 h-3.5 robin-text-info")
        
        # Main quality result with badge
        with ui.row().classes("flex items-center justify-between mb-1"):
            quality_label = ui.label("Loading...").classes("text-xl font-bold robin-text")
            # Coverage badge
            coverage_badge = ui.label("--x").classes("px-2 py-1 text-xs font-medium rounded-full robin-bg-neutral robin-text-muted")
        
        # Coverage details in compact layout
        with ui.column().classes("mb-2"):
            global_coverage_label = ui.label("Global: Loading...").classes("text-xs robin-text-muted")
            target_coverage_label = ui.label("Targets: Loading...").classes("text-xs robin-text-muted")
            enrichment_label = ui.label("Enrichment: Loading...").classes("text-xs robin-text-muted")
        
        # Coverage thresholds as small badges
        with ui.row().classes("gap-1 flex-wrap"):
            ui.label("≥30x").classes("px-1 py-0.5 text-xs robin-bg-success robin-text-success rounded")
            ui.label("≥20x").classes("px-1 py-0.5 text-xs robin-bg-info robin-text-info rounded")
            ui.label("≥10x").classes("px-1 py-0.5 text-xs robin-bg-warning robin-text-warning rounded")
            ui.label("<10x").classes("px-1 py-0.5 text-xs robin-bg-error robin-text-error rounded")
        
        return {
            "quality": quality_label,
            "coverage_badge": coverage_badge,
            "global_coverage": global_coverage_label,
            "target_coverage": target_coverage_label,
            "enrichment": enrichment_label
        }


def _create_cnv_dashboard_card_with_data(
    genetic_sex: str,
    bin_width: str,
    variance: str,
    whole_chromosome_summary: str,
    arm_summary: str,
    whole_chromosome_count: int = 0,
    arm_count: int = 0,
    anchor_key: str = "cnv",
) -> None:
    """CNV insight card — design.md §9."""
    def _on_click() -> None:
        _scroll_to_analysis_detail(anchor_key)

    _gs = genetic_sex.replace('"', "'")
    _whole = whole_chromosome_summary.replace('"', "'")
    _arm = arm_summary.replace('"', "'")
    with (
        ui.element("div")
        .classes(
            "robin-card robin-card--informational robin-card--interactive "
            "classification-insight-card w-full min-w-0 select-none"
        )
        .on("click", _on_click)
    ):
        with ui.column().classes("w-full min-w-0 gap-2 p-2 md:p-3"):
            with ui.row().classes("items-center gap-2 min-w-0"):
                ui.icon("person").classes("classification-insight-icon")
                ui.label("Copy number (CNV)").classes(
                    "classification-insight-model flex-1 min-w-0"
                )
            ui.label(genetic_sex).classes("classification-insight-result w-full").props(
                f'title="{_gs}"'
            )
            ui.label(whole_chromosome_summary).classes(
                "classification-insight-meta w-full truncate"
            ).props(f'title="{_whole}"')
            ui.label(arm_summary).classes(
                "classification-insight-meta w-full truncate"
            ).props(f'title="{_arm}"')
            with ui.column().classes("w-full gap-1"):
                ui.label(f"Bin width: {bin_width}").classes("classification-insight-meta")
                ui.label(f"Variance: {variance}").classes("classification-insight-meta")
            with ui.row().classes("gap-1 flex-wrap"):
                ui.label(f"Whole chr: {whole_chromosome_count}").classes(
                    "analysis-insight-pill analysis-insight-pill--emerald"
                )
                ui.label(f"Arm: {arm_count}").classes(
                    "analysis-insight-pill analysis-insight-pill--sky"
                )
            ui.label(
                "Copy number across the genome with breakpoint detection"
            ).classes("classification-insight-foot")


def _create_cnv_dashboard_card() -> Dict[str, Any]:
    """Create a compact CNV analysis dashboard card. Returns labels for updating."""
    with ui.card().classes("robin-card flex-1"):
        with ui.row().classes("flex items-center justify-between mb-2"):
            # Title
            ui.label("Copy Number Analysis").classes("robin-card__title")
            
            # Icon in circular background
            with ui.row().classes("w-7 h-7 robin-bg-violet rounded-full flex items-center justify-center"):
                ui.icon("person").classes("w-3.5 h-3.5 robin-text-violet")
        
        # Main genetic sex result
        genetic_sex_label = ui.label("Loading...").classes("text-xl font-bold robin-text mb-1")
        
        # Analysis details in compact layout
        with ui.column().classes("mb-2"):
            bin_width_label = ui.label("Bin Width: Loading...").classes("text-xs robin-text-muted")
            variance_label = ui.label("Variance: Loading...").classes("text-xs robin-text-muted")
        
        # CNV counts as badges
        with ui.row().classes("gap-2 mb-1"):
            gained_badge = ui.label("Gained: --").classes("px-2 py-1 text-xs font-medium rounded-full robin-bg-success robin-text-success")
            lost_badge = ui.label("Lost: --").classes("px-2 py-1 text-xs font-medium rounded-full robin-bg-error robin-text-error")
        
        # Description
        ui.label("Copy number analysis across genome with breakpoint detection").classes("robin-card__description")
        
        return {
            "genetic_sex": genetic_sex_label,
            "bin_width": bin_width_label,
            "variance": variance_label,
            "gained": gained_badge,
            "lost": lost_badge
        }


def _create_mgmt_dashboard_card_with_data(
    status: str,
    methylation_percent: str,
    average_methylation: str,
    prediction_score: str,
    cpg_sites: str,
    anchor_key: str = "mgmt",
) -> None:
    """MGMT insight card — design.md §9."""
    try:
        meth_num = float(str(methylation_percent).replace("%", "").strip())
    except (ValueError, AttributeError, TypeError):
        meth_num = None

    if meth_num is not None:
        if meth_num > 10:
            tier = "high"
        elif meth_num > 5:
            tier = "medium"
        else:
            tier = "low"
    else:
        tier = "low"

    def _on_click() -> None:
        _scroll_to_analysis_detail(anchor_key)

    _st = status.replace('"', "'")
    with (
        ui.element("div")
        .classes(
            "robin-card robin-card--informational robin-card--interactive "
            "classification-insight-card w-full min-w-0 select-none"
        )
        .on("click", _on_click)
    ):
        with ui.column().classes("w-full min-w-0 gap-2 p-2 md:p-3"):
            with ui.row().classes("items-center gap-2 min-w-0"):
                ui.icon("science").classes("classification-insight-icon")
                ui.label("MGMT methylation").classes(
                    "classification-insight-model flex-1 min-w-0"
                )
            ui.label(status).classes("classification-insight-result w-full").props(
                f'title="{_st}"'
            )
            with ui.row().classes(
                "w-full justify-between items-baseline gap-2 flex-wrap"
            ):
                ui.label(f"Methylation: {methylation_percent}").classes(
                    f"classification-insight-level classification-insight-level--{tier}"
                )
                ui.label("Promoter %").classes("classification-insight-meta")
            with ui.column().classes("w-full gap-1"):
                ui.label(f"Average: {average_methylation}").classes(
                    "classification-insight-meta"
                )
                ui.label(f"Score: {prediction_score}").classes(
                    "classification-insight-meta"
                )
            ui.label(
                f"Status from methylation at {cpg_sites} CpG sites"
            ).classes("classification-insight-foot")


def _create_mgmt_dashboard_card() -> Dict[str, Any]:
    """Create a compact MGMT analysis dashboard card. Returns labels for updating."""
    with ui.card().classes("robin-card flex-1"):
        with ui.row().classes("flex items-center justify-between mb-2"):
            # Title
            ui.label("MGMT Analysis").classes("robin-card__title")
            
            # Icon in circular background
            with ui.row().classes("w-7 h-7 robin-bg-caution rounded-full flex items-center justify-center"):
                ui.icon("science").classes("w-3.5 h-3.5 robin-text-caution")
        
        # Main status result with badge
        with ui.row().classes("flex items-center justify-between mb-1"):
            status_label = ui.label("Loading...").classes("text-xl font-bold robin-text")
            # Methylation badge
            methylation_badge = ui.label("--%").classes("px-2 py-1 text-xs font-medium rounded-full robin-bg-neutral robin-text-muted")
        
        # Analysis details in compact layout
        with ui.column().classes("mb-2"):
            average_methylation_label = ui.label("Average: Loading...").classes("text-xs robin-text-muted")
            prediction_score_label = ui.label("Score: Loading...").classes("text-xs robin-text-muted")
        
        # Description
        cpg_sites_label = ui.label("MGMT status determined from methylation analysis of -- CpG sites").classes("robin-card__description")
        
        return {
            "status": status_label,
            "methylation_badge": methylation_badge,
            "average_methylation": average_methylation_label,
            "prediction_score": prediction_score_label,
            "cpg_sites": cpg_sites_label
        }


def _create_fusion_dashboard_card_with_data(
    panel: str,
    target_fusions: int,
    genome_fusions: int,
    target_pairs: int = 0,
    target_groups: int = 0,
    genome_pairs: int = 0,
    genome_groups: int = 0,
    anchor_key: str = "fusion",
) -> None:
    """Fusion insight card — design.md §9 (no single % metric; no bar)."""

    def _on_click() -> None:
        _scroll_to_analysis_detail(anchor_key)

    if target_pairs > 0 or target_groups > 0:
        target_badge = f"{target_pairs} pairs, {target_groups} groups"
    else:
        target_badge = f"{target_fusions} target fusions"

    if genome_pairs > 0 or genome_groups > 0:
        genome_line = f"{genome_pairs} pairs, {genome_groups} groups"
    else:
        genome_line = f"{genome_fusions} genome-wide fusions"

    _panel = panel.replace('"', "'")
    main_line = f"Panel: {panel}"
    with (
        ui.element("div")
        .classes(
            "robin-card robin-card--informational robin-card--interactive "
            "classification-insight-card w-full min-w-0 select-none"
        )
        .on("click", _on_click)
    ):
        with ui.column().classes("w-full min-w-0 gap-2 p-2 md:p-3"):
            with ui.row().classes("items-center gap-2 min-w-0"):
                ui.icon("merge").classes("classification-insight-icon")
                ui.label("Fusion analysis").classes(
                    "classification-insight-model flex-1 min-w-0"
                )
            ui.label(main_line).classes("classification-insight-result w-full").props(
                f'title="{_panel}"'
            )
            with ui.row().classes(
                "w-full justify-between items-start gap-2 flex-wrap"
            ):
                ui.label(target_badge).classes(
                    "analysis-insight-pill analysis-insight-pill--sky"
                )
            with ui.column().classes("w-full gap-1"):
                ui.label(genome_line).classes("classification-insight-meta")
            ui.label(
                "Candidates from reads with supplementary alignments"
            ).classes("classification-insight-foot")


def _create_fusion_dashboard_card() -> Dict[str, Any]:
    """Create a compact fusion analysis dashboard card. Returns labels for updating."""
    with ui.card().classes("robin-card flex-1"):
        with ui.row().classes("flex items-center justify-between mb-2"):
            # Title
            ui.label("Fusion Analysis").classes("robin-card__title")
            
            # Icon in circular background
            with ui.row().classes("w-7 h-7 robin-bg-success rounded-full flex items-center justify-center"):
                ui.icon("merge").classes("w-3.5 h-3.5 robin-text-success")
        
        # Panel info and main result
        with ui.row().classes("flex items-center justify-between mb-1"):
            panel_label = ui.label("Panel: --").classes("text-sm font-medium robin-text-muted")
            target_fusions_badge = ui.label("-- target fusions").classes("px-2 py-1 text-xs font-medium rounded-full robin-bg-info robin-text-info")
        
        # Analysis details in compact layout
        with ui.column().classes("mb-2"):
            genome_fusions_label = ui.label("-- genome wide fusions").classes("text-xs robin-text-muted")
        
        # Description
        ui.label("Fusion candidates identified from reads with supplementary alignments").classes("robin-card__description")
        
        return {
            "panel": panel_label,
            "target_fusions": target_fusions_badge,
            "genome_fusions": genome_fusions_label
        }






def _fmt_master_csv_integer(v: Optional[str]) -> Optional[str]:
    """Format integer counters from master.csv without float precision loss on large values."""
    if v is None or not str(v).strip():
        return None
    s = str(v).replace(",", "").strip()
    try:
        if "e" in s.lower():
            n = int(float(s))
        elif "." in s:
            n = int(float(s))
        else:
            n = int(s)
        return f"{n:,}"
    except (ValueError, OverflowError, TypeError):
        out = str(v).strip()
        return out or None


def _get_analysis_panel(sample_dir: Path) -> str:
    """Get the analysis panel from master.csv"""
    try:
        master_csv_path = sample_dir / "master.csv"
        if master_csv_path.exists():
            with master_csv_path.open("r", newline="") as fh:
                reader = csv.DictReader(fh)
                row = next(reader, None)
            if row:
                panel = row.get("analysis_panel", "")
                if panel and str(panel).strip() != "":
                    return str(panel).strip()
        # No fallback to rCNS2 - return empty string if not found
        return ""
    except Exception:
        # No fallback to rCNS2 - return empty string if error
        return ""


def _apply_master_csv_to_run_info(sample_dir: Path, run_info: Dict[str, str]) -> None:
    """Merge first row of master.csv into run_info.

    Maps typical columns to Run summary tiles:

    - ``run_info_run_time`` → run time (local clock, with seconds)
    - ``run_info_device`` / ``devices`` → Device
    - ``run_info_model`` / ``basecall_models`` → Basecall model
    - ``modbase_models`` → Modbase model
    - ``run_info_flow_cell`` / ``flowcell_ids`` → Flow cell
    - ``analysis_panel`` → Analysis panel
    - ``counter_bam_passed`` / ``counter_bam_failed`` / ``counter_bases_count`` /
      ``counter_mapped_count`` / ``counter_unmapped_count`` /
      ``counter_mapped_bases`` / ``counter_unmapped_bases`` → BAM / bases tiles
    - ``bam_tracking_counter`` / ``bam_tracking_total_files`` → BAM batches (current / total)
    """
    master_path = sample_dir / "master.csv"
    if not master_path.exists():
        return

    def get_ci(r: Dict[str, str], key: str) -> Optional[str]:
        for k, v in r.items():
            if k and k.strip().lower() == key.lower():
                return v
        return None

    try:
        with master_path.open("r", newline="") as f:
            reader = csv.DictReader(f)
            row = next(reader, None)
        if not row:
            return

        model_val = get_ci(row, "run_info_model") or get_ci(row, "basecall_models")
        if model_val and str(model_val).strip():
            run_info["model"] = str(model_val).strip()

        modbase_model_val = get_ci(row, "modbase_models")
        if modbase_model_val and str(modbase_model_val).strip():
            run_info["modbase_model"] = str(modbase_model_val).strip()

        device_val = get_ci(row, "run_info_device") or get_ci(row, "devices")
        if device_val and str(device_val).strip():
            run_info["device"] = str(device_val).strip()

        flowcell_val = get_ci(row, "run_info_flow_cell") or get_ci(
            row, "flowcell_ids"
        )
        if flowcell_val and str(flowcell_val).strip():
            run_info["flow_cell"] = str(flowcell_val).strip()

        panel_val = get_ci(row, "analysis_panel")
        if panel_val and str(panel_val).strip():
            run_info["panel"] = str(panel_val).strip()

        run_time_val = get_ci(row, "run_info_run_time")
        if run_time_val and str(run_time_val).strip():
            try:
                raw_ts = str(run_time_val).strip().replace("Z", "+00:00")
                dt = datetime.fromisoformat(raw_ts)
                if dt.tzinfo is not None:
                    dt = dt.astimezone()
                run_info["run_time"] = dt.strftime("%Y-%m-%d %H:%M:%S")
            except Exception:
                pass

        for csv_key, ri_key in (
            ("counter_bam_passed", "bam_passed"),
            ("counter_bam_failed", "bam_failed"),
            ("counter_bases_count", "total_bases"),
            ("counter_mapped_count", "mapped_reads"),
            ("counter_unmapped_count", "unmapped_reads"),
            ("counter_mapped_bases", "mapped_bases"),
            ("counter_unmapped_bases", "unmapped_bases"),
        ):
            raw = get_ci(row, csv_key)
            if raw is not None and str(raw).strip() != "":
                fv = _fmt_master_csv_integer(raw)
                if fv:
                    run_info[ri_key] = fv

        btc = get_ci(row, "bam_tracking_counter")
        btt = get_ci(row, "bam_tracking_total_files")
        parts = []
        if btc is not None and str(btc).strip() != "":
            parts.append(_fmt_master_csv_integer(btc) or str(btc).strip())
        if btt is not None and str(btt).strip() != "":
            parts.append(_fmt_master_csv_integer(btt) or str(btt).strip())
        if len(parts) == 2:
            run_info["bam_batches"] = f"{parts[0]} / {parts[1]}"
        elif len(parts) == 1:
            run_info["bam_batches"] = parts[0]
    except Exception:
        pass


def _extract_run_information(sample_dir: Path, sample_id: str) -> Dict[str, str]:
    """Extract run information from sample directory."""
    run_info = {
        "run_time": "Not available",
        "model": "Not available",
        "modbase_model": "Not available",
        "device": "Not available",
        "flow_cell": "Not available",
        "panel": "Not available",
        "bam_passed": "Not available",
        "bam_failed": "Not available",
        "total_bases": "Not available",
        "mapped_reads": "Not available",
        "unmapped_reads": "Not available",
        "bam_batches": "Not available",
    }

    try:
        # Try to get run time from file modification times
        if sample_dir.exists():
            latest_time = 0
            for file_path in sample_dir.rglob("*"):
                if file_path.is_file():
                    mtime = file_path.stat().st_mtime
                    if mtime > latest_time:
                        latest_time = mtime
            if latest_time > 0:
                run_info["run_time"] = datetime.fromtimestamp(latest_time).strftime(
                    "%Y-%m-%d %H:%M"
                )

        # Try to extract from various metadata files (search recursively)
        metadata_files = [
            "sample_metadata.json",
            "run_info.json",
            "sequencing_summary.txt",
        ]

        for metadata_file in metadata_files:
            candidate_paths: List[Path] = []
            direct_path = sample_dir / metadata_file
            if direct_path.exists():
                candidate_paths = [direct_path]
            else:
                candidate_paths = list(sample_dir.rglob(metadata_file))

            for file_path in candidate_paths:
                if metadata_file.endswith(".json"):
                    try:
                        with open(file_path, "r") as f:
                            data = json.load(f)
                            if "model" in data and data["model"]:
                                run_info["model"] = str(data["model"]).strip()
                            if "device" in data and data["device"]:
                                run_info["device"] = str(data["device"]).strip()
                            if "flow_cell" in data and data["flow_cell"]:
                                run_info["flow_cell"] = str(data["flow_cell"]).strip()
                    except Exception:
                        pass
                # Stop early if we have all fields
                if all(
                    run_info[k] != "Not available"
                    for k in ["run_time", "model", "device", "flow_cell"]
                ):
                    break
            # Stop early if complete
            if all(
                run_info[k] != "Not available"
                for k in ["run_time", "model", "device", "flow_cell"]
            ):
                break
    except Exception:
        pass

    _apply_master_csv_to_run_info(sample_dir, run_info)
    if run_info["model"] == "Not available":
        run_info["model"] = "Missing"
    if run_info["modbase_model"] == "Not available":
        run_info["modbase_model"] = "Missing"

    return run_info


def _extract_coverage_data(sample_dir: Path) -> Dict[str, Any]:
    """Extract coverage analysis data using the same logic as the coverage component."""
    coverage_data = {
        "quality": "Not available",
        "global_coverage": "Not available",
        "target_coverage": "Not available",
        "enrichment": "Not available",
        "read_length_summary": "",
        **coverage_read_length_export_fields(None),
    }

    try:
        # Use the same file reading logic as the coverage component
        cov_main = sample_dir / "coverage_main.csv"
        bed_cov = sample_dir / "bed_coverage_main.csv"

        global_cov = None
        target_cov_v = None
        enrich_v = None

        # Read coverage_main.csv for global coverage (same as coverage component)
        if cov_main.exists():
            try:
                import pandas as pd

                cov_df = pd.read_csv(
                    cov_main,
                    usecols=lambda c: c in {"#rname", "covbases", "endpos"},
                    dtype={"covbases": "float64", "endpos": "float64"},
                )

                # Calculate global coverage using the same formula as coverage component
                if "covbases" in cov_df.columns and "endpos" in cov_df.columns:
                    global_cov = calculate_coverage_metrics(
                        cov_df,
                        pd.DataFrame(columns=["bases", "length"]),
                        resolve_plotting_reference_contig_scope(),
                    )["global_coverage"]
                    if global_cov is not None:
                        global_cov = float(global_cov)
                        coverage_data["global_coverage"] = f"{global_cov:.2f}x"
            except Exception as e:
                logging.debug(f"   MGMT: <access denied>: {e}")
                pass

        # Read bed_coverage_main.csv for target coverage (same as coverage component)
        if bed_cov.exists():
            try:
                import pandas as pd

                bed_df = pd.read_csv(
                    bed_cov,
                    usecols=lambda c: c in {"chrom", "bases", "length", "endpos", "startpos"},
                    dtype={
                        "bases": "float64",
                        "length": "float64",
                        "endpos": "float64",
                        "startpos": "float64",
                    },
                )

                # Calculate target coverage using the same formula as coverage component
                if "bases" in bed_df.columns:
                    target_cov_v = calculate_coverage_metrics(
                        pd.DataFrame(columns=["covbases", "endpos"]),
                        bed_df,
                        resolve_plotting_reference_contig_scope(),
                    )["target_coverage"]
                    if target_cov_v is not None:
                        target_cov_v = float(target_cov_v)
                        coverage_data["target_coverage"] = f"{target_cov_v:.2f}x"
                        coverage_data["quality"] = coverage_quality_name(target_cov_v)
            except Exception as e:
                logging.debug(f"   MGMT: <access denied>: {e}")
                pass

        # Calculate enrichment if we have both values (same logic as coverage component)
        if global_cov is not None and target_cov_v is not None and global_cov > 0:
            enrich_v = target_cov_v / global_cov
            coverage_data["enrichment"] = f"{enrich_v:.2f}x"

        length_stats = load_on_off_target_length_stats(sample_dir)
        coverage_data["read_length_summary"] = read_length_summary_line(length_stats)
        coverage_data.update(coverage_read_length_export_fields(length_stats))

    except Exception as e:
        logging.debug(f"   MGMT: <access denied>: {e}")
        pass

    return coverage_data


def _extract_cnv_data(sample_dir: Path) -> Dict[str, Any]:
    """Extract CNV analysis data using the same methods as the CNV component."""
    cnv_data: Dict[str, Any] = {
        "genetic_sex": "Not available",
        "bin_width": "Not available",
        "variance": "Not available",
        "whole_chromosome_summary": "Whole chromosome: none detected",
        "arm_summary": "Arm-level: none detected",
        "whole_chromosome_count": 0,
        "arm_count": 0,
    }

    try:
        # Load CNV_dict.npy for bin width and variance (same as CNV component)
        cnv_dict_npy = sample_dir / "CNV_dict.npy"
        if cnv_dict_npy.exists():
            try:
                import numpy as np

                cnv_dict = np.load(cnv_dict_npy, allow_pickle=True).item()
                if isinstance(cnv_dict, dict):
                    if "bin_width" in cnv_dict:
                        bin_width = cnv_dict["bin_width"]
                        if isinstance(bin_width, (int, float)):
                            cnv_data["bin_width"] = f"{bin_width:,}"
                    if "variance" in cnv_dict:
                        variance = cnv_dict["variance"]
                        if isinstance(variance, (int, float)):
                            cnv_data["variance"] = f"{variance:.3f}"
            except Exception as e:
                logging.debug(f"   CNV dict load failed: {e}")
                pass

        # Load XYestimate.pkl for genetic sex (same as CNV component)
        xy_pkl = sample_dir / "XYestimate.pkl"
        if xy_pkl.exists():
            try:
                import pickle

                with xy_pkl.open("rb") as f:
                    xy = pickle.load(f)
                if xy:
                    cnv_data["genetic_sex"] = str(xy)
            except Exception as e:
                logging.debug(f"   XY estimate load failed: {e}")
                pass

        events = detect_cnv_events_for_sample(sample_dir)
        whole_text, arm_text = format_cnv_events_card_lines(events)
        cnv_data["whole_chromosome_summary"] = whole_text
        cnv_data["arm_summary"] = arm_text
        cnv_data["whole_chromosome_count"] = sum(
            1 for event in events if event.event_type.startswith("WHOLE_CHR_")
        )
        cnv_data["arm_count"] = sum(
            1 for event in events if not event.event_type.startswith("WHOLE_CHR_")
        )

    except Exception as e:
        logging.debug(f"   CNV summary extraction failed: {e}")
        pass

    return cnv_data


def _extract_mgmt_data(sample_dir: Path) -> Dict[str, Any]:
    """Extract MGMT analysis data using the same logic as the MGMT component."""
    mgmt_data = {
        "status": "Not available",
        "methylation_percent": "Not available",
        "average_methylation": "Not available",
        "prediction_score": "Not available",
        "cpg_sites": "Not available",
    }

    try:
        # Use the same file discovery logic as the MGMT component
        # First check for final_mgmt.csv files (highest priority)
        final_files = list(sample_dir.glob("final_mgmt.csv"))
        current_count: Optional[int] = None
        if final_files:
            latest_csv = final_files[0]
        else:
            # Fallback to numeric-prefixed files
            csv_files = list(sample_dir.glob("*_mgmt.csv"))
            if not csv_files:
                return mgmt_data

            # Find the latest MGMT CSV file (same logic as MGMT component)
            def _count_from_name(p: Path) -> int:
                try:
                    return int(p.name.split("_")[0])
                except Exception as e:
                    logging.debug(f"   MGMT: <access denied>: {e}")
                    return -1

            latest_csv = max(csv_files, key=_count_from_name)
            current_count = _count_from_name(latest_csv)

        # Read the latest MGMT CSV file
        try:
            import pandas as pd

            required_cols = {"status", "pred", "average"}
            df = pd.read_csv(
                latest_csv,
                usecols=lambda c: c in required_cols,
                nrows=1,
                dtype=str,
            )

            # Extract data using the same column names as the MGMT component
            if "status" in df.columns:
                status = str(df.get("status", pd.Series(["Unknown"])).iloc[0])
                mgmt_data["status"] = status
            elif "pred" in df.columns:
                # Convert prediction score to status (same logic as MGMT component)
                try:
                    pred_val = float(df.get("pred", pd.Series([0.0])).iloc[0])
                    if pred_val > 0.1:
                        mgmt_data["status"] = "Methylated"
                    else:
                        mgmt_data["status"] = "Unmethylated"
                except Exception as e:
                    logging.debug(f"   MGMT: <access denied>: {e}")
                    pass

            if "average" in df.columns:
                try:
                    avg_val = float(df.get("average", pd.Series([0.0])).iloc[0])
                    mgmt_data["average_methylation"] = f"{avg_val:.1f}%"
                    mgmt_data["methylation_percent"] = f"{avg_val:.1f}%"
                except Exception as e:
                    logging.debug(f"   MGMT: <access denied>: {e}")
                    pass

            if "pred" in df.columns:
                try:
                    pred_val = float(df.get("pred", pd.Series([0.0])).iloc[0])
                    prediction_fraction = pred_val / 100.0 if pred_val > 1.0 else pred_val
                    mgmt_data["prediction_score"] = f"{prediction_fraction:.2f}"
                except Exception as e:
                    logging.debug(f"   MGMT: <access denied>: {e}")
                    pass

            # Count CPG sites from the BED file if available
            if current_count is None:
                bed_candidates = [
                    sample_dir / "final_mgmt.bed",
                    sample_dir / "final_mgmt_mgmt.bed",
                ]
            else:
                bed_candidates = [
                    sample_dir / f"{current_count}_mgmt.bed",
                    sample_dir / f"{current_count}_mgmt_mgmt.bed",
                ]
            bed_path = next((path for path in bed_candidates if path.exists()), None)

            if bed_path is not None:
                try:
                    # Count lines in BED file to estimate CpG sites.
                    with open(bed_path, "r") as f:
                        line_count = sum(1 for line in f if line.strip())
                    mgmt_data["cpg_sites"] = line_count
                except Exception as e:
                    logging.debug(f"   MGMT: <access denied>: {e}")
                    pass

        except Exception as e:
            logging.debug(f"   MGMT: <access denied>: {e}")
            pass

    except Exception as e:
        logging.debug(f"   MGMT: <access denied>: {e}")
        pass

    return mgmt_data


def _extract_classification_data(
    sample_dir: Path, active_classifiers: Optional[set[str]] = None
) -> Dict[str, Any]:
    """Extract classification data and mark classifiers absent from the workflow.

    ``None`` preserves the historical behaviour for direct callers that do not
    have workflow metadata. The summary/TSV path always passes the active
    workflow classifiers so an unused model is not confused with a failed or
    incomplete result.
    """
    classifier_names = set(CLASSIFICATION_STEPS)
    active = classifier_names if active_classifiers is None else set(active_classifiers)
    not_used = {
        "classification": "Classifier not used",
        "confidence": "Classifier not used",
        "confidence_level": "Classifier not used",
        "features": "Classifier not used",
    }
    classification_data = {
        "sturgeon": {
            "classification": "Not available",
            "confidence": 0.0,
            "confidence_level": "Not available",
            "features": 0,
        },
        "sturgeon_v2": {
            "classification": "Not available",
            "confidence": 0.0,
            "confidence_level": "Not available",
            "features": 0,
        },
        "nanodx": {
            "classification": "Not available",
            "confidence": 0.0,
            "confidence_level": "Not available",
            "features": 0,
        },
        "pannanodx": {
            "classification": "Not available",
            "confidence": 0.0,
            "confidence_level": "Not available",
            "features": 0,
        },
        "random_forest": {
            "classification": "Not available",
            "confidence": 0.0,
            "confidence_level": "Not available",
            "features": 0,
        },
        "marlin": {
            "classification": "Not available",
            "confidence": 0.0,
            "confidence_level": "Not available",
            "features": 0,
        },
        "lamprey": {
            "classification": "Not available",
            "confidence": 0.0,
            "confidence_level": "Not available",
            "features": 0,
        },
        "tucan": {
            "classification": "Not available",
            "confidence": 0.0,
            "confidence_level": "Not available",
            "features": 0,
        },
    }
    for name in classifier_names - active:
        classification_data[name] = dict(not_used)

    try:
        # Extract Sturgeon data
        sturgeon_file = sample_dir / "sturgeon_scores.csv"
        if sturgeon_file.exists():
            try:
                with open(sturgeon_file, "r") as f:
                    reader = csv.DictReader(f)
                    for row in reader:
                        # Get the latest row (last one)
                        features = int(row.get("number_probes", 0))
                        # Find the highest scoring classification
                        max_score = 0.0
                        best_class = "Unknown"
                        for col, value in row.items():
                            if col not in ["timestamp", "number_probes"]:
                                try:
                                    score = float(value)
                                    if score > max_score:
                                        max_score = score
                                        best_class = col
                                except Exception as e:
                                    logging.debug(f"   Sturgeon: <access denied>: {e}")
                                    pass

                        classification_data["sturgeon"] = {
                            "classification": best_class,
                            "confidence": max_score,
                            "confidence_level": _get_confidence_level(max_score, "sturgeon"),
                            "features": features,
                        }
            except Exception as e:
                logging.debug(f"   Sturgeon: <access denied>: {e}")
                pass

        # Extract Sturgeon v2 data. Kept separate from sturgeon_scores.csv.
        sturgeon_v2_file = sample_dir / "sturgeon_v2_scores.csv"
        if sturgeon_v2_file.exists():
            try:
                with open(sturgeon_v2_file, "r") as f:
                    reader = csv.DictReader(f)
                    for row in reader:
                        features = int(
                            float(
                                row.get("covered_cpgs")
                                or row.get("number_probes")
                                or row.get("probes")
                                or 0
                            )
                        )
                        max_score = 0.0
                        best_class = "Unknown"
                        skip = {
                            "timestamp",
                            "number_probes",
                            "covered_cpgs",
                            "probes",
                        }
                        for col, value in row.items():
                            if col in skip:
                                continue
                            try:
                                score = float(value)
                                if score > max_score:
                                    max_score = score
                                    best_class = col
                            except Exception as e:
                                logging.debug(f"   Sturgeon v2: {e}")
                        confidence_fraction = max_score / 100.0 if max_score > 1 else max_score
                        classification_data["sturgeon_v2"] = {
                            "classification": best_class,
                            "confidence": confidence_fraction,
                            "confidence_level": _get_confidence_level(
                                confidence_fraction, "sturgeon_v2"
                            ),
                            "features": features,
                        }
            except Exception as e:
                logging.debug(f"   Sturgeon v2: <access denied>: {e}")
                pass

        # Extract NanoDX data
        nanodx_file = sample_dir / "NanoDX_scores.csv"
        if nanodx_file.exists():
            try:
                with open(nanodx_file, "r") as f:
                    reader = csv.DictReader(f)
                    for row in reader:
                        # Get the latest row (last one)
                        features = int(row.get("number_probes", 0))
                        # Find the highest scoring classification
                        max_score = 0.0
                        best_class = "Unknown"
                        for col, value in row.items():
                            if col not in ["timestamp", "number_probes"]:
                                try:
                                    score = float(value)
                                    if score > max_score:
                                        max_score = score
                                        best_class = col
                                except Exception as e:
                                    logging.debug(f"   NanoDX: <access denied>: {e}")
                                    pass

                        classification_data["nanodx"] = {
                            "classification": best_class,
                            "confidence": max_score,
                            "confidence_level": _get_confidence_level(max_score, "nanodx"),
                            "features": features,
                        }
            except Exception as e:
                logging.debug(f"   NanoDX: <access denied>: {e}")
                pass

        # Extract PanNanoDX data
        pannanodx_file = sample_dir / "PanNanoDX_scores.csv"
        if pannanodx_file.exists():
            try:
                with open(pannanodx_file, "r") as f:
                    reader = csv.DictReader(f)
                    for row in reader:
                        # Get the latest row (last one)
                        features = int(row.get("number_probes", 0))
                        # Find the highest scoring classification
                        max_score = 0.0
                        best_class = "Unknown"
                        for col, value in row.items():
                            if col not in ["timestamp", "number_probes"]:
                                try:
                                    score = float(value)
                                    if score > max_score:
                                        max_score = score
                                        best_class = col
                                except Exception as e:
                                    logging.debug(f"   PanNanoDX: <access denied>: {e}")
                                    pass

                        classification_data["pannanodx"] = {
                            "classification": best_class,
                            "confidence": max_score,
                            "confidence_level": _get_confidence_level(max_score, "pannanodx"),
                            "features": features,
                        }
            except Exception as e:
                logging.debug(f"   PanNanoDX: <access denied>: {e}")
                pass

        # Extract Random Forest data
        rf_file = sample_dir / "random_forest_scores.csv"
        if rf_file.exists():
            try:
                with open(rf_file, "r") as f:
                    reader = csv.DictReader(f)
                    for row in reader:
                        # Get the latest row (last one)
                        try:
                            features = int(float(row.get("number_probes") or 0))
                        except (TypeError, ValueError):
                            features = 0
                        if features <= 0:
                            from robin.analysis.random_forest_analysis import (
                                parse_rf_feature_count_from_report,
                            )

                            features = (
                                parse_rf_feature_count_from_report(
                                    str(
                                        sample_dir
                                        / "random_forest_calibrated_classification.tsv"
                                    )
                                )
                                or 0
                            )
                        # Find the highest scoring classification
                        max_score = 0.0
                        best_class = "Unknown"
                        for col, value in row.items():
                            if col not in ["timestamp", "number_probes"]:
                                try:
                                    score = float(value)
                                    if score > max_score:
                                        max_score = score
                                        best_class = col
                                except Exception as e:
                                    logging.debug(f"   Random Forest: <access denied>: {e}")
                                    pass

                        # Some random forest outputs are already in percent (0-100),
                        # while others are fractional (0-1). Normalize to percent.
                        confidence_fraction = max_score / 100.0 if max_score > 1 else max_score
                        classification_data["random_forest"] = {
                            "classification": best_class,
                            "confidence": confidence_fraction,
                            "confidence_level": _get_confidence_level(
                                confidence_fraction, "random_forest"
                            ),
                            "features": features,
                        }
            except Exception as e:
                logging.debug(f"   Random Forest: <access denied>: {e}")
                pass

        # Extract MARLIN data
        marlin_file = sample_dir / "marlin_scores.csv"
        if marlin_file.exists():
            try:
                with open(marlin_file, "r") as f:
                    reader = csv.DictReader(f)
                    for row in reader:
                        features = int(
                            float(
                                row.get("covered_cpgs")
                                or row.get("number_probes")
                                or 0
                            )
                        )
                        max_score = 0.0
                        best_class = "Unknown"
                        for col, value in row.items():
                            if col not in {
                                "timestamp",
                                "number_probes",
                                "covered_cpgs",
                            }:
                                try:
                                    score = float(value)
                                    if score > max_score:
                                        max_score = score
                                        best_class = col
                                except Exception as e:
                                    logging.debug(f"   MARLIN: <access denied>: {e}")
                                    pass

                        confidence_fraction = max_score / 100.0 if max_score > 1 else max_score
                        classification_data["marlin"] = {
                            "classification": best_class,
                            "confidence": confidence_fraction,
                            "confidence_level": _get_confidence_level(
                                confidence_fraction, "marlin"
                            ),
                            "features": features,
                        }
            except Exception as e:
                logging.debug(f"   MARLIN: <access denied>: {e}")
                pass

        # Extract Lamprey data (research / evaluation only)
        lamprey_file = sample_dir / "lamprey_scores.csv"
        if lamprey_file.exists():
            try:
                with open(lamprey_file, "r") as f:
                    reader = csv.DictReader(f)
                    for row in reader:
                        features = int(
                            float(
                                row.get("covered_cpgs")
                                or row.get("number_probes")
                                or 0
                            )
                        )
                        max_score = 0.0
                        best_class = "Unknown"
                        skip = {
                            "timestamp",
                            "number_probes",
                            "covered_cpgs",
                            "temperature",
                            "diagnostic",
                            "probes",
                        }
                        for col, value in row.items():
                            if col in skip:
                                continue
                            try:
                                score = float(value)
                                if score > max_score:
                                    max_score = score
                                    best_class = col
                            except Exception as e:
                                logging.debug(f"   Lamprey: {e}")
                        confidence_fraction = max_score / 100.0 if max_score > 1 else max_score
                        classification_data["lamprey"] = {
                            "classification": best_class,
                            "confidence": confidence_fraction,
                            "confidence_level": _get_confidence_level(
                                confidence_fraction, "lamprey"
                            ),
                            "features": features,
                        }
            except Exception as e:
                logging.debug(f"   Lamprey: <access denied>: {e}")
                pass

        # Extract Tucan data (pediatric solid tumors / lymphomas)
        tucan_file = sample_dir / "tucan_scores.csv"
        if tucan_file.exists():
            try:
                with open(tucan_file, "r") as f:
                    reader = csv.DictReader(f)
                    for row in reader:
                        features = int(
                            float(
                                row.get("covered_cpgs")
                                or row.get("number_probes")
                                or row.get("probes")
                                or 0
                            )
                        )
                        max_score = 0.0
                        best_class = "Unknown"
                        skip = {
                            "timestamp",
                            "number_probes",
                            "covered_cpgs",
                            "probes",
                        }
                        for col, value in row.items():
                            if col in skip:
                                continue
                            try:
                                score = float(value)
                                if score > max_score:
                                    max_score = score
                                    best_class = col
                            except Exception as e:
                                logging.debug(f"   Tucan: {e}")
                        confidence_fraction = max_score / 100.0 if max_score > 1 else max_score
                        classification_data["tucan"] = {
                            "classification": best_class,
                            "confidence": confidence_fraction,
                            "confidence_level": _get_confidence_level(
                                confidence_fraction, "tucan"
                            ),
                            "features": features,
                        }
            except Exception as e:
                logging.debug(f"   Tucan: <access denied>: {e}")
                pass

    except Exception as e:
        logging.debug(f"   Classification extract: {e}")
        pass

    return classification_data


def _extract_fusion_data(sample_dir: Path) -> Dict[str, Any]:
    """Extract fusion analysis data from generated summary files."""
    fusion_data = {
        "target_fusions": 0, 
        "genome_fusions": 0,
        "target_pairs": 0,
        "target_groups": 0,
        "genome_pairs": 0,
        "genome_groups": 0,
        "target_pair_list": "",
        "genome_pair_list": "",
    }
    
    logging.info(f"[Summary] _extract_fusion_data() called with sample_dir: {sample_dir}")

    try:
        # Debug: List all fusion-related files
        fusion_files = list(sample_dir.glob("*fusion*"))
        logging.info(f"[Summary] Found fusion files: {[f.name for f in fusion_files]}")
        
        # Debug: Check if genome-wide processed file exists
        genome_file = sample_dir / "fusion_candidates_all_processed.pkl"
        logging.info(f"[Summary] Genome-wide processed file exists: {genome_file.exists()}")
        if genome_file.exists():
            logging.info(f"[Summary] Genome-wide processed file size: {genome_file.stat().st_size} bytes")
        # First try to read from the new fusion_summary.csv file
        summary_file = sample_dir / "fusion_summary.csv"
        if summary_file.exists():
            try:
                with open(summary_file, "r") as f:
                    content = f.read()
                    
                with open(summary_file, "r") as f:
                    reader = csv.DictReader(f)
                    for row in reader:
                        fusion_data["target_fusions"] = int(row.get("target_fusions", 0))
                        fusion_data["genome_fusions"] = int(row.get("genome_fusions", 0))
                        break
                
                # Check if the summary file has incorrect genome-wide count (0)
                if fusion_data["genome_fusions"] == 0:
                    # Try to regenerate the summary file with correct data
                    try:
                        from robin.gui.components.fusion import _generate_summary_files_from_pickle
                        if _generate_summary_files_from_pickle(sample_dir, force_regenerate=True):
                            # Re-read the regenerated summary file
                            with open(summary_file, "r") as f:
                                reader = csv.DictReader(f)
                                for row in reader:
                                    fusion_data["target_fusions"] = int(row.get("target_fusions", 0))
                                    fusion_data["genome_fusions"] = int(row.get("genome_fusions", 0))
                                    break
                            return fusion_data
                    except Exception as e:
                        pass  # Don't return early, continue to pickle file loading
                else:
                    logging.info(f"[Summary] Fusion data extracted from summary file - target: {fusion_data['target_fusions']}, genome: {fusion_data['genome_fusions']}")
                    logging.info(f"[Summary] Summary file path: {summary_file}")
                    return fusion_data
            except Exception as e:
                logging.debug(f"   Fusion: Failed to read summary file: {e}")
        
        # If summary files don't exist, try to generate them from pickle files
        try:
            from robin.gui.components.fusion import _generate_summary_files_from_pickle
            if _generate_summary_files_from_pickle(sample_dir, force_regenerate=False):
                # Try reading the newly generated summary file
                if summary_file.exists():
                    with open(summary_file, "r") as f:
                        reader = csv.DictReader(f)
                        for row in reader:
                            fusion_data["target_fusions"] = int(row.get("target_fusions", 0))
                            fusion_data["genome_fusions"] = int(row.get("genome_fusions", 0))
                            break
                    logging.info(f"[Summary] Fusion data extracted from generated summary file - target: {fusion_data['target_fusions']}, genome: {fusion_data['genome_fusions']}")
                    return fusion_data
        except Exception as e:
            logging.debug(f"   Fusion: Failed to generate summary files from pickle: {e}")
        
        # If still no data, try to load directly from pickle files and count gene_pairs
        try:
            from robin.gui.components.fusion import (
                _count_unique_fusion_groups,
                _format_fusion_pair_list,
                _fusion_pair_export_items,
                _load_processed_pickle,
                _unique_fusion_pair_labels,
            )
            target_file = sample_dir / "fusion_candidates_master_processed.pkl"
            genome_file = sample_dir / "fusion_candidates_all_processed.pkl"
            
            
            target_data = _load_processed_pickle(target_file)
            genome_data = _load_processed_pickle(genome_file)
            
            
            if target_data and isinstance(target_data, dict):
                # Use filtered counts to match what's displayed in fusion section
                target_pairs = _unique_fusion_pair_labels(target_data)
                fusion_data["target_fusions"] = len(target_pairs)
                fusion_data["target_pairs"] = len(target_pairs)
                fusion_data["target_groups"] = _count_unique_fusion_groups(target_data)
                fusion_data["target_pair_list"] = _format_fusion_pair_list(
                    _fusion_pair_export_items(target_data)
                )
            
            if genome_data and isinstance(genome_data, dict):
                # Use filtered counts to match what's displayed in fusion section
                genome_pairs = _unique_fusion_pair_labels(genome_data)
                fusion_data["genome_fusions"] = len(genome_pairs)
                fusion_data["genome_pairs"] = len(genome_pairs)
                fusion_data["genome_groups"] = _count_unique_fusion_groups(genome_data)
                fusion_data["genome_pair_list"] = _format_fusion_pair_list(
                    _fusion_pair_export_items(genome_data)
                )
            
            logging.info(f"[Summary] Fusion data loaded directly from pickle files - target: {fusion_data['target_fusions']} fusions, {fusion_data['target_pairs']} pairs, {fusion_data['target_groups']} groups; genome: {fusion_data['genome_fusions']} fusions, {fusion_data['genome_pairs']} pairs, {fusion_data['genome_groups']} groups")
            return fusion_data
        except Exception as e:
            logging.debug(f"   Fusion: Failed to load directly from pickle files: {e}")
        
        # Fallback to individual fusion_results.csv file
        fusion_results_file = sample_dir / "fusion_results.csv"
        if fusion_results_file.exists():
            try:
                with open(fusion_results_file, "r") as f:
                    reader = csv.DictReader(f)
                    for row in reader:
                        fusion_data["target_fusions"] = int(row.get("target_fusions", 0))
                        fusion_data["genome_fusions"] = int(row.get("genome_fusions", 0))
                        break
                logging.debug(f"[Summary] Fusion data extracted from results file - target: {fusion_data['target_fusions']}, genome: {fusion_data['genome_fusions']}")
                return fusion_data
            except Exception as e:
                logging.debug(f"   Fusion: Failed to read results file: {e}")
        
        # Final fallback to legacy sv_count.txt file
        sv_count_file = sample_dir / "sv_count.txt"
        if sv_count_file.exists():
            try:
                with open(sv_count_file, "r") as f:
                    content = f.read().strip()
                    if content.isdigit():
                        # Legacy behavior - assume this is genome-wide count
                        fusion_data["genome_fusions"] = int(content)
                        fusion_data["target_fusions"] = 0
                logging.debug(f"[Summary] Fusion data extracted from legacy sv_count file - target: {fusion_data['target_fusions']}, genome: {fusion_data['genome_fusions']}")
            except Exception as e:
                logging.debug(f"   Fusion: Failed to read legacy sv_count file: {e}")

    except Exception as e:
        logging.debug(f"   Fusion: <access denied>: {e}")

    return fusion_data


def _extract_itd_data(sample_dir: Path) -> Dict[str, Any]:
    """Extract the one-row-per-sample ITD summary used by TSV export."""
    itd_data: Dict[str, Any] = {
        "status": "Not analysed",
        "event_count": 0,
        "called_genes": 0,
        "genes": "",
        "event_list": "",
        "read_qc_available": False,
    }
    events_path = sample_dir / "itd_events.csv"
    summary_path = sample_dir / "itd_summary.csv"
    if not events_path.is_file() and not summary_path.is_file():
        return itd_data

    try:
        import pandas as pd

        events = pd.DataFrame()
        summary = pd.DataFrame()
        if events_path.is_file():
            from robin.analysis.itd_work import normalize_itd_events_df

            events = normalize_itd_events_df(pd.read_csv(events_path))
        if summary_path.is_file():
            summary = pd.read_csv(summary_path)

        if not events.empty:
            itd_data["event_count"] = int(len(events))
            if "gene" in events.columns:
                genes = sorted(
                    {
                        str(gene).strip()
                        for gene in events["gene"].dropna()
                        if str(gene).strip()
                    }
                )
                itd_data["genes"] = "; ".join(genes)
                itd_data["called_genes"] = len(genes)

            event_items = []
            for _, row in events.iterrows():
                gene = str(row.get("gene", "")).strip()
                chrom = str(row.get("chrom", "")).strip()
                position = str(row.get("position", "")).strip()
                length = str(row.get("length", "")).strip()
                support = str(row.get("support", "")).strip()
                vaf = row.get("vaf", "")
                try:
                    vaf_text = f"{float(vaf):.4f}"
                except (TypeError, ValueError):
                    vaf_text = str(vaf).strip()
                event_items.append(
                    f"{gene}|{chrom}:{position}|{length}bp|support={support}|vaf={vaf_text}"
                )
            itd_data["event_list"] = "; ".join(event_items)
        elif not summary.empty and "n_events" in summary.columns:
            called = summary[summary["n_events"].fillna(0).astype(float) > 0]
            itd_data["event_count"] = int(summary["n_events"].fillna(0).sum())
            if "gene" in called.columns:
                genes = sorted(
                    {
                        str(gene).strip()
                        for gene in called["gene"].dropna()
                        if str(gene).strip()
                    }
                )
                itd_data["genes"] = "; ".join(genes)
                itd_data["called_genes"] = len(genes)

        itd_data["status"] = (
            "Events detected" if itd_data["event_count"] else "No events detected"
        )
        itd_data["read_qc_available"] = (sample_dir / "itd_event_qc.csv").is_file()
    except Exception as exc:
        logging.debug("ITD summary extraction failed for %s: %s", sample_dir, exc)
        itd_data["status"] = "Analysis failed"

    return itd_data


def _get_confidence_color(confidence_level: str) -> str:
    """Get the appropriate color class for confidence level."""
    if "High" in confidence_level:
        return "robin-text-success"
    elif "Medium" in confidence_level:
        return "robin-text-info"
    elif "Low" in confidence_level:
        return "robin-text-caution"
    else:
        return "robin-text-muted"


def _get_quality_color(quality: str) -> str:
    """Get the appropriate color class for quality status."""
    if quality == "Excellent":
        return "robin-text-success"
    elif quality == "Good":
        return "robin-text-info"
    elif quality == "Moderate":
        return "robin-text-caution"
    elif quality == "Insufficient":
        return "robin-text-error"
    else:
        return "robin-text-muted"


def _get_coverage_badge_color(coverage: str) -> str:
    """Get the appropriate badge color for coverage value."""
    try:
        cov_val = float(coverage.replace("x", ""))
        if cov_val >= 30:
            return "positive"
        elif cov_val >= 20:
            return "primary"
        elif cov_val >= 10:
            return "warning"
        else:
            return "negative"
    except Exception as e:
        logging.debug(f"   Coverage: <access denied>: {e}")
        return "grey"


def _get_methylation_color(status: str) -> str:
    """Get the appropriate color class for methylation status."""
    if "Methylated" in status:
        return "robin-text-success"
    elif "Unmethylated" in status:
        return "robin-text-caution"
    else:
        return "robin-text-muted"


def _get_confidence_level(confidence: float, classifier: str = "default") -> str:
    """Get the confidence level based on classifier-specific thresholds."""
    return get_classifier_confidence_level(classifier, confidence)


def _get_confidence_badge_classes(confidence: float) -> str:
    """Get CSS classes for confidence level badge based on confidence score."""
    if confidence >= 0.80:
        return "robin-status-badge robin-bg-success robin-text-success"
    elif confidence >= 0.50:
        return "robin-status-badge robin-bg-warning robin-text-warning"
    else:
        return "robin-status-badge robin-bg-error robin-text-error"


def _get_methylation_badge_color(methylation: str) -> str:
    """Get the appropriate badge color for methylation value."""
    try:
        meth_val = float(methylation.replace("%", ""))
        if meth_val > 10:
            return "positive"
        elif meth_val > 5:
            return "warning"
        else:
            return "negative"
    except Exception as e:
        logging.debug(f"   Methylation: <access denied>: {e}")
        return "grey"
