"""Analysis handlers, imported on demand to keep unrelated dependencies optional."""

from importlib import import_module


_EXPORTS = {
    "bam_preprocessing_handler": "bam_preprocessor",
    "cnv_handler": "cnv_analysis",
    "mgmt_handler": "mgmt_analysis",
    "extract_mgmt_site_rows_from_bed": "mgmt_analysis",
    "fusion_handler": "fusion_analysis",
    "itd_handler": "itd_analysis",
    "target_handler": "target_analysis",
    "sturgeon_handler": "sturgeon_analysis",
    "sturgeon_v2_handler": "sturgeon_v2_analysis",
    "random_forest_handler": "random_forest_analysis",
    "nanodx_handler": "nanodx_analysis",
    "pannanodx_handler": "nanodx_analysis",
    "bed_conversion_handler": "bed_conversion",
    "MasterCSVManager": "master_csv_manager",
    "merge_modkit_files": "temp_utilities",
    "figure_is_renderable": "methylation_wrapper",
    "locus_figure": "methylation_wrapper",
    "load_figure_pickle": "methylation_wrapper",
    "save_figure_pickle": "methylation_wrapper",
    "mnpflex_handler": "mnpflex_analysis",
}


def __getattr__(name):
    if name == "__all__":
        # Preserve the previous star-import behaviour: expose only handlers
        # whose optional dependencies are available when requested explicitly.
        available = []
        for export in _EXPORTS:
            try:
                __getattr__(export)
            except AttributeError:
                continue
            available.append(export)
        globals()["__all__"] = available
        return available

    module_name = _EXPORTS.get(name)
    if module_name is not None:
        try:
            value = getattr(import_module(f".{module_name}", __name__), name)
        except Exception as exc:
            raise AttributeError(f"module {__name__!r} has no attribute {name!r}") from exc
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(set(globals()) | set(_EXPORTS) | {"__all__"})
