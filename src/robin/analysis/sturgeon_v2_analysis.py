"""
Sturgeon v2 methylation classification for ROBIN.

This job is independent of the Sturgeon v1 classifier (``sturgeon``). Existing
workflows that request ``sturgeon`` keep using v1. Add ``sturgeon_v2`` to the
workflow to run this model as well.

Pipeline::

    bed_conversion parquet → probe_hg38.bed (±25 bp) → sturgeon_v2 → sturgeon_v2_scores.csv

The model zip is downloaded into an external resources directory
(``ROBIN_RESOURCES_DIR``, default ``~/.robin/resources``), not into the ROBIN
package. Install the classifier with ``pip install 'robin[sturgeon_v2]'``.
"""

from __future__ import annotations

import logging
import os
import tempfile
import time
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional

import numpy as np
import pandas as pd

from robin.logging_config import get_job_logger
from robin.utils.sturgeon_v2_manager import (
    ensure_sturgeon_v2_assets,
    require_sturgeon_v2_package,
)

logger = logging.getLogger("robin.sturgeon_v2")

PROBE_MARGIN = 25
SCORE_META_COLUMNS = frozenset(
    {"timestamp", "number_probes", "covered_cpgs", "probes"}
)

# Process-lifetime cache. load_model extracts the zip, so reuse the runtime
# across batches in the same worker.
_RUNTIME_CACHE: Dict[str, Any] = {}


def _is_fail_only_expected(job) -> bool:
    """True when errors are expected for fail-only BAM submissions."""
    try:
        if not bool(job.context.metadata.get("fail_only_bam_submission", False)):
            return False
        fp = getattr(job.context, "filepath", "") or ""
        base = os.path.basename(fp).lower()
        return ("fail" in base) and ("pass" not in base)
    except Exception:
        return False


def _normalize_chrom(value: object) -> str:
    if isinstance(value, (bytes, bytearray)):
        value = value.decode("utf-8", errors="replace")
    text = str(value).strip()
    if text.lower().startswith("chr"):
        return "chr" + text[3:]
    if text.upper() in {"M", "MT"}:
        return "chrM"
    return f"chr{text}"


def load_probes(probes_path: str | os.PathLike) -> pd.DataFrame:
    """Read the Sturgeon v2 hg38 probe BED (no header)."""
    probes = pd.read_csv(
        probes_path,
        sep="\t",
        header=None,
        names=["chrom", "start", "end", "probe_id", "score", "strand"],
    )
    if probes.empty:
        raise ValueError(f"Empty Sturgeon v2 probe BED: {probes_path}")
    probes["chrom"] = probes["chrom"].map(_normalize_chrom)
    return probes


def methylation_calls_for_window(
    probe_starts: np.ndarray,
    positions: np.ndarray,
    n_mod: np.ndarray,
    n_canonical: np.ndarray,
    valid_cov: np.ndarray,
    *,
    margin: int = PROBE_MARGIN,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Aggregate modkit rows onto probe starts.

    The window is ``[start - margin, start + margin)``. A probe is methylated
    (1) when modified counts exceed canonical counts, unmethylated (0) in the
    opposite case, and NaN on a tie or when no rows overlap.
    """
    left = np.searchsorted(positions, probe_starts - margin, side="left")
    right = np.searchsorted(positions, probe_starts + margin, side="right")
    prefix_mod = np.concatenate(([0], np.cumsum(n_mod, dtype=np.int64)))
    prefix_canonical = np.concatenate(([0], np.cumsum(n_canonical, dtype=np.int64)))
    prefix_coverage = np.concatenate(([0], np.cumsum(valid_cov, dtype=np.int64)))
    summed_mod = prefix_mod[right] - prefix_mod[left]
    summed_canonical = prefix_canonical[right] - prefix_canonical[left]
    summed_coverage = prefix_coverage[right] - prefix_coverage[left]
    methylation_call = np.where(
        summed_mod > summed_canonical,
        1.0,
        np.where(summed_canonical > summed_mod, 0.0, np.nan),
    )
    return methylation_call, summed_mod, summed_canonical, summed_coverage, right - left


def build_probe_calls(
    probes: pd.DataFrame,
    calls: pd.DataFrame,
    *,
    margin: int = PROBE_MARGIN,
) -> pd.DataFrame:
    """Map a methylation table onto probes and keep decisive 0/1 calls."""
    if probes is None or probes.empty:
        raise ValueError("Sturgeon v2 probe table is empty")
    required = {"chrom", "chromStart", "n_mod", "n_canonical", "valid_cov"}
    missing = required.difference(calls.columns if calls is not None else ())
    if calls is None or calls.empty or missing:
        return pd.DataFrame(columns=["probe_id", "methylation_call"])

    work = calls.copy()
    work["chrom"] = work["chrom"].map(_normalize_chrom)
    frames: list[pd.DataFrame] = []
    for chrom in probes["chrom"].drop_duplicates():
        probe_subset = probes[probes["chrom"] == chrom].sort_values("start")
        call_subset = work[work["chrom"] == chrom].sort_values("chromStart")
        if call_subset.empty or probe_subset.empty:
            continue
        (
            methylation_call,
            _summed_mod,
            _summed_canonical,
            _summed_coverage,
            _rows,
        ) = methylation_calls_for_window(
            probe_subset["start"].to_numpy(),
            call_subset["chromStart"].to_numpy(),
            call_subset["n_mod"].to_numpy(),
            call_subset["n_canonical"].to_numpy(),
            call_subset["valid_cov"].to_numpy(),
            margin=margin,
        )
        frames.append(
            pd.DataFrame(
                {
                    "probe_id": probe_subset["probe_id"].to_numpy(),
                    "methylation_call": methylation_call,
                }
            )
        )
    if not frames:
        return pd.DataFrame(columns=["probe_id", "methylation_call"])
    matches = pd.concat(frames, ignore_index=True)
    decided = matches.dropna(subset=["methylation_call"]).copy()
    if decided.empty:
        return decided
    decided["methylation_call"] = decided["methylation_call"].astype(int)
    return decided.reset_index(drop=True)


def write_prediction_csv(calls_df: pd.DataFrame, path: str | os.PathLike) -> int:
    """Write ``probe_id,methylation_call`` with no header, as ``sturgeon_v2`` expects."""
    if calls_df is None or calls_df.empty:
        raise ValueError("No Sturgeon v2 probe calls to write")
    out = calls_df.loc[:, ["probe_id", "methylation_call"]]
    os.makedirs(os.path.dirname(os.fspath(path)) or ".", exist_ok=True)
    out.to_csv(path, header=False, index=False)
    return int(len(out))


def read_methylation_calls(parquet_path: str) -> pd.DataFrame:
    """Load 5mC rows from a ROBIN bed-conversion parquet."""
    try:
        import polars as pl
    except ModuleNotFoundError as exc:
        raise ModuleNotFoundError(
            "polars is required to prepare Sturgeon v2 inputs"
        ) from exc

    schema = pl.scan_parquet(parquet_path).collect_schema()
    names = set(schema.names())
    required = {"chrom", "chromStart", "valid_cov", "n_mod", "n_canonical"}
    missing = required.difference(names)
    if missing:
        raise ValueError(
            f"Parquet {parquet_path} is missing columns required by Sturgeon v2: "
            f"{sorted(missing)}"
        )
    scan = pl.scan_parquet(parquet_path)
    if "mod_code" in names:
        scan = scan.filter(pl.col("mod_code") == "m")
    scan = scan.select(
        ["chrom", "chromStart", "valid_cov", "n_mod", "n_canonical"]
    )
    try:
        collected = scan.collect(engine="streaming")
    except TypeError:
        collected = scan.collect()
    frame = collected.to_pandas()
    if frame.empty:
        return frame
    frame["chrom"] = frame["chrom"].map(_normalize_chrom)
    return frame


def load_model_runtime(model_zip: str | os.PathLike):
    """Load and cache the Sturgeon v2 ONNX runtime for this process."""
    require_sturgeon_v2_package()
    from sturgeon_v2.cli import load_model

    key = str(os.path.abspath(model_zip))
    cached = _RUNTIME_CACHE.get(key)
    if cached is not None:
        return cached
    tmpdir = tempfile.mkdtemp(prefix="sturgeon_v2_model_")
    runtime = load_model(key, tmpdir)
    _RUNTIME_CACHE[key] = runtime
    logger.info("Loaded Sturgeon v2 model from %s", key)
    return runtime


def predict_calls_csv(csv_path: str, model_zip: str) -> pd.DataFrame:
    """Run ``sturgeon_v2`` on a no-header probe-call CSV."""
    require_sturgeon_v2_package()
    from sturgeon_v2.cli import predict_scores, read_input

    runtime = load_model_runtime(model_zip)
    nn_input = read_input(csv_path, "csv", runtime.probe_df)
    scores, probes_used, _unused = predict_scores(runtime, nn_input, None, 1)
    score_row = np.asarray(scores[0], dtype=float)
    class_names = [str(name) for name in runtime.class_names]
    if score_row.shape[0] != len(class_names):
        raise RuntimeError(
            "Sturgeon v2 returned "
            f"{score_row.shape[0]} scores for {len(class_names)} classes"
        )
    row = {name: float(score_row[index]) for index, name in enumerate(class_names)}
    row["number_probes"] = int(probes_used)
    return pd.DataFrame([row])


def top_prediction(prediction_df: pd.DataFrame) -> tuple[Optional[str], Optional[float], int]:
    """Return ``(top_class, top_score, number_probes)`` from one score row."""
    if prediction_df is None or prediction_df.empty:
        return None, None, 0
    row = prediction_df.iloc[-1]
    covered = 0
    for key in ("number_probes", "covered_cpgs", "probes"):
        if key in prediction_df.columns:
            try:
                covered = int(float(row[key]))
                break
            except (TypeError, ValueError):
                pass
    best_class = None
    best_score = None
    for col, value in row.items():
        if str(col).strip().lower() in SCORE_META_COLUMNS:
            continue
        try:
            score = float(value)
        except (TypeError, ValueError):
            continue
        if best_score is None or score > best_score:
            best_score = score
            best_class = str(col)
    return best_class, best_score, covered


def append_sturgeon_v2_scores(
    scores_path: str,
    prediction_df: pd.DataFrame,
    *,
    timestamp_ms: float,
) -> None:
    """Append one prediction row to ``sturgeon_v2_scores.csv``."""
    if prediction_df is None or prediction_df.empty:
        raise ValueError("Sturgeon v2 prediction DataFrame is empty")
    rows = prediction_df.copy()
    if "number_probes" in rows.columns and "covered_cpgs" not in rows.columns:
        rows["covered_cpgs"] = rows["number_probes"]
    rows["timestamp"] = timestamp_ms
    cols = list(rows.columns)
    ordered = [
        column
        for column in ("timestamp", "covered_cpgs", "number_probes", "probes")
        if column in cols
    ]
    ordered.extend(column for column in cols if column not in ordered)
    new_df = rows[ordered]
    if os.path.exists(scores_path):
        try:
            existing = pd.read_csv(scores_path)
            combined = pd.concat([existing, new_df], ignore_index=True)
        except Exception:
            combined = new_df
    else:
        combined = new_df
    os.makedirs(os.path.dirname(scores_path) or ".", exist_ok=True)
    combined.to_csv(scores_path, index=False)


@dataclass
class SturgeonV2Metadata:
    sample_id: str
    parquet_path: str
    analysis_timestamp: float
    batch_number: int
    scores_file_path: Optional[str] = None
    input_csv_path: Optional[str] = None
    covered_cpgs: int = 0
    top_class: Optional[str] = None
    top_score: Optional[float] = None
    processing_steps: List[str] = field(default_factory=list)
    error_message: Optional[str] = None
    results: Dict[str, Any] = field(default_factory=dict)


class SturgeonV2Analysis:
    """Sturgeon v2 worker. Does not call or replace the v1 Sturgeon handler."""

    def __init__(
        self,
        work_dir: Optional[str] = None,
        *,
        model_path: Optional[str] = None,
        download_if_missing: bool = True,
        probe_margin: int = PROBE_MARGIN,
    ):
        self.work_dir = work_dir or os.getcwd()
        self.model_path = model_path
        self.download_if_missing = download_if_missing
        self.probe_margin = int(probe_margin)
        self.bambatch: Dict[str, int] = {}
        self._assets: Optional[Dict[str, Any]] = None
        self._probes: Optional[pd.DataFrame] = None
        logger.info(
            "Sturgeon v2 analysis initialized (probe_margin=%s)", self.probe_margin
        )

    def _ensure_assets(self) -> Dict[str, Any]:
        if self._assets is None:
            self._assets = ensure_sturgeon_v2_assets(
                model_path=self.model_path,
                download_if_missing=self.download_if_missing,
            )
        return self._assets

    def _probes_frame(self) -> pd.DataFrame:
        if self._probes is None:
            self._probes = load_probes(self._ensure_assets()["probes_bed"])
        return self._probes

    def process_parquet_file(
        self, parquet_path: str, sample_id: str
    ) -> SturgeonV2Metadata:
        start_time = time.time()
        if sample_id not in self.bambatch:
            self.bambatch[sample_id] = 1
        result = SturgeonV2Metadata(
            sample_id=sample_id,
            parquet_path=parquet_path,
            analysis_timestamp=start_time,
            batch_number=self.bambatch[sample_id],
        )
        try:
            if not os.path.exists(parquet_path):
                raise FileNotFoundError(f"Parquet file not found: {parquet_path}")
            result.processing_steps.append("file_validation")

            assets = self._ensure_assets()
            result.processing_steps.append("model_ready")
            calls = read_methylation_calls(parquet_path)
            result.processing_steps.append("methylation_loaded")
            probe_calls = build_probe_calls(
                self._probes_frame(), calls, margin=self.probe_margin
            )
            if probe_calls.empty:
                raise ValueError(
                    "No Sturgeon v2 probes overlapped methylation calls in parquet"
                )

            sample_dir = os.path.join(self.work_dir, sample_id)
            os.makedirs(sample_dir, exist_ok=True)
            input_csv = os.path.join(sample_dir, "sturgeon_v2_input.csv")
            n_calls = write_prediction_csv(probe_calls, input_csv)
            result.input_csv_path = input_csv
            result.processing_steps.append("input_csv_written")
            logger.info("Sturgeon v2 prepared %s probe calls for %s", n_calls, sample_id)

            prediction_df = predict_calls_csv(input_csv, str(assets["model_zip"]))
            result.processing_steps.append("prediction_complete")
            top_class, top_score, covered = top_prediction(prediction_df)
            result.top_class = top_class
            result.top_score = top_score
            result.covered_cpgs = covered

            scores_path = os.path.join(sample_dir, "sturgeon_v2_scores.csv")
            append_sturgeon_v2_scores(
                scores_path, prediction_df, timestamp_ms=start_time * 1000
            )
            result.scores_file_path = scores_path
            result.processing_steps.append("results_saved")
            result.results = {
                "status": "success",
                "sample_id": sample_id,
                "analysis_time": time.time() - start_time,
                "batch_number": result.batch_number,
                "covered_cpgs": covered,
                "top_class": top_class,
                "top_score": top_score,
                "scores_file": scores_path,
                "input_csv": input_csv,
                "probe_margin": self.probe_margin,
                "processing_steps": result.processing_steps.copy(),
            }
            self.bambatch[sample_id] += 1
            logger.info(
                "Sturgeon v2 %s → %s (%.3f) probes=%s",
                sample_id,
                top_class,
                top_score or 0.0,
                covered,
            )
            return result
        except Exception as exc:
            logger.error(
                "Sturgeon v2 analysis failed for %s: %s",
                sample_id,
                exc,
                exc_info=True,
            )
            result.error_message = str(exc)
            result.processing_steps.append("analysis_failed")
            return result


def process_multiple_files(
    parquet_paths,
    metadata_list,
    work_dir,
    logger,
    *,
    model_path: Optional[str] = None,
    job_id=None,
):
    """Append one Sturgeon v2 score row per parquet into one sample CSV."""
    if not parquet_paths or not metadata_list:
        raise ValueError("parquet_paths and metadata_list must not be empty")
    if len(parquet_paths) != len(metadata_list):
        raise ValueError("parquet_paths and metadata_list must have the same length")

    sample_id = metadata_list[0].get("sample_id", "unknown")
    analysis_result = {
        "sample_id": sample_id,
        "parquet_paths": parquet_paths,
        "analysis_timestamp": time.time(),
        "processing_steps": [],
        "error_message": None,
        "files_processed": 0,
        "total_files": len(parquet_paths),
        "scores_file_path": None,
        "input_csv_path": None,
    }
    try:
        os.makedirs(os.path.join(work_dir, sample_id), exist_ok=True)
        analyzer = SturgeonV2Analysis(work_dir=work_dir, model_path=model_path)
        analysis_result["processing_steps"].append("analyzer_created")
        for index, parquet_path in enumerate(parquet_paths):
            logger.info(
                "Sturgeon v2 file %s/%s: %s",
                index + 1,
                len(parquet_paths),
                os.path.basename(parquet_path),
            )
            if not os.path.exists(parquet_path):
                logger.warning("Parquet not found: %s", parquet_path)
                continue
            file_result = analyzer.process_parquet_file(parquet_path, sample_id)
            if file_result.error_message:
                logger.warning(
                    "Sturgeon v2 skipped %s: %s",
                    os.path.basename(parquet_path),
                    file_result.error_message,
                )
                continue
            analysis_result["files_processed"] += 1
            analysis_result["scores_file_path"] = file_result.scores_file_path
            analysis_result["input_csv_path"] = file_result.input_csv_path
            try:
                from robin.workflow_ray import notify_coordinator_files_completed

                notify_coordinator_files_completed("sturgeon_v2", 1, job_id=job_id)
            except Exception:
                pass
        if analysis_result["files_processed"] == 0:
            analysis_result["error_message"] = "No files could be processed successfully"
            analysis_result["processing_steps"].append("no_files_processed")
            return analysis_result
        analysis_result["processing_steps"].append("analysis_complete")
        return analysis_result
    except Exception as exc:
        logger.error("Multi-file Sturgeon v2 analysis failed for %s: %s", sample_id, exc)
        analysis_result["error_message"] = str(exc)
        analysis_result["processing_steps"].append("analysis_failed")
        return analysis_result


def sturgeon_v2_handler(job, work_dir=None):
    """Workflow handler for Sturgeon v2. Leaves the v1 ``sturgeon`` job unchanged."""
    logger = get_job_logger(str(job.job_id), job.job_type, job.context.filepath)
    suppress_expected = _is_fail_only_expected(job)
    try:
        batched_job = job.context.metadata.get("_batched_job")
        if batched_job:
            batch_size = batched_job.get_file_count()
            sample_id = batched_job.get_sample_id()
            batch_id = batched_job.batch_id
            logger.info(
                "Processing Sturgeon v2 batch: %s files for sample '%s' (batch_id: %s)",
                batch_size,
                sample_id,
                batch_id,
            )
            metadata_list = []
            parquet_paths = []
            for index, bam_path in enumerate(batched_job.get_filepaths()):
                file_context = batched_job.contexts[index]
                file_metadata = dict(file_context.metadata.get("bam_metadata", {}))
                file_sample_id = file_context.get_sample_id()
                file_metadata["sample_id"] = (
                    file_sample_id if file_sample_id != "unknown" else sample_id
                )
                parquet_path = file_context.results.get("bed_conversion", {}).get(
                    "parquet_path"
                )
                if parquet_path:
                    parquet_paths.append(parquet_path)
                    metadata_list.append(file_metadata)
                else:
                    logger.warning(
                        "No parquet path for batch file %s: %s",
                        index + 1,
                        os.path.basename(bam_path),
                    )
            if not parquet_paths:
                error_msg = "No parquet paths found from bed conversion results in batch"
                if suppress_expected:
                    logger.warning(
                        "%s (expected for fail-only BAM submission)", error_msg
                    )
                    job.context.add_result(
                        "sturgeon_v2_analysis",
                        {"status": "expected_failure", "reason": error_msg},
                    )
                else:
                    logger.error(error_msg)
                    job.context.add_error("sturgeon_v2_analysis", error_msg)
                return

            batch_work_dir = (
                os.path.dirname(parquet_paths[0]) if work_dir is None else work_dir
            )
            if work_dir is not None:
                os.makedirs(work_dir, exist_ok=True)
            batch_result = process_multiple_files(
                parquet_paths=parquet_paths,
                metadata_list=metadata_list,
                work_dir=batch_work_dir,
                logger=logger,
                job_id=job.job_id,
            )
            job.context.add_metadata(
                "sturgeon_v2_analysis",
                {
                    "batch_result": batch_result,
                    "batch_size": batch_size,
                    "sample_id": sample_id,
                    "batch_id": batch_id,
                    "files_processed": batch_result.get("files_processed", 0),
                    "total_files": batch_result.get("total_files", 0),
                },
            )
            if batch_result.get("error_message"):
                if suppress_expected:
                    job.context.add_result(
                        "sturgeon_v2_analysis",
                        {
                            "status": "expected_failure",
                            "error_message": batch_result["error_message"],
                            "sample_id": sample_id,
                        },
                    )
                else:
                    job.context.add_error(
                        "sturgeon_v2_analysis", batch_result["error_message"]
                    )
            else:
                job.context.add_result(
                    "sturgeon_v2_analysis",
                    {
                        "status": "success",
                        "sample_id": sample_id,
                        "analysis_time": batch_result.get("analysis_timestamp", 0),
                        "processing_steps": batch_result.get("processing_steps", []),
                        "scores_file": batch_result.get("scores_file_path", ""),
                        "input_csv": batch_result.get("input_csv_path", ""),
                        "files_processed": batch_result.get("files_processed", 0),
                        "total_files": batch_result.get("total_files", 0),
                    },
                )
            return

        bed_conversion_results = job.context.results.get("bed_conversion", {})
        parquet_path = bed_conversion_results.get("parquet_path")
        if not parquet_path:
            raise ValueError("No parquet file path found in bed_conversion results")
        bam_metadata = job.context.metadata.get("bam_metadata", {})
        sample_id = bam_metadata.get("sample_id", "unknown")
        if work_dir is None:
            work_dir = os.path.dirname(parquet_path)
        else:
            os.makedirs(work_dir, exist_ok=True)
        analyzer = SturgeonV2Analysis(work_dir=work_dir)
        result = analyzer.process_parquet_file(parquet_path, sample_id)
        job.context.add_metadata("sturgeon_v2_analysis", result.results)
        job.context.add_metadata(
            "sturgeon_v2_processing_steps", result.processing_steps
        )
        if result.error_message:
            if suppress_expected:
                job.context.add_result(
                    "sturgeon_v2_analysis",
                    {
                        "status": "expected_failure",
                        "error_message": result.error_message,
                    },
                )
            else:
                job.context.add_error("sturgeon_v2_analysis", result.error_message)
                logger.error("Sturgeon v2 analysis failed: %s", result.error_message)
        else:
            job.context.add_result(
                "sturgeon_v2_analysis",
                {
                    "status": "success",
                    "sample_id": result.sample_id,
                    "analysis_time": result.results.get("analysis_time", 0),
                    "batch_number": result.batch_number,
                    "processing_steps": result.processing_steps,
                    "scores_file": result.scores_file_path,
                    "input_csv": result.input_csv_path,
                    "covered_cpgs": result.covered_cpgs,
                    "top_class": result.top_class,
                    "top_score": result.top_score,
                },
            )
            try:
                from robin.workflow_ray import notify_coordinator_files_completed

                notify_coordinator_files_completed(
                    "sturgeon_v2", 1, job_id=job.job_id
                )
            except Exception:
                pass
            logger.info(
                "Sturgeon v2 complete for %s: %s (%.3f)",
                sample_id,
                result.top_class,
                result.top_score or 0.0,
            )
    except Exception as exc:
        if suppress_expected:
            logger.warning(
                "Expected Sturgeon v2 failure for fail-only BAM submission: %s", exc
            )
            job.context.add_result(
                "sturgeon_v2_analysis",
                {"status": "expected_failure", "error_message": str(exc)},
            )
            return
        job.context.add_error("sturgeon_v2_analysis", str(exc))
        logger.error(
            "Error in Sturgeon v2 analysis for %s: %s", job.context.filepath, exc
        )
