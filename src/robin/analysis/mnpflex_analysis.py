"""Live MNP-Flex classification of the accumulated methylation parquet."""

from __future__ import annotations

from pathlib import Path
import time

from robin.analysis.mnpflex_config import load_mnpflex_config
from robin.analysis.mnpflex_results import WORKFLOW_MARKER, write_json_atomic
from robin.analysis.mnpflex_runner import run_mnpflex_analysis
from robin.logging_config import get_job_logger


def mnpflex_handler(job, work_dir=None):
    """Classify once per coalesced batch; the BED builder snapshots live parquet."""
    logger = get_job_logger(str(job.job_id), job.job_type, job.context.filepath)
    marker = None
    try:
        cfg = load_mnpflex_config()
        if cfg.backend not in ("local", "docker"):
            raise RuntimeError(
                "Live MNP-Flex requires MNPFLEX_BACKEND=local or docker; API runs remain manual in the GUI."
            )
        batch = job.context.metadata.get("_batched_job")
        contexts = batch.contexts if batch else [job.context]
        sample_id = batch.get_sample_id() if batch else job.context.get_sample_id()
        if not sample_id or sample_id == "unknown":
            raise ValueError("MNP-Flex requires an assigned sample ID")
        parquet_paths = [
            Path(ctx.results["bed_conversion"]["parquet_path"])
            for ctx in contexts
            if ctx.results.get("bed_conversion", {}).get("parquet_path")
        ]
        if any(ctx.get_sample_id() not in (sample_id, "unknown") for ctx in contexts):
            raise ValueError("Cannot combine MNP-Flex updates from different samples")
        if not parquet_paths:
            if all(
                ctx.metadata.get("bam_metadata", {}).get("state") == "fail"
                for ctx in contexts
            ):
                job.context.add_result(
                    "mnpflex_analysis",
                    {
                        "status": "expected_failure",
                        "reason": "No methylation data from fail-only input",
                    },
                )
                return
            raise ValueError("No methylation parquet in bed_conversion results")
        # BED conversion writes <work_dir>/<sample_id>/<sample_id>.parquet.
        sample_dir = (
            Path(work_dir) / sample_id if work_dir else parquet_paths[-1].parent
        )
        sample_dir.mkdir(parents=True, exist_ok=True)
        marker = sample_dir / WORKFLOW_MARKER
        write_json_atomic(
            marker,
            {"status": "running", "updated_at": time.time(), "job_id": str(job.job_id)},
        )
        result = run_mnpflex_analysis(
            sample_dir=sample_dir,
            sample_id=sample_id,
            output_dir=sample_dir / f"mnpflex_results_{sample_id}",
            config=cfg,
            run_mode="realtime",
        )
        payload = {
            "status": "success",
            "sample_id": sample_id,
            "files_processed": len(parquet_paths),
            "research_use_only": True,
            **result,
        }
        job.context.add_result("mnpflex_analysis", payload)
        write_json_atomic(
            marker,
            {"status": "success", "updated_at": time.time(), "job_id": str(job.job_id)},
        )
        try:
            from robin.workflow_ray import notify_coordinator_files_completed

            notify_coordinator_files_completed("mnpflex", 1, job_id=job.job_id)
        except Exception:
            pass
        logger.info(
            "Live MNP-Flex complete for %s (%s updates)", sample_id, len(parquet_paths)
        )
    except Exception as exc:
        if marker is not None:
            write_json_atomic(
                marker,
                {"status": "error", "updated_at": time.time(), "error": str(exc)},
            )
        job.context.add_error("mnpflex_analysis", str(exc))
        logger.error("Live MNP-Flex failed: %s", exc)
