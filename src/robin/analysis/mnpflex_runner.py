"""Unified entry point for MNP-Flex analysis (local, Docker, or Epignostix API)."""

from __future__ import annotations

import logging
import tempfile
from pathlib import Path
from typing import Any, Dict, Optional

from robin.analysis.mnpflex_bed import select_input_bed_for_config
from robin.analysis.mnpflex_config import MNPFlexConfig, load_mnpflex_config
from robin.analysis.mnpflex_docker import format_mnpflex_runtime_error, run_docker_mnpflex, validate_docker_runtime
from robin.analysis.mnpflex_local import run_local_mnpflex, validate_local_runtime
from robin.analysis.temp_utilities import exclusive_file_lock
from robin.analysis.mnpflex_results import record_result
from robin.utils.mnpflex_client_standalone import MNPFlexClient

logger = logging.getLogger(__name__)


def preflight_mnpflex_runtime(
    config: Optional[MNPFlexConfig] = None,
) -> Optional[str]:
    """Return a user-facing error when MNP-Flex cannot run, or None if ready."""
    cfg = config or load_mnpflex_config()
    err = cfg.validation_error()
    if err:
        return err
    if cfg.backend == "disabled":
        return (
            "MNP-Flex is disabled. Set MNPFLEX_BACKEND to local, docker or api."
        )
    if cfg.backend in ("docker", "local"):
        try:
            if cfg.backend == "local":
                validate_local_runtime(cfg)
            else:
                validate_docker_runtime(cfg)
        except RuntimeError as exc:
            return (str(exc) if cfg.backend == "local"
                    else format_mnpflex_runtime_error(str(exc)))
    return None


def _run_mnpflex_analysis(
    *,
    sample_dir: Path,
    sample_id: str,
    output_dir: Path,
    config: Optional[MNPFlexConfig] = None,
    input_dir: Optional[Path] = None,
) -> Dict[str, Any]:
    """Run MNP-Flex for a sample and write results into output_dir."""
    cfg = config or load_mnpflex_config()
    err = cfg.validation_error()
    if err:
        raise RuntimeError(err)
    if cfg.backend == "disabled":
        raise RuntimeError(
            "MNP-Flex is disabled. Set MNPFLEX_BACKEND to local, docker or api."
        )

    output_dir.mkdir(parents=True, exist_ok=True)
    bed_path = select_input_bed_for_config(sample_dir, sample_id, cfg, output_dir=input_dir)
    logger.info(
        "[MNPFlex] Running sample=%s backend=%s bed=%s output_dir=%s",
        sample_id,
        cfg.backend,
        bed_path,
        output_dir,
    )

    if cfg.backend in ("docker", "local"):
        run = run_local_mnpflex if cfg.backend == "local" else run_docker_mnpflex
        summary_path = run(
            config=cfg,
            bed_path=bed_path,
            sample_id=sample_id,
            output_dir=output_dir,
        )
        return {
            "backend": cfg.backend,
            "bed_path": str(bed_path),
            "bundle_summary_path": str(summary_path),
            "docker_image": cfg.docker_image,
        }

    if cfg.backend == "api":
        client = MNPFlexClient(
            base_url=cfg.base_url,
            username=cfg.username or "",
            password=cfg.password or "",
            verify_ssl=False,
            client_id=cfg.client_id,
            client_secret=cfg.client_secret,
            scope=cfg.scope,
        )
        result = client.upload_retrieve_cleanup(
            bed_file_path=str(bed_path),
            sample_identifier=sample_id,
            workflow_id=cfg.workflow_id,
            output_dir=str(output_dir),
        )
        return {
            "backend": "api",
            "bed_path": str(bed_path),
            **result,
        }

    raise RuntimeError(f"Unsupported MNP-Flex backend: {cfg.backend}")


def run_mnpflex_analysis(
    *, sample_dir: Path, sample_id: str, output_dir: Path,
    config: Optional[MNPFlexConfig] = None,
    run_mode: str = "manual",
) -> Dict[str, Any]:
    """Serialize manual/workflow runs and use a private, stable BED input."""
    output_dir.mkdir(parents=True, exist_ok=True)
    sample_dir.mkdir(parents=True, exist_ok=True)
    with exclusive_file_lock(str(sample_dir / ".mnpflex.run.lock")):
        with tempfile.TemporaryDirectory(prefix=".mnpflex-input-", dir=output_dir) as tmp:
            result = _run_mnpflex_analysis(
                sample_dir=sample_dir, sample_id=sample_id, output_dir=output_dir,
                config=config, input_dir=Path(tmp),
            )
            summary = Path(result.get("bundle_summary_path") or output_dir / "bundle_summary.json")
            if summary.is_file():
                record_result(summary, sample_dir, run_mode=run_mode)
            elif run_mode == "realtime":
                raise RuntimeError("MNP-Flex did not write a bundle summary")
            return result
