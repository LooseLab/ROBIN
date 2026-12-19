"""Execute bundled MNP-Flex without a container runtime."""
from __future__ import annotations

import json
import os
import signal
import shutil
import subprocess
import tempfile
from pathlib import Path

from robin.analysis.mnpflex_config import MNPFlexConfig
from robin.analysis.mnpflex_results import write_json_atomic
from robin.analysis.mnpflex_docker import adapt_docker_outputs, find_docker_output_dir


def validate_local_runtime(config: MNPFlexConfig) -> None:
    if not shutil.which(config.local_binary):
        raise RuntimeError(
            f"MNP-Flex local executable not found: {config.local_binary}. "
            "Use the combined ROBIN/MNP-Flex image or set MNPFLEX_LOCAL_BINARY."
        )


def _run_local_command(
    cmd: list[str], timeout: float, temp_dir: Path | None = None
) -> subprocess.CompletedProcess:
    """On timeout, stop the shell and its R/Quarto children before another run."""
    env = None
    if temp_dir is not None:
        temp_dir.mkdir(parents=True, exist_ok=True)
        env = {**os.environ, "TMPDIR": str(temp_dir.resolve())}
    proc = subprocess.Popen(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            text=True, start_new_session=(os.name == "posix"))
    try:
        stdout, stderr = proc.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        if os.name == "posix":
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        else:
            proc.kill()
        proc.communicate()
        raise
    return subprocess.CompletedProcess(cmd, proc.returncode, stdout, stderr)


def run_local_mnpflex(*, config: MNPFlexConfig, bed_path: Path,
                      sample_id: str, output_dir: Path) -> Path:
    validate_local_runtime(config)
    if not bed_path.is_file():
        raise FileNotFoundError(f"MNP-Flex input BED not found: {bed_path}")
    output_dir.mkdir(parents=True, exist_ok=True)
    # A fresh workspace prevents stale results being mistaken for a successful run.
    with tempfile.TemporaryDirectory(prefix="mnpflex-", dir=output_dir.resolve()) as tmp:
        cmd = [config.local_binary, "--input", str(bed_path.resolve()),
               "--sample", sample_id, "--out_dir", tmp]
        for flag, value in config.docker_cli_options():
            cmd.extend([flag, value])
        cmd.extend(config.docker_cmd_args)
        try:
            result = _run_local_command(cmd, timeout=config.docker_timeout_s, temp_dir=Path(tmp) / ".tmp")
        except subprocess.TimeoutExpired as exc:
            raise TimeoutError(
                f"MNP-Flex local run timed out after {config.docker_timeout_s}s."
            ) from exc
        if result.returncode:
            raise RuntimeError(f"MNP-Flex local run failed: {result.stderr or result.stdout or result.returncode}")
        raw = find_docker_output_dir(Path(tmp), bed_path.stem)
        summary = adapt_docker_outputs(raw, output_dir,
                                       docker_options=config.docker_options_payload())
        payload = json.loads(summary.read_text())
        payload.update(source="local", local_binary=config.local_binary)
        classifier = payload.get("classifier_summary", {}).get("classifier", {})
        if classifier.get("classifier_type") == "docker":
            classifier["classifier_type"] = "local"
        write_json_atomic(summary, payload)
        return summary
