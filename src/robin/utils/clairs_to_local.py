"""Small Docker-API-compatible runner for bundled ClairS-To.

The target analysis code already has a Docker-container execution path. This
adapter lets the same lifecycle run the bundled ClairS-To entrypoint directly
when ROBIN is packaged with the ClairS-To environment.
"""

from __future__ import annotations

import shlex
import subprocess
from dataclasses import dataclass
from typing import Any


@dataclass
class _Process:
    command: str
    proc: subprocess.Popen[str] | None = None
    output: str = ""


class _LocalImages:
    def get(self, _image: str) -> object:
        return object()

    def pull(self, _image: str) -> object:
        return object()


class _LocalAPI:
    def __init__(self) -> None:
        self._processes: dict[str, _Process] = {}
        self._counter = 0

    def create_host_config(self, **kwargs: Any) -> dict[str, Any]:
        return dict(kwargs)

    def create_container(self, *, command: str, **_kwargs: Any) -> dict[str, str]:
        self._counter += 1
        container_id = f"local-clairs-to-{self._counter}"
        self._processes[container_id] = _Process(command=command)
        return {"Id": container_id}

    def start(self, *, container: str) -> None:
        record = self._processes[container]
        record.proc = subprocess.Popen(
            shlex.split(record.command),
            shell=False,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            bufsize=1,
        )

    def logs(self, *, container: str, stream: bool = False, **_kwargs: Any):
        record = self._processes[container]
        if stream:
            assert record.proc is not None

            def iterator():
                assert record.proc is not None
                assert record.proc.stdout is not None
                for line in record.proc.stdout:
                    record.output += line
                    yield line.encode()

            return iterator()
        return record.output.encode()

    def wait(self, *, container: str) -> dict[str, int]:
        record = self._processes[container]
        assert record.proc is not None
        status = record.proc.wait()
        if record.proc.stdout is not None:
            record.output += record.proc.stdout.read() or ""
        return {"StatusCode": int(status)}

    def inspect_container(self, **_kwargs: Any) -> dict[str, Any]:
        return {"State": {"OOMKilled": False}}

    def remove_container(self, *, container: str, **_kwargs: Any) -> None:
        self._processes.pop(container, None)


class LocalClairsClient:
    """Subset of the Docker client API used by target_analysis."""

    def __init__(self) -> None:
        self.images = _LocalImages()
        self.api = _LocalAPI()

    def ping(self) -> bool:
        return True
