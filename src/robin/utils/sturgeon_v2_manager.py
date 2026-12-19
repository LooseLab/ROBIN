"""Locate Sturgeon v2 weights outside the ROBIN install.

The CNS v2.5 model is about 3.4 GiB. It is downloaded into a resources
directory that is not part of the ROBIN package, so a future container
can mount or replace that directory without rebuilding the application.

Default layout::

    ~/.robin/resources/sturgeon_v2/cns-v2.5.zip

Override the root with ``ROBIN_RESOURCES_DIR`` (for example
``/opt/robin/resources`` in Docker). Point at an already provisioned zip
with ``ROBIN_STURGEON_V2_MODEL_PATH``.

The hg38 probe BED ships with ROBIN. A file of the same name in the
resources directory is used instead when present, so the site map can be
updated from the same volume as the model.
"""

from __future__ import annotations

import hashlib
import logging
import os
import urllib.error
import urllib.request
from pathlib import Path
from typing import Optional

from robin.utils.external_resources import ENV_RESOURCES_DIR, get_resources_dir

logger = logging.getLogger("robin.sturgeon_v2")

ENV_MODEL_PATH = "ROBIN_STURGEON_V2_MODEL_PATH"
ENV_MODEL_URL = "ROBIN_STURGEON_V2_MODEL_URL"
ENV_PROBES = "ROBIN_STURGEON_V2_PROBES"

RESOURCES_SUBDIR = "sturgeon_v2"
DEFAULT_MODEL_FILENAME = "cns-v2.5.zip"
DEFAULT_MODEL_URL = (
    "https://zenodo.org/records/22899108/files/cns-v2.5.zip?download=1"
)
# Zenodo record 22899108, file cns-v2.5.zip.
DEFAULT_MODEL_MD5 = "9e45b5d8788b7fecce1d1d4293e32fc9"
DEFAULT_MODEL_SIZE = 3_398_111_239
PROBE_BED_NAME = "probe_hg38.bed"

_DOWNLOAD_CHUNK = 1024 * 1024
_PROGRESS_EVERY = 256 * 1024 * 1024


class SturgeonV2NotInstalledError(RuntimeError):
    """Raised when the external ``sturgeon_v2`` package is not importable."""


def get_sturgeon_v2_resources_dir() -> Path:
    """Directory that holds the downloaded Sturgeon v2 model."""
    path = get_resources_dir() / RESOURCES_SUBDIR
    path.mkdir(parents=True, exist_ok=True)
    return path


def packaged_probe_bed() -> Path:
    """Probe BED shipped inside the ROBIN package."""
    return (
        Path(__file__).resolve().parent.parent
        / "resources"
        / RESOURCES_SUBDIR
        / PROBE_BED_NAME
    )


def resolve_probe_bed() -> Path:
    """
    Resolve the hg38 probe BED used to convert methylation sites.

    Precedence:
    1. ``ROBIN_STURGEON_V2_PROBES``
    2. ``<resources>/sturgeon_v2/probe_hg38.bed`` when that file exists
    3. The BED packaged with ROBIN
    """
    override = (os.environ.get(ENV_PROBES) or "").strip()
    if override:
        path = Path(override).expanduser()
        if not path.is_file():
            raise FileNotFoundError(
                f"{ENV_PROBES} does not point at a probe BED: {path}"
            )
        return path

    resources_copy = get_sturgeon_v2_resources_dir() / PROBE_BED_NAME
    if resources_copy.is_file() and resources_copy.stat().st_size > 0:
        return resources_copy

    packaged = packaged_probe_bed()
    if not packaged.is_file():
        raise FileNotFoundError(
            f"Sturgeon v2 probe BED is missing from the ROBIN package: {packaged}"
        )
    return packaged


def model_url() -> str:
    override = (os.environ.get(ENV_MODEL_URL) or "").strip()
    return override or DEFAULT_MODEL_URL


def uses_default_model_url() -> bool:
    return model_url() == DEFAULT_MODEL_URL


def model_file_is_ready(path: Path, *, expected_size: Optional[int] = None) -> bool:
    """True when ``path`` exists, is non-empty, and matches ``expected_size`` if set."""
    if not path.is_file():
        return False
    size = path.stat().st_size
    if size <= 0:
        return False
    if expected_size is not None and size != expected_size:
        return False
    return True


def require_sturgeon_v2_package() -> None:
    """Raise a clear error when ``sturgeon_v2`` is not installed."""
    try:
        import sturgeon_v2  # noqa: F401
    except ModuleNotFoundError as exc:
        raise SturgeonV2NotInstalledError(
            "The sturgeon_v2 package is not installed. Install the optional extra:\n"
            "  pip install 'robin[sturgeon_v2]'\n"
            "or from source:\n"
            "  pip install git+https://github.com/deRidderLab/sturgeon-v2.git"
        ) from exc


def _expected_size_for_download() -> Optional[int]:
    if uses_default_model_url():
        return DEFAULT_MODEL_SIZE
    return None


def _expected_md5_for_download() -> Optional[str]:
    if uses_default_model_url():
        return DEFAULT_MODEL_MD5
    return None


def download_model(
    url: str,
    target_path: Path,
    *,
    expected_md5: Optional[str] = None,
    expected_size: Optional[int] = None,
) -> Path:
    """Stream ``url`` to ``target_path`` and optionally verify size and MD5."""
    target_path.parent.mkdir(parents=True, exist_ok=True)
    partial = target_path.with_suffix(target_path.suffix + ".partial")
    if partial.exists():
        partial.unlink()

    request = urllib.request.Request(
        url,
        headers={"User-Agent": "ROBIN-sturgeon-v2"},
    )
    hasher = hashlib.md5()
    downloaded = 0
    next_report = _PROGRESS_EVERY
    logger.info("Downloading Sturgeon v2 model from %s", url)
    print(f"Downloading Sturgeon v2 model to {target_path} …")
    try:
        with urllib.request.urlopen(request, timeout=120) as response:
            with partial.open("wb") as handle:
                while True:
                    chunk = response.read(_DOWNLOAD_CHUNK)
                    if not chunk:
                        break
                    handle.write(chunk)
                    hasher.update(chunk)
                    downloaded += len(chunk)
                    if downloaded >= next_report:
                        print(f"  … {downloaded / 1e9:.1f} GB")
                        next_report += _PROGRESS_EVERY
    except urllib.error.URLError as exc:
        if partial.exists():
            partial.unlink()
        raise RuntimeError(f"Failed to download Sturgeon v2 model: {exc}") from exc

    if expected_size is not None and downloaded != expected_size:
        partial.unlink(missing_ok=True)
        raise RuntimeError(
            f"Sturgeon v2 download size mismatch: expected {expected_size} bytes, "
            f"got {downloaded}"
        )
    digest = hasher.hexdigest()
    if expected_md5 is not None and digest != expected_md5:
        partial.unlink(missing_ok=True)
        raise RuntimeError(
            "Sturgeon v2 download checksum mismatch: "
            f"expected md5 {expected_md5}, got {digest}"
        )

    partial.replace(target_path)
    print(f"Sturgeon v2 model saved to {target_path}")
    logger.info("Sturgeon v2 model saved to %s (%s bytes)", target_path, downloaded)
    return target_path


def resolve_model_path(
    *,
    model_path: Optional[str | Path] = None,
    download_if_missing: bool = True,
) -> Path:
    """
    Resolve the local ``cns-v2.5.zip``.

    Precedence:
    1. Explicit ``model_path``
    2. ``ROBIN_STURGEON_V2_MODEL_PATH``
    3. ``<ROBIN_RESOURCES_DIR>/sturgeon_v2/cns-v2.5.zip``, downloaded when missing

    The default location is ``~/.robin/resources``, outside the ROBIN package.
    """
    if model_path is not None:
        path = Path(model_path).expanduser()
        if not model_file_is_ready(path):
            raise FileNotFoundError(f"Sturgeon v2 model not found: {path}")
        return path.resolve()

    env_path = (os.environ.get(ENV_MODEL_PATH) or "").strip()
    if env_path:
        path = Path(env_path).expanduser()
        if not model_file_is_ready(path):
            raise FileNotFoundError(
                f"{ENV_MODEL_PATH} does not point at a model zip: {path}"
            )
        return path.resolve()

    dest = get_sturgeon_v2_resources_dir() / DEFAULT_MODEL_FILENAME
    expected_size = _expected_size_for_download()
    if model_file_is_ready(dest, expected_size=expected_size):
        return dest.resolve()

    if not download_if_missing:
        raise FileNotFoundError(
            f"Sturgeon v2 model is missing at {dest}. "
            f"Download it with a Sturgeon v2 job, or set {ENV_MODEL_PATH}."
        )

    return download_model(
        model_url(),
        dest,
        expected_md5=_expected_md5_for_download(),
        expected_size=expected_size,
    ).resolve()


def ensure_sturgeon_v2_assets(
    *,
    model_path: Optional[str | Path] = None,
    download_if_missing: bool = True,
) -> dict[str, Path]:
    """Return ``model_zip`` and ``probes_bed`` paths, downloading the model if needed."""
    require_sturgeon_v2_package()
    return {
        "model_zip": resolve_model_path(
            model_path=model_path,
            download_if_missing=download_if_missing,
        ),
        "probes_bed": resolve_probe_bed(),
    }
