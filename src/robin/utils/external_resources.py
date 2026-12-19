"""Shared location for files that must not live inside the ROBIN package.

``ROBIN_RESOURCES_DIR`` (default ``~/.robin/resources``) is the root. Sturgeon
v1 and the nanoDX weights go in ``models/``. Sturgeon v2 uses ``sturgeon_v2/``.
Panels added with ``robin add-panel`` go in ``panels/``. The ClinVar VCF goes
in ``clinvar/``. The snpEff ``hg38`` database goes in ``snpeff/``. A container
can mount or replace this directory without rebuilding ROBIN.
"""

from __future__ import annotations

import os
import shutil
from pathlib import Path

ENV_RESOURCES_DIR = "ROBIN_RESOURCES_DIR"
ENV_MIGRATE_PACKAGED_MODELS = "ROBIN_MIGRATE_PACKAGED_MODELS"

MODELS_SUBDIR = "models"
PANELS_SUBDIR = "panels"
CLINVAR_SUBDIR = "clinvar"
SNPEFF_SUBDIR = "snpeff"
BUILTIN_PANELS = ("rCNS2", "AML")
_PACKAGED_CLINVAR_NAMES = (
    "clinvar.vcf.gz",
    "clinvar.vcf.gz.tbi",
    "clinvar.vcf.gz.meta.json",
)

# Files that older installs downloaded into ``src/robin/models``.
_PACKAGED_MODEL_NAMES = (
    "general.zip",
    "Capper_et_al_NN_v2.pkl",
    "pancan_devel_v5i_NN_v2.pkl",
)


def resources_dir_path() -> Path:
    """External resources root. Does not create it."""
    override = (os.environ.get(ENV_RESOURCES_DIR) or "").strip()
    if override:
        return Path(override).expanduser()
    return Path.home() / ".robin" / "resources"


def get_resources_dir() -> Path:
    """Return the external resources root, creating it when possible."""
    path = resources_dir_path()
    path.mkdir(parents=True, exist_ok=True)
    return path


def packaged_models_dir() -> Path:
    """In-package models directory used by installs from before the move."""
    return Path(__file__).resolve().parent.parent / "models"


def _migration_enabled() -> bool:
    flag = (os.environ.get(ENV_MIGRATE_PACKAGED_MODELS) or "1").strip().lower()
    return flag not in {"0", "false", "no", "off"}


def migrate_packaged_models(dest: Path) -> None:
    """Move legacy in-package weights into ``dest`` when the new file is absent.

    A same-filesystem move does not re-download ``general.zip``. Set
    ``ROBIN_MIGRATE_PACKAGED_MODELS=0`` to leave the package copies in place.
    """
    if not _migration_enabled():
        return
    legacy = packaged_models_dir()
    try:
        if not legacy.is_dir() or legacy.resolve() == dest.resolve():
            return
    except OSError:
        return
    dest.mkdir(parents=True, exist_ok=True)
    for name in _PACKAGED_MODEL_NAMES:
        source = legacy / name
        target = dest / name
        if target.exists() or not source.is_file():
            continue
        try:
            if source.stat().st_size <= 0:
                continue
        except OSError:
            continue
        shutil.move(str(source), str(target))
        print(f"Moved {name} out of the ROBIN package to {target}")


def get_models_dir() -> Path:
    """Directory for ``general.zip`` and the nanoDX model files."""
    path = get_resources_dir() / MODELS_SUBDIR
    path.mkdir(parents=True, exist_ok=True)
    migrate_packaged_models(path)
    return path


def migrate_packaged_clinvar(dest: Path) -> None:
    """Move a ClinVar VCF that older installs wrote into ``robin/resources``.

    Set ``ROBIN_MIGRATE_PACKAGED_MODELS=0`` to leave the package copies in place.
    """
    if not _migration_enabled():
        return
    legacy = packaged_resources_dir()
    try:
        if not legacy.is_dir() or legacy.resolve() == dest.resolve():
            return
    except OSError:
        return
    dest.mkdir(parents=True, exist_ok=True)
    for name in _PACKAGED_CLINVAR_NAMES:
        source = legacy / name
        target = dest / name
        if target.exists() or not source.is_file():
            continue
        try:
            if source.stat().st_size <= 0:
                continue
        except OSError:
            continue
        shutil.move(str(source), str(target))
        print(f"Moved {name} out of the ROBIN package to {target}")


def get_clinvar_dir() -> Path:
    """Directory for ``clinvar.vcf.gz`` and its tabix index, outside the package."""
    path = get_resources_dir() / CLINVAR_SUBDIR
    path.mkdir(parents=True, exist_ok=True)
    migrate_packaged_clinvar(path)
    return path


def get_snpeff_data_dir() -> Path:
    """Writable directory for the snpEff genome database.

    snpEff's own data directory lives inside the conda environment. A
    Singularity image cannot update that path, so ROBIN stores ``hg38`` here
    and passes it with ``snpEff -dataDir``.
    """
    path = get_resources_dir() / SNPEFF_SUBDIR
    path.mkdir(parents=True, exist_ok=True)
    return path


def packaged_resources_dir() -> Path:
    """On-disk ``robin/resources`` directory that ships with the package."""
    return Path(__file__).resolve().parent.parent / "resources"


def custom_panels_dir() -> Path:
    """Directory for panels added with ``robin add-panel``. Does not create it."""
    return resources_dir_path() / PANELS_SUBDIR


def get_custom_panels_dir() -> Path:
    """Create and return the external custom-panel directory."""
    path = custom_panels_dir()
    path.mkdir(parents=True, exist_ok=True)
    return path


def panel_search_dirs() -> list[Path]:
    """Custom panels first, then the panels that ship inside the package."""
    dirs: list[Path] = []
    external = custom_panels_dir()
    if external.is_dir():
        dirs.append(external)
    packaged = packaged_resources_dir()
    if packaged.is_dir():
        dirs.append(packaged)
    return dirs


def resolve_panel_file(filename: str) -> Path | None:
    """Find a panel BED in the external panels folder, then in the package."""
    for directory in panel_search_dirs():
        candidate = directory / filename
        if candidate.is_file():
            return candidate
    return None


def list_installed_panel_names() -> list[str]:
    """Panel names from the external folder and from packaged panel BEDs."""
    names = set(BUILTIN_PANELS)
    for directory in panel_search_dirs():
        for bed_file in directory.glob("*_panel_name_uniq.bed"):
            names.add(bed_file.stem.replace("_panel_name_uniq", ""))
    return sorted(names)
