"""snpEff genome database stored outside the ROBIN package and image.

snpEff normally downloads ``hg38`` into its conda data directory. That path is
inside a Singularity image and cannot be updated after the image is built.
ROBIN keeps the database under ``$ROBIN_RESOURCES_DIR/snpeff`` and passes
``-dataDir`` so the first annotation can download it into a writable mount.
"""

from __future__ import annotations

import logging
import subprocess
from pathlib import Path

from robin.utils.external_resources import get_snpeff_data_dir

logger = logging.getLogger("robin.snpeff")

SNPEFF_GENOME = "hg38"
SNPEFF_DATABASE_MARKER = "snpEffectPredictor.bin"


def snpeff_genome_dir(data_dir: Path | None = None) -> Path:
    directory = data_dir if data_dir is not None else get_snpeff_data_dir()
    return directory / SNPEFF_GENOME


def snpeff_database_ready(data_dir: Path | None = None) -> bool:
    marker = snpeff_genome_dir(data_dir) / SNPEFF_DATABASE_MARKER
    try:
        return marker.is_file() and marker.stat().st_size > 0
    except OSError:
        return False


def snpeff_annotate_command(vcf_path: str, *, verbose: bool = False) -> list[str]:
    """argv for ``snpEff hg38``, reading the database from the external directory."""
    return [
        "snpEff",
        "-dataDir",
        str(get_snpeff_data_dir()),
        "-v" if verbose else "-q",
        SNPEFF_GENOME,
        vcf_path,
    ]


def ensure_snpeff_database(*, download_if_missing: bool = True) -> Path:
    """Return the snpEff data directory, downloading ``hg38`` when it is absent."""
    data_dir = get_snpeff_data_dir()
    if snpeff_database_ready(data_dir):
        return data_dir
    if not download_if_missing:
        raise FileNotFoundError(
            f"snpEff {SNPEFF_GENOME} database is missing from {data_dir}"
        )

    command = ["snpEff", "download", "-dataDir", str(data_dir), SNPEFF_GENOME]
    logger.info("Downloading snpEff %s database into %s", SNPEFF_GENOME, data_dir)
    print(f"Downloading snpEff {SNPEFF_GENOME} database into {data_dir}")
    try:
        subprocess.run(command, check=True)
    except FileNotFoundError as exc:
        raise FileNotFoundError(
            "snpEff is not on PATH, so the hg38 database cannot be downloaded."
        ) from exc
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(
            f"snpEff download of {SNPEFF_GENOME} into {data_dir} failed "
            f"with exit code {exc.returncode}."
        ) from exc

    if not snpeff_database_ready(data_dir):
        raise RuntimeError(
            f"snpEff download finished but {snpeff_genome_dir(data_dir) / SNPEFF_DATABASE_MARKER} "
            "is missing."
        )
    return data_dir
