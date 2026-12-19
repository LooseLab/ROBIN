"""Incremental reporting over immutable fusion candidate Parquet parts.

Detection stays in fusion_work. State is disposable: changed/deleted parts,
threshold changes or corrupt state cause a rebuild from the evidence dataset.
Only reported rows are cached; read-to-part indexes recover historical evidence
when a pair first qualifies or a previously observed read acquires another gene.
"""

from __future__ import annotations

import os
import pickle
import sqlite3
from contextlib import closing
from pathlib import Path
from uuid import uuid4

import pandas as pd

from robin.analysis.master_bed_generator import FileLock
from robin.classification_config import get_fusion_threshold

OUTPUTS = (
    (
        "target_candidates",
        "fusion_candidates_master.csv",
        "fusion_candidates_master_processed.pkl",
    ),
    (
        "genome_wide_candidates",
        "fusion_candidates_all.csv",
        "fusion_candidates_all_processed.pkl",
    ),
)
STATE_VERSION = 3


def _state_path(directory: Path, candidate_type: str) -> Path:
    return directory / f"{candidate_type}_incremental.pkl"


def _index_path(directory, candidate_type):
    return directory / f"{candidate_type}_incremental.sqlite"


def _discard_index(path):
    path.unlink(missing_ok=True)
    for suffix in ("-journal", "-wal", "-shm"):
        Path(str(path) + suffix).unlink(missing_ok=True)


def _open_index(path):
    db = sqlite3.connect(path)
    db.execute("PRAGMA cache_size = -2048")
    db.execute("PRAGMA temp_store = FILE")
    return db


def _initialize_index(db, generation, support):
    db.executescript("""
        CREATE TABLE metadata (
            generation TEXT, support INTEGER, publish_pending INTEGER,
            rows BLOB, has_rows INTEGER
        );
        CREATE TABLE parts (part TEXT PRIMARY KEY, size INTEGER, mtime INTEGER);
        CREATE TABLE read_genes (
            read_id TEXT, gene TEXT, PRIMARY KEY (read_id, gene)
        ) WITHOUT ROWID;
        CREATE TABLE read_parts (
            read_id TEXT, part TEXT, PRIMARY KEY (read_id, part)
        ) WITHOUT ROWID;
        CREATE INDEX read_parts_by_part ON read_parts (part, read_id);
        CREATE TABLE pair_reads (
            a TEXT, b TEXT, read_id TEXT, PRIMARY KEY (a, b, read_id)
        ) WITHOUT ROWID;
        CREATE INDEX pair_reads_by_read ON pair_reads (read_id, a, b);
        CREATE TABLE pair_counts (
            a TEXT, b TEXT, count INTEGER, PRIMARY KEY (a, b)
        ) WITHOUT ROWID;
    """)
    db.execute(
        "INSERT INTO metadata VALUES (?, ?, 1, ?, 0)",
        (
            generation,
            support,
            pickle.dumps(pd.DataFrame(), protocol=pickle.HIGHEST_PROTOCOL),
        ),
    )


def _ingest_parts(db, fw, new_parts, signatures):
    db.executescript("""
        CREATE TEMP TABLE touched (read_id TEXT PRIMARY KEY) WITHOUT ROWID;
        CREATE TEMP TABLE new_support (
            a TEXT, b TEXT, read_id TEXT, PRIMARY KEY (a, b, read_id)
        ) WITHOUT ROWID;
    """)
    for part in new_parts:
        for batch in fw.pq.ParquetFile(part).iter_batches(
            columns=["read_id", "col4"], batch_size=200000, use_threads=False
        ):
            frame = batch.to_pandas(use_threads=False)
            # Deduplicate within the current batch before updating the disk index.
            reads = set()
            genes = set()
            for rid, gene in frame.itertuples(index=False, name=None):
                if pd.isna(rid):
                    continue
                rid = str(rid)
                reads.add(rid)
                if not pd.isna(gene):
                    genes.add((rid, str(gene)))
            db.executemany(
                "INSERT OR IGNORE INTO touched VALUES (?)", ((r,) for r in reads)
            )
            db.executemany(
                "INSERT OR IGNORE INTO read_parts VALUES (?, ?)",
                ((r, part) for r in reads),
            )
            db.executemany("INSERT OR IGNORE INTO read_genes VALUES (?, ?)", genes)
        db.execute("INSERT INTO parts VALUES (?, ?, ?)", (part, *signatures[part]))

    # Every pair is supported by distinct reads, including reads whose genes
    # were observed in separate parts. Only touched reads need to be revisited.
    db.execute("""
        INSERT INTO new_support
        SELECT g1.gene, g2.gene, t.read_id
        FROM touched t
        JOIN read_genes g1 ON g1.read_id = t.read_id
        JOIN read_genes g2 ON g2.read_id = t.read_id AND g1.gene < g2.gene
        WHERE NOT EXISTS (
            SELECT 1 FROM pair_reads p
            WHERE p.a = g1.gene AND p.b = g2.gene AND p.read_id = t.read_id
        )
    """)
    db.execute("INSERT INTO pair_reads SELECT * FROM new_support")
    db.execute("""
        INSERT INTO pair_counts
        SELECT a, b, COUNT(*) FROM new_support GROUP BY a, b
        ON CONFLICT(a, b) DO UPDATE SET count = count + excluded.count
    """)


def _affected_parts(db, new_parts, support):
    affected = db.execute(
        """
        SELECT DISTINCT p.a, p.b, c.count
        FROM touched t JOIN pair_reads p ON p.read_id = t.read_id
        JOIN pair_counts c ON c.a = p.a AND c.b = p.b
        WHERE c.count >= ?
    """,
        (support,),
    )
    part_pairs = {}
    for a, b, count in affected:
        new_count = db.execute(
            "SELECT COUNT(*) FROM new_support WHERE a = ? AND b = ?", (a, b)
        ).fetchone()[0]
        # Established pairs need historical evidence only for newly supporting
        # reads. Newly qualifying pairs need every supporting read.
        table = "new_support" if count - new_count >= support else "pair_reads"
        relevant = set(new_parts)
        relevant.update(
            part
            for (part,) in db.execute(
                f"""SELECT DISTINCT rp.part FROM {table} p
                    JOIN read_parts rp ON rp.read_id = p.read_id
                    WHERE p.a = ? AND p.b = ?""",
                (a, b),
            )
        )
        for part in relevant:
            part_pairs.setdefault(part, set()).add((a, b))
    return part_pairs


def _update_report_rows(db, fw, rows, part_pairs):
    db.execute(
        "CREATE TEMP TABLE wanted_pairs (a TEXT, b TEXT, PRIMARY KEY(a, b)) WITHOUT ROWID"
    )
    updates = []
    for part, pairs in sorted(part_pairs.items()):
        if not rows.empty:
            tags = {",".join(pair) for pair in pairs}
            rows = rows[~((rows["__fusion_part"] == part) & rows["tag"].isin(tags))]
        db.execute("DELETE FROM wanted_pairs")
        db.executemany("INSERT INTO wanted_pairs VALUES (?, ?)", pairs)
        # Restrict the evidence routing index to reads in this part.
        genes = {}
        pair_reads = {pair: set() for pair in pairs}
        for rid, a, b in db.execute(
            """
            SELECT p.read_id, p.a, p.b FROM read_parts rp
            JOIN pair_reads p ON p.read_id = rp.read_id
            JOIN wanted_pairs w ON w.a = p.a AND w.b = p.b
            WHERE rp.part = ?
        """,
            (part,),
        ):
            genes.setdefault(rid, set()).update((a, b))
            pair_reads[(a, b)].add(rid)
        for batch in fw.pq.ParquetFile(part).iter_batches(
            batch_size=200000, use_threads=False
        ):
            frame = batch.to_pandas(use_threads=False)
            tagged = list(
                fw._route_fusion_evidence(frame, sorted(pairs), genes, pair_reads)
            )
            for subset in tagged:
                subset["__fusion_part"] = part
            if tagged:
                updates.append(pd.concat(tagged, ignore_index=True).drop_duplicates())
    if updates:
        return (
            pd.concat([rows, *updates], ignore_index=True)
            if not rows.empty
            else pd.concat(updates, ignore_index=True)
        )
    return rows


def update_gene_pair_calls(candidate_type, csv_name, pickle_name, work_dir, sample_id):
    """Update an exact, disk-backed support index and publish replayable reports."""
    from robin.analysis import fusion_work as fw

    directory = Path(work_dir) / sample_id
    directory.mkdir(parents=True, exist_ok=True)
    with FileLock(str(directory / "_locks" / "fusion_gene_calls.lock"), timeout=300):
        fw._migrate_legacy_parquet_to_dataset(work_dir, sample_id)
        parts = sorted(
            Path(fw._get_parquet_dataset_dir(work_dir, sample_id, candidate_type)).glob(
                "*.parquet"
            )
        )
        signatures = {}
        for part in parts:
            stat = part.stat()
            signatures[str(part)] = (stat.st_size, stat.st_mtime_ns)
        support = get_fusion_threshold("read_support")
        state_path = _state_path(directory, candidate_type)
        index_path = _index_path(directory, candidate_type)
        csv_path, processed_path = directory / csv_name, directory / pickle_name
        try:
            # Version 3 markers contain only a version and generation UUID.
            # Do not deserialize the potentially large version 2 support maps.
            if state_path.stat().st_size > 4096:
                raise ValueError("Legacy gene calling state")
            with state_path.open("rb") as handle:
                marker = pickle.load(handle)
            if marker["version"] != STATE_VERSION:
                raise ValueError("Incompatible gene calling state")
            with closing(_open_index(index_path)) as db:
                generation, old_support, pending, has_rows = db.execute(
                    "SELECT generation, support, publish_pending, has_rows FROM metadata"
                ).fetchone()
                if generation != marker["generation"] or old_support != support:
                    raise ValueError("Incompatible gene calling index")
                previous_parts = {
                    part: (size, mtime)
                    for part, size, mtime in db.execute("SELECT * FROM parts")
                }
                if any(signatures.get(p) != sig for p, sig in previous_parts.items()):
                    raise ValueError("Previously processed evidence changed")
        except (
            OSError,
            EOFError,
            pickle.UnpicklingError,
            sqlite3.Error,
            KeyError,
            TypeError,
            ValueError,
            AttributeError,
            AssertionError,
        ):
            # Parquet is authoritative. Any old pickle or incomplete index can
            # be rebuilt without losing evidence.
            state_path.unlink(missing_ok=True)
            _discard_index(index_path)
            generation = uuid4().hex
            with closing(_open_index(index_path)) as db, db:
                _initialize_index(db, generation, support)
            temporary = state_path.with_suffix(".tmp")
            with temporary.open("wb") as handle:
                pickle.dump(
                    {"version": STATE_VERSION, "generation": generation}, handle
                )
            os.replace(temporary, state_path)
            previous_parts = {}
            pending, has_rows = True, False

        new_parts = [part for part in signatures if part not in previous_parts]
        outputs_current = (
            csv_path.exists() and processed_path.exists()
            if has_rows
            else not csv_path.exists() and not processed_path.exists()
        )
        if not new_parts and not pending and outputs_current:
            return

        with closing(_open_index(index_path)) as db:
            rows = None
            with db:
                if new_parts:
                    # All support changes and pending publication commit together.
                    _ingest_parts(db, fw, new_parts, signatures)
                    part_pairs = _affected_parts(db, new_parts, support)
                    if part_pairs:
                        rows = pickle.loads(
                            db.execute("SELECT rows FROM metadata").fetchone()[0]
                        )
                        rows = _update_report_rows(db, fw, rows, part_pairs)
                        has_rows = not rows.empty
                        db.execute(
                            "UPDATE metadata SET rows = ?, has_rows = ?, publish_pending = 1",
                            (
                                pickle.dumps(rows, protocol=pickle.HIGHEST_PROTOCOL),
                                int(has_rows),
                            ),
                        )
                        pending = True
                if not pending and not outputs_current:
                    db.execute("UPDATE metadata SET publish_pending = 1")
                    pending = True

            if not pending:
                return
            if not has_rows:
                csv_path.unlink(missing_ok=True)
                processed_path.unlink(missing_ok=True)
            else:
                if rows is None:
                    rows = pickle.loads(
                        db.execute("SELECT rows FROM metadata").fetchone()[0]
                    )
                temporary_csv = csv_path.with_suffix(".tmp")
                rows.drop(columns="__fusion_part").to_csv(temporary_csv, index=False)
                del rows
                os.replace(temporary_csv, csv_path)
                if (
                    fw.preprocess_fusion_data_standalone(
                        pd.read_csv(csv_path), str(processed_path)
                    )
                    is False
                ):
                    raise OSError(
                        f"Could not publish processed fusion report {processed_path}"
                    )
            with db:
                db.execute("UPDATE metadata SET publish_pending = 0")


def reconcile_gene_pair_calls(work_dir, sample_id):
    """Authoritatively rebuild both gene reports, even with no pending BAMs.

    Discard incremental state so a subsequent live batch bootstraps from the
    reconciled evidence. No structural-variant or master-BED work is performed.
    """
    from robin.analysis import fusion_work as fw

    directory = Path(work_dir) / sample_id
    with (
        FileLock(str(directory / "_locks" / "fusion_staging.lock"), timeout=300),
        FileLock(str(directory / "_locks" / "fusion_gene_calls.lock"), timeout=300),
    ):
        # A single-file job can leave gene evidence below its staging threshold.
        # Flush only gene parts here; leave SV staging and pending counters alone.
        fw._migrate_legacy_parquet_to_dataset(work_dir, sample_id)
        counts = fw._load_fusion_counts(work_dir, sample_id)
        for candidate_type, prefix in (
            ("target_candidates", "target"),
            ("genome_wide_candidates", "genome"),
        ):
            for part in sorted(
                (directory / "_fusion_staging").glob(f"{prefix}_*.parquet")
            ):
                batch_id = int(part.stem.split("_")[-1])
                fw._append_fusion_candidates_parquet_from_file(
                    str(part), candidate_type, work_dir, sample_id, batch_id
                )
            counts[candidate_type] = fw._count_parquet_rows(
                [
                    str(p)
                    for p in Path(
                        fw._get_parquet_dataset_dir(work_dir, sample_id, candidate_type)
                    ).glob("*.parquet")
                ]
            )
        fw._save_fusion_counts(work_dir, sample_id, counts)
        for candidate_type, csv_name, pickle_name in OUTPUTS:
            fw._rebuild_filtered_fusion_candidates(
                candidate_type, csv_name, pickle_name, work_dir, sample_id
            )
            _state_path(directory, candidate_type).unlink(missing_ok=True)
            _discard_index(_index_path(directory, candidate_type))
