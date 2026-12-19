"""Bounded-memory exact read-ID sets shared by BAM workflows."""
from __future__ import annotations

import os
import sqlite3
import tempfile
from typing import Iterator


class ReadIDStore:
    """Keep small sets in RAM and spill large exact ID sets to a temporary DB."""

    def __init__(self, limit: int = 50_000) -> None:
        self._limit = limit
        self._ids: set[str | None] = set()
        self._directory: tempfile.TemporaryDirectory | None = None
        self._db: sqlite3.Connection | None = None
        self._missing_id = False

    def _spill(self) -> None:
        try:
            self._directory = tempfile.TemporaryDirectory(prefix="robin-read-ids-")
            self._db = sqlite3.connect(os.path.join(self._directory.name, "ids.sqlite"))
            # This database is disposable scratch space. The final ID file is
            # published atomically only after the entire BAM has been scanned.
            self._db.execute("PRAGMA journal_mode = OFF")
            self._db.execute("PRAGMA synchronous = OFF")
            self._db.execute("PRAGMA cache_size = -2048")
            self._db.execute("CREATE TABLE ids (read_id TEXT PRIMARY KEY) WITHOUT ROWID")
            self._db.executemany(
                "INSERT INTO ids VALUES (?)",
                ((read_id,) for read_id in self._ids if read_id is not None),
            )
        except (OSError, sqlite3.Error) as exc:
            self.close()
            raise RuntimeError("Unable to spill read IDs to disk") from exc
        self._missing_id = None in self._ids
        self._ids.clear()

    def add(self, read_id: str | None) -> None:
        if self._db is None:
            self._ids.add(read_id)
            if len(self._ids) > self._limit:
                self._spill()
        elif read_id is None:
            self._missing_id = True
        else:
            self._db.execute("INSERT OR IGNORE INTO ids VALUES (?)", (read_id,))

    def __len__(self) -> int:
        if self._db is None:
            return len(self._ids)
        # Every successful change is a unique insert, including the initial spill.
        return self._db.total_changes + int(self._missing_id)

    def __contains__(self, read_id: str | None) -> bool:
        if self._db is None:
            return read_id in self._ids
        if read_id is None:
            return self._missing_id
        return self._db.execute(
            "SELECT 1 FROM ids WHERE read_id = ?", (read_id,)
        ).fetchone() is not None

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, traceback):
        self.close()

    def clear(self) -> None:
        self.close()

    def __iter__(self) -> Iterator[str | None]:
        if self._db is None:
            yield from self._ids
        else:
            for (read_id,) in self._db.execute("SELECT read_id FROM ids"):
                yield read_id
            if self._missing_id:
                yield None

    def sorted_ids(self) -> Iterator[str | None]:
        if self._db is None or self._missing_id:
            yield from sorted(self)
        else:
            for (read_id,) in self._db.execute("SELECT read_id FROM ids ORDER BY read_id"):
                yield read_id

    def close(self) -> None:
        try:
            if self._db is not None:
                self._db.close()
                self._db = None
        finally:
            if self._directory is not None:
                self._directory.cleanup()
                self._directory = None
            self._ids.clear()
            self._missing_id = False
