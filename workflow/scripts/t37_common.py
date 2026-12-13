"""DuckDB connection with the pinned miint extension, shared by the t37_* scripts."""

import hashlib
from pathlib import Path

import duckdb


def connect(miint_version: str, memory_limit: str, threads: int):
    con = duckdb.connect()
    con.execute("INSTALL miint FROM community")
    con.execute("LOAD miint")
    (version,) = con.execute(
        "SELECT extension_version FROM duckdb_extensions() "
        "WHERE extension_name = 'miint'"
    ).fetchone()
    if version != miint_version:
        raise SystemExit(f"miint {version} loaded, {miint_version} pinned")
    con.execute(f"SET memory_limit = '{memory_limit}'")
    con.execute(f"SET threads = {threads}")
    return con


def check_sha256(path: Path, expected: str) -> None:
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    if digest.hexdigest() != expected:
        raise SystemExit(f"{path} sha256 {digest.hexdigest()}, expected {expected}")
