"""Local knowledge cache (SQLite) for public databases.

Only *public* reference data is stored here. Your own genome is never written to disk
by Gene Browser except in the report you ask it to produce.
"""

from __future__ import annotations

import os
import sqlite3
import time
from pathlib import Path

SCHEMA = """
CREATE TABLE IF NOT EXISTS sources (
    name TEXT PRIMARY KEY,
    version TEXT,
    imported_at REAL,
    records INTEGER,
    origin TEXT,
    license TEXT
);
CREATE TABLE IF NOT EXISTS clinvar (
    rsid TEXT, chrom TEXT, pos INTEGER, ref TEXT, alt TEXT,
    gene TEXT, name TEXT, significance TEXT, review_status TEXT, stars INTEGER,
    phenotypes TEXT, variation_id INTEGER, af REAL, af_source TEXT, disease_ids TEXT
);
CREATE INDEX IF NOT EXISTS clinvar_rsid ON clinvar(rsid);
CREATE TABLE IF NOT EXISTS gwas (
    rsid TEXT, risk_allele TEXT, trait TEXT, mapped_trait TEXT, gene TEXT,
    p_value REAL, effect REAL, ci_text TEXT, risk_freq REAL, pubmed TEXT, study TEXT
);
CREATE INDEX IF NOT EXISTS gwas_rsid ON gwas(rsid);
CREATE TABLE IF NOT EXISTS efo_map (term TEXT PRIMARY KEY, parent TEXT);
CREATE TABLE IF NOT EXISTS trait_info (term TEXT PRIMARY KEY, efo_id TEXT, name TEXT, definition TEXT, synonyms TEXT);
CREATE TABLE IF NOT EXISTS study_ancestry (pubmed TEXT, ancestry TEXT, country TEXT, n REAL);
CREATE TABLE IF NOT EXISTS disease_inheritance (disease_id TEXT PRIMARY KEY, modes TEXT, incomplete_penetrance INTEGER);
CREATE TABLE IF NOT EXISTS gene_disease (gene TEXT, disease_id TEXT);
CREATE INDEX IF NOT EXISTS gene_disease_gene ON gene_disease(gene);
CREATE TABLE IF NOT EXISTS pgs_scores (
    pgs_id TEXT PRIMARY KEY, name TEXT, trait TEXT, weight_type TEXT,
    build TEXT, variants INTEGER, citation TEXT
);
CREATE TABLE IF NOT EXISTS pgs_weights (
    pgs_id TEXT, rsid TEXT, chrom TEXT, pos INTEGER,
    effect_allele TEXT, other_allele TEXT, weight REAL, effect_freq REAL
);
CREATE INDEX IF NOT EXISTS pgs_weights_id ON pgs_weights(pgs_id);
"""


def home() -> Path:
    p = Path(os.environ.get("GENEBROWSER_HOME", Path.home() / ".genebrowser"))
    p.mkdir(parents=True, exist_ok=True)
    return p


def downloads_dir() -> Path:
    d = home() / "downloads"
    d.mkdir(exist_ok=True)
    return d


def db_path() -> Path:
    return home() / "knowledge.sqlite"


def connect(path: Path | None = None) -> sqlite3.Connection:
    con = sqlite3.connect(path or db_path())
    con.row_factory = sqlite3.Row
    con.executescript(SCHEMA)
    # Migrate databases created before ClinVar frequencies existed.
    cols = {r[1] for r in con.execute("PRAGMA table_info(clinvar)")}
    for col, typ in (("af", "REAL"), ("af_source", "TEXT"), ("disease_ids", "TEXT")):
        if col not in cols:
            con.execute(f"ALTER TABLE clinvar ADD COLUMN {col} {typ}")
    return con


def record_source(con: sqlite3.Connection, name: str, records: int, origin: str,
                  license: str, version: str = "") -> None:
    con.execute(
        "INSERT OR REPLACE INTO sources VALUES (?,?,?,?,?,?)",
        (name, version, time.time(), records, origin, license),
    )
    con.commit()


def sources(con: sqlite3.Connection) -> list[dict]:
    return [dict(r) for r in con.execute("SELECT * FROM sources ORDER BY name")]


def has_source(con: sqlite3.Connection, prefix: str) -> bool:
    row = con.execute("SELECT 1 FROM sources WHERE name LIKE ?", (prefix + "%",)).fetchone()
    return row is not None


def load_user_rsids(con: sqlite3.Connection, rsids) -> None:
    """Put the user's rsIDs in a TEMP table (in memory, discarded on close) for joins."""
    con.execute("DROP TABLE IF EXISTS temp.user_rsids")
    con.execute("CREATE TEMP TABLE user_rsids (rsid TEXT PRIMARY KEY)")
    con.executemany("INSERT OR IGNORE INTO temp.user_rsids VALUES (?)", ((r,) for r in rsids))
