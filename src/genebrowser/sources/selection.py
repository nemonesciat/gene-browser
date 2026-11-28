"""Recent natural selection: Singleton Density Scores (Field et al. 2016, Science 354:760).

SDS measures allele-frequency change over roughly the last 2,000-3,000 years in the ancestors
of today's British population (UK10K genomes). Positive SDS = the derived allele rose in
frequency. Data: Dryad doi:10.5061/dryad.kd58f (CC0). Dryad blocks automated downloads, so
the file is downloaded by hand and imported with ``genebrowser db import selection <file>``.

Only SNPs with |SDS| >= MIN_ABS are kept (the genome-wide tail), which keeps the table small.
"""

from __future__ import annotations

import gzip
import sqlite3
from pathlib import Path

URL = "https://doi.org/10.5061/dryad.kd58f"
LICENSE = "CC0 (Field et al. 2016, Dryad doi:10.5061/dryad.kd58f)"
MIN_ABS = 3.0
CLUMP_BP = 1_000_000

SCHEMA = """CREATE TABLE IF NOT EXISTS selection_sds (
    rsid TEXT, chrom TEXT, pos INTEGER, ancestral TEXT, derived TEXT, daf REAL, sds REAL);
CREATE INDEX IF NOT EXISTS selection_sds_rsid ON selection_sds(rsid);"""

_ALIASES = {
    "rsid": ("id", "rsid", "snp", "rs"),
    "chrom": ("chr", "chrom", "chromosome"),
    "pos": ("pos", "bp", "position"),
    "ancestral": ("aa", "ancestral", "anc"),
    "derived": ("da", "derived", "der"),
    "daf": ("daf",),
    "sds": ("sds", "tsds"),
}


def _open(path: Path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def _field(parts: list[str], col: dict[str, int], key: str, conv=str):
    try:
        return conv(parts[col[key]]) if key in col else None
    except (ValueError, IndexError):
        return None


def import_file(path: Path, con: sqlite3.Connection) -> int:
    con.executescript(SCHEMA)
    con.execute("DELETE FROM selection_sds")
    n = 0
    with _open(path) as fh:
        header = fh.readline().strip().split()
        low = [h.lower() for h in header]
        col = {}
        for key, names in _ALIASES.items():
            for nm in names:
                if nm in low:
                    col[key] = low.index(nm)
                    break
        missing = {"rsid", "sds"} - set(col)
        if missing:
            raise ValueError(f"Not an SDS file: missing columns {sorted(missing)} (header: {header[:10]})")
        batch = []
        for line in fh:
            p = line.split()
            try:
                sds = float(p[col["sds"]])
            except (ValueError, IndexError):
                continue
            if abs(sds) < MIN_ABS or not p[col["rsid"]].startswith("rs"):
                continue

            batch.append((p[col["rsid"]], _field(p, col, "chrom"), _field(p, col, "pos", int), _field(p, col, "ancestral"),
                          _field(p, col, "derived"), _field(p, col, "daf", float), sds))
            if len(batch) >= 5000:
                con.executemany("INSERT INTO selection_sds VALUES (?,?,?,?,?,?,?)", batch)
                n += len(batch)
                batch = []
        con.executemany("INSERT INTO selection_sds VALUES (?,?,?,?,?,?,?)", batch)
        n += len(batch)
    con.commit()
    from .. import store
    store.record_source(con, "selection_sds", n, path.name, LICENSE)
    return n


def installed(con: sqlite3.Connection) -> bool:
    return con.execute("SELECT name FROM sqlite_master WHERE name='selection_sds'").fetchone() is not None and \
        con.execute("SELECT 1 FROM selection_sds LIMIT 1").fetchone() is not None


def signals(con: sqlite3.Connection, genome, limit: int = 40) -> list[dict]:
    """Strongest clumped SDS signals at SNPs the user has, with their copies of the rising allele."""
    rows = con.execute("SELECT rsid, chrom, pos, ancestral, derived, daf, sds FROM selection_sds "
                       "ORDER BY ABS(sds) DESC").fetchall()
    picked: list[dict] = []
    taken: dict[str, list[int]] = {}
    for rs, chrom, pos, aa, da, daf, sds in rows:
        c = genome.get(rs)
        if c is None or not c.is_snv or len(c.alleles) != 2 or not aa or not da:
            continue
        if not set(c.alleles) <= {aa, da}:
            continue
        ch = str(chrom or c.chrom)
        p = pos or c.pos
        if any(abs(p - q) < CLUMP_BP for q in taken.get(ch, [])):
            continue
        taken.setdefault(ch, []).append(p)
        rising = da if sds > 0 else aa
        picked.append({"rsid": rs, "chrom": ch, "pos": p, "rising": rising, "falling": aa if sds > 0 else da,
                       "sds": round(sds, 2), "rising_freq": round(daf if sds > 0 else 1 - daf, 3) if daf is not None else None,
                       "copies": c.alleles.count(rising)})
        if len(picked) >= limit:
            break
    if picked:
        q = ",".join("?" * len(picked))
        traits: dict[str, list[str]] = {}
        genes: dict[str, str] = {}
        for rs, tr, gene in con.execute(f"SELECT rsid, trait, gene FROM gwas WHERE rsid IN ({q})", [s["rsid"] for s in picked]):
            if tr not in traits.setdefault(rs, []):
                traits[rs].append(tr)
            if gene and rs not in genes:
                genes[rs] = gene
        for s in picked:
            s["traits"] = traits.get(s["rsid"], [])[:5]
            s["gene"] = genes.get(s["rsid"])
    return picked
