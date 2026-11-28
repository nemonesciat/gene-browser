"""ClinVar importer (NCBI, public domain).

Uses ``variant_summary.txt.gz``. Only GRCh37 single-nucleotide records that have an rsID
and an assertion we report on are kept, which shrinks the multi-GB file to a few MB.
"""

from __future__ import annotations

import csv
import sqlite3
from pathlib import Path

from .. import store
from . import download, open_text

URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
LICENSE = "Public domain (NCBI). https://www.ncbi.nlm.nih.gov/home/about/policies/"

KEEP = ("pathogenic", "likely pathogenic", "pathogenic/likely pathogenic",
        "risk factor", "drug response", "protective")

STARS = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, single submitter": 1,
    "criteria provided, conflicting classifications": 1,
    "criteria provided, conflicting interpretations": 1,
}


def _keep(sig: str) -> bool:
    s = sig.lower()
    if "conflicting" in s or "benign" in s:
        return False
    return any(part.strip() in KEEP for part in s.replace(";", ",").split(",")) or s in KEEP


def import_file(path: Path, con: sqlite3.Connection) -> int:
    con.execute("DELETE FROM clinvar")
    rows = []
    n = 0
    with open_text(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            if r.get("Assembly") != "GRCh37":
                continue
            rs = r.get("RS# (dbSNP)", "-1")
            if not rs or rs == "-1":
                continue
            ref, alt = r.get("ReferenceAlleleVCF", ""), r.get("AlternateAlleleVCF", "")
            if len(ref) != 1 or len(alt) != 1 or ref == "-" or alt == "-":
                continue
            sig = r.get("ClinicalSignificance", "")
            if not _keep(sig):
                continue
            review = r.get("ReviewStatus", "")
            rows.append((
                f"rs{rs}", r.get("Chromosome"), int(r.get("PositionVCF") or r.get("Start") or 0),
                ref, alt, r.get("GeneSymbol"), r.get("Name"), sig, review,
                STARS.get(review, 0), r.get("PhenotypeList"), int(r.get("VariationID") or 0),
            ))
            if len(rows) >= 50_000:
                con.executemany("INSERT INTO clinvar VALUES (?,?,?,?,?,?,?,?,?,?,?,?)", rows)
                n += len(rows)
                rows.clear()
    con.executemany("INSERT INTO clinvar VALUES (?,?,?,?,?,?,?,?,?,?,?,?)", rows)
    n += len(rows)
    store.record_source(con, "clinvar", n, str(path.name), LICENSE)
    return n


def fetch(con: sqlite3.Connection) -> int:
    dest = store.downloads_dir() / "clinvar_variant_summary.txt.gz"
    download(URL, dest)
    return import_file(dest, con)
