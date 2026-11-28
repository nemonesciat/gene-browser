"""NHGRI-EBI GWAS Catalog importer.

The GWAS Catalog is free to use (see https://www.ebi.ac.uk/gwas/docs/about). Download the
"All associations (with ontology annotations)" TSV. If the default URL moves, download it
manually from https://www.ebi.ac.uk/gwas/docs/file-downloads and run
``genebrowser db import gwas <file>``.
"""

from __future__ import annotations

import csv
import re
import sqlite3
from pathlib import Path

from .. import store
from . import download, open_text, to_float

URL = ("https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/"
       "gwas-catalog-associations_ontology-annotated-full.zip")
LICENSE = "EMBL-EBI terms of use; cite the GWAS Catalog. https://www.ebi.ac.uk/about/terms-of-use"

GENOME_WIDE = 5e-8
_RISK = re.compile(r"^(rs\d+)-([ACGT])$")


def import_file(path: Path, con: sqlite3.Connection, max_p: float = GENOME_WIDE) -> int:
    con.execute("DELETE FROM gwas")
    csv.field_size_limit(10_000_000)
    rows, n = [], 0
    with open_text(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            m = _RISK.match((r.get("STRONGEST SNP-RISK ALLELE") or "").strip())
            if not m:
                continue  # multi-SNP haplotypes, unknown ('?') alleles, etc.
            p = to_float(r.get("P-VALUE"))
            if p is None or p > max_p:
                continue
            rows.append((
                m.group(1), m.group(2), r.get("DISEASE/TRAIT", ""), r.get("MAPPED_TRAIT", ""),
                r.get("MAPPED_GENE", ""), p, to_float(r.get("OR or BETA")),
                r.get("95% CI (TEXT)", ""), to_float(r.get("RISK ALLELE FREQUENCY")),
                r.get("PUBMEDID", ""), r.get("STUDY", ""),
            ))
            if len(rows) >= 50_000:
                con.executemany("INSERT INTO gwas VALUES (?,?,?,?,?,?,?,?,?,?,?)", rows)
                n += len(rows)
                rows.clear()
    con.executemany("INSERT INTO gwas VALUES (?,?,?,?,?,?,?,?,?,?,?)", rows)
    n += len(rows)
    store.record_source(con, "gwas_catalog", n, path.name, LICENSE)
    return n


def fetch(con: sqlite3.Connection) -> int:
    dest = store.downloads_dir() / "gwas_catalog_associations.zip"
    download(URL, dest)
    return import_file(dest, con)
