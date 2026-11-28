"""Mode of inheritance for diseases, from the Human Phenotype Ontology (HPO) annotations.

phenotype.hpoa lists, for OMIM / Orphanet diseases, HPO "inheritance" terms (aspect I).
genes_to_disease.txt links genes to those diseases, used when a ClinVar record has no
disease identifier. HPO data is free to use with attribution (https://hpo.jax.org/license).
"""

from __future__ import annotations

import csv
import sqlite3
from pathlib import Path

from .. import store
from . import download, open_text

BASE = "https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download/"
HPOA_URL = BASE + "phenotype.hpoa"
G2D_URL = BASE + "genes_to_disease.txt"
LICENSE = "Human Phenotype Ontology annotations; free with attribution (https://hpo.jax.org/license)"

MODES = {
    "HP:0000007": "recessive",
    "HP:0000006": "dominant",
    "HP:0001419": "x_recessive",
    "HP:0001417": "x_linked",
    "HP:0001423": "x_dominant",
    "HP:0001427": "mitochondrial",
    "HP:0001450": "y_linked",
}
INCOMPLETE_PENETRANCE = "HP:0003829"


def import_files(hpoa: Path, g2d: Path, con: sqlite3.Connection) -> int:
    modes: dict[str, set[str]] = {}
    incomplete: set[str] = set()
    with open_text(hpoa) as fh:
        lines = (line for line in fh if not line.startswith("#"))
        for r in csv.DictReader(lines, delimiter="\t"):
            if r.get("aspect") != "I":
                continue
            did, term = r["database_id"], r["hpo_id"]
            if term in MODES:
                modes.setdefault(did, set()).add(MODES[term])
            elif term == INCOMPLETE_PENETRANCE:
                incomplete.add(did)
    con.execute("DELETE FROM disease_inheritance")
    con.executemany("INSERT INTO disease_inheritance VALUES (?,?,?)",
                    ((d, ",".join(sorted(m)), int(d in incomplete)) for d, m in modes.items()))
    con.execute("DELETE FROM gene_disease")
    with open_text(g2d) as fh:
        rows = {(r["gene_symbol"], r["disease_id"]) for r in csv.DictReader(fh, delimiter="\t")
                if r.get("gene_symbol") and r.get("disease_id")}
    con.executemany("INSERT INTO gene_disease VALUES (?,?)", rows)
    store.record_source(con, "hpo_inheritance", len(modes), "phenotype.hpoa + genes_to_disease.txt", LICENSE)
    return len(modes)


def fetch(con: sqlite3.Connection) -> int:
    d = store.downloads_dir()
    download(HPOA_URL, d / "phenotype.hpoa", quiet=True)
    download(G2D_URL, d / "genes_to_disease.txt", quiet=True)
    return import_files(d / "phenotype.hpoa", d / "genes_to_disease.txt", con)
