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
EFO_URL = ("https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/"
           "gwas-efo-trait-mappings.tsv")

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


def import_categories(path: Path, con: sqlite3.Connection) -> int:
    """GWAS Catalog trait -> parent category ('Cardiovascular disease', 'Body measurement' ...)."""
    con.execute("DELETE FROM efo_map")
    rows = {}
    with open_text(path) as fh:
        for r in csv.DictReader(fh, delimiter="	"):
            term, parent = (r.get("EFO term") or "").strip().lower(), (r.get("Parent term") or "").strip()
            if term and parent:
                rows.setdefault(term, parent)
    con.executemany("INSERT INTO efo_map VALUES (?,?)", rows.items())
    store.record_source(con, "gwas_categories", len(rows), path.name, LICENSE)
    return len(rows)


ANCESTRY_URL = ("https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/"
                "gwas-catalog-ancestry.tsv")
# GWAS Catalog country spellings -> Natural Earth names used by the map
COUNTRY_ALIASES = {
    "U.S.": "United States of America", "USA": "United States of America", "United States": "United States of America",
    "U.K.": "United Kingdom", "UK": "United Kingdom", "Republic of Korea": "South Korea", "Korea, South": "South Korea",
    "Korea": "South Korea", "Czech Republic": "Czechia", "Viet Nam": "Vietnam", "Russian Federation": "Russia",
    "Iran, Islamic Republic of": "Iran", "Taiwan, Province of China": "Taiwan", "Republic of China (Taiwan)": "Taiwan",
    "The Netherlands": "Netherlands", "Democratic Republic of the Congo": "Dem. Rep. Congo",
    "Congo, The Democratic Republic of the": "Dem. Rep. Congo", "Tanzania, United Republic of": "Tanzania",
    "United Republic of Tanzania": "Tanzania", "Bosnia and Herzegovina": "Bosnia and Herz.",
    "Dominican Republic": "Dominican Rep.", "Central African Republic": "Central African Rep.",
    "Côte d'Ivoire": "Côte d'Ivoire", "Cote d'Ivoire": "Côte d'Ivoire", "South Sudan": "S. Sudan",
    "Solomon Islands": "Solomon Is.", "Equatorial Guinea": "Eq. Guinea", "Lao People's Democratic Republic": "Laos",
    "Syrian Arab Republic": "Syria", "Moldova, Republic of": "Moldova", "Brunei Darussalam": "Brunei",
    "Republic of Ireland": "Ireland", "Iran (Islamic Republic of)": "Iran",
    "The former Yugoslav Republic of Macedonia": "North Macedonia", "Democratic People's Republic of Korea": "North Korea",
    "Occupied Palestinian Territory": "Palestine", "Hong Kong SAR": "China",
}


def import_study_ancestry(path: Path, con: sqlite3.Connection) -> int:
    """Participants per publication x broad ancestry x recruitment country.

    The same cohort appears under many study accessions (one per trait), so counts are taken
    once per publication (largest sample per ancestry/country), then summed.
    """
    best: dict[tuple[str, str, str], float] = {}
    with open_text(path) as fh:
        for r in csv.DictReader(fh, delimiter="	"):
            try:
                n = float(r.get("NUMBER OF INDIVDUALS") or r.get("NUMBER OF INDIVIDUALS") or 0)
            except ValueError:
                continue
            if n <= 0:
                continue
            ancs = [a.strip() for a in (r.get("BROAD ANCESTRAL CATEGORY") or "NR").split(",") if a.strip()] or ["NR"]
            ctys = [c.strip() for c in (r.get("COUNTRY OF RECRUITMENT") or "NR").split(",") if c.strip()] or ["NR"]
            share = n / (len(ancs) * len(ctys))
            for a in ancs:
                for c in ctys:
                    key = (r.get("PUBMEDID", ""), a, COUNTRY_ALIASES.get(c, c))
                    best[key] = max(best.get(key, 0), share)
    con.execute("DELETE FROM study_ancestry")
    con.executemany("INSERT INTO study_ancestry VALUES (?,?,?,?)", ((k[0], k[1], k[2], v) for k, v in best.items()))
    store.record_source(con, "gwas_study_ancestry", len(best), path.name, LICENSE)
    return len(best)


def fetch_study_ancestry(con: sqlite3.Connection) -> int:
    dest = store.downloads_dir() / "gwas_catalog_ancestry.tsv"
    download(ANCESTRY_URL, dest)
    return import_study_ancestry(dest, con)


def fetch_categories(con: sqlite3.Connection) -> int:
    dest = store.downloads_dir() / "gwas_efo_trait_mappings.tsv"
    download(EFO_URL, dest)
    return import_categories(dest, con)


def fetch(con: sqlite3.Connection) -> int:
    dest = store.downloads_dir() / "gwas_catalog_associations.zip"
    download(URL, dest)
    n = import_file(dest, con)
    fetch_categories(con)
    fetch_study_ancestry(con)
    return n
