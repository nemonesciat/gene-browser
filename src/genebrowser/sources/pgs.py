"""PGS Catalog importer (polygenic scores).

Scores are downloaded one at a time by PGS ID (browse https://www.pgscatalog.org/).
We prefer the GRCh37-harmonized scoring file so variants without rsIDs can still be
matched by position.
"""

from __future__ import annotations

import csv
import re
import sqlite3
import urllib.error
from pathlib import Path

from .. import store
from ..genome import normalize_chrom
from . import download, open_text, to_float

BASE = "https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/{id}/ScoringFiles/"
HARMONIZED = BASE + "Harmonized/{id}_hmPOS_GRCh37.txt.gz"
ORIGINAL = BASE + "{id}.txt.gz"
LICENSE = "PGS Catalog: see each score's publication; catalog terms https://www.pgscatalog.org/about/"

_ID = re.compile(r"^PGS\d{6}$")


def import_file(path: Path, con: sqlite3.Connection) -> str:
    meta: dict[str, str] = {}
    rows = []
    with open_text(path) as fh:
        header = None
        for line in fh:
            if line.startswith("#"):
                if "=" in line:
                    k, v = line[1:].strip().split("=", 1)
                    meta[k.strip()] = v.strip()
                continue
            header = line.rstrip("\r\n").split("\t")
            break
        if header is None:
            raise ValueError(f"{path.name}: no column header found")
        pgs_id = meta.get("pgs_id") or path.name.split("_")[0].split(".")[0]
        for r in csv.DictReader(fh, fieldnames=header, delimiter="\t"):
            ea = (r.get("effect_allele") or "").upper()
            w = to_float(r.get("effect_weight"))
            if not ea or w is None:
                continue
            rsid = r.get("hm_rsID") or r.get("rsID") or ""
            chrom = r.get("hm_chr") or r.get("chr_name") or ""
            pos = r.get("hm_pos") or r.get("chr_position") or "0"
            other = (r.get("other_allele") or r.get("hm_inferOtherAllele") or "").upper()
            try:
                pos_i = int(float(pos))
            except ValueError:
                pos_i = 0
            rows.append((pgs_id, rsid if rsid.startswith("rs") else "",
                         normalize_chrom(chrom) if chrom else "", pos_i, ea, other, w,
                         to_float(r.get("allelefrequency_effect"))))

    con.execute("DELETE FROM pgs_weights WHERE pgs_id = ?", (pgs_id,))
    con.executemany("INSERT INTO pgs_weights VALUES (?,?,?,?,?,?,?,?)", rows)
    con.execute(
        "INSERT OR REPLACE INTO pgs_scores VALUES (?,?,?,?,?,?,?)",
        (pgs_id, meta.get("pgs_name", ""), meta.get("trait_reported", ""),
         meta.get("weight_type", ""), meta.get("HmPOS_build") or meta.get("genome_build", ""),
         len(rows), meta.get("citation", "")),
    )
    store.record_source(con, f"pgs:{pgs_id}", len(rows), path.name, LICENSE)
    return pgs_id


def fetch(pgs_id: str, con: sqlite3.Connection) -> str:
    pgs_id = pgs_id.upper()
    if not _ID.match(pgs_id):
        raise ValueError(f"{pgs_id!r} is not a PGS Catalog ID (expected e.g. PGS000001)")
    dest = store.downloads_dir() / f"{pgs_id}_GRCh37.txt.gz"
    try:
        download(HARMONIZED.format(id=pgs_id), dest)
    except urllib.error.HTTPError:
        dest = store.downloads_dir() / f"{pgs_id}.txt.gz"
        download(ORIGINAL.format(id=pgs_id), dest)
    return import_file(dest, con)
