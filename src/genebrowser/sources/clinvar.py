"""ClinVar importer (NCBI, public domain).

Preferred input is the GRCh37 VCF (``clinvar.vcf.gz``), because it carries population allele
frequencies (ExAC, 1000 Genomes, GO-ESP). Those let Gene Browser flag calls that are too rare
to be plausible on a genotyping chip. ``variant_summary.txt.gz`` is still accepted for manual
imports, without frequencies.

Only single-nucleotide records with an rsID and an assertion we report on are kept.
"""

from __future__ import annotations

import csv
import re
import sqlite3
from pathlib import Path

from .. import store
from . import download, open_text, to_float

URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz"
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

COLUMNS = ("rsid", "chrom", "pos", "ref", "alt", "gene", "name", "significance",
           "review_status", "stars", "phenotypes", "variation_id", "af", "af_source")
INSERT = f"INSERT INTO clinvar ({','.join(COLUMNS)}) VALUES ({','.join('?' * len(COLUMNS))})"


def _keep(sig: str) -> bool:
    s = sig.lower()
    if "conflicting" in s or "benign" in s:
        return False
    return s in KEEP or any(p.strip() in KEEP for p in re.split(r"[,;|]", s))


def _flush(con, rows) -> int:
    con.executemany(INSERT, rows)
    n = len(rows)
    rows.clear()
    return n


def _import_summary(fh, con) -> int:
    rows, n = [], 0
    for r in csv.DictReader(fh, delimiter="\t"):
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
        rows.append((f"rs{rs}", r.get("Chromosome"), int(r.get("PositionVCF") or r.get("Start") or 0),
                     ref, alt, r.get("GeneSymbol"), r.get("Name"), sig, review, STARS.get(review, 0),
                     r.get("PhenotypeList"), int(r.get("VariationID") or 0), None, None))
        if len(rows) >= 50_000:
            n += _flush(con, rows)
    return n + _flush(con, rows)


def _clean(v: str) -> str:
    return v.replace(",_", ", ").replace("_", " ")


def _import_vcf(fh, con) -> int:
    rows, n = [], 0
    for line in fh:
        if line.startswith("#"):
            continue
        chrom, pos, vid, ref, alt, _q, _f, info = line.rstrip("\n").split("\t")[:8]
        if len(ref) != 1 or len(alt) != 1 or alt == ".":
            continue
        f = dict(kv.split("=", 1) for kv in info.split(";") if "=" in kv)
        if "RS" not in f:
            continue
        sig = _clean(f.get("CLNSIG", ""))
        if not _keep(sig):
            continue
        review = _clean(f.get("CLNREVSTAT", ""))
        gene = "; ".join(g.split(":")[0] for g in f.get("GENEINFO", "").split("|") if g)
        phen = "|".join(_clean(p) for p in f.get("CLNDN", "").split("|"))
        af = src = None
        for key, label in (("AF_EXAC", "ExAC"), ("AF_TGP", "1000 Genomes"), ("AF_ESP", "GO-ESP")):
            v = to_float(f.get(key))
            if v is not None:
                af, src = v, label
                break
        hgvs = f.get("CLNHGVS", "").replace("%3D", "=")
        for rs in f["RS"].split("|"):
            rows.append((f"rs{rs}", chrom, int(pos), ref, alt, gene, hgvs, sig, review,
                         STARS.get(review, 0), phen, int(vid) if vid.isdigit() else 0, af, src))
        if len(rows) >= 50_000:
            n += _flush(con, rows)
    return n + _flush(con, rows)


def import_file(path: Path, con: sqlite3.Connection) -> int:
    con.execute("DELETE FROM clinvar")
    with open_text(path) as fh:
        first = fh.readline()
        if first.startswith("##fileformat=VCF"):
            n = _import_vcf(fh, con)
            kind = "VCF with population frequencies"
        else:
            import itertools
            n = _import_summary(itertools.chain([first], fh), con)
            kind = "variant summary (no frequencies)"
    store.record_source(con, "clinvar", n, f"{path.name} ({kind})", LICENSE)
    return n


def fetch(con: sqlite3.Connection) -> int:
    dest = store.downloads_dir() / "clinvar_GRCh37.vcf.gz"
    download(URL, dest)
    return import_file(dest, con)
