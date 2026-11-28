"""Relative odds for curated traits, from odds ratios reported in the GWAS Catalog.

For a trait with ``risk: {gwas_trait, outcome}``, collect the odds ratios reported at its
SNP for that outcome, orient each to the allele the trait counts (a study reporting the other
allele contributes 1/OR; opposite-strand reports are recognised), and take the median.

Your odds relative to someone with no copies are approximated as OR ** copies. That is a
standard simplification: real effects aren't always multiplicative (homozygotes can be
higher), and odds ratios are not absolute risks.
"""

from __future__ import annotations

import sqlite3
import statistics

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def odds_ratio(con: sqlite3.Connection, rsid: str, allele: str, trait: str) -> tuple[float, int] | None:
    pat = f"%{trait.lower()}%"
    rows = con.execute(
        "SELECT risk_allele, effect, ci_text FROM gwas WHERE rsid=? AND "
        "(lower(mapped_trait) LIKE ? OR lower(trait) LIKE ?) AND effect > 0", (rsid, pat, pat)).fetchall()
    ors = []
    for risk_allele, effect, ci in rows:
        ci = (ci or "").lower()
        if any(w in ci for w in ("unit", "increase", "decrease", "%", "mmol", "mg")):
            continue  # a beta, not an odds ratio
        if effect > 50:
            continue  # implausible for a common variant; likely a reporting error
        same = risk_allele == allele or risk_allele == COMP.get(allele)
        ors.append(effect if same else 1 / effect)
    if not ors:
        return None
    return statistics.median(ors), len(ors)


def attach(traits, con: sqlite3.Connection) -> None:
    for r in traits:
        spec = r.trait.risk
        rule = r.trait.rule
        if not spec or r.status != "called" or rule.get("type") != "allele_count":
            continue
        found = odds_ratio(con, rule["rsid"], rule["allele"].upper(), spec["gwas_trait"])
        if not found:
            continue
        or_, n = found
        geno = r.proxies.get(rule["rsid"], {}).get("inferred") or r.genotypes.get(rule["rsid"], "")
        copies = min(2, geno.count(rule["allele"].upper()))
        r.risk = {
            "outcome": spec["outcome"], "odds_ratio_per_copy": round(or_, 2), "studies": n,
            "copies": copies, "relative_odds": round(or_ ** copies, 2),
            "by_copies": [1.0, round(or_, 2), round(or_ ** 2, 2)],
        }
