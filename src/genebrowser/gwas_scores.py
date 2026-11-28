"""Exploratory per-trait tendencies from GWAS Catalog associations.

For each trait, take the genome-wide significant associations at markers in your file,
keep one signal per locus (strongest p-value within 500 kb), and orient every signal so
the counted allele is the one that *raises* the trait (higher value / higher risk).

Studies report effects in incompatible units (odds ratios, betas in different scales), so
each locus counts equally: your number of trait-raising alleles is compared with what an
average person would carry given the allele frequencies the studies reported
(Hardy-Weinberg: mean 2p, variance 2p(1-p) per locus). The result is a z-score.

This is deliberately labelled exploratory. It ignores effect sizes, mixes studies and
ancestries, and only uses top hits. Proper polygenic scores (PGS Catalog) are better for
any trait that has one.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

CLUMP_BP = 500_000
MIN_LOCI = 5


@dataclass
class TraitScore:
    trait: str
    loci: int
    raising_alleles: int
    expected: float
    z: float
    percentile: float
    snps: list[dict] = field(default_factory=list)

    @property
    def band(self) -> str:
        if self.percentile >= 0.9:
            return "higher"
        if self.percentile >= 0.7:
            return "somewhat higher"
        if self.percentile <= 0.1:
            return "lower"
        if self.percentile <= 0.3:
            return "somewhat lower"
        return "typical"


def _direction(effect: float | None, ci: str) -> int:
    """+1 if the reported allele raises the trait, -1 if it lowers it, 0 if unknown."""
    ci = (ci or "").lower()
    if "decrease" in ci:
        return -1
    if "increase" in ci:
        return 1
    if effect is None or effect <= 0:
        return 0
    if effect > 1:
        return 1  # odds ratio > 1 (or an unlabelled positive beta: treated as raising)
    if effect < 1 and "unit" not in ci:
        return -1  # odds ratio < 1
    return 0


def score_group(group, genome) -> TraitScore | None:
    kept: list[dict] = []
    for h in sorted(group.hits, key=lambda h: h["p"]):
        p = h.get("freq")
        if p is None or not 0.01 <= p <= 0.99:
            continue
        sign = _direction(h.get("effect"), h.get("ci", ""))
        if not sign:
            continue
        call = genome.get(h["rsid"])
        if call is None or call.chrom not in {str(i) for i in range(1, 23)}:
            continue  # autosomes only: dosage on X/Y/MT depends on sex
        if any(k["chrom"] == call.chrom and abs(k["pos"] - call.pos) < CLUMP_BP for k in kept):
            continue
        copies = h["copies"] if sign > 0 else 2 - h["copies"]
        freq = p if sign > 0 else 1 - p
        kept.append({"rsid": h["rsid"], "chrom": call.chrom, "pos": call.pos, "gene": h.get("gene"),
                     "raising_allele_copies": copies, "freq": freq, "p": h["p"],
                     "reported_allele": h["risk_allele"], "direction": sign,
                     "genotype": h["genotype"]})
    if len(kept) < MIN_LOCI:
        return None
    s = sum(k["raising_allele_copies"] for k in kept)
    e = sum(2 * k["freq"] for k in kept)
    v = sum(2 * k["freq"] * (1 - k["freq"]) for k in kept)
    if v <= 0:
        return None
    z = (s - e) / math.sqrt(v)
    return TraitScore(group.trait, len(kept), s, round(e, 2), round(z, 3),
                      round(0.5 * (1 + math.erf(z / math.sqrt(2))), 4), kept)


def score_all(groups, genome) -> tuple[list[TraitScore], float]:
    """Score every trait, then deflate z-scores by a genomic-control style factor.

    Across hundreds of traits, z should look roughly standard normal. Residual linkage
    between loci and allele frequencies from other ancestries inflate it; the robust
    spread (median absolute deviation) across all traits estimates that inflation, and
    dividing it out keeps "higher" / "lower" labels from being overstated.
    """
    out = [s for g in groups or [] if (s := score_group(g, genome))]
    inflation = 1.0
    if len(out) >= 50:
        zs = sorted(s.z for s in out)
        med = zs[len(zs) // 2]
        mad = sorted(abs(z - med) for z in zs)[len(zs) // 2]
        inflation = max(1.0, 1.4826 * mad)
        for s in out:
            s.z = round(s.z / inflation, 3)
            s.percentile = round(0.5 * (1 + math.erf(s.z / math.sqrt(2))), 4)
    out.sort(key=lambda s: -s.loci)
    return out, round(inflation, 3)
