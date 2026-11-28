"""Cross-reference a genome against curated traits and any imported public databases."""

from __future__ import annotations

import math
import sqlite3
from collections import defaultdict
from dataclasses import dataclass, field

from . import __version__, carrier, gwas_scores, qc, risk, store
from .curated import TraitResult, evaluate_all, load_traits
from .evidence import CATEGORY_ORDER
from .genome import Genome


@dataclass
class ClinVarHit:
    rsid: str
    gene: str
    name: str
    significance: str
    stars: int
    review_status: str
    phenotypes: list[str]
    genotype: str
    copies: int
    variation_id: int
    alt: str = ""
    qc: dict | None = None  # false-positive assessment, see qc.py


@dataclass
class GwasTraitGroup:
    trait: str
    hits: list[dict] = field(default_factory=list)  # one per SNP association
    tested: int = 0  # associations where the user's genotype could be read
    risk_alleles: int = 0  # total risk allele copies carried


@dataclass
class PgsResult:
    pgs_id: str
    name: str
    trait: str
    total_variants: int
    matched: int
    raw_score: float
    z: float | None
    percentile: float | None
    citation: str

    @property
    def coverage(self) -> float:
        return self.matched / self.total_variants if self.total_variants else 0.0


@dataclass
class Analysis:
    version: str
    stats: dict
    traits: list[TraitResult]
    hidden_sensitive: int
    clinvar: list[ClinVarHit] | None
    gwas: list[GwasTraitGroup] | None
    pgs: list[PgsResult] | None
    sources: list[dict]
    trait_scores: list | None = None  # gwas_scores.TraitScore, exploratory
    score_inflation: float = 1.0
    carriers: list[dict] | None = None  # carrier.CarrierFinding dicts

    def traits_by_category(self) -> list[tuple[str, list[TraitResult]]]:
        groups: dict[str, list[TraitResult]] = defaultdict(list)
        for r in self.traits:
            groups[r.trait.category].append(r)
        tier_rank = {"A": 0, "B": 1, "C": 2, "D": 3}
        return [(c, sorted(groups[c], key=lambda r: tier_rank[r.trait.evidence]))
                for c in CATEGORY_ORDER if c in groups]


# ---- ClinVar -------------------------------------------------------------------

def _hemizygous(chrom: str, male: bool) -> bool:
    return chrom == "MT" or (male and chrom in ("X", "Y"))


def match_clinvar(genome: Genome, con: sqlite3.Connection, min_stars: int = 1,
                  platform: str = "array", male: bool = False) -> list[ClinVarHit]:
    hits: dict[tuple[str, str], ClinVarHit] = {}
    q = ("SELECT c.* FROM clinvar c JOIN temp.user_rsids u ON u.rsid = c.rsid "
         "WHERE c.stars >= ?")
    for row in con.execute(q, (min_stars,)):
        call = genome.get(row["rsid"])
        copies = genome.dosage(call, row["alt"], row["ref"], allow_flip=False)
        if not copies:
            continue
        key = (row["rsid"], row["alt"])
        phen = [p for p in (row["phenotypes"] or "").split("|") if p and p != "not provided"]
        prev = hits.get(key)
        if prev and prev.stars >= row["stars"]:
            continue
        hits[key] = ClinVarHit(
            rsid=row["rsid"], gene=row["gene"] or "", name=row["name"] or "",
            significance=row["significance"], stars=row["stars"],
            review_status=row["review_status"], phenotypes=phen,
            genotype=call.alleles, copies=copies, variation_id=row["variation_id"],
            alt=row["alt"],
            qc=qc.assess(copies, row["af"], row["af_source"],
                         hemizygous=_hemizygous(call.chrom, male), platform=platform).to_dict(),
        )
    order = {"pathogenic": 0, "likely pathogenic": 1}
    qc_rank = {qc.OK: 0, qc.POSSIBLE: 1, qc.PROBABLE: 2}
    return sorted(hits.values(),
                  key=lambda h: (qc_rank[h.qc["level"]],
                                 order.get(h.significance.lower().split("/")[0], 2), -h.stars, h.gene))


# ---- GWAS Catalog ----------------------------------------------------------------

def match_gwas(genome: Genome, con: sqlite3.Connection) -> list[GwasTraitGroup]:
    groups: dict[str, GwasTraitGroup] = {}
    q = "SELECT g.* FROM gwas g JOIN temp.user_rsids u ON u.rsid = g.rsid"
    for row in con.execute(q):
        call = genome.get(row["rsid"])
        copies = genome.dosage(call, row["risk_allele"], None, allow_flip=True)
        if copies is None:
            continue
        trait = row["mapped_trait"] or row["trait"]
        g = groups.setdefault(trait, GwasTraitGroup(trait=trait))
        g.tested += 1
        g.risk_alleles += copies
        g.hits.append({
            "rsid": row["rsid"], "risk_allele": row["risk_allele"], "copies": copies,
            "genotype": call.alleles, "gene": row["gene"], "p": row["p_value"],
            "effect": row["effect"], "ci": row["ci_text"], "freq": row["risk_freq"],
            "pubmed": row["pubmed"], "reported_trait": row["trait"],
        })
    for g in groups.values():
        g.hits.sort(key=lambda h: h["p"])
    return sorted(groups.values(), key=lambda g: (-g.tested, g.trait))


# ---- Polygenic scores --------------------------------------------------------------

def _norm_cdf(z: float) -> float:
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))


def score_pgs(genome: Genome, con: sqlite3.Connection) -> list[PgsResult]:
    out = []
    for meta in con.execute("SELECT * FROM pgs_scores ORDER BY pgs_id").fetchall():
        score = mean = var = 0.0
        matched = with_freq = 0
        for w in con.execute("SELECT * FROM pgs_weights WHERE pgs_id = ?", (meta["pgs_id"],)):
            call = genome.lookup(w["rsid"], w["chrom"], w["pos"])
            d = genome.dosage(call, w["effect_allele"], w["other_allele"] or None, allow_flip=True)
            if d is None:
                continue
            matched += 1
            score += d * w["weight"]
            p = w["effect_freq"]
            if p is not None and 0 < p < 1:
                with_freq += 1
                mean += 2 * p * w["weight"]
                var += 2 * p * (1 - p) * w["weight"] ** 2
        z = pct = None
        # Only estimate a percentile if allele frequencies cover most matched variants.
        if matched and with_freq / matched > 0.9 and var > 0:
            z = (score - mean) / math.sqrt(var)
            pct = _norm_cdf(z)
        out.append(PgsResult(meta["pgs_id"], meta["name"], meta["trait"], meta["variants"],
                             matched, score, z, pct, meta["citation"]))
    return out


# ---- Orchestration -------------------------------------------------------------------

def _trait_qc(traits: list[TraitResult], genome: Genome, con: sqlite3.Connection,
               platform: str, male: bool) -> None:
    for r in traits:
        rule = r.trait.rule
        if r.status != "called" or rule.get("type") != "allele_count":
            continue
        rs, allele = rule["rsid"], rule["allele"].upper()
        geno = r.proxies.get(rs, {}).get("inferred") or r.genotypes.get(rs, "")
        copies = geno.count(allele)
        if not copies:
            continue
        row = con.execute("SELECT af, af_source, chrom FROM clinvar WHERE rsid=? AND alt=? "
                          "AND af IS NOT NULL LIMIT 1", (rs, allele)).fetchone()
        if row:
            r.qc = qc.assess(copies, row["af"], row["af_source"],
                             hemizygous=_hemizygous(row["chrom"], male), platform=platform).to_dict()


def run(genome: Genome, include_sensitive: bool = False, use_db: bool = True,
        min_clinvar_stars: int = 1, extra_trait_dirs=None) -> Analysis:
    traits, hidden = evaluate_all(load_traits(extra_trait_dirs), genome, include_sensitive)
    clinvar = gwas = pgs = trait_scores = carriers = None
    inflation = 1.0
    srcs: list[dict] = []
    stats = genome.stats()
    platform = qc.platform_for(genome.source_format)
    male = stats["inferred_chromosomal_sex"].startswith("XY")
    if use_db and store.db_path().exists():
        con = store.connect()
        try:
            srcs = store.sources(con)
            store.load_user_rsids(con, genome.calls.keys())
            if store.has_source(con, "clinvar"):
                clinvar = match_clinvar(genome, con, min_clinvar_stars, platform, male)
                _trait_qc(traits, genome, con, platform, male)
                if store.has_source(con, "hpo"):
                    carriers = [f.to_dict() for f in carrier.classify(clinvar, con, male)]
            if store.has_source(con, "gwas"):
                gwas = match_gwas(genome, con)
                trait_scores, inflation = gwas_scores.score_all(gwas, genome)
                risk.attach(traits, con)
            if store.has_source(con, "pgs:"):
                pgs = score_pgs(genome, con)
        finally:
            con.close()
    return Analysis(__version__, stats, traits, hidden, clinvar, gwas, pgs, srcs,
                    trait_scores, inflation, carriers)
