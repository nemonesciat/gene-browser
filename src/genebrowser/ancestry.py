"""Genetic ancestry estimate against 1000 Genomes reference populations.

Method: supervised maximum-likelihood admixture (the model behind ADMIXTURE's supervised
mode and FRAPPE). Reference allele frequencies are fixed; only your mixture proportions q
are estimated by EM:

    P(genotype g at SNP j) = Binomial(g | 2, p_j),   p_j = sum_k q_k f_kj

Two levels:
  * continental: African, European, East Asian, South Asian, Indigenous American
  * closest reference populations: all 21 unadmixed 1000 Genomes populations (+ the
    Indigenous American component)

Uncertainty comes from bootstrapping markers.

Important limits, shown in the UI:
  * Genetic ancestry is statistical similarity to reference samples. It is not race,
    ethnicity, nationality or community membership.
  * 1000 Genomes has no Middle Eastern, North African, Jewish, Central Asian, Oceanian or
    unadmixed Indigenous American samples. People with those ancestries are described as
    mixtures of the nearest available references.
  * The Indigenous American component is approximated by removing typical European and
    African admixture from the Peruvian (PEL) sample.
"""

from __future__ import annotations

import json
import math
import random
from functools import lru_cache
from importlib import resources

from .genome import Genome

POP_INFO = {
    # code: (name, region group, lat, lon, note)
    "YRI": ("Yoruba in Ibadan, Nigeria", "AFR", 7.4, 3.9, ""),
    "LWK": ("Luhya in Webuye, Kenya", "AFR", 0.6, 34.8, ""),
    "GWD": ("Gambian in Western Division", "AFR", 13.4, -16.6, ""),
    "MSL": ("Mende in Sierra Leone", "AFR", 8.5, -11.8, ""),
    "ESN": ("Esan in Nigeria", "AFR", 6.7, 6.2, ""),
    "ASW": ("African Ancestry in SW USA", "ADM", 32.8, -96.8, "admixed"),
    "ACB": ("African Caribbean in Barbados", "ADM", 13.1, -59.6, "admixed"),
    "CEU": ("Northern & Western European ancestry (Utah)", "EUR", 50.5, 4.5, "sampled in Utah; placed in NW Europe"),
    "TSI": ("Toscani in Italy", "EUR", 43.4, 11.0, ""),
    "FIN": ("Finnish in Finland", "EUR", 61.5, 25.0, ""),
    "GBR": ("British in England and Scotland", "EUR", 53.5, -2.0, ""),
    "IBS": ("Iberian in Spain", "EUR", 40.4, -3.7, ""),
    "CHB": ("Han Chinese in Beijing", "EAS", 39.9, 116.4, ""),
    "JPT": ("Japanese in Tokyo", "EAS", 35.7, 139.7, ""),
    "CHS": ("Southern Han Chinese", "EAS", 23.1, 113.3, ""),
    "CDX": ("Chinese Dai in Xishuangbanna", "EAS", 22.0, 100.8, ""),
    "KHV": ("Kinh in Ho Chi Minh City, Vietnam", "EAS", 10.8, 106.7, ""),
    "MXL": ("Mexican Ancestry in Los Angeles", "ADM", 23.6, -102.5, "admixed; placed in Mexico"),
    "PUR": ("Puerto Rican in Puerto Rico", "ADM", 18.2, -66.5, "admixed"),
    "CLM": ("Colombian in Medellín", "ADM", 6.2, -75.6, "admixed"),
    "PEL": ("Peruvian in Lima", "ADM", -12.0, -77.0, "admixed; mostly Indigenous American"),
    "GIH": ("Gujarati Indian (Houston)", "SAS", 22.3, 71.2, "sampled in Houston; placed in Gujarat"),
    "PJL": ("Punjabi in Lahore, Pakistan", "SAS", 31.5, 74.3, ""),
    "BEB": ("Bengali in Bangladesh", "SAS", 23.7, 90.4, ""),
    "STU": ("Sri Lankan Tamil (UK)", "SAS", 7.9, 80.7, "sampled in the UK; placed in Sri Lanka"),
    "ITU": ("Indian Telugu (UK)", "SAS", 16.5, 80.6, "sampled in the UK; placed in Andhra Pradesh"),
}
GROUP_NAMES = {"AFR": "Sub-Saharan African", "EUR": "European", "EAS": "East Asian",
               "SAS": "South Asian", "NAT": "Indigenous American"}
GROUP_ORDER = ["AFR", "EUR", "EAS", "SAS", "NAT"]
# Typical admixture of the 1000 Genomes Peruvian sample (approximate), used to back out an
# Indigenous American reference frequency.
PEL_MIX = {"NAT": 0.77, "EUR": 0.20, "AFR": 0.03}
EPS = 0.001


@lru_cache(maxsize=1)
def panel() -> dict | None:
    f = resources.files("genebrowser") / "data" / "ancestry_panel.json"
    if not f.is_file():
        return None
    return json.loads(f.read_text(encoding="utf-8"))


def _clip(x: float) -> float:
    return min(1 - EPS, max(EPS, x))


@lru_cache(maxsize=1)
def references() -> dict | None:
    """Reference frequency vectors: continental groups and individual populations."""
    p = panel()
    if not p:
        return None
    pops = p["pops"]
    idx = {k: i for i, k in enumerate(pops)}
    groups = {g: [k for k in pops if POP_INFO[k][1] == g] for g in ("AFR", "EUR", "EAS", "SAS")}
    snps = []
    for rs, chrom, pos, ref, alt, freqs in p["snps"]:
        g = {k: sum(freqs[idx[x]] for x in members) / len(members) for k, members in groups.items()}
        nat = (freqs[idx["PEL"]] - PEL_MIX["EUR"] * g["EUR"] - PEL_MIX["AFR"] * g["AFR"]) / PEL_MIX["NAT"]
        g["NAT"] = nat
        pop = {k: freqs[idx[k]] for k in pops if POP_INFO[k][1] != "ADM"}
        pop["NAT"] = nat
        snps.append({"rsid": rs, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
                     "group": {k: _clip(v) for k, v in g.items()},
                     "pop": {k: _clip(v) for k, v in pop.items()}})
    return {"snps": snps, "built": p["_meta"].get("built"), "n": len(snps)}


def _observations(genome: Genome) -> list[tuple[int, dict, dict]]:
    refs = references()
    out = []
    for s in refs["snps"]:
        c = genome.get(s["rsid"])
        if c is None or not c.is_snv or len(c.alleles) != 2:
            continue
        if not set(c.alleles) <= {s["ref"], s["alt"]}:
            continue  # allele mismatch: skip rather than guess strand
        out.append((c.alleles.count(s["alt"]), s["group"], s["pop"]))
    return out


def _em(obs: list[tuple[int, dict]], comps: list[str], iters: int = 300, tol: float = 1e-7,
        init: dict | None = None) -> dict:
    k = len(comps)
    if init:
        # warm start (bootstraps): never exactly 0, or EM can't move a component back up
        q = [max(init[c], 1e-3) for c in comps]
        q = [x / sum(q) for x in q]
    else:
        q = [1.0 / k] * k
    for _ in range(iters):
        acc = [0.0] * k
        for g, f in obs:
            fk = [f[c] for c in comps]
            p = sum(qi * fi for qi, fi in zip(q, fk))
            p = min(1 - 1e-9, max(1e-9, p))
            for i in range(k):
                acc[i] += g * q[i] * fk[i] / p + (2 - g) * q[i] * (1 - fk[i]) / (1 - p)
        new = [a / (2 * len(obs)) for a in acc]
        if max(abs(a - b) for a, b in zip(new, q)) < tol:
            q = new
            break
        q = new
    return dict(zip(comps, q))


def _loglik(obs, q: dict) -> float:
    ll = 0.0
    for g, f in obs:
        p = min(1 - 1e-9, max(1e-9, sum(q[c] * f[c] for c in q)))
        ll += math.log(math.comb(2, g)) + g * math.log(p) + (2 - g) * math.log(1 - p)
    return ll


def estimate(genome: Genome, bootstraps: int = 12) -> dict | None:
    refs = references()
    if refs is None:
        return None
    obs = _observations(genome)
    if len(obs) < 200:
        return {"status": "too_few_markers", "markers": len(obs), "panel": refs["n"]}
    cont = [(g, grp) for g, grp, _pop in obs]
    q = _em(cont, GROUP_ORDER)

    rng = random.Random(7)
    boots = {c: [] for c in GROUP_ORDER}
    for _ in range(bootstraps):
        sample = [cont[rng.randrange(len(cont))] for _ in range(len(cont))]
        qb = _em(sample, GROUP_ORDER, iters=200, tol=1e-6, init=q)
        for c in GROUP_ORDER:
            boots[c].append(qb[c])

    def ci(vals):
        v = sorted(vals)
        return [round(v[int(0.05 * (len(v) - 1))], 3), round(v[int(0.95 * (len(v) - 1))], 3)]

    pop_comps = list(refs["snps"][0]["pop"])  # 21 unadmixed populations + NAT
    fine = _em([(g, pop) for g, _grp, pop in obs], pop_comps, iters=200, tol=1e-6)
    fine_sorted = sorted(fine.items(), key=lambda kv: -kv[1])
    # How well does each single population explain you on its own? (log-likelihood per marker)
    single = {k: _loglik([(g, pop) for g, _grp, pop in obs], {k: 1.0}) / len(obs) for k in pop_comps}
    best_single = max(single.values())
    return {
        "status": "ok",
        "markers": len(obs),
        "panel": refs["n"],
        "panel_built": refs["built"],
        "continental": [{"code": c, "name": GROUP_NAMES[c], "share": round(q[c], 4), "ci90": ci(boots[c])}
                        for c in GROUP_ORDER],
        "populations": [
            {"code": k, "share": round(v, 4),
             "name": GROUP_NAMES["NAT"] + " (approx.)" if k == "NAT" else POP_INFO[k][0],
             "group": "NAT" if k == "NAT" else POP_INFO[k][1],
             "similarity": round(math.exp(single[k] - best_single), 4)}
            for k, v in fine_sorted],
    }


def population_sites() -> list[dict]:
    return [{"code": k, "name": v[0], "group": v[1], "lat": v[2], "lon": v[3], "note": v[4]}
            for k, v in POP_INFO.items()]


def variant_frequencies(genome: Genome) -> list[dict]:
    """Population frequencies for curated SNPs you carry (from the shipped panel)."""
    p = panel()
    if not p:
        return []
    pops = p["pops"]
    out = []
    for rs, chrom, pos, ref, alt, freqs in p.get("curated", []):
        c = genome.get(rs)
        out.append({"rsid": rs, "ref": ref, "alt": alt, "freqs": dict(zip(pops, freqs)),
                    "genotype": c.alleles if c and c.alleles else None,
                    "you_alt": None if not c or not c.is_snv else c.alleles.count(alt)})
    return out
