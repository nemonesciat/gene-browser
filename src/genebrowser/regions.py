"""Regional genetic-origins estimate against a worldwide reference set.

References: present-day people genotyped on the Affymetrix Human Origins array, as released
publicly in the Allen Ancient DNA Resource (AADR v66, Harvard Dataverse doi:10.7910/DVN/FFIDCW,
CC0; Mallick et al. 2024, Sci Data 11:182). Individual-level data never ship with Gene Browser:
scripts/build_regions.py turns them into allele frequencies for pooled regions.

Why regions, not countries: most published groups have 6-30 people, too few for stable
frequencies on their own, and neighbouring groups overlap heavily. Pooling them into regions
gives each component enough people. Region names describe where reference people live today.

Method: the same supervised admixture EM as the continental model (ancestry.py), over the
reference SNPs your chip shares with the panel, choosing the most informative ones for speed.
Uncertainty from bootstrapping markers.

Limits: no reference group exists for some populations (e.g. too few Ashkenazi Jewish samples
in the public release), and admixed populations (e.g. African Americans, Latin Americans) are
not references themselves: they appear as mixtures of their source regions.
"""

from __future__ import annotations

import base64
import gzip
import json
import random
from functools import lru_cache
from importlib import resources
from operator import mul

# code: (name, macro region, lat, lon, AADR group IDs)
REGIONS = {
    "NWE": ("Northwestern Europe", "EUR", 51.0, 2.0, ["English", "Orcadian", "French", "Norwegian", "Icelandic"]),
    "CEE": ("Central & Eastern Europe", "EUR", 50.0, 21.0, ["Czech", "Hungarian", "Lithuanian", "Estonian",
            "Belarusian", "Ukrainian", "Ukrainian_North", "Russian", "Croatian", "Serbian_Serb",
            "Montenegrin_Serb", "Bulgarian", "Romanian", "Albanian", "Moldavian"]),
    "SEU": ("Italy & Greece", "EUR", 40.5, 16.0, ["Italian_North", "Italian_Central", "Italian_South",
            "Sicilian", "Maltese", "Greek"]),
    "IBE": ("Iberia & Basque Country", "EUR", 40.4, -3.7, ["Spanish", "Basque"]),
    "SAR": ("Sardinia", "EUR", 40.1, 9.0, ["Sardinian"]),
    "FIN": ("Finland & Volga-Ural", "EUR", 61.0, 35.0, ["Finnish", "Karelian", "Veps", "Mordovian", "Chuvash",
            "Udmurt", "Tatar_Kazan", "Bashkir"]),
    "WAS": ("Caucasus, Anatolia & Iran", "WAS", 39.5, 43.0, ["Adygei", "Circassian", "Kabardinian", "Abkhasian",
            "Georgian", "Chechen", "Ingushian", "Ossetian", "Balkar", "Karachai", "Turkish", "Turkish_Trabzon",
            "Armenian", "Azeri", "Iranian", "Iranian_Non_Zoroastrian", "Kurd"]),
    "LEV": ("Levant", "MENA", 32.5, 36.0, ["Palestinian", "Druze", "Jordanian", "Syrian", "Lebanese",
            "Lebanese_Christian", "Lebanese_Muslim"]),
    "ARA": ("Arabian Peninsula", "MENA", 22.0, 46.0, ["Saudi", "Yemeni", "Yemeni_Desert", "Yemeni_Highlands",
            "Yemeni_Northwest", "Emirati", "BedouinA", "BedouinB"]),
    "NAF": ("North Africa", "MENA", 30.0, 10.0, ["Moroccan", "Algerian", "Mozabite", "Tunisian", "Saharawi",
            "Egyptian"]),
    "CSA": ("Central & South Asia", "CSA", 33.0, 67.0, ["Uzbek", "Tajik", "Turkmen", "Karakalpak",
            "Kyrgyz_Kyrgyzstan", "Kazakh", "Balochi", "Brahui", "Makrani", "Pathan", "Sindhi_Pakistan",
            "Punjabi", "BEB"]),
    "EAS": ("East & Southeast Asia", "EAS", 30.0, 112.0, ["Han", "Japanese", "Kinh_Vietnamese", "Thai", "Dai",
            "Cambodian", "Lao", "Burmese", "Khmer"]),
    "MON": ("Mongolia & the steppe", "EAS", 47.0, 104.0, ["Mongol", "Buryat", "Kalmyk"]),
    "SIB": ("Siberia", "EAS", 62.0, 120.0, ["Yakut", "Even", "Evenk_Transbaikal", "Nganasan", "Selkup", "Ket"]),
    "WAF": ("Sub-Saharan Africa", "AFR", 6.0, 10.0, ["Yoruba", "YRI", "ESN", "Mende", "Gambian", "Mandenka",
            "Luhya", "Luo", "BantuKenya", "Malawi_Chewa", "Malawi_Tumbuka", "Malawi_Yao", "Somali"]),
    "CAF": ("Central African rainforest", "AFR", 2.0, 20.0, ["Biaka", "Mbuti"]),
    "NAM": ("Indigenous Americas", "AME", 10.0, -80.0, ["Mayan", "Mixe", "Mixtec", "Zapotec", "Pima",
            "Karitiana", "Surui"]),
    "OCE": ("Oceania", "OCE", -6.0, 147.0, ["Papuan", "Nasioi", "Australian"]),
}
MACRO_NAMES = {"EUR": "Europe", "WAS": "West Asia & Caucasus", "MENA": "Middle East & North Africa",
               "CSA": "Central & South Asia", "EAS": "East Asia & Siberia", "AFR": "Sub-Saharan Africa",
               "AME": "Indigenous Americas", "OCE": "Oceania"}
MACRO_ORDER = list(MACRO_NAMES)
MAX_SNPS = 6_000  # shared SNPs used at runtime (pure-Python EM speed)
EPS = 0.002
CITATION = ("Reference people: Allen Ancient DNA Resource v66, present-day Human Origins samples "
            "(Mallick et al. 2024, Sci Data; Harvard Dataverse doi:10.7910/DVN/FFIDCW, CC0).")


@lru_cache(maxsize=1)
def panel() -> dict | None:
    f = resources.files("genebrowser") / "data" / "regions_panel.json.gz"
    if not f.is_file():
        return None
    d = json.loads(gzip.decompress(f.read_bytes()).decode("utf-8"))
    raw = base64.b64decode(d.pop("freq"))
    k = len(d["regions"])
    d["freqs"] = [[raw[i * k + j] / 250 for j in range(k)] for i in range(len(d["snps"]))]
    return d


def _em(obs, k, iters=400, tol=1e-6, init=None):
    q = list(init) if init else [1.0 / k] * k
    if init:
        q = [max(x, 1e-3) for x in q]
        s = sum(q)
        q = [x / s for x in q]
    n2 = 2 * len(obs)
    rk = range(k)
    for _ in range(iters):
        acc = [0.0] * k
        for g, f, nf in obs:
            p = sum(map(mul, q, f))
            a = g / p
            b = (2 - g) / (1 - p)
            for i in rk:
                acc[i] += a * f[i] + b * nf[i]
        new = [q[i] * acc[i] / n2 for i in rk]
        if max(abs(x - y) for x, y in zip(new, q)) < tol:
            return new
        q = new
    return q


def estimate(genome, bootstraps: int = 8, max_snps: int = MAX_SNPS) -> dict | None:
    p = panel()
    if not p:
        return None
    regions = p["regions"]
    k = len(regions)
    cand = []
    for (rs, _chrom, _pos, a1, a2, score), f in zip(p["snps"], p["freqs"]):
        c = genome.get(rs)
        if c is None or not c.is_snv or len(c.alleles) != 2 or not set(c.alleles) <= {a1, a2}:
            continue
        cand.append((score, c.alleles.count(a1), f))
    shared = len(cand)
    if shared < 1000:
        return {"status": "too_few_markers", "markers": shared}
    # Every region contributed markers across the genome, so thin evenly instead of taking a
    # prefix, which would favour whichever chromosomes come first.
    if len(cand) > max_snps:
        step = len(cand) / max_snps
        cand = [cand[int(i * step)] for i in range(max_snps)]
    obs = []
    for _s, g, f in cand:
        f = [min(1 - EPS, max(EPS, x)) for x in f]
        obs.append((g, f, [1 - x for x in f]))
    q = _em(obs, k)
    rng = random.Random(11)
    boots = []
    for _ in range(bootstraps):
        sample = [obs[rng.randrange(len(obs))] for _ in range(len(obs))]
        boots.append(_em(sample, k, iters=60, tol=1e-5, init=q))

    def ci(vals):
        v = sorted(vals)
        return [round(v[int(0.05 * (len(v) - 1))], 3), round(v[int(0.95 * (len(v) - 1))], 3)]

    items = []
    for i, code in enumerate(regions):
        name, macro, lat, lon, _ = REGIONS[code]
        items.append({"code": code, "name": name, "macro": macro, "lat": lat, "lon": lon,
                      "share": round(q[i], 4), "ci90": ci([b[i] for b in boots])})
    items.sort(key=lambda x: -x["share"])
    macros = []
    for m in MACRO_ORDER:
        idx = [i for i, c in enumerate(regions) if REGIONS[c][1] == m]
        macros.append({"code": m, "name": MACRO_NAMES[m], "share": round(sum(q[i] for i in idx), 4),
                       "ci90": ci([sum(b[i] for i in idx) for b in boots])})
    return {"status": "ok", "markers": len(obs), "shared": shared, "panel": len(p["snps"]),
            "regions": items, "macro": macros, "sizes": p.get("sizes", {}), "citation": CITATION,
            "built": p.get("built")}


def sites() -> list[dict]:
    p = panel() or {}
    sizes = p.get("sizes", {})
    return [{"code": c, "name": v[0], "macro": v[1], "lat": v[2], "lon": v[3], "n": sizes.get(c)}
            for c, v in REGIONS.items()]

