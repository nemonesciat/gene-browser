"""Build the ancient-source panel (maintainer tool; needs numpy).

Source: Allen Ancient DNA Resource v66 (Harvard Dataverse doi:10.7910/DVN/FFIDCW, CC0),
the same release the regional panel uses, and the same verified marker list: those markers
were already checked against Ensembl for allele and position agreement, and none needed
flipping, so ancient frequencies can be computed in the file's own orientation.

The model is the three ancestral populations of Europe described by Haak et al. 2015 and
Lazaridis et al. 2016: Mesolithic hunter-gatherers, Anatolian early farmers, and the Bronze Age
steppe. Two ancient outgroups are included so that ancestry those three cannot explain has
somewhere to go instead of being forced into a European source.

Ancient genotypes are mostly pseudo-haploid (one sampled read per position, written as a
homozygote), which is fine for estimating a group's allele frequencies but means individual
ancient genomes should never be compared like a modern diploid one.

Validation: the finished panel is run on present-day reference people, where the published
answer is known — Sardinians mostly farmer with little steppe, northern Europeans with far more
steppe. That check is printed and stored in the panel.
"""

from __future__ import annotations

import base64
import csv
import gzip
import json
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from build_regions import HEADER, PASS, ranged

from genebrowser.regions import panel as regions_panel

CACHE = ROOT / ".proxy_cache" / "aadr"
OUT = ROOT / "src" / "genebrowser" / "data" / "ancient_panel.json.gz"
MIN_SNPS = 50_000          # ancient individuals below this are too sparse to help
SHIFTS = np.array([6, 4, 2, 0], dtype=np.uint8)

# code: (name, short description, AADR group IDs)
SOURCES = {
    "HG": ("Mesolithic hunter-gatherers",
           ("The foragers of Europe before farming arrived, pale-skinned and mostly dark-eyed in "
           "reconstructions, living here for thousands of years before the first crops."),
           ["Spain_Mesolithic", "France_Mesolithic", "Luxembourg_Loschbour_Mesolithic",
            "Hungary_EN_Koros-oWHG", "Denmark_LateMesolithic_Ertebolle"]),
    "ANF": ("Anatolian early farmers",
            ("Farmers who spread out of Anatolia from around 8,000 years ago, bringing crops, "
            "livestock and pottery into Europe and largely replacing the foragers they met."),
            ["Turkey_N"]),
    "STEPPE": ("Bronze Age steppe herders",
               ("Yamnaya pastoralists from the grasslands north of the Black and Caspian seas, "
               "who spread west after about 5,000 years ago with horses, wagons and probably "
               "the Indo-European languages."),
               ["Russia_Samara_EBA_Yamnaya", "Russia_Rostov_EBA_Don_Yamnaya",
                "Russia_Kalmykia_EBA_Yamnaya"]),
    "EAS": ("Ancient East Asians",
            "Neolithic farming communities of the Yellow River and nearby regions of China.",
            ["China_Baligang_LN_Yangshao", "China_Qingdao_BeiQian_Dawenkou"]),
    "AFR": ("Ancient Africans",
            ("A 4,500-year-old individual from Mota Cave in Ethiopia, together with present-day "
            "West African reference people, since older African genomes rarely survive."),
            ["Ethiopia_MotaCave_4500BP", "Yoruba", "YRI", "Mende"]),
}
# Present-day groups used to check the finished panel, with what the literature expects.
CHECKS = {"Sardinian": "mostly farmer, little steppe", "Basque": "mostly farmer, some steppe",
          "English": "roughly a third steppe", "Norwegian": "high steppe",
          "Russian": "high steppe", "Han": "almost entirely East Asian",
          "Yoruba": "almost entirely African"}


def main() -> None:
    rows_dir = CACHE / "rows"
    rows_dir.mkdir(parents=True, exist_ok=True)
    snp = [line.split() for line in (CACHE / "ho.snp").read_text().splitlines()]
    ind = [line.split() for line in (CACHE / "ho.ind").read_text().splitlines()]
    nsnp = len(snp)
    rlen = max(48, (nsnp + 3) // 4)
    row_of = {r[0]: i for i, r in enumerate(snp)}

    rp = regions_panel()
    if not rp:
        raise SystemExit("build the regional panel first: it supplies the verified marker list")
    markers = [(s[0], s[1], s[2], s[3], s[4]) for s in rp["snps"] if s[0] in row_of]
    keep = np.array([row_of[m[0]] for m in markers])
    print(f"using {len(keep):,} markers already verified for the regional panel", flush=True)

    anno = {}
    with open(CACHE / "ho.anno", encoding="utf-8", errors="replace") as fh:
        rd = csv.reader(fh, delimiter="\t")
        next(rd)
        for r in rd:
            anno[r[0]] = r
    group_to_source = {g: code for code, v in SOURCES.items() for g in v[2]}
    members: dict[str, list[int]] = defaultdict(list)
    checks: dict[str, list[int]] = defaultdict(list)
    for i, (iid, _sex, grp) in enumerate(ind):
        a = anno.get(iid)
        if not a or a[47] not in PASS or a[14] != grp:
            continue
        try:
            snps_hit = int(a[27] or 0)
        except ValueError:
            snps_hit = 0
        if grp in group_to_source and snps_hit >= MIN_SNPS:
            members[group_to_source[grp]].append(i)
        if grp in CHECKS and iid.endswith(".HO") and a[10] == "0":
            checks[grp].append(i)
    for code, (name, _d, _g) in SOURCES.items():
        print(f"  {code:6} {name:32} {len(members[code]):3} individuals", flush=True)

    need = sorted({i for v in members.values() for i in v} |
                  {i for v in checks.values() for i in v[:6]})
    todo = [i for i in need if not (rows_dir / f"{i}.bin").exists()]
    print(f"rows needed {len(need)}, to download {len(todo)}", flush=True)
    runs, cur = [], []
    for i in todo:
        if cur and (i != cur[-1] + 1 or len(cur) >= 40):
            runs.append(cur)
            cur = []
        cur.append(i)
    if cur:
        runs.append(cur)

    def get(run):
        data = ranged(HEADER + run[0] * rlen, rlen * len(run))
        for j, i in enumerate(run):
            (rows_dir / f"{i}.bin").write_bytes(data[j * rlen:(j + 1) * rlen])
        return len(run)

    if runs:
        with ThreadPoolExecutor(max_workers=8) as pool:
            for _ in pool.map(get, runs):
                pass

    def geno(i: int) -> np.ndarray:
        b = np.frombuffer((rows_dir / f"{i}.bin").read_bytes(), dtype=np.uint8)
        return ((b[:, None] >> SHIFTS) & 3).reshape(-1)[:nsnp][keep]

    codes = list(SOURCES)
    freq = np.zeros((len(keep), len(codes)))
    called = np.zeros((len(keep), len(codes)))
    for j, code in enumerate(codes):
        s = np.zeros(len(keep))
        n = np.zeros(len(keep))
        for i in members[code]:
            g = geno(i).astype(float)
            ok = g != 3
            s += np.where(ok, g, 0)
            n += ok
        freq[:, j] = (s + 0.5) / (2 * n + 1)
        called[:, j] = n
        print(f"  frequencies {code}", flush=True)

    # a marker is only usable if every source has enough individuals covering it
    usable = called.min(axis=1) >= 4
    freq, idx = freq[usable], np.where(usable)[0]
    markers = [markers[i] for i in idx]
    print(f"{len(markers):,} markers covered in every source", flush=True)

    F = np.clip(freq, 0.002, 0.998)

    def em(g, f, iters=500):
        q = np.full(f.shape[1], 1 / f.shape[1])
        for _ in range(iters):
            p = f @ q
            new = q * ((g / p) @ f + ((2 - g) / (1 - p)) @ (1 - f)) / (2 * len(g))
            if np.abs(new - q).max() < 1e-7:
                return new
            q = new
        return q

    report = {}
    rng = np.random.default_rng(5)
    for grp, expectation in CHECKS.items():
        got = []
        for i in checks.get(grp, [])[:4]:
            if not (rows_dir / f"{i}.bin").exists():
                continue
            g = geno(i)[idx].astype(float)
            sel = (g != 3) & (rng.random(len(idx)) < 0.25)   # a consumer chip's share of markers
            got.append(em(g[sel], F[sel]))
        if got:
            mean = np.mean(got, axis=0)
            report[grp] = {c: round(float(v), 3) for c, v in zip(codes, mean)}
            shown = "  ".join(f"{c}={v:.0%}" for c, v in zip(codes, mean))
            print(f"  {grp:10} {shown}   (expected: {expectation})", flush=True)

    q8 = np.round(F * 250).astype(np.uint8)
    OUT.write_bytes(gzip.compress(json.dumps({
        "_meta": {"source": "AADR v66 (doi:10.7910/DVN/FFIDCW, CC0)",
                  "model": "Haak et al. 2015 / Lazaridis et al. 2016 three-source model for Europe",
                  "freq": "frequency of the first allele, quantised to 1/250"},
        "built": date.today().isoformat(),
        "groups": codes,
        "names": {c: SOURCES[c][0] for c in codes},
        "descriptions": {c: SOURCES[c][1] for c in codes},
        "sizes": {c: len(members[c]) for c in codes},
        "validation": report,
        "snps": [[m[0], m[1], m[2], m[3], m[4]] for m in markers],
        "freq": base64.b64encode(q8.tobytes()).decode(),
    }, separators=(",", ":")).encode(), 9))
    print(f"wrote {OUT} ({OUT.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
