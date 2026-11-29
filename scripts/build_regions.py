"""Build the regional reference panel (maintainer tool; needs numpy).

Source: Allen Ancient DNA Resource v66 (Harvard Dataverse doi:10.7910/DVN/FFIDCW, CC0),
"HO" release: present-day people on the Affymetrix Human Origins array (TGENO packed format,
one row per person). Only the rows for the reference people are downloaded (HTTP ranges).

Three things matter for accuracy, each found by held-out testing while building this:

  1. Sample QC. Some published samples are degraded or whole-genome-amplified. They carry far
     fewer heterozygous calls than their neighbours, which makes them resemble small, drifted
     populations: before this filter, a Greek reference person came out as Indigenous American.
     Samples are dropped if their heterozygosity sits more than HET_TOL from their group's
     median, or if the group name is flagged (WGA, QCremove, duplicates, relatives).
  2. Equal reference sizes. Allele frequencies from a small sample are noisy, and noise makes a
     region fit everyone worse, so large references silently absorbed their neighbours. Each
     region is capped at CAP people.
  3. Balanced marker choice. Ranking markers by overall differentiation picks the ones that
     separate the most distinct populations, leaving nothing to tell neighbours apart. Instead
     each region contributes its own most informative markers (one-vs-rest).

Individual genotypes are never written outside the local cache; the panel holds only
per-region allele frequencies, quantised to 1/250.
"""

from __future__ import annotations

import base64
import csv
import gzip
import json
import sys
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from build_ancestry_panel import fetch_batch

from genebrowser.painting import MIN_MARKERS, MIN_POST, WINDOW
from genebrowser.regions import MACRO_NAMES, REGIONS

CACHE = ROOT / ".proxy_cache" / "aadr"
FILES = {"geno": 13994808, "snp": 13994527, "ind": 13994526, "anno": 13994528}
URL = "https://dataverse.harvard.edu/api/access/datafile/{}"
OUT = ROOT / "src" / "genebrowser" / "data" / "regions_panel.json.gz"
PASS = {"Pass", "PROVISIONAL_PASS", "MERGE_PASS"}
# The transposed genotype file is a 48-byte header followed by one row per person, each
# ceil(nsnp/4) bytes. Skipping a whole row instead of the header reads a shifted mix of two
# people: self-consistent, and unrelated to reality. The file's exact size confirms the layout.
HEADER = 48
BAD_NAME = ("WGA", "QCremove", "Dup", "Relative", "Ignore")
HET_TOL = 0.022
CAP = 60
PER_REGION = 6000   # dense enough for per-chromosome painting, not just a global estimate
HOLDOUT = 2
THIN_BP = 5_000
PAL = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
# The AADR genotypes count one of the two alleles in its SNP file, but which one is not
# consistent, so the letters alone cannot be matched to a consumer file (checked: correlation
# 0.04 against known 1000 Genomes frequencies). Each marker is therefore oriented by comparing
# the reference frequencies with 1000 Genomes frequencies from Ensembl across continental
# groups, and markers whose orientation stays ambiguous are dropped.
CMP = {"EUR": ["NWE", "CEE", "SEU", "IBE", "SAR", "FIN"], "AFR": ["WAF", "CAF"],
       "EAS": ["EAS", "MON", "SIB"], "SAS": ["CSA"], "AMR": ["NAM"]}
SPLIT_A = ("EUR", "SAS")
SPLIT_B = ("AFR", "EAS", "AMR")
MIN_SPLIT = 0.05      # each half must decide this clearly, and the two halves must agree
MIN_POPS = 3
# The two orientations differ by mean (1-2a)(1-2f) over continental groups, so the margin is
# the real signal: it vanishes only when a marker sits near 50% everywhere, which is exactly
# when orientation is undecidable. Absolute distance is a loose sanity bound, since these
# reference regions are not the same populations 1000 Genomes sampled.
MAX_DIST = 0.08
MIN_MARGIN = 0.03
SHIFTS = np.array([6, 4, 2, 0], dtype=np.uint8)


def fetch(name: str) -> Path:
    f = CACHE / f"ho.{name}"
    if not f.exists():
        req = urllib.request.Request(URL.format(FILES[name]), headers={"User-Agent": "gene-browser-panel-builder"})
        with urllib.request.urlopen(req, timeout=600) as r:
            f.write_bytes(r.read())
    return f


def ranged(start: int, length: int) -> bytes:
    req = urllib.request.Request(URL.format(FILES["geno"]), headers={
        "User-Agent": "gene-browser-panel-builder", "Range": f"bytes={start}-{start + length - 1}"})
    for attempt in range(5):
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                data = r.read()
            if len(data) == length:
                return data
        except OSError as e:
            print("  retry", attempt, e, flush=True)
    raise RuntimeError(f"range {start}+{length} failed")


def em(g, f, iters=400):
    k = f.shape[1]
    q = np.full(k, 1 / k)
    for _ in range(iters):
        p = f @ q
        new = q * ((g / p) @ f + ((2 - g) / (1 - p)) @ (1 - f)) / (2 * len(g))
        if np.abs(new - q).max() < 1e-6:
            return new
        q = new
    return q


def main() -> None:
    CACHE.mkdir(parents=True, exist_ok=True)
    rows_dir = CACHE / "rows"
    rows_dir.mkdir(exist_ok=True)
    snp = [line.split() for line in fetch("snp").read_text().splitlines()]
    ind = [line.split() for line in fetch("ind").read_text().splitlines()]
    nsnp = len(snp)
    rlen = max(48, (nsnp + 3) // 4)

    anno = {}
    with open(fetch("anno"), encoding="utf-8", errors="replace") as fh:
        rd = csv.reader(fh, delimiter="\t")
        next(rd)
        for r in rd:
            anno[r[0]] = r
    group_to_region = {g: code for code, v in REGIONS.items() for g in v[4]}
    pool: dict[str, list[int]] = defaultdict(list)
    for i, (iid, _sex, grp) in enumerate(ind):
        a = anno.get(iid)
        if not a or not iid.endswith(".HO") or a[10] != "0" or a[47] not in PASS:
            continue
        if any(b in grp for b in BAD_NAME) or grp not in group_to_region or a[14] != grp:
            continue
        pool[group_to_region[grp]].append(i)

    need = sorted(i for v in pool.values() for i in v)
    todo = [i for i in need if not (rows_dir / f"{i}.bin").exists()]
    print(f"candidate people {len(need)}, rows to download {len(todo)}", flush=True)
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
        with ThreadPoolExecutor(max_workers=6) as pool_ex:
            for _ in pool_ex.map(get, runs):
                pass

    cache: dict[int, np.ndarray] = {}

    def geno(i: int) -> np.ndarray:
        if i not in cache:
            b = np.frombuffer((rows_dir / f"{i}.bin").read_bytes(), dtype=np.uint8)
            cache[i] = ((b[:, None] >> SHIFTS) & 3).reshape(-1)[:nsnp]
        return cache[i]

    # ---- 1. sample QC on heterozygosity, within each source group ----
    het: dict[int, float] = {}
    by_group: dict[str, list[int]] = defaultdict(list)
    for code, ids in pool.items():
        for i in ids:
            g = geno(i)
            ok = g != 3
            het[i] = float((g[ok] == 1).mean())
            by_group[ind[i][2]].append(i)
    keep_person = set()
    dropped = 0
    for grp, ids in by_group.items():
        med = float(np.median([het[i] for i in ids]))
        for i in ids:
            if abs(het[i] - med) <= HET_TOL:
                keep_person.add(i)
            else:
                dropped += 1
    print(f"dropped {dropped} people on heterozygosity QC", flush=True)

    # ---- 2. equal reference sizes, held-out people for validation ----
    rng = np.random.default_rng(1)
    train, hold = {}, {}
    for code, (name, _m, _la, _lo, groups) in REGIONS.items():
        members: list[int] = []
        per = max(8, CAP // max(1, len(groups)))
        for grp in groups:
            ids = [i for i in by_group.get(grp, []) if i in keep_person]
            members += [int(x) for x in rng.permutation(ids)[:per]] if len(ids) > per else ids
        members.sort()
        hold[code] = members[:: max(1, len(members) // HOLDOUT)][:HOLDOUT] if len(members) >= 12 else []
        train[code] = [i for i in members if i not in hold[code]]
        print(f"{code:4} {name:28} {len(train[code]):3} reference people, {len(hold[code])} held out", flush=True)

    codes = list(REGIONS)
    k = len(codes)
    counts = np.zeros((nsnp, k))
    obs = np.zeros((nsnp, k))
    for j, code in enumerate(codes):
        for i in train[code]:
            g = geno(i)
            ok = g != 3
            counts[:, j] += np.where(ok, g, 0)
            obs[:, j] += ok
    freq = (counts + 0.5) / (2 * obs + 1)
    pbar = counts.sum(axis=1) / np.maximum(1, 2 * obs.sum(axis=1))

    # ---- 3. balanced marker choice: each region's own most informative SNPs ----
    ok = np.array([(r[4], r[5]) not in PAL and r[4] in "ACGT" and r[5] in "ACGT"
                   and r[0].startswith("rs") and r[1] not in ("23", "24", "90", "X", "Y") for r in snp])
    ok &= (obs.min(axis=1) >= 8) & (pbar > 0.02) & (pbar < 0.98)
    chosen: list[int] = []
    seen: set[int] = set()
    taken: dict[str, set[int]] = defaultdict(set)
    for j, code in enumerate(codes):
        others = np.delete(freq, j, axis=1).mean(axis=1)
        d = np.abs(freq[:, j] - others) / np.sqrt(pbar * (1 - pbar) + 1e-9)
        n = 0
        for i in np.argsort(-np.where(ok, d, -1)):
            i = int(i)
            if i in seen or not ok[i]:
                continue
            ch, b = snp[i][1], int(snp[i][3]) // THIN_BP
            if b in taken[ch] or b - 1 in taken[ch]:
                continue
            taken[ch].add(b)
            seen.add(i)
            chosen.append(i)
            n += 1
            if n >= PER_REGION:
                break
        print(f"  {code}: {n} markers", flush=True)
    kept = np.array(sorted(chosen))
    print(f"kept {len(kept):,} markers", flush=True)

    # ---- orient each marker against 1000 Genomes allele frequencies ----
    sizes = {c: len(train[c]) for c in codes}
    aadr = {}
    for sp, regs in CMP.items():
        w = np.array([sizes[c] for c in regs], float)
        cols = [codes.index(c) for c in regs]
        aadr[sp] = (freq[kept][:, cols] * w).sum(axis=1) / w.sum()
    ids = [snp[i][0] for i in kept]
    batches = [ids[i:i + 200] for i in range(0, len(ids), 200)]
    ens: dict[str, dict] = {}
    with ThreadPoolExecutor(max_workers=10) as pool_ex:
        for n, data in enumerate(pool_ex.map(fetch_batch, batches), 1):
            ens.update(data)
            if n % 20 == 0:
                print(f"  Ensembl batch {n}/{len(batches)}", flush=True)
    flip = np.zeros(len(kept), bool)
    good = np.zeros(len(kept), bool)
    why = {"no_data": 0, "mismatch": 0, "few_pops": 0, "ambiguous": 0, "far": 0}
    for r, i in enumerate(kept):
        rs, a1 = snp[i][0], snp[i][4]
        v = ens.get(rs)
        if not v:
            why["no_data"] += 1
            continue
        # The same rsID can sit on both arrays yet describe a different variant. Such markers
        # add noise that the model explains by inventing distant ancestry, so require the
        # alleles and position to agree with Ensembl before trusting the marker.
        if set(v["alleles"].split("/")) != {a1, snp[i][5]} or int(v["pos"]) != int(snp[i][3]):
            why["mismatch"] += 1
            continue
        per: dict[str, float] = {}
        for popname, allele, fr in v["pops"]:
            if popname in CMP and allele == a1:
                per[popname] = fr
        if len(per) < MIN_POPS:
            why["few_pops"] += 1
            continue
        same = float(np.mean([(aadr[sp][r] - f) ** 2 for sp, f in per.items()]))
        other = float(np.mean([(aadr[sp][r] - (1 - f)) ** 2 for sp, f in per.items()]))
        # Deciding once over all groups cannot tell a confident call from a lucky one, and a
        # wrong call is invisible to the held-out test, because reference genotypes carry the
        # same error. So decide twice over independent groups and keep only markers that agree.
        halves = []
        for half in (SPLIT_A, SPLIT_B):
            vals = [(aadr[sp][r], f) for sp, f in per.items() if sp in half]
            halves.append(float(np.mean([(1 - 2 * a) * (1 - 2 * f) for a, f in vals])) if vals else 0.0)
        if (min(abs(h) for h in halves) < MIN_SPLIT or halves[0] * halves[1] <= 0
                or abs(same - other) < MIN_MARGIN):
            why["ambiguous"] += 1
        elif min(same, other) > MAX_DIST:
            why["far"] += 1
        else:
            good[r] = True
            flip[r] = other < same
    print(f"oriented {int(good.sum()):,} of {len(kept):,} markers "
          f"({int(flip[good].sum()):,} flipped); dropped {int((~good).sum()):,} -> {why}", flush=True)
    kept = kept[good]
    oriented = np.where(flip[good][:, None], 1 - freq[kept], freq[kept])
    flip_kept = flip[good]

    # ---- validation on held-out people, at a consumer chip's overlap ----
    F = np.clip(oriented, 0.002, 0.998)
    report = []
    for code in codes:
        for i in hold[code]:
            g = geno(i)[kept].astype(float)
            g = np.where((g != 3) & flip_kept, 2 - g, g)  # same orientation as the panel
            sel = (rng.random(len(kept)) < 0.25) & (g != 3)
            q = em(g[sel], F[sel])
            report.append((code, float(q[codes.index(code)]), codes[int(np.argmax(q))]))
    macro = {c: REGIONS[c][1] for c in codes}
    own = float(np.mean([r[1] for r in report])) if report else 0.0
    top_ok = float(np.mean([r[2] == r[0] for r in report])) if report else 0.0
    macro_ok = float(np.mean([macro[r[2]] == macro[r[0]] for r in report])) if report else 0.0
    print(f"\nheld-out: own region {own:.2f}; top region correct {top_ok:.0%}; macro region correct {macro_ok:.0%}")
    for code, share, top in report:
        print(f"  {code}: {share:.2f}" + ("" if top == code else f"  <- top {top}"))
    per_region = {}
    for code in codes:
        vals = [r[1] for r in report if r[0] == code]
        hits = [r[2] == r[0] for r in report if r[0] == code]
        if vals:
            per_region[code] = {"own": round(float(np.mean(vals)), 2), "top_correct": bool(all(hits))}

    # ---- how well would painting label a held-out person's windows? ----
    macro_of = {c: REGIONS[c][1] for c in codes}
    macros = [m for m in MACRO_NAMES if any(macro_of[c] == m for c in codes)]
    fmac = np.zeros((len(kept), len(macros)))
    for mi, m in enumerate(macros):
        cols = [j for j, c in enumerate(codes) if macro_of[c] == m]
        w = np.array([sizes[codes[j]] for j in cols], float)
        fmac[:, mi] = (oriented[:, cols] * (w / w.sum())).sum(axis=1)
    fmac = np.clip(fmac, 0.002, 0.998)
    chrom_of = np.array([snp[i][1] for i in kept])
    pos_of = np.array([int(snp[i][3]) for i in kept])
    autosomes = [c for c in sorted(set(chrom_of), key=lambda x: int(x) if x.isdigit() else 99) if c.isdigit()]
    hit = miss = blank = 0
    for code in codes:
        for i in hold[code]:
            g_all = geno(i)[kept].astype(float)
            g_all = np.where((g_all != 3) & flip_kept, 2 - g_all, g_all)
            seen = (g_all != 3) & (rng.random(len(kept)) < 0.25)  # a consumer chip's share
            for ch in autosomes:
                sel = np.where((chrom_of == ch) & seen)[0]
                sel = sel[np.argsort(pos_of[sel])]
                for s in range(0, len(sel), WINDOW):
                    win = sel[s:s + WINDOW]
                    if len(win) < MIN_MARKERS:
                        continue
                    g = g_all[win][:, None]
                    f = fmac[win]
                    ll = np.where(g == 2, 2 * np.log(f), np.where(g == 0, 2 * np.log(1 - f),
                                                                  np.log(2 * f * (1 - f)))).sum(axis=0)
                    post = np.exp(ll - ll.max())
                    post /= post.sum()
                    k = int(np.argmax(post))
                    if post[k] < MIN_POST:
                        blank += 1
                    elif macros[k] == macro_of[code]:
                        hit += 1
                    else:
                        miss += 1
    windows = hit + miss + blank
    paint_acc = hit / (hit + miss) if hit + miss else 0.0
    print(f"painting: {windows} held-out windows, {paint_acc:.0%} of labelled windows correct, "
          f"{blank / windows if windows else 0:.0%} left unlabelled", flush=True)

    q8 = np.round(oriented * 250).astype(np.uint8)
    out = {
        "_meta": {"source": "AADR v66 HO, present-day samples (doi:10.7910/DVN/FFIDCW, CC0)",
                  "freq": "frequency of the first allele, quantised to 1/250"},
        "built": date.today().isoformat(),
        "regions": codes,
        "sizes": sizes,
        "validation": {"mean_own_share": round(own, 3), "top_correct": round(top_ok, 3),
                       "macro_correct": round(macro_ok, 3), "held_out": len(report),
                       "snp_fraction": 0.25, "per_region": per_region,
                       "painting": {"macro_correct": round(paint_acc, 3), "windows": windows,
                                    "unlabelled": round(blank / windows, 3) if windows else 0.0}},
        "snps": [[snp[i][0], snp[i][1], int(snp[i][3]), snp[i][4], snp[i][5], 1.0] for i in kept],
        "freq": base64.b64encode(q8.tobytes()).decode(),
    }
    OUT.write_bytes(gzip.compress(json.dumps(out, separators=(",", ":")).encode(), 9))
    print(f"wrote {OUT} ({OUT.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
