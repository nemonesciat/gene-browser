"""How good is this file? Checks run on the raw data itself.

Everything else in Gene Browser reads a genotyping file and tells you what it says. This
module asks the prior question: can the file be trusted, and where does it fall short?

Six checks, all computed locally from the file and the reference allele frequencies that
already ship with the app:

* **Coverage** - how many markers were called, how many came back blank, duplicated rows,
  and markers with no position.
* **Per chromosome** - call rate and heterozygosity chromosome by chromosome. A chromosome
  far off the rest is the signature of a problem (or, rarely, of an extra copy).
* **Blank stretches** - long runs of consecutive no-calls. Usually a patch of probes that
  failed, occasionally both copies of a segment genuinely missing.
* **Sex chromosomes** - X heterozygosity and Y coverage, which together say XX or XY, and
  which can hint at a sex-chromosome count other than two.
* **Agreement with the reference** - do the positions and alleles in the file match an
  independent reference panel? This catches a file on the wrong genome build or with
  flipped strands before any result is read.
* **Heterozygosity in context** - the share of markers where the two copies differ,
  compared with what each reference region would give. A value above every region is the
  signature of two people's DNA in one sample.

Nothing here is a diagnosis. A single array file cannot establish aneuploidy, mosaicism or
contamination; it can only show whether the numbers look like a clean, single-person sample.
Chromosome copy number is read from probe intensities, which consumer files do not include.
"""

from __future__ import annotations

from . import regions
from .genome import COMPLEMENT

# A run of this many consecutive uncalled markers is worth showing.
GAP_MARKERS = 40
MAX_GAPS = 12
# Relative distance from the autosomal average that makes a chromosome an outlier.
CHROM_TOLERANCE = 0.25
MIN_CHROM_MARKERS = 1_000
# Call rates below these are worth saying out loud.
CALL_RATE_WATCH = 0.98
CALL_RATE_PROBLEM = 0.95
# A male sample normally calls nearly every Y marker.
Y_FULL = 0.8
# Agreement with the reference panel. A file on the wrong build or strand falls far below.
AGREE_WATCH = 0.99
AGREE_PROBLEM = 0.95
MIN_SHARED = 500

OK, WATCH, PROBLEM = "ok", "watch", "problem"
AUTOSOMES = [str(i) for i in range(1, 23)]


def _median(values: list[float]) -> float:
    if not values:
        return 0.0
    v = sorted(values)
    mid = len(v) // 2
    return v[mid] if len(v) % 2 else (v[mid - 1] + v[mid]) / 2


def _het(alleles: str) -> bool:
    return len(alleles) == 2 and alleles[0] != alleles[1]


def _coverage(g) -> dict:
    called = blank = indel = internal = unmapped = 0
    for c in g.calls.values():
        if not c.is_called:
            blank += 1
        elif not c.is_snv:
            indel += 1
        else:
            called += 1
        if c.pos <= 0:
            unmapped += 1
        if not c.rsid.startswith("rs"):
            internal += 1
    n = len(g.calls) or 1
    rate = (called + indel) / n
    level = OK if rate >= CALL_RATE_WATCH else (WATCH if rate >= CALL_RATE_PROBLEM else PROBLEM)
    return {
        "level": level, "markers": len(g.calls), "rows": g.total_rows,
        "duplicate_rows": max(0, g.total_rows - len(g.calls)),
        "called": called, "indels": indel, "blank": blank,
        "unmapped": unmapped, "internal_ids": internal, "call_rate": rate,
        "note": {
            OK: "Nearly every marker on the chip returned a genotype, which is what a good run looks like.",
            WATCH: "A little more of the chip came back blank than usual. Results are still usable, "
                   "but a marker you look up is more likely to be missing.",
            PROBLEM: "An unusual share of the chip came back blank. Treat anything in the app that "
                     "depends on a single marker with caution, and consider re-testing.",
        }[level],
    }


def _per_chromosome(g) -> dict:
    rows = {}
    for c in g.calls.values():
        r = rows.setdefault(c.chrom, [0, 0, 0, 0])  # markers, called, het, snvs
        r[0] += 1
        if c.is_called:
            r[1] += 1
        if c.is_snv:
            r[3] += 1
            r[2] += _het(c.alleles)
    out = []
    for ch, (n, called, het, snvs) in rows.items():
        out.append({"chrom": ch, "markers": n, "called": called,
                    "call_rate": called / n if n else 0.0,
                    "het_rate": het / snvs if snvs else 0.0})
    order = {ch: i for i, ch in enumerate(AUTOSOMES + ["X", "XY", "Y", "MT", "0"])}
    out.sort(key=lambda r: (order.get(r["chrom"], 99), r["chrom"]))

    auto = [r for r in out if r["chrom"] in AUTOSOMES and r["markers"] >= MIN_CHROM_MARKERS]
    # The middle value, not the average: one badly behaved chromosome would drag an average
    # far enough to make its well-behaved neighbours look like outliers too.
    median_het = _median([r["het_rate"] for r in auto])
    median_call = _median([r["call_rate"] for r in auto])
    flags = []
    for r in auto:
        if median_het and abs(r["het_rate"] - median_het) / median_het > CHROM_TOLERANCE:
            high = r["het_rate"] > median_het
            r["flag"] = "high heterozygosity" if high else "low heterozygosity"
            flags.append({"chrom": r["chrom"], "what": r["flag"],
                          "why": ("More markers differ between the two copies than on the rest of "
                                  "your chromosomes. Usually a quirk of which markers the chip "
                                  "carries here; an extra copy of a chromosome would also look "
                                  "like this." if high else
                                  "Fewer markers differ between the two copies than on the rest of "
                                  "your chromosomes, meaning long stretches where both copies are "
                                  "identical. The Homozygosity page shows where they are.")})
        if median_call and r["call_rate"] < median_call - 0.03:
            flags.append({"chrom": r["chrom"], "what": "low call rate",
                          "why": "More markers came back blank here than elsewhere, which points at "
                                 "the chip rather than at your DNA."})
    return {"level": PROBLEM if len(flags) > 4 else (WATCH if flags else OK),
            "rows": out, "median_het": median_het, "median_call_rate": median_call, "flags": flags}


def _gaps(g) -> dict:
    by_chrom: dict[str, list] = {}
    for c in g.calls.values():
        if c.pos > 0 and (c.chrom in AUTOSOMES or c.chrom in ("X", "Y")):
            by_chrom.setdefault(c.chrom, []).append(c)
    found = []
    for ch, calls in by_chrom.items():
        calls.sort(key=lambda c: c.pos)
        run: list = []
        for c in calls + [None]:
            if c is not None and not c.is_called:
                run.append(c)
                continue
            if len(run) >= GAP_MARKERS:
                found.append({"chrom": ch, "start": run[0].pos, "end": run[-1].pos,
                              "markers": len(run),
                              "mb": round((run[-1].pos - run[0].pos) / 1e6, 2)})
            run = []
    found.sort(key=lambda r: -r["markers"])
    return {"level": WATCH if len(found) > 20 else OK, "total": len(found),
            "gaps": found[:MAX_GAPS], "threshold": GAP_MARKERS}


def _sex(g) -> dict:
    st = g.stats()
    x_called = sum(1 for c in g.calls.values() if c.chrom == "X" and c.is_snv)
    y_markers = sum(1 for c in g.calls.values() if c.chrom == "Y")
    y_rate = st["y_calls"] / y_markers if y_markers else 0.0
    xh = st["x_heterozygosity"]
    verdict = st["inferred_chromosomal_sex"]
    y_present = y_rate >= 0.5
    if x_called < 100:
        level, note = WATCH, ("Too few X markers were called to say anything about the sex "
                              "chromosomes.")
    elif y_present and xh < 0.02 and y_rate >= Y_FULL:
        level, note = OK, ("One X and one Y: the two copies of almost no X marker differ, and the "
                           "Y markers returned genotypes.")
    elif y_present and xh < 0.02:
        level, note = WATCH, ("The X looks like a single copy, so this is an XY sample, but the Y is "
                              "called less completely than usual. Chip noise is the common "
                              "explanation; Y loss in blood cells, which becomes more common with "
                              "age, is another, and this file cannot tell them apart.")
    elif y_present and xh <= 0.05:
        level, note = WATCH, ("The Y chromosome is covered, and slightly more X markers differ "
                              "between copies than a single X allows. A handful of noisy X calls is "
                              "the usual explanation.")
    elif y_present:
        level, note = WATCH, ("The Y chromosome is covered, yet X markers differ between copies at "
                              "the sort of rate two X chromosomes give. Noisy calls can do this; so "
                              "can an extra X alongside the Y, as in XXY, which this file cannot "
                              "establish on its own.")
    elif y_rate < 0.3 and xh > 0.05:
        level, note = OK, ("Two X chromosomes: X markers differ between copies at the same sort of "
                           "rate as the autosomes, and Y markers are largely blank.")
    elif y_rate < 0.3:
        level, note = WATCH, ("Y markers are largely blank, and the X looks like a single copy "
                              "rather than two. Most often this is an XY sample whose Y probes "
                              "failed; a single X, as in Turner syndrome, would also look like this.")
    else:
        level, note = WATCH, ("The X and Y numbers sit between the two usual patterns. Most Y probes "
                              "cross-react with the X, so partial Y coverage is often just noise, "
                              "but Y loss in blood cells — which becomes more common with age — and "
                              "a sex-chromosome count other than two can both look like this.")
    return {"level": level, "verdict": verdict, "x_heterozygosity": xh, "x_called": x_called,
            "y_markers": y_markers, "y_called": st["y_calls"], "y_call_rate": y_rate, "note": note}


def _reference(g) -> dict:
    """Check positions and alleles against an independent panel of known sites."""
    p = regions.panel()
    if not p:
        return {"level": OK, "status": "no_panel"}
    shared = pos_ok = allele_ok = allele_flipped = checked = 0
    for rsid, chrom, pos, a1, a2, *_ in p["snps"]:
        c = g.get(rsid)
        if c is None:
            continue
        shared += 1
        if c.pos == pos and c.chrom == chrom:
            pos_ok += 1
        if not c.is_snv:
            continue
        obs = set(c.alleles)
        checked += 1
        if obs <= {a1, a2}:
            allele_ok += 1
        elif obs <= {COMPLEMENT[a1], COMPLEMENT[a2]}:
            allele_flipped += 1
    if shared < MIN_SHARED:
        return {"level": OK, "status": "too_few", "shared": shared}
    pos_rate = pos_ok / shared
    allele_rate = allele_ok / checked if checked else 0.0
    flip_rate = allele_flipped / checked if checked else 0.0
    level = OK if min(pos_rate, allele_rate) >= AGREE_WATCH else (
        WATCH if min(pos_rate, allele_rate) >= AGREE_PROBLEM else PROBLEM)
    if level == OK:
        note = ("Positions and alleles match the reference at essentially every shared marker, so "
                "the file is on genome build GRCh37 with alleles on the forward strand - the "
                "orientation the whole app assumes.")
    elif pos_rate < allele_rate:
        note = ("Positions disagree with the reference more often than they should. The usual cause "
                "is a different genome build, which would shift everything the app reports by "
                "position. Alleles still line up, so marker-by-marker results are unaffected.")
    elif flip_rate > 0.02:
        note = ("Some markers carry alleles that match the reference only after swapping each letter "
                "for its partner. That is a strand flip; for most markers the app can recover from "
                "it, but results at A/T and C/G markers become unreliable.")
    else:
        note = ("Alleles disagree with the reference at more markers than expected. Some disagreement "
                "is normal - the reference has its own errors - but a large share suggests the file "
                "was not produced the way its header claims.")
    return {"level": level, "status": "ok", "shared": shared, "checked": checked,
            "position_agreement": pos_rate, "allele_agreement": allele_rate,
            "flipped": flip_rate, "note": note}


def _heterozygosity(g) -> dict:
    """Place the observed heterozygosity among the values each reference region implies.

    Two people's DNA mixed in one sample raises heterozygosity above anything a single
    person of any ancestry would give, because markers where the two donors differ come
    back as both alleles. Expected values come from the reference panel's own frequencies,
    restricted to the markers this file actually called.

    Those markers were chosen to separate world regions, so the values they give are higher
    than a whole chip would and their order across regions is not a measure of how diverse
    the populations are. The comparison is still fair, because the observed value is measured
    on exactly the same markers; only the ranking between regions should not be read into.
    """
    p = regions.panel()
    st = g.stats()
    obs = st["autosomal_heterozygosity"]
    if not p:
        return {"level": OK, "observed": obs, "expected": [], "status": "no_panel"}
    sums = [0.0] * len(p["regions"])
    n = het = 0
    for (rsid, chrom, _pos, _a1, _a2, *_), freqs in zip(p["snps"], p["freqs"], strict=True):
        if chrom not in AUTOSOMES:
            continue
        c = g.get(rsid)
        if c is None or not c.is_snv or len(c.alleles) != 2:
            continue
        n += 1
        het += _het(c.alleles)
        for j, f in enumerate(freqs):
            sums[j] += 2 * f * (1 - f)
    if n < MIN_SHARED:
        return {"level": OK, "observed": obs, "expected": [], "status": "too_few"}
    exp = sorted(((regions.REGIONS[code][0], sums[j] / n)
                  for j, code in enumerate(p["regions"])), key=lambda kv: -kv[1])
    # The panel's markers were chosen to separate regions, so they are more variable than a
    # whole chip. Compare the observed value on the same markers, not across the whole file.
    panel_obs = het / n
    highest = exp[0][1]
    level = OK if panel_obs <= highest * 1.08 else (
        WATCH if panel_obs <= highest * 1.2 else PROBLEM)
    note = {
        OK: "The share of markers where your two copies differ sits inside the range real "
            "populations give, which is what a single person's sample looks like.",
        WATCH: "Slightly more markers differ between your two copies than any single reference "
               "population would give. Usually harmless, but a trace of a second person's DNA "
               "in the sample would push the number this way.",
        PROBLEM: "Many more markers differ between your two copies than any single population "
                 "would give. The usual explanation is more than one person's DNA in the sample, "
                 "which would distort origins estimates and relative matching.",
    }[level]
    return {"level": level, "status": "ok", "observed": obs, "panel_observed": panel_obs,
            "markers": n, "expected": exp, "note": note}


CHECKS = [
    ("coverage", "Coverage", _coverage),
    ("chromosomes", "Chromosome by chromosome", _per_chromosome),
    ("gaps", "Blank stretches", _gaps),
    ("sex", "Sex chromosomes", _sex),
    ("reference", "Agreement with the reference", _reference),
    ("heterozygosity", "Heterozygosity in context", _heterozygosity),
]
RANK = {PROBLEM: 2, WATCH: 1, OK: 0}


def report(g) -> dict:
    out = {"format": g.source_format, "build": g.build or "unknown",
           "checks": [], "order": [k for k, _t, _f in CHECKS]}
    worst = OK
    for key, title, fn in CHECKS:
        res = fn(g)
        res["key"], res["title"] = key, title
        out["checks"].append(res)
        if RANK[res["level"]] > RANK[worst]:
            worst = res["level"]
    out["level"] = worst
    out["summary"] = {
        OK: "Every check came back clean. This file behaves like a good single-person array run.",
        WATCH: "The file is usable, and one or more checks found something worth knowing about.",
        PROBLEM: "At least one check found something that affects how much of the app you can trust.",
    }[worst]
    return out
