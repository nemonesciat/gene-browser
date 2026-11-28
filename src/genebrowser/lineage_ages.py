"""Branch ages for your maternal and paternal lines, and the shared ancestry of all humans.

Ages come from YFull's public trees (CC BY 4.0, https://github.com/YFullTeam):
  * YTree: "formed" (branch split from its parent) and "TMRCA" (most recent common ancestor
    of everyone on the branch today), with 95% ranges, in years before present.
  * MTree: the same for mtDNA, except the deepest African branches, which YFull leaves
    undated. For those few nodes we show broad ranges from the published literature
    (e.g. Soares et al. 2009, Am J Hum Genet; Behar et al. 2012, Am J Hum Genet), clearly
    labelled as such.

All molecular-clock dates carry real uncertainty (mutation rates, calibration). The UI
shows ranges and calls them estimates.
"""

from __future__ import annotations

import json
import re
from functools import lru_cache

from . import lineage, lineage_geo

YTREE_URL = "https://raw.githubusercontent.com/YFullTeam/YTree/master/current_tree.json"
MTREE_URL = "https://raw.githubusercontent.com/YFullTeam/MTree/master/mtree/current_mtree.json"
ATTRIBUTION = "Branch ages: YFull YTree / MTree (CC BY 4.0)"

# Deep mtDNA nodes YFull leaves undated: broad literature ranges (years ago).
DEEP_MT = {
    "L": (150_000, 230_000, "mitochondrial 'Eve': the most recent maternal ancestor of all living humans"),
    "L3": (60_000, 75_000, "East African branch that gave rise to all lineages outside Africa"),
    "M": (50_000, 65_000, "one of the two founding branches outside Africa"),
    "N": (55_000, 65_000, "one of the two founding branches outside Africa"),
    "R": (55_000, 65_000, "a large branch of N; parent of most West Eurasian lineages"),
}

# Major branches used for "your place in the human tree": where each is most common today.
MAJOR_MT = {
    "L0": "Southern & East Africa", "L1": "Central & West Africa", "L2": "West & Central Africa",
    "L3": "East Africa", "M": "South & East Asia", "C": "Siberia, East Asia & the Americas",
    "D": "East Asia & the Americas", "N": "Near East", "A": "East Asia & the Americas",
    "B": "East Asia, Pacific & the Americas", "F": "Southeast Asia", "R": "Eurasia",
    "U": "Europe, Near East & South Asia", "K": "Europe & Near East", "J": "Europe & Near East",
    "T": "Europe & Near East", "H": "Europe & Near East", "V": "Western Europe", "X": "Near East, Europe & North America",
}
MAJOR_Y = {
    "A0-T": "Africa (deepest branches)", "E": "Africa & Mediterranean", "C": "Asia, Oceania & the Americas",
    "D": "Tibet & Japan", "G": "Caucasus & Near East", "I": "Europe", "J": "Near East & Mediterranean",
    "L": "South Asia", "T": "East Africa & Near East", "N": "Northern Eurasia", "O": "East & Southeast Asia",
    "Q": "Siberia & the Americas", "R1a": "Eastern Europe, Central & South Asia", "R1b": "Western Europe",
    "S": "New Guinea", "M": "New Guinea & Melanesia", "H": "South Asia",
}


def files() -> dict:
    return {"yfull_ytree.json": YTREE_URL, "yfull_mtree.json": MTREE_URL}


def _num(v) -> int | None:
    try:
        v = int(v)
    except (TypeError, ValueError):
        return None
    return v if v > 0 else None


@lru_cache(maxsize=2)
def _index(kind: str) -> dict | None:
    path = lineage.data_dir() / ("yfull_ytree.json" if kind == "y" else "yfull_mtree.json")
    if not path.exists():
        return None
    root = json.loads(path.read_text(encoding="utf-8"))
    nodes: dict[str, dict] = {}
    by_snp: dict[str, str] = {}
    stack = [(root, None)]
    while stack:
        n, parent = stack.pop()
        nid = n.get("id") or "root"
        nodes[nid] = {"id": nid, "parent": parent,
                      "formed": _num(n.get("formed")), "tmrca": _num(n.get("tmrca")),
                      "formed_range": [_num(n.get("formedlowage")), _num(n.get("formedhighage"))],
                      "tmrca_range": [_num(n.get("tmrcalowage")), _num(n.get("tmrcahighage"))],
                      "children": [c.get("id") for c in n.get("children") or []]}
        if kind == "y":
            for snp in re.split(r"[,/]\s*", n.get("snps") or ""):
                snp = snp.strip()
                if snp:
                    by_snp.setdefault(snp, nid)
        for c in n.get("children") or []:
            stack.append((c, nid))
    return {"nodes": nodes, "by_snp": by_snp}


def available() -> bool:
    return all((lineage.data_dir() / f).exists() for f in files())


def _path_to(kind: str, nid: str) -> list[dict]:
    idx = _index(kind)
    out = []
    while nid and nid in idx["nodes"]:
        out.append(idx["nodes"][nid])
        nid = idx["nodes"][nid]["parent"]
    return list(reversed(out))


def _locate(kind: str, call: dict) -> str | None:
    """Find the YFull node for a haplogroup call."""
    idx = _index(kind)
    if idx is None or not call or call.get("status") != "ok":
        return None
    if kind == "mt":
        name = call["haplogroup"]
        while name and name not in idx["nodes"]:
            name = name[:-1]  # H6a1b2 -> H6a1b -> ...
        return name or None
    for key in (call.get("short_name"), *[f"{call.get('major', '')}-{s}" for s in call.get("defining_snps", [])]):
        if key and key in idx["nodes"]:
            return key
    for s in call.get("defining_snps", []):
        if s in idx["by_snp"]:
            return idx["by_snp"][s]
    return None


def _age(n: dict, kind: str) -> dict:
    """Age of a node: when the branch formed, with a source label."""
    if n["formed"]:
        return {"years": n["formed"], "range": n["formed_range"], "source": "YFull"}
    if kind == "mt" and n["id"] in DEEP_MT:
        lo, hi, _ = DEEP_MT[n["id"]]
        return {"years": (lo + hi) // 2, "range": [lo, hi], "source": "literature"}
    return {"years": None, "range": [None, None], "source": None}


def timeline(kind: str, call: dict) -> dict | None:
    """Your lineage from the root, with ages and approximate regions."""
    if not available():
        return None
    nid = _locate(kind, call)
    if not nid:
        return None
    steps = []
    last_geo = None
    for n in _path_to(kind, nid):
        if n["id"] == "root" or n["id"].startswith("root"):
            continue
        age = _age(n, kind)
        # SNP-named Y branches (R-M417) inherit the region of their named ancestor (R1a).
        geo = None if (kind == "y" and "-" in n["id"] and n["id"] != "A0-T") else lineage_geo.path(kind, [n["id"]])
        if geo:
            last_geo = geo[0]
        g = geo[0] if geo else last_geo
        steps.append({"id": n["id"], **age, "tmrca": n["tmrca"],
                      "region": g["region"] if g else None,
                      "lat": g["lat"] if g else None, "lon": g["lon"] if g else None,
                      "note": DEEP_MT.get(n["id"], (0, 0, ""))[2] if kind == "mt" else ""})
    # Fill unknown ages by interpolating between known neighbours (marked as such).
    known = [i for i, s in enumerate(steps) if s["years"]]
    for i, s in enumerate(steps):
        if s["years"] is None:
            before = max((k for k in known if k < i), default=None)
            after = min((k for k in known if k > i), default=None)
            if before is not None and after is not None:
                a, b = steps[before]["years"], steps[after]["years"]
                s["years"] = round(a + (b - a) * (i - before) / (after - before), -2)
                s["source"] = "interpolated"
    root_age = DEEP_MT["L"] if kind == "mt" else None
    return {"kind": kind, "node": nid, "steps": steps, "attribution": ATTRIBUTION,
            "root": {"years": (root_age[0] + root_age[1]) // 2, "range": list(root_age[:2])} if root_age else
                    {"years": _index("y")["nodes"].get("A0-T", {}).get("formed"), "range": None}}


def relatives(kind: str, call: dict) -> list[dict]:
    """When your line last shared an ancestor with each major branch of humanity."""
    if not available():
        return []
    nid = _locate(kind, call)
    if not nid:
        return []
    idx = _index(kind)
    mine = [n["id"] for n in _path_to(kind, nid)]
    mine_set = set(mine)
    table = MAJOR_MT if kind == "mt" else MAJOR_Y
    out = []
    for major, where in table.items():
        if major not in idx["nodes"]:
            continue
        theirs = [n["id"] for n in _path_to(kind, major)]
        shared = [x for x in theirs if x in mine_set]
        if not shared:
            continue
        mrca = idx["nodes"][shared[-1]]
        same_branch = major in mine_set
        if kind == "mt" and mrca["id"] in DEEP_MT and not mrca["tmrca"]:
            lo, hi, _ = DEEP_MT[mrca["id"]]
            years, rng, src = (lo + hi) // 2, [lo, hi], "literature"
        else:
            years, rng, src = mrca["tmrca"], mrca["tmrca_range"], "YFull"
        if not years:
            # walk up to the first ancestor with an age
            p = mrca
            while p and not (p["tmrca"] or p["id"] in DEEP_MT):
                p = idx["nodes"].get(p["parent"])
            if p:
                if p["tmrca"]:
                    years, rng, src = p["tmrca"], p["tmrca_range"], "YFull (nearest dated ancestor)"
                else:
                    lo, hi, _ = DEEP_MT[p["id"]]
                    years, rng, src = (lo + hi) // 2, [lo, hi], "literature (upper bound)"
        out.append({"branch": major, "where": where, "shared_node": mrca["id"], "years": years,
                    "range": rng, "source": src, "yours": same_branch})
    out.sort(key=lambda r: (r["yours"], r["years"] or 0))
    return out
