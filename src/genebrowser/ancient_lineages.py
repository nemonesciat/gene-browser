"""Ancient people who shared your maternal or paternal line.

Data: the Allen Ancient DNA Resource (CC0) annotation table — where and when each ancient
individual lived, which archaeological group they belong to, and their published mitochondrial
and Y haplogroups. No genotypes are involved.

Matching walks your own lineage from its tip back towards the root and stops at the deepest
branch an ancient person also sits on. For the Y chromosome the ISOGG names nest by
construction, so a name that starts with yours is downstream of you. Mitochondrial names do
not nest that way — H descends from HV, yet "HV" starts with "H" — so those are resolved
through the PhyloTree structure the app already uses for calling your own haplogroup.

What a match means, and the page says this plainly: you and that person share a direct
maternal or paternal ancestor at the branch named. That ancestor may have lived long before
either of you. It does not make them your ancestor, and the deeper the shared branch, the
more distant the connection.
"""

from __future__ import annotations

import gzip
import json
from functools import lru_cache
from importlib import resources

TOP_MATCHES = 40


@lru_cache(maxsize=1)
def people() -> list[list] | None:
    f = resources.files("genebrowser") / "data" / "ancient_lineages.json.gz"
    if not f.is_file():
        return None
    return json.loads(gzip.decompress(f.read_bytes()).decode("utf-8"))["people"]


@lru_cache(maxsize=1)
def _mt_paths() -> dict[str, tuple[str, ...]]:
    """Every PhyloTree node mapped to its true lineage from the root of the human tree.

    PhyloTree is rooted at the rCRS reference sequence, which itself sits inside haplogroup H.
    Raw paths therefore run *through* H for every branch on Earth, which would make everyone
    look like a maternal relative. lineage._real_lineage flips those paths the right way up,
    the same conversion used to call your own haplogroup.
    """
    try:
        from . import lineage
        if not lineage.available():
            return {}
        nodes = lineage._mt_tree()[2]
        trunk = lineage._trunk(nodes)
        return {name: tuple(lineage._real_lineage(path, trunk)) for name, path, _p in nodes}
    except Exception:  # noqa: BLE001 - the tree is optional data
        return {}


MAX_TRIM = 3


def _mt_path_of(name: str, paths: dict[str, tuple[str, ...]]) -> tuple[str, ...]:
    """Resolve an ancient haplogroup name against the tree.

    Decorations such as "U5b1a+@16192" are cut back to the haplogroup, and a name the tree
    doesn't know is trimmed by at most a few characters. Without that limit, labels that are
    not haplogroups at all — "Neanderthal" — erode down to a real node ("N") and are reported
    as maternal relatives.
    """
    base = name.split("+")[0].split("@")[0].split("*")[0].strip()
    for cut in range(MAX_TRIM + 1):
        n = base[:len(base) - cut]
        if len(n) < 1:
            break
        if n in paths:
            return paths[n]
    return ()


def _match_y(theirs: str, mine: list[str]) -> tuple[str, int] | None:
    for depth in range(len(mine) - 1, -1, -1):
        node = mine[depth]
        if theirs == node or theirs.startswith(node):
            return node, depth
    return None


def _match_mt(theirs: str, mine: list[str], paths) -> tuple[str, int] | None:
    their_path = _mt_path_of(theirs, paths)
    if not their_path:
        return None
    for depth in range(len(mine) - 1, -1, -1):
        if mine[depth] in their_path:
            return mine[depth], depth
    return None


# Ages are grouped so the map can be read at a glance, and so a slider is not needed to see
# that a line's matches cluster in one period.
BRACKETS = [(0, 3_000), (3_000, 8_000), (8_000, 20_000), (20_000, 10 ** 9)]
BRACKET_LABELS = ["under 3,000 years", "3,000-8,000", "8,000-20,000", "over 20,000"]
PLACE_ROUND = 1          # degrees; finer than this just scatters the same site over the map
TOP_GROUPS_PER_PLACE = 4


def _bracket(years: float) -> int:
    for i, (lo, hi) in enumerate(BRACKETS):
        if lo <= years < hi:
            return i
    return len(BRACKETS) - 1


def _places(hits: list[dict], deepest: int) -> list[dict]:
    """Group matches by where they were found, for the map.

    Each place carries its counts per age bracket, and separately the counts for people on the
    closest branch you share, so the page can filter without asking the server again.
    """
    by_spot: dict[tuple, dict] = {}
    for h in hits:
        key = (round(h["lat"] / PLACE_ROUND) * PLACE_ROUND, round(h["lon"] / PLACE_ROUND) * PLACE_ROUND)
        spot = by_spot.get(key)
        if spot is None:
            spot = by_spot[key] = {"lat": key[0], "lon": key[1], "country": h["country"],
                                   "n": 0, "close": 0, "oldest": 0,
                                   "by_age": [0] * len(BRACKETS),
                                   "close_by_age": [0] * len(BRACKETS), "_groups": {}}
        b = _bracket(h["years"])
        spot["n"] += 1
        spot["by_age"][b] += 1
        spot["oldest"] = max(spot["oldest"], h["years"])
        if h["depth"] == deepest:
            spot["close"] += 1
            spot["close_by_age"][b] += 1
        spot["_groups"][h["group"]] = spot["_groups"].get(h["group"], 0) + 1
    out = []
    for spot in by_spot.values():
        groups = sorted(spot.pop("_groups").items(), key=lambda kv: -kv[1])
        spot["groups"] = [list(g) for g in groups[:TOP_GROUPS_PER_PLACE]]
        spot["more_groups"] = max(0, len(groups) - TOP_GROUPS_PER_PLACE)
        out.append(spot)
    out.sort(key=lambda s: -s["n"])
    return out


def find(mt_lineage: list[str] | None, y_lineage: list[str] | None) -> dict | None:
    rows = people()
    if rows is None:
        return None
    paths = _mt_paths()
    out: dict[str, dict] = {}
    for kind, mine, idx in (("mt", mt_lineage, 6), ("y", y_lineage, 7)):
        if not mine:
            continue
        hits = []
        for pid, group, country, lat, lon, years, mt_hg, y_hg in rows:
            hg = mt_hg if kind == "mt" else y_hg
            if not hg:
                continue
            m = _match_mt(hg, mine, paths) if kind == "mt" else _match_y(hg, mine)
            if m:
                hits.append({"id": pid, "group": group, "country": country, "lat": lat,
                             "lon": lon, "years": years, "haplogroup": hg,
                             "shared": m[0], "depth": m[1]})
        if not hits:
            out[kind] = {"total": 0, "matches": [], "by_country": [], "mine": mine[-1] if mine else ""}
            continue
        hits.sort(key=lambda h: (-h["depth"], -h["years"]))
        countries: dict[str, int] = {}
        for h in hits:
            countries[h["country"]] = countries.get(h["country"], 0) + 1
        deepest = hits[0]["depth"]
        close = [h for h in hits if h["depth"] == deepest]
        out[kind] = {
            "total": len(hits),
            "mine": mine[-1],
            "closest_branch": hits[0]["shared"],
            "closest_count": len(close),
            "oldest": max(hits, key=lambda h: h["years"]),
            "matches": hits[:TOP_MATCHES],
            "by_country": sorted(countries.items(), key=lambda kv: -kv[1])[:12],
            "places": _places(hits, deepest),
        }
    if not out:
        return None
    out["people_searched"] = len(rows)
    out["age_brackets"] = BRACKET_LABELS
    return out
