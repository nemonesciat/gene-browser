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
import re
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
TOP_GROUP_LIST = 14      # groups listed as ways in to a group page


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
        groups: dict[str, int] = {}
        for h in hits:
            countries[h["country"]] = countries.get(h["country"], 0) + 1
            groups[h["group"]] = groups.get(h["group"], 0) + 1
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
            "by_group": sorted(groups.items(), key=lambda kv: -kv[1])[:TOP_GROUP_LIST],
            "groups_total": len(groups),
            "places": _places(hits, deepest),
        }
    if not out:
        return None
    out["people_searched"] = len(rows)
    out["age_brackets"] = BRACKET_LABELS
    return out


# ---- one archaeological group, close up --------------------------------------------------
#
# The matches above name a group — "Hungary_MN_AVK" — and the glossary explains the label.
# This answers the next question: who were these people as a set? How many of them have been
# sequenced, over what span of time, which maternal and paternal lines ran through them, and
# which of them meet your own two lines.

GROUP_PEOPLE = 80        # individuals listed in full on a group page
NEAR_DEGREES = 2.0       # how close another group has to be found to count as a neighbour
NEAR_YEARS = 2_000
TOP_NEIGHBOURS = 8
TOP_HAPLOGROUPS = 10

_MT_BASAL = re.compile(r"^[A-Z]+")
_Y_BASAL = re.compile(r"^[A-Z]+[0-9]*")


def _basal(name: str, y: bool = False) -> str:
    """The coarse clade a haplogroup name belongs to.

    The two trees are named differently: mitochondrial clades are letters with the detail in
    the digits that follow (H1a1 sits inside H), while the ISOGG Y names put the first major
    split in the first digit (R1 and R2 are not one group).
    """
    m = (_Y_BASAL if y else _MT_BASAL).match(name)
    return m.group(0) if m else name


def _counts(values) -> list[list]:
    tally: dict[str, int] = {}
    for v in values:
        tally[v] = tally.get(v, 0) + 1
    return [[k, n] for k, n in sorted(tally.items(), key=lambda kv: (-kv[1], kv[0]))]


def _neighbours(label: str, members: list[list], rows: list[list]) -> list[list]:
    """Other groups whose people were found nearby, at a comparable time.

    Deliberately geographic rather than typological: the AADR label already carries the
    culture, and what a reader usually wants to know is who else was there.
    """
    spots = {(r[3], r[4]) for r in members}
    # Ages are years before present, so the youngest member gives the lower bound.
    youngest = min(r[5] for r in members) - NEAR_YEARS
    oldest = max(r[5] for r in members) + NEAR_YEARS
    tally: dict[str, int] = {}
    for r in rows:
        if r[1] == label or not (youngest <= r[5] <= oldest):
            continue
        if any(abs(r[3] - la) <= NEAR_DEGREES and abs(r[4] - ln) <= NEAR_DEGREES for la, ln in spots):
            tally[r[1]] = tally.get(r[1], 0) + 1
    return [[k, n] for k, n in sorted(tally.items(), key=lambda kv: -kv[1])[:TOP_NEIGHBOURS]]


def group(label: str, mt_lineage: list[str] | None = None,
          y_lineage: list[str] | None = None) -> dict | None:
    """Everything the annotation table knows about one archaeological group."""
    rows = people()
    if rows is None:
        return None
    members = [r for r in rows if r[1] == label]
    if not members:
        return None
    paths = _mt_paths() if mt_lineage else {}
    listed, shares = [], {"mt": [], "y": []}
    for pid, _g, country, lat, lon, years, mt_hg, y_hg in members:
        person = {"id": pid, "country": country, "lat": lat, "lon": lon, "years": years,
                  "mt": mt_hg, "y": y_hg}
        if mt_hg and mt_lineage:
            m = _match_mt(mt_hg, mt_lineage, paths)
            if m:
                person["shares_mt"] = m[0]
                shares["mt"].append((m[1], m[0], pid))
        if y_hg and y_lineage:
            m = _match_y(y_hg, y_lineage)
            if m:
                person["shares_y"] = m[0]
                shares["y"].append((m[1], m[0], pid))
        listed.append(person)
    listed.sort(key=lambda p: -p["years"])
    yours = {}
    for kind in ("mt", "y"):
        hit = shares[kind]
        if not hit:
            continue
        # Everyone with a published haplogroup shares *something* with you, often a node tens
        # of thousands of years old, so the number that matters is the one on the closest
        # branch — and each person is marked with which of the two they are.
        best = max(h[0] for h in hit)
        close = {h[2] for h in hit if h[0] == best}
        yours[kind] = {"n": len(hit), "closest_branch": next(h[1] for h in hit if h[0] == best),
                       "closest_n": len(close)}
        for person in listed:
            if person["id"] in close:
                person["close_" + kind] = True
    years = [r[5] for r in members]
    out = {
        "label": label,
        "n": len(members),
        "oldest": max(years),
        "newest": min(years),
        "with_mt": sum(1 for r in members if r[6]),
        "with_y": sum(1 for r in members if r[7]),
        "by_country": _counts(r[2] for r in members),
        "mt_basal": _counts(_basal(r[6]) for r in members if r[6])[:TOP_HAPLOGROUPS],
        "y_basal": _counts(_basal(r[7], y=True) for r in members if r[7])[:TOP_HAPLOGROUPS],
        "mt_full": _counts(r[6] for r in members if r[6])[:TOP_HAPLOGROUPS],
        "y_full": _counts(r[7] for r in members if r[7])[:TOP_HAPLOGROUPS],
        "places": [{"lat": la, "lon": lo, "country": c, "n": n} for (la, lo, c), n in
                   sorted(_tally_places(members).items(), key=lambda kv: -kv[1])],
        "people": listed[:GROUP_PEOPLE],
        "shown": min(len(listed), GROUP_PEOPLE),
        "neighbours": _neighbours(label, members, rows),
        "yours": yours,
    }
    try:
        from . import glossary
        out["about"] = glossary.describe_group(label)
    except Exception:  # noqa: BLE001 - the decoded label is decoration, not the page
        out["about"] = None
    return out


def _tally_places(members: list[list]) -> dict[tuple, int]:
    spots: dict[tuple, int] = {}
    for r in members:
        key = (r[3], r[4], r[2])
        spots[key] = spots.get(key, 0) + 1
    return spots


# ---- the whole set, as something to browse ------------------------------------------------
#
# 14,710 people in 3,056 groups. The pages above only ever show the groups your own two lines
# happen to touch; this is the index to the rest, so the set can be read as a catalogue of
# ancient peoples rather than only as a list of your matches.

@lru_cache(maxsize=1)
def catalogue() -> list[dict] | None:
    rows = people()
    if rows is None:
        return None
    try:
        from . import glossary
    except Exception:  # noqa: BLE001 - decoding is decoration
        glossary = None
    by_label: dict[str, dict] = {}
    for _pid, label, country, lat, lon, years, mt_hg, y_hg in rows:
        g = by_label.get(label)
        if g is None:
            g = by_label[label] = {"label": label, "n": 0, "oldest": 0, "newest": 10 ** 9,
                                   "lat": lat, "lon": lon, "mt": 0, "y": 0, "_countries": {}}
        g["n"] += 1
        g["oldest"] = max(g["oldest"], years)
        g["newest"] = min(g["newest"], years)
        g["mt"] += 1 if mt_hg else 0
        g["y"] += 1 if y_hg else 0
        g["_countries"][country] = g["_countries"].get(country, 0) + 1
    out = []
    for g in by_label.values():
        countries = sorted(g.pop("_countries").items(), key=lambda kv: -kv[1])
        g["country"] = countries[0][0]
        g["countries"] = len(countries)
        d = glossary.describe_group(g["label"]) if glossary else None
        g["place"] = d["place"] if d else g["label"].split("_")[0]
        g["period"] = d["period"] if d else ""
        g["culture"] = d["culture"] if d else ""
        g["phase"] = d.get("phase", "") if d else ""
        g["explained"] = bool(d and d["text"])
        out.append(g)
    out.sort(key=lambda g: -g["n"])
    return out
