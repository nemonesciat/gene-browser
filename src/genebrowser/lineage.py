"""Maternal (mtDNA) and paternal (Y) haplogroups from genotyping-chip data.

Reference data is downloaded on demand (``genebrowser db fetch lineage``):

* mtDNA: PhyloTree Build 17, rCRS-oriented, as packaged by the HaploGrep team
  (github.com/genepi/phylotree-rcrs-17, MIT licence). Phylogeny: van Oven & Kayser 2009.
* Y: the ISOGG 2016 SNP index and primary tree as curated in 23andMe's open-source yhaplo
  (github.com/23andMe/yhaplo). Yhaplo was developed by 23andMe, Inc.; its licence asks that
  this be acknowledged. Method inspired by Poznik 2016, but much simpler.

Chips test only a few hundred mtDNA and a few thousand Y positions, so results are a
broad branch (e.g. "H1" or "R1b1a2"), not the fine-grained result sequencing would give.
"""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from functools import lru_cache
from pathlib import Path

from . import store
from .genome import Genome

PHYLOTREE = "https://raw.githubusercontent.com/genepi/phylotree-rcrs-17/main/src/"
YHAPLO = "https://raw.githubusercontent.com/23andMe/yhaplo/master/yhaplo/data/"
FILES = {
    "tree.xml": PHYLOTREE + "tree.xml",
    "weights.txt": PHYLOTREE + "weights.txt",
    "rcrs.fasta": PHYLOTREE + "rcrs.fasta",
    "isogg.txt": YHAPLO + "variants/isogg.2016.01.04.txt",
    "isogg.correct.mutation.txt": YHAPLO + "variants/isogg.correct.mutation.txt",
    "isogg.correct.position.txt": YHAPLO + "variants/isogg.correct.position.txt",
    "isogg.correct.name.txt": YHAPLO + "variants/isogg.correct.name.txt",
    "isogg.omit.bad.txt": YHAPLO + "variants/isogg.omit.bad.txt",
    "isogg.omit.bad.23andMe.txt": YHAPLO + "variants/isogg.omit.bad.23andMe.txt",
    "isogg.omit.branch.conflict.txt": YHAPLO + "variants/isogg.omit.branch.conflict.txt",
    "isogg.multiallelic.txt": YHAPLO + "variants/isogg.multiallelic.txt",
    "ytree.nwk": YHAPLO + "tree/y.tree.primary.2016.01.04.nwk",
    # Branch ages (CC BY 4.0) for timelines and "your place in the human tree"
    "yfull_ytree.json": "https://raw.githubusercontent.com/YFullTeam/YTree/master/current_tree.json",
    "yfull_mtree.json": "https://raw.githubusercontent.com/YFullTeam/MTree/master/mtree/current_mtree.json",
}
LICENSE = ("PhyloTree 17 (van Oven & Kayser 2009) via genepi/phylotree-rcrs-17, MIT; "
           "ISOGG 2016 Y tree via 23andMe yhaplo (Yhaplo software developed by 23andMe, Inc.); "
           "branch ages from YFull YTree / MTree, CC BY 4.0")


def data_dir() -> Path:
    d = store.home() / "lineage"
    d.mkdir(exist_ok=True)
    return d


def available() -> bool:
    return all((data_dir() / f).exists() for f in FILES)


def fetch() -> int:
    from .sources import download
    for name, url in FILES.items():
        download(url, data_dir() / name, quiet=True)
    con = store.connect()
    store.record_source(con, "lineage", len(FILES), "PhyloTree 17 + ISOGG 2016", LICENSE)
    con.close()
    _mt_tree.cache_clear()
    _y_index.cache_clear()
    from . import lineage_ages
    lineage_ages._index.cache_clear()
    return len(FILES)


# =============================================================================
# mtDNA
# =============================================================================

_POLY = re.compile(r"^(\d+)([ACGT])$")


@lru_cache(maxsize=1)
def _mt_tree():
    d = data_dir()
    rcrs = "".join(line.strip() for line in (d / "rcrs.fasta").read_text().splitlines()[1:])
    weights = {}
    for line in (d / "weights.txt").read_text().splitlines():
        parts = line.split("\t")
        m = _POLY.match(parts[0]) if parts else None
        if m and len(parts) > 1:
            weights[(int(m.group(1)), m.group(2))] = float(parts[1])
    nodes = []  # (name, path, profile{pos: base})

    def walk(elem, path, profile):
        for h in elem.findall("haplogroup"):
            prof = dict(profile)
            det = h.find("details")
            for p in (det.findall("poly") if det is not None else []):
                m = _POLY.match((p.text or "").strip())
                if not m:
                    continue  # indels, heteroplasmies, unstable sites: not on chips anyway
                pos, base = int(m.group(1)), m.group(2)
                if rcrs[pos - 1] == base:
                    prof.pop(pos, None)
                else:
                    prof[pos] = base
            name = h.get("name")
            nodes.append((name, path + (name,), prof))
            walk(h, path + (name,), prof)

    walk(ET.parse(d / "tree.xml").getroot(), (), {})
    return rcrs, weights, nodes


def call_mt(genome: Genome) -> dict | None:
    if not available():
        return None
    rcrs, weights, nodes = _mt_tree()
    tested: dict[int, str] = {}
    odd = 0
    for c in genome.calls.values():
        if c.chrom != "MT" or not c.is_snv or c.pos > len(rcrs):
            continue
        if len(set(c.alleles)) != 1:
            continue  # heteroplasmy or noise
        base = c.alleles[0]
        tested[c.pos] = base
        odd += base != rcrs[c.pos - 1] and not any(
            prof.get(c.pos) == base for _n, _p, prof in nodes[:: max(1, len(nodes) // 400)])
    if len(tested) < 20:
        return {"status": "too_few_markers", "tested": len(tested)}

    sample = {p: b for p, b in tested.items() if b != rcrs[p - 1]}
    w = lambda p, b: weights.get((p, b), 1.0)
    sample_w = sum(w(p, b) for p, b in sample.items()) or 1e-9

    scored = []
    for name, path, prof in nodes:
        expected = {p: b for p, b in prof.items() if p in tested}
        exp_w = sum(w(p, b) for p, b in expected.items())
        found = {p: b for p, b in expected.items() if tested[p] == b}
        found_w = sum(w(p, b) for p, b in found.items())
        q = 0.5 * ((found_w / exp_w if exp_w else 1.0) + found_w / sample_w) if sample else (
            1.0 if not expected else 0.0)
        scored.append((q, len(path), name, path, expected, found))
    # Best fit first; among equally good fits prefer the one explained by more markers, then
    # the shallowest branch (deeper branches whose defining sites the chip doesn't test are
    # not evidence).
    scored.sort(key=lambda s: (-s[0], -len(s[5]), s[1]))
    trunk = _trunk(nodes)
    q, _depth, _name, _path, expected, found = scored[0]

    # Equally good fits (same quality, same number of matching markers) are genuinely
    # ambiguous, e.g. when the only informative mutation arose independently on two
    # branches. Report their shared ancestor and list the candidates.
    ties = [s for s in scored if s[0] == q and len(s[5]) == len(found)]
    lineages = {s[2]: _real_lineage(s[3], trunk) for s in ties}
    candidates = [n for n in lineages
                  if not any(m != n and m in lineages[n] for m in lineages)][:6]
    common = _common_prefix([lineages[c] for c in candidates])
    name = common[-1] if len(candidates) > 1 and common else candidates[0]
    lineage = common if len(candidates) > 1 else lineages[name]

    missing = sorted(f"{p}{b}" for p, b in expected.items() if tested[p] != b)
    extra = sorted(f"{p}{b}" for p, b in sample.items() if expected.get(p) != b)
    return {
        "status": "ok",
        "haplogroup": name,
        "candidates": candidates if len(candidates) > 1 else [],
        "quality": round(q, 3),
        "tested": len(tested),
        "informative": len(expected),
        "found": sorted(f"{p}{b}" for p, b in found.items()),
        "missing": missing,
        "extra": extra,
        "lineage": lineage,
        "alternatives": [{"haplogroup": s[2], "quality": round(s[0], 3)}
                         for s in scored if s[2] not in candidates][:5],
        "major": _mt_major(name),
        "unexpected_alleles": odd,
        "confidence": _confidence(len(found), q),
    }


def _trunk(nodes) -> list[str]:
    """Real ancestors of rCRS, nearest first. In the rCRS-rooted tree they appear as the
    path towards L0, minus L0 itself (L0 is a sister of everything else)."""
    for name, path, _prof in nodes:
        if name == "L0":
            return list(path[:-1])
    return []


def _real_lineage(path: tuple[str, ...], trunk: list[str]) -> list[str]:
    """Convert an rCRS-rooted path into root -> haplogroup order (mt-MRCA first)."""
    tset = set(trunk)
    k = -1
    for i, n in enumerate(path):
        if n in tset:
            k = i
        else:
            break
    if k < 0:
        return list(path)
    branch = path[k]
    up = list(reversed(trunk[trunk.index(branch):]))
    return up + list(path[k + 1:])


def _common_prefix(seqs: list[list[str]]) -> list[str]:
    out = []
    for items in zip(*seqs):
        if all(x == items[0] for x in items):
            out.append(items[0])
        else:
            break
    return out


def _confidence(n_found: int, quality: float) -> str:
    if quality < 0.8:
        return "low"
    return "high" if n_found >= 5 else "moderate" if n_found >= 2 else "low"


def _mt_major(name: str) -> str:
    for prefix in ("L0", "L1", "L2", "L3", "L4", "L5", "L6", "HV", "JT", "pre-HV"):
        if name.startswith(prefix):
            return prefix
    m = re.match(r"[A-Z]", name)
    return m.group(0) if m else name


# =============================================================================
# Y chromosome
# =============================================================================

_MUT = re.compile(r"^([ACGT])->([ACGT])$")


def _read_isogg_table(path: Path) -> list[tuple[str, str, int, str]]:
    rows = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip() or line.startswith(("#", "incorrect_name")):
            continue
        parts = line.split()
        if len(parts) >= 4 and parts[2].isdigit():
            rows.append((parts[0], parts[1], int(parts[2]), parts[3]))
    return rows


@lru_cache(maxsize=1)
def _y_index():
    d = data_dir()
    omit = {r[0] for f in ("isogg.omit.bad.txt", "isogg.omit.bad.23andMe.txt",
                           "isogg.omit.branch.conflict.txt") for r in _read_isogg_table(d / f)}
    multi = {int(x) for x in (d / "isogg.multiallelic.txt").read_text().split() if x.isdigit()}
    fixes = {r[0]: r for f in ("isogg.correct.mutation.txt", "isogg.correct.position.txt")
             for r in _read_isogg_table(d / f)}
    renames = {}
    for line in (d / "isogg.correct.name.txt").read_text().splitlines()[1:]:
        p = line.split()
        if len(p) >= 5:
            renames[p[0]] = (p[1], p[2], int(p[3]), p[4])

    snps = []  # (name, haplogroup, pos, anc, der, rsid)
    for i, line in enumerate((d / "isogg.txt").read_text(encoding="utf-8", errors="replace").splitlines()):
        if i == 0:
            continue
        cols = [c.strip() for c in line.split("\t")]
        if len(cols) < 6:
            continue
        name, hg, _other, rsid, pos, mut = cols[:6]
        hg = hg.replace("(Notes)", "").replace("~", "").strip()
        if name in renames:
            name, hg, pos_i, mut = renames[name]
            pos = str(pos_i)
        if name in fixes:
            _n, hg, pos_i, mut = fixes[name]
            pos = str(pos_i)
        m = _MUT.match(mut.replace(" ", ""))
        if not m or not pos.isdigit() or name in omit or int(pos) in multi or not hg:
            continue
        snps.append((name, hg, int(pos), m.group(1), m.group(2), rsid if rsid.startswith("rs") else ""))

    # Primary tree (major branches, e.g. R -> P1 -> P -> K2b -> K2 -> K -> IJK ...).
    parent = _parse_newick_parents((d / "ytree.nwk").read_text().strip().rstrip(";"))
    return snps, parent


def _parse_newick_parents(nwk: str) -> dict[str, str]:
    parent: dict[str, str] = {}
    pos = 0

    def node() -> str:
        nonlocal pos
        children = []
        if nwk[pos] == "(":
            pos += 1
            while True:
                children.append(node())
                if nwk[pos] == ",":
                    pos += 1
                    continue
                if nwk[pos] == ")":
                    pos += 1
                    break
        start = pos
        while pos < len(nwk) and nwk[pos] not in ",()":
            pos += 1
        label = nwk[start:pos].split("/")[0] or f"_anon{start}"
        for c in children:
            parent[c] = label
        return label

    node()
    return parent


_LAST_LEVEL = re.compile(r"(?:[0-9]+|[a-z])$")


def _y_ancestors(hg: str, parent: dict[str, str]) -> list[str]:
    """Haplogroup and all ancestors, deepest first.

    ISOGG long-form names alternate digits and letters, one level each
    (R1b1a2 -> R1b1a -> R1b1 -> R1b -> R1 -> R); above that the primary tree takes over
    (R -> P1 -> P -> K2b -> ...).
    """
    out = [hg]
    name = hg
    while name not in parent and _LAST_LEVEL.search(name) and len(name) > 1:
        name = _LAST_LEVEL.sub("", name)
        out.append(name)
    while name in parent:
        name = parent[name]
        if not name.startswith("_anon"):
            out.append(name)
    return list(dict.fromkeys(out))


def call_y(genome: Genome) -> dict | None:
    if not available():
        return None
    snps, parent = _y_index()
    derived: dict[str, list[str]] = {}
    ancestral: dict[str, list[str]] = {}
    tested = 0
    for name, hg, pos, anc, der, rsid in snps:
        c = genome.get(rsid) if rsid else None
        if c is None or c.chrom != "Y":
            c = genome.by_position.get(("Y", pos))
        if c is None or not c.is_snv or len(set(c.alleles)) != 1:
            continue
        a = c.alleles[0]
        if a == der:
            derived.setdefault(hg, []).append(name)
        elif a == anc:
            ancestral.setdefault(hg, []).append(name)
        else:
            continue
        tested += 1
    if tested < 20 or not derived:
        return {"status": "too_few_markers", "tested": tested}

    best = None
    for hg in derived:
        path = _y_ancestors(hg, parent)
        support = sum(len(derived.get(n, [])) for n in path)
        conflict = sum(len(ancestral.get(n, [])) for n in path)
        score = support - 2 * conflict
        key = (score, len(path), len(hg))
        if best is None or key > best[0]:
            best = (key, hg, path, support, conflict)
    _key, hg, path, support, conflict = best
    short = derived[hg][0] if derived.get(hg) else ""
    return {
        "status": "ok",
        "haplogroup": hg,
        "short_name": f"{_y_major(hg)}-{short}" if short else hg,
        "tested": tested,
        "supporting_snps": support,
        "conflicting_snps": conflict,
        "defining_snps": derived.get(hg, [])[:12],
        "lineage": list(reversed(path)),
        "major": _y_major(hg),
        "confidence": "high" if support >= 20 and conflict <= max(2, support // 20) else
                      "moderate" if support >= 5 else "low",
    }


def _y_major(hg: str) -> str:
    m = re.match(r"A00|A0|A1|[A-Z]", hg)
    return m.group(0) if m else hg
