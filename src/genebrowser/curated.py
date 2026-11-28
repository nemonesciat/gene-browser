"""Curated trait engine.

Traits live in YAML files under ``genebrowser/data/traits``. Each trait declares one
rule. Supported rule types:

``genotype``      map an (unordered) genotype at one SNP to an outcome
``allele_count``  map 0 / 1 / 2 copies of an allele at one SNP to an outcome
``haplotype``     call a named Python handler (e.g. APOE) that combines SNPs

All alleles in curated YAML are written on the forward (+) strand of GRCh37, which is
the orientation 23andMe and AncestryDNA use in their raw files.
See CONTRIBUTING.md for the full schema.
"""

from __future__ import annotations

import re
from collections.abc import Callable
from dataclasses import dataclass, field
from importlib import resources
from pathlib import Path

import yaml

from .evidence import CATEGORIES, TIERS
from .genome import Genome
from .proxies import ProxyGenome

REQUIRED = ("id", "title", "category", "evidence", "rule", "description")


@dataclass
class Trait:
    id: str
    title: str
    category: str
    evidence: str
    description: str
    rule: dict
    genes: list[str] = field(default_factory=list)
    caveats: str = ""
    sensitive: bool = False
    references: list[dict] = field(default_factory=list)
    risk: dict | None = None  # {gwas_trait, outcome}: odds ratios looked up in the GWAS Catalog
    source: str = "built-in"  # "built-in", "custom" (added in the app) or "pack:<file>"

    @property
    def rsids(self) -> list[str]:
        r = self.rule
        if "rsid" in r:
            return [r["rsid"]]
        return list(r.get("rsids", []))


@dataclass
class TraitResult:
    trait: Trait
    status: str  # "called" | "no_data"
    label: str = ""
    summary: str = ""
    flag: str = "typical"  # typical | notable | info
    genotypes: dict[str, str] = field(default_factory=dict)
    proxies: dict[str, dict] = field(default_factory=dict)  # target rsid -> proxy details
    qc: dict | None = None  # false-positive assessment for the counted allele (qc.py)
    risk: dict | None = None  # relative odds from GWAS odds ratios (risk.py)


# ---- loading -----------------------------------------------------------------

def _validate(raw: dict, source: str) -> None:
    missing = [k for k in REQUIRED if k not in raw]
    if missing:
        raise ValueError(f"{source}: trait {raw.get('id', '?')} missing {missing}")
    if raw["category"] not in CATEGORIES:
        raise ValueError(f"{source}: {raw['id']} has unknown category {raw['category']!r}")
    if raw["evidence"] not in TIERS:
        raise ValueError(f"{source}: {raw['id']} has unknown evidence tier {raw['evidence']!r}")
    rtype = raw["rule"].get("type")
    if rtype not in ("genotype", "allele_count", "haplotype"):
        raise ValueError(f"{source}: {raw['id']} has unknown rule type {rtype!r}")
    if rtype == "haplotype" and raw["rule"].get("handler") not in HAPLOTYPE_HANDLERS:
        raise ValueError(f"{source}: {raw['id']} uses unknown handler")


def user_traits_dir() -> Path:
    """Traits added in the app or imported as packs (~/.genebrowser/traits)."""
    from . import store
    d = store.home() / "traits"
    d.mkdir(exist_ok=True)
    return d


def load_traits(extra_dirs: list[Path] | None = None, include_user: bool = True) -> list[Trait]:
    files: list[tuple[str, str, str]] = []
    pkg = resources.files("genebrowser") / "data" / "traits"
    for entry in sorted(pkg.iterdir(), key=lambda p: p.name):
        if entry.name.endswith((".yaml", ".yml")):
            files.append((entry.name, entry.read_text(encoding="utf-8"), "built-in"))
    dirs = list(extra_dirs or []) + ([user_traits_dir()] if include_user else [])
    for d in dirs:
        for p in sorted(Path(d).glob("*.y*ml")):
            src = "custom" if p.name == "custom.yaml" else f"pack:{p.stem}"
            files.append((str(p), p.read_text(encoding="utf-8"), src))

    traits: list[Trait] = []
    seen: set[str] = set()
    for name, text, src in files:
        for raw in yaml.safe_load(text) or []:
            try:
                _validate(raw, name)
            except ValueError:
                if src == "built-in":
                    raise
                continue  # a broken user file must never stop the app
            if raw["id"] in seen:
                if src == "built-in":
                    raise ValueError(f"{name}: duplicate trait id {raw['id']}")
                continue
            seen.add(raw["id"])
            fields = {k: raw[k] for k in raw if k in Trait.__dataclass_fields__ and k != "source"}
            traits.append(Trait(**fields, source=src))
    return traits


# ---- user-added traits ---------------------------------------------------------

_RSID = re.compile(r"^rs\d{1,10}$")
_ID = re.compile(r"^[a-z0-9_]{3,80}$")


def build_custom_trait(form: dict) -> dict:
    """Turn the app's 'create a trait' form into a validated trait dict (raises ValueError)."""
    title = (form.get("title") or "").strip()
    rsid = (form.get("rsid") or "").strip().lower()
    allele = (form.get("allele") or "").strip().upper()
    if not title or len(title) > 120:
        raise ValueError("Give the trait a title (up to 120 characters).")
    if not _RSID.match(rsid):
        raise ValueError("The SNP must be an rsID such as rs4988235.")
    if allele not in ("A", "C", "G", "T"):
        raise ValueError("The counted allele must be A, C, G or T (forward strand).")
    category = form.get("category") or "other"
    if category not in CATEGORIES:
        category = "other"
    evidence = form.get("evidence") or "C"
    if evidence not in TIERS:
        evidence = "C"
    slug = re.sub(r"[^a-z0-9]+", "_", title.lower()).strip("_")[:40]
    tid = form.get("id") or f"custom_{slug}_{rsid}"
    if not _ID.match(tid):
        raise ValueError("Invalid trait id.")
    notable = {int(x) for x in form.get("notable", [])}
    labels = form.get("labels") or {}
    defaults = [f"No copies of {allele}", f"One copy of {allele}", f"Two copies of {allele}"]
    outcomes = {}
    for n in (0, 1, 2):
        label = (labels.get(str(n)) or labels.get(n) or "").strip() or defaults[n]
        outcomes[n] = {"label": label[:160], "flag": "notable" if n in notable else "info"}
    raw = {
        "id": tid, "title": title, "category": category, "evidence": evidence,
        "genes": [g.strip() for g in (form.get("genes") or "").split(",") if g.strip()][:5],
        "description": (form.get("description") or "Added by you.").strip()[:3000],
        "caveats": (form.get("caveats") or "").strip()[:2000],
        "rule": {"type": "allele_count", "rsid": rsid, "allele": allele, "outcomes": outcomes},
        "references": [{"title": "Source", "url": u.strip()} for u in [form.get("url") or ""]
                       if u.strip().startswith(("https://", "http://"))],
    }
    _validate(raw, "form")
    return raw


def _read_yaml_list(path: Path) -> list[dict]:
    return (yaml.safe_load(path.read_text(encoding="utf-8")) or []) if path.exists() else []


def save_custom_trait(raw: dict) -> None:
    path = user_traits_dir() / "custom.yaml"
    items = [t for t in _read_yaml_list(path) if t.get("id") != raw["id"]] + [raw]
    path.write_text(yaml.safe_dump(items, sort_keys=False, allow_unicode=True), encoding="utf-8")


def delete_user_trait(tid: str) -> bool:
    changed = False
    for path in user_traits_dir().glob("*.y*ml"):
        items = _read_yaml_list(path)
        keep = [t for t in items if t.get("id") != tid]
        if len(keep) != len(items):
            changed = True
            if keep:
                path.write_text(yaml.safe_dump(keep, sort_keys=False, allow_unicode=True), encoding="utf-8")
            else:
                path.unlink()
    return changed


def import_trait_pack(name: str, text: str) -> int:
    """Validate a shared YAML trait file and save it as a pack. Returns traits imported."""
    stem = re.sub(r"[^a-zA-Z0-9_-]+", "_", Path(name).stem)[:40] or "pack"
    if stem == "custom":
        stem = "custom_pack"
    data = yaml.safe_load(text)
    if not isinstance(data, list) or not data:
        raise ValueError("A trait pack must be a YAML list of traits (see CONTRIBUTING.md).")
    builtin = {t.id for t in load_traits(include_user=False)}
    for raw in data:
        if not isinstance(raw, dict):
            raise ValueError("Every entry must be a trait mapping.")  # noqa: TRY004 - user input error
        _validate(raw, name)
        if raw["id"] in builtin:
            raise ValueError(f"Trait id {raw['id']} clashes with a built-in trait.")
        if raw["rule"].get("type") == "haplotype":
            raise ValueError("Packs can't use haplotype handlers (they run code).")
    (user_traits_dir() / f"{stem}.yaml").write_text(
        yaml.safe_dump(data, sort_keys=False, allow_unicode=True), encoding="utf-8")
    return len(data)


# ---- evaluation --------------------------------------------------------------

def _apply_outcome(result: TraitResult, outcome: dict | None) -> TraitResult:
    if not outcome:
        result.status = "no_data"
        result.summary = "Your genotype was read but isn't covered by this trait's rules."
        return result
    result.status = "called"
    result.label = outcome["label"]
    result.summary = outcome.get("summary", "")
    result.flag = outcome.get("flag", "typical")
    return result


def evaluate(trait: Trait, genome: Genome, use_proxies: bool = True,
             male: bool | None = None) -> TraitResult:
    res = TraitResult(trait=trait, status="no_data")
    if male is None and trait.rule.get("inheritance") == "x_linked":
        male = genome.stats()["inferred_chromosomal_sex"].startswith("XY")
    if use_proxies:
        genome = ProxyGenome(genome)
    for rsid in trait.rsids:
        call = genome.get(rsid)
        res.genotypes[rsid] = call.alleles if call and call.alleles else "no call"
    if use_proxies:
        res.proxies = genome.used

    rule = trait.rule
    rtype = rule["type"]

    if rtype == "haplotype":
        outcome_key = HAPLOTYPE_HANDLERS[rule["handler"]](genome)
        if outcome_key is None:
            res.summary = "One or more required markers are missing from your file."
            return res
        outcome = rule["outcomes"].get(outcome_key)
        res = _apply_outcome(res, outcome)
        res.genotypes["haplotype"] = outcome_key
        return res

    call = genome.get(rule["rsid"])
    if call is None or not call.is_snv:
        res.summary = "This marker isn't in your file (or wasn't called). Different chips test different SNPs."
        return res

    if rtype == "genotype":
        outcome = {"".join(sorted(k.upper())): v for k, v in rule["outcomes"].items()}.get(call.genotype)
        return _apply_outcome(res, outcome)

    # allele_count
    allele = rule["allele"].upper()
    inheritance = rule.get("inheritance", "autosomal")
    single_copy = inheritance == "mitochondrial" or (inheritance == "x_linked" and male)
    if single_copy:
        # One copy of the chromosome: chips often still print it as "AA" or "GG".
        if len(set(call.alleles)) > 1:
            res.summary = ("Your chip reported two different alleles here, which shouldn't happen "
                           "for a single-copy chromosome. Most likely a genotyping error.")
            return res
        count = 1 if allele in call.alleles else 0
        return _apply_outcome(res, rule.get("outcomes_hemizygous", {}).get(count))
    count = call.alleles.count(allele)
    if len(call.alleles) == 1:  # haploid call reported as a single letter
        count = 2 if count else 0
    return _apply_outcome(res, rule["outcomes"].get(count))


def evaluate_all(traits: list[Trait], genome: Genome, include_sensitive: bool = False,
                 use_proxies: bool = True):
    results, hidden = [], 0
    male = genome.stats()["inferred_chromosomal_sex"].startswith("XY")
    for t in traits:
        if t.sensitive and not include_sensitive:
            hidden += 1
            continue
        results.append(evaluate(t, genome, use_proxies, male))
    return results, hidden


# ---- haplotype handlers ------------------------------------------------------

def _apoe(genome: Genome) -> str | None:
    """APOE isoforms from rs429358 and rs7412 (forward strand).

    e2 = rs429358 T + rs7412 T;  e3 = T + C;  e4 = C + C.
    Unphased data: the rare e1 (C + T) is treated as e2/e4 being the far likelier pair.
    """
    a, b = genome.get("rs429358"), genome.get("rs7412")
    if not (a and b and a.is_snv and b.is_snv and len(a.alleles) == 2 and len(b.alleles) == 2):
        return None
    c112 = a.alleles.count("C")  # number of Arg112 alleles
    t158 = b.alleles.count("T")  # number of Cys158 alleles
    key = {
        (0, 0): "e3/e3", (0, 1): "e2/e3", (0, 2): "e2/e2",
        (1, 0): "e3/e4", (1, 1): "e2/e4", (2, 0): "e4/e4",
    }.get((c112, t158))
    return key


def _hfe(genome: Genome) -> str | None:
    """Common HFE genotypes from C282Y (rs1800562 A) and H63D (rs1799945 G)."""
    c, h = genome.get("rs1800562"), genome.get("rs1799945")
    if not (c and h and c.is_snv and h.is_snv):
        return None
    n_c, n_h = c.alleles.count("A"), h.alleles.count("G")
    if n_c >= 2:
        return "C282Y/C282Y"
    if n_c == 1 and n_h >= 1:
        return "C282Y/H63D"
    if n_c == 1:
        return "C282Y/-"
    if n_h >= 2:
        return "H63D/H63D"
    if n_h == 1:
        return "H63D/-"
    return "none"


def _mc1r(genome: Genome) -> str | None:
    """Count strong MC1R 'R' alleles: R151C (rs1805007 T), R160W (rs1805008 T), D294H (rs1805009 C)."""
    total, seen = 0, 0
    for rs, allele in (("rs1805007", "T"), ("rs1805008", "T"), ("rs1805009", "C")):
        c = genome.get(rs)
        if c is None or not c.is_snv:
            continue
        seen += 1
        total += c.alleles.count(allele) if len(c.alleles) == 2 else 2 * (allele in c.alleles)
    if seen < 2:
        return None
    return "0" if total == 0 else "1" if total == 1 else "2+"


HAPLOTYPE_HANDLERS: dict[str, Callable[[Genome], str | None]] = {
    "apoe": _apoe,
    "hfe": _hfe,
    "mc1r": _mc1r,
}
