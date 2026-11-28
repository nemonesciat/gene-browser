"""Carrier status: what a pathogenic ClinVar match means given how the condition is inherited.

For each pathogenic / likely pathogenic match, every linked condition gets its mode of
inheritance from HPO (by OMIM / Orphanet ID; gene-level fallback). The headline is chosen in
this order, because it changes the meaning most:

  recessive (autosomal) + 1 copy      -> carrier: usually no effect on you; matters for children
  recessive + 2 copies                -> would be expected to cause the condition (often a chip error)
  recessive + 2 different variants    -> possible compound heterozygote (phase unknown)
  dominant (autosomal or X)           -> one copy may be enough; penetrance varies
  X-linked recessive, one X           -> hemizygous: full effect expected
  X-linked recessive, two X           -> carrier
  mitochondrial                       -> maternal; heteroplasmy unknown
"""

from __future__ import annotations

import sqlite3
from dataclasses import asdict, dataclass, field

PRIORITY = ["recessive", "x_recessive", "x_linked", "dominant", "x_dominant", "mitochondrial"]

MODE_LABEL = {
    "recessive": "Autosomal recessive",
    "dominant": "Autosomal dominant",
    "x_recessive": "X-linked recessive",
    "x_linked": "X-linked",
    "x_dominant": "X-linked dominant",
    "mitochondrial": "Mitochondrial",
    "y_linked": "Y-linked",
    "unknown": "Inheritance not recorded",
}


@dataclass
class Condition:
    name: str
    modes: list[str]
    incomplete_penetrance: bool = False


@dataclass
class CarrierFinding:
    gene: str
    rsids: list[str]
    status: str  # carrier | two_copies | two_variants | dominant | hemizygous | mitochondrial | unknown
    headline: str
    meaning: str
    mode: str
    copies: int
    conditions: list[Condition] = field(default_factory=list)
    qc: dict | None = None
    significance: str = ""
    stars: int = 0

    def to_dict(self) -> dict:
        return asdict(self)


def _conditions(con: sqlite3.Connection, rsid: str, alt: str, gene: str) -> list[Condition]:
    row = con.execute("SELECT phenotypes, disease_ids FROM clinvar WHERE rsid=? AND alt=? "
                      "ORDER BY stars DESC LIMIT 1", (rsid, alt)).fetchone()
    if not row:
        return []
    names = (row["phenotypes"] or "").split("|")
    ids = (row["disease_ids"] or "").split("|") if row["disease_ids"] else [""] * len(names)
    out: list[Condition] = []
    for i, name in enumerate(names):
        if not name or name.lower() in ("not provided", "not specified", "see cases"):
            continue
        modes, inc = set(), False
        for did in (ids[i] if i < len(ids) else "").split(","):
            if not did:
                continue
            r = con.execute("SELECT modes, incomplete_penetrance FROM disease_inheritance "
                            "WHERE disease_id=?", (did,)).fetchone()
            if r:
                modes.update(r["modes"].split(","))
                inc = inc or bool(r["incomplete_penetrance"])
        out.append(Condition(name, sorted(modes, key=lambda m: PRIORITY.index(m) if m in PRIORITY else 99), inc))
    if not any(c.modes for c in out) and gene:
        # Gene-level fallback: inheritance of any disease linked to the gene.
        modes = set()
        for g in gene.split("; "):
            for (m,) in con.execute("SELECT d.modes FROM gene_disease g JOIN disease_inheritance d "
                                    "USING(disease_id) WHERE g.gene=?", (g,)):
                modes.update(m.split(","))
        if modes and out:
            out[0].modes = sorted(modes, key=lambda m: PRIORITY.index(m) if m in PRIORITY else 99)
    return out


_WEAK = ("susceptibility", "quantitative trait", "modifier", "related disorder", "protection against",
         "resistance to", "response to", "complications")


def _rank_conditions(conds: list[Condition], mode: str) -> list[str]:
    """Names to headline: conditions with the headline mode, real diseases before
    'susceptibility to ...' style entries."""
    pool = [c for c in conds if mode in c.modes] or conds
    return [c.name for c in sorted(pool, key=lambda c: (any(w in c.name.lower() for w in _WEAK),
                                                        len(c.modes) > 1))]


def _headline_mode(conditions: list[Condition]) -> str:
    modes = {m for c in conditions for m in c.modes}
    for m in PRIORITY:
        if m in modes:
            return m
    return "unknown"


def classify(clinvar_hits: list, con: sqlite3.Connection, male: bool) -> list[CarrierFinding]:
    hits = [h for h in clinvar_hits if "pathogenic" in h.significance.lower()]
    by_gene: dict[str, list] = {}
    for h in hits:
        by_gene.setdefault(h.gene or h.rsid, []).append(h)

    out: list[CarrierFinding] = []
    for gene, group in by_gene.items():
        credible = [h for h in group if not h.qc or h.qc["level"] != "probable_false_positive"]
        for h in group:
            conds = _conditions(con, h.rsid, h.alt, h.gene)
            chrom = (con.execute("SELECT chrom FROM clinvar WHERE rsid=? LIMIT 1", (h.rsid,)).fetchone()
                     or {"chrom": ""})["chrom"]
            # A variant in mtDNA is mitochondrial, whatever nuclear forms the condition also has.
            mode = "mitochondrial" if chrom == "MT" else _headline_mode(conds)
            named = _rank_conditions(conds, mode)
            what = ", ".join(named[:3]) or "the listed condition"
            on_x = mode.startswith("x_") or mode == "x_linked"
            if mode in ("recessive",) or (on_x and mode != "x_dominant" and not male):
                if h.copies >= 2:
                    status, head = "two_copies", f"Two copies: {what}"
                    meaning = ("Two copies of a recessive variant would usually cause the condition. If you "
                               "don't have it, a chip error is the likeliest explanation. Confirm clinically.")
                elif len(credible) >= 2 and h in credible:
                    status, head = "two_variants", f"Two different variants in {gene}"
                    meaning = ("You carry two different pathogenic variants in this gene. If they are on "
                               "different copies (compound heterozygous) they can act like two copies; if on "
                               "the same copy you are simply a carrier. Chips can't tell which. Confirm clinically.")
                else:
                    status, head = "carrier", f"Carrier: {what}"
                    meaning = ("One copy of a recessive variant. Carriers usually have no symptoms. If a "
                               "partner carries a variant in the same gene, each child has a 1 in 4 chance "
                               "of inheriting two copies.")
            elif on_x and male:
                status, head = "hemizygous", f"On your single X: {what}"
                meaning = ("With one X chromosome there is no second copy to compensate, so an X-linked "
                           "variant usually has its full effect. Confirm clinically.")
            elif mode in ("dominant", "x_dominant"):
                status, head = "dominant", f"Dominant: {what}"
                inc = any(c.incomplete_penetrance for c in conds if mode in c.modes)
                meaning = ("One copy can be enough to raise risk or cause the condition"
                           + (", though many carriers never develop it (incomplete penetrance)" if inc else
                              "; how often it does (penetrance) varies by variant")
                           + ". Confirm clinically before drawing conclusions.")
            elif mode == "mitochondrial":
                status, head = "mitochondrial", f"Mitochondrial: {what}"
                meaning = ("Inherited from your mother. Chips can't measure what fraction of your "
                           "mitochondria carry it (heteroplasmy), which strongly affects severity.")
            else:
                status, head = "unknown", f"{what}"
                meaning = "No inheritance pattern is recorded for this condition."
            out.append(CarrierFinding(
                gene=gene, rsids=[h.rsid], status=status, headline=head, meaning=meaning, mode=mode,
                copies=h.copies, conditions=conds, qc=h.qc, significance=h.significance, stars=h.stars))
    order = {"two_copies": 0, "two_variants": 1, "hemizygous": 2, "dominant": 3, "carrier": 4,
             "mitochondrial": 5, "unknown": 6}
    qrank = {"plausible": 0, "possible_false_positive": 1, "probable_false_positive": 2}
    out.sort(key=lambda f: (qrank.get((f.qc or {}).get("level", "plausible"), 0), order[f.status], f.gene))
    return out
