"""Visible traits: the evidence behind the appearance variants you carry.

Anyone reading this already knows what colour their own eyes are, so predicting it would be
a parlour trick. What a DNA file can actually add is the evidence underneath: which allele a
study counted, what it was associated with, how strong that association was, and in whom.

So this module reports associations and never verdicts. Two things are joined for each
variant:

* **What the GWAS Catalog records** - the reported trait, the allele the study counted, the
  p-value, the effect size and the publication. These rows are quoted, not interpreted, and
  they are what makes a statement like "this allele was associated with freckling" checkable
  rather than assertive.
* **A note on the gene** - for the few variants where the mechanism and the population
  distribution are textbook knowledge, a short description and a frequency table from
  1000 Genomes. The note explains what the gene does; it deliberately does not say what the
  reader looks like.

Nothing here is combined into a single call. Published composite predictors exist for
pigmentation (HIrisPlex and its relatives) and they work reasonably well, but a single
number hides both its confidence interval and the cohorts it was fitted on, which are
overwhelmingly European. A reader is better served by the rows the number was built from.
"""

from __future__ import annotations

import json
from functools import lru_cache
from importlib import resources

from .genome import Genome

# ---- the sections of the page ---------------------------------------------------------
# Each section names the GWAS Catalog traits it gathers. The names are matched exactly
# against the catalogue's mapped trait, so a section can never quietly widen: adding a
# trait here is a deliberate edit.

SECTIONS: list[dict] = [
    {
        "id": "eye",
        "name": "Eye colour",
        "blurb": "Iris colour is unusual among human traits in that one variant dominates the "
                 "signal in Europeans and almost nothing is known about the rest of the world "
                 "to the same depth.",
        "traits": ["eye color", "eye colour measurement"],
    },
    {
        "id": "hair",
        "name": "Hair colour",
        "blurb": "Hair colour has more contributing genes than eye colour and they interact, "
                 "which is why single markers explain so much less of it.",
        "traits": ["hair color", "strand of hair color", "cutaneous melanoma, hair color"],
    },
    {
        "id": "skin",
        "name": "Skin tone",
        "blurb": "The largest-effect variants here are also among the most strongly selected "
                 "in the human genome, and different populations arrived at lighter skin "
                 "through different genes.",
        "traits": ["skin pigmentation", "facial pigmentation", "Abnormal skin pigmentation"],
    },
    {
        "id": "sun",
        "name": "Sun response & freckling",
        "blurb": "How skin answers ultraviolet light - burning, tanning, freckling, moles - is "
                 "measured separately from its baseline colour, and partly different variants "
                 "turn up.",
        "traits": ["skin sensitivity to sun", "sunburn", "freckles",
                   "cutaneous melanoma, nevus count", "nevus count"],
    },
    {
        "id": "form",
        "name": "Hair form & growth",
        "blurb": "Whether hair is straight or curly, fine or coarse, is a different biology "
                 "from its colour: it is about the shape of the follicle.",
        "traits": ["strand of hair shape", "hair morphology", "coat/hair morphology trait",
                   "facial hair thickness"],
    },
    {
        "id": "bald",
        "name": "Hair loss",
        "blurb": "Pattern hair loss is among the most heritable common human traits, and the "
                 "UK Biobank scans of it are some of the largest ever run on an appearance "
                 "trait - which is why this section has the most rows.",
        "traits": ["balding measurement", "androgenetic alopecia",
                   "balding measurement, androgenetic alopecia"],
    },
    {
        "id": "face",
        "name": "Face shape",
        "blurb": "Face shape studies measure distances and curvatures between landmarks, so an "
                 "association here is with a millimetre-scale coordinate, not with a "
                 "recognisable feature.",
        "traits": ["facial morphology trait", "nose morphology trait", "lip morphology trait",
                   "outer ear morphology trait", "chin morphology trait, lip morphology trait",
                   "facial morphology"],
    },
    {
        "id": "ageing",
        "name": "Skin ageing",
        "blurb": "Sun exposure and smoking dominate these traits; the genetic component that "
                 "has been mapped is small.",
        "traits": ["Facial wrinkling"],
    },
]

SECTION_TRAITS: dict[str, str] = {t: s["id"] for s in SECTIONS for t in s["traits"]}

# ---- notes on the variants whose mechanism is textbook --------------------------------
# ``aa`` is an assertion, not decoration: scripts/build_appearance.py checks each one
# against Ensembl's VEP output, so a strand flip in this file fails the build loudly.

NOTES: list[dict] = [
    {
        "rsid": "rs12913832", "gene": "HERC2", "aka": "", "tier": "A",
        "note": "Sits in an enhancer about 21,000 bases upstream of OCA2 and changes how "
                "strongly that pigment gene is switched on in the iris. It is the strongest "
                "single eye-colour signal ever found in Europeans. Because the G allele is "
                "uncommon outside Europe and western Asia, the same genotype carries much "
                "less information elsewhere.",
    },
    {
        "rsid": "rs1129038", "gene": "HERC2", "aka": "", "tier": "B",
        "note": "A second HERC2 marker a few thousand bases from the one above and inherited "
                "with it almost every time, so it mostly confirms the same signal rather than "
                "adding a new one. It is here because studies report both, and seeing them "
                "agree is a useful check that neither was miscalled.",
    },
    {
        "rsid": "rs1426654", "gene": "SLC24A5", "aka": "A111T", "aa": {"A": "T"}, "tier": "A",
        "note": "SLC24A5 moves calcium in and out of the melanosome, the compartment where "
                "melanin is made. Lamason and colleagues (Science, 2005) estimated that this "
                "one substitution accounts for roughly a quarter to a third of the difference "
                "in skin melanin index between Europeans and Africans - the largest effect "
                "known for any common pigmentation variant. A later South Asian study put the "
                "variation it explains in that population at about 27%.",
    },
    {
        "rsid": "rs16891982", "gene": "SLC45A2", "aka": "L374F", "aa": {"G": "F"}, "tier": "A",
        "note": "Another melanosome transporter, and with SLC24A5 one of the two biggest "
                "contributors to light skin in west Eurasians. The derived allele is close to "
                "fixed in the European reference panels and nearly absent from the African and "
                "East Asian ones, which is a steeper gradient than almost anywhere else in the "
                "genome.",
    },
    {
        "rsid": "rs1800414", "gene": "OCA2", "aka": "H615R", "aa": {"C": "R"}, "tier": "A",
        "note": "A different OCA2 variant from the eye-colour one, and almost entirely East "
                "Asian: common in the Han Chinese and Japanese reference samples and absent "
                "from the European and African ones. East Asian and European lighter skin "
                "therefore rest partly on different genes - the same direction of change "
                "reached twice, by separate routes.",
    },
    {
        "rsid": "rs1042602", "gene": "TYR", "aka": "S192Y", "aa": {"A": "Y"}, "tier": "B",
        "note": "Tyrosinase is the enzyme that starts melanin synthesis, and this is a mildly "
                "weakened form of it. In the Icelandic and Dutch cohorts where pigmentation was "
                "first mapped at scale, the derived allele was associated with freckles being "
                "absent rather than present - a reminder that the direction of a pigmentation "
                "association is "
                "often not the one a reader would guess.",
    },
    {
        "rsid": "rs1126809", "gene": "TYR", "aka": "R402Q", "aa": {"A": "Q"}, "tier": "B",
        "note": "A second tyrosinase variant, this one temperature-sensitive: the enzyme it "
                "makes works less well at body temperature. It is inherited together with the "
                "intronic TYR marker studies often report instead, and in the homozygous state "
                "it is a recognised modifier of mild albinism.",
    },
    {
        "rsid": "rs1393350", "gene": "TYR", "aka": "", "tier": "B",
        "note": "An intronic tyrosinase marker, carried along with R402Q above most of the "
                "time. It is the one that appears in most published hair- and eye-colour scans, "
                "which is why it is listed separately.",
    },
    {
        "rsid": "rs12203592", "gene": "IRF4", "aka": "", "tier": "A",
        "note": "An intronic variant that changes how strongly IRF4 is switched on in "
                "melanocytes, and through it tyrosinase - a mechanism worked out in detail "
                "rather than merely associated. It is one of the strongest signals for "
                "freckling and for burning rather than tanning, and its direction is "
                "genuinely surprising: the allele that goes with lighter skin and lighter eyes "
                "was associated with brown rather than blond hair.",
    },
    {
        "rsid": "rs1800407", "gene": "OCA2", "aka": "R419Q", "aa": {"T": "Q"}, "tier": "B",
        "note": "A weaker OCA2 variant that modifies the main HERC2 eye-colour signal rather "
                "than acting on its own, and has been reported with green and hazel eyes in "
                "people who do not carry the blue-associated HERC2 genotype.",
    },
    {
        "rsid": "rs12821256", "gene": "KITLG", "aka": "", "tier": "B",
        "note": "In a regulatory region near KITLG, whose protein is the signal melanocytes "
                "need from the surrounding skin. It was one of the first hair-colour hits and "
                "is largely a European variant, uncommon to absent in the African and East "
                "Asian reference panels.",
    },
    {
        "rsid": "rs12896399", "gene": "SLC24A4", "aka": "", "tier": "B",
        "note": "Intergenic, near a relative of the SLC24A5 gene above. It was among the "
                "strongest hair- and eye-colour signals in the first large scans and, unlike "
                "most pigmentation variants, it is common on every continent rather than "
                "sharply divided between them.",
    },
    {
        "rsid": "rs683", "gene": "TYRP1", "aka": "", "tier": "C",
        "note": "In the untranslated tail of TYRP1, whose protein stabilises tyrosinase. The "
                "European pattern here is the global minority one: the allele common in Europe "
                "is the rarer one in the African and East Asian reference panels, the reverse "
                "of the usual picture.",
    },
    {
        "rsid": "rs10756819", "gene": "BNC2", "aka": "", "tier": "B",
        "note": "BNC2 turned up in freckling and skin-colour scans and is one of the regions "
                "where Neanderthal ancestry is unusually common in Europeans, which has made it "
                "a recurring example in arguments about introgressed pigmentation variants.",
    },
    {
        "rsid": "rs3827760", "gene": "EDAR", "aka": "V370A", "aa": {"G": "A"}, "tier": "A",
        "note": "EDAR shapes the development of hair, teeth and sweat glands. The derived "
                "allele is near-fixed in the East Asian reference panels, common in the "
                "Americas and absent from the European and African ones. Carriers have been "
                "reported with thicker, straighter hair shafts, more eccrine sweat glands and "
                "shovel-shaped upper incisors; mice engineered to carry the human allele grew "
                "thicker hair, which is unusually direct evidence for a human appearance "
                "variant (Kamberov et al., Cell, 2013).",
    },
]

# MC1R is treated as a set rather than as separate rows, because that is how the
# literature treats it. The conventional split is into "R" alleles, which impair the
# receptor strongly, and "r" alleles, which impair it weakly.
MC1R_STRONG = {"rs1805007": "R151C", "rs1805008": "R160W", "rs1805009": "D294H",
               "rs11547464": "R142H"}
MC1R_WEAK = {"rs1805005": "V60L", "rs1805006": "D84E", "rs2228479": "V92M",
             "rs885479": "R163Q", "rs1110400": "I155T"}
MC1R_AA = {"rs1805005": "L", "rs1805006": "E", "rs2228479": "M", "rs885479": "Q",
           "rs1110400": "T", "rs11547464": "H", "rs1805007": "C", "rs1805008": "W",
           "rs1805009": "H"}
MC1R_NOTE = (
    "MC1R is the receptor that decides whether a melanocyte makes dark eumelanin or the "
    "red-yellow pheomelanin. Its coding variants are conventionally sorted into strong "
    "\"R\" alleles and weak \"r\" alleles. Red hair is most often seen in people carrying two "
    "strong alleles; one strong allele is reported more often with freckling and with burning "
    "easily. Two cautions apply to any chip: it cannot tell whether two variants sit on the "
    "same copy of the gene or on different copies, and the panel below is not all of MC1R - "
    "the gene carries many rarer variants, including a frameshift that arrays do not type at "
    "all. One of the weak variants, R163Q, is also the majority allele across East Asia, where "
    "what it does is much less clear than in Europe."
)

NOTE_BY_RS: dict[str, dict] = {n["rsid"]: n for n in NOTES}
MC1R_ALL = {**MC1R_STRONG, **MC1R_WEAK}
PANEL_RSIDS: list[str] = sorted(set(NOTE_BY_RS) | set(MC1R_ALL))

MAX_ROWS_PER_VARIANT = 6      # the strongest associations; the GWAS page has the rest
MAX_VARIANTS_PER_SECTION = 40


# ---- the shipped frequency panel -------------------------------------------------------

@lru_cache(maxsize=1)
def panel() -> dict | None:
    """Forward-strand alleles and 1000 Genomes frequencies for the variants we annotate."""
    try:
        f = resources.files("genebrowser") / "data" / "appearance_panel.json"
        return json.loads(f.read_text(encoding="utf-8"))
    except (FileNotFoundError, OSError, json.JSONDecodeError):
        return None


def _groups(p: dict) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for code, grp in p["pop_groups"].items():
        out.setdefault(grp, []).append(code)
    return out


def _freq_summary(p: dict, rsid: str, allele: str) -> dict | None:
    """Mean frequency of ``allele`` per continental group, for a one-line gradient."""
    rec = p["variants"].get(rsid)
    if not rec or allele not in rec.get("freqs", {}):
        return None
    per_pop = rec["freqs"][allele]
    out = {}
    for grp, codes in _groups(p).items():
        vals = [per_pop[c] for c in codes if c in per_pop]
        if vals:
            out[grp] = round(sum(vals) / len(vals), 4)
    return {"allele": allele, "by_group": out, "by_pop": per_pop}


# ---- the report -------------------------------------------------------------------------

def _genotype(genome: Genome, rsid: str) -> str | None:
    c = genome.get(rsid)
    return c.alleles if c and c.is_called else None


def _mc1r(genome: Genome) -> dict:
    """The MC1R panel: which variants this chip typed, and what each one carries."""
    rows, strong, weak, untyped = [], 0, 0, []
    for rsid, aka in sorted(MC1R_ALL.items(), key=lambda kv: (kv[0] not in MC1R_STRONG, kv[1])):
        gt = _genotype(genome, rsid)
        if gt is None:
            untyped.append({"rsid": rsid, "aka": aka,
                            "strength": "strong" if rsid in MC1R_STRONG else "weak"})
            continue
        # The derived allele is the one the amino-acid change names; count its copies.
        p = panel() or {}
        der = (p.get("variants", {}).get(rsid) or {}).get("derived")
        copies = gt.count(der) if der and set(gt) <= set("ACGT") else None
        if copies:
            if rsid in MC1R_STRONG:
                strong += copies
            else:
                weak += copies
        rows.append({"rsid": rsid, "aka": aka, "genotype": gt, "derived": der,
                     "copies": copies,
                     "strength": "strong" if rsid in MC1R_STRONG else "weak",
                     "freq": _freq_summary(p, rsid, der) if der and p else None})
    return {"rows": rows, "untyped": untyped, "strong_copies": strong, "weak_copies": weak,
            "typed": len(rows), "total": len(MC1R_ALL), "note": MC1R_NOTE}


def report(genome: Genome, gwas_groups: list | None) -> dict:
    """Appearance-associated variants this file types, with the evidence behind each.

    ``gwas_groups`` is the already-matched GWAS Catalog result (analyze.match_gwas); when
    the catalogue is not installed it is None and only the curated notes are returned.
    """
    p = panel()
    by_rs: dict[str, dict] = {}
    sections = {s["id"]: {**s, "variants": []} for s in SECTIONS}

    for grp in gwas_groups or []:
        sec = SECTION_TRAITS.get(grp.trait)
        if not sec:
            continue
        for hit in grp.hits:
            v = by_rs.setdefault((sec, hit["rsid"]), {
                "rsid": hit["rsid"], "section": sec, "gene": hit.get("gene") or "",
                "genotype": hit.get("genotype"), "rows": [], "traits": set(),
            })
            v["rows"].append({
                "trait": grp.trait, "reported": hit.get("reported_trait"),
                "allele": hit["risk_allele"], "copies": hit["copies"], "p": hit["p"],
                "effect": hit.get("effect"), "ci": hit.get("ci"), "freq": hit.get("freq"),
                "pubmed": hit.get("pubmed"),
            })
            v["traits"].add(grp.trait)

    for (sec, rsid), v in by_rs.items():
        v["rows"].sort(key=lambda r: (r["p"] if r["p"] is not None else 1.0))
        v["studies"] = len(v["rows"])
        v["best_p"] = v["rows"][0]["p"] if v["rows"] else None
        v["rows"] = v["rows"][:MAX_ROWS_PER_VARIANT]
        v["traits"] = sorted(v["traits"])
        note = NOTE_BY_RS.get(rsid)
        if note:
            v["note"] = note["note"]
            v["tier"] = note["tier"]
            v["aka"] = note["aka"]
            v["gene"] = note["gene"] or v["gene"]
        elif rsid in MC1R_ALL:
            v["aka"] = MC1R_ALL[rsid]
            v["gene"] = "MC1R"
        if p:
            # The gradient is shown for the allele the strongest study counted.
            v["freq"] = _freq_summary(p, rsid, v["rows"][0]["allele"]) if v["rows"] else None
        sections[sec]["variants"].append(v)

    for s in sections.values():
        s["variants"].sort(key=lambda v: (-v["studies"],
                                          v["best_p"] if v["best_p"] is not None else 1.0))
        s["total_variants"] = len(s["variants"])
        s["variants"] = s["variants"][:MAX_VARIANTS_PER_SECTION]

    # Annotated variants the chip typed but no section picked up, so a reader can still
    # see the textbook ones (and their absence) in one place.
    annotated = []
    for rsid in PANEL_RSIDS:
        if rsid in MC1R_ALL:
            continue
        gt = _genotype(genome, rsid)
        n = NOTE_BY_RS.get(rsid, {})
        annotated.append({"rsid": rsid, "gene": n.get("gene", ""), "aka": n.get("aka", ""),
                          "tier": n.get("tier", ""), "note": n.get("note", ""),
                          "genotype": gt, "typed": gt is not None,
                          "derived": (p["variants"].get(rsid) or {}).get("derived") if p else None,
                          "freq": _freq_summary(
                              p, rsid, (p["variants"].get(rsid) or {}).get("derived")) if p else None})

    return {
        "gwas_installed": gwas_groups is not None,
        "sections": [sections[s["id"]] for s in SECTIONS if sections[s["id"]]["variants"]],
        "empty_sections": [s["name"] for s in SECTIONS if not sections[s["id"]]["variants"]],
        "annotated": annotated,
        "mc1r": _mc1r(genome),
        "panel_source": (p or {}).get("_meta", {}),
        "pop_groups": (p or {}).get("pop_groups", {}),
    }
