from dataclasses import dataclass, field

import pytest

from genebrowser import appearance
from genebrowser.genome import Call, Genome


@dataclass
class FakeGroup:
    """Stands in for analyze.GwasTraitGroup, which is all report() reads."""
    trait: str
    hits: list[dict] = field(default_factory=list)


def genome_with(genotypes: dict[str, str]) -> Genome:
    g = Genome(source_format="test")
    for i, (rsid, alleles) in enumerate(genotypes.items()):
        g.add(Call(rsid=rsid, chrom="15", pos=1000 + i, alleles=alleles))
    return g


def hit(rsid, allele, p, copies=1, **kw):
    return {"rsid": rsid, "risk_allele": allele, "copies": copies, "genotype": "AG",
            "gene": kw.get("gene", "HERC2"), "p": p, "effect": kw.get("effect", 1.5),
            "ci": "", "freq": 0.3, "pubmed": kw.get("pubmed", "12345678"),
            "reported_trait": kw.get("reported", "Eye colour")}


# ---- the shipped panel ------------------------------------------------------------------

def test_panel_covers_every_annotated_variant():
    """A note without a frequency row would render a card with an empty gradient."""
    p = appearance.panel()
    assert p, "appearance_panel.json must ship with the package"
    missing = [rs for rs in appearance.PANEL_RSIDS if rs not in p["variants"]]
    assert not missing, f"no panel entry for {missing}"


def test_panel_derived_alleles_are_single_bases():
    p = appearance.panel()
    for rs in appearance.PANEL_RSIDS:
        der = p["variants"][rs]["derived"]
        assert der in ("A", "C", "G", "T"), f"{rs} has derived allele {der!r}"


@pytest.mark.parametrize(("rsid", "allele", "aa"), [
    ("rs1426654", "A", "T"),      # SLC24A5 A111T - the reference genome carries the derived allele
    ("rs16891982", "G", "F"),     # SLC45A2 L374F - the European-common allele encodes Phe
    ("rs1800414", "C", "R"),      # OCA2 H615R - East Asian
    ("rs3827760", "G", "A"),      # EDAR V370A
    ("rs1805007", "T", "C"),      # MC1R R151C
])
def test_panel_amino_acids_match_the_notes(rsid, allele, aa):
    """The build script asserts these against Ensembl; this pins them into the test suite so
    a hand-edit of the shipped JSON cannot quietly flip a strand."""
    aas = appearance.panel()["variants"][rsid]["amino_acids"]
    assert any(t.get(allele) == aa for t in aas.values()), f"{rsid}:{allele} is not {aa}: {aas}"


def test_notes_declare_known_tiers_and_genes():
    for n in appearance.NOTES:
        assert n["tier"] in ("A", "B", "C", "D"), n["rsid"]
        assert n["gene"] and n["note"]


def test_section_traits_are_unique():
    """Two sections claiming one trait would list the same variant twice."""
    seen = [t for s in appearance.SECTIONS for t in s["traits"]]
    assert len(seen) == len(set(seen))


# ---- the report -------------------------------------------------------------------------

def test_report_groups_hits_into_the_right_section():
    g = genome_with({"rs12913832": "AG"})
    groups = [FakeGroup("eye color", [hit("rs12913832", "A", 1e-300)]),
              FakeGroup("balding measurement", [hit("rs12913832", "A", 1e-9)])]
    rep = appearance.report(g, groups)
    by_id = {s["id"]: s for s in rep["sections"]}
    assert set(by_id) == {"eye", "bald"}
    assert by_id["eye"]["variants"][0]["rsid"] == "rs12913832"


def test_report_ignores_traits_no_section_claims():
    g = genome_with({"rs12913832": "AG"})
    rep = appearance.report(g, [FakeGroup("body height", [hit("rs12913832", "A", 1e-30)])])
    assert rep["sections"] == []


def test_report_orders_variants_by_study_count_then_p():
    g = genome_with({"rs1": "AG", "rs2": "AG"})
    groups = [FakeGroup("eye color", [
        hit("rs1", "A", 1e-5), hit("rs2", "A", 1e-50), hit("rs2", "A", 1e-40)])]
    eye = appearance.report(g, groups)["sections"][0]
    assert [v["rsid"] for v in eye["variants"]] == ["rs2", "rs1"]
    assert eye["variants"][0]["studies"] == 2
    assert eye["variants"][0]["best_p"] == 1e-50


def test_report_attaches_the_curated_note_and_tier():
    g = genome_with({"rs1426654": "AA"})
    groups = [FakeGroup("skin pigmentation", [hit("rs1426654", "A", 1e-20, gene="SLC24A5")])]
    v = appearance.report(g, groups)["sections"][0]["variants"][0]
    assert v["tier"] == "A"
    assert v["aka"] == "A111T"
    assert "melanosome" in v["note"]


def test_report_caps_rows_per_variant():
    g = genome_with({"rs1": "AG"})
    hits = [hit("rs1", "A", 10 ** -(i + 2)) for i in range(appearance.MAX_ROWS_PER_VARIANT + 5)]
    v = appearance.report(g, [FakeGroup("eye color", hits)])["sections"][0]["variants"][0]
    assert len(v["rows"]) == appearance.MAX_ROWS_PER_VARIANT
    assert v["studies"] == len(hits)          # the count is of all of them, not the shown ones


def test_report_marks_untyped_annotated_variants():
    rep = appearance.report(genome_with({"rs1426654": "AA"}), [])
    by_rs = {a["rsid"]: a for a in rep["annotated"]}
    assert by_rs["rs1426654"]["typed"] is True
    assert by_rs["rs3827760"]["typed"] is False
    assert by_rs["rs3827760"]["genotype"] is None


def test_report_gradient_uses_the_allele_the_study_counted():
    g = genome_with({"rs1426654": "AA"})
    groups = [FakeGroup("skin pigmentation", [hit("rs1426654", "G", 1e-20)])]
    v = appearance.report(g, groups)["sections"][0]["variants"][0]
    assert v["freq"]["allele"] == "G"
    # G is the ancestral allele here, so Europe should be the low end, not the high one.
    assert v["freq"]["by_group"]["EUR"] < v["freq"]["by_group"]["AFR"]


def test_report_without_the_gwas_catalog_still_annotates():
    rep = appearance.report(genome_with({"rs1426654": "AA"}), None)
    assert rep["gwas_installed"] is False
    assert rep["sections"] == []
    assert len(rep["annotated"]) == len(appearance.PANEL_RSIDS) - len(appearance.MC1R_ALL)


# ---- MC1R -------------------------------------------------------------------------------

def test_mc1r_counts_strong_and_weak_copies_separately():
    p = appearance.panel()["variants"]
    strong, weak = "rs1805007", "rs1805005"
    g = genome_with({strong: p[strong]["derived"] * 2, weak: p[weak]["derived"] + "G"})
    m = appearance.report(g, [])["mc1r"]
    assert m["strong_copies"] == 2
    assert m["weak_copies"] == 1
    assert m["typed"] == 2
    assert {u["rsid"] for u in m["untyped"]} == set(appearance.MC1R_ALL) - {strong, weak}


def test_mc1r_lists_strong_alleles_before_weak_ones():
    g = genome_with(dict.fromkeys(appearance.MC1R_ALL, "GG"))
    rows = appearance.report(g, [])["mc1r"]["rows"]
    strengths = [r["strength"] for r in rows]
    assert strengths == sorted(strengths, key=lambda s: s != "strong")
    assert len(rows) == len(appearance.MC1R_ALL)


def test_mc1r_no_call_is_untyped_not_zero_copies():
    """A blank genotype must not be reported as 'carries no copies'."""
    g = genome_with({"rs1805007": ""})
    m = appearance.report(g, [])["mc1r"]
    assert m["typed"] == 0
    assert any(u["rsid"] == "rs1805007" for u in m["untyped"])
