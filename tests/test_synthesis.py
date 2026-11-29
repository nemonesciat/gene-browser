from genebrowser import synthesis
from genebrowser.curated import load_traits


def trait(tid, flag="typical", status="called", evidence="B"):
    return {"id": tid, "title": tid.replace("_", " "), "status": status, "flag": flag,
            "label": "some label", "summary": "some summary", "evidence": evidence,
            "evidence_name": "Moderate"}


def test_every_referenced_trait_exists():
    known = {t.id for t in load_traits()}
    referenced = {t for p in synthesis.PATHWAYS for t in p["traits"]} | {e["trait"] for e in synthesis.EXPOSURES}
    assert referenced <= known


def test_pathways_count_notable_results():
    traits = [trait("alcohol_flush_aldh2", flag="notable"), trait("alcohol_metabolism_adh1b")]
    d = synthesis.build(traits, None, None, None, None)
    alcohol = next(p for p in d["pathways"] if p["id"] == "alcohol")
    assert alcohol["n"] == 2 and alcohol["n_notable"] == 1
    # pathways with nothing called are left out entirely
    assert not any(p["id"] == "iron" for p in d["pathways"])


def test_uncalled_traits_are_skipped():
    d = synthesis.build([trait("hfe_hemochromatosis", status="no_data")], None, None, None, None)
    assert d["pathways"] == [] and d["exposures"] == []


def test_exposures_put_notable_first():
    traits = [trait("caffeine_cyp1a2", evidence="C"), trait("g6pd_a_minus", flag="notable", evidence="A")]
    d = synthesis.build(traits, None, None, None, None)
    assert [e["trait"] for e in d["exposures"]] == ["g6pd_a_minus", "caffeine_cyp1a2"]
    assert d["exposures"][0]["label"] == "some label"


def test_stands_out_gathers_every_source():
    d = synthesis.build(
        [trait("factor_v_leiden", flag="notable"), trait("cilantro_or6a2")],
        [{"status": "carrier", "gene": "CFTR", "headline": "one copy"},
         {"status": "typical", "gene": "XYZ", "headline": "nothing"}],
        [{"gene": "CYP2C19", "phenotype": "Poor Metabolizer", "drugs": "clopidogrel"},
         {"gene": "TPMT", "phenotype": "Normal Metabolizer", "drugs": "thiopurines"}],
        {"long_mb": 60.0}, None)
    kinds = [s["kind"] for s in d["stands_out"]]
    titles = [s["title"] for s in d["stands_out"]]
    assert kinds.count("trait") == 1 and "CFTR" in titles
    assert any("CYP2C19" in t for t in titles) and not any("TPMT" in t for t in titles)
    assert "roh" in kinds
    assert d["counts"] == {"called": 2, "notable": 1}


def test_short_runs_of_homozygosity_are_not_flagged():
    d = synthesis.build([trait("cilantro_or6a2")], None, None, {"long_mb": 5.0}, None)
    assert d["stands_out"] == []


def test_probable_chip_errors_are_not_surfaced():
    """A summary page is the worst place to show a variant the chip probably miscalled."""
    d = synthesis.build(
        [trait("cilantro_or6a2")],
        [{"status": "dominant", "gene": "NF1", "headline": "serious-sounding finding",
          "qc": {"level": "probable_false_positive"}},
         {"status": "carrier", "gene": "CFTR", "headline": "one copy", "qc": {"level": "ok"}}],
        None, None, None)
    assert [s["title"] for s in d["stands_out"]] == ["CFTR"]


def test_genes_without_a_cpic_phenotype_are_skipped():
    d = synthesis.build([trait("cilantro_or6a2")], None,
                        [{"gene": "CYP4F2", "phenotype": "CPIC gives no phenotype for this gene",
                          "drugs": "warfarin (dose)"}], None, None)
    assert d["stands_out"] == []
