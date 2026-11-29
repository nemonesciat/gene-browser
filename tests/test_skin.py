from genebrowser import skin
from genebrowser.genome import Call, Genome

CATS = ["very_pale", "pale", "intermediate", "dark", "black"]


def genome_with(genotypes: dict[str, str]) -> Genome:
    g = Genome(source_format="test")
    for i, (rsid, alleles) in enumerate(genotypes.items()):
        g.add(Call(rsid=rsid, chrom="15", pos=1000 + i, alleles=alleles))
    return g


# ---- the shipped weights ----------------------------------------------------------------

def test_model_ships_with_the_published_variant_count():
    m = skin.model()
    assert m, "skin_model.json must ship with the package"
    assert len(m["variants"]) == 36
    assert m["categories"] == CATS


def test_every_weight_is_present_and_well_formed():
    for rsid, rec in skin.model()["variants"].items():
        assert rec["allele"] in ("A", "C", "G", "T"), rsid
        assert set(rec["weights"]) == set(CATS), rsid
        for c in CATS:
            w = rec["weights"][c]
            assert isinstance(w["beta"], float)
            assert 0.0 <= w["p"] <= 1.0, f"{rsid}/{c} p={w['p']}"


def test_separation_artifacts_are_flagged_and_only_those():
    """The unstable flag must track the published blow-ups exactly, with a wide margin."""
    flagged = stable_max = 0
    for rec in skin.model()["variants"].values():
        for c in CATS:
            w = rec["weights"][c]
            if w["unstable"]:
                flagged += 1
                assert abs(w["beta"]) > 5 and w["p"] > 0.9
            else:
                stable_max = max(stable_max, abs(w["beta"]))
    assert flagged == 12
    assert stable_max < 5, "a usable beta should never reach the separation threshold"


def test_strand_corrections_are_recorded():
    """Table 2 prints several alleles on the reverse strand; the shipped allele is forward."""
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    flipped = [r for r in skin.model()["variants"].values()
               if r["allele"] != r["published_allele"]]
    assert flipped, "the published table does contain reverse-strand alleles"
    for rec in flipped:
        assert rec["allele"] == comp[rec["published_allele"]]
    # rs1042602 is one of them: TYR S192Y, printed as T, forward A.
    rec = skin.model()["variants"]["rs1042602"]
    assert (rec["published_allele"], rec["allele"]) == ("T", "A")


def test_every_site_resolves_to_a_segregating_pair():
    """dbSNP lists 3-4 alleles at twenty of these sites; only two actually segregate."""
    for rsid, rec in skin.model()["variants"].items():
        assert len(rec["alleles"]) == 2, f"{rsid}: {rec['alleles']}"
        assert rec["allele"] in rec["alleles"], rsid


def test_palindromic_sites_are_marked():
    """C/G and A/T sites cannot have their strand read off the alleles, so they are flagged."""
    pal = {rs for rs, r in skin.model()["variants"].items() if r["palindromic"]}
    assert pal == {"rs16891982", "rs6119471", "rs1545397"}
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    for rs in pal:
        a, b = skin.model()["variants"][rs]["alleles"]
        assert comp[a] == b


def test_counted_alleles_match_the_published_converter():
    """A pin on the whole strand resolution.

    The Walsh lab's own converter for consumer array files scores forward-strand genotypes,
    so the allele it counts is the allele this model must count. These are the sites where
    the shipped allele differs from the letter printed in Table 2 - if a future rebuild
    stopped flipping them, every one of these scores would silently change sign.
    """
    expected = {"rs1800407": "T", "rs885479": "A", "rs1042602": "A", "rs2238289": "G",
                "rs8051733": "G", "rs1129038": "C", "rs1393350": "A", "rs3212355": "T",
                "rs2378249": "G", "rs6119471": "G", "rs17128291": "G", "rs6497292": "G",
                "rs683": "C", "rs12821256": "C", "rs3114908": "T"}
    variants = skin.model()["variants"]
    for rsid, allele in expected.items():
        assert variants[rsid]["allele"] == allele, rsid
    flipped = {rs for rs, r in variants.items() if r["allele"] != r["published_allele"]}
    assert flipped == set(expected)


# ---- the report ------------------------------------------------------------------------

def test_report_computes_no_totals():
    """The source does not support a composite score; the report must not grow one back."""
    rep = skin.report(genome_with({"rs12203592": "TT"}))
    assert "score" not in rep
    for c in rep["categories"]:
        assert set(c) == {"id", "name"}
    for v in rep["variants"]:
        for w in v["weights"].values():
            assert set(w) == {"beta", "p", "unstable", "significant"}
            assert "value" not in w


def test_untyped_genome_reports_everything_missing():
    rep = skin.report(genome_with({}))
    assert rep["installed"] is True
    assert rep["typed"] == 0
    assert len(rep["untyped"]) == rep["total"] == 36
    assert all(v["copies"] is None and v["typed"] is False for v in rep["variants"])


def test_copies_count_the_forward_allele():
    rec = skin.model()["variants"]["rs12203592"]
    other = next(a for a in rec["alleles"] if a != rec["allele"])
    cases = {rec["allele"] * 2: 2, rec["allele"] + other: 1, other * 2: 0}
    for genotype, expected in cases.items():
        rep = skin.report(genome_with({"rs12203592": genotype}))
        row = next(v for v in rep["variants"] if v["rsid"] == "rs12203592")
        assert row["copies"] == expected, genotype
        assert row["typed"] is True


def test_no_call_is_untyped_not_zero_copies():
    rep = skin.report(genome_with({"rs12203592": ""}))
    assert rep["typed"] == 0
    assert "rs12203592" in rep["untyped"]


def test_degenerate_coefficients_are_never_significant():
    """A runaway fit at p > 0.99 must not be dressed up as a finding."""
    rep = skin.report(genome_with({"rs1800414": "CC"}))
    row = next(v for v in rep["variants"] if v["rsid"] == "rs1800414")
    assert row["weights"]["black"]["unstable"] is True
    assert row["weights"]["black"]["significant"] is False
    flagged = [w for v in rep["variants"] for w in v["weights"].values() if w["unstable"]]
    assert len(flagged) == 12
    assert not any(w["significant"] for w in flagged)


def test_significance_tracks_the_published_p_value():
    rep = skin.report(genome_with({}))
    for v in rep["variants"]:
        for w in v["weights"].values():
            assert w["significant"] == (not w["unstable"] and w["p"] < 0.05)


def test_reference_dosage_is_carried_through_for_comparison():
    """Copies mean little without knowing what an average person carries."""
    rep = skin.report(genome_with({"rs1426654": "AA"}))
    row = next(v for v in rep["variants"] if v["rsid"] == "rs1426654")
    assert 0.0 <= row["mean_dosage"] <= 2.0
    assert row["mean_dosage"] > 1.0     # the counted allele is common worldwide
    assert row["copies"] == 0
