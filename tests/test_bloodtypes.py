from genebrowser import bloodtypes
from genebrowser.genome import Call, Genome

# A-type letters on the forward strand at the five confirming ABO markers.
A_LETTERS = {"rs8176746": "GG", "rs8176741": "GG", "rs8176749": "CC",
             "rs8176747": "CC", "rs7853989": "GG"}
B_LETTERS = {"rs8176746": "TT", "rs8176741": "AA", "rs8176749": "TT",
             "rs8176747": "GG", "rs7853989": "CC"}


def genome(**calls):
    g = Genome(source_format="test")
    for i, (rs, gt) in enumerate(calls.items()):
        g.add(Call(rs, "9", 1000 + i, gt))
    return g


def test_two_deletions_give_group_o():
    r = bloodtypes.abo(genome(rs8176719="DD", **A_LETTERS))
    assert r["result"] == "O" and r["confidence"] == "high"


def test_no_deletion_with_a_letters_is_group_a():
    assert bloodtypes.abo(genome(rs8176719="II", **A_LETTERS))["result"] == "A"


def test_no_deletion_with_b_letters_is_group_b():
    assert bloodtypes.abo(genome(rs8176719="II", **B_LETTERS))["result"] == "B"


def test_one_of_each_letter_without_deletion_is_ab():
    assert bloodtypes.abo(genome(rs8176719="II", rs8176746="GT"))["result"] == "AB"


def test_one_deletion_and_both_letters_is_flagged_low_confidence():
    """Phase is unknown here, and this is where published methods make most of their errors."""
    r = bloodtypes.abo(genome(rs8176719="DI", rs8176746="GT"))
    assert r["result"] == "B" and r["confidence"] == "low"
    assert any("which letters sit on the same copy" in n for n in r["notes"])


def test_missing_deletion_marker_refuses_to_name_a_group():
    r = bloodtypes.abo(genome(**A_LETTERS))
    assert r["result"] is None
    assert any("cannot be ruled in or out" in n for n in r["notes"])


def test_o2_pattern_is_flagged():
    mixed = dict(A_LETTERS)
    mixed["rs7853989"] = "CC"  # B letter here, A letters elsewhere
    # rs7853989 is palindromic, so this check only applies once the strand is known
    r = bloodtypes.abo(genome(rs8176719="II", **mixed), strand=1)
    assert any("O2 allele" in n for n in r["notes"])


def test_strand_flipped_file_is_read_correctly():
    """rs12075 is G/A; a minus-strand file shows C/T, which is detectable and correctable."""
    forward = bloodtypes.report(genome(rs2814778="TT", rs12075="AG"))
    flipped = bloodtypes.report(genome(rs2814778="AA", rs12075="TC"))
    assert forward["strand"] == "forward" and flipped["strand"] == "complemented"
    duffy = [s for r in (forward, flipped) for s in r["systems"] if s["system"] == "FY"]
    assert [s["result"] for s in duffy] == ["Fy(a+b+)", "Fy(a+b+)"]


def test_duffy_null_is_detected_and_explained():
    r = bloodtypes.duffy(genome(rs2814778="CC", rs12075="AA"))
    assert r["result"] == "Fy(a−b−)"
    assert any("vivax" in n for n in r["notes"])


def test_palindromic_marker_needs_a_heterozygote_or_a_known_strand():
    """rs609320 is C/G, so a homozygous call means nothing until the strand is pinned down."""
    assert bloodtypes.rhce(genome(rs609320="CG"))["result"] == "E+ e+"   # het: safe either way
    alone = bloodtypes.rhce(genome(rs609320="CC"))                        # strand unknown
    assert alone["result"] is None
    assert any("which strand" in n for n in alone["notes"])
    # with a two-allele marker present to fix the strand, the same call can be read
    known = bloodtypes.report(genome(rs2814778="TT", rs12075="AG", rs609320="CC"))
    rh = next(s for s in known["systems"] if s["system"] == "RHCE")
    assert rh["result"] == "E\u2212 e+"


def test_unexpected_third_allele_is_not_called():
    assert bloodtypes.kell(genome(rs8176058="CC"))["result"] is None


def test_rhd_is_never_claimed():
    r = bloodtypes.rhd_explainer()
    assert r["result"] is None
    assert any("cannot be determined" in n for n in r["notes"])
    # and the full report must not invent one either
    full = bloodtypes.report(genome(rs8176719="DD", **A_LETTERS))
    assert all(s["result"] is None for s in full["systems"] if s["system"] == "RHD")


def test_lewis_reports_the_variant_but_no_phenotype():
    r = bloodtypes.lewis(genome(rs812936="AG"))
    assert r["result"] is None and r["markers"]
    assert any("no Lewis phenotype is reported" in n for n in r["notes"])


def test_missing_markers_degrade_quietly():
    r = bloodtypes.report(genome(rs1234="AA"))
    assert r["called"] == 0
    assert all(s["result"] is None for s in r["systems"])
