from genebrowser import qc


def test_rare_homozygous_is_probable_false_positive():
    r = qc.assess(2, 0.0004, "ExAC")
    assert r.level == qc.PROBABLE and "two copies" in r.reason


def test_ultra_rare_heterozygous_is_probable():
    assert qc.assess(1, 5e-5, "ExAC").level == qc.PROBABLE


def test_rare_het_possible_common_ok():
    assert qc.assess(1, 5e-4, "ExAC").level == qc.POSSIBLE
    assert qc.assess(1, 0.03, "ExAC").level == qc.OK
    assert qc.assess(2, 0.03, "ExAC").level == qc.POSSIBLE  # homozygous uncommon
    assert qc.assess(2, 0.3, "ExAC").level == qc.OK


def test_unknown_frequency_is_possible():
    assert qc.assess(1, None).level == qc.POSSIBLE


def test_hemizygous_uses_single_copy_rules():
    # a male's X call is reported "AA" but is one copy
    assert qc.assess(2, 0.002, "ExAC", hemizygous=True).level == qc.OK


def test_sequencing_data_not_flagged():
    assert qc.assess(2, 1e-6, "ExAC", platform="sequencing").level == qc.OK


def test_one_in_formatting():
    assert qc.one_in(1e-6) == "about 1 in 1 million"
    assert qc.one_in(0.01) == "about 1 in 100"


def test_homozygous_with_no_frequency_is_probable():
    assert qc.assess(2, None).level == qc.PROBABLE
    assert qc.assess(2, None, hemizygous=True).level == qc.POSSIBLE
