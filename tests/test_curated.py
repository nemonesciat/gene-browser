from genebrowser.curated import HAPLOTYPE_HANDLERS, evaluate, evaluate_all, load_traits
from genebrowser.genome import Call, Genome
from genebrowser.parsers import load_genome


def genome_with(**calls):
    g = Genome("test")
    for i, (rs, alleles) in enumerate(calls.items()):
        g.add(Call(rs, "1", i + 1, alleles))
    return g


def test_all_traits_load_and_validate():
    traits = load_traits()
    assert len(traits) >= 20
    assert len({t.id for t in traits}) == len(traits)


def test_apoe_handler():
    apoe = HAPLOTYPE_HANDLERS["apoe"]
    assert apoe(genome_with(rs429358="TT", rs7412="CC")) == "e3/e3"
    assert apoe(genome_with(rs429358="CT", rs7412="CC")) == "e3/e4"
    assert apoe(genome_with(rs429358="CC", rs7412="CC")) == "e4/e4"
    assert apoe(genome_with(rs429358="TT", rs7412="CT")) == "e2/e3"
    assert apoe(genome_with(rs429358="CT", rs7412="CT")) == "e2/e4"
    assert apoe(genome_with(rs429358="TT")) is None


def test_hfe_handler():
    hfe = HAPLOTYPE_HANDLERS["hfe"]
    assert hfe(genome_with(rs1800562="AA", rs1799945="CC")) == "C282Y/C282Y"
    assert hfe(genome_with(rs1800562="AG", rs1799945="CG")) == "C282Y/H63D"
    assert hfe(genome_with(rs1800562="GG", rs1799945="CC")) == "none"


def test_lactase_rule():
    t = next(t for t in load_traits() if t.id == "lactase_persistence")
    assert evaluate(t, genome_with(rs4988235="GG")).flag == "notable"
    assert evaluate(t, genome_with(rs4988235="GA")).label.startswith("Likely lactose tolerant")
    assert evaluate(t, genome_with(rs1="AA")).status == "no_data"


def test_sensitive_hidden_by_default(synthetic_file):
    g = load_genome(synthetic_file)
    results, hidden = evaluate_all(load_traits(), g)
    assert hidden >= 1 and all(not r.trait.sensitive for r in results)
    results, hidden = evaluate_all(load_traits(), g, include_sensitive=True)
    assert hidden == 0 and any(r.trait.id == "apoe" for r in results)


def test_synthetic_genome_mostly_called(synthetic_file):
    g = load_genome(synthetic_file)
    results, _ = evaluate_all(load_traits(), g, include_sensitive=True)
    called = [r for r in results if r.status == "called"]
    assert len(called) == len(results) - 1  # rs6265 is deliberately missing


def _trait(tid):
    return next(t for t in load_traits() if t.id == tid)


def test_x_linked_single_x_one_copy_means_affected():
    # Ancestry prints a single-X call as "TT"; with one X that's one copy.
    r = evaluate(_trait("g6pd_a_minus"), genome_with(rs1050828="TT"), male=True)
    assert r.label.startswith("G6PD A− on your X")


def test_x_linked_two_x_one_copy_means_carrier():
    r = evaluate(_trait("g6pd_a_minus"), genome_with(rs1050828="CT"), male=False)
    assert "carrier" in r.label


def test_single_copy_het_call_is_flagged_as_error():
    r = evaluate(_trait("g6pd_a_minus"), genome_with(rs1050828="CT"), male=True)
    assert r.status == "no_data" and "genotyping error" in r.summary


def test_mitochondrial_present_absent():
    assert evaluate(_trait("mtrnr1_m1555"), genome_with(rs267606617="GG")).label == "m.1555A>G detected"
    assert evaluate(_trait("mtrnr1_m1555"), genome_with(rs267606617="A")).label == "m.1555A>G not detected"
