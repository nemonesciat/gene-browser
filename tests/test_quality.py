from genebrowser import quality
from genebrowser.genome import Call, Genome


def build(calls, fmt="23andme", build="37"):
    g = Genome(source_format=fmt, build=build)
    for c in calls:
        g.add(c)
    return g


def autosomal(n, gt="AG", chrom="1", start=1_000_000, step=10_000):
    return [Call(f"rs{chrom}_{i}", chrom, start + i * step, gt) for i in range(n)]


def test_coverage_counts_blanks_and_internal_ids():
    g = build([Call("rs1", "1", 100, "AG"), Call("rs2", "1", 200, ""),
               Call("i7001", "1", 300, "CC"), Call("rs3", "0", 0, "TT"),
               Call("rs4", "1", 400, "DI")])
    c = quality._coverage(g)
    assert (c["markers"], c["called"], c["blank"], c["indels"]) == (5, 3, 1, 1)
    assert c["internal_ids"] == 1 and c["unmapped"] == 1
    assert c["call_rate"] == 0.8 and c["level"] == quality.PROBLEM


def test_duplicate_rows_are_reported_not_counted_twice():
    g = build([Call("rs1", "1", 100, "AG"), Call("rs1", "1", 100, "AG")])
    c = quality._coverage(g)
    assert c["markers"] == 1 and c["duplicate_rows"] == 1


def test_a_chromosome_with_much_lower_heterozygosity_is_flagged():
    calls = []
    for ch in ("1", "2", "3"):
        calls += autosomal(quality.MIN_CHROM_MARKERS, "AG", ch)
    calls += autosomal(quality.MIN_CHROM_MARKERS, "AA", "4")  # no heterozygous markers at all
    c = quality._per_chromosome(build(calls))
    assert [f["chrom"] for f in c["flags"]] == ["4"]
    assert c["flags"][0]["what"] == "low heterozygosity"
    assert c["level"] == quality.WATCH


def test_an_even_file_flags_nothing():
    calls = []
    for ch in ("1", "2", "3", "4"):
        calls += autosomal(quality.MIN_CHROM_MARKERS, "AG", ch)
    c = quality._per_chromosome(build(calls))
    assert c["flags"] == [] and c["level"] == quality.OK


def test_short_chromosomes_do_not_skew_the_average():
    """A handful of markers can be 0% or 100% heterozygous by chance."""
    calls = autosomal(quality.MIN_CHROM_MARKERS, "AG", "1") + autosomal(5, "AA", "2")
    c = quality._per_chromosome(build(calls))
    assert c["flags"] == []


def test_blank_runs_are_found_and_measured():
    calls = autosomal(10, "AG", "1", start=0)
    calls += [Call(f"rsb{i}", "1", 1_000_000 + i * 1000, "") for i in range(quality.GAP_MARKERS + 5)]
    calls += autosomal(10, "AG", "1", start=5_000_000)
    c = quality._gaps(build(calls))
    assert c["total"] == 1
    assert c["gaps"][0]["markers"] == quality.GAP_MARKERS + 5
    assert c["gaps"][0]["chrom"] == "1"


def test_a_short_blank_run_is_not_a_gap():
    calls = autosomal(10, "AG", "1")
    calls += [Call(f"rsb{i}", "1", 9_000_000 + i * 1000, "") for i in range(quality.GAP_MARKERS - 1)]
    assert quality._gaps(build(calls))["total"] == 0


def test_tolerated_calls_split_a_run():
    """A called marker in the middle means two shorter stretches, not one long one."""
    calls = [Call(f"rsb{i}", "1", 1_000 + i * 1000, "" if i != 20 else "AG")
             for i in range(quality.GAP_MARKERS + 10)]
    assert quality._gaps(build(calls))["total"] == 0


def test_sex_check_reads_xy():
    calls = [Call(f"rsx{i}", "X", i * 1000, "AA") for i in range(500)]
    calls += [Call(f"rsy{i}", "Y", i * 1000, "G") for i in range(200)]
    c = quality._sex(build(calls))
    assert c["verdict"].startswith("XY") and c["level"] == quality.OK
    assert c["y_call_rate"] == 1.0


def test_an_x_that_looks_like_two_copies_beside_a_called_y_is_flagged():
    calls = [Call(f"rsx{i}", "X", i * 1000, "AG" if i % 10 else "AA") for i in range(500)]
    calls += [Call(f"rsy{i}", "Y", i * 1000, "G") for i in range(200)]
    c = quality._sex(build(calls))
    assert c["level"] == quality.WATCH and "XXY" in c["note"]


def test_a_single_looking_x_without_a_y_is_not_called_female():
    """An XY sample whose Y probes failed must not be reported as XX."""
    calls = [Call(f"rsx{i}", "X", i * 1000, "AA") for i in range(500)]
    calls += [Call(f"rsy{i}", "Y", i * 1000, "") for i in range(200)]
    c = quality._sex(build(calls))
    assert c["level"] == quality.WATCH
    assert "Turner" in c["note"] and "Y probes" in c["note"]


def test_partial_y_coverage_is_called_out_rather_than_resolved():
    calls = [Call(f"rsx{i}", "X", i * 1000, "AA") for i in range(500)]
    calls += [Call(f"rsy{i}", "Y", i * 1000, "G" if i % 3 else "") for i in range(200)]
    c = quality._sex(build(calls))
    assert c["level"] == quality.WATCH and "Y loss" in c["note"]


def test_too_little_x_data_is_undetermined_not_a_guess():
    c = quality._sex(build([Call("rsx1", "X", 1000, "AA")]))
    assert c["verdict"] == "undetermined" and c["level"] == quality.WATCH


# ---- checks that need the reference panel -------------------------------------------------

PANEL = {
    "regions": ["NWE", "WAF"],
    "snps": [[f"rs{i}", "1", 1000 + i, "A", "G"] for i in range(quality.MIN_SHARED + 10)],
    "freqs": [[0.5, 0.1] for _ in range(quality.MIN_SHARED + 10)],
}


def panel_genome(gt="AG", pos_shift=0, alleles=None):
    g = Genome(source_format="23andme")
    for rsid, chrom, pos, a1, a2 in PANEL["snps"]:
        g.add(Call(rsid, chrom, pos + pos_shift, alleles or gt))
    return g


def test_reference_agreement_on_a_clean_file(monkeypatch):
    monkeypatch.setattr(quality.regions, "panel", lambda: PANEL)
    c = quality._reference(panel_genome())
    assert c["position_agreement"] == 1.0 and c["allele_agreement"] == 1.0
    assert c["level"] == quality.OK and "GRCh37" in c["note"]


def test_a_shifted_build_is_caught_by_positions(monkeypatch):
    monkeypatch.setattr(quality.regions, "panel", lambda: PANEL)
    c = quality._reference(panel_genome(pos_shift=5000))
    assert c["position_agreement"] == 0.0 and c["allele_agreement"] == 1.0
    assert c["level"] == quality.PROBLEM and "genome build" in c["note"]


def test_a_flipped_strand_is_caught_by_alleles(monkeypatch):
    """Every A/G call read as T/C: the letters are the complement of the reference pair."""
    monkeypatch.setattr(quality.regions, "panel", lambda: PANEL)
    c = quality._reference(panel_genome(alleles="TC"))
    assert c["allele_agreement"] == 0.0 and c["flipped"] == 1.0
    assert c["level"] == quality.PROBLEM and "strand flip" in c["note"]


def test_reference_check_declines_on_too_few_shared_markers(monkeypatch):
    monkeypatch.setattr(quality.regions, "panel", lambda: PANEL)
    g = Genome(source_format="23andme")
    g.add(Call("rs0", "1", 1000, "AG"))
    c = quality._reference(g)
    assert c["status"] == "too_few" and c["level"] == quality.OK


def test_heterozygosity_is_placed_among_reference_regions(monkeypatch):
    monkeypatch.setattr(quality.regions, "panel", lambda: PANEL)
    g = panel_genome()  # every marker heterozygous: far above any population
    c = quality._heterozygosity(g)
    assert c["panel_observed"] == 1.0
    assert c["expected"][0][0] == "Northwestern Europe"  # 2*.5*.5 > 2*.1*.9
    assert c["level"] == quality.PROBLEM and "more than one person" in c["note"]


def test_plausible_heterozygosity_passes(monkeypatch):
    monkeypatch.setattr(quality.regions, "panel", lambda: PANEL)
    g = Genome(source_format="23andme")
    for i, (rsid, chrom, pos, _a1, _a2) in enumerate(PANEL["snps"]):
        g.add(Call(rsid, chrom, pos, "AG" if i % 2 else "AA"))  # 50%, matching NWE
    c = quality._heterozygosity(g)
    assert c["level"] == quality.OK


def test_report_takes_the_worst_level_and_keeps_every_check(monkeypatch):
    monkeypatch.setattr(quality.regions, "panel", lambda: PANEL)
    g = panel_genome()
    r = quality.report(g)
    assert [c["key"] for c in r["checks"]] == r["order"]
    assert r["level"] == quality.PROBLEM
    assert all(c["title"] for c in r["checks"])


def test_report_works_without_the_panel(monkeypatch):
    monkeypatch.setattr(quality.regions, "panel", lambda: None)
    r = quality.report(build(autosomal(200)))
    assert r["level"] in (quality.OK, quality.WATCH, quality.PROBLEM)
    assert len(r["checks"]) == len(quality.CHECKS)
