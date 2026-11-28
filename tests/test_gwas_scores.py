from genebrowser import gwas_scores
from genebrowser.analyze import GwasTraitGroup
from genebrowser.genome import Call, Genome


def make(n_loci=6, copies=2, spacing=10_000_000, direction="increase", freq=0.5):
    g = Genome("test")
    grp = GwasTraitGroup(trait="test trait")
    for i in range(n_loci):
        rs = f"rs{i + 1}"
        g.add(Call(rs, "1", 1_000_000 + i * spacing, "AA" if copies == 2 else "AG"))
        grp.hits.append({"rsid": rs, "risk_allele": "A", "copies": copies, "genotype": g.get(rs).alleles,
                         "gene": "", "p": 1e-10 * (i + 1), "effect": 0.1,
                         "ci": f"[0.05-0.15] unit {direction}", "freq": freq, "pubmed": "",
                         "reported_trait": "test trait"})
    return grp, g


def test_direction_parsing():
    assert gwas_scores._direction(0.2, "[0.1-0.3] unit increase") == 1
    assert gwas_scores._direction(0.2, "[0.1-0.3] unit decrease") == -1
    assert gwas_scores._direction(1.4, "[1.3-1.5]") == 1
    assert gwas_scores._direction(0.7, "[0.6-0.8]") == -1
    assert gwas_scores._direction(None, "") == 0


def test_all_raising_alleles_scores_high():
    grp, g = make(copies=2)
    s = gwas_scores.score_group(grp, g)
    assert s.loci == 6 and s.raising_alleles == 12 and s.z > 3 and s.band == "higher"


def test_decrease_flips_orientation():
    grp, g = make(copies=2, direction="decrease")
    s = gwas_scores.score_group(grp, g)
    assert s.raising_alleles == 0 and s.band == "lower"


def test_clumping_keeps_one_signal_per_region():
    grp, g = make(n_loci=8, spacing=100_000)  # all within 500 kb windows
    assert gwas_scores.score_group(grp, g) is None  # too few independent loci left


def test_inflation_correction_never_amplifies():
    groups, genome = [], Genome("test")
    for t in range(60):
        grp, g = make(copies=1)
        grp.trait = f"t{t}"
        groups.append(grp)
        genome = g
    scores, infl = gwas_scores.score_all(groups, genome)
    assert infl >= 1.0 and all(abs(s.z) < 1e-9 for s in scores)
