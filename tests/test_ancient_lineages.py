from genebrowser import ancient_lineages as al

# A miniature PhyloTree, already in true root-to-tip order.
PATHS = {
    "L3": ("L3",),
    "N": ("L3", "N"),
    "R": ("L3", "N", "R"),
    "R0": ("L3", "N", "R", "R0"),
    "HV": ("L3", "N", "R", "R0", "HV"),
    "H": ("L3", "N", "R", "R0", "HV", "H"),
    "H1": ("L3", "N", "R", "R0", "HV", "H", "H1"),
    "H1b": ("L3", "N", "R", "R0", "HV", "H", "H1", "H1b"),
    "U": ("L3", "N", "R", "U"),
    "U5b": ("L3", "N", "R", "U", "U5b"),
}
MINE_MT = ["L3", "N", "R", "R0", "HV", "H"]
MINE_Y = ["R1a", "R1a1", "R1a1a", "R1a1a1b", "R1a1a1b1a1"]


def test_a_descendant_branch_shares_your_tip():
    assert al._match_mt("H1b", MINE_MT, PATHS) == ("H", 5)


def test_a_parent_branch_shares_higher_up():
    """HV is H's parent, so an HV individual shares HV with you, not H."""
    assert al._match_mt("HV", MINE_MT, PATHS) == ("HV", 4)


def test_a_different_branch_shares_only_the_common_ancestor():
    assert al._match_mt("U5b", MINE_MT, PATHS) == ("R", 2)


def test_names_that_are_not_haplogroups_are_rejected():
    """'Neanderthal' erodes to the real node 'N' if trimming is unlimited."""
    assert al._match_mt("Neanderthal", MINE_MT, PATHS) is None
    assert al._match_mt("Denisovan", MINE_MT, PATHS) is None


def test_decorated_names_still_resolve():
    assert al._match_mt("H1b+@16189", MINE_MT, PATHS) == ("H", 5)


def test_unknown_branch_is_not_forced_to_match():
    assert al._match_mt("Z9q9q9", MINE_MT, PATHS) is None


def test_y_names_nest_so_a_longer_name_is_downstream():
    assert al._match_y("R1a1a1b1a1a", MINE_Y) == ("R1a1a1b1a1", 4)


def test_y_shallower_call_matches_at_its_own_level():
    assert al._match_y("R1a1", MINE_Y) == ("R1a1", 1)


def test_y_other_branch_does_not_match_without_a_shared_node():
    assert al._match_y("I2a1b", MINE_Y) is None
    assert al._match_y("R1b1a", MINE_Y) is None


def test_find_summarises_and_ranks(monkeypatch):
    rows = [
        ["anc1", "Group A", "Hungary", 47.0, 19.0, 4000, "H1b", "R1a1a1b1a1a"],
        ["anc2", "Group B", "Spain", 40.0, -3.0, 7000, "U5b", "I2a1b"],
        ["anc3", "Group C", "Russia", 55.0, 37.0, 9000, "HV", "R1a1"],
        ["anc4", "Group D", "Russia", 55.0, 37.0, 3000, "Neanderthal", ""],
    ]
    monkeypatch.setattr(al, "people", lambda: rows)
    monkeypatch.setattr(al, "_mt_paths", lambda: PATHS)
    r = al.find(MINE_MT, MINE_Y)
    assert r["people_searched"] == 4
    assert r["mt"]["total"] == 3                       # the non-haplogroup row is skipped
    assert r["mt"]["closest_branch"] == "H"            # deepest shared branch first
    assert r["mt"]["matches"][0]["id"] == "anc1"
    assert r["mt"]["oldest"]["id"] == "anc3"           # oldest among all matches, not the first
    assert r["y"]["total"] == 2                        # I2a1b shares nothing with this line
    assert r["y"]["closest_branch"] == "R1a1a1b1a1"
    assert dict(r["mt"]["by_country"])["Russia"] == 1


def test_find_without_a_called_lineage(monkeypatch):
    monkeypatch.setattr(al, "people", lambda: [["x", "g", "c", 0, 0, 1000, "H1b", "R1a1"]])
    monkeypatch.setattr(al, "_mt_paths", lambda: PATHS)
    r = al.find(None, MINE_Y)
    assert "mt" not in r and r["y"]["total"] == 1


def test_missing_data_file(monkeypatch):
    monkeypatch.setattr(al, "people", lambda: None)
    assert al.find(MINE_MT, MINE_Y) is None
