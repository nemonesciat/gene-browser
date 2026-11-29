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


def test_places_group_matches_by_where_they_were_found(monkeypatch):
    rows = [
        ["a1", "Group A", "Hungary", 47.2, 19.1, 1000, "H1b", ""],
        ["a2", "Group A", "Hungary", 47.3, 19.0, 2000, "H1b", ""],   # same spot, rounded
        ["a3", "Group B", "Hungary", 47.2, 19.1, 9000, "HV", ""],    # same spot, older, shallower
        ["a4", "Group C", "Spain", 40.0, -3.0, 30000, "H1", ""],
    ]
    monkeypatch.setattr(al, "people", lambda: rows)
    monkeypatch.setattr(al, "_mt_paths", lambda: PATHS)
    places = al.find(MINE_MT, None)["mt"]["places"]
    assert [p["n"] for places_ in [places] for p in places_] == [3, 1]
    hu = places[0]
    assert hu["country"] == "Hungary" and hu["oldest"] == 9000
    assert hu["by_age"] == [2, 0, 1, 0]          # two recent, one in the 8-20k bracket
    assert hu["close"] == 2 and hu["close_by_age"] == [2, 0, 0, 0]   # HV is a shallower share
    assert hu["groups"][0] == ["Group A", 2]
    assert places[1]["by_age"] == [0, 0, 0, 1]   # 30,000 years lands in the oldest bracket


def test_age_brackets_cover_every_age():
    assert al._bracket(0) == 0 and al._bracket(2_999) == 0
    assert al._bracket(3_000) == 1 and al._bracket(19_999) == 2
    assert al._bracket(45_000) == len(al.BRACKETS) - 1


GROUP_ROWS = [
    ["g1", "Hungary_MN_AVK", "Hungary", 47.2, 19.1, 7000, "H1b", "I2a1b"],
    ["g2", "Hungary_MN_AVK", "Hungary", 47.2, 19.1, 6800, "U5b", "R1a1a1b1a1a"],
    ["g3", "Hungary_MN_AVK", "Hungary", 47.9, 20.4, 6900, "", "R1a1"],
    ["g4", "Hungary_LN_Tisza", "Hungary", 47.3, 19.0, 6500, "H1", "I2a1b"],
    ["g5", "Spain_EN", "Spain", 40.0, -3.0, 7100, "H1", "I2a1b"],
    ["g6", "Hungary_EBA", "Hungary", 47.2, 19.1, 100_000, "H1", ""],
]


def _group(monkeypatch, label, mt=MINE_MT, y=MINE_Y):
    monkeypatch.setattr(al, "people", lambda: GROUP_ROWS)
    monkeypatch.setattr(al, "_mt_paths", lambda: PATHS)
    return al.group(label, mt, y)


def test_group_counts_its_people_and_its_span(monkeypatch):
    g = _group(monkeypatch, "Hungary_MN_AVK")
    assert g["n"] == 3 and g["with_mt"] == 2 and g["with_y"] == 3
    assert g["oldest"] == 7000 and g["newest"] == 6800
    assert g["by_country"] == [["Hungary", 3]]
    assert g["shown"] == 3 and [p["id"] for p in g["people"]] == ["g1", "g3", "g2"]


def test_group_places_are_the_find_spots_not_rounded(monkeypatch):
    """One degree of rounding is right for a world map and wrong for a single site."""
    g = _group(monkeypatch, "Hungary_MN_AVK")
    assert [(p["lat"], p["lon"], p["n"]) for p in g["places"]] == [(47.2, 19.1, 2), (47.9, 20.4, 1)]


def test_group_haplogroups_are_counted_coarse_and_exact(monkeypatch):
    g = _group(monkeypatch, "Hungary_MN_AVK")
    assert g["mt_basal"] == [["H", 1], ["U", 1]]
    assert g["y_basal"] == [["R1", 2], ["I2", 1]]
    assert dict(g["y_full"])["R1a1"] == 1


def test_basal_clades_follow_each_tree_naming():
    """Maternal detail is in the digits; the ISOGG Y names split at the first digit."""
    assert al._basal("H1a1") == "H" and al._basal("U5b1a") == "U"
    assert al._basal("R1a1a1b", y=True) == "R1" and al._basal("I2a2", y=True) == "I2"
    assert al._basal("HV") == "HV"


def test_group_marks_who_sits_on_your_lines(monkeypatch):
    g = _group(monkeypatch, "Hungary_MN_AVK")
    assert g["yours"]["mt"] == {"n": 2, "closest_branch": "H", "closest_n": 1}
    assert g["yours"]["y"] == {"n": 2, "closest_branch": "R1a1a1b1a1", "closest_n": 1}
    people = {p["id"]: p for p in g["people"]}
    assert people["g1"]["shares_mt"] == "H" and "shares_y" not in people["g1"]
    assert people["g2"]["shares_y"] == "R1a1a1b1a1"


def test_group_without_your_lineages_says_nothing_about_you(monkeypatch):
    g = _group(monkeypatch, "Hungary_MN_AVK", mt=None, y=None)
    assert g["yours"] == {}
    assert all("shares_mt" not in p and "shares_y" not in p for p in g["people"])


def test_neighbours_are_near_in_place_and_time(monkeypatch):
    g = _group(monkeypatch, "Hungary_MN_AVK")
    names = dict(g["neighbours"])
    assert names == {"Hungary_LN_Tisza": 1}      # Spain is too far, the EBA row too old


def test_unknown_group(monkeypatch):
    assert _group(monkeypatch, "Atlantis_MN") is None


def test_group_needs_the_data_file(monkeypatch):
    monkeypatch.setattr(al, "people", lambda: None)
    assert al.group("Hungary_MN_AVK", MINE_MT, MINE_Y) is None


def test_find_lists_the_groups_matches_come_from(monkeypatch):
    monkeypatch.setattr(al, "people", lambda: GROUP_ROWS)
    monkeypatch.setattr(al, "_mt_paths", lambda: PATHS)
    mt = al.find(MINE_MT, None)["mt"]
    assert mt["groups_total"] == 4
    assert mt["by_group"][0] == ("Hungary_MN_AVK", 2)


def test_only_the_closest_sharers_are_marked_as_close(monkeypatch):
    """Everyone with a haplogroup shares something; the page needs to know who is near."""
    g = _group(monkeypatch, "Hungary_MN_AVK")
    people = {p["id"]: p for p in g["people"]}
    assert people["g1"]["shares_mt"] == "H" and people["g1"]["close_mt"] is True
    assert people["g2"]["shares_mt"] == "R" and "close_mt" not in people["g2"]
    assert people["g2"]["close_y"] is True and "close_y" not in people["g3"]


def test_catalogue_summarises_every_group(monkeypatch):
    monkeypatch.setattr(al, "people", lambda: GROUP_ROWS)
    al.catalogue.cache_clear()
    c = al.catalogue()
    al.catalogue.cache_clear()
    by = {g["label"]: g for g in c}
    assert len(c) == 4 and c[0]["label"] == "Hungary_MN_AVK"   # most people first
    avk = by["Hungary_MN_AVK"]
    assert avk["n"] == 3 and avk["mt"] == 2 and avk["y"] == 3
    assert avk["oldest"] == 7000 and avk["newest"] == 6800
    assert avk["country"] == "Hungary" and avk["countries"] == 1
    assert avk["place"] == "Hungary" and avk["period"] == "Middle Neolithic"
    assert avk["culture"] == "AVK" and avk["explained"] is True
    assert by["Spain_EN"]["period"] == "Early Neolithic" and by["Spain_EN"]["culture"] == ""


def test_catalogue_needs_the_data_file(monkeypatch):
    monkeypatch.setattr(al, "people", lambda: None)
    al.catalogue.cache_clear()
    assert al.catalogue() is None
    al.catalogue.cache_clear()
