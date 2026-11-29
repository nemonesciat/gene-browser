import re

from genebrowser import glossary


def test_every_entry_has_text_and_a_sane_link():
    for e in glossary.payload()["entries"]:
        assert e["term"] and e["kind"]
        assert len(e["text"]) > 40, e["term"]
        for label, url in e["links"]:
            assert label and url.startswith("https://"), e["term"]


def test_terms_and_their_other_spellings_are_unique():
    """Two entries claiming the same word would make which one you see arbitrary."""
    seen = {}
    for e in glossary.payload()["entries"]:
        for name in [e["term"], *e["also"]]:
            key = name.lower()
            assert key not in seen, f"{name} claimed by both {seen.get(key)} and {e['term']}"
            seen[key] = e["term"]


def test_lookup_finds_a_term_by_any_of_its_spellings():
    assert glossary.lookup("heterozygous")["term"] == "heterozygous"
    assert glossary.lookup("Heterozygote")["term"] == "heterozygous"
    assert glossary.lookup("LBK")["term"] == "Linear Pottery culture"
    assert glossary.lookup("poor metabolizer")["term"] == "poor metaboliser"
    assert glossary.lookup("nothing at all") is None


def test_group_labels_decode_into_place_period_and_culture():
    g = glossary.decode_group("Hungary_MN_AVK")
    assert g["place"] == "Hungary"
    assert g["period"] == "Middle Neolithic"
    assert g["rest"] == ["AVK"]

    g = glossary.decode_group("Russia_EBA_Yamnaya")
    assert g["period"] == "Early Bronze Age"
    assert g["culture"]["term"] == "Yamnaya"


def test_outliers_and_quality_suffixes_are_explained_not_dropped():
    g = glossary.decode_group("Italy_IA_Rome_o")
    assert g["period"] == "Iron Age"
    assert any("outlier" in n for n in g["notes"])
    assert glossary.decode_group("Spain_BA_lc")["notes"]
    assert any("outlier" in n for n in glossary.decode_group("Turkey_N_o2")["notes"])


def test_a_label_with_nothing_to_decode_still_gives_the_place():
    g = glossary.decode_group("Mbuti")
    assert g["place"] == "Mbuti" and not g["period"] and not g["rest"]
    assert glossary.decode_group("") is None


def test_period_codes_do_not_collide_with_culture_names():
    """'N' means Neolithic; a group called 'Natufian' must not be read as one."""
    g = glossary.decode_group("Israel_Natufian")
    assert g["period"] == "" and g["rest"] == ["Natufian"]
    assert g["culture"]["term"] == "Natufian"


def test_text_reads_as_prose_not_as_a_claim_about_the_reader():
    """These are shown beside someone's own results, so they must not say 'your ancestors'."""
    bad = re.compile(r"\byour ancestors?\b", re.IGNORECASE)
    for e in glossary.payload()["entries"]:
        assert not bad.search(e["text"]), e["term"]


def test_group_cards_read_as_words_not_as_code():
    g = glossary.describe_group("Romania_IronGates_Mesolithic-Dup")
    assert g["place"] == "Romania" and g["period"] == "Mesolithic"
    assert g["culture"] == "Iron Gates"          # run-together names are split
    assert any("duplicate" in n for n in g["notes"])
    assert g["search"].startswith("https://en.wikipedia.org/")


def test_a_group_card_carries_the_culture_entry_when_there_is_one():
    g = glossary.describe_group("Hungary_MN_AVK")
    assert "Linear Pottery" in g["text"] and g["links"]


def test_a_bare_population_name_still_decodes():
    g = glossary.describe_group("Mbuti")
    assert g["place"] == "Mbuti" and not g["culture"] and "search" not in g
    assert glossary.describe_group("") is None


def test_very_common_words_are_explained_but_not_underlined_everywhere():
    by_term = {e["term"]: e for e in glossary.payload()["entries"]}
    assert by_term["gene"]["mark"] == []          # still has an entry, never marked up
    assert "heterozygous" in by_term["heterozygous"]["mark"]


def test_run_together_culture_names_in_labels_find_their_entry():
    """AADR writes 'BellBeaker'; the entry is 'Bell Beaker'."""
    assert "drinking vessels" in glossary.describe_group("Germany_BellBeaker")["text"]
    assert glossary.describe_group("Czechia_CordedWare_EBA")["period"] == "Early Bronze Age"


def test_a_phase_in_front_of_a_culture_still_finds_it():
    """AADR writes 'LateAvar' and 'MiddleLateAvar'; the culture is the same one."""
    d = glossary.decode_group("Hungary_LateAvar")
    assert d["culture"]["term"] == "Avars" and d["phase"] == "late"
    assert glossary.decode_group("Hungary_MiddleLateAvar")["phase"] == "middle to late"


def test_a_phase_in_front_of_a_period_is_read_as_one():
    assert glossary.decode_group("England_EarlyMedieval")["period"] == "Early Medieval"


def test_an_outlier_marker_says_what_makes_it_one():
    notes = glossary.decode_group("Hungary_LateAvar-oLowEastAsia")["notes"]
    assert notes and notes[0].endswith("(Low East Asia)")
    assert "outlier" in notes[0]


def test_caribbean_preceramic_is_not_the_near_eastern_one():
    """'PreCeramic' in the Caribbean is the Archaic Age, not the Pre-Pottery Neolithic."""
    assert glossary.decode_group("Cuba_PreCeramic")["culture"]["term"] == "Archaic Age"
