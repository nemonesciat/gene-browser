"""Short, broad descriptions of major haplogroups for the lineage page.

Deliberately general: haplogroups describe one ancestral line among thousands, and their
distributions are summaries of population studies, not statements about any person.
"""

MT = {
    "L0": "One of the oldest branches of the human maternal tree. Most common among Khoe-San peoples of southern Africa and in parts of East Africa.",
    "L1": "An old African branch, found mainly in Central and West Africa.",
    "L2": "The most widespread maternal branch in Africa, especially West and Central Africa; common among African Americans and Afro-Caribbeans.",
    "L3": "An East African branch. All maternal lineages outside Africa (M and N) descend from L3, from migrations roughly 60,000–70,000 years ago.",
    "L4": "An East African branch, also found in the Arabian Peninsula.",
    "L5": "A rare, old East African branch.",
    "L6": "A rare branch found mainly in Yemen and Ethiopia.",
    "M": "One of the two founding branches of people who left Africa. Common across South Asia, East Asia and Siberia; parent of C, D, G, Z, E and others.",
    "N": "The other founding branch of people who left Africa; ancestor of most West Eurasian maternal lines.",
    "R": "A large branch descending from N; parent of H, V, J, T, U, K, B, F and others.",
    "HV": "Parent branch of H and V, common in the Near East and Europe.",
    "H": "The most common maternal branch in Europe (around 40% of Europeans); also frequent in the Near East, Caucasus and North Africa. It expanded after the last Ice Age.",
    "V": "A European branch, relatively common among the Saami and in Iberia.",
    "J": "Found across Europe and the Near East (roughly 10% of Europeans); spread in part with early farmers.",
    "T": "Found across Europe and the Near East (roughly 10% of Europeans); associated with early farming populations.",
    "JT": "Parent branch of J and T.",
    "U": "One of the oldest maternal branches in Europe. Subbranch U5 is strongly associated with Ice Age and Mesolithic hunter-gatherers.",
    "K": "A subbranch of U8, found in Europe, the Near East and notably among Ashkenazi Jews.",
    "I": "Found at low frequency across Europe and the Near East.",
    "W": "Found at low frequency in Europe, the Near East and South Asia.",
    "X": "Uncommon, with a scattered distribution: Europe, the Near East, North Africa and some Native North American peoples.",
    "A": "Found in East Asia and Siberia, and one of the founding maternal lines of the Americas.",
    "B": "Found in East and Southeast Asia, Polynesia and the Americas.",
    "C": "Found in Siberia, East Asia and the Americas.",
    "D": "Common in East Asia and Siberia; one of the founding maternal lines of the Americas.",
    "E": "Found mainly in island Southeast Asia.",
    "F": "Common in Southeast and East Asia.",
    "G": "Found in East Asia and Siberia.",
    "Y": "Found in Northeast Asia and among some Siberian peoples.",
    "Z": "Found in Siberia, Central Asia and among the Saami at low frequency.",
}

Y = {
    "A": "The oldest branches of the human paternal tree, found mainly in Africa.",
    "B": "An old paternal branch found in Central and East Africa, including among Pygmy and Khoe-San peoples.",
    "C": "Widespread at low to moderate frequency across Asia, Oceania and the Americas.",
    "D": "Found mainly in Tibet, Japan and the Andaman Islands.",
    "E": "The most common paternal branch in Africa. E1b1a is widespread in West and Central Africa (Bantu expansion); E1b1b is common in North and East Africa and around the Mediterranean.",
    "F": "Parent of most non-African paternal branches.",
    "G": "Most common in the Caucasus; also in the Near East and at low frequency in Europe. Associated with early farmers.",
    "H": "Found mainly in South Asia.",
    "I": "A European branch: I1 is common in Scandinavia, I2 in the Balkans and Sardinia.",
    "J": "Common in the Near East, Caucasus and Mediterranean. J1 is frequent in Arabia, J2 in Anatolia, Greece and Italy.",
    "K": "A large parent branch of many Eurasian, Oceanian and American paternal lines.",
    "L": "Found in South Asia, the Near East and at low frequency elsewhere.",
    "M": "Found mainly in New Guinea and Melanesia.",
    "N": "Common across northern Eurasia, especially Finland, the Baltic and Siberia.",
    "O": "The most common paternal branch in East and Southeast Asia.",
    "P": "Parent branch of Q and R.",
    "Q": "Found in Siberia and Central Asia; carried by most Native American men.",
    "R": "Parent of R1a and R1b, the most common paternal branches in Europe.",
    "R1a": "Common in Eastern Europe, Scandinavia, Central Asia and South Asia; associated with Bronze Age steppe expansions.",
    "R1b": "The most common paternal branch in Western Europe; associated with Bronze Age steppe expansions.",
    "S": "Found mainly in New Guinea and nearby islands.",
    "T": "Uncommon, scattered across East Africa, the Near East, the Mediterranean and South Asia.",
}


def describe(kind: str, lineage: list[str]) -> tuple[str, str]:
    """Most specific description available along the lineage (deepest first)."""
    table = MT if kind == "mt" else Y
    for name in reversed(lineage):
        for key in (name, name[:3], name[:2], name[:1]):
            if key in table and (key == name or name.startswith(key)):
                return key, table[key]
    return "", ""
