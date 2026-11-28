"""Approximate origin regions of major haplogroup branches, for drawing lineage paths.

These are broad, commonly cited regions from population-genetic literature, rounded to a
single illustrative point each. Exact origins and dates are uncertain and debated, so the
UI presents paths as illustrations of the general route, not documented journeys.
Each entry: (lat, lon, region label).
"""

MT = {
    "L1'2'3'4'5'6": (2.0, 30.0, "Africa"),
    "L0": (-22.0, 22.0, "Southern Africa"),
    "L1": (8.0, 10.0, "Central / West Africa"),
    "L2": (10.0, 5.0, "West / Central Africa"),
    "L3": (8.0, 38.0, "East Africa"),
    "L4": (8.0, 40.0, "East Africa"),
    "L5": (2.0, 36.0, "East Africa"),
    "L6": (15.0, 44.0, "Yemen / Horn of Africa"),
    "N": (24.0, 46.0, "Arabia / Near East"),
    "M": (22.0, 78.0, "South Asia"),
    "R": (28.0, 58.0, "Near East / South Asia"),
    "R0": (30.0, 45.0, "Near East"),
    "HV": (36.0, 42.0, "Near East"),
    "H": (40.0, 30.0, "Near East / Europe"),
    "V": (42.0, -4.0, "Iberia"),
    "JT": (34.0, 44.0, "Near East"),
    "J": (36.0, 40.0, "Near East"),
    "T": (36.0, 44.0, "Near East"),
    "U": (36.0, 48.0, "Near East / Central Asia"),
    "U5": (52.0, 20.0, "Europe"),
    "K": (36.0, 38.0, "Near East"),
    "I": (38.0, 40.0, "Near East"),
    "W": (34.0, 60.0, "Near East / South Asia"),
    "X": (34.0, 42.0, "Near East"),
    "A": (45.0, 105.0, "East Asia / Siberia"),
    "B": (25.0, 105.0, "East / Southeast Asia"),
    "C": (55.0, 100.0, "Siberia / East Asia"),
    "D": (40.0, 110.0, "East Asia"),
    "E": (5.0, 115.0, "Island Southeast Asia"),
    "F": (22.0, 105.0, "Southeast Asia"),
    "G": (50.0, 120.0, "Northeast Asia"),
    "Z": (55.0, 90.0, "Siberia"),
    "Y": (50.0, 135.0, "Northeast Asia"),
}

Y = {
    "Root": (2.0, 20.0, "Africa"),
    "A0-T": (5.0, 25.0, "Africa"),
    "A1": (5.0, 25.0, "Africa"),
    "A1b": (6.0, 30.0, "Africa"),
    "BT": (6.0, 32.0, "Africa"),
    "B": (0.0, 25.0, "Central Africa"),
    "CT": (8.0, 38.0, "East Africa"),
    "DE": (20.0, 40.0, "Northeast Africa / Arabia"),
    "E": (12.0, 32.0, "Africa"),
    "D": (32.0, 90.0, "Tibet / East Asia"),
    "CF": (26.0, 48.0, "Arabia / Near East"),
    "C": (35.0, 95.0, "Asia"),
    "F": (30.0, 55.0, "Near East / South Asia"),
    "GHIJK": (33.0, 52.0, "Iran / Near East"),
    "G": (42.0, 44.0, "Caucasus"),
    "HIJK": (32.0, 55.0, "Near East / South Asia"),
    "H": (22.0, 78.0, "South Asia"),
    "IJK": (34.0, 50.0, "Near East"),
    "IJ": (36.0, 42.0, "Near East"),
    "I": (46.0, 16.0, "Europe"),
    "J": (37.0, 40.0, "Near East"),
    "K": (30.0, 70.0, "South / Central Asia"),
    "LT": (28.0, 60.0, "South Asia / Near East"),
    "NO": (40.0, 100.0, "East Asia"),
    "N": (60.0, 90.0, "Siberia"),
    "O": (30.0, 112.0, "East Asia"),
    "P": (40.0, 80.0, "Central / South Asia"),
    "Q": (58.0, 95.0, "Siberia"),
    "R": (45.0, 68.0, "Central Asia"),
    "R1": (47.0, 60.0, "Central Asia"),
    "R1a": (50.0, 40.0, "Eastern European steppe"),
    "R1b": (47.0, 38.0, "Pontic-Caspian steppe"),
    "R1b1a2a1a": (48.0, 5.0, "Western Europe"),
    "R2": (25.0, 78.0, "South Asia"),
    "S": (-5.0, 140.0, "New Guinea"),
    "M": (-6.0, 145.0, "New Guinea / Melanesia"),
    "T": (32.0, 40.0, "Near East"),
    "L": (30.0, 68.0, "South Asia"),
}


def path(kind: str, lineage: list[str]) -> list[dict]:
    """Points along a lineage (root first), one per branch with a known region."""
    table = MT if kind == "mt" else Y
    pts: list[dict] = []
    for name in lineage:
        hit = None
        if name in table:
            hit = name
        elif "'" not in name:  # combined clades like L2'3'4'6 only match exactly
            # longest table key that prefixes this branch name (e.g. R1a1a1b -> R1a)
            keys = [k for k in table if name.startswith(k) and k[:1] == name[:1]]
            hit = max(keys, key=len) if keys else None
        if hit is None:
            continue
        lat, lon, region = table[hit]
        if pts and (pts[-1]["lat"], pts[-1]["lon"]) == (lat, lon):
            pts[-1]["branches"].append(name)
            continue
        pts.append({"lat": lat, "lon": lon, "region": region, "branch": hit, "branches": [name]})
    return pts
