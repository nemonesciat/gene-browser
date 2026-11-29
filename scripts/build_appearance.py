"""Build the appearance variant panel: forward-strand alleles and 1000 Genomes frequencies.

Maintainer script. It sends only rsIDs to Ensembl - never anyone's genotypes - and writes
``genebrowser/data/appearance_panel.json``.

Every ``aa`` expectation declared in ``appearance.NOTES`` (and in ``MC1R_AA``) is asserted
against Ensembl's VEP output, so a strand flip or a mistyped allele in the annotations fails
the build instead of quietly shipping the wrong letter.

    python scripts/build_appearance.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from build_proxies import API, CACHE, get_json

from genebrowser import ancestry
from genebrowser.appearance import MC1R_AA, NOTE_BY_RS, PANEL_RSIDS

OUT = ROOT / "src" / "genebrowser" / "data" / "appearance_panel.json"
POPS = list(ancestry.POP_INFO)
PREFIX = "1000GENOMES:phase_3:"


def amino_acids(rsid: str) -> dict[str, dict[str, str]]:
    """gene -> {forward allele -> amino acid it encodes}, from VEP missense consequences.

    VEP reports a consequence only for the *alternate* alleles, so the reference allele is
    added from each record's own allele_string. Without it, a site where the reference
    genome happens to carry the derived allele (rs1426654 is one) looks unannotated.
    """
    out: dict[str, dict[str, str]] = {}
    for rec in get_json(f"{API}/vep/human/id/{rsid}") or []:
        ref_allele = (rec.get("allele_string") or "").split("/")[0]
        for tc in rec.get("transcript_consequences", []):
            aas, gene = tc.get("amino_acids"), tc.get("gene_symbol")
            if not aas or "/" not in aas or not gene:
                continue
            ref_aa, alt_aa = aas.split("/")[:2]
            g = out.setdefault(gene, {})
            g[tc["variant_allele"]] = alt_aa
            if ref_allele in set("ACGT"):
                g.setdefault(ref_allele, ref_aa)
    return out


def peak(freqs: dict[str, dict[str, float]], allele: str) -> float:
    """Highest frequency this allele reaches in any reference population."""
    return max(freqs.get(allele, {}).values(), default=0.0)


def main() -> None:
    CACHE.mkdir(exist_ok=True)
    variants: dict[str, dict] = {}
    problems: list[str] = []

    for rsid in PANEL_RSIDS:
        v = get_json(f"{API}/variation/human/{rsid}?pops=1")
        if not v or not v.get("mappings"):
            problems.append(f"{rsid}: no Ensembl variation record")
            continue
        m = v["mappings"][0]
        freqs: dict[str, dict[str, float]] = {}
        for row in v.get("populations", []):
            name = row.get("population", "")
            if not name.startswith(PREFIX):
                continue
            code = name[len(PREFIX):]
            if code in ancestry.POP_INFO:
                freqs.setdefault(row["allele"], {})[code] = round(row["frequency"], 4)

        anc = m.get("ancestral_allele")
        alleles = [a for a in (m.get("allele_string") or "").split("/") if a in set("ACGT")]
        others = [a for a in alleles if a != anc]
        # The derived allele of interest is the non-ancestral one that actually segregates:
        # pick the one reaching the highest frequency in any reference population.
        derived = max(others, key=lambda a: peak(freqs, a)) if others else None

        aas = amino_acids(rsid)
        expect = dict(NOTE_BY_RS.get(rsid, {}).get("aa") or {})
        if rsid in MC1R_AA and derived:
            expect.setdefault(derived, MC1R_AA[rsid])
        for allele, want in expect.items():
            got = {g: t.get(allele) for g, t in aas.items() if allele in t}
            if want not in got.values():
                problems.append(f"{rsid}: expected allele {allele} to encode {want}, "
                                f"Ensembl says {got or 'no missense consequence'}")

        variants[rsid] = {
            "alleles": m.get("allele_string"), "location": m.get("location"),
            "ancestral": anc, "derived": derived,
            "minor_allele": v.get("minor_allele"), "maf": v.get("MAF"),
            "consequence": v.get("most_severe_consequence"),
            "amino_acids": aas, "freqs": freqs,
        }
        print(f"{rsid:12} {m.get('allele_string'):10} anc={anc} derived={derived}", flush=True)

    if problems:
        print("\nFAILED:")
        for p in problems:
            print("  -", p)
        raise SystemExit(1)

    OUT.write_text(json.dumps({
        "_meta": {
            "source": "Ensembl GRCh37 REST (variation + VEP); frequencies from 1000 Genomes "
                      "phase 3",
            "license": "1000 Genomes data are open; Ensembl is Apache 2.0",
            "variants": len(variants),
        },
        "pop_groups": {code: info[1] for code, info in ancestry.POP_INFO.items()},
        "pop_names": {code: info[0] for code, info in ancestry.POP_INFO.items()},
        "variants": variants,
    }, indent=1), encoding="utf-8")
    print(f"\nwrote {OUT} ({len(variants)} variants, {OUT.stat().st_size / 1024:.0f} KB)")


if __name__ == "__main__":
    main()
