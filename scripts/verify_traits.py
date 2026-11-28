"""Cross-check curated trait alleles against Ensembl (GRCh37).

For every rsID in the curated YAML this reports the forward-strand alleles Ensembl knows,
the global minor allele, and, for coding variants, which amino acid each allele encodes
(from VEP). Rules may declare ``expect: {gene: ALDH2, aa: K}`` meaning "the allele this
rule counts encodes lysine in ALDH2". Those expectations are asserted, so a strand flip in
a trait file fails loudly.

    python scripts/verify_traits.py          # report + check expectations
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from build_proxies import API, CACHE, get_json

from genebrowser.curated import load_traits

THREE = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
         "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
         "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V"}


def allele_aas(rsid: str) -> dict[str, dict[str, set[str]]]:
    """gene -> {forward allele -> amino acids it encodes} from VEP missense consequences."""
    data = get_json(f"{API}/vep/human/id/{rsid}") or []
    out: dict[str, dict[str, set[str]]] = {}
    for rec in data:
        ref = rec.get("allele_string", "").split("/")[0]
        for tc in rec.get("transcript_consequences", []):
            aas = tc.get("amino_acids")
            if not aas or "/" not in aas or not tc.get("gene_symbol"):
                continue
            ref_aa, alt_aa = aas.split("/")
            g = out.setdefault(tc["gene_symbol"], {})
            g.setdefault(ref, set()).add(ref_aa)
            g.setdefault(tc["variant_allele"], set()).add(alt_aa)
    return out


def main() -> int:
    CACHE.mkdir(exist_ok=True)
    failures = 0
    for t in load_traits():
        rule = t.rule
        counted = rule.get("allele")
        for rs in t.rsids:
            v = get_json(f"{API}/variation/human/{rs}")
            if not v:
                print(f"{t.id:26} {rs:11} NOT FOUND IN ENSEMBL")
                failures += 1
                continue
            alleles = v["mappings"][0]["allele_string"]
            aas = allele_aas(rs)
            aa_txt = "; ".join(f"{g}: " + ", ".join(f"{a}={'/'.join(sorted(x))}" for a, x in sorted(m.items()))
                               for g, m in aas.items())
            line = f"{t.id:26} {rs:11} alleles {alleles:9} minor {v.get('minor_allele')}@{v.get('MAF')}"
            if counted and rs == rule.get("rsid"):
                ok_allele = counted in alleles.split("/")
                line += f" | counts {counted}{'' if ok_allele else ' <-- NOT AN ENSEMBL ALLELE'}"
                failures += not ok_allele
                exp = rule.get("expect")
                if exp:
                    got = aas.get(exp["gene"], {}).get(counted, set())
                    if exp["aa"] in got:
                        line += f" | expect {exp['gene']} {counted}->{exp['aa']} OK"
                    else:
                        line += f" | expect {exp['gene']} {counted}->{exp['aa']} FAILED (VEP: {got or 'none'})"
                        failures += 1
            print(line + (f"\n{'':38}VEP {aa_txt}" if aa_txt else ""))
    print(f"\n{failures} problem(s)")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
