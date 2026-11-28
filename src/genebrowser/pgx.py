"""Pharmacogene star-allele calling from array data, using CPIC allele definitions.

Data: the CPIC database API (https://api.cpicpgx.org), downloaded on demand to
~/.genebrowser/pgx with ``genebrowser db fetch pharmacogenes``. It is not bundled with
Gene Browser because its redistribution licence could not be confirmed.

Method (deliberately conservative):
  1. For each gene, CPIC lists variant positions (with rsIDs) and, for each star allele, the
     variant base at the positions that define it. Bases are on the forward genomic strand,
     the same strand as consumer raw files.
  2. Only positions your chip tested can be used. Star alleles defined by untested positions
     can't be told apart from the reference allele.
  3. Every pair of alleles (diplotype) consistent with your genotypes at all tested positions is
     a candidate. Each candidate's phenotype comes from CPIC's diplotype table.
  4. If all candidates agree on a phenotype, it's reported as likely; otherwise the possible
     phenotypes are listed. Untested defining variants are always listed.
"""

from __future__ import annotations

import json
import re
import urllib.parse
import urllib.request
from itertools import combinations_with_replacement

from . import __version__, store

API = "https://api.cpicpgx.org/v1/"
GENES = ["CYP2C19", "CYP2C9", "CYP3A5", "CYP2B6", "CYP4F2", "VKORC1", "DPYD", "TPMT", "NUDT15",
         "SLCO1B1", "ABCG2", "UGT1A1"]
DRUGS = {
    "CYP2C19": "clopidogrel, citalopram/escitalopram, sertraline, proton-pump inhibitors, voriconazole",
    "CYP2C9": "warfarin, phenytoin, NSAIDs such as celecoxib and ibuprofen, siponimod",
    "CYP3A5": "tacrolimus",
    "CYP2B6": "efavirenz, methadone",
    "CYP4F2": "warfarin (dose)",
    "VKORC1": "warfarin (dose)",
    "DPYD": "fluoropyrimidines (5-fluorouracil, capecitabine)",
    "TPMT": "thiopurines (azathioprine, mercaptopurine, thioguanine)",
    "NUDT15": "thiopurines (azathioprine, mercaptopurine, thioguanine)",
    "SLCO1B1": "statins, especially simvastatin",
    "ABCG2": "rosuvastatin",
    "UGT1A1": "atazanavir, irinotecan",
}
LICENSE = "CPIC database (cpicpgx.org); downloaded for local use. Check CPIC's terms before redistributing."
_LOC = re.compile(r"g\.\d+([ACGT])>")


def data_dir():
    d = store.home() / "pgx"
    d.mkdir(exist_ok=True)
    return d


def _get(path: str, **params) -> list:
    url = API + path + ("?" + urllib.parse.urlencode(params, safe="(),.*/=") if params else "")
    req = urllib.request.Request(url, headers={"User-Agent": f"gene-browser/{__version__}", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read())


def fetch() -> int:
    n = 0
    for gene in GENES:
        locs = _get("sequence_location", genesymbol=f"eq.{gene}", select="id,dbsnpid,chromosomelocation,position")
        defs = _get("allele_definition", genesymbol=f"eq.{gene}", select="id,name,matchesreferencesequence,structuralvariation")
        ids = ",".join(str(d["id"]) for d in defs)
        values = _get("allele_location_value", alleledefinitionid=f"in.({ids})",
                      select="alleledefinitionid,locationid,variantallele") if ids else []
        funcs = _get("allele", genesymbol=f"eq.{gene}", select="name,clinicalfunctionalstatus")
        dips = _get("diplotype", genesymbol=f"eq.{gene}", select="diplotype,generesult")
        (data_dir() / f"{gene}.json").write_text(json.dumps(
            {"gene": gene, "locations": locs, "definitions": defs, "values": values,
             "functions": funcs, "diplotypes": dips}), encoding="utf-8")
        n += 1
    con = store.connect()
    store.record_source(con, "cpic_pharmacogenes", n, "api.cpicpgx.org", LICENSE)
    con.close()
    return n


def available() -> bool:
    return any(data_dir().glob("*.json"))


def call_gene(data: dict, genome) -> dict:
    gene = data["gene"]
    loc_by_id = {}
    for loc in data["locations"]:
        m = _LOC.match(loc.get("chromosomelocation") or "")
        if loc.get("dbsnpid") and m:
            loc_by_id[loc["id"]] = {"rsid": loc["dbsnpid"], "ref": m.group(1)}
    # star allele -> {location id: variant base}
    alleles: dict[str, dict[int, str]] = {}
    for d in data["definitions"]:
        if d.get("structuralvariation"):
            continue  # deletions / duplications: not callable from SNP arrays
        alleles[d["name"]] = {}
    name_of = {d["id"]: d["name"] for d in data["definitions"]}
    reference = {d["name"] for d in data["definitions"] if d.get("matchesreferencesequence")}
    # Defining variants we can never see on an array (indels, positions without an rsID).
    hidden: dict[str, int] = {n: 0 for n in alleles}
    ref_value = {v["locationid"]: v["variantallele"] for v in data["values"]
                 if name_of.get(v["alleledefinitionid"]) in reference}
    for v in data["values"]:
        nm = name_of.get(v["alleledefinitionid"])
        if nm not in alleles:
            continue
        loc = loc_by_id.get(v["locationid"])
        if loc is None or v["variantallele"] not in ("A", "C", "G", "T"):
            if v["variantallele"] != ref_value.get(v["locationid"], (loc or {}).get("ref")):
                hidden[nm] += 1
            continue
        if v["variantallele"] != loc["ref"]:
            alleles[nm][v["locationid"]] = v["variantallele"]
    # The reference allele (e.g. *1) is listed with the reference base at every position;
    # CPIC doesn't always flag it, so recognise it by content too.
    has_values = {name_of.get(v["alleledefinitionid"]) for v in data["values"]}
    reference |= {n for n in alleles if n in has_values and not alleles[n] and not hidden[n]}

    tested, untested = {}, []
    for lid, loc in loc_by_id.items():
        c = genome.get(loc["rsid"])
        if c is not None and c.is_snv and len(c.alleles) == 2:
            tested[lid] = c.alleles
        elif any(lid in a for a in alleles.values()):
            untested.append(loc["rsid"])
    if not tested:
        return {"gene": gene, "status": "no_data", "tested": [], "untested": sorted(set(untested))}

    def expected(a: str, lid: int) -> str:
        return alleles[a].get(lid, loc_by_id[lid]["ref"])

    names = list(alleles)
    cands = []
    for a, b in combinations_with_replacement(names, 2):
        if all(sorted(expected(a, lid) + expected(b, lid)) == sorted(geno) for lid, geno in tested.items()):
            cands.append((a, b))
    # Prefer explanations that don't invoke variants at untested positions (parsimony).
    def untested_load(dip):
        return sum(hidden[x] + sum(1 for lid in alleles[x] if lid not in tested)
                   + (0 if alleles[x] or x in reference else 1) for x in dip)
    if cands:
        best = min(untested_load(c) for c in cands)
        likely = [c for c in cands if untested_load(c) == best]
    else:
        likely = []
    pheno = {}
    for d in data["diplotypes"]:
        pheno[d["diplotype"]] = d["generesult"]

    def look(a, b):
        return pheno.get(f"{a}/{b}") or pheno.get(f"{b}/{a}")

    results = sorted({look(a, b) for a, b in likely if look(a, b)})
    func = {f["name"]: f["clinicalfunctionalstatus"] for f in data["functions"]}
    if likely and not results:  # no diplotype table (e.g. CYP4F2): describe the two alleles instead
        named = [sorted(func.get(x) for x in dip if func.get(x)) for dip in likely]
        results = sorted({" + ".join(n) for n in named if n}) or ["CPIC gives no phenotype for this gene"]
    return {
        "gene": gene,
        "drugs": DRUGS.get(gene, ""),
        "status": "ok" if likely else "unexplained",
        "assumes_untested_absent": len(cands) > len(likely),
        "diplotypes": [f"{a}/{b}" for a, b in likely][:12],
        "n_candidates": len(cands),
        "phenotypes": results,
        "phenotype": results[0] if len(results) == 1 else None,
        "allele_functions": {x: func.get(x) for a, b in likely[:12] for x in (a, b)},
        "tested": sorted({loc_by_id[lid]["rsid"] + ":" + g for lid, g in tested.items()}),
        "untested": sorted(set(untested)),
    }


def call_all(genome) -> list[dict] | None:
    if not available():
        return None
    out = []
    for gene in GENES:
        f = data_dir() / f"{gene}.json"
        if f.exists():
            out.append(call_gene(json.loads(f.read_text(encoding="utf-8")), genome))
    return out
