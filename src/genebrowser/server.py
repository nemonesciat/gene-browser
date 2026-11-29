"""Local web app: ``genebrowser serve``.

A small JSON API plus a static single-page UI, served only on 127.0.0.1. The genome is
held in memory for the lifetime of the process and never written to disk.
"""

from __future__ import annotations

import bisect
import contextlib
import json
import mimetypes
import re
import threading
import webbrowser
from collections import defaultdict
from dataclasses import asdict
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from importlib import resources
from urllib.parse import parse_qs, unquote, urlparse

from . import (
    __version__,
    analyze,
    ancestry,
    community,
    curated,
    gwas_scores,
    history,
    installer,
    lineage,
    lineage_ages,
    lineage_geo,
    lineage_info,
    overlays,
    qc,
    report,
    risk,
    store,
)
from .curated import TraitResult, evaluate_all, load_traits
from .evidence import CATEGORIES, TIERS
from .genome import Genome
from .genomeref import CENTROMERES, CHROMOSOMES, LENGTHS
from .parsers import UnsupportedFormatError, load_genome_bytes
from .proxies import proxy_table

MAX_UPLOAD = 200 * 1024 * 1024
_GENE_SPLIT = re.compile(r"\s+-\s+|,\s*|;\s*")


def _display_chrom(chrom: str) -> str:
    """Pseudo-autosomal markers ('XY', Ancestry code 25) use X coordinates; draw them on X."""
    return "X" if chrom == "XY" else chrom


def trait_to_dict(r: TraitResult, genome: Genome) -> dict:
    t = r.trait
    positions = []
    table = proxy_table()
    for rs in t.rsids:
        c = genome.get(rs)
        if c:
            positions.append({"rsid": rs, "chrom": c.chrom, "pos": c.pos})
        elif rs in r.proxies and rs in table:  # inferred via a proxy: place at the target
            positions.append({"rsid": rs, "chrom": table[rs]["chrom"], "pos": table[rs]["pos"]})
    return {
        "proxies": r.proxies, "qc": r.qc, "risk": r.risk, "source": t.source,
        "rule_inheritance": t.rule.get("inheritance", "autosomal"),
        "id": t.id, "title": t.title, "category": t.category,
        "category_name": CATEGORIES[t.category], "evidence": t.evidence,
        "evidence_name": TIERS[t.evidence]["name"], "genes": t.genes,
        "description": t.description, "caveats": t.caveats, "sensitive": t.sensitive,
        "references": t.references, "rsids": t.rsids, "status": r.status, "label": r.label,
        "summary": r.summary, "flag": r.flag, "genotypes": r.genotypes, "positions": positions,
    }


class Session:
    """Everything derived from one loaded genome."""

    def __init__(self, genome: Genome, name: str, include_sensitive: bool = False):
        self.genome = genome
        self.name = name
        self.include_sensitive = include_sensitive
        self.analysis = analyze.run(genome, include_sensitive=include_sensitive)
        self._index()
        # The origins estimate takes several seconds; start it now so the page is ready.
        self._origins_lock = threading.Lock()
        self._story_lock = threading.Lock()
        threading.Thread(target=lambda: (self.ancestry_view(), self.story_view()), daemon=True).start()

    # -- indexes ------------------------------------------------------------------

    def _index(self) -> None:
        g = self.genome
        self.traits = [trait_to_dict(r, g) for r in self.analysis.traits]

        # sorted positions per chromosome for fast range queries
        per: dict[str, list] = defaultdict(list)
        for c in g.calls.values():
            per[_display_chrom(c.chrom)].append(c)
        self.by_chrom = {k: sorted(v, key=lambda c: c.pos) for k, v in per.items()}
        self.pos_index = {k: [c.pos for c in v] for k, v in self.by_chrom.items()}

        findings: list[dict] = []
        genes: dict[str, dict] = {}

        def gene_entry(name: str, chrom: str, pos: int) -> dict:
            e = genes.setdefault(name, {"gene": name, "chrom": chrom, "pos": pos, "traits": [],
                                        "clinvar": [], "gwas_traits": set(), "rsids": set()})
            return e

        for t in self.traits:
            for p in t["positions"]:
                findings.append({"kind": "curated", "rsid": p["rsid"], "chrom": p["chrom"],
                                 "pos": p["pos"], "label": t["title"],
                                 "detail": t["label"] or "not determined", "flag": t["flag"],
                                 "ref": t["id"]})
                for gn in t["genes"]:
                    e = gene_entry(gn, p["chrom"], p["pos"])
                    if t["id"] not in [x["id"] for x in e["traits"]]:
                        e["traits"].append({"id": t["id"], "title": t["title"],
                                            "label": t["label"], "evidence": t["evidence"]})
                    e["rsids"].add(p["rsid"])

        for h in self.analysis.clinvar or []:
            c = g.get(h.rsid)
            findings.append({"kind": "clinvar", "rsid": h.rsid, "chrom": c.chrom, "pos": c.pos,
                             "label": f"{h.gene} {h.significance}",
                             "detail": "; ".join(h.phenotypes[:2]), "flag": "notable",
                             "ref": h.rsid})
            if h.gene:
                for gn in h.gene.split(";"):
                    e = gene_entry(gn, c.chrom, c.pos)
                    e["clinvar"].append({"rsid": h.rsid, "significance": h.significance,
                                         "stars": h.stars})
                    e["rsids"].add(h.rsid)

        gwas_by_snp: dict[str, list] = defaultdict(list)
        for grp in self.analysis.gwas or []:
            for hit in grp.hits:
                if hit["copies"]:
                    gwas_by_snp[hit["rsid"]].append(grp.trait)
                for gn in _GENE_SPLIT.split(hit["gene"] or ""):
                    gn = gn.strip()
                    if gn and gn != "NR":
                        c = g.get(hit["rsid"])
                        e = gene_entry(gn, c.chrom, c.pos)
                        e["gwas_traits"].add(grp.trait)
                        e["rsids"].add(hit["rsid"])
        for rs, traits in gwas_by_snp.items():
            c = g.get(rs)
            findings.append({"kind": "gwas", "rsid": rs, "chrom": c.chrom, "pos": c.pos,
                             "label": f"{len(traits)} GWAS trait{'s' if len(traits) != 1 else ''}",
                             "detail": ", ".join(sorted(set(traits))[:4]), "flag": "info",
                             "ref": rs})

        self.findings = findings
        self.findings_by_chrom: dict[str, list] = defaultdict(list)
        for f in findings:
            f["chrom"] = _display_chrom(f["chrom"])
            self.findings_by_chrom[f["chrom"]].append(f)
        self.genes = sorted(
            ({**e, "gwas_traits": sorted(e["gwas_traits"]), "rsids": sorted(e["rsids"])}
             for e in genes.values()),
            key=lambda e: (-(len(e["traits"]) * 100 + len(e["clinvar"]) * 10 + len(e["gwas_traits"])),
                           e["gene"]))
        self.gene_map = {e["gene"].upper(): e for e in self.genes}

    # -- API views ------------------------------------------------------------------

    def summary(self) -> dict:
        a, g = self.analysis, self.genome
        classes = {"homozygous": 0, "heterozygous": 0, "haploid": 0, "no_call": 0, "other": 0}
        for c in g.calls.values():
            if not c.is_called:
                classes["no_call"] += 1
            elif not c.is_snv:
                classes["other"] += 1
            elif len(c.alleles) == 1:
                classes["haploid"] += 1
            elif c.alleles[0] == c.alleles[1]:
                classes["homozygous"] += 1
            else:
                classes["heterozygous"] += 1
        chroms = []
        for ch in CHROMOSOMES:
            calls = self.by_chrom.get(ch, [])
            dip = [c for c in calls if c.is_snv and len(c.alleles) == 2]
            het = sum(c.alleles[0] != c.alleles[1] for c in dip)
            chroms.append({"chrom": ch, "markers": len(calls),
                           "called": sum(c.is_called for c in calls),
                           "het_rate": het / len(dip) if dip else None,
                           "findings": len(self.findings_by_chrom.get(ch, []))})
        tiers = defaultdict(lambda: defaultdict(int))
        for t in self.traits:
            tiers[t["category"]][t["evidence"]] += 1
        return {
            "name": self.name, "version": __version__, "stats": g.stats(),
            "genotype_classes": classes, "chromosomes": chroms,
            "trait_counts": {
                "total": len(self.traits),
                "called": sum(t["status"] == "called" for t in self.traits),
                "notable": sum(t["flag"] == "notable" and t["status"] == "called" for t in self.traits),
                "hidden_sensitive": a.hidden_sensitive,
                "by_category": [{"category": c, "name": CATEGORIES[c], **dict(tiers[c])}
                                for c in CATEGORIES if c in tiers],
            },
            "notable": [t for t in self.traits if t["flag"] == "notable" and t["status"] == "called"],
            "clinvar_count": None if a.clinvar is None else len(a.clinvar),
            "gwas_count": None if a.gwas is None else len(a.gwas),
            "pgs_count": None if a.pgs is None else len(a.pgs),
            "gene_count": len(self.genes),
            "highlights": self.highlights(),
            "explore_count": None if a.trait_scores is None else len(a.trait_scores),
            "carrier_count": None if a.carriers is None else sum(
                1 for f in a.carriers if (f.get("qc") or {}).get("level") != "probable_false_positive"),
            "include_sensitive": self.include_sensitive,
            "tiers": TIERS, "categories": CATEGORIES,
        }

    def genome_map(self) -> dict:
        out = []
        for ch in CHROMOSOMES:
            length = LENGTHS[ch]
            nbins = max(4, round(length / 5e6))
            bins = [0] * nbins
            for p in self.pos_index.get(ch, []):
                bins[min(nbins - 1, int(p / length * nbins))] += 1
            out.append({"chrom": ch, "length": length, "centromere": CENTROMERES.get(ch),
                        "density": bins,
                        "findings": [{k: f[k] for k in ("kind", "rsid", "pos", "label", "flag")}
                                     for f in self.findings_by_chrom.get(ch, [])]})
        return {"chromosomes": out}

    def chromosome(self, ch: str, start: int, end: int, nbins: int) -> dict:
        length = LENGTHS.get(ch, 0)
        end = min(end or length, length)
        span = max(1, end - start)
        nbins = max(10, min(nbins, 1000))
        counts, hets, dips = [0] * nbins, [0] * nbins, [0] * nbins
        calls = self.by_chrom.get(ch, [])
        pos = self.pos_index.get(ch, [])
        lo, hi = bisect.bisect_left(pos, start), bisect.bisect_right(pos, end)
        for c in calls[lo:hi]:
            b = min(nbins - 1, int((c.pos - start) / span * nbins))
            counts[b] += 1
            if c.is_snv and len(c.alleles) == 2:
                dips[b] += 1
                hets[b] += c.alleles[0] != c.alleles[1]
        bins = [{"start": start + i * span // nbins, "end": start + (i + 1) * span // nbins,
                 "markers": counts[i], "het": hets[i] / dips[i] if dips[i] else None}
                for i in range(nbins)]
        findings = [f for f in self.findings_by_chrom.get(ch, []) if start <= f["pos"] <= end]
        return {"chrom": ch, "length": length, "start": start, "end": end,
                "centromere": CENTROMERES.get(ch), "markers_in_view": hi - lo,
                "bins": bins, "findings": findings}

    def markers(self, ch: str, start: int, end: int, offset: int, limit: int) -> dict:
        pos = self.pos_index.get(ch, [])
        lo, hi = bisect.bisect_left(pos, start), bisect.bisect_right(pos, end or 10**10)
        annotated = {f["rsid"]: f["kind"] for f in self.findings_by_chrom.get(ch, [])}
        rows = [{"rsid": c.rsid, "pos": c.pos, "genotype": c.alleles or "--",
                 "annotated": annotated.get(c.rsid)}
                for c in self.by_chrom.get(ch, [])[lo + offset: min(hi, lo + offset + limit)]]
        return {"total": hi - lo, "offset": offset, "rows": rows}

    def snp(self, rsid: str) -> dict:
        c = self.genome.get(rsid)
        out = {"rsid": rsid, "found": c is not None,
               "call": None if c is None else {"chrom": c.chrom, "pos": c.pos,
                                               "genotype": c.alleles or "--"},
               "traits": [t for t in self.traits if rsid in t["rsids"]],
               "clinvar": [], "gwas": [], "pgs": []}
        if store.db_path().exists():
            con = store.connect()
            try:
                out["clinvar"] = [dict(r) for r in con.execute(
                    "SELECT gene,name,significance,stars,review_status,phenotypes,ref,alt,variation_id "
                    "FROM clinvar WHERE rsid=?", (rsid,))]
                out["gwas"] = [dict(r) for r in con.execute(
                    "SELECT trait,mapped_trait,risk_allele,gene,p_value,effect,ci_text,risk_freq,pubmed "
                    "FROM gwas WHERE rsid=? ORDER BY p_value LIMIT 200", (rsid,))]
                out["pgs"] = [dict(r) for r in con.execute(
                    "SELECT w.pgs_id, s.trait, w.effect_allele, w.weight FROM pgs_weights w "
                    "JOIN pgs_scores s USING(pgs_id) WHERE w.rsid=?", (rsid,))]
            finally:
                con.close()
        return out

    def _category_map(self) -> dict[str, str]:
        if getattr(self, "_cats", None) is None:
            self._cats = {}
            if store.db_path().exists():
                con = store.connect()
                self._cats = dict(con.execute("SELECT term, parent FROM efo_map"))
                con.close()
        return self._cats

    def highlights(self) -> dict:
        """Headline results for the overview cards (only what's already computed or cheap)."""
        out = {}
        with contextlib.suppress(Exception):  # highlights are optional
            lin = self.lineage()
            for k in ("mt", "y"):
                c = lin.get(k) or {}
                if c.get("status") == "ok":
                    out[k] = c.get("short_name") or c.get("haplogroup")
        anc = getattr(self, "_ancestry", None)
        est = (anc or {}).get("estimate") or {}
        if est.get("status") == "ok":
            top = max(est["continental"], key=lambda c: c["share"])
            out["origins"] = {"name": top["name"], "share": top["share"]}
        if self.analysis.carriers is not None:
            out["carriers"] = sum(1 for f in self.analysis.carriers
                                  if (f.get("qc") or {}).get("level") != "probable_false_positive")
        return out

    def _descriptions(self) -> dict[str, dict]:
        if getattr(self, "_desc", None) is None:
            self._desc = {}
            if store.db_path().exists():
                con = store.connect()
                self._desc = {r["term"]: dict(r) for r in con.execute("SELECT * FROM trait_info")}
                con.close()
        return self._desc

    def describe(self, trait: str) -> dict | None:
        d = self._descriptions()
        t = trait.lower()
        if t in d:
            return d[t]
        for part in t.split(", "):
            if part in d:
                return d[part]
        return _generated_description(t)

    def _category(self, trait: str) -> str:
        cats = self._category_map()
        t = trait.lower()
        if t in cats:
            return cats[t]
        for part in t.split(", "):
            if part in cats:
                return cats[part]
        return "Other trait"

    def pub_groups(self) -> dict[str, dict[str, float]]:
        """Share of each publication's participants in each population group."""
        if getattr(self, "_pubgroups", None) is None:
            self._pubgroups = {}
            if store.db_path().exists():
                con = store.connect()
                totals: dict[str, dict[str, float]] = {}
                for pub, anc, n in con.execute("SELECT pubmed, ancestry, n FROM study_ancestry"):
                    g = _ancestry_group(anc)
                    totals.setdefault(pub, {}).setdefault(g, 0.0)
                    totals[pub][g] += n
                con.close()
                for pub, d in totals.items():
                    tot = sum(d.values()) or 1
                    self._pubgroups[pub] = {g: v / tot for g, v in d.items()}
        return self._pubgroups

    def study_group(self, pubmed: str) -> str:
        shares = self.pub_groups().get(pubmed or "")
        if not shares:
            return "UNK"
        g, v = max(shares.items(), key=lambda kv: kv[1])
        return g if v >= 0.5 else "MIX"

    def explore(self, pop: str = "") -> dict | None:
        if self.analysis.trait_scores is None:
            return None
        pop = pop.upper()
        if pop and pop in POP_GROUPS:
            cache = getattr(self, "_explore_pop", {})
            if pop not in cache:
                import copy
                groups = []
                for grp in self.analysis.gwas or []:
                    hits = [h for h in grp.hits if self.study_group(h["pubmed"]) == pop]
                    if hits:
                        g2 = copy.copy(grp)
                        g2.hits = hits
                        groups.append(g2)
                cache[pop] = gwas_scores.score_all(groups, self.genome)
                self._explore_pop = cache
            scores, inflation = cache[pop]
        else:
            scores, inflation = self.analysis.trait_scores, self.analysis.score_inflation
        items = []
        studied_by_trait = {}
        for grp in self.analysis.gwas or []:
            c: dict[str, int] = {}
            for h in grp.hits:
                g = self.study_group(h["pubmed"])
                c[g] = c.get(g, 0) + 1
            studied_by_trait[grp.trait] = c
        for sc in scores:
            info = self.describe(sc.trait)
            items.append({"trait": sc.trait, "category": self._category(sc.trait), "loci": sc.loci,
                          "z": sc.z, "percentile": sc.percentile, "band": sc.band,
                          "raising": sc.raising_alleles, "expected": sc.expected,
                          "definition": info["definition"] if info else None,
                          "studied": studied_by_trait.get(sc.trait, {})})
        counts: dict[str, int] = defaultdict(int)
        for it in items:
            counts[it["category"]] += 1
        return {"inflation": inflation, "items": items, "pop": pop if pop in POP_GROUPS else "",
                "pop_names": POP_GROUPS,
                "categories": sorted(counts.items(), key=lambda kv: -kv[1])}

    def explore_trait(self, name: str) -> dict | None:
        for sc in self.analysis.trait_scores or []:
            if sc.trait == name:
                info = self.describe(sc.trait)
                pubs = {h["rsid"]: h["pubmed"] for h in next((g.hits for g in self.analysis.gwas or [] if g.trait == name), [])}
                for snp in sc.snps:
                    snp["study_group"] = self.study_group(pubs.get(snp["rsid"], ""))
                return {"trait": sc.trait, "category": self._category(sc.trait), "loci": sc.loci,
                        "definition": info["definition"] if info else None,
                        "efo_id": info["efo_id"] if info else None,
                        "synonyms": info["synonyms"] if info else None,
                        "z": sc.z, "percentile": sc.percentile, "band": sc.band,
                        "raising": sc.raising_alleles, "expected": sc.expected, "snps": sc.snps,
                        "inflation": self.analysis.score_inflation}
        return None

    def refresh_traits(self) -> None:
        """Re-evaluate curated + user traits after the user adds or removes some."""
        results, hidden = evaluate_all(load_traits(), self.genome, self.include_sensitive)
        if store.db_path().exists():
            con = store.connect()
            try:
                st = self.genome.stats()
                male = st["inferred_chromosomal_sex"].startswith("XY")
                if self.analysis.clinvar is not None:
                    analyze._trait_qc(results, self.genome, con, qc.platform_for(self.genome.source_format), male)
                risk.attach(results, con)
            finally:
                con.close()
        self.analysis.traits, self.analysis.hidden_sensitive = results, hidden
        self._lineage = self._ancestry = None
        self._index()

    def rescore_pgs(self) -> None:
        con = store.connect()
        try:
            self.analysis.pgs = analyze.score_pgs(self.genome, con)
        finally:
            con.close()

    def gwas_suggest(self, q: str) -> list[dict]:
        """Strongest GWAS Catalog associations for a trait at markers in this genome."""
        q = q.strip().lower()
        if len(q) < 3 or not store.db_path().exists():
            return []
        con = store.connect()
        try:
            # Filter by trait in SQL, then by "on your chip" in memory (much faster than
            # loading every rsID into a temp table per search).
            rows = [r for r in con.execute(
                "SELECT * FROM gwas WHERE lower(mapped_trait) LIKE ? OR lower(trait) LIKE ? "
                "ORDER BY p_value LIMIT 5000", (f"%{q}%", f"%{q}%")) if r["rsid"] in self.genome.calls][:400]
        finally:
            con.close()
        out, seen = [], set()
        comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
        for r in rows:
            if r["rsid"] in seen:
                continue
            c = self.genome.get(r["rsid"])
            if c is None or not c.is_snv:
                continue
            allele = r["risk_allele"]
            note = ""
            if allele not in c.alleles and comp.get(allele) in c.alleles and \
                    set(c.alleles) | {allele} != {"A", "T"} and set(c.alleles) | {allele} != {"C", "G"}:
                allele, note = comp[allele], "catalog reported the opposite strand; complemented"
            seen.add(r["rsid"])
            out.append({"rsid": r["rsid"], "trait": r["mapped_trait"] or r["trait"], "reported_trait": r["trait"],
                        "gene": r["gene"], "allele": allele, "effect": r["effect"], "ci": r["ci_text"],
                        "p": r["p_value"], "freq": r["risk_freq"], "pubmed": r["pubmed"],
                        "genotype": c.alleles, "copies": c.alleles.count(allele), "note": note})
            if len(out) >= 40:
                break
        return out

    def ancestry_view(self) -> dict:
        """Origins estimate, map layers and population context (cached, computed once)."""
        with self._origins_lock:
            if getattr(self, "_ancestry", None) is None:
                try:
                    self._ancestry = self._build_origins()
                except Exception as e:  # noqa: BLE001 - report instead of hanging the page
                    return {"error": f"Could not compute genetic origins: {e}"}
            return self._ancestry

    def story_view(self) -> dict:
        """Lineage timelines with ages, shared ancestry, history and selection stories (cached)."""
        with self._story_lock:
            if getattr(self, "_story", None) is None:
                try:
                    self._story = self._build_story()
                except Exception as e:  # noqa: BLE001 - report instead of hanging the page
                    return {"error": f"Could not build the human story view: {e}"}
            return self._story

    def synthesis_view(self) -> dict:
        """Pathways, exposures and what stands out, from results already computed."""
        from . import pgx, roh, synthesis
        if getattr(self, "_synthesis", None) is None:
            pleio = []
            # Sensitive traits (APOE above all) are hidden until the user asks to see them, so
            # their variants must not leak back in through this table's copy counts.
            hidden_rs: set[str] = set()
            if not self.include_sensitive:
                from .curated import load_traits
                hidden_rs = {rs for t in load_traits() if t.sensitive for rs in t.rsids}
            if store.db_path().exists():
                con = store.connect()
                store.load_user_rsids(con, self.genome.calls)
                agg: dict[str, dict] = {}
                for rsid, allele, trait, gene in con.execute(
                        "SELECT g.rsid, g.risk_allele, g.trait, g.gene FROM gwas g "
                        "JOIN temp.user_rsids u ON u.rsid = g.rsid"):
                    if rsid in hidden_rs:
                        continue
                    c = self.genome.get(rsid)
                    if not c or not c.is_snv or not allele or allele not in c.alleles:
                        continue
                    d = agg.setdefault(rsid, {"rsid": rsid, "gene": gene or "", "cats": {},
                                              "copies": c.alleles.count(allele)})
                    d["cats"].setdefault(self._category(trait), trait)
                    if gene and not d["gene"]:
                        d["gene"] = gene
                con.close()
                # Count distinct *kinds* of trait, not raw trait names: one metabolomics study
                # measures thousands of molecules, which would otherwise swamp the list with a
                # single experiment rather than showing a variant with genuinely broad effects.
                pleio = sorted(({"rsid": v["rsid"], "gene": v["gene"], "copies": v["copies"],
                                 "n": len(v["cats"]), "cats": sorted(v["cats"]),
                                 "traits": [v["cats"][c] for c in sorted(v["cats"])][:4]}
                                for v in agg.values() if len(v["cats"]) >= 4),
                               key=lambda x: -x["n"])[:15]
            if getattr(self, "_pgx", None) is None and pgx.available():
                self._pgx = pgx.call_all(self.genome)
            if getattr(self, "_roh", None) is None:
                self._roh = roh.detect(self.genome)
            self._synthesis = synthesis.build(self.traits, self.analysis.carriers,
                                              getattr(self, "_pgx", None), self._roh, pleio)
        return self._synthesis

    def archaic_view(self) -> dict | None:
        from . import archaic
        if getattr(self, "_archaic", None) is None:
            gw: dict[str, list[str]] = {}
            p = archaic.panel()
            if p and store.db_path().exists():
                con = store.connect()
                store.load_user_rsids(con, (r[0] for r in p["sites"] if r[0] in self.genome))
                for rs, tr in con.execute("SELECT DISTINCT g.rsid, g.trait FROM gwas g JOIN temp.user_rsids u ON u.rsid = g.rsid"):
                    gw.setdefault(rs, []).append(tr)
                con.close()
            self._archaic = archaic.compute(self.genome, gw) or {}
        return self._archaic or None

    def selection_view(self) -> dict:
        from .sources import selection
        if not store.db_path().exists():
            return {"installed": False, "url": selection.URL}
        con = store.connect()
        try:
            if not selection.installed(con):
                return {"installed": False, "url": selection.URL}
            if getattr(self, "_selection", None) is None:
                self._selection = selection.signals(con, self.genome)
            return {"installed": True, "url": selection.URL, "signals": self._selection}
        finally:
            con.close()

    def _build_story(self) -> dict:
        lin = self.lineage()
        timelines, relatives = {}, {}
        for kind in ("mt", "y"):
            call = lin.get(kind)
            if call and call.get("status") == "ok":
                timelines[kind] = lineage_ages.timeline(kind, call)
                relatives[kind] = lineage_ages.relatives(kind, call)
        panel = ancestry.panel() or {}
        pops = panel.get("pops", [])
        freq_rows = {r[0]: r for r in panel.get("curated", [])}
        stories = []
        for st in history.SELECTION:
            row = freq_rows.get(st["rsid"])
            if not row:
                continue
            _rs, _chrom, _pos, ref, alt, freqs = row
            if st["allele"] not in (ref, alt):
                continue
            f = {p: (v if st["allele"] == alt else round(1 - v, 4)) for p, v in zip(pops, freqs)}
            c = self.genome.get(st["rsid"])
            stories.append({**st, "freqs": f, "genotype": c.alleles if c and c.alleles else None,
                            "your_copies": c.alleles.count(st["allele"]) if c and c.is_snv else None})
        return {"timelines": timelines, "relatives": relatives, "history": history.dataset(),
                "stories": stories, "ages_installed": lineage_ages.available(),
                "lineage_installed": lineage.available()}

    def _build_origins(self) -> dict:
        g = self.genome
        est = ancestry.estimate(g)
        from . import regions
        try:
            regional = regions.estimate(g)
        except Exception as e:  # noqa: BLE001 - keep the continental estimate if this fails
            regional = {"status": "error", "error": str(e)}
        lin = self.lineage()
        paths = {}
        for kind in ("mt", "y"):
            res = lin.get(kind)
            if res and res.get("status") == "ok":
                paths[kind] = {"haplogroup": res.get("short_name") or res["haplogroup"],
                               "points": lineage_geo.path(kind, res["lineage"])}
        # Population frequencies of the allele each curated trait counts.
        freq_by_rs = {v["rsid"]: v for v in ancestry.variant_frequencies(g)}
        variants = []
        for t in self.traits:
            rule = next((tr.trait.rule for tr in self.analysis.traits if tr.trait.id == t["id"]), {})
            rs, allele = rule.get("rsid"), (rule.get("allele") or "").upper()
            v = freq_by_rs.get(rs)
            if not v or rule.get("type") != "allele_count" or allele not in (v["ref"], v["alt"]):
                continue
            freqs = {k: (f if allele == v["alt"] else round(1 - f, 4)) for k, f in v["freqs"].items()}
            variants.append({"trait_id": t["id"], "title": t["title"], "rsid": rs, "allele": allele,
                             "your_copies": None if not v["genotype"] else v["genotype"].count(allele),
                             "freqs": freqs})
        return {
            "estimate": est, "regional": regional, "region_sites": regions.sites(),
            "sites": ancestry.population_sites(), "paths": paths,
            "variants": variants, "resources": community.RESOURCES, "overlays": overlays.dataset(),
            "studies": study_populations(),
        }

    def lineage(self) -> dict:
        """Sex chromosomes, haplogroups and X / mitochondrial findings (cached)."""
        if getattr(self, "_lineage", None) is not None:
            return self._lineage
        g, st = self.genome, self.genome.stats()
        male = st["inferred_chromosomal_sex"].startswith("XY")
        counts = {}
        for ch in ("X", "XY", "Y", "MT"):
            calls = [c for c in g.calls.values() if c.chrom == ch]
            counts[ch] = {"markers": len(calls), "called": sum(c.is_called for c in calls),
                          "two_alleles": sum(len(set(c.alleles)) > 1 for c in calls if c.is_snv)}
        installed = lineage.available()
        mt = lineage.call_mt(g) if installed else None
        y = (lineage.call_y(g) if male else {"status": "no_y"}) if installed else None
        for kind, res in (("mt", mt), ("y", y)):
            if res and res.get("status") == "ok":
                key, text = lineage_info.describe(kind, res["lineage"])
                res["about_branch"], res["about"] = key, text
        by_inh = lambda inh: [t for t in self.traits
                              if t["rule_inheritance"] == inh]
        hits = [asdict(h) for h in (self.analysis.clinvar or [])]
        self._lineage = {
            "sex": st["inferred_chromosomal_sex"], "x_heterozygosity": st["x_heterozygosity"],
            "y_calls": st["y_calls"], "male": male, "counts": counts, "installed": installed,
            "mt": mt, "y": y,
            "x_traits": by_inh("x_linked"), "mt_traits": by_inh("mitochondrial"),
            "clinvar_x": [h for h in hits if g.get(h["rsid"]) and g.get(h["rsid"]).chrom in ("X", "XY")],
            "clinvar_mt": [h for h in hits if g.get(h["rsid"]) and g.get(h["rsid"]).chrom == "MT"],
            "clinvar_installed": self.analysis.clinvar is not None,
        }
        return self._lineage

    def gwas_list(self, q: str) -> list[dict]:
        """Traits are grouped by ontology term (e.g. 'chronotype'), but people search with
        the studies' own wording (e.g. 'morning person'), so match both."""
        q = q.lower().strip()
        if not hasattr(self, "_gwas_search"):
            self._gwas_search = [
                " | ".join({grp.trait, *(h["reported_trait"] for h in grp.hits)}).lower()
                for grp in self.analysis.gwas or []]
        return [{"trait": grp.trait, "tested": grp.tested, "risk_alleles": grp.risk_alleles,
                 "best_p": grp.hits[0]["p"] if grp.hits else None,
                 "also_reported_as": sorted({h["reported_trait"] for h in grp.hits} - {grp.trait})[:3]}
                for grp, text in zip(self.analysis.gwas or [], self._gwas_search)
                if not q or q in text][:2000]

    def gwas_trait(self, name: str) -> dict | None:
        for grp in self.analysis.gwas or []:
            if grp.trait == name:
                info = self.describe(grp.trait)
                return {"trait": grp.trait, "tested": grp.tested,
                        "risk_alleles": grp.risk_alleles, "hits": grp.hits,
                        "definition": info["definition"] if info else None,
                        "efo_id": info["efo_id"] if info else None}
        return None


class App:
    def __init__(self):
        self.session: Session | None = None
        self.lock = threading.Lock()
        self.installer = installer.Installer()
        self.app_mode = False      # packaged program: no console, so the page can quit it
        self.loading: str | None = None
        self.load_error = ""
        self.stop = None

    def load(self, data: bytes, name: str, include_sensitive: bool = False) -> Session:
        genome = load_genome_bytes(data, name)
        s = Session(genome, name, include_sensitive)
        with self.lock:
            self.session = s
        return s

    def reanalyse(self, _key: str = "") -> None:
        """Rebuild the loaded session so a newly installed database is used.

        Every view is derived from the session and cached on it, so replacing the object is
        both the simplest and the most reliable way to let new data through.
        """
        with self.lock:
            s = self.session
        if s is None:
            return
        fresh = Session(s.genome, s.name, s.include_sensitive)
        with self.lock:
            if self.session is s:  # the user may have closed or swapped the file meanwhile
                self.session = fresh


def make_handler(app: App, port_ref: list[int]):
    web = resources.files("genebrowser") / "web"

    class Handler(BaseHTTPRequestHandler):
        server_version = f"GeneBrowser/{__version__}"

        def log_message(self, fmt, *args):  # keep the console quiet (and free of rsIDs)
            pass

        # -- helpers ----------------------------------------------------------------
        def _host_ok(self) -> bool:
            # Defend against DNS rebinding: only answer to loopback host names.
            host = (self.headers.get("Host") or "").lower()
            allowed = {f"127.0.0.1:{port_ref[0]}", f"localhost:{port_ref[0]}"}
            return host in allowed

        def _send(self, status: int, body: bytes, ctype: str) -> None:
            self.send_response(status)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Referrer-Policy", "no-referrer")
            self.send_header("Content-Security-Policy",
                             "default-src 'self'; img-src 'self' data:; style-src 'self' 'unsafe-inline'; "
                             "connect-src 'self'; frame-ancestors 'none'")
            self.end_headers()
            self.wfile.write(body)

        def _json(self, obj, status: int = 200) -> None:
            self._send(status, json.dumps(obj, default=_json_default).encode(), "application/json")

        def _error(self, status: int, msg: str) -> None:
            self._json({"error": msg}, status)

        def _session(self) -> Session | None:
            if app.session is None:
                self._error(HTTPStatus.CONFLICT, "No genome loaded")
            return app.session

        # -- routing ---------------------------------------------------------------
        def do_GET(self):
            if not self._host_ok():
                return self._error(HTTPStatus.FORBIDDEN, "Bad host")
            url = urlparse(self.path)
            q = {k: v[0] for k, v in parse_qs(url.query).items()}
            path = url.path

            if not path.startswith("/api/"):
                name = "index.html" if path in ("/", "") else path.lstrip("/")
                if "/" in name or name.startswith("."):
                    return self._error(404, "Not found")
                f = web / name
                if not f.is_file():
                    return self._error(404, "Not found")
                ctype = mimetypes.guess_type(name)[0] or "application/octet-stream"
                if ctype.startswith("text/") or ctype.endswith("javascript"):
                    ctype += "; charset=utf-8"
                return self._send(200, f.read_bytes(), ctype)

            if path == "/api/status":
                s = app.session
                con = store.connect() if store.db_path().exists() else None
                srcs = store.sources(con) if con else []
                if con:
                    con.close()
                return self._json({"loaded": s is not None, "name": s.name if s else None,
                                   "version": __version__, "sources": srcs,
                                   "db_path": str(store.db_path()),
                                   "loading": app.loading, "load_error": app.load_error,
                                   "app_mode": app.app_mode})
            if path == "/api/glossary":
                from . import glossary
                return self._json(glossary.payload())
            if path == "/api/glossary/group":
                from . import glossary
                return self._json(glossary.describe_group(q.get("label", "")))
            if path == "/api/sources":
                return self._json(app.installer.state())
            if path == "/api/traits/catalog":
                return self._json([{"id": t.id, "title": t.title, "category": t.category,
                                    "evidence": t.evidence, "sensitive": t.sensitive}
                                   for t in load_traits()])

            s = self._session()
            if s is None:
                return
            i = lambda k, d=0: int(q.get(k, d) or d)
            if path == "/api/summary":
                return self._json(s.summary())
            if path == "/api/traits":
                return self._json({"traits": s.traits,
                                   "hidden_sensitive": s.analysis.hidden_sensitive})
            if path == "/api/genes":
                return self._json(s.genes)
            if path.startswith("/api/gene/"):
                e = s.gene_map.get(unquote(path[len("/api/gene/"):]).upper())
                return self._json(e) if e else self._error(404, "Gene not found in your results")
            if path == "/api/genome":
                return self._json(s.genome_map())
            if path.startswith("/api/chromosome/"):
                ch = path.rsplit("/", 1)[1].upper()
                if ch not in LENGTHS:
                    return self._error(404, "Unknown chromosome")
                return self._json(s.chromosome(ch, i("start"), i("end"), i("bins", 300)))
            if path == "/api/markers":
                ch = q.get("chrom", "1").upper()
                return self._json(s.markers(ch, i("start"), i("end"), i("offset"),
                                            min(i("limit", 100), 500)))
            if path.startswith("/api/snp/"):
                return self._json(s.snp(unquote(path[len("/api/snp/"):]).strip().lower()))
            if path == "/api/clinvar":
                return self._json(None if s.analysis.clinvar is None
                                  else [asdict(h) for h in s.analysis.clinvar])
            if path == "/api/gwas":
                return self._json(None if s.analysis.gwas is None else s.gwas_list(q.get("q", "")))
            if path == "/api/gwas/trait":
                r = s.gwas_trait(q.get("name", ""))
                return self._json(r) if r else self._error(404, "Trait not found")
            if path == "/api/custom":
                return self._json([{"id": t.id, "title": t.title, "source": t.source, "rsids": t.rsids,
                                    "category": t.category, "evidence": t.evidence}
                                   for t in load_traits() if t.source != "built-in"])
            if path == "/api/pgs/search":
                try:
                    return self._json(pgs_search(q.get("q", "")))
                except Exception as e:  # noqa: BLE001 - network problems surface to the UI
                    return self._error(502, f"PGS Catalog search failed: {e}")
            if path == "/api/gwas/suggest":
                return self._json(s.gwas_suggest(q.get("q", "")))
            if path == "/api/story":
                view = s.story_view()
                return self._error(500, view["error"]) if "error" in view else self._json(view)
            if path == "/api/origins":
                view = s.ancestry_view()
                return self._error(500, view["error"]) if "error" in view else self._json(view)
            if path == "/api/carrier":
                a = s.analysis
                return self._json({
                    "clinvar_installed": a.clinvar is not None,
                    "inheritance_installed": a.carriers is not None,
                    "findings": a.carriers or [],
                    "risk_traits": [t for t in s.traits if t.get("risk")],
                    "male": s.genome.stats()["inferred_chromosomal_sex"].startswith("XY"),
                })
            if path == "/api/explore":
                return self._json(s.explore(q.get("pop", "")))
            if path == "/api/explore/trait":
                r = s.explore_trait(q.get("name", ""))
                return self._json(r) if r else self._error(404, "Trait not scored")
            if path == "/api/lineage":
                return self._json(s.lineage())
            if path == "/api/bloodtypes":
                from . import bloodtypes
                if getattr(s, "_blood", None) is None:
                    s._blood = bloodtypes.report(s.genome)
                return self._json(s._blood)
            if path == "/api/synthesis":
                return self._json(s.synthesis_view())
            if path == "/api/ancient/lineages":
                from . import ancient_lineages
                if getattr(s, "_anclin", None) is None:
                    lin = s.lineage()
                    mt = (lin.get("mt") or {}).get("lineage") if (lin.get("mt") or {}).get("status") == "ok" else None
                    y = (lin.get("y") or {}).get("lineage") if (lin.get("y") or {}).get("status") == "ok" else None
                    s._anclin = ancient_lineages.find(mt, y) or {}
                return self._json(s._anclin or None)
            if path == "/api/ancient/catalogue":
                from . import ancient_lineages
                return self._json(ancient_lineages.catalogue())
            if path == "/api/ancient/group":
                from . import ancient_lineages
                lin = s.lineage()
                mt = (lin.get("mt") or {}).get("lineage") if (lin.get("mt") or {}).get("status") == "ok" else None
                y = (lin.get("y") or {}).get("lineage") if (lin.get("y") or {}).get("status") == "ok" else None
                g = ancient_lineages.group(q.get("name", ""), mt, y)
                return self._json(g) if g else self._error(404, "No such group")
            if path == "/api/ancient":
                from . import ancient
                if getattr(s, "_ancient", None) is None:
                    s._ancient = ancient.estimate(s.genome) or {}
                return self._json(s._ancient or None)
            if path == "/api/painting":
                from . import painting
                if getattr(s, "_painting", None) is None:
                    s._painting = painting.paint(s.genome) or {}
                return self._json(s._painting or None)
            if path == "/api/appearance":
                from . import appearance
                if getattr(s, "_appearance", None) is None:
                    s._appearance = appearance.report(s.genome, s.analysis.gwas)
                return self._json(s._appearance)
            if path == "/api/skin":
                from . import skin
                if getattr(s, "_skin", None) is None:
                    s._skin = skin.report(s.genome)
                return self._json(s._skin)
            if path == "/api/quality":
                from . import quality
                if getattr(s, "_quality", None) is None:
                    s._quality = quality.report(s.genome)
                return self._json(s._quality)
            if path == "/api/roh":
                from . import roh
                if getattr(s, "_roh", None) is None:
                    s._roh = roh.detect(s.genome)
                return self._json(s._roh)
            if path == "/api/archaic":
                return self._json(s.archaic_view())
            if path == "/api/selection":
                return self._json(s.selection_view())
            if path == "/api/pgx":
                from . import pgx
                if getattr(s, "_pgx", None) is None and pgx.available():
                    s._pgx = pgx.call_all(s.genome)
                return self._json({"installed": pgx.available(), "genes": getattr(s, "_pgx", None) or []})
            if path == "/api/pgs":
                return self._json(None if s.analysis.pgs is None else
                                  [{**asdict(p), "coverage": p.coverage} for p in s.analysis.pgs])
            if path == "/api/report.html":
                lin = s.lineage()
                origins = (s.ancestry_view() or {}).get("estimate")
                extras = {"mt": lin.get("mt"), "y": lin.get("y") if s.genome.stats()["inferred_chromosomal_sex"].startswith("XY") else None,
                          "origins": origins if origins and origins.get("status") == "ok" else None}
                body = report.render_html(s.analysis, s.name, extras).encode()
                self.send_response(200)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Content-Disposition", 'attachment; filename="gene_browser_report.html"')
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                return self.wfile.write(body)
            return self._error(404, "Unknown endpoint")

        def do_POST(self):
            if not self._host_ok():
                return self._error(HTTPStatus.FORBIDDEN, "Bad host")
            # Block cross-site form posts: browsers always send Origin on POST.
            origin = self.headers.get("Origin")
            if origin and origin not in (f"http://127.0.0.1:{port_ref[0]}",
                                         f"http://localhost:{port_ref[0]}"):
                return self._error(HTTPStatus.FORBIDDEN, "Bad origin")
            path = urlparse(self.path).path
            length = int(self.headers.get("Content-Length") or 0)
            if length > MAX_UPLOAD:
                return self._error(HTTPStatus.REQUEST_ENTITY_TOO_LARGE, "File too large")
            body = self.rfile.read(length) if length else b""

            try:
                if path == "/api/load":
                    name = unquote(self.headers.get("X-Filename") or "upload")[:200]
                    s = app.load(body, name)
                    return self._json({"ok": True, "name": s.name, "markers": len(s.genome)})
                if path == "/api/relative":
                    s = self._session()
                    if s is None:
                        return
                    from . import relatives
                    from .parsers import load_genome_bytes
                    name = unquote(self.headers.get("X-Filename") or "second file")[:200]
                    try:
                        other = load_genome_bytes(body, name)
                    except Exception as e:  # noqa: BLE001 - a bad upload is the user's answer
                        return self._error(400, f"Could not read that file: {e}")
                    result = relatives.compare(s.genome, other)
                    del other  # the second person's genome is never stored or written to disk
                    return self._json({**result, "name": name})
                if path == "/api/demo":
                    from . import demo
                    s = app.load(demo.generate().encode(), "Synthetic demo genome")
                    return self._json({"ok": True, "name": s.name, "markers": len(s.genome)})
                if path == "/api/sensitive":
                    s = self._session()
                    if s is None:
                        return
                    want = bool(json.loads(body or b"{}").get("include"))
                    with app.lock:
                        app.session = Session(s.genome, s.name, want)
                    return self._json({"ok": True, "include_sensitive": want})
                if path == "/api/custom/save":
                    s = self._session()
                    if s is None:
                        return
                    raw = curated.build_custom_trait(json.loads(body or b"{}"))
                    curated.save_custom_trait(raw)
                    with app.lock:
                        s.refresh_traits()
                    return self._json({"ok": True, "id": raw["id"]})
                if path == "/api/custom/delete":
                    s = self._session()
                    if s is None:
                        return
                    ok = curated.delete_user_trait(json.loads(body or b"{}").get("id", ""))
                    with app.lock:
                        s.refresh_traits()
                    return self._json({"ok": ok})
                if path == "/api/custom/import":
                    s = self._session()
                    if s is None:
                        return
                    req = json.loads(body or b"{}")
                    n = curated.import_trait_pack(req.get("name", "pack.yaml"), req.get("text", ""))
                    with app.lock:
                        s.refresh_traits()
                    return self._json({"ok": True, "imported": n})
                if path == "/api/sources/install":
                    key = str(json.loads(body or b"{}").get("source", ""))
                    try:
                        app.installer.start(key, after=app.reanalyse)
                    except (ValueError, RuntimeError) as e:
                        return self._error(409, str(e))
                    return self._json(app.installer.state())
                if path == "/api/pgs/install":
                    s = self._session()
                    if s is None:
                        return
                    from .sources import pgs as pgs_src
                    pid = str(json.loads(body or b"{}").get("id", "")).upper()
                    con = store.connect()
                    try:
                        pgs_src.fetch(pid, con)
                    finally:
                        con.close()
                    with app.lock:
                        s.rescore_pgs()
                    return self._json({"ok": True, "id": pid})
                if path == "/api/quit":
                    if not app.app_mode or app.stop is None:
                        return self._error(403, "This copy runs from a terminal; stop it there.")
                    with app.lock:
                        app.session = None     # the genome goes before the process does
                    app.stop()
                    return self._json({"ok": True})
                if path == "/api/unload":
                    with app.lock:
                        app.session = None
                    return self._json({"ok": True})
            except (UnsupportedFormatError, ValueError) as e:
                return self._error(HTTPStatus.UNPROCESSABLE_ENTITY, str(e))
            except OSError as e:
                return self._error(HTTPStatus.BAD_GATEWAY, f"Download failed: {e}")
            return self._error(404, "Unknown endpoint")

    return Handler


POP_GROUPS = {"EUR": "European", "EAS": "East Asian", "AFR": "African & African-diaspora",
              "SAS": "South Asian", "AMR": "Hispanic / Latin American & Native American",
              "MENA": "Middle Eastern & North African"}


def _ancestry_group(label: str) -> str:
    """GWAS Catalog 'broad ancestral category' -> coarse group."""
    s = (label or "").lower()
    if "european" in s and "middle" not in s:
        return "EUR"
    if "east asian" in s or "south east asian" in s or s == "asian unspecified":
        return "EAS"
    if "african" in s and "north african" not in s:
        return "AFR"
    if "south asian" in s:
        return "SAS"
    if "hispanic" in s or "latin american" in s or "native american" in s:
        return "AMR"
    if "middle east" in s or "north african" in s or "persian" in s:
        return "MENA"
    return "OTHER"


def _generated_description(trait: str) -> dict | None:
    """Fallback for undefined '... measurement' / '... amount' terms (mostly blood levels)."""
    for suffix, tmpl in ((" measurement", "A measurement of {x}. In GWAS this usually means its level in blood or another body fluid."),
                         (" amount", "The amount of {x}, usually measured in blood."),
                         (" level", "The level of {x}, usually measured in blood.")):
        if trait.endswith(suffix) and len(trait) > len(suffix) + 2:
            x = trait[: -len(suffix)].removeprefix("amount of ").removeprefix("level of ")
            return {"definition": tmpl.format(x=x) + " (Generated from the trait name; no curated definition.)",
                    "efo_id": None, "synonyms": None, "generated": True}
    return None


PGS_API = "https://www.pgscatalog.org/rest/"


def pgs_search(term: str) -> list[dict]:
    """Search the PGS Catalog by trait name. Sends only the search term."""
    import urllib.parse
    import urllib.request
    term = term.strip()
    if len(term) < 3:
        return []

    def get(url):
        req = urllib.request.Request(url, headers={"User-Agent": f"gene-browser/{__version__}"})
        with urllib.request.urlopen(req, timeout=30) as r:
            return json.loads(r.read())

    traits = get(PGS_API + "trait/search?term=" + urllib.parse.quote(term)).get("results", [])
    ids, trait_of = [], {}
    for t in traits:
        for pid in t.get("associated_pgs_ids", []) + t.get("child_associated_pgs_ids", []):
            if pid not in trait_of:
                ids.append(pid)
                trait_of[pid] = t.get("label", "")
    ids = ids[:60]
    if not ids:
        return []
    installed = set()
    if store.db_path().exists():
        con = store.connect()
        installed = {r[0] for r in con.execute("SELECT pgs_id FROM pgs_scores")}
        con.close()
    out = []
    for i in range(0, len(ids), 50):
        for r in get(PGS_API + "score/search?pgs_ids=" + ",".join(ids[i:i + 50])).get("results", []):
            pub = r.get("publication") or {}
            dist = ((r.get("ancestry_distribution") or {}).get("gwas") or {}).get("dist") or {}
            out.append({"id": r["id"], "name": r.get("name"), "trait": r.get("trait_reported") or trait_of.get(r["id"]),
                        "variants": r.get("variants_number"), "author": pub.get("firstauthor"),
                        "year": (pub.get("date_publication") or "")[:4], "journal": pub.get("journal"),
                        "ancestry": dist, "installed": r["id"] in installed,
                        "harmonized": bool(r.get("ftp_harmonized_scoring_files"))})
    out.sort(key=lambda x: (x["installed"], -(int(x["year"] or 0))))
    return out


def study_populations() -> dict | None:
    """Where GWAS Catalog participants were recruited, and their broad ancestry."""
    if not store.db_path().exists():
        return None
    con = store.connect()
    try:
        if not store.has_source(con, "gwas_study_ancestry"):
            return None
        countries = [dict(r) for r in con.execute(
            "SELECT country, SUM(n) AS n FROM study_ancestry GROUP BY country ORDER BY n DESC")]
        groups = [dict(r) for r in con.execute(
            "SELECT ancestry, SUM(n) AS n FROM study_ancestry GROUP BY ancestry ORDER BY n DESC")]
        return {"countries": countries, "ancestries": groups}
    finally:
        con.close()


def _json_default(o):
    if isinstance(o, set):
        return sorted(o)
    raise TypeError(type(o))


def serve(port: int = 8765, open_browser: bool = True, initial: tuple[bytes, str] | None = None,
          demo: bool = False, app_mode: bool = False) -> None:
    """Run the local server until it is stopped.

    The port is opened before the file is read, so the page can appear at once and say what
    it is doing, rather than leaving a double-clicked program with nothing on screen for half
    a minute. ``app_mode`` is for the packaged program, which has no console window: the page
    then offers a way to quit, since there is no window to close.
    """
    app = App()
    app.app_mode = app_mode
    port_ref = [port]
    httpd = ThreadingHTTPServer(("127.0.0.1", port), make_handler(app, port_ref))
    port_ref[0] = httpd.server_address[1]
    app.stop = lambda: threading.Thread(target=httpd.shutdown, daemon=True).start()
    url = f"http://127.0.0.1:{port_ref[0]}/"

    if initial or demo:
        name = initial[1] if initial else "Synthetic demo genome"
        app.loading = name

        def read_it() -> None:
            try:
                if initial:
                    app.load(*initial)
                else:
                    from . import demo as demo_mod
                    app.load(demo_mod.generate().encode(), name)
            except Exception as e:  # noqa: BLE001 - shown on the page, not as a traceback
                app.load_error = str(e)
            finally:
                app.loading = None

        threading.Thread(target=read_it, daemon=True).start()

    print(f"Gene Browser running at {url}  (local only; Ctrl+C to stop)")
    if open_browser:
        threading.Timer(0.6, webbrowser.open, args=(url,)).start()
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\nStopped. Your genome was only held in memory and is now gone.")
    finally:
        httpd.server_close()
