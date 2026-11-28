"""Plain-language trait definitions from the Experimental Factor Ontology (EFO).

The GWAS Catalog labels every trait with an EFO (or imported MONDO / HP / GO ...) term. EFO
is open (Apache 2.0, https://www.ebi.ac.uk/efo/). We stream the OBO release and keep only the
definitions of terms that the GWAS Catalog actually uses, so the stored table stays small.
"""

from __future__ import annotations

import csv
import re
import sqlite3
from pathlib import Path

from .. import store
from . import download, open_text

URL = "https://github.com/EBISPOT/efo/releases/latest/download/efo.obo"
LICENSE = "Experimental Factor Ontology, Apache License 2.0 (https://www.ebi.ac.uk/efo/)"
_DEF = re.compile(r'^def: "(.*)"(?: \[.*\])?\s*$')
_SYN = re.compile(r'^synonym: "(.*)" EXACT')


def _uri_to_id(uri: str) -> str:
    tail = uri.rstrip("/").rsplit("/", 1)[-1]
    return tail.replace("_", ":", 1)


def import_files(obo: Path, mappings: Path, con: sqlite3.Connection) -> int:
    """mappings: the GWAS Catalog 'gwas-efo-trait-mappings.tsv' (term -> URI)."""
    wanted: dict[str, set[str]] = {}
    with open_text(mappings) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            term, uri = (r.get("EFO term") or "").strip().lower(), (r.get("EFO URI") or "").strip()
            if term and uri:
                wanted.setdefault(_uri_to_id(uri), set()).add(term)
    defs: dict[str, tuple[str, str, str]] = {}
    cur: dict = {}

    def flush():
        tid = cur.get("id")
        if tid in wanted and cur.get("def"):
            defs[tid] = (cur.get("name", ""), cur["def"], "; ".join(cur.get("syn", [])[:5]))

    with open_text(obo) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("["):
                flush()
                cur = {}
            elif line.startswith("id: "):
                cur["id"] = line[4:].strip()
            elif line.startswith("name: "):
                cur["name"] = line[6:].strip()
            elif line.startswith("def: "):
                m = _DEF.match(line)
                if m:
                    cur["def"] = m.group(1).replace('\\"', '"')
            elif line.startswith("synonym: "):
                m = _SYN.match(line)
                if m:
                    cur.setdefault("syn", []).append(m.group(1))
        flush()
    con.execute("DELETE FROM trait_info")
    rows = []
    for tid, (name, definition, syn) in defs.items():
        for term in wanted[tid]:
            rows.append((term, tid, name, definition, syn))
    con.executemany("INSERT OR REPLACE INTO trait_info VALUES (?,?,?,?,?)", rows)
    store.record_source(con, "trait_descriptions", len(rows), obo.name, LICENSE)
    return len(rows)


def fetch(con: sqlite3.Connection) -> int:
    from . import gwas
    d = store.downloads_dir()
    mappings = d / "gwas_efo_trait_mappings.tsv"
    if not mappings.exists():
        download(gwas.EFO_URL, mappings)
    download(URL, d / "efo.obo")
    return import_files(d / "efo.obo", mappings, con)
