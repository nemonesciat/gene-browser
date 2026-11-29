"""Installing the public knowledge bases from inside the app.

Everything Gene Browser knows beyond its own curated traits comes from public databases that
are downloaded on demand: ClinVar, the GWAS Catalog, the haplogroup trees, and so on. Until
now that was a command you had to type. This module runs the same importers from the running
app, one at a time, with progress a page can poll.

What is downloaded is public reference data, requested by URL and nothing else. No part of
the loaded genome is sent anywhere, and that is unchanged by running the download from the
app rather than the terminal.
"""

from __future__ import annotations

import threading
import time
from dataclasses import asdict, dataclass, field

from . import store

# key: what it is, what it adds, roughly how big, and the terms it is published under.
CATALOGUE = [
    {"key": "clinvar", "title": "ClinVar",
     "adds": "Variants that NCBI's ClinVar links to a condition, with review ratings. Needed by "
             "the ClinVar page, carrier status and risk.",
     "size": "~90 MB download", "source": "NCBI ClinVar (ftp.ncbi.nlm.nih.gov)",
     "terms": "Public domain (US government work)", "minutes": "2-5 minutes"},
    {"key": "gwas", "title": "GWAS Catalog",
     "adds": "Published genome-wide significant associations between variants and traits, plus "
             "trait categories and where each study's participants were recruited. Needed by the "
             "GWAS pages and the trait explorer.",
     "size": "~50 MB download", "source": "NHGRI-EBI GWAS Catalog (ftp.ebi.ac.uk)",
     "terms": "EBI terms of use, free for any purpose with attribution", "minutes": "2-5 minutes"},
    {"key": "lineage", "title": "Haplogroup trees",
     "adds": "The mitochondrial (PhyloTree 17) and Y (ISOGG) trees used to name your maternal and "
             "paternal lines, and to match them against ancient people.",
     "size": "~10 MB download", "source": "PhyloTree 17 and ISOGG via yhaplo",
     "terms": "Free for non-commercial use, cite the trees", "minutes": "under a minute"},
    {"key": "inheritance", "title": "Disease inheritance",
     "adds": "How each condition is inherited (recessive, dominant, X-linked), which turns a "
             "ClinVar match into carrier status rather than a bare variant.",
     "size": "~20 MB download", "source": "Human Phenotype Ontology (hpo.jax.org)",
     "terms": "HPO licence, free with attribution", "minutes": "under a minute"},
    {"key": "pharmacogenes", "title": "Drug gene definitions",
     "adds": "CPIC's star-allele definitions, which name your versions of the genes that handle "
             "common medicines. Needed by the Drug genes page.",
     "size": "small", "source": "CPIC API (api.cpicpgx.org)",
     "terms": "CPIC data, free to use with attribution", "minutes": "a minute or two"},
    {"key": "descriptions", "title": "Trait descriptions",
     "adds": "Plain definitions of the traits the GWAS Catalog names, so the trait explorer can "
             "say what each one means. Optional.",
     "size": "~90 MB download", "source": "Experimental Factor Ontology (EBI)",
     "terms": "Apache 2.0", "minutes": "2-5 minutes"},
]
KEYS = [c["key"] for c in CATALOGUE]
# Which row in the `sources` table proves each one is installed.
_SOURCE_PREFIX = {"clinvar": "clinvar", "gwas": "gwas", "lineage": "lineage",
                  "inheritance": "hpo", "descriptions": "efo"}


@dataclass
class Job:
    key: str
    title: str
    phase: str = "Starting"
    downloaded: int = 0
    total: int = 0
    started: float = field(default_factory=time.time)
    finished: bool = False
    ok: bool = False
    error: str = ""
    records: int = 0

    def to_dict(self) -> dict:
        d = asdict(self)
        d["seconds"] = round(time.time() - self.started)
        return d


class Installer:
    """Runs one import at a time in a background thread."""

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._job: Job | None = None
        self._last: Job | None = None

    # -- state -----------------------------------------------------------------------
    def running(self) -> Job | None:
        with self._lock:
            return self._job

    def state(self) -> dict:
        with self._lock:
            job = self._job or self._last
        return {"catalogue": CATALOGUE, "installed": installed(),
                "job": job.to_dict() if job else None}

    # -- running ---------------------------------------------------------------------
    def start(self, key: str, after=None) -> Job:
        if key not in KEYS:
            raise ValueError(f"Unknown database: {key}")
        with self._lock:
            if self._job is not None:
                raise RuntimeError(f"Already installing {self._job.title}.")
            entry = next(c for c in CATALOGUE if c["key"] == key)
            job = self._job = Job(key=key, title=entry["title"])
        threading.Thread(target=self._run, args=(job, after), daemon=True).start()
        return job

    def _run(self, job: Job, after) -> None:
        def progress(done: int, total: int) -> None:
            job.downloaded, job.total = done, total
            job.phase = "Downloading"

        try:
            set_progress(progress)
            job.records = _install(job.key, job)
            job.ok = True
            job.phase = "Done"
        except Exception as e:  # noqa: BLE001 - any failure is reported to the page
            job.error = f"{type(e).__name__}: {e}"
            job.phase = "Failed"
        finally:
            set_progress(None)
            job.finished = True
            with self._lock:
                self._job, self._last = None, job
        if job.ok and after is not None:
            try:
                after(job.key)
            except Exception as e:  # noqa: BLE001 - the data is installed either way
                job.error = f"Installed, but reloading your results failed: {e}"


def _install(key: str, job: Job) -> int:
    """Run one importer. Mirrors `genebrowser db fetch <key>`."""
    if key == "pharmacogenes":
        from . import pgx
        job.phase = "Asking CPIC for each gene"
        return pgx.fetch()
    if key == "lineage":
        from . import lineage
        job.phase = "Downloading the trees"
        return lineage.fetch()
    con = store.connect()
    try:
        if key == "inheritance":
            from .sources import hpo
            job.phase = "Downloading"
            n = hpo.fetch(con)
        elif key == "descriptions":
            from .sources import efo
            job.phase = "Downloading"
            n = efo.fetch(con)
        else:
            from .sources import clinvar, gwas
            mod = {"clinvar": clinvar, "gwas": gwas}[key]
            job.phase = "Downloading"
            n = mod.fetch(con)
        job.phase = "Reading the file"
        return n
    finally:
        con.close()


def installed() -> dict[str, bool]:
    """Which databases are present right now."""
    from . import lineage, pgx
    out = {"lineage": lineage.available(), "pharmacogenes": pgx.available()}
    if store.db_path().exists():
        con = store.connect()
        try:
            names = {r["name"] for r in store.sources(con)}
        finally:
            con.close()
    else:
        names = set()
    for key, prefix in _SOURCE_PREFIX.items():
        if key not in out:
            out[key] = any(n.startswith(prefix) for n in names)
    return out


# The download helper reports bytes through this hook, set for the installing thread only.
_progress = threading.local()


def set_progress(cb) -> None:
    _progress.cb = cb


def report(done: int, total: int) -> None:
    cb = getattr(_progress, "cb", None)
    if cb is not None:
        cb(done, total)
