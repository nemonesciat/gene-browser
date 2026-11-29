"""Command-line interface: ``genebrowser --help``."""

from __future__ import annotations

import contextlib
import sys
from pathlib import Path

import click

from . import __version__, analyze, report, store
from .curated import load_traits
from .evidence import CATEGORIES, TIERS
from .parsers import UnsupportedFormatError, load_genome

DISCLAIMER = ("Gene Browser is for curiosity and education only. It is not medical advice "
              "and not a diagnostic tool.")


@click.group(context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(__version__, prog_name="genebrowser")
def main() -> None:
    """Explore your own consumer DNA raw data, locally and privately."""
    # The Windows console defaults to a legacy code page, which cannot print the characters
    # trait names use (−, ×, ’) and would end the command with an encoding error.
    for stream in (sys.stdout, sys.stderr):
        with contextlib.suppress(Exception):
            stream.reconfigure(encoding="utf-8", errors="replace")


def _load(path: Path):
    try:
        return load_genome(path)
    except (UnsupportedFormatError, OSError) as e:
        raise click.ClickException(str(e)) from e


@main.command("analyze")
@click.argument("raw_file", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("-o", "--out", type=click.Path(dir_okay=False, path_type=Path),
              help="Report path (default: <raw file name>.report.html next to the raw file).")
@click.option("--json", "json_out", type=click.Path(dir_okay=False, path_type=Path),
              help="Also write machine-readable results to this JSON file.")
@click.option("--include-sensitive", is_flag=True,
              help="Include results such as APOE that are hidden by default.")
@click.option("--no-db", is_flag=True, help="Use curated traits only; ignore downloaded databases.")
@click.option("--min-stars", default=1, show_default=True, type=click.IntRange(0, 4),
              help="Minimum ClinVar review stars to report.")
@click.option("--traits-dir", multiple=True, type=click.Path(exists=True, file_okay=False, path_type=Path),
              help="Extra directory of trait YAML files (repeatable).")
def analyze_cmd(raw_file, out, json_out, include_sensitive, no_db, min_stars, traits_dir):
    """Analyse RAW_FILE (23andMe, AncestryDNA, MyHeritage/FTDNA; .txt/.csv/.zip/.gz)."""
    click.secho(DISCLAIMER, fg="yellow", err=True)
    genome = _load(raw_file)
    click.echo(f"Loaded {len(genome):,} markers ({genome.source_format}, {genome.build}).", err=True)
    result = analyze.run(genome, include_sensitive=include_sensitive, use_db=not no_db,
                         min_clinvar_stars=min_stars, extra_trait_dirs=list(traits_dir))
    out = out or raw_file.with_name(raw_file.stem + ".report.html")
    report.write_html(result, out, raw_file.name, report.extras_for(genome))
    if json_out:
        json_out.write_text(report.to_json(result), encoding="utf-8")
    called = sum(r.status == "called" for r in result.traits)
    click.echo(f"Curated traits: {called}/{len(result.traits)} determined"
               + (f", {result.hidden_sensitive} sensitive hidden" if result.hidden_sensitive else ""), err=True)
    for name, val in (("ClinVar matches", result.clinvar), ("GWAS traits", result.gwas),
                      ("Polygenic scores", result.pgs)):
        click.echo(f"{name}: {'not installed' if val is None else len(val)}", err=True)
    click.secho(f"Report written to {out}", fg="green", err=True)



@main.command()
@click.argument("raw_file", type=click.Path(exists=True, dir_okay=False, path_type=Path))
def info(raw_file):
    """Show basic facts about a raw data file without analysing it."""
    stats = _load(raw_file).stats()
    for k, v in stats.items():
        click.echo(f"{k:28} {v:.3f}" if isinstance(v, float) else f"{k:28} {v}")


@main.command()
@click.argument("raw_file", required=False,
                type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--port", default=8765, show_default=True, help="Local port (0 = pick a free one).")
@click.option("--no-browser", is_flag=True, help="Don't open a browser window automatically.")
@click.option("--demo", is_flag=True, help="Start with a synthetic (made-up) genome loaded.")
@click.option("--app-mode", is_flag=True, hidden=True,
              help="Used by the packaged program, which has no console: lets the page quit it.")
def serve(raw_file, port, no_browser, demo, app_mode):
    """Open the interactive Gene Browser app in your web browser (local only)."""
    from .server import serve as run_server
    click.secho(DISCLAIMER, fg="yellow", err=True)
    initial = (raw_file.read_bytes(), raw_file.name) if raw_file else None
    try:
        run_server(port=port, open_browser=not no_browser, initial=initial, demo=demo,
                   app_mode=app_mode)
    except UnsupportedFormatError as e:
        raise click.ClickException(str(e)) from e
    except OSError as e:
        raise click.ClickException(f"Could not start on port {port} ({e}). Try --port 0.") from e


@main.command("traits")
@click.option("--category", type=click.Choice(list(CATEGORIES)))
def traits_cmd(category):
    """List the curated traits Gene Browser knows about."""
    for t in load_traits():
        if category and t.category != category:
            continue
        flag = " [sensitive]" if t.sensitive else ""
        click.echo(f"{t.evidence}  {t.category:13} {t.id:28} {t.title}{flag}")
    click.echo("\nEvidence: " + ", ".join(f"{k} = {v['name']}" for k, v in TIERS.items()))


# ---- knowledge database -------------------------------------------------------

@main.group()
def db():
    """Download and manage public knowledge databases (stored in ~/.genebrowser)."""


@db.command("status")
def db_status():
    """Show which databases are installed."""
    click.echo(f"Location: {store.db_path()}")
    if not store.db_path().exists():
        click.echo("Nothing installed yet. Try: genebrowser db fetch clinvar")
        return
    con = store.connect()
    rows = store.sources(con)
    if not rows:
        click.echo("Nothing installed yet.")
    for s in rows:
        click.echo(f"  {s['name']:20} {s['records']:>10,} records   from {s['origin']}")


@db.command("fetch")
@click.argument("source", type=click.Choice(["clinvar", "gwas", "lineage", "categories", "inheritance",
                                            "descriptions", "pharmacogenes", "all"]))
def db_fetch(source):
    """Download public databases: ClinVar, the GWAS Catalog (+ trait categories), lineage trees."""
    from . import lineage
    from .sources import clinvar, gwas
    if source in ("pharmacogenes", "all"):
        from . import pgx
        click.echo("Fetching CPIC star-allele definitions (api.cpicpgx.org)", err=True)
        try:
            n = pgx.fetch()
        except Exception as e:
            raise click.ClickException(f"CPIC download failed ({e})") from e
        click.secho(f"Installed allele definitions for {n} pharmacogenes.", fg="green", err=True)
        if source == "pharmacogenes":
            return
    if source in ("inheritance", "all"):
        from .sources import hpo
        click.echo("Fetching disease inheritance (Human Phenotype Ontology)", err=True)
        n = hpo.fetch(store.connect())
        click.secho(f"Imported inheritance for {n:,} diseases.", fg="green", err=True)
        if source == "inheritance":
            return
    if source in ("descriptions", "all"):
        from .sources import efo
        click.echo("Fetching trait definitions (Experimental Factor Ontology, ~90 MB)", err=True)
        n = efo.fetch(store.connect())
        click.secho(f"Imported {n:,} trait descriptions.", fg="green", err=True)
        if source == "descriptions":
            return
    if source == "categories":
        n = gwas.fetch_categories(store.connect())
        click.secho(f"Imported {n:,} GWAS trait categories.", fg="green", err=True)
        return
    if source in ("lineage", "all"):
        click.echo("Fetching mtDNA (PhyloTree 17) and Y (ISOGG via yhaplo) trees", err=True)
        try:
            lineage.fetch()
        except Exception as e:
            raise click.ClickException(f"lineage download failed ({e})") from e
        click.secho("Installed lineage reference trees.", fg="green", err=True)
        if source == "lineage":
            return
    con = store.connect()
    for name, mod in (("clinvar", clinvar), ("gwas", gwas)):
        if source in (name, "all"):
            click.echo(f"Fetching {name} from {mod.URL}", err=True)
            try:
                n = mod.fetch(con)
            except Exception as e:  # network errors, moved URLs
                raise click.ClickException(
                    f"{name} download failed ({e}). Download it manually and use "
                    f"'genebrowser db import {name} <file>'.") from e
            click.secho(f"Imported {n:,} {name} records.", fg="green", err=True)


@db.command("import")
@click.argument("source", type=click.Choice(["clinvar", "gwas", "pgs", "selection"]))
@click.argument("path", type=click.Path(exists=True, dir_okay=False, path_type=Path))
def db_import(source, path):
    """Import a database file you downloaded yourself.

    selection: the Singleton Density Score file from Field et al. 2016 (https://doi.org/10.5061/dryad.kd58f).
    """
    if source == "selection":
        from .sources import selection
        try:
            n = selection.import_file(path, store.connect())
        except ValueError as e:
            raise click.ClickException(str(e)) from e
        click.secho(f"Imported {n:,} selection signals (|SDS| >= {selection.MIN_ABS}).", fg="green", err=True)
        return
    from .sources import clinvar, gwas, pgs
    con = store.connect()
    if source == "pgs":
        click.secho(f"Imported polygenic score {pgs.import_file(path, con)}.", fg="green")
    else:
        n = {"clinvar": clinvar, "gwas": gwas}[source].import_file(path, con)
        click.secho(f"Imported {n:,} {source} records.", fg="green")


@db.command("pgs")
@click.argument("pgs_ids", nargs=-1, required=True)
def db_pgs(pgs_ids):
    """Download polygenic scores by PGS Catalog ID, e.g. PGS000001."""
    from .sources import pgs
    con = store.connect()
    for pid in pgs_ids:
        try:
            click.secho(f"Imported {pgs.fetch(pid, con)}.", fg="green")
        except Exception as e:  # noqa: BLE001 - report and continue with the next ID
            click.secho(f"{pid}: {e}", fg="red", err=True)


if __name__ == "__main__":
    sys.exit(main())
