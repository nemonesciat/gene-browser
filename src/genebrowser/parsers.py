"""Readers for consumer raw-data downloads.

Supported:
  * 23andMe            (tab separated: rsid, chromosome, position, genotype)
  * AncestryDNA        (tab separated: rsid, chromosome, position, allele1, allele2)
  * MyHeritage / FTDNA (CSV: RSID, CHROMOSOME, POSITION, RESULT)

Files may be plain text, .gz, or the .zip the vendor hands you.
"""

from __future__ import annotations

import csv
import gzip
import io
import re
import zipfile
from collections.abc import Iterator
from pathlib import Path

from .genome import Call, Genome, normalize_chrom

GZIP_MAGIC = bytes([0x1F, 0x8B])
ZIP_MAGIC = bytes([0x50, 0x4B, 0x03, 0x04])
NO_CALL = {"--", "00", "0", "-", "", "NC", "??"}


class UnsupportedFormatError(ValueError):
    pass


def _open_text(src: Path | bytes, name: str = "") -> io.TextIOBase:
    """Open a path or in-memory bytes (plain, gzip or zip) as text."""
    # The returned wrapper owns (and closes) this handle.
    raw = io.BytesIO(src) if isinstance(src, (bytes, bytearray)) else open(src, "rb")  # noqa: SIM115
    magic = raw.read(4)
    raw.seek(0)
    if magic[:2] == GZIP_MAGIC:
        return io.TextIOWrapper(gzip.GzipFile(fileobj=raw), encoding="utf-8", errors="replace")
    if magic == ZIP_MAGIC:
        zf = zipfile.ZipFile(raw)
        members = [m for m in zf.namelist() if not m.endswith("/") and not m.startswith("__MACOSX")]
        if not members:
            raise UnsupportedFormatError(f"{name}: empty zip archive")
        biggest = max(members, key=lambda m: zf.getinfo(m).file_size)
        return io.TextIOWrapper(zf.open(biggest), encoding="utf-8", errors="replace")
    return io.TextIOWrapper(raw, encoding="utf-8", errors="replace", newline="")


def _detect(header_lines: list[str], first_data: str) -> str:
    head = "\n".join(header_lines).lower()
    if "23andme" in head:
        return "23andme"
    if "ancestrydna" in head or "allele1" in first_data.lower():
        return "ancestrydna"
    if "myheritage" in head:
        return "myheritage"
    if first_data.upper().startswith(('RSID,', '"RSID",')):
        return "csv"
    cols = first_data.split("\t")
    if len(cols) == 4:
        return "23andme"
    if len(cols) == 5:
        return "ancestrydna"
    if "," in first_data:
        return "csv"
    raise UnsupportedFormatError("Could not recognise the raw data format.")


def _detect_build(header_lines: list[str]) -> str | None:
    text = " ".join(header_lines).lower()
    if re.search(r"grch38|build 38|hg38", text):
        return "GRCh38"
    if re.search(r"grch37|build 37|hg19|37\.\d", text):
        return "GRCh37"
    if re.search(r"build 36|hg18|ncbi36", text):
        return "NCBI36"
    return None


def _clean_genotype(raw: str) -> str:
    g = raw.strip().strip('"').upper()
    return "" if g in NO_CALL else g


def _rows_tab(lines: Iterator[str], fmt: str) -> Iterator[Call]:
    for line in lines:
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.rstrip("\r\n").split("\t")
        if parts[0].lower() == "rsid":
            continue
        try:
            if fmt == "ancestrydna":
                rsid, chrom, pos, a1, a2 = parts[:5]
                a1, a2 = _clean_genotype(a1), _clean_genotype(a2)
                geno = a1 + a2 if a1 and a2 else ""
            else:
                rsid, chrom, pos, geno = parts[:4]
                geno = _clean_genotype(geno)
            yield Call(rsid.strip(), normalize_chrom(chrom), int(pos), geno)
        except (ValueError, IndexError):
            continue  # malformed line: skip rather than fail the whole file


def _rows_csv(lines: Iterator[str]) -> Iterator[Call]:
    reader = csv.reader(l for l in lines if l.strip() and not l.startswith("#"))
    for row in reader:
        if not row or row[0].strip().upper() == "RSID":
            continue
        try:
            rsid, chrom, pos, geno = (c.strip() for c in row[:4])
            yield Call(rsid, normalize_chrom(chrom), int(pos), _clean_genotype(geno))
        except (ValueError, IndexError):
            continue


def load_genome(path: str | Path) -> Genome:
    path = Path(path)
    return load_genome_bytes(path.read_bytes(), path.name)


def load_genome_bytes(data: bytes, name: str = "upload") -> Genome:
    """Parse a raw data file held in memory (nothing is written to disk)."""
    with _open_text(data, name) as fh:
        header: list[str] = []
        first_data = ""
        for line in fh:
            if line.startswith("#") or not line.strip():
                header.append(line)
                continue
            first_data = line
            break
        if not first_data:
            raise UnsupportedFormatError(f"{name}: no genotype rows found")

        fmt = _detect(header, first_data)
        genome = Genome(source_format=fmt, build=_detect_build(header))

        def all_lines() -> Iterator[str]:
            yield first_data
            yield from fh

        rows = _rows_csv(all_lines()) if fmt in ("csv", "myheritage") else _rows_tab(all_lines(), fmt)
        for call in rows:
            genome.add(call)

    if genome.build is None and fmt in ("23andme", "ancestrydna"):
        genome.build = "GRCh37 (assumed)"
    if len(genome) == 0:
        raise UnsupportedFormatError(f"{name}: parsed 0 markers")
    return genome
