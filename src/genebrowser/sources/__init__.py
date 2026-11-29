"""Importers for freely available genetic knowledge bases."""

from __future__ import annotations

import gzip
import io
import sys
import urllib.request
import zipfile
from pathlib import Path

from .. import __version__

USER_AGENT = f"gene-browser/{__version__} (+https://github.com/nemonesciat/gene-browser)"


def _report(done: int, total: int) -> None:
    """Pass progress to the in-app installer, when the download was started from the app."""
    from .. import installer
    installer.report(done, total)


def download(url: str, dest: Path, quiet: bool = False) -> Path:
    """Stream a public file to ``dest``. Only public reference data is ever fetched;
    nothing about the user is sent."""
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(req, timeout=60) as resp, open(tmp, "wb") as out:
        total = int(resp.headers.get("Content-Length") or 0)
        done = 0
        while chunk := resp.read(1 << 20):
            out.write(chunk)
            done += len(chunk)
            _report(done, total)
            if not quiet:
                pct = f" ({done / total:.0%})" if total else ""
                print(f"\r  downloaded {done / 1e6:,.1f} MB{pct}", end="", file=sys.stderr)
    if not quiet:
        print(file=sys.stderr)
    tmp.replace(dest)
    return dest


def open_text(path: Path) -> io.TextIOBase:
    """Open plain, gzip or (single-member) zip files as text."""
    with open(path, "rb") as fh:
        magic = fh.read(4)
    if magic[:2] == b"\x1f\x8b":
        return io.TextIOWrapper(gzip.open(path), encoding="utf-8", errors="replace")
    if magic == b"PK\x03\x04":
        zf = zipfile.ZipFile(path)
        members = [m for m in zf.namelist() if not m.endswith("/")]
        biggest = max(members, key=lambda m: zf.getinfo(m).file_size)
        return io.TextIOWrapper(zf.open(biggest), encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace", newline="")


def to_float(s: str | None) -> float | None:
    try:
        return float(s) if s not in (None, "", "NR", "NA") else None
    except ValueError:
        return None
