# PyInstaller build of the standalone program. Run it with scripts/build_exe.py.
#
# Everything the app reads at run time ships inside the file: the curated trait YAML, the
# reference panels, the web interface and the report template. The public databases are
# not bundled - they are downloaded on first use, from inside the app, to ~/.genebrowser.

import sys
from pathlib import Path

from PyInstaller.utils.hooks import collect_data_files

datas = collect_data_files("genebrowser", includes=[
    "data/*", "data/traits/*", "web/*", "templates/*",
])

# Anaconda keeps libffi in Library/bin rather than beside python.exe, which is not on the
# paths PyInstaller searches, so a build from an Anaconda environment produces a program
# that cannot import ctypes. Release builds use a plain CPython and never need this.
binaries = []
_conda_bin = Path(sys.base_prefix) / "Library" / "bin"
if _conda_bin.is_dir():
    for pattern in ("ffi*.dll", "sqlite3*.dll", "libssl*.dll", "libcrypto*.dll",
                    "liblzma*.dll", "bz2*.dll", "libbz2*.dll"):
        binaries += [(str(p), ".") for p in _conda_bin.glob(pattern)]

a = Analysis(
    ["launcher.py"],
    pathex=["../src"],
    binaries=binaries,
    datas=datas,
    # Imported by name inside functions, so static analysis alone would miss some of them.
    hiddenimports=[
        "genebrowser.sources.clinvar", "genebrowser.sources.gwas", "genebrowser.sources.efo",
        "genebrowser.sources.hpo", "genebrowser.sources.pgs", "genebrowser.sources.selection",
    ],
    # Nothing in the app plots, tests or compiles; leaving these out keeps the file small.
    excludes=["tkinter", "numpy", "pytest", "setuptools", "pip", "unittest", "pydoc_data"],
    noarchive=False,
)
pyz = PYZ(a.pure)

exe = EXE(
    pyz, a.scripts, a.binaries, a.datas, [],
    name="gene-browser",
    console=False,         # a double-clicked program should not open a console window;
                           # the page itself offers a Quit button instead
    upx=False,             # compressed sections make virus scanners nervous for no real gain
    strip=False,
    bootloader_ignore_signals=False,
    disable_windowed_traceback=False,
)
