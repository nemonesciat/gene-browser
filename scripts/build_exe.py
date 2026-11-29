"""Build the standalone program (maintainer tool).

    pip install -e ".[package]"
    python scripts/build_exe.py

Produces one self-contained file in dist/ for whichever system you run it on: PyInstaller
packs the Python it finds, so a Windows .exe has to be built on Windows, a macOS binary on
macOS, and so on. Release builds come from .github/workflows/release.yml, which does exactly
this on each of the three.

The public databases are deliberately left out: they are large, they change, and the app
downloads them itself on first use.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = ROOT / "packaging" / "gene-browser.spec"


def main() -> int:
    try:
        import PyInstaller  # noqa: F401
    except ImportError:
        print('PyInstaller is not installed. Run:  pip install -e ".[package]"', file=sys.stderr)
        return 1
    cmd = [sys.executable, "-m", "PyInstaller", "--noconfirm", "--clean",
           "--distpath", str(ROOT / "dist"), "--workpath", str(ROOT / "build"),
           str(SPEC)]
    print(" ".join(cmd))
    code = subprocess.call(cmd, cwd=SPEC.parent)
    if code:
        return code
    built = sorted((ROOT / "dist").glob("gene-browser*"))
    for f in built:
        print(f"\n{f}  ({f.stat().st_size / 1e6:.0f} MB)")
    print("\nTry it:  dist/gene-browser --help")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
