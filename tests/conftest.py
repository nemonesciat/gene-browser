import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))


@pytest.fixture(autouse=True)
def isolated_home(tmp_path, monkeypatch):
    """Never touch the real ~/.genebrowser during tests."""
    monkeypatch.setenv("GENEBROWSER_HOME", str(tmp_path / "gbhome"))
    return tmp_path / "gbhome"


@pytest.fixture
def synthetic_file(tmp_path):
    from genebrowser import demo
    p = tmp_path / "synthetic_23andme.txt"
    demo.main(p)
    return p


def write(tmp_path: Path, name: str, text: str) -> Path:
    p = tmp_path / name
    p.write_text(text, encoding="utf-8")
    return p
