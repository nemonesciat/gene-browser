import time

import pytest

from genebrowser import installer


def wait_for(predicate, seconds=5.0):
    end = time.time() + seconds
    while time.time() < end:
        if predicate():
            return True
        time.sleep(0.01)
    return False


def test_every_catalogue_entry_is_complete_and_installable():
    keys = [c["key"] for c in installer.CATALOGUE]
    assert len(keys) == len(set(keys))
    for c in installer.CATALOGUE:
        assert all(c[f] for f in ("title", "adds", "size", "source", "terms", "minutes"))
    # Every key must be one _install knows, or installing it would fail only at run time.
    assert set(keys) <= {"clinvar", "gwas", "lineage", "inheritance", "pharmacogenes", "descriptions"}


def test_unknown_source_is_refused():
    with pytest.raises(ValueError):
        installer.Installer().start("something-else")


def test_a_finished_install_reports_records_and_runs_the_callback(monkeypatch):
    monkeypatch.setattr(installer, "_install", lambda key, job: 1234)
    done = []
    ins = installer.Installer()
    ins.start("clinvar", after=done.append)
    assert wait_for(lambda: done)
    job = ins.state()["job"]
    assert job["ok"] and job["records"] == 1234 and job["finished"]
    assert done == ["clinvar"]
    assert ins.running() is None


def test_a_failed_install_keeps_the_message_and_does_not_run_the_callback(monkeypatch):
    def boom(key, job):
        raise OSError("ftp.ncbi.nlm.nih.gov refused the connection")

    monkeypatch.setattr(installer, "_install", boom)
    done = []
    ins = installer.Installer()
    ins.start("gwas", after=done.append)
    assert wait_for(lambda: ins.running() is None and ins.state()["job"])
    job = ins.state()["job"]
    assert not job["ok"] and "refused the connection" in job["error"]
    assert done == []


def test_only_one_install_runs_at_a_time(monkeypatch):
    release = []

    def slow(key, job):
        while not release:
            time.sleep(0.01)
        return 1

    monkeypatch.setattr(installer, "_install", slow)
    ins = installer.Installer()
    ins.start("clinvar")
    assert wait_for(lambda: ins.running() is not None)
    with pytest.raises(RuntimeError):
        ins.start("gwas")
    release.append(True)
    assert wait_for(lambda: ins.running() is None)


def test_download_progress_reaches_the_job(monkeypatch):
    """sources.download reports bytes through the installer's hook."""
    from genebrowser.sources import _report

    def fake(key, job):
        _report(5_000_000, 20_000_000)
        return 7

    monkeypatch.setattr(installer, "_install", fake)
    ins = installer.Installer()
    ins.start("clinvar")
    assert wait_for(lambda: ins.running() is None)
    job = ins.state()["job"]
    assert job["downloaded"] == 5_000_000 and job["total"] == 20_000_000


def test_progress_from_a_terminal_download_is_harmless():
    """`genebrowser db fetch` runs with no hook set; reporting must not raise."""
    from genebrowser.sources import _report
    installer.set_progress(None)
    _report(1, 2)


def test_installed_reports_each_database(monkeypatch):
    monkeypatch.setattr(installer.store.db_path(), "exists", lambda: True, raising=False) \
        if False else None
    from genebrowser import lineage, pgx
    monkeypatch.setattr(lineage, "available", lambda: True)
    monkeypatch.setattr(pgx, "available", lambda: False)
    monkeypatch.setattr(installer.store, "sources", lambda con: [{"name": "clinvar"},
                                                                 {"name": "gwas-2026"}])
    monkeypatch.setattr(installer.store, "connect", lambda: _FakeCon())
    monkeypatch.setattr(installer.store, "db_path", lambda: _AlwaysThere())
    got = installer.installed()
    assert got["clinvar"] and got["gwas"] and got["lineage"]
    assert not got["pharmacogenes"] and not got["inheritance"]


class _FakeCon:
    def close(self):
        pass


class _AlwaysThere:
    def exists(self):
        return True
