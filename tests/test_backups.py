"""The backup scripts and Zenodo metadata stay valid (see docs/backups.md)."""
import json
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def test_zenodo_metadata():
    meta = json.loads((ROOT / ".zenodo.json").read_text())
    assert meta["upload_type"] == "software"
    assert meta["creators"] and all("name" in c for c in meta["creators"])
    assert meta["license"].lower() == "bsd-3-clause"


@pytest.mark.skipif(shutil.which("bash") is None, reason="needs bash")
@pytest.mark.parametrize("script", ["mac_backup.sh", "install_backup_mac.sh"])
def test_backup_scripts_parse(script):
    subprocess.run(["bash", "-n", str(ROOT / "scripts" / "backup" / script)], check=True)


def test_zenodo_doi_log():
    import re
    rows = (ROOT / "docs" / "zenodo-dois.tsv").read_text().splitlines()
    assert rows[0].split("\t") == ["archived", "tag", "doi", "zenodo_record", "commit"]
    tags = set()
    for row in rows[1:]:
        date, tag, doi, url, commit = row.split("\t")
        assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", date)
        assert re.fullmatch(r"10\.5281/zenodo\.\d+", doi)
        assert url.startswith("https://zenodo.org/records/")
        assert tag not in tags
        tags.add(tag)
    assert "snapshot-2026-12-11" in tags


@pytest.mark.skipif(shutil.which("bash") is None, reason="needs bash")
def test_record_doi_script_parses():
    subprocess.run(["bash", "-n", str(ROOT / "scripts" / "backup" / "record_zenodo_doi.sh")], check=True)
