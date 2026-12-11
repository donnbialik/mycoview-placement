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
