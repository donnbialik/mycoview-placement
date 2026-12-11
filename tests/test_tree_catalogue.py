"""The tree catalogue (reference-data/CATALOGUE.tsv) must match the trees kept in the repo."""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_catalogue_is_up_to_date():
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "tree_catalogue.py"), "--check"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr + " (run: python scripts/tree_catalogue.py)"


def test_every_reference_tree_has_what_a_rebuild_needs():
    data = ROOT / "reference-data"
    for tree in data.glob("*/tree"):
        genus = tree.parent
        if not (tree / "build_info.json").exists():
            continue
        for need in ["genus.json", "refset.tsv"]:
            assert (genus / need).exists(), f"{genus.name}: {need} missing"
        assert list((genus / "raw").glob("sources_*.json.gz")), f"{genus.name}: raw download snapshot missing"
        for need in ["its.fasta", "alignment.fasta", "alignment.trimmed.fasta", "tree.treefile",
                     "tree.named.treefile", "tips.tsv", "build.log", "build_info.json", "tree.iqtree"]:
            assert (tree / need).exists(), f"{genus.name}: tree/{need} missing"
