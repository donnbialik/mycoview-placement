"""The "How this tree was made" steps come from what the build recorded, with every program cited."""
import json
from pathlib import Path

from mycoview_placement.treemethods import CITE, short_command, tree_methods

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "reference-data"


def load(tdir):
    return json.loads((tdir / "build_info.json").read_text())


def test_commands_lose_their_folders():
    assert short_command("$ mafft --auto /Users/someone/tmp/x/its.fasta") == "mafft --auto its.fasta"


def test_its_tree_reads_its_own_log():
    tdir = DATA / "pluteus" / "tree"
    m = tree_methods(tdir, load(tdir), False, "https://example.org/pluteus")
    text = " ".join(s["text"] for s in m["steps"])
    assert "--auto" in text, "Pluteus was aligned with MAFFT --auto (too many sequences for L-INS-i)"
    assert "fixed by the curator (GTR+G)" in text
    assert any(c.startswith("iqtree3 ") for c in m["commands"])
    assert not any("/Users/" in c or "/home/" in c for c in m["commands"])


def test_multilocus_tree_names_every_locus_and_concordance():
    tdir = DATA / "panaeolus" / "multilocus" / "viewer"
    m = tree_methods(tdir, load(tdir), True, "https://example.org/panaeolus")
    text = " ".join(s["text"] for s in m["steps"])
    for locus in ("ITS", "LSU", "SSU", "tef1", "rpb1", "rpb2"):
        assert locus in text
    assert "--localpair" in text and "-gappyout" in text and "0.4" in text
    dois = {c["doi"] for s in m["steps"] for c in s["cite"]}
    assert {CITE[k][1] for k in ("MAFFT", "trimAl", "IQ-TREE", "partitions", "gCF", "sCF")} <= dois
    assert m["script"].endswith("scripts/build_multilocus.py")


def test_every_program_step_is_cited():
    for tdir, multi in ((DATA / "clitocybula" / "tree", False), (DATA / "panaeolus" / "multilocus" / "viewer", True)):
        for s in tree_methods(tdir, load(tdir), multi, "x")["steps"]:
            if s.get("program"):
                assert s["cite"], s["title"]
