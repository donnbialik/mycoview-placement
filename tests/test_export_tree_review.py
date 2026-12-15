"""The reviewer-tree exporter (scripts/export_tree_review.py) writes a valid mv-tree-review/1 file."""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _export(tmp_path, genus):
    out = tmp_path / f"{genus}.json"
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "export_tree_review.py"),
                        "--genus", genus, "--out", str(out)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return json.loads(out.read_text())


def test_megacollybia_export_is_complete_and_consistent(tmp_path):
    b = _export(tmp_path, "megacollybia")
    assert b["contract"] == "mv-tree-review/1"
    assert b["status"] == "computationally generated"
    tree = (ROOT / "reference-data" / "megacollybia" / "tree" / "tree.treefile").read_bytes()
    assert b["tree_sha256"] == hashlib.sha256(tree).hexdigest()
    ids = [t[0] for t in b["tips"]]
    assert len(ids) == len(set(ids)) == b["counts"]["tips"]
    assert b["newick"].count("(") == b["newick"].count(")")
    for tip in ids:
        assert tip in b["newick"], tip
    # Only GenBank ingroup tips with provenance "unknown" need review.
    prov = {t[0]: t[2] for t in b["tips"]}
    role = {t[0]: t[3] for t in b["tips"]}
    assert set(b["review"]) <= set(ids)
    assert len(b["review"]) == b["counts"]["needs_review"] > 0
    for tip, r in b["review"].items():
        assert role[tip] == "ingroup", tip
        assert r["assessment"] in {"other_genus", "genus_only", "provisional", "no_neighbours",
                                   "agrees", "mixed", "conflicts"}
        assert r["concern"] and r["why_flagged"]
        assert all(u.startswith("https://") for _, u in r["links"])
    assert sum(b["counts"]["by_assessment"].values()) == b["counts"]["needs_review"]
    # "Tree agrees" is a strict subset of "agrees" and never changes provenance.
    agrees = [r for r in b["review"].values() if r["tree_agrees"]]
    assert len(agrees) == b["counts"]["tree_agrees"] > 0
    for r in agrees:
        assert r["assessment"] == "agrees" and list(r["context"]["documented"]) == [r["name"]]
        assert r["context"]["nearest_documented"]["distance"] <= 0.01
    assert "not support" in b["rule_tree_agrees"]
    # Documented records are reviewed only when the tree disagrees, never types.
    prov = {t[0]: t[2] for t in b["tips"]}
    for tip, r in b["review"].items():
        assert r["documented"] == (prov[tip] != "unknown")
        if r["documented"]:
            assert prov[tip] != "type" and r["assessment"] in ("conflicts", "other_genus")
    assert set(b["tip_notes"]) <= set(prov)
    assert b["credits"]
    # Paper links only for blue tips (type or published), DOIs only as https links.
    assert b["papers"] and set(b["papers"]) <= {t for t, p in prov.items() if p in ("type", "published")}
    assert all(p["url"].startswith("https://") for p in b["papers"].values() if "url" in p)
    assert any(p["url"].startswith("https://doi.org/") for p in b["papers"].values() if "url" in p)
    # Sequence length per tip; the clock range brackets its middle value and names its source.
    F = b["tip_fields"]
    assert F[7:9] == ["bp", "ambiguous"] and all(t[F.index("bp")] >= 0 for t in b["tips"])
    # where each specimen was collected: most Megacollybia tips have a country
    assert F[-3:] == ["country", "region", "year"]
    assert sum(1 for t in b["tips"] if t[F.index("country")]) > 0.8 * len(b["tips"])
    c = b["clock"]
    assert 0 < c["rate_low"] <= c["rate_per_site_per_myr"] <= c["rate_high"] and c["url"].startswith("https://doi.org/")
    assert b["support"]["format"] == "SH-aLRT/UFBoot"


def test_export_keeps_personal_data_out(tmp_path):
    b = _export(tmp_path, "clitocybula")
    text = json.dumps(b)
    for word in ["latitude", "longitude", "user_login", "@"]:
        assert word not in text.lower(), word


def test_genus_check_exports_with_its_own_title_and_path_and_is_never_a_genus(tmp_path):
    out = tmp_path / "check.json"
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "export_tree_review.py"),
                        "--data", str(ROOT / "reference-data" / "genus-checks"), "--genus", "camarophyllopsis-va01",
                        "--current-names", "--title", "Genus check", "--out", str(out)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    b = json.loads(out.read_text())
    assert b["title"] == "Genus check"
    assert b["source"].endswith("/reference-data/genus-checks/camarophyllopsis-va01")
    assert "QUERY_iNat375587948" not in b["review"]  # the query is not a GenBank record
    sys.path.insert(0, str(ROOT / "src"))
    from mycoview_placement.genus import list_genera
    assert "camarophyllopsis-va01" not in list_genera() and "genus-checks" not in list_genera()


def test_alignment_travels_beside_the_tree_and_is_named_in_it(tmp_path):
    import gzip
    b = _export(tmp_path, "megacollybia")
    a = b["alignment"]
    f = tmp_path / a["file"]
    assert f.exists() and a["file"] == f"{b['id']}.alignment.fasta.gz"
    gz = f.read_bytes()
    assert hashlib.sha256(gz).hexdigest() == a["sha256"]
    raw = (ROOT / "reference-data" / "megacollybia" / "tree" / "alignment.fasta").read_bytes()
    assert gzip.decompress(gz) == raw and hashlib.sha256(raw).hexdigest() == a["fasta_sha256"]
    names = [l[1:].split()[0] for l in raw.decode().splitlines() if l.startswith(">")]
    assert a["sequences"] == len(names) and {t[0] for t in b["tips"]} <= set(names)
    # same alignment -> same file, byte for byte (fixed gzip timestamp)
    (tmp_path / "again").mkdir()
    b2 = _export(tmp_path / "again", "megacollybia")
    assert b2["alignment"]["sha256"] == a["sha256"]
    assert any("Alignment Viewer" in c for c in b["credits"])
