"""Engine 0.21.1: a tree is reused only when every input to build_tree.py is the same."""
import json

from mycoview_placement import ondemand, run


def _gdir(tmp_path, refs="seq_id\tsequence\ngenbank:A1\tACGT\n"):
    g = tmp_path / "set"
    g.mkdir()
    (g / "genus.json").write_text(json.dumps({"genus": "X (on-the-fly)", "outgroup": ["genbank:O1"]}))
    (g / "refset.tsv").write_text(refs)
    (g / "outgroup_candidates.tsv").write_text("seq_id\tsequence\ngenbank:O1\tTTTT\n")
    return g


def _fake_build(monkeypatch):
    calls = []

    def fake_run(cmd, env, log):
        calls.append(cmd)
        assert "build_tree.py" in str(cmd[1])
        tree = fake_run.gdir / "tree"
        tree.mkdir(exist_ok=True)
        (tree / "tree.treefile").write_text(f"(A,B,O); build {len(calls)}\n")
    monkeypatch.setattr(ondemand, "_run", fake_run)
    monkeypatch.setattr(ondemand, "_program_version", lambda cmd, env: "1.0")
    return calls, fake_run


def test_key_follows_every_input(tmp_path, monkeypatch):
    monkeypatch.setattr(ondemand, "_program_version", lambda cmd, env: "1.0")
    g = _gdir(tmp_path)
    k = ondemand.tree_key(g, 4, {})
    assert k == ondemand.tree_key(g, 4, {})
    assert k != ondemand.tree_key(g, 8, {})                      # thread count can change IQ-TREE's search
    (g / "refset.tsv").write_text("seq_id\tsequence\ngenbank:A1\tACGA\n")
    assert k != ondemand.tree_key(g, 4, {})
    (g / "refset.tsv").write_text("seq_id\tsequence\ngenbank:A1\tACGT\n")
    monkeypatch.setattr(ondemand, "_program_version", lambda cmd, env: "2.0" if cmd[0] == "iqtree3" else "1.0")
    assert k != ondemand.tree_key(g, 4, {})


def test_second_identical_build_is_reused(tmp_path, monkeypatch):
    calls, fake = _fake_build(monkeypatch)
    cache = tmp_path / "trees"
    g = fake.gdir = _gdir(tmp_path)
    log = tmp_path / "build.log"
    assert ondemand.build_tree_cached("s", g, 4, {}, log, where=cache) is None
    first = (g / "tree" / "tree.treefile").read_text()
    (g / "tree" / "added_later.tsv").write_text("job adds files after the build\n")   # not part of the saved tree
    r = ondemand.build_tree_cached("s", g, 4, {}, log, where=cache)
    assert len(calls) == 1 and r and r["key"] and r["built"]
    assert (g / "tree" / "tree.treefile").read_text() == first
    assert not (g / "tree" / "added_later.tsv").exists()
    assert "tree reused" in log.read_text()
    # a different reference set is built afresh
    (g / "refset.tsv").write_text("seq_id\tsequence\ngenbank:A2\tACGG\n")
    assert ondemand.build_tree_cached("s", g, 4, {}, log, where=cache) is None and len(calls) == 2


def test_switched_off_always_builds(tmp_path, monkeypatch):
    calls, fake = _fake_build(monkeypatch)
    monkeypatch.setenv("MYCOVIEW_FETCH_CACHE", "off")
    assert ondemand.tree_cache_dir() is None
    g = fake.gdir = _gdir(tmp_path)
    for _ in range(2):
        assert ondemand.build_tree_cached("s", g, 4, {}, tmp_path / "log") is None
    assert len(calls) == 2


def test_old_saved_trees_are_pruned(tmp_path, monkeypatch):
    calls, fake = _fake_build(monkeypatch)
    monkeypatch.setattr(ondemand, "TREE_CACHE_KEEP", 2)
    cache = tmp_path / "trees"
    g = fake.gdir = _gdir(tmp_path)
    for i in range(4):
        (g / "refset.tsv").write_text(f"seq_id\tsequence\ngenbank:A{i}\tACGT\n")
        ondemand.build_tree_cached("s", g, 4, {}, tmp_path / "log", where=cache)
    assert len([p for p in cache.iterdir() if p.is_dir()]) == 2


def test_result_says_when_the_tree_was_reused():
    assert run._tree_reused_text({}) == ""
    t = run._tree_reused_text({"tree_reused": {"key": "ab", "built": "2026-12-18T10:00:00Z"}})
    assert "2026-12-18" in t and "not rebuilt" in t
