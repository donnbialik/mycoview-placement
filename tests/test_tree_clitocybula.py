"""The committed Clitocybula reference tree agrees with its tip table and with the refset."""
import csv
import json
import re
from pathlib import Path

D = Path(__file__).resolve().parents[1] / "reference-data/clitocybula"


def rows(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def tree_tips(path):
    nwk = open(path).read()
    return set(re.findall(r"(?<=[(,])([^(),:]+)(?=:)", nwk))


def test_tips_match_tree_and_roles():
    tips = {r["tip_label"]: r for r in rows(D / "tree/tips.tsv")}
    assert tree_tips(D / "tree/tree.treefile") == set(tips)
    info = json.load(open(D / "tree/build_info.json"))
    assert info["tips"] == len(tips)
    assert info["outgroups"] == ["genbank:EU623761.1"]
    assert [t for t, r in tips.items() if r["role"] == "outgroup"] == ["EU623761.1"]
    assert tips["MK713541.1"]["role"] == "ingroup"  # C. lacerata neotype


def test_every_decision_names_a_real_row_and_a_decider():
    ref = {r["seq_id"] for r in rows(D / "refset.tsv")}
    for f in ("outside_clitocybula.tsv", "tree_exclusions.tsv"):
        for r in rows(D / f):
            assert r["seq_id"] in ref, (f, r["seq_id"])
            assert r["decided_by"] and r["reason"], (f, r["seq_id"])


def test_not_clitocybula_rows_are_never_ingroup():
    tips = {r["seq_id"]: r for r in rows(D / "tree/tips.tsv")}
    outside = {r["seq_id"] for r in rows(D / "outside_clitocybula.tsv")}
    neighbours = {r["seq_id"] for r in rows(D / "neighbour_lineages.tsv")}
    for s in outside | neighbours:
        if s in tips:
            assert tips[s]["role"] == "neighbour_not_clitocybula", s
    excluded = {r["seq_id"] for r in rows(D / "tree_exclusions.tsv")}
    assert not excluded & set(tips)


def test_input_log_accounts_for_every_row():
    log = rows(D / "tree/tree_input_log.tsv")
    ref = rows(D / "refset.tsv")
    nb = rows(D / "neighbour_lineages.tsv")
    assert len(log) == len(ref) + len(nb) + 1  # + outgroup
    assert sum(r["status"] == "kept" for r in log) == len(rows(D / "tree/tips.tsv"))
    assert all(r["reason"] for r in log if r["status"] != "kept")
