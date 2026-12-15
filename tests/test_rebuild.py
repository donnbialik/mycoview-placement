"""Rebuilding a person's version of a reviewer tree (rebuild.py)."""
from __future__ import annotations

import base64
import gzip
import hashlib
import random
import shutil

import pytest

from mycoview_placement import rebuild as RB
from mycoview_placement.run import JobError


def bundle_with(rows, loci=None, lens=None, outgroups=("genbank:O1",)):
    fasta = "".join(f">{n}\n{s}\n" for n, s in rows).encode()
    b = dict(id="g-2026-12-01-abcdef12", tips=[[n, "Name", "unknown", "ingroup", "", "genbank", 0] for n, _ in rows],
             outgroups=list(outgroups), alignment=dict(data_gz_base64=base64.b64encode(gzip.compress(fasta)).decode(),
                                                      fasta_sha256=hashlib.sha256(fasta).hexdigest()),
             methods=dict(steps=[dict(title="Align", text="MAFFT", cite=[]), dict(title="Trim", text="master trim", cite=[]),
                                 dict(title="Build the tree", text="master tree", cite=[])]))
    if loci:
        b["loci"], b["alignment_lengths"] = loci, lens
    return b


def job_for(b, drop=(), outgroup=()):
    return dict(contract=RB.JOB_CONTRACT, tree=dict(id=b["id"], sha256="f" * 64), version=dict(id=1, name="mine", state_sha256="s" * 64),
                drop=list(drop), outgroup=list(outgroup))


def test_gap_columns_go_and_partitions_are_renumbered():
    rows = [("A", "AC-GT--A"), ("B", "AC-GA--A")]
    new, parts, removed = RB.drop_gap_columns(rows, [("ITS", 1, 3), ("LSU", 4, 6), ("tef1", 7, 8)])
    assert new == [("A", "ACGTA"), ("B", "ACGAA")] and removed == 3
    assert parts == [("ITS", 1, 2), ("LSU", 3, 4), ("tef1", 5, 5)]
    new, parts, _ = RB.drop_gap_columns([("A", "AC---")], [("ITS", 1, 2), ("LSU", 3, 5)])
    assert parts == [("ITS", 1, 2)], "a locus no kept tip has is dropped"


def test_alignment_comes_from_the_tree_file_and_is_checked():
    b = bundle_with([("A", "ACGT"), ("B", "ACGA")])
    assert RB.read_alignment(b) == [("A", "ACGT"), ("B", "ACGA")]
    b["alignment"]["fasta_sha256"] = "0" * 64
    with pytest.raises(JobError, match="fingerprint"):
        RB.read_alignment(b)
    with pytest.raises(JobError, match="no alignment"):
        RB.read_alignment({"alignment": {}})


def test_refuses_what_cannot_be_rebuilt(tmp_path):
    b = bundle_with([(n, "ACGT" * 30) for n in ["O1", "A", "B", "C", "D"]])
    with pytest.raises(JobError, match="not on the tree file"):
        RB.run_rebuild(job_for(b, drop=["ZZ"]), b, tmp_path, bin_dir="/nonexistent")
    with pytest.raises(JobError, match="at least 4"):
        RB.run_rebuild(job_for(b, drop=["A", "B"]), b, tmp_path, bin_dir="/nonexistent")
    with pytest.raises(JobError, match="not a rebuild job"):
        RB.run_rebuild({"contract": "x"}, b, tmp_path)


def test_newick_reading():
    nw = "(O1:0.2,((A:0.01,B:0.01)99/100:0.05,(C:0.01,D:0.01)90/95:0.05)100/100:0.1);"
    assert RB._leaves(nw) == ["O1", "A", "B", "C", "D"]
    assert {"C", "D"} in RB._clades(nw) and {"A", "C"} not in RB._clades(nw)


def _evolve(seed=1, n=400):
    rnd = random.Random(seed)
    root = "".join(rnd.choice("ACGT") for _ in range(n))
    mut = lambda s, k: "".join(c if rnd.random() > k else rnd.choice("ACGT") for c in s)
    a, b = mut(root, 0.05), mut(root, 0.05)
    return [("O1", mut(root, 0.25)), ("O2", mut(root, 0.25)), ("A1", mut(a, 0.01)), ("A2", mut(a, 0.01)), ("A3", mut(a, 0.01)),
            ("B1", mut(b, 0.01)), ("B2", mut(b, 0.01)), ("X9", mut(b, 0.02))]


@pytest.mark.skipif(not (shutil.which("iqtree3") and shutil.which("trimal")), reason="needs iqtree3 and trimal on PATH")
def test_rebuild_its_tree_end_to_end(tmp_path):
    rows = _evolve()
    rows = [(n, s[:50] + "----" + s[50:]) for n, s in rows]            # an all-gap stretch the subset must lose
    b = bundle_with(rows, outgroups=("genbank:O1", "genbank:O2"))
    r = RB.run_rebuild(job_for(b, drop=["X9"]), b, tmp_path, threads=1)
    assert sorted(RB._leaves(r["newick"])) == ["A1", "A2", "A3", "B1", "B2", "O1", "O2"]
    assert r["contract"] == RB.RESULT_CONTRACT and r["tips"] == 7 and r["outgroup"] == ["O1", "O2"]
    assert r["model"] and r["log_likelihood"] < 0
    assert [s["title"] for s in r["methods"]["steps"]] == ["Align", "Keep the tips of this version", "Trim", "Build the tree"], \
        "the master's own trim is replaced by the rebuild's"
    assert "-o O1,O2" in r["methods"]["commands"][-1] and r["methods"]["commands"][0].startswith("trimal")
    text = gzip.decompress(base64.b64decode(r["alignment"]["data_gz_base64"]))
    assert hashlib.sha256(text).hexdigest() == r["alignment"]["sha256"]
    assert text.count(b">") == 7 and b">X9" not in text
    assert any("trimAl" in c for c in r["credits"]) and any("IQ-TREE" in c for c in r["credits"])


@pytest.mark.skipif(not shutil.which("iqtree3"), reason="needs iqtree3 on PATH")
def test_rebuild_multilocus_keeps_partitions_and_own_outgroup(tmp_path):
    its, lsu = _evolve(1, 300), _evolve(2, 200)
    rows = [(n, s + t) for (n, s), (_, t) in zip(its, lsu)]
    b = bundle_with(rows, loci=["ITS", "LSU"], lens={"ITS": 300, "LSU": 200})
    r = RB.run_rebuild(job_for(b, drop=["O1", "O2"], outgroup=["B1", "B2", "X9"]), b, tmp_path, threads=1)
    assert r["partitions"] == [["ITS", 1, 300], ["LSU", 301, 500]]
    assert r["outgroup"] == ["B1", "B2", "X9"] and "-p partitions.nex" in r["methods"]["commands"][-1]
    assert "chosen for this version" in r["methods"]["steps"][-1]["text"]
    assert not r["warnings"], r["warnings"]
