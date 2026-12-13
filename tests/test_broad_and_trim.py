"""ITS cut out before comparing (trim.py) and the broad tree that every sequence gets when no genus-level
tree can be built (ondemand.build_broad / run._broad_query), rules 0.7.0. No network, no tree programs."""
import gzip
import json
import random

import pytest

from mycoview_placement import ondemand, orient as O, run as R, trim
from mycoview_placement.result import check_result


def _seq(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def _mut(s, frac, seed):
    r = random.Random(seed)
    b = list(s)
    for j in r.sample(range(len(b)), int(frac * len(b))):
        b[j] = {"A": "C", "C": "G", "G": "T", "T": "A"}[b[j]]
    return "".join(b)


def test_positions_and_describe(tmp_path):
    p = tmp_path / "pos.txt"
    p.write_text("q1\t913 bp.\tSSU: 1-398\tITS1: 399-571\t5.8S: 572-729\tITS2: 730-877\tLSU: 878-913\t\n"
                 "q2\t300 bp.\tSSU: Not found\tITS1: 1-150\t5.8S: 151-300\tITS2: Not found\tLSU: Not found\t\n")
    pos = trim._positions(p)
    assert pos["q1"]["SSU"] == (1, 398) and pos["q1"]["LSU"] == (878, 913) and "ITS2" not in pos["q2"]
    d = trim.describe(dict(length=913, trimmed=True, kept=480, regions=pos["q1"]))
    assert "398 bases of SSU and 36 bases of LSU were left out" in d and "480 bases" in d


def test_trim_without_itsx_keeps_the_sequence(tmp_path):
    s = _seq(500, 1)
    out, info = trim.trim_queries({"1": s}, tmp_path, search="")
    assert out["1"] == s and not info["1"]["trimmed"] and "ITSx is not installed" in trim.describe(info["1"])


@pytest.fixture()
def broad_db(tmp_path):
    """Two orders: Helotiales (eight genera, three records each, around one backbone) and Phacidiales (one
    type record) plus a type record with no order, which must never be taken as the outgroup."""
    back = _seq(520, 7)
    rows = []
    for gi in range(8):
        gb = _mut(back, 0.04 + 0.01 * gi, 100 + gi)
        for si in range(3):
            rows.append((f"NR_{gi}{si}.1", f"Genus{gi} sp{si}", "Helotiales", f"Fam{gi % 2}", f"Genus{gi}",
                         "yes" if si == 0 else "no", _mut(gb, 0.01 * si, 1000 + 10 * gi + si)))
    rows.append(("NR_900.1", "Blankorder one", "", "", "Blankorder", "yes", _mut(back, 0.06, 900)))
    rows.append(("NR_901.1", "Phacidium x", "Phacidiales", "Phacidiaceae", "Phacidium", "yes", _mut(back, 0.12, 901)))
    with gzip.open(tmp_path / "refseq_its_fungi.fasta.gz", "wt") as fh:
        fh.write("".join(f">{r[0]}\n{r[-1]}\n" for r in rows))
    with gzip.open(tmp_path / "refseq_its_fungi.tsv.gz", "wt") as fh:
        fh.write("accession\tname\ttaxid\tkingdom\tphylum\tclass\torder\tfamily\tgenus\ttype_material\ttitle\n")
        for a, n, o, f, g, t, _ in rows:
            fh.write(f"{a}\t{n}\t1\tFungi\tAscomycota\tLeotiomycetes\t{o}\t{f}\t{g}\t{t}\t{n} ITS\n")
    (tmp_path / "build_info.json").write_text(json.dumps(dict(records=len(rows), built="2026-12-12T00:00:00Z",
                                                              files={"refseq_its_fungi.fasta.gz": "cd" * 32})))
    return O.load_db(tmp_path), back


def test_broad_select_spans_genera_and_roots_outside_the_order(broad_db):
    db, back = broad_db
    recs, og, rank, lineage = ondemand.broad_select([_mut(back, 0.05, 5)], db)
    genera = [r["name"].split()[0] for r in recs]
    assert max(genera.count(g) for g in set(genera)) <= ondemand.BROAD_PER_GENUS
    assert (rank, lineage) == ("order", "Helotiales")
    assert og["name"] == "Phacidium x"                     # not the record with no order, though it is nearer
    assert all(r["seq_id"] != og["seq_id"] for r in recs)
    assert {r["provenance"] for r in recs} <= {"type", "unknown"}


def test_broad_tree_needs_the_programs(broad_db, tmp_path, monkeypatch):
    db, back = broad_db
    monkeypatch.setenv("PATH", str(tmp_path / "nothing-here"))
    with pytest.raises(ondemand.Skip, match="not installed"):
        ondemand.build_broad([back], tmp_path, db=db)


def test_broad_query_is_always_unresolved_and_passes_the_website_checks():
    q = dict(label="query_1", verdict="same_described", verdict_reason="Same as Genus0 sp0: mPTP and ASAP agree.",
             evidence=[dict(method="Placement on the reference tree (EPA-ng)", result="Lands next to Genus0 sp0")],
             nearest=[dict(name="Genus0 sp0", accession="NR_00.1", provenance="type_material", counts_as_support=True)])
    info = dict(name="Helotiales (broad tree from NCBI RefSeq)", records=24, genera=["Genus0", "Genus1"], types=8,
                nearest=0.95, farthest=0.88, outgroup="Phacidium x", rank="order", lineage="Helotiales")
    o = dict(summary="Best match 95%; order Helotiales", ranks={"genus": {"name": ""}})
    q = R._broad_query(q, info, o, "no built tree is close enough", "fetching is switched off", "main")
    assert q["verdict"] == "unresolved" and q["tree"].startswith("Helotiales") and q["reference_mode"] == "broad"
    assert "not to judge the species" in q["verdict_reason"] and "Same as Genus0 sp0" in q["verdict_reason"]
    assert [e["method"] for e in q["evidence"][:3]] == [
        "Finding the group: adjusted identity to NCBI's curated fungal ITS set (RefSeq)", "Choosing the tree",
        "Broad tree (no genus-level tree could be built)"]
    job = dict(queries=[dict(label="query_1", sequence="ACGT")])
    res = dict(contract=R.JOB_CONTRACT.replace("job", "result"), engine=dict(name="x", version="1"),
               reference_set=dict(genus="g", version="v"), methods=[dict(name="a", version="1", citation="c")],
               queries=[q])
    from mycoview_placement.result import RESULT_CONTRACT
    res["contract"] = RESULT_CONTRACT
    assert check_result(res, job) == []
