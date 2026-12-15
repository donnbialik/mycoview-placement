"""Orientation (finding the group) and automatic tree choice, on a small hand-made reference set."""
import gzip
import json

import pytest

from mycoview_placement import orient as O
from mycoview_placement import run as R
from mycoview_placement.result import check_result

# Two made-up "genera": A sequences share one backbone, B another.
BACK_A = ("TCCGTAGGTGAACCTGCGGAAGGATCATTACTGAAGAAATGACAGAGTTGAGCTGACTCCCTTTAAGGAGTATGTGCTCGCTCCGTCGCTTTTTCT"
          "ACTTCTCCCCTGTGAACCCTTTGTAGGCTTTTTATGGAATTTTGTGGGGGGACTTTCAGGGCCTTGGCCTTGTTGTGTTATCTCTCATTTCCATGG")
BACK_B = ("TTGAATATACAACATGGGGGGATGTTGCTGACTGTTCATCCATTGTATGGTAATGTGCACTCCCCCCTATTATTCATAATTCCACCTGTGCACAT"
          "AGAGTAGGCGTGGATTCAGTTCCTCGCCTATGTTATTACACACATGCTCTGTGAAAGATTGTTTATATATAAAAAGAATATTACAACTTTCAAC")


def mutate(s, n, start=5, step=13):
    b = list(s)
    for i in range(n):
        j = start + step * i
        b[j] = {"A": "C", "C": "G", "G": "T", "T": "A"}[b[j]]
    return "".join(b)


@pytest.fixture()
def db(tmp_path):
    rows = [("NR_1.1", "Alpha one", "Alpha", "Alphaceae", "yes", mutate(BACK_A, 1)),
            ("NR_2.1", "Alpha two", "Alpha", "Alphaceae", "no", mutate(BACK_A, 2, 9)),
            ("NR_3.1", "Alpha three", "Alpha", "Alphaceae", "no", mutate(BACK_A, 3, 11)),
            ("NR_4.1", "Beta one", "Beta", "Betaceae", "yes", mutate(BACK_B, 1)),
            ("NR_5.1", "Beta two", "Beta", "Betaceae", "no", mutate(BACK_B, 2, 7))]
    with gzip.open(tmp_path / "refseq_its_fungi.fasta.gz", "wt") as fh:
        fh.write("".join(f">{a}\n{s}\n" for a, *_, s in rows))
    with gzip.open(tmp_path / "refseq_its_fungi.tsv.gz", "wt") as fh:
        fh.write("accession\tname\ttaxid\tkingdom\tphylum\tclass\torder\tfamily\tgenus\ttype_material\ttitle\n")
        for a, n, g, f, t, _ in rows:
            fh.write(f"{a}\t{n}\t1\tFungi\tBasidiomycota\tAgaricomycetes\tAgaricales\t{f}\t{g}\t{t}\t{n} ITS\n")
    (tmp_path / "build_info.json").write_text(json.dumps(dict(records=5, built="2026-12-12T00:00:00Z",
                                                              files={"refseq_its_fungi.fasta.gz": "ab" * 32})))
    return O.load_db(tmp_path)


def test_names_genus_when_pool_agrees_and_close(db):
    o = O.orient_one(db, BACK_A)
    assert O.named_genus(o) == "Alpha" and O.named_family(o) == "Alphaceae"
    assert o["best_identity"] > 0.99
    assert "genus Alpha" in o["summary"]


def test_reverse_complement_is_found(db):
    o = O.orient_one(db, O.revcomp(BACK_B))
    assert O.named_genus(o) == "Beta"


def test_far_sequence_names_no_genus(db):
    far = mutate(BACK_A, 21, 3, 9)    # about 90% identical: below the genus threshold, above family
    o = O.orient_one(db, far)
    assert O.named_genus(o) == ""
    assert O.named_family(o) == "Alphaceae"
    assert "below the genus threshold" in o["summary"]


def test_choose_tree_rules():
    built = {"Clitocybula": "clitocybula"}
    o_built = {"best_identity": 0.99, "ranks": {"genus": {"name": "Clitocybula"}}}
    o_other = {"best_identity": 0.97, "ranks": {"genus": {"name": "Hydropus"}, "family": {"name": "Porotheleaceae"}}}
    close_screen = {"tree": "clitocybula", "candidate_genus": "Clitocybula", "by_genus": "Clitocybula 99.50% (X)"}
    far_screen = {"tree": "", "candidate_genus": "none", "by_genus": "Clitocybula 83.00% (X)"}
    # closest reference overall is a labelled neighbour (another genus) at 96%, the tree's own genus only 92%
    neighbour_screen = {"tree": "clitocybula", "candidate_genus": "unclear", "by_genus": "Clitocybula 92.00% (X)"}
    assert R.choose_tree(far_screen, o_built, built)[0] == "clitocybula"
    assert R.choose_tree(far_screen, o_other, built)[0] == ""            # belongs to a genus with no tree
    assert R.choose_tree(close_screen, o_other, built)[0] == "clitocybula"  # built tree is closer than NCBI
    assert R.choose_tree(far_screen, {}, built)[0] == ""
    assert R.choose_tree(neighbour_screen, o_other, built)[0] == ""    # 97% Hydropus beats 92% own references


def test_auto_job_with_no_tree_gives_a_valid_result(db, tmp_path, monkeypatch):
    """A sequence no tree can be built for (on-the-fly and broad tree both skipped): the result says where it
    belongs, names both reasons, lists NCBI's nearest records with provenance, logs the wanted genus and passes
    the website's checks."""
    from mycoview_placement import ondemand

    def no_broad(*a, **k):
        raise ondemand.Skip("made-up reason for the test")
    monkeypatch.setattr(O, "load_db", lambda *a, **k: db)
    monkeypatch.setattr(ondemand, "build_broad", no_broad)
    job = dict(contract=R.JOB_CONTRACT, genus="Auto", title="t", options={},
               queries=[dict(label="far_one", sequence=BACK_B)])
    res = R.run_job(job, tmp_path / "run")
    q = res["queries"][0]
    assert q["verdict"] == "unresolved" and q["tree"] is None and q["wanted_genus"] == "Beta"
    assert "genus Beta" in q["verdict_reason"]
    choosing = next(e["result"] for e in q["evidence"] if e["method"] == "Choosing the tree")
    assert "no broad tree either: made-up reason for the test" in choosing
    assert q["evidence"][0]["method"].startswith("Preparing the sequence")
    assert R._where({"best_identity": 0.84, "ranks": {"genus": {"name": ""}, "family": {"name": ""},
                                                       "order": {"name": "Agaricales"}}}).startswith("the order Agaricales")
    assert q["nearest"][0]["accession"] == "NR_4.1" and q["nearest"][0]["provenance"] == "type_material"
    assert res["reference_set"]["mode"] == "automatic" and res["wanted_genera"] == ["Beta"]
    assert check_result(res, job) == []
    from mycoview_placement.worker import log_wanted
    log_wanted(res, 7, tmp_path / "wanted.tsv")
    assert (tmp_path / "wanted.tsv").read_text().splitlines()[1].split("\t")[1:] == ["7", "Beta", "1"]


def test_refseq_copy_is_recognised_as_its_genbank_original():
    """NR_119695.1 is NCBI's RefSeq copy of EU623761, the Megacollybia rodmanii type, which is a tree reference
    under its GenBank number. Submitted under the NR_ number, it must still be left out of its own comparison."""
    from pathlib import Path
    from mycoview_placement.genus import load_genus
    if not (O.DB_DIR / "refseq_sources.tsv.gz").exists():
        pytest.skip("refseq_sources.tsv.gz not built")
    lines = (Path(__file__).parent / "data" / "refseq_copy_NR_119695.fasta").read_text().split("\n")
    seq = "".join(l.strip() for l in lines[1:])
    label = "NR_119695.1_Megacollybia_rodmanii"
    out = R.same_records(dict(title="", queries=[dict(label=label, sequence=seq)]), load_genus("megacollybia"))
    assert label in out
    tip, how = out[label]
    assert "EU623761" in tip and "copy of EU623761" in how
    assert "NR_119695" in R.refseq_aliases()["EU623761"]


# ---- NCBI curated-set review rules 4-8 (rules 0.15.0) ------------------------------------------------------------

def _add_review_files(d, supplement=True, caution=(), reliability=True, cutoffs=None):
    if supplement:
        with gzip.open(d / "type_supplement.fasta.gz", "wt") as fh:
            fh.write(f">MV1\n{mutate(BACK_B, 1, 41)}\n")
        with gzip.open(d / "type_supplement.tsv.gz", "wt") as fh:
            fh.write("accession\tname\ttaxid\tkingdom\tphylum\tclass\torder\tfamily\tgenus\ttype_material\ttitle\tsource\t"
                     "evidence\tlineage_source\n")
            fh.write("MV1\tBeta three\t\tFungi\tBasidiomycota\tAgaricomycetes\tAgaricales\tBetaceae\tBeta\tyes\tBeta three ITS"
                     "\tMycoView type supplement\ttest\ttest\n")
    if caution:
        (d / "caution_list.tsv").write_text("accession\tname\tproblem\n" + "".join(f"{a}\tx\tsuspect\n" for a in caution))
    if reliability:
        (d / "genus_reliability.tsv").write_text(
            "low\thigh\tall_pct\tall_n\tagaricales_pct\tagaricales_n\tsource\n"
            "0\t0.943\t70.0\t100\t88.0\t50\tt\n0.943\t1.001\t90.0\t100\t95.0\t50\tt\n")
    if cutoffs:
        (d / "genus_cutoffs_by_family.tsv").write_text(
            "family\trecords\tgenera\tpairs\tsame_genus_pairs\tcutoff\tf_measure\tusable\n" + cutoffs)


def test_type_supplement_is_read_and_labelled(db, tmp_path):
    _add_review_files(tmp_path)
    d2 = O.load_db(tmp_path)
    assert len(d2.seqs) == len(db.seqs) + 1 and "MycoView type supplement" in d2.version
    o = O.orient_one(d2, mutate(BACK_B, 1, 41))
    assert o["top"][0]["accession"] == "MV1" and o["top"][0]["source"] == O.SUPPLEMENT_SOURCE
    assert "MycoView's type supplement" in o["summary"] and "not from NCBI" in o["summary"]
    assert len(O.load_db(tmp_path, supplement=False).seqs) == len(db.seqs)


def test_caution_list_records_do_not_vote(tmp_path, db):
    _add_review_files(tmp_path, supplement=False, caution=("NR_1",))
    d2 = O.load_db(tmp_path)
    o = O.orient_one(d2, mutate(BACK_A, 1))          # identical to NR_1, which is on the caution list
    assert all(h["accession"] != "NR_1.1" for h in o["pool"])
    assert "caution list" in o["summary"] and "NR_1.1" in o["summary"]


def test_reliability_sentence(tmp_path, db):
    _add_review_files(tmp_path, supplement=False)
    o = O.orient_one(O.load_db(tmp_path), BACK_A)
    assert o["reliability"]["percent"] == 95.0              # Agaricales row, top band
    assert "in the right genus 95% of the time" in o["summary"]


def test_per_family_cutoffs_only_when_asked_and_usable(tmp_path, db):
    far = mutate(BACK_A, 21, 3, 9)                           # ~90%: below 94.3%
    _add_review_files(tmp_path, supplement=False, cutoffs="Alphaceae\t3\t2\t3\t2\t0.880\t0.900\tyes\n")
    d2 = O.load_db(tmp_path)
    assert O.named_genus(O.orient_one(d2, far)) == ""      # default: Vu et al. 2019
    o = O.orient_one(d2, far, genus_cutoffs="per_family")
    assert O.named_genus(o) == "Alpha" and "per-family" in o["ranks"]["genus"]["threshold_source"]
    (tmp_path / "genus_cutoffs_by_family.tsv").write_text(
        "family\trecords\tgenera\tpairs\tsame_genus_pairs\tcutoff\tf_measure\tusable\nAlphaceae\t3\t2\t3\t2\t0.880\t0.600\tno\n")
    assert O.named_genus(O.orient_one(O.load_db(tmp_path), far, genus_cutoffs="per_family")) == ""
    with pytest.raises(ValueError):
        O.orient_one(d2, far, genus_cutoffs="nonsense")
