"""Rules 0.13.0: is a sequence in a curated genus at all? (membership.py, scripts/build_membership.py)

The case (15 Dec 2026): a Russula sequence (Synnemata: Russula sp. 'PA13', 99%+ to five iNat records) was given
"Cannot tell yet" on the Megacollybia tree, 86.5% to MZ159693.1. That record is filed as "Megacollybia
platyphylla" but is identical to the Russula recondita holotype (NR_147635.1)."""
import pytest

from mycoview_placement import membership as M
from mycoview_placement import ondemand, run as R

# Donn's sequence, ITS region only (as ITSx cuts it: after the SSU end ...GGATCATTA, before LSU TTGACCTCAAATC)
RUSSULA_RAW = (
    "TTTCCGTAGGTGAACCTGCGGAAGGATCATTATCGTATAACCGAGGCGCAAGGGCTGTCGCTGACTTTTCGTCGTGCACGCCCGAGTGCTCTCACACACCATCCACC"
    "TCACCYCTATGTGCACCACCGCGTGGGTCCCCTTTCGGCTTGTTCGGAGGGGGGCTTGCGTTTTCACACAAACATTGATGCAGTGTAGAATGTCTTTMTTTTATTT"
    "GCGATCACAYGCAATCAATACAACTTTCAACAACGGATCTCTTGGCTCTCGCATCGATGAAGAACGCAGCGAAATGCGATACGTAATGTGAATTGCAGAATTCAGT"
    "GAATCATCGAATCTTTGAACGCACCTTGCGCCCCTTGGCATTCCGAGGGGCACACCCGTTTGAGTGTCGTGAAATTATCAAAACTCTTTCTTTTTGRTCTTTTGAT"
    "CTGGGGAAAGGTTTTGGACTTGGAGGCCTTTTGCTGGTTTCACCTTGAAGCGAGCTCCTCCTAAATGAATTAGTGGGGTCTGCTTTGCCCGATCCTTGACGTGATA"
    "AGATGCTTCTACGTCTCGGGTTTGGCACTGTCCCTTGGGCACCTGCTTCTAACCGTCCTCATGGACATCGATGGTGTTCTGGTCCACCACCGTTTCATCGGTGGGA"
    "GGCTTGACCCACGAACGAACCTTGACCTCAAATCGGGTGAGACTACCCGCTGAACTTAA")
RUSSULA_ITS = RUSSULA_RAW[RUSSULA_RAW.index("GGATCATTA") + 9:RUSSULA_RAW.index("TTGACCTCAAATC")]

RUSSULACEAE = {"best_identity": 0.943, "ranks": {"genus": {"name": "Russula"}, "family": {"name": "Russulaceae"}}}
RUSSULACEAE_NO_GENUS = {"best_identity": 0.942, "ranks": {"genus": {"name": ""}, "family": {"name": "Russulaceae"}}}
PORO = {"best_identity": 0.91, "ranks": {"genus": {"name": ""}, "family": {"name": "Porotheleaceae"}}}


def test_misfiled_records_are_found_in_the_curated_trees():
    mega = {m["tip"]: m for m in M.load("megacollybia")["misfiled"]}
    assert "MZ159693.1" in mega and mega["MZ159693.1"]["family"] == "Russulaceae"
    assert mega["MZ159693.1"]["best"]["accession"] == "NR_147635.1"          # Russula recondita holotype
    clit = {m["tip"]: m for m in M.load("clitocybula")["misfiled"]}
    assert "GU222309.1" in clit and clit["GU222309.1"]["family"] == "Clitocybaceae"
    assert M.load("megacollybia")["taxon"] == M.load("clitocybula")["taxon"] == "Porotheleaceae"


def test_genus_check_no_longer_reaches_megacollybia_through_the_misfiled_record():
    fg = R._find_genus_module()
    row = fg.screen({"1": RUSSULA_ITS}, fg.load_refs())[0]
    assert row["tree"] == ""                                   # below the 85% floor to every built genus
    assert "MZ159693.1" not in row["closest_reference"]
    ident, _ = R.best_in_genus(row, "Megacollybia")
    assert ident < 0.85


def test_another_family_is_not_this_genus():
    m = M.check("megacollybia", 0.865, "Megacollybia platyphylla", RUSSULACEAE)
    assert not m["belongs"]
    assert any("family Russulaceae" in r and "family Porotheleaceae" in r for r in m["reasons"])
    assert any("genus Russula" in r for r in m["reasons"])
    # the family alone is enough, even when the genus threshold is missed by 0.1 point
    assert not M.check("megacollybia", 0.865, "x", RUSSULACEAE_NO_GENUS)["belongs"]


def test_outside_the_known_range_with_no_family_named():
    floor = M.load("megacollybia")["range_floor"]
    m = M.check("megacollybia", floor - 0.05, "Megacollybia fallax", {})
    assert not m["belongs"] and "most isolated" in m["reasons"][0]


def test_an_undescribed_species_of_the_family_keeps_its_place():
    """Below the range but NCBI's curated set puts it in the genus's family: the tree (with its neighbouring
    genera) judges it, as before."""
    floor = M.load("megacollybia")["range_floor"]
    assert M.check("megacollybia", floor - 0.05, "Megacollybia fallax", PORO)["belongs"]
    assert M.check("megacollybia", 0.995, "Megacollybia rodmanii", PORO)["belongs"]


def test_choose_tree_refuses_a_tree_of_another_family():
    built = R.built_genera()
    row = {"tree": "megacollybia", "candidate_genus": "Megacollybia",
           "by_genus": "Megacollybia 86.48% (Megacollybia platyphylla) | Panaeolus 79.38% (Panaeolus sp.)"}
    slug, why = R.choose_tree(row, RUSSULACEAE_NO_GENUS, built)
    assert slug == "" and "not in that genus" in why


def test_chosen_genus_job_is_not_placed_on_a_tree_it_does_not_belong_to(tmp_path, monkeypatch):
    """Donn's job with Megacollybia chosen: no verdict on the Megacollybia tree; the result says why and looks
    for where it belongs (here the on-the-fly and broad trees are switched off for the test)."""
    def skip(*a, **k):
        raise ondemand.Skip("switched off for the test")
    monkeypatch.setattr(ondemand, "choose_candidates", skip)
    monkeypatch.setattr(ondemand, "build_broad", skip)
    job = dict(contract=R.JOB_CONTRACT, genus="Megacollybia", title="t", options={},
               queries=[dict(label="russula", sequence=RUSSULA_RAW)])
    try:
        res = R.run_job(job, tmp_path / "run")
    except R.JobError as e:          # the placement programs are not installed here and the result still holds
        pytest.skip(str(e))
    q = res["queries"][0]
    assert q["tree"] is None
    assert q["verdict_reason"].startswith("Not Megacollybia, the genus chosen for this job")
    mem = next(e for e in q["evidence"] if e["method"].startswith("Is it Megacollybia at all?"))
    assert "Russulaceae" in mem["result"] and "not placed on the Megacollybia tree you chose" in mem["result"]
    assert mem["explanation_url"].endswith("#is-it-this-genus-at-all")
    assert any("not Megacollybia" in n for n in res["notes"])
