"""Rules 0.11.0: unmarked types, neighbouring genera's types on on-the-fly trees, the genus check, and records
filed under one genus that sit among another genus's types (the Camarophyllopsis case, iNat 375587948)."""
import csv
import gzip
import importlib.util
import json
import random
from pathlib import Path

from mycoview_placement import hidden_types, ondemand

ROOT = Path(__file__).resolve().parents[1]


def _script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _seq(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


# ------------------------------------------------------------------ hidden types

def test_the_olivaceogrisea_holotype_is_listed():
    h = hidden_types.lookup("genbank:MK894564.1")
    assert h["name"] == "Camarophyllopsis olivaceogrisea" and hidden_types.is_type(h)
    assert "10.3897/mycokeys.57.36416" in hidden_types.reason(h)
    other = hidden_types.lookup("genbank:MK894563.1")          # a specimen the paper examined: name only
    assert other["name"] == "Camarophyllopsis olivaceogrisea" and not hidden_types.is_type(other)
    assert hidden_types.lookup("inat:123") is None and hidden_types.lookup("genbank:XX000001.1") is None


def test_hidden_types_table_is_well_formed():
    rows = list(csv.DictReader(open(hidden_types.TABLE, newline=""), delimiter="\t"))
    assert rows and list(rows[0]) == hidden_types.COLUMNS
    for r in rows:
        assert r["name"] and r["source"] and r["checked"] and r["type_kind"]
        assert "." not in r["accession"]                       # accession without version


def test_possible_types_are_flagged_only_under_placeholder_names():
    paper = ["Two new agaricoid species of the family Clavariaceae (Agaricales, Basidiomycota) from China, MycoKeys 57"]
    assert hidden_types.maybe_type("Camarophyllopsis sp. MZ-2019a", paper)
    assert hidden_types.maybe_type("Hodophilus sp. 'X1'", ["Hodophilus sp. nov. from Spain, Mycol Prog"])
    assert not hidden_types.maybe_type("Camarophyllopsis schulzeri", paper)         # already named
    assert not hidden_types.maybe_type("Camarophyllopsis sp.", ["New records of Clavariaceae, Czech Mycol"])


def test_corrected_names_curator_wins(tmp_path):
    ids = ["genbank:MK894564.1", "genbank:X1.1"]
    assert hidden_types.corrected_names(tmp_path, ids) == {"genbank:MK894564.1": "Camarophyllopsis olivaceogrisea"}
    (tmp_path / "name_corrections.tsv").write_text("seq_id\tcorrected_name\ngenbank:MK894564.1\tCamarophyllopsis z\n"
                                                    "genbank:X1.1\tGenus y\n")
    assert hidden_types.corrected_names(tmp_path, ids) == {"genbank:MK894564.1": "Camarophyllopsis z",
                                                           "genbank:X1.1": "Genus y"}


def test_assign_provenance_counts_a_listed_holotype_and_flags_possible_ones(tmp_path, monkeypatch):
    g = tmp_path / "camtest"
    (g / "raw").mkdir(parents=True)
    (g / "genus.json").write_text(json.dumps(dict(genus="Camarophyllopsis", outgroup=["genbank:NR_1.1"])))
    paper = "Two new agaricoid species of the family Clavariaceae | MycoKeys 57, 85-100 (2019)"
    gb = [dict(acc="MK894564.1", org="Camarophyllopsis sp. MZ-2019a", voucher="GDGM44519", type_material="",
               refs=paper, identified_by=""),
          dict(acc="MK894565.1", org="Camarophyllopsis sp.", voucher="GDGM44501", type_material="",
               refs=paper, identified_by=""),
          dict(acc="KP257104.1", org="Camarophyllopsis schulzeri", voucher="SAV F3500", type_material="",
               refs="Multilocus phylogenetic reconstruction of the Clavariaceae | Mycologia 108 (2016)",
               identified_by="")]
    (g / "raw" / "sources_2026-12-14.json.gz").write_bytes(gzip.compress(json.dumps(dict(genbank=gb, inat=[])).encode()))
    with open(g / "refset.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["seq_id", "name", "provenance", "specimen", "source_url", "curator", "note", "sequence"])
        for x in gb:
            w.writerow([f"genbank:{x['acc']}", x["org"], "unknown", x["voucher"], "", "", "", "ACGT"])
    monkeypatch.setenv("MYCOVIEW_DATA_ROOT", str(tmp_path))
    p = _script("assign_provenance")
    p.main("camtest", "2026-12-14")
    rows = {r["seq_id"]: r for r in csv.DictReader(open(g / "refset.tsv"), delimiter="\t")}
    assert rows["genbank:MK894564.1"]["provenance"] == "type"
    assert "holotype of Camarophyllopsis olivaceogrisea" in rows["genbank:MK894564.1"]["note"]
    assert rows["genbank:MK894565.1"]["provenance"] == "published"
    assert "possibly an unmarked type" in rows["genbank:MK894565.1"]["note"]
    assert rows["genbank:KP257104.1"]["provenance"] == "published"
    flagged = list(csv.DictReader(open(g / "possible_hidden_types.tsv"), delimiter="\t"))
    assert [r["seq_id"] for r in flagged] == ["genbank:MK894565.1"]


# ------------------------------------------------------------------ neighbouring genera's types

def test_neighbour_types_come_from_the_family_nearest_first(monkeypatch):
    q = _seq(400, 1)

    def near(k):              # k changes: lower identity
        s = list(q)
        for j in range(k):
            s[j * 9] = "A" if s[j * 9] != "A" else "C"
        return "".join(s)

    class DB:
        meta, seqs = [], []
    rows = [("NR_h1", "Hodophilus a", "Clavariaceae", 5), ("NR_h2", "Hodophilus b", "Clavariaceae", 8),
            ("NR_h3", "Hodophilus c", "Clavariaceae", 9), ("NR_h4", "Hodophilus d", "Clavariaceae", 10),
            ("NR_c1", "Clavaria e", "Clavariaceae", 20), ("NR_x1", "Hygrocybe f", "Hygrophoraceae", 2),
            ("NR_n1", "Camarophyllopsis g", "Clavariaceae", 1)]
    for acc, name, fam, k in rows:
        DB.meta.append(dict(accession=acc, name=name, genus=name.split()[0], family=fam, order="Agaricales",
                            type_material="yes", title="t"))
        DB.seqs.append(near(k))
    out = ondemand.neighbour_types([q], "Camarophyllopsis", ["Camarophyllopsis"], DB(), "Clavariaceae")
    accs = [r["seq_id"] for r in out]
    assert accs == ["genbank:NR_h1", "genbank:NR_h2", "genbank:NR_h3", "genbank:NR_c1"]   # 3 per genus, own genus out
    assert all(r["provenance"] == "type" and r["role"] if "role" in r else True for r in out)
    assert "Hygrocybe" not in {r["_genus"] for r in out}               # another family: only if the family is thin
    monkeypatch.setattr(ondemand, "NEIGHBOUR_GENERA_MIN", 3)
    out = ondemand.neighbour_types([q], "Camarophyllopsis", ["Camarophyllopsis"], DB(), "Clavariaceae")
    assert "Hygrocybe" in {r["_genus"] for r in out}


# ------------------------------------------------------------------ records among another genus's types

def _tips(rows):
    return [dict(tip_label=t, seq_id=f"genbank:{t}", name=n, provenance=p, role=r) for t, n, p, r in rows]


NB = "neighbour_not_onthefly"


def test_records_among_another_genus_types_are_taken_out():
    tree = ("((((H1:0.1,H2:0.1)99/100:0.1,(P1:0.1,P2:0.1)90/90:0.1)99/99:0.2,"
            "(((C1:0.1,C2:0.1)90/98:0.1,(C3:0.1,C4:0.1)95/97:0.1)100/100:0.1,X1:0.3)85/96:0.1)70/70:0.1,OG:0.5);")
    tips = _tips([("H1", "Hodophilus a", "type", NB), ("H2", "Hodophilus b", "type", NB),
                  ("P1", "Camarophyllopsis phaeophylla", "published", "ingroup"),
                  ("P2", "Camarophyllopsis phaeophylla", "unknown", "ingroup"),
                  ("C1", "Camarophyllopsis schulzeri", "published", "ingroup"),
                  ("C2", "Camarophyllopsis olivaceogrisea", "type", "ingroup"),
                  ("C3", "Camarophyllopsis sp.", "unknown", "ingroup"), ("C4", "Camarophyllopsis sp.", "unknown", "ingroup"),
                  ("X1", "Clavaria x", "type", NB), ("OG", "Hygrocybe y", "type", "outgroup")])
    out = ondemand.misfits(tree, tips, "Camarophyllopsis")
    assert {r["tip_label"] for r in out} == {"P1", "P2"} and out[0]["genus"] == "Hodophilus"


def test_no_record_is_taken_out_when_the_group_is_weak_or_holds_an_own_type():
    weak = "((((H1:0.1,H2:0.1)99/100:0.1,(P1:0.1,P2:0.1)90/90:0.1)70/80:0.2,(C1:0.1,C2:0.1)90/98:0.1)85/96:0.1,OG:0.5);"
    tips = _tips([("H1", "Hodophilus a", "type", NB), ("H2", "Hodophilus b", "type", NB),
                  ("P1", "Camarophyllopsis p", "unknown", "ingroup"), ("P2", "Camarophyllopsis p", "unknown", "ingroup"),
                  ("C1", "Camarophyllopsis s", "published", "ingroup"), ("C2", "Camarophyllopsis t", "unknown", "ingroup"),
                  ("OG", "Hygrocybe y", "type", "outgroup")])
    assert ondemand.misfits(weak, tips, "Camarophyllopsis") == []
    strong = weak.replace(")70/80:", ")99/99:")
    tips[2]["provenance"] = "type"                       # a type of the ingroup in the group: the group is not "other"
    assert ondemand.misfits(strong, tips, "Camarophyllopsis") == []
    tips[2]["provenance"] = "unknown"
    assert {r["tip_label"] for r in ondemand.misfits(strong, tips, "Camarophyllopsis")} == {"P1", "P2"}
    # a group holding more than half the ingroup is not "another genus"
    tips[4]["role"] = tips[5]["role"] = NB
    assert ondemand.misfits(strong, tips, "Camarophyllopsis") == []


# ------------------------------------------------------------------ the genus check in the placement

def _pq():
    pq = _script("place_queries")

    class G:
        name = "Camarophyllopsis (on-the-fly)"
        neighbour_role = NB
    pq.G = G
    return pq


TREE = ("((((H1:0.1,H2:0.1)99/100:0.1,X1:0.2)90/96:0.1,"
        "(((V1:0.1,V2:0.1)91/98:0.1,(C1:0.1,C2:0.1)90/99:0.1)100/100:0.1,X2:0.3)85/96:0.1)70/70:0.1,OG:0.5);")
TIPS = {t["tip_label"]: t for t in _tips([
    ("H1", "Hodophilus a", "type", NB), ("H2", "Hodophilus b", "type", NB), ("X1", "Clavaria x", "type", NB),
    ("X2", "Clavaria z", "type", NB), ("V1", "Camarophyllopsis sp.", "unknown", "ingroup"),
    ("V2", "Camarophyllopsis sp.", "unknown", "ingroup"),
    ("C1", "Camarophyllopsis olivaceogrisea", "type", "ingroup"),
    ("C2", "Camarophyllopsis schulzeri", "published", "ingroup"), ("OG", "Hygrocybe y", "type", "outgroup")])}


def test_genus_confirmed_by_the_first_supported_group_with_documented_records():
    pq = _pq()
    ref = pq.RefTree(TREE)
    status, text = pq.genus_check(frozenset({"V1"}), ref, TIPS, pq.G.name)
    assert status == "confirmed", text
    assert "100/100" in text and "olivaceogrisea (type sequence, C1)" in text and "Hodophilus" in text


def test_genus_not_confirmed_when_the_group_holds_another_genus():
    pq = _pq()
    tips = dict(TIPS, C1=dict(TIPS["C1"], provenance="unknown"), C2=dict(TIPS["C2"], provenance="unknown"))
    status, text = pq.genus_check(frozenset({"V1"}), pq.RefTree(TREE), tips, pq.G.name)
    assert status == "not_confirmed" and "Clavaria" in text


def test_genus_check_not_tested_without_other_genera():
    pq = _pq()
    tips = {k: (dict(v, role="ingroup") if v["role"] == NB else v) for k, v in TIPS.items()}
    assert pq.genus_check(frozenset({"V1"}), pq.RefTree(TREE), tips, pq.G.name)[0] == "not_tested"
    assert pq.genus_check(frozenset({"H1"}), pq.RefTree(TREE), TIPS, "neighbours (not X): ...")[0] == "not_genus"


def test_a_weak_types_group_inside_a_strong_one_still_counts():
    """The Mac rerun of iNat 375587948: the 3 Hodophilus types formed an 84.7/55 group (with 5 records filed as
    Camarophyllopsis), inside a 100/100 group of 19; the old rule stopped at the weak group and took out none."""
    tree = ("((((H1:0.1,P1:0.1)90/90:0.1,(H2:0.1,P2:0.1)90/99:0.1)84.7/55:0.1,(P3:0.1,P4:0.1)99/99:0.1)100/100:0.2,"
            "((C1:0.1,C2:0.1)90/98:0.1,(C3:0.1,C4:0.1,C5:0.1)95/97:0.1)100/100:0.1,(X1:0.1,X2:0.1)90/90:0.3,OG:0.5);")
    tips = _tips([("H1", "Hodophilus a", "type", NB), ("H2", "Hodophilus b", "type", NB),
                  ("P1", "Camarophyllopsis phaeophylla", "published", "ingroup"),
                  ("P2", "Camarophyllopsis phaeophylla", "published", "ingroup"),
                  ("P3", "Camarophyllopsis phaeophylla", "published", "ingroup"),
                  ("P4", "Camarophyllopsis sp.", "unknown", "ingroup"),
                  ("C1", "Camarophyllopsis schulzeri", "published", "ingroup"),
                  ("C2", "Camarophyllopsis olivaceogrisea", "type", "ingroup"),
                  ("C3", "Camarophyllopsis sp.", "unknown", "ingroup"), ("C4", "Camarophyllopsis sp.", "unknown", "ingroup"),
                  ("C5", "Camarophyllopsis sp.", "unknown", "ingroup"),
                  ("X1", "Clavaria x", "type", NB), ("X2", "Clavaria y", "type", NB), ("OG", "Hygrocybe y", "type", "outgroup")])
    out = ondemand.misfits(tree, tips, "Camarophyllopsis")
    assert {r["tip_label"] for r in out} == {"P1", "P2", "P3", "P4"} and out[0]["support"] == "100/100"
