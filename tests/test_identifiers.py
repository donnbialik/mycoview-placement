"""The identifier registry (reference-data/identifiers/) and how it decides what counts."""
import subprocess
import sys
from pathlib import Path

from mycoview_placement.identifiers import (Person, Registry, field_identifier_counts, load_registry,
                                            name_matches)

ROOT = Path(__file__).resolve().parents[1]
CLI = ROOT / "scripts" / "identifiers.py"


def test_committed_registry_is_consistent():
    reg = load_registry()
    assert reg.problems() == []
    # Donn's decisions of 2026-12-08
    assert reg.get("Plischke").level == "field_identifier"
    jakob = reg.get("Sigrid Jakob")
    assert jakob.level == "expert" and jakob.background == "published_amateur"
    assert reg.get("John Cook").level == "not_expert"
    assert reg.get("Alfredo Justo").published_in("Pluteus")


def test_matching_by_surname_and_first_initial():
    assert name_matches("Russell, Stephen D", "Russell", "Stephen D. Russell")
    assert name_matches("S.D. Russell", "Russell", "Stephen D. Russell")
    assert not name_matches("Penny Cooper", "Cooper", "J.A. Cooper")
    assert not name_matches("Russ Smith", "Russell", "Stephen D. Russell")
    reg = load_registry()
    assert reg.match("Penny Cooper") is None
    assert reg.match("Cooper, Jerry A.").person_id == "jerry-a-cooper"


def test_field_identifier_needs_a_lookalike_list(tmp_path):
    ok, why = field_identifier_counts("Pluteus cervinus", tmp_path)
    assert not ok and "no look-alike list" in why
    (tmp_path / "lookalike_groups.tsv").write_text(
        "group_id\tname\tsource\tnote\ncervinus\tPluteus cervinus\tJusto et al. 2011\t\n"
        "cervinus\tPluteus hongoi\tJusto et al. 2011\t\n")
    ok, why = field_identifier_counts("Pluteus cervinus", tmp_path)
    assert not ok and "look-alike group cervinus" in why
    ok, why = field_identifier_counts("Pluteus aurantiorugosus", tmp_path)
    assert ok


def test_check_flags_ambiguous_names():
    a = Person("a", "J.A. Cooper", "Cooper", ["J.A. Cooper"], "expert", "professional", [], "confirmed", "Donn", "2026-12-05", "x")
    b = Person("b", "Jim Cooper", "Cooper", ["Jim Cooper"], "not_expert", "amateur", [], "confirmed", "Donn", "2026-12-08", "x")
    probs = Registry([a, b], [], []).problems()
    assert any("also matches" in p for p in probs)


def _cli(tmp, *args):
    return subprocess.run([sys.executable, str(CLI), *args], capture_output=True, text=True,
                          env={"MYCOVIEW_IDENTIFIERS_DIR": str(tmp), "PATH": "/usr/bin:/bin"})


def test_cli_add_set_evidence_logs_every_change(tmp_path):
    Registry([], [], [], dir=tmp_path).save()
    r = _cli(tmp_path, "add", "Jane Q. Doe", "--level", "expert", "--background", "published_amateur",
             "--published-on", "Pluteus", "--by", "Donn Bialik", "--reason", "described two species", "--date", "2026-12-09")
    assert r.returncode == 0, r.stderr + r.stdout
    r = _cli(tmp_path, "set", "Doe", "level=field_identifier", "--by", "Donn Bialik", "--reason", "eye only",
             "--date", "2026-12-10")
    assert r.returncode == 0, r.stderr + r.stdout
    r = _cli(tmp_path, "evidence", "Doe", "--kind", "publication", "--statement", "a paper", "--source", "doi:x",
             "--genera", "Pluteus", "--by", "Claude", "--date", "2026-12-10")
    assert r.returncode == 0, r.stderr + r.stdout
    reg = load_registry(tmp_path)
    p = reg.get("Doe")
    assert p.level == "field_identifier" and p.status == "confirmed" and p.date == "2026-12-10"
    assert [c["field"] for c in reg.changes] == ["(all)", "level", "evidence"]
    assert reg.changes[1]["old"] == "expert" and reg.changes[1]["reason"] == "eye only"
    # a bad value is refused and nothing is saved
    r = _cli(tmp_path, "set", "Doe", "level=guru", "--by", "Claude")
    assert r.returncode != 0
    assert load_registry(tmp_path).get("Doe").level == "field_identifier"


def test_accents_do_not_block_a_match():
    assert name_matches("H. Ševčíková", "Sevcikova", "H. Sevcikova")
    assert load_registry().get("Ševčíková").person_id == load_registry().get("Sevcikova").person_id


def _fake_genus(root, genus, ident, name, lookalikes=None):
    """A one-record genus that no one has built, to show the registry applies to any genus."""
    import gzip
    import json
    d = root / genus.lower()
    (d / "raw").mkdir(parents=True)
    (d / "genus.json").write_text(json.dumps({"genus": genus, "provenance_rules_date": "2026-12-13"}))
    rec = dict(acc="XX000001.1", identified_by=ident, voucher="", type_material="", refs="Direct Submission |")
    (d / "raw" / "sources_2026-12-13.json.gz").write_bytes(
        gzip.compress(json.dumps(dict(genbank=[rec], inat=[], unite=[])).encode()))
    (d / "refset.tsv").write_text("seq_id\tname\tprovenance\tspecimen\tsource_url\tcurator\tnote\tsequence\n"
                                  f"genbank:XX000001.1\t{name}\tunknown\t\t\t\t\tACGT\n")
    if lookalikes is not None:
        (d / "lookalike_groups.tsv").write_text("group_id\tname\tsource\tnote\n" + "".join(
            f"g1\t{n}\ttest\t\n" for n in lookalikes))
    return d


def _run(monkeypatch, root, genus):
    import csv
    import importlib.util
    monkeypatch.setenv("MYCOVIEW_DATA_ROOT", str(root))
    spec = importlib.util.spec_from_file_location("ap", ROOT / "scripts" / "assign_provenance.py")
    ap = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ap)
    ap.main(genus.lower())
    return next(csv.DictReader(open(root / genus.lower() / "refset.tsv"), delimiter="\t"))


def test_registry_applies_to_a_new_genus(tmp_path, monkeypatch):
    # an expert counts in a genus that was never built before
    _fake_genus(tmp_path, "Inocybe", "Sigrid Jakob", "Inocybe lincoffii")
    r = _run(monkeypatch, tmp_path, "Inocybe")
    assert r["provenance"] == "expert_unvouchered" and "has published on Inocybe" in r["note"]
    # a field identifier counts there only outside that genus's look-alike groups
    _fake_genus(tmp_path, "Amanita", "John Plischke", "Amanita jacksonii", lookalikes=["Amanita muscaria"])
    assert _run(monkeypatch, tmp_path, "Amanita")["provenance"] == "expert_unvouchered"
    # someone not in the registry does not count, whatever the genus
    _fake_genus(tmp_path, "Russula", "Somebody Unknown", "Russula emetica")
    assert _run(monkeypatch, tmp_path, "Russula")["provenance"] == "unknown"


def test_genus_specialist_is_named_in_their_genus_only(tmp_path, monkeypatch):
    assert load_registry().get("Justo").specialist_for("Pluteus")
    _fake_genus(tmp_path, "Pluteus", "Alfredo Justo", "Pluteus cervinus")
    r = _run(monkeypatch, tmp_path, "Pluteus")
    # Donn, 2026-12-13: in their own genus a specialist's ID with no kept specimen counts fully
    assert "genus specialist for Pluteus" in r["note"] and r["provenance"] == "specialist_unvouchered"
    _fake_genus(tmp_path, "Volvopluteus", "Alfredo Justo", "Volvopluteus gloiocephalus")
    r = _run(monkeypatch, tmp_path, "Volvopluteus")
    assert "genus specialist" not in r["note"] and "has published on Volvopluteus" in r["note"]
    assert r["provenance"] == "expert_unvouchered"


def test_specialist_unvouchered_counts_fully_and_ranks_with_vouchered():
    from mycoview_placement.provenance import RANK, SUPPORT_WEIGHT, Provenance as P
    from mycoview_placement.result import contract_provenance
    assert SUPPORT_WEIGHT[P.SPECIALIST_UNVOUCHERED] == SUPPORT_WEIGHT[P.EXPERT_VOUCHERED] == 1.0
    assert RANK.index(P.EXPERT_VOUCHERED) < RANK.index(P.SPECIALIST_UNVOUCHERED) < RANK.index(P.EXPERT_UNVOUCHERED)
    assert contract_provenance("specialist_unvouchered") == "expert_unvouchered"


def test_specialist_must_be_an_expert_with_evidence():
    p = Person("x", "A. Person", "Person", ["A. Person"], "field_identifier", "amateur", [], "confirmed",
               "Donn", "2026-12-13", "x", specialist_in=["Pluteus"])
    probs = Registry([p], [], []).problems()
    assert any("must be expert" in x for x in probs) and any("no evidence row names Pluteus" in x for x in probs)
