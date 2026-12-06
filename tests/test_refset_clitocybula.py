"""The Clitocybula refset parses, is unique, and every provenance carries its reason."""
import csv
from pathlib import Path

from mycoview_placement.provenance import Provenance
from mycoview_placement.refset import independent_support, read_refset

D = Path(__file__).resolve().parents[1] / "reference-data/clitocybula"


def test_refset_parses_with_reasoned_provenance():
    refs = read_refset(D / "refset.tsv")
    assert len(refs) == 326
    assert len({r.seq_id for r in refs}) == len(refs)
    assert all(set(r.sequence) <= set("ACGTRYSWKMBDHVN") for r in refs)
    assert all(r.note.startswith("provenance: ") and r.curator for r in refs)
    log = list(csv.DictReader(open(D / "provenance_log.tsv"), delimiter="\t"))
    assert {x["seq_id"]: x["new"] for x in log} == {r.seq_id: r.provenance.value for r in refs}


def test_provisional_and_unite_names_never_count():
    refs = read_refset(D / "refset.tsv")
    for r in refs:
        if "'" in r.name or r.seq_id.startswith("unite:"):
            assert r.provenance is Provenance.SEQUENCE_DERIVED, r.seq_id
    assert independent_support(refs, "Clitocybula sp. 'lacerata-IN01'") == 0


def test_type_material_flagged():
    refs = {r.seq_id: r for r in read_refset(D / "refset.tsv")}
    for acc in ("MH414561.1", "PQ680197.1", "OR238882.1", "OP004321.1", "MK713541.1"):
        assert "TYPE MATERIAL" in refs[f"genbank:{acc}"].note
        assert refs[f"genbank:{acc}"].provenance is Provenance.TYPE
    assert not any(k.startswith("genbank:NR_") for k in refs)


def test_outgroup_candidates_parse():
    og = read_refset(D / "outgroup_candidates.tsv")
    assert [r.seq_id for r in og] == ["genbank:EU623761.1", "genbank:EU623712.1", "genbank:OP643427.1"]
