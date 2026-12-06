"""The Clitocybula refset parses, is unique, and is uncurated (provenance unknown)."""
from pathlib import Path

from mycoview_placement.provenance import Provenance
from mycoview_placement.refset import independent_support, read_refset

D = Path(__file__).resolve().parents[1] / "reference-data/clitocybula"


def test_refset_parses_and_is_uncurated():
    refs = read_refset(D / "refset.tsv")
    assert len(refs) == 326
    assert len({r.seq_id for r in refs}) == len(refs)
    assert all(r.provenance is Provenance.UNKNOWN and r.curator == "" for r in refs)
    assert all(set(r.sequence) <= set("ACGTRYSWKMBDHVN") for r in refs)
    # Uncurated names never count as support.
    assert independent_support(refs, "Clitocybula lacerata") == 0


def test_type_material_flagged():
    refs = {r.seq_id: r for r in read_refset(D / "refset.tsv")}
    for acc in ("MH414561.1", "PQ680197.1", "OR238882.1", "OP004321.1", "MK713541.1"):
        assert refs[f"genbank:{acc}"].note.startswith("TYPE MATERIAL")
    assert not any(k.startswith("genbank:NR_") for k in refs)


def test_outgroup_candidates_parse():
    og = read_refset(D / "outgroup_candidates.tsv")
    assert [r.seq_id for r in og] == ["genbank:EU623761.1", "genbank:EU623712.1", "genbank:OP643427.1"]
