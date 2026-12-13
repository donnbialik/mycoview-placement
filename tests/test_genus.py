"""Per-genus settings and the helpers that make the pipeline work for any genus."""
import importlib.util
from pathlib import Path

import pytest

from mycoview_placement.genus import iqtree_to_raxml, list_genera, load_genus, tip_label

ROOT = Path(__file__).resolve().parents[1]


def _script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_clitocybula_settings_match_the_pilot():
    g = load_genus("clitocybula")
    assert g.name == "Clitocybula"
    assert g.outgroup == ["genbank:EU623761.1"] and g.outgroup_labels == ["EU623761.1"]
    assert g.neighbour_role == "neighbour_not_clitocybula"
    assert g.tip_tag == "NOT_CLITOCYBULA_"
    assert g.raw_path().name == "sources_2026-12-06.json.gz"


def test_every_genus_folder_loads():
    assert "clitocybula" in list_genera() and "megacollybia" in list_genera()
    for slug in list_genera():
        g = load_genus(slug)
        assert g.outgroup, f"{slug} has no outgroup"


def test_tip_label():
    assert tip_label("genbank:EU623761.1") == "EU623761.1"
    assert tip_label("inat:242926412/its-2") == "inat_242926412_its-2"


@pytest.mark.parametrize("iq,rax", [
    ("TPM2u+F+I+R3", "TPM2uf+IO+R3"),   # the Clitocybula tree's model; matches the pilot's hand conversion
    ("GTR+F+G4", "GTR+G4"),
    ("HKY+F+I+G4", "HKY+IO+G4"),
    ("TIM2e+R2", "TIM2+R2"),
    ("TVM+F+I+R3", "TVM+IO+R3"),
])
def test_iqtree_to_raxml(iq, rax):
    assert iqtree_to_raxml(iq) == rax


def test_unknown_model_is_refused_not_guessed():
    with pytest.raises(ValueError):
        iqtree_to_raxml("WAG+G4")


def test_refseq_voucher_matching():
    b = _script("build_refset")
    assert b.same_voucher("AH:52866", "AH52866")
    assert b.same_voucher("TENN:059430", "TFB11485/TENN59430")
    assert not b.same_voucher("AH:52866", "AH52868")
    assert not b.same_voucher("TENN:059430", "TENN59431")


def test_expert_confirmation_is_by_surname():
    from mycoview_placement.identifiers import Person, Registry
    p = _script("assign_provenance")
    reg = Registry([Person("stephen-d-russell", "Stephen D. Russell", "Russell", ["Stephen D. Russell"], "expert",
                           status="confirmed", decided_by="Donn Bialik", date="2026-12-05")], [], [])
    assert p.is_confirmed("Russell, Stephen D", reg)
    assert p.is_confirmed("Stephen D. Russell", reg)
    assert not p.is_confirmed("Russ Smith", reg)


def test_pair_for():
    from mycoview_placement.genus import Genus
    from pathlib import Path
    g = Genus(name="Megacollybia", slug="megacollybia", dir=Path("."),
              inseparable_pairs=[{"names": ["Megacollybia rodmanii", "Megacollybia subfurfuracea"],
                                  "decided_by": "test"}])
    assert g.pair_for({"Megacollybia rodmanii", "Megacollybia subfurfuracea"})["decided_by"] == "test"
    assert g.pair_for({"Megacollybia rodmanii"}) is None            # one name is not a pair
    assert g.pair_for({"Megacollybia rodmanii", "Megacollybia platyphylla"}) is None
