"""Rules 0.15.0: on-the-fly sets name an iNat reference by its Species Name Override."""
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("build_refset", ROOT / "scripts" / "build_refset.py")
br = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(br)


def _obs(override=None, taxon="Lactarius griseus"):
    f = {"Species Name Override": override} if override is not None else {}
    return dict(taxon=taxon, fields=f)


def test_override_names_the_reference_on_the_fly():
    name, note = br.inat_label(_obs("Lactarius cinereus"), True)
    assert name == "Lactarius cinereus" and "community taxon Lactarius griseus" in note


def test_curated_sets_keep_the_community_taxon():
    assert br.inat_label(_obs("Lactarius cinereus"), False) == ("Lactarius griseus", "")


def test_no_or_unusable_override_keeps_the_taxon():
    assert br.inat_label(_obs(), True) == ("Lactarius griseus", "")
    assert br.inat_label(_obs("Lactarius"), True) == ("Lactarius griseus", "")      # a genus alone says nothing new
    assert br.inat_label(_obs("Lactarius griseus"), True) == ("Lactarius griseus", "")
