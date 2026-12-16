"""Does a sequence belong to a curated genus at all? (rules 0.13.0)

Placement always puts a sequence somewhere: EPA-ng finds the best branch on whatever tree it is given, and mPTP
and ASAP then group it with whatever is nearest. So before a curated tree's species verdict means anything, the
tool has to ask whether the sequence is in that genus. Until rules 0.13.0 the only gate was the genus check's
85% floor, and on 15 Dec 2026 a Russula sequence (Russula sp. 'PA13') passed it at 86.5% because the Megacollybia
tree held a Russula record filed as "Megacollybia platyphylla" (MZ159693.1, identical to the Russula recondita
holotype NR_147635.1). The result was "Cannot tell yet" on the Megacollybia tree.

What each curated genus now carries, in reference-data/<genus>/tree/membership.json (scripts/build_membership.py):

  family      the family NCBI's curated fungal ITS set (orientation, orient.py) names for the genus's own references
              (rank "family", taxon), when it names one for at least half of them and 80% of those agree; else
              the order by the same rule (Panaeolus: the set names a family for almost none of its references).
              A sequence the same set places in another family (order) is not this genus.
  misfiled    references whose own orientation names another family (order): records filed under the wrong name. They
              are left out of the genus check, so a sequence of that other family can't reach this tree through
              them, and listed for a curator to decide (taking them out of the tree needs a tree rebuild).
  range       how far a known species of the genus sits from its nearest other species: for each of the genus's
              own references (distinct sequences, misfiled ones left out), the adjusted identity to its closest
              reference filed under another name; the lowest of these is the floor. A sequence further than that
              from every reference of the genus is further away than the most isolated known species.

check() applies three rules; any one says "not this genus":
  1. NCBI's curated set names a family (order) for the sequence, and it is not the genus's.
  2. NCBI's curated set names another genus, and that match is closer than any reference of this genus.
  3. The sequence is below the floor to every reference of the genus, and NCBI's curated set names neither
     this genus nor its family (order) (so an undescribed species of the genus, which the set would still put in the
     family, keeps its place on the tree, where the neighbouring genera can judge it).

Why per genus and not one cutoff: published ITS genus cutoffs vary too much between groups. Vu et al. 2019
(Stud. Mycol. 92: 135-154, doi:10.1016/j.simyco.2018.05.001) found 94.3% the best single genus cutoff over ~9,000
filamentous fungal barcodes, with an F-measure of only 0.64; Vu, Nilsson & Verkley 2022 (Mol. Ecol. Resour. 22:
2793-2809, doi:10.1111/1755-0998.13651, dnabarcoder) found local genus cutoffs from 83% to 99% (median 93.5%) and
argue that one static cutoff (such as the 90% often used) over- or underestimates genera. Clitocybula's own
species sit as far as 86.8% from their nearest other species; Megacollybia's no further than 95.2%. So the range
rule uses each genus's own references, in the spirit of Vu et al. 2022's local cutoffs, and the 94.3% figure
stays where it is used (orient.py: naming a genus from NCBI's curated set).

Rules 0.14.0 (NCBI curated-set review, approved by Donn 15 Dec 2026; reference-data/orientation/genus_rules.tsv):
renamed genera count as one genus (Cortinarius with Calonarius, Phlegmacium, Thaxterogaster, Aureonarius;
Psathyrella with Candolleomyces; Mycena with Prunulus; Laccaria with Hydnangium; Psilocybe with Deconica;
Leucoagaricus with Leucocoprinus; Entoloma with Nolanea), two family corrections (Panaeolus: Galeropsidaceae;
Hydropus: Porotheleaceae), and a genus NCBI's set doesn't name never counts against a genus (rule 2 needs a
named genus; rule 3 rests on the genus's own references, not on NCBI's silence).

Adjusted identity is the same everywhere in the tool (identity.py: MycoBLAST/adjusted-identity rules).
"""
from __future__ import annotations

import csv
import json
from functools import lru_cache
from pathlib import Path

from .genus import DATA_ROOT, load_genus

FILE = ("tree", "membership.json")
RULES_FILE = DATA_ROOT / "orientation" / "genus_rules.tsv"


@lru_cache(maxsize=1)
def _rules() -> tuple[dict, dict]:
    """(genus -> the genus it is treated as, genus -> its family) from reference-data/orientation/genus_rules.tsv,
    rules Donn approved after the NCBI curated-set review (15 Dec 2026): renamed genera count as one genus
    (Calonarius etc. as Cortinarius, Candolleomyces as Psathyrella, ...), and two family corrections
    (Panaeolus: Galeropsidaceae, which NCBI's set leaves blank; Hydropus: Porotheleaceae, not Mycenaceae)."""
    same, fam = {}, {}
    if RULES_FILE.exists():
        for r in csv.DictReader(open(RULES_FILE, newline=""), delimiter="\t"):
            (same if r["kind"] == "same_genus" else fam)[r["genus"]] = r["value"]
    return same, fam


def same_genus(a: str, b: str) -> bool:
    """True if a and b are one genus for this check (a renamed genus and the genus it was split from)."""
    same = _rules()[0]
    return bool(a) and bool(b) and same.get(a, a) == same.get(b, b)


def family_of(orientation: dict | None) -> str:
    """The family NCBI's curated set gives, corrected where its genus has a family correction (rules 0.14.0).
    No family named (and no correction for the named genus) is "don't know": ''."""
    fam = _rules()[1]
    g = _named(orientation or {}, "genus")
    return fam.get(g) or _named(orientation or {}, "family")


def load(slug: str) -> dict:
    """membership.json of a curated genus, or {} if it has none (then only the genus check's floor applies)."""
    try:
        p = load_genus(slug).path(*FILE)
    except Exception:
        return {}
    return json.loads(p.read_text()) if p.exists() else {}


def misfiled_tips(slug: str) -> set:
    return {m["tip"] for m in load(slug).get("misfiled", [])}


def _named(o: dict, rank: str) -> str:
    return (((o or {}).get("ranks") or {}).get(rank) or {}).get("name", "") or ""


def check(slug: str, best_identity: float, best_name: str, orientation: dict | None) -> dict:
    """Is the sequence in this curated genus?

    best_identity / best_name: the sequence's closest reference of the genus's own (genus check, misfiled
    records left out). Returns dict(belongs: bool, tested: [rule texts], reasons: [why not], text)."""
    G = load_genus(slug)
    m = load(slug)
    o = orientation or {}
    reasons, tested = [], []
    rank, taxon = m.get("rank", ""), m.get("taxon", "")
    ogen = _named(o, "genus")
    oname = family_of(o) if rank == "family" else (_named(o, rank) if rank else "")
    obest = o.get("best_identity", 0.0) or 0.0
    if taxon:
        tested.append(f"{rank} ({G.name} is in the {rank} {taxon})")
        if oname and oname != taxon:
            reasons.append(f"NCBI's curated fungal ITS set places it in the {rank} {oname} (best match {obest:.1%}), "
                           f"and {G.name} is in the {rank} {taxon}")
    tested.append("genus named by NCBI's curated set")
    # a genus NCBI's set doesn't name is "don't know" and never counts against (rules 0.14.0); a renamed genus
    # counts as the genus it was split from
    if ogen and not same_genus(ogen, G.name) and obest > best_identity:
        reasons.append(f"NCBI's curated set names the genus {ogen} ({obest:.1%}), closer than any {G.name} "
                       f"reference ({best_identity:.1%})")
    floor = m.get("range_floor")
    if floor:
        tested.append(f"known range (the most isolated {G.name} reference is {floor:.1%} to its nearest other species)")
        if best_identity < floor and not same_genus(ogen, G.name) and not (taxon and oname == taxon):
            reasons.append(f"its closest {G.name} reference ({best_name or '?'}) is only {best_identity:.1%}, further "
                           f"than the most isolated known {G.name} is from its nearest other species ({floor:.1%})")
    belongs = not reasons
    if belongs:
        text = (f"Nothing says it is outside {G.name}: tested {', '.join(tested)}. Its closest {G.name} reference "
                f"is {best_identity:.1%}" + (f" ({best_name})" if best_name else "") + ".")
    else:
        text = f"Not {G.name}: " + "; ".join(reasons) + "."
    return dict(belongs=belongs, tested=tested, reasons=reasons, text=text, genus=G.name,
                floor=floor, rank=rank, taxon=taxon, misfiled=len(m.get("misfiled", [])))
