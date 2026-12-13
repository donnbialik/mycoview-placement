"""What a reference sequence's name rests on.

Only names backed by independent evidence count as support or anchor a cluster.
Sequence-derived names and names written by automated tools are shown, with their
source, but never counted. This is what keeps names from supporting themselves.
"""
from __future__ import annotations

from enum import Enum


class Provenance(str, Enum):
    TYPE = "type"                          # holotype, isotype, epitype, ex-type ...
    EXPERT_VOUCHERED = "expert_vouchered"  # specialist's determination on a kept specimen
    PUBLISHED = "published"                # identified in a peer-reviewed study
    # a genus specialist's identification in their own genus with no kept specimen: full weight
    # (Donn Bialik, 2026-12-13), ranked with vouchered expert identifications
    SPECIALIST_UNVOUCHERED = "specialist_unvouchered"
    EXPERT_UNVOUCHERED = "expert_unvouchered"
    SEQUENCE_DERIVED = "sequence_derived"  # named because it matched another record
    PIPELINE_OVERRIDE = "pipeline_override"  # written by an automated tool, ours or anyone's
    UNKNOWN = "unknown"


# Weight each provenance carries as support. Zero means: shown, never counted.
SUPPORT_WEIGHT: dict[Provenance, float] = {
    Provenance.TYPE: 1.0,
    Provenance.EXPERT_VOUCHERED: 1.0,
    Provenance.PUBLISHED: 1.0,
    Provenance.SPECIALIST_UNVOUCHERED: 1.0,
    Provenance.EXPERT_UNVOUCHERED: 0.5,
    Provenance.SEQUENCE_DERIVED: 0.0,
    Provenance.PIPELINE_OVERRIDE: 0.0,
    Provenance.UNKNOWN: 0.0,
}


def counts_as_support(p: Provenance) -> bool:
    return SUPPORT_WEIGHT[p] > 0


EXPLANATION: dict[Provenance, str] = {
    Provenance.TYPE: "DNA from the specimen the name is anchored to. The strongest evidence a name can have.",
    Provenance.EXPERT_VOUCHERED: "A specialist identified a kept specimen, so anyone can re-examine it.",
    Provenance.PUBLISHED: "Identified in a peer-reviewed study.",
    Provenance.SPECIALIST_UNVOUCHERED: ("Identified by the recognised specialist in this genus. No specimen was kept, "
                                        "but their identification counts as fully as one on a kept specimen."),
    Provenance.EXPERT_UNVOUCHERED: "A specialist's identification, but no specimen was kept to check it against.",
    Provenance.SEQUENCE_DERIVED: "Named only because its DNA matched another record. Counting it would let a name support itself.",
    Provenance.PIPELINE_OVERRIDE: "Named by an automated tool. Shown for context, never counted as support.",
    Provenance.UNKNOWN: "We don't know what this name rests on yet. Not counted until a curator sets it.",
}


# Strongest first: which provenance a shared tip takes when its identical copies differ.
RANK = [Provenance.TYPE, Provenance.PUBLISHED, Provenance.EXPERT_VOUCHERED, Provenance.SPECIALIST_UNVOUCHERED,
        Provenance.EXPERT_UNVOUCHERED,
        Provenance.SEQUENCE_DERIVED, Provenance.PIPELINE_OVERRIDE, Provenance.UNKNOWN]


def apply_shared_tips(tips: list[dict], copies: list[dict], prov_now: dict[str, str]) -> None:
    """A tip that stands for identical copies (same name, identical ITS; tree/identical_copies.tsv)
    rests on the strongest evidence among itself and its copies, as it stands now in refset.tsv.

    The tree picks the best-documented copy as the tip when it is built, but a curator decision
    made later (an identifier confirmed as expert, a corrected citation) can make another copy the
    better documented one. Without this the shared tip would keep the weaker evidence until the
    tree is rebuilt. Sets t["provenance"] and, when a copy supplied it, t["provenance_from"]."""
    by_tip: dict[str, list[dict]] = {}
    for c in copies:
        by_tip.setdefault(c["copy_of_tip"], []).append(c)
    for t in tips:
        best, src = t["provenance"], ""
        for c in by_tip.get(t["tip_label"], []):
            p = prov_now.get(c["seq_id"], c["provenance"])
            if RANK.index(Provenance(p)) < RANK.index(Provenance(best)):
                best, src = p, c["seq_id"]
        if src:
            t["provenance"], t["provenance_from"] = best, src
