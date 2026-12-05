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
    EXPERT_UNVOUCHERED = "expert_unvouchered"
    SEQUENCE_DERIVED = "sequence_derived"  # named because it matched another record
    PIPELINE_OVERRIDE = "pipeline_override"  # written by an automated tool, ours or anyone's
    UNKNOWN = "unknown"


# Weight each provenance carries as support. Zero means: shown, never counted.
SUPPORT_WEIGHT: dict[Provenance, float] = {
    Provenance.TYPE: 1.0,
    Provenance.EXPERT_VOUCHERED: 1.0,
    Provenance.PUBLISHED: 1.0,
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
    Provenance.EXPERT_UNVOUCHERED: "A specialist's identification, but no specimen was kept to check it against.",
    Provenance.SEQUENCE_DERIVED: "Named only because its DNA matched another record. Counting it would let a name support itself.",
    Provenance.PIPELINE_OVERRIDE: "Named by an automated tool. Shown for context, never counted as support.",
    Provenance.UNKNOWN: "We don't know what this name rests on yet. Not counted until a curator sets it.",
}
