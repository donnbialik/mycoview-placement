"""Reference-set format: one TSV per genus, versioned with its tree.

Columns (header row required):

    seq_id      unique id, e.g. inat:329926759 or genbank:JX310409.1
    name        the name as recorded (published or provisional)
    provenance  one of mycoview_placement.provenance.Provenance values
    specimen    collection or voucher id, used to judge independence ('' if none)
    source_url  where the record lives
    curator     who set the provenance
    note        free text
    sequence    the ITS sequence (5'->3')
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

from .provenance import Provenance

COLUMNS = ["seq_id", "name", "provenance", "specimen", "source_url", "curator", "note", "sequence"]


@dataclass
class Reference:
    seq_id: str
    name: str
    provenance: Provenance
    specimen: str
    source_url: str
    curator: str
    note: str
    sequence: str


def read_refset(path: str | Path) -> list[Reference]:
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    missing = set(COLUMNS) - set(rows[0].keys() if rows else COLUMNS)
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)}")
    return [
        Reference(**{**{c: r[c] for c in COLUMNS},
                     "provenance": Provenance(r["provenance"]),
                     "sequence": r["sequence"].strip().upper()})
        for r in rows
    ]


def write_refset(path: str | Path, refs: list[Reference]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(COLUMNS)
        for r in refs:
            w.writerow([r.seq_id, r.name, r.provenance.value, r.specimen,
                        r.source_url, r.curator, r.note, r.sequence])


def independent_support(refs: list[Reference], name: str) -> int:
    """Count distinct specimens carrying `name` whose provenance counts as support."""
    from .provenance import counts_as_support
    specimens = {r.specimen or r.seq_id for r in refs
                 if r.name == name and counts_as_support(r.provenance)}
    return len(specimens)
