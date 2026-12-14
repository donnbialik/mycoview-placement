"""Type sequences GenBank does not mark as types (rules 0.11.0).

GenBank flags a sequence as type material only when the submitter says so. Many holotype sequences were
deposited before their species was named, under a placeholder ("Camarophyllopsis sp. MZ-2019a"), and were
never updated, so neither GenBank's /type_material nor NCBI's curated RefSeq ITS set knows them. The holotype
of Camarophyllopsis olivaceogrisea (MK894564) is one: the check of iNat 375587948 called it "another
provisional" record when it was a holotype one branch away.

reference-data/hidden_types.tsv lists such records, each checked against the paper that names the species
(the protologue). A listed record counts as type material (assign_provenance.py, rule 0) and is shown and
counted under the name the paper gives it (corrected_names). Records that may be such types but are not yet
checked are only flagged (assign_provenance.py writes possible_hidden_types.tsv): a person, or Claude reading
the paper, adds them here.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / "reference-data" / "hidden_types.tsv"
# Kinds that carry the name (counted as type material). A paratype or other specimen the paper examined is not
# name-bearing: it keeps the provenance its record earns (usually "published") and only takes the paper's name.
NAME_BEARING = {"holotype", "isotype", "lectotype", "isolectotype", "neotype", "isoneotype", "epitype", "isoepitype",
                "syntype", "ex-type", "ex-holotype", "ex-epitype", "ex-neotype"}
COLUMNS = ["accession", "name_as_filed", "name", "type_kind", "voucher", "source", "doi", "found_by", "date", "checked"]

# A paper whose title says it describes species (or genera). Its records filed under a placeholder may be types.
NEW_TAXA = re.compile(r"(?i)\b(?:new|novel)\b(?:\W+\w+){0,6}?\W+(?:species|taxa|taxon|genus|genera)\b"
                      r"|\b(?:sp|spp|gen|comb)\.\s*nov\b|\bnov\.\s*(?:sp|gen)\b")


def _acc(x: str) -> str:
    """Accession without source prefix or version: genbank:MK894564.1 -> MK894564."""
    return x.split(":", 1)[-1].split(".", 1)[0].split("/", 1)[0]


def load(path: Path | None = None) -> dict[str, dict]:
    """accession (no version) -> row of hidden_types.tsv."""
    p = Path(path) if path else TABLE
    if not p.exists():
        return {}
    with open(p, newline="") as fh:
        return {_acc(r["accession"]): r for r in csv.DictReader(fh, delimiter="\t") if r.get("accession")}


def lookup(seq_id: str, table: dict | None = None) -> dict | None:
    """The hidden_types.tsv row for a GenBank record (genbank:<acc>), else None."""
    if not seq_id.startswith("genbank:"):
        return None
    return (load() if table is None else table).get(_acc(seq_id))


def is_type(row: dict) -> bool:
    return row.get("type_kind", "").strip().lower() in NAME_BEARING


def reason(row: dict) -> str:
    """Provenance reason for a listed record."""
    return (f"{row['type_kind']} of {row['name']} ({row['voucher']}) per {row['source'].split(' (')[0]}"
            + (f", doi:{row['doi']}" if row.get("doi") else "")
            + "; GenBank does not mark it as type material (reference-data/hidden_types.tsv)")


def corrected_names(data_dir: Path | None = None, seq_ids=()) -> dict[str, str]:
    """seq_id -> name to show and count: the curator's name_corrections.tsv for this genus, plus the names
    protologues give to listed hidden types (a curator's correction wins)."""
    out = {}
    table = load()
    for s in seq_ids:
        h = lookup(s, table)
        if h and h["name"]:
            out[s] = h["name"]
    p = Path(data_dir) / "name_corrections.tsv" if data_dir else None
    if p and p.exists():
        with open(p, newline="") as fh:
            out.update({r["seq_id"]: r["corrected_name"] for r in csv.DictReader(fh, delimiter="\t")})
    return out


def maybe_type(name: str, citations: list[str]) -> str:
    """The citation that makes a record filed under a placeholder name a possible unmarked type, else ''.
    citations: 'title, journal' strings (assign_provenance.journal_refs)."""
    w = name.split()
    placeholder = len(w) >= 2 and (w[1] in ("sp.", "sp", "aff.", "cf.") or "'" in name)
    if not placeholder:
        return ""
    return next((c for c in citations if NEW_TAXA.search(c)), "")
