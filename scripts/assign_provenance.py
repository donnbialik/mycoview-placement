"""Assign provenance to a genus's refset from the evidence in each source record.

Asked for by Donn Bialik on 2026-12-05. Every row gets a provenance and its reason. The reason
goes in the note (prefixed "provenance:") and in provenance_log.tsv, so a curator
can check or overturn any row. The rules apply in order, and the first that fits wins:

  0. type              reference-data/hidden_types.tsv lists the record as a name-bearing type that GenBank
                       does not mark (a holotype filed as "Genus sp. XX-2019a"), checked against the
                       paper that names the species (rules 0.11.0). A listed specimen that is not a
                       type (a paratype, a specimen examined) only takes the paper's name.
  1. type              GenBank /type_material names this specimen as a type.
  2. sequence_derived  The name is provisional (a quoted or coded epithet such as
                       'lacerata-IN01' or QUE01). Provisional names are defined by
                       DNA, so the name comes from the sequence.
  3. sequence_derived  An iNat "Species Name Override" field supplies the name: it
                       was rewritten after sequencing.
  4. published         GenBank cites a journal article for the record. A record that
                       cites only "Unpublished" or a direct submission does not qualify,
                       nor does a report on a sequencing program (title names a "DNA
                       Lab"): those report sequences, they do not identify specimens.
  5. expert_vouchered  GenBank names the identifier and gives a herbarium voucher
                       (an institutional code such as TENN, PDD or AMB).
  6. expert_unvouchered GenBank names the identifier but gives no herbarium voucher
                       (only an iNat or Mushroom Observer number, or nothing).
     specialist_unvouchered  as 6, when the identifier is the genus specialist for this
                       genus (reference-data/identifiers, specialist_in): counts fully (Donn, 2026-12-13).
  7. sequence_derived  UNITE-only sequence: the name shown is UNITE's, taken from
                       its species hypothesis.
  8. unknown           Nothing in the record says what the name rests on. This covers
                       iNat community IDs, which are made from photos, and direct
                       submissions with no identifier.

"Expert" in rules 5 and 6 means "a person named as identifier on the record" whom the
identifier registry (reference-data/identifiers/, shared by every genus; updated with
scripts/identifiers.py) lets count. The records cannot say whether that person is a
specialist, so: an "expert" counts everywhere; a "field identifier" counts only for species
outside the genus's look-alike groups (reference-data/<genus>/lookalike_groups.tsv); a
"not_expert", or anyone not in the registry, gets "unknown" (Donn, 2026-12-08: "I would not
automatically assume they are experts"). The note says which rule it would get otherwise.

Run after build_refset.py: python scripts/assign_provenance.py --genus clitocybula
"""
from __future__ import annotations

import argparse
import csv
import sys
import gzip
import json
import re
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mycoview_placement import hidden_types  # noqa: E402
from mycoview_placement.genus import load_genus  # noqa: E402
from mycoview_placement.identifiers import (SPECIALIST_LABEL, Registry, field_identifier_counts,  # noqa: E402
                                            load_registry)

PROVISIONAL = re.compile(r"'[^']+'?|\bsp\. [A-Z]{2,4}\d{2}\b")
HERBARIUM = re.compile(r"^(?:[A-Z]{2,}(?:[-: ]?F)?[-: ]?\d|[A-Z]+:|PRM|PDD)")
NOT_HERBARIUM = re.compile(r"iNat|Mushroom Observer|MO ?#|^\(\d+\)$", re.I)


def journal_refs(g) -> list[str]:
    out = []
    for blk in g["refs"].split(" || "):
        p = [x.strip() for x in blk.split(" | ")]
        if p and p[0] and p[0] != "Direct Submission" and len(p) > 1 and p[1] and p[1] != "Unpublished" \
                and "DNA Lab" not in p[0]:
            out.append(f"{p[0]}, {p[1]}")
    return out


def is_confirmed(identifier: str, registry: Registry) -> str:
    """'experts confirmed by <who> (<date>)' when the identifier is an expert in the registry, else ''.
    Matching (surname + first initial) is in mycoview_placement.identifiers.name_matches."""
    p = registry.match(identifier)
    return f"experts confirmed by {p.decision}" if p and p.level == "expert" else ""


def main(genus: str = "clitocybula", date: str = "") -> Counter:
    G = load_genus(genus)
    D, RAW = G.dir, G.raw_path()
    DATE = date or G.provenance_rules_date or datetime.now(timezone.utc).strftime("%Y-%m-%d")
    CURATOR = f"Claude, rule-based ({DATE}); not yet checked by a person"
    registry = load_registry()  # reference-data/identifiers/: who each identifier is, how far trusted
    last_logged = {}
    if (D / "provenance_log.tsv").exists():
        for lr in csv.DictReader(open(D / "provenance_log.tsv"), delimiter="\t"):
            last_logged[lr["seq_id"]] = lr["new"]
    d = json.loads(gzip.decompress(RAW.read_bytes()))
    gb = {g["acc"]: g for g in d["genbank"]}
    inat = {o["id"]: o for o in d["inat"]}
    path = D / "refset.tsv"
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    log = []
    hidden = hidden_types.load()
    possible = []          # records filed under a placeholder whose paper describes new species: maybe types
    # curator decisions about evidence (provenance_corrections.tsv) come before every rule
    fixed = {c["seq_id"]: c for c in csv.DictReader(open(D / "provenance_corrections.tsv"), delimiter="\t")} \
        if (D / "provenance_corrections.tsv").exists() else {}
    for r in rows:
        src, _, key = r["seq_id"].partition(":")
        g = gb.get(key) if src == "genbank" else None
        oids = []
        if src == "inat":
            oids = [int(key.split("/")[0])]
        oids += [int(x) for x in re.findall(r"inaturalist\.org/observations/(\d+) \(", r["note"])]
        obs = [inat[i] for i in oids if i in inat]
        override = next((o["fields"]["Species Name Override"] for o in obs
                         if isinstance(o["fields"].get("Species Name Override"), str)), "")

        ht = hidden_types.lookup(r["seq_id"], hidden)
        if r["seq_id"] in fixed:
            c = fixed[r["seq_id"]]
            prov, why = c["provenance"], f"curator decision, {c['decided_by']} {c['date']}: {c['reason']}"
        elif ht and hidden_types.is_type(ht):
            prov, why = "type", hidden_types.reason(ht)
        elif g and g["type_material"]:
            prov, why = "type", f"GenBank /type_material: {g['type_material']}"
        elif r["note"].find("TYPE MATERIAL: ") >= 0 and "from RefSeq copy" in r["note"]:
            tm = re.search(r"TYPE MATERIAL: ([^;(]*\(from RefSeq copy [^)]*\))", r["note"])
            prov, why = "type", f"GenBank /type_material on the RefSeq copy: {tm.group(1) if tm else 'see note'}"
        elif PROVISIONAL.search(r["name"]):
            prov, why = "sequence_derived", "provisional name; provisional names are defined by DNA"
        elif override:
            prov, why = "sequence_derived", f"iNat Species Name Override ({override}): name rewritten after sequencing"
        elif g and journal_refs(g):
            prov, why = "published", "GenBank cites: " + "; ".join(journal_refs(g))[:300]
            if ht:
                why += (f"; the paper names it {ht['name']} ({ht['type_kind']}, not a name-bearing type; "
                        "reference-data/hidden_types.tsv)")
            elif cite := hidden_types.maybe_type(r["name"], journal_refs(g)):
                why += (f"; possibly an unmarked type: filed only as {r['name']}, yet the paper it cites describes "
                        "new taxa. Check the paper and list it in reference-data/hidden_types.tsv if so")
                possible.append(dict(seq_id=r["seq_id"], name_as_filed=r["name"], voucher=g.get("voucher", ""),
                                     citation=cite[:300]))
        elif g and g["identified_by"] and g["voucher"] and HERBARIUM.search(g["voucher"]) \
                and not NOT_HERBARIUM.search(g["voucher"]):
            prov, why = "expert_vouchered", f"identified by {g['identified_by']}; voucher {g['voucher']}"
        elif g and g["identified_by"]:
            prov, why = "expert_unvouchered", (f"identified by {g['identified_by']}; no herbarium voucher in record"
                                               + (f" ({g['voucher']})" if g["voucher"] else ""))
        elif src == "unite":
            prov, why = "sequence_derived", "UNITE-only sequence; name taken from its species hypothesis"
        elif src == "inat" or obs:
            q = obs[0]["quality"] if obs else "?"
            prov, why = "unknown", f"iNat community ID ({q}), made from photos; no named identifier or publication"
        else:
            prov, why = "unknown", "no identifier, herbarium voucher or publication in the record"

        # Donn Bialik (2026-12-08): "I would not automatically assume they are experts." A named
        # identifier counts only as the identifier registry (reference-data/identifiers/people.tsv)
        # allows: experts everywhere, field identifiers only outside look-alike groups, nobody else.
        unconfirmed, person = "", None
        if prov.startswith("expert_") and r["seq_id"] not in fixed:
            person = registry.match(g["identified_by"])
            ident = g["identified_by"]
            if person is None:
                unconfirmed = ident
                prov, why = "unknown", (f"identifier {ident} not yet confirmed as an expert "
                                        f"(would be {prov} once confirmed)")
            elif person.level == "not_expert":
                unconfirmed = ident
                prov, why = "unknown", (f"identifier {ident} judged not an expert (decided by {person.decision}, "
                                        "reference-data/identifiers/people.tsv)")
            elif person.level == "field_identifier":
                ok, because = field_identifier_counts(r["name"], D)
                if ok:
                    why += f"; {ident} is a field identifier ({person.decision}) and {because}"
                else:
                    unconfirmed = ident
                    prov, why = "unknown", (f"identifier {ident} is a field identifier ({person.decision}), trusted "
                                            f"only outside look-alike groups, and {because} (would be {prov} "
                                            "otherwise)")
        if prov.startswith("expert_") and person is not None and person.specialist_for(G.name):
            # Donn Bialik (2026-12-13): a special designation for a person who specializes in a genus,
            # and ("yes") their identification in that genus counts fully even with no kept specimen
            why += f"; the identifier is a {SPECIALIST_LABEL} for {G.name} (reference-data/identifiers)"
            if prov == "expert_unvouchered":
                prov = "specialist_unvouchered"
                why += ", so it counts as fully as a kept specimen (Donn, 2026-12-13)"
        elif prov.startswith("expert_") and person is not None and person.published_in(G.name):
            # Donn Bialik (2026-12-08): a published amateur weighs about the same as an expert,
            # "especially in the Genera in which they have published". Say so in the evidence.
            why += f"; the identifier has published on {G.name}"
        old = r["provenance"]
        r["provenance"] = prov
        if r["seq_id"] in fixed:
            r["curator"] = fixed[r["seq_id"]]["decided_by"]
        elif prov.startswith(("expert_", "specialist_")):
            ok = (f"experts confirmed by {person.decision}" if person.level == "expert" else
                  f"field identifier confirmed by {person.decision}")
            r["curator"] = f"Claude, rule-based ({DATE}); {ok}"
        elif unconfirmed and person is None:
            r["curator"] = (f"Claude, rule-based ({DATE}); add {unconfirmed} to reference-data/identifiers "
                            "(scripts/identifiers.py add) after Donn confirms them")
        elif unconfirmed:
            r["curator"] = f"Claude, rule-based ({DATE}); {unconfirmed} is {person.level} in reference-data/identifiers"
        else:
            r["curator"] = CURATOR
        # a reason can itself contain "; ", so strip an unchanged reason exactly (keeps re-runs idempotent)
        same = f"provenance: {why}"
        if r["note"] == same or r["note"].startswith(same + "; "):
            r["note"] = r["note"][len(same) + 2:]
        else:
            r["note"] = re.sub(r"^provenance: [^;]*(?:; |$)", "", r["note"])
        # an older reason that itself contained "; " left its tail behind; drop leading pieces that
        # belong to the new reason, so a changed reason never piles up in the note
        parts, mine = r["note"].split("; "), set(why.split("; "))
        while parts and parts[0] in mine:
            parts.pop(0)
        r["note"] = "; ".join(parts)
        r["note"] = f"provenance: {why}" + (f"; {r['note']}" if r["note"] else "")
        # log against the last logged value, so a full rebuild (which resets provenance) adds nothing
        if last_logged.get(r["seq_id"], old) != prov:
            log.append([DATE if r["seq_id"] not in fixed else fixed[r["seq_id"]]["date"],
                        r["seq_id"], r["name"], old, prov, why, r["curator"]])

    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    # records that may be unmarked types, for a person (or Claude reading the paper) to check
    if possible or (D / "possible_hidden_types.tsv").exists():
        with open(D / "possible_hidden_types.tsv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["seq_id", "name_as_filed", "voucher", "citation"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(possible)
    # the log keeps every change ever made; a re-run adds only the rows that changed
    logpath = D / "provenance_log.tsv"
    new_file = not logpath.exists()
    with open(logpath, "a", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        if new_file:
            w.writerow(["date", "seq_id", "name", "old", "new", "reason", "set_by"])
        w.writerows(log)
    return Counter(r["provenance"] for r in rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", default="clitocybula")
    ap.add_argument("--date", default="", help="date written on rule-based provenance (default: genus.json or today)")
    a = ap.parse_args()
    for k, v in main(a.genus, a.date).most_common():
        print(f"{v:4d}  {k}")
