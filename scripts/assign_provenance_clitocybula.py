"""Assign provenance to the Clitocybula refset from the evidence in each source record.

Asked for by Donn Bialik on 2026-12-05. Every row gets a provenance and its reason. The reason
goes in the note (prefixed "provenance:") and in provenance_log.tsv, so a curator
can check or overturn any row. The rules apply in order, and the first that fits wins:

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
  7. sequence_derived  UNITE-only sequence: the name shown is UNITE's, taken from
                       its species hypothesis.
  8. unknown           Nothing in the record says what the name rests on. This covers
                       iNat community IDs, which are made from photos, and direct
                       submissions with no identifier.

"Expert" in rules 5 and 6 means "a person named as identifier on the record". The
records cannot say whether that person is a specialist. Donn Bialik reviewed the eight
people named and confirmed all of them as experts on 2026-12-05.

Run after build_clitocybula_refset.py: python scripts/assign_provenance_clitocybula.py
"""
from __future__ import annotations

import csv
import gzip
import json
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "reference-data/clitocybula"
RAW = D / "raw/sources_2026-12-06.json.gz"
DATE = "2026-12-05"
CURATOR = f"Claude, rule-based ({DATE}); not yet checked by a person"
# Donn Bialik confirmed on 2026-12-05 that every identifier named in rules 5-6 stays an expert.
EXPERTS_CONFIRMED = f"Claude, rule-based ({DATE}); experts confirmed by Donn Bialik ({DATE})"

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


def main() -> Counter:
    d = json.loads(gzip.decompress(RAW.read_bytes()))
    gb = {g["acc"]: g for g in d["genbank"]}
    inat = {o["id"]: o for o in d["inat"]}
    path = D / "refset.tsv"
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    log = []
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

        if r["seq_id"] in fixed:
            c = fixed[r["seq_id"]]
            prov, why = c["provenance"], f"curator decision, {c['decided_by']} {c['date']}: {c['reason']}"
        elif g and g["type_material"]:
            prov, why = "type", f"GenBank /type_material: {g['type_material']}"
        elif PROVISIONAL.search(r["name"]):
            prov, why = "sequence_derived", "provisional name; provisional names are defined by DNA"
        elif override:
            prov, why = "sequence_derived", f"iNat Species Name Override ({override}): name rewritten after sequencing"
        elif g and journal_refs(g):
            prov, why = "published", "GenBank cites: " + "; ".join(journal_refs(g))[:300]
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

        old = r["provenance"]
        r["provenance"] = prov
        r["curator"] = (fixed[r["seq_id"]]["decided_by"] if r["seq_id"] in fixed
                        else EXPERTS_CONFIRMED if prov.startswith("expert_") else CURATOR)
        # a reason can itself contain "; ", so strip an unchanged reason exactly (keeps re-runs idempotent)
        same = f"provenance: {why}"
        if r["note"] == same or r["note"].startswith(same + "; "):
            r["note"] = r["note"][len(same) + 2:]
        else:
            r["note"] = re.sub(r"^provenance: [^;]*(?:; |$)", "", r["note"])
        r["note"] = f"provenance: {why}" + (f"; {r['note']}" if r["note"] else "")
        if old != prov:
            log.append([DATE if r["seq_id"] not in fixed else fixed[r["seq_id"]]["date"],
                        r["seq_id"], r["name"], old, prov, why, r["curator"]])

    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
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
    for k, v in main().most_common():
        print(f"{v:4d}  {k}")
