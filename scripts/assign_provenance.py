"""Assign provenance to a genus's refset from the evidence in each source record.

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
people named in the Clitocybula records and confirmed all of them as experts on 2026-12-05;
the list is reference-data/confirmed_experts.tsv and serves every genus. An identifier not
on it gets "unknown" until Donn confirms them (decided 2026-12-08: "I would not automatically
assume they are experts"); the note says which rule it would get once confirmed.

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
from mycoview_placement.genus import load_genus  # noqa: E402

EXPERTS_FILE = ROOT / "reference-data" / "confirmed_experts.tsv"
NOT_EXPERTS_FILE = ROOT / "reference-data" / "not_experts.tsv"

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


def confirmed_experts() -> list[dict]:
    return list(csv.DictReader(open(EXPERTS_FILE), delimiter="\t")) if EXPERTS_FILE.exists() else []


def _first_initial(name: str, surname: str) -> str:
    """First letter of the given name: 'Russell, Stephen D' -> 's'; 'D. Jean Lodge' -> 'd'."""
    if "," in name:
        rest = name.split(",", 1)[1].strip()
    else:
        rest = re.sub(rf"\b{re.escape(surname)}\b", "", name, flags=re.I).strip()
    m = re.search(r"[A-Za-z]", rest)
    return m.group(0).lower() if m else ""


def expert_record(identifier: str, experts: list[dict]) -> dict | None:
    """The matching row of confirmed_experts.tsv (same matching as is_confirmed), or None."""
    for e in experts:
        sur = e["surname"]
        if not re.search(rf"\b{re.escape(sur)}\b", identifier, re.I):
            continue
        a, b = _first_initial(identifier, sur), _first_initial(e.get("name_as_seen", ""), sur)
        if a and b and a != b:
            continue
        return e
    return None


def is_confirmed(identifier: str, experts: list[dict]) -> str:
    """The confirming record for an identifier, or ''.

    Matched by surname as a whole word, and, when both names give one, by the first initial too:
    'Stephen Russell' matches the confirmed 'Stephen D. Russell', but 'Penny Cooper' does not match
    the confirmed 'J.A. Cooper' (added 2026-12-08, when Pluteus brought a second Cooper)."""
    for e in experts:
        sur = e["surname"]
        if not re.search(rf"\b{re.escape(sur)}\b", identifier, re.I):
            continue
        a, b = _first_initial(identifier, sur), _first_initial(e.get("name_as_seen", ""), sur)
        if a and b and a != b:
            continue
        return f"experts confirmed by {e.get('confirmed_by') or e.get('decided_by')} ({e['date']})"
    return ""


def main(genus: str = "clitocybula", date: str = "") -> Counter:
    G = load_genus(genus)
    D, RAW = G.dir, G.raw_path()
    DATE = date or G.provenance_rules_date or datetime.now(timezone.utc).strftime("%Y-%m-%d")
    CURATOR = f"Claude, rule-based ({DATE}); not yet checked by a person"
    experts = confirmed_experts()
    # people judged not to be experts (reference-data/not_experts.tsv), so notes can say so
    not_experts = (list(csv.DictReader(open(NOT_EXPERTS_FILE), delimiter="\t"))
                   if NOT_EXPERTS_FILE.exists() else [])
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
        elif r["note"].find("TYPE MATERIAL: ") >= 0 and "from RefSeq copy" in r["note"]:
            tm = re.search(r"TYPE MATERIAL: ([^;(]*\(from RefSeq copy [^)]*\))", r["note"])
            prov, why = "type", f"GenBank /type_material on the RefSeq copy: {tm.group(1) if tm else 'see note'}"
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

        # Donn Bialik (2026-12-08): "I would not automatically assume they are experts." A named
        # identifier counts as expert only once confirmed in reference-data/confirmed_experts.tsv;
        # until then the record stays unknown and cannot back a name.
        unconfirmed = ""
        if prov.startswith("expert_") and r["seq_id"] not in fixed and not is_confirmed(g["identified_by"], experts):
            unconfirmed = g["identified_by"]
            judged = is_confirmed(unconfirmed, not_experts)
            prov, why = "unknown", (f"identifier {unconfirmed} judged not an expert "
                                    f"({judged.replace('experts confirmed by', 'decided by')}, reference-data/not_experts.tsv)" if judged else
                                    f"identifier {unconfirmed} not yet confirmed as an expert "
                                    f"(would be {prov} once confirmed)")
        if prov.startswith("expert_"):
            # Donn Bialik (2026-12-08): a published amateur weighs about the same as an expert,
            # "especially in the Genera in which they have published". Say so in the evidence.
            e = expert_record(g["identified_by"], experts)
            genera = [x.strip() for x in (e or {}).get("published_on", "").split(";") if x.strip()]
            if G.name in genera:
                why += f"; the identifier has published on {G.name}"
        old = r["provenance"]
        r["provenance"] = prov
        if r["seq_id"] in fixed:
            r["curator"] = fixed[r["seq_id"]]["decided_by"]
        elif prov.startswith("expert_"):
            ok = is_confirmed(g["identified_by"], experts)
            r["curator"] = (f"Claude, rule-based ({DATE}); {ok}" if ok else
                            f"Claude, rule-based ({DATE}); identifier {g['identified_by']} not yet confirmed as an "
                            "expert (add to reference-data/confirmed_experts.tsv after review)")
        elif unconfirmed:
            r["curator"] = (f"Claude, rule-based ({DATE}); add {unconfirmed} to reference-data/confirmed_experts.tsv "
                            "after Donn confirms them")
        else:
            r["curator"] = CURATOR
        # a reason can itself contain "; ", so strip an unchanged reason exactly (keeps re-runs idempotent)
        same = f"provenance: {why}"
        if r["note"] == same or r["note"].startswith(same + "; "):
            r["note"] = r["note"][len(same) + 2:]
        else:
            r["note"] = re.sub(r"^provenance: [^;]*(?:; |$)", "", r["note"])
        r["note"] = f"provenance: {why}" + (f"; {r['note']}" if r["note"] else "")
        # log against the last logged value, so a full rebuild (which resets provenance) adds nothing
        if last_logged.get(r["seq_id"], old) != prov:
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
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", default="clitocybula")
    ap.add_argument("--date", default="", help="date written on rule-based provenance (default: genus.json or today)")
    a = ap.parse_args()
    for k, v in main(a.genus, a.date).most_common():
        print(f"{v:4d}  {k}")
