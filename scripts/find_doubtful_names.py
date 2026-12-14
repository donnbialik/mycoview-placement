"""List reference records whose filed name the documented records contradict: reference-data/<genus>/doubtful_names.tsv.

Why: place_queries.py counts every named reference inside the identity range as a rival, documented or not,
so one misnamed record can block a verdict for a whole species (Panaeolus 2026-12-14: three undocumented
"P. fimicola" / "P. antillarum" records with ITS identical to 13 documented P. semiovatus left 15
P. semiovatus tests unresolved). A record listed in doubtful_names.tsv keeps its name everywhere it is shown,
but its name no longer counts as a rival; each verdict that would have counted it says so.

A record is listed when ALL of these hold (a fixed rule, so a curator can check every row):
  1. its name does not count as support (provenance unknown, or set to unknown by provenance_corrections.tsv),
     or it is named in --documented-too (documented records the curator has already questioned);
  2. it has a described species name N (genus + epithet; no sp./cf./aff., no quotes);
  3. its ITS is inside the genus's calibrated identity range (benchmark/calibration.json) of at least
     --min-docs documented records of ONE other described species M;
  4. N has documented records in the tree, and none of them is inside the range of this record;
  5. N and M are not in the same curator group (genus.json inseparable_pairs), where overlap is expected.
Names are the curated ones (name_corrections.tsv); provenance is refset.tsv's (provenance_corrections.tsv
applied). Identity is MycoBLAST-style adjusted identity (src/mycoview_placement/identity.py), as in verdicts.

The file is a curator file: rows written by hand (decided_by not starting with "rule:") are kept as they
are and win; rule rows are rewritten on every run. Every row is pending review until a curator confirms it.

Run: python scripts/find_doubtful_names.py --genus panaeolus [--documented-too <seq_id,...>] [--min-docs 2]
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import defaultdict
from datetime import date
from multiprocessing import Pool
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mycoview_placement.genus import load_genus  # noqa: E402
from mycoview_placement.identity import IdentityParams, align_and_score  # noqa: E402
from mycoview_placement.provenance import Provenance, counts_as_support  # noqa: E402

COLUMNS = ["seq_id", "name", "provenance", "contradicted_by", "documented_in_range", "closest_own_name",
           "decided_by", "date", "reason"]


def read_tsv(p: Path) -> list[dict]:
    lines = [l for l in p.read_text(encoding="utf-8").splitlines() if not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def read_fasta(p: Path) -> dict[str, str]:
    d, k = {}, None
    for line in p.read_text().splitlines():
        if line.startswith(">"):
            k = line[1:].split()[0]
            d[k] = ""
        elif k:
            d[k] += line.strip()
    return d


def firm_name(name: str) -> bool:
    w = name.split()
    return len(w) == 2 and "'" not in name and w[1] not in ("sp.", "cf.", "aff.")


_REFS: dict = {}


def _scores(args):
    tip, seq = args
    return tip, {t: align_and_score(seq, s, IdentityParams()).identity for t, s in _REFS.items() if t != tip}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", required=True)
    ap.add_argument("--min-docs", type=int, default=2,
                    help="documented records of one other species the record must be inside the range of")
    ap.add_argument("--documented-too", default="",
                    help="comma-separated seq_ids of documented records to test as well (curator questions)")
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    G = load_genus(a.genus)
    cut = json.loads(G.path("benchmark/calibration.json").read_text())["identity"]["range_lower_bound"]
    corr = {r["seq_id"]: r["corrected_name"] for r in read_tsv(G.path("name_corrections.tsv"))} \
        if G.path("name_corrections.tsv").exists() else {}
    prov = {r["seq_id"]: r["provenance"] for r in read_tsv(G.path("refset.tsv"))}
    tips = {t["tip_label"]: t for t in read_tsv(G.path("tree/tips.tsv")) if t["role"] not in ("outgroup",)
            and not t["role"].startswith("neighbour")}
    for t in tips.values():
        t["name"] = corr.get(t["seq_id"], t["name"])
        t["provenance"] = prov.get(t["seq_id"], t["provenance"])
    its = {k: v.upper() for k, v in read_fasta(G.path("tree/its.fasta")).items() if k in tips}
    also = {s for s in a.documented_too.split(",") if s}

    def documented(t):
        return counts_as_support(Provenance(t["provenance"]))
    docs = {k for k, t in tips.items() if documented(t) and firm_name(t["name"]) and t["seq_id"] not in also}
    doc_names = {tips[k]["name"] for k in docs}
    test = [k for k, t in tips.items() if firm_name(t["name"]) and t["name"] in doc_names
            and (not documented(t) or t["seq_id"] in also)]
    groups = [set(p["names"]) for p in G.inseparable_pairs]

    global _REFS
    _REFS = {k: its[k] for k in docs}
    with Pool(a.jobs) as pool:
        scored = dict(pool.map(_scores, [(k, its[k]) for k in test]))

    rows = []
    for k in sorted(test):
        t, n = tips[k], tips[k]["name"]
        by = defaultdict(list)
        for d, v in scored[k].items():
            if v >= cut:
                by[tips[d]["name"]].append((d, v))
        if by.get(n):
            continue                                  # rule 4: a documented record of its own name is in range
        own = max(((v, d) for d, v in scored[k].items() if tips[d]["name"] == n), default=None)
        for m, hits in sorted(by.items(), key=lambda kv: -len(kv[1])):
            if len(hits) < a.min_docs or any({n, m} <= g for g in groups):
                continue
            rows.append(dict(
                seq_id=t["seq_id"], name=n, provenance=t["provenance"], contradicted_by=m,
                documented_in_range=len(hits),
                closest_own_name=f"{own[1]} {own[0]:.3%}" if own else "",
                decided_by="rule: scripts/find_doubtful_names.py (Claude, at Donn Bialik's request "
                           f"{date.today()}); pending review by the genus curator",
                date=str(date.today()),
                reason=(f"ITS inside the identity range (>= {cut:.2%}) of {len(hits)} documented {m} "
                        f"and of no documented {n} (closest documented {n}: "
                        f"{own[1] + ' ' + format(own[0], '.3%') if own else 'none'}); "
                        "probably misidentified, so its name is not counted as a rival")))
            break
    out = G.path("doubtful_names.tsv")
    keep = [r for r in read_tsv(out) if not r["decided_by"].startswith("rule:")] if out.exists() else []
    have = {r["seq_id"] for r in keep}
    rows = keep + [r for r in rows if r["seq_id"] not in have]
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out} ({len(rows)} records; tested {len(test)} records against {len(docs)} documented)")


if __name__ == "__main__":
    main()
