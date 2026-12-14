#!/usr/bin/env python3
"""Score a genus's leave-one-out benchmark and calibrate two numbers from it.

Reads reference-data/<genus>/benchmark/results.tsv (made by
`place_queries.py --genus <genus> --benchmark`) and writes, in the same folder:

  scores.tsv        each hidden sequence: what the right answer was, what the tool said,
                    and whether that was right, wrong or Unresolved
  identity.tsv      for each documented sequence: adjusted identity to the closest other
                    documented sequence of the SAME species and of a DIFFERENT species
  calibration.json  the "fits nowhere" cut-off and the identity range, with the numbers
                    behind them, and accuracy per verdict

Spec, "Benchmark and calibration": truth set, leave one out, score, calibrate, publish.
Explained for learners in reference-data/clitocybula/benchmark/README.md.
"""
from __future__ import annotations

import csv
import json
import argparse
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mycoview_placement.hidden_types import corrected_names  # noqa: E402
from mycoview_placement.identity import IdentityParams, align_and_score  # noqa: E402
from mycoview_placement.provenance import Provenance, apply_shared_tips, counts_as_support  # noqa: E402
from mycoview_placement.genus import load_genus  # noqa: E402


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fasta(path):
    seqs, key = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            key = line[1:].split()[0]
            seqs[key] = []
        elif key:
            seqs[key].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def firm_name(name):
    w = name.split()
    return len(w) == 2 and "'" not in name and w[1] not in ("sp.", "cf.", "aff.")


def wilson(k, n, z=1.96):
    """95% Wilson interval for k successes out of n, as percentages."""
    if n == 0:
        return (None, None)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (round(100 * (c - h), 1), round(100 * (c + h), 1))


def main(genus="clitocybula"):
    G = load_genus(genus)
    DATA, BENCH = G.dir, G.dir / "benchmark"
    tips = read_tsv(DATA / "tree" / "tips.tsv")
    # curator name corrections, plus the names protologues give to unmarked types (reference-data/hidden_types.tsv)
    corr = corrected_names(DATA, [t["seq_id"] for t in tips])
    # provenance as it stands now in refset.tsv (tips.tsv keeps the value from when the tree was built),
    # the same source place_queries.py uses
    prov_now = {r["seq_id"]: r["provenance"] for r in read_tsv(DATA / "refset.tsv")}
    for t in tips:
        t["name"] = corr.get(t["seq_id"], t["name"])
        t["provenance"] = prov_now.get(t["seq_id"], t["provenance"])
    if (DATA / "tree" / "identical_copies.tsv").exists():
        apply_shared_tips(tips, read_tsv(DATA / "tree" / "identical_copies.tsv"), prov_now)
    info = {t["tip_label"]: t for t in tips}
    its = read_fasta(DATA / "tree" / "its.fasta")
    rows = read_tsv(BENCH / "results.tsv")

    documented = {k: t for k, t in info.items() if t["role"] == "ingroup" and firm_name(t["name"])
                  and counts_as_support(Provenance(t["provenance"]))}

    # ---------------------------------------------------------------- identity: same vs different species
    params = IdentityParams()
    id_rows = []
    for k, t in documented.items():
        same = diff = None
        for k2, t2 in documented.items():
            if k2 == k or (t["specimen"] and t2["specimen"] == t["specimen"]):
                continue
            r = align_and_score(its[k], its[k2], params)
            rec = (r.identity, k2, t2["name"])
            if t2["name"] == t["name"]:
                same = max(same, rec) if same else rec
            else:
                diff = max(diff, rec) if diff else rec
        id_rows.append(dict(tip=k, name=t["name"], provenance=t["provenance"],
                            same_species_identity=f"{same[0]:.4f}" if same else "",
                            same_species_closest=f"{same[2]} {same[1]}" if same else "none left",
                            other_species_identity=f"{diff[0]:.4f}" if diff else "",
                            other_species_closest=f"{diff[2]} {diff[1]}" if diff else ""))
    with open(BENCH / "identity.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(id_rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(id_rows)

    same_vals = sorted(float(r["same_species_identity"]) for r in id_rows if r["same_species_identity"])
    diff_vals = sorted(float(r["other_species_identity"]) for r in id_rows if r["other_species_identity"])
    # best single cut-off: "same species if identity >= t"; pairs = each sequence's two closest hits
    cands = sorted(set(same_vals + diff_vals))
    best = None
    for t in cands:
        correct = sum(v >= t for v in same_vals) + sum(v < t for v in diff_vals)
        acc = correct / (len(same_vals) + len(diff_vals))
        if best is None or acc > best[0] or (acc == best[0] and t > best[1]):
            best = (acc, t)
    overlap = [v for v in diff_vals if v >= min(same_vals)] if same_vals else []

    # ---------------------------------------------------------------- score the leave-one-out verdicts
    scores = []
    for r in rows:
        tip = r["seq_id"].split(":", 1)[1] if r["seq_id"].startswith(("genbank:", "unite:")) else r["query"][2:]
        tip = r["query"][2:]
        t = info[tip]
        lean = r["leaning"]
        if t["role"] != "ingroup":
            expected = f"Not {G.name}"
            outcome = ("right" if lean.startswith(expected) else
                       "wrong" if lean.startswith(("Same as", "Sister")) else "unresolved")
        else:
            others = [k for k, d in documented.items() if d["name"] == t["name"] and k != tip
                      and not (t["specimen"] and d["specimen"] == t["specimen"])]
            if others:
                expected = f"Same as {t['name']}"
                said = lean.split(":")[0]
                # a pair verdict ("Same as A or B (a pair ITS can't split)") is right if it names the true species
                in_pair = (said.startswith("Same as ") and ("(a pair ITS can't split)" in said
                                                            or "(a group ITS can't split)" in said)
                           and t["name"] in [n.strip() for n in said[8:].split("(")[0].split(" or ")])
                outcome = ("right" if lean.startswith(expected + ":") or in_pair else
                           "wrong" if lean.startswith(("Same as", "Sister", "Not")) else "unresolved")
            else:
                expected = f"no other documented {t['name']}: Sister but distinct or Unresolved"
                outcome = ("right" if lean.startswith("Sister") else
                           "wrong" if lean.startswith(("Same as", "Not")) else "unresolved")
        scores.append(dict(query=r["query"], name=t["name"], provenance=t["provenance"], role=t["role"],
                           expected=expected, said=lean.split(":")[0], outcome=outcome,
                           pendant_length=r["pendant_length"], best_lwr=r["best_lwr"],
                           reason=lean))
    with open(BENCH / "scores.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(scores[0]), delimiter="\t")
        w.writeheader()
        w.writerows(scores)

    # accuracy per verdict the tool gave (spec: accuracy per confidence level)
    per_verdict = defaultdict(Counter)
    for s in scores:
        key = ("Same as (six-locus tree)" if s["said"].startswith("Same as") and "on the six-locus tree" in s["reason"] else
               "Same as a pair ITS can't split" if "(a pair ITS can't split)" in s["said"] else
               "Same as a group ITS can't split" if "(a group ITS can't split)" in s["said"] else
               "Same as (a described species)" if s["said"].startswith("Same as") and "provisional" not in s["said"]
               else s["said"].split(" (")[0])
        per_verdict[key][s["outcome"]] += 1
    verdicts = {}
    for k, c in per_verdict.items():
        n = sum(c.values())
        verdicts[k] = dict(n=n, right=c["right"], wrong=c["wrong"], unresolved=c["unresolved"],
                           right_pct=round(100 * c["right"] / n, 1) if n else None,
                           right_pct_95ci=wilson(c["right"], n))

    # ---------------------------------------------------------------- "fits nowhere well" cut-off
    pend_members = sorted(float(s["pendant_length"]) for s in scores if s["role"] == "ingroup")
    pend_neigh = sorted(float(s["pendant_length"]) for s in scores if s["role"] != "ingroup")
    pend_all = pend_members + pend_neigh
    highest = max(pend_all)
    cutoff = math.ceil(highest * 1.25 * 100) / 100     # 25% above the longest seen in sequences that belong

    calib = dict(
        genus=G.name,
        truth_set=dict(**{f"documented_{G.slug}": sum(1 for s in scores if s["role"] == "ingroup"),
                       "neighbours": sum(1 for s in scores if s["role"] != "ingroup")}),
        outcomes=dict(Counter(s["outcome"] for s in scores)),
        outcomes_documented=dict(Counter(s["outcome"] for s in scores if s["role"] == "ingroup")),
        outcomes_neighbours=dict(Counter(s["outcome"] for s in scores if s["role"] != "ingroup")),
        accuracy_by_verdict=verdicts,
        pendant=dict(
            rule="cut-off = longest pendant length seen for a sequence that belongs in the tree, plus 25%, rounded up",
            **{f"longest_documented_{G.slug}": max(pend_members),
               "longest_neighbour": max(pend_neigh) if pend_neigh else None,
               f"median_documented_{G.slug}": pend_members[len(pend_members) // 2]},
            cutoff=cutoff,
            previous_placeholder=0.2,
            **({"known_misfits_from_pilot": G.known_misfits} if G.known_misfits else {}),
        ),
        identity=dict(
            pairs_same_species=len(same_vals), pairs_other_species=len(diff_vals),
            lowest_same_species=min(same_vals) if same_vals else None,
            highest_other_species=max(diff_vals) if diff_vals else None,
            other_species_at_or_above_lowest_same=len(overlap),
            range_lower_bound=(math.floor((min(same_vals) + max(diff_vals)) / 2 * 1000) / 1000
                               if same_vals and diff_vals and not overlap else best[1]),
            range_rule=("halfway between the lowest same-species identity and the highest "
                        "other-species identity, rounded down to 0.1%; if they overlapped, the single "
                        "cut-off with the best accuracy"),
            best_single_cutoff=best[1] if best else None,
            best_single_cutoff_accuracy_pct=round(100 * best[0], 1) if best else None,
        ),
    )
    (BENCH / "calibration.json").write_text(json.dumps(calib, indent=2) + "\n")
    print(json.dumps(calib, indent=2))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", default="clitocybula")
    main(ap.parse_args().genus)
