"""Add a genus to the tool: one command from fetched data to a benchmarked reference tree.

Before running it:
  1. Fetch the genus's data in a browser tab with scripts/fetch/fetch_sources.js
     (GenBank, iNaturalist, UNITE) and save genbank_inat.json and unite.json.
  2. Write reference-data/<genus>/genus.json: at least the genus name and the outgroup
     (keys explained in src/mycoview_placement/genus.py). Choosing the outgroup is a
     curator decision; record who made it.

Steps (each can be re-run alone with --only, or resumed with --from):
  pack        pack the fetch into reference-data/<genus>/raw/sources_<date>.json.gz
  refset      build refset.tsv from the snapshot (one row per record, types flagged)
  provenance  set what each name rests on, by the written rules (assign_provenance.py)
  neighbours  borrow labelled neighbours and the outgroup row from a genus already built
  tree        ITSx, filters, MAFFT, trimAl, IQ-TREE (build_tree.py), then the membership check's file
              (build_membership.py: family, known range, misfiled references; rules 0.13.0)
  benchmark   leave one out over the truth set, uncalibrated; score it; calibrate;
              then the same again with the calibration, which is the run reported
  summary     print the benchmark outcome and where the files are

Example (Megacollybia, 2026-12-06):
  python scripts/add_genus.py --genus megacollybia --genbank-inat g.json --unite u.json \\
      --fetched 2026-12-06T15:30:00Z --unite-taxon-id 125699 --neighbours-from clitocybula \\
      --asap /opt/asap-src/asap --threads 4
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mycoview_placement.genus import load_genus  # noqa: E402

STEPS = ["pack", "refset", "provenance", "neighbours", "tree", "benchmark", "summary"]


def run(*args):
    cmd = [sys.executable, *map(str, args)]
    print("$", " ".join(cmd[1:]), flush=True)
    subprocess.run(cmd, check=True, cwd=ROOT)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", required=True)
    ap.add_argument("--genbank-inat", help="fetch output (needed for the pack step)")
    ap.add_argument("--unite", help="fetch output (needed for the pack step)")
    ap.add_argument("--fetched", help="ISO time of the fetch (pack step)")
    ap.add_argument("--unite-taxon-id", help="UNITE taxon id of the genus (pack step)")
    ap.add_argument("--neighbours-from", help="a genus already built, to borrow neighbours from")
    ap.add_argument("--provenance-date", default="", help="date written on rule-based provenance")
    ap.add_argument("--asap", default="", help="ASAP binary (without it the benchmark has no ASAP)")
    ap.add_argument("--threads", default="4")
    ap.add_argument("--jobs", default="1", help="benchmark tests run at the same time (each uses --threads)")
    ap.add_argument("--from", dest="start", choices=STEPS, default="pack")
    ap.add_argument("--only", choices=STEPS)
    a = ap.parse_args()
    G = load_genus(a.genus)
    steps = [a.only] if a.only else STEPS[STEPS.index(a.start):]
    S = ROOT / "scripts"

    for step in steps:
        print(f"\n== {step}", flush=True)
        if step == "pack":
            if not (a.genbank_inat and a.unite and a.fetched and a.unite_taxon_id):
                print("skipped: no fetch files given (using the snapshot already in raw/)")
                continue
            run(S / "pack_raw_snapshot.py", "--genus", a.genus, "--genbank-inat", a.genbank_inat,
                "--unite", a.unite, "--fetched", a.fetched, "--unite-taxon-id", a.unite_taxon_id)
        elif step == "refset":
            run(S / "build_refset.py", "--genus", a.genus)
        elif step == "provenance":
            run(S / "assign_provenance.py", "--genus", a.genus, *(["--date", a.provenance_date]
                                                                  if a.provenance_date else []))
        elif step == "neighbours":
            if a.neighbours_from:
                run(S / "make_neighbours.py", "--genus", a.genus, "--source", a.neighbours_from)
            else:
                print("skipped: no --neighbours-from (using neighbour_lineages.tsv / outgroup_candidates.tsv as they are)")
        elif step == "tree":
            run(S / "build_tree.py", "--genus", a.genus, "--threads", a.threads)
            run(S / "build_membership.py", "--genus", a.genus, "--workers", a.threads)
        elif step == "benchmark":
            bench = G.path("benchmark")
            extra = ["--asap", a.asap] if a.asap else []
            # pass 1: no calibration yet, identity shown but not used
            run(S / "place_queries.py", "--genus", a.genus, "--benchmark", "--calibration", "",
                "--out", bench, "--threads", a.threads, "--jobs", a.jobs, *extra)
            run(S / "score_benchmark.py", "--genus", a.genus)
            # pass 2: the calibration from pass 1 takes part in the verdicts (the reported run)
            run(S / "place_queries.py", "--genus", a.genus, "--benchmark", "--out", bench,
                "--threads", a.threads, "--jobs", a.jobs, *extra)
            run(S / "score_benchmark.py", "--genus", a.genus)
        elif step == "summary":
            cal = json.loads(G.path("benchmark", "calibration.json").read_text())
            print(json.dumps({k: cal[k] for k in ("truth_set", "outcomes", "outcomes_documented",
                                                  "outcomes_neighbours")}, indent=1))
            print("pendant cut-off:", cal["pendant"]["cutoff"], "| identity range >=",
                  cal["identity"]["range_lower_bound"])
            print("files:", G.dir.relative_to(ROOT))


if __name__ == "__main__":
    main()
