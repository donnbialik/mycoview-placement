"""Leave-one-out test of the six-locus reading (scripts/place_multilocus.py) on a genus's multi-locus tree.

Each documented ingroup specimen with at least one locus besides ITS is taken off the tree, its sequences are
ungapped and placed again as a query, and the reading is scored against its own (curated) name:
  right      the smallest supported clade around it holds documented specimens of its name only
  group      that clade holds its name and others (the reading can't split them)
  wrong      that clade holds documented specimens of other names only
  none       no documented specimen in any clade around it
The ITS benchmark's outcome for the same record (benchmark/scores.tsv) is joined, so the table shows what the
other loci add where ITS left the record unresolved.

Writes reference-data/<genus>/multilocus/benchmark/results.tsv and summary.json.
Run: python scripts/benchmark_multilocus.py --genus panaeolus --jobs 4 [--bin <folder of mafft, iqtree3>]
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
import place_multilocus as PM  # noqa: E402
from mycoview_placement.genus import load_genus  # noqa: E402

COLUMNS = ["tip", "name", "loci", "outcome", "reading_names", "documented_in_clade", "clade_size", "sh_alrt",
           "nearest_names", "its_outcome", "its_said"]


def one(args):
    genus, tip, query, work, bin_dir = args
    PM.BIN = bin_dir or PM.BIN
    cache = Path(work) / "result.json"
    if cache.exists():                     # resumable: a test that finished in an earlier run is not redone
        return tip, json.loads(cache.read_text())
    try:
        r = PM.place(genus, query, Path(work), hide=tip, threads=1, use_loci=None)  # --only-loci filters
        cache.write_text(json.dumps(r))
        return tip, r
    except Exception as e:  # noqa: BLE001 - a failed test is reported, not hidden
        return tip, dict(status="error", note=f"{type(e).__name__}: {e}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", required=True)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--bin", default="")
    ap.add_argument("--work", default="", help="scratch folder (default: <multilocus>/benchmark/work, removed after)")
    ap.add_argument("--only-loci", default="",
                    help="comma-separated loci to give each query (e.g. ITS): the same specimens and tree with fewer "
                         "loci, to measure what the other loci add; results go to results_<loci>.tsv")
    ap.add_argument("--only-its-unresolved", action="store_true",
                    help="test only the records the ITS benchmark left unresolved")
    a = ap.parse_args()
    G = load_genus(a.genus)
    ml = G.path("multilocus")
    out = ml / "benchmark"
    out.mkdir(exist_ok=True)
    tag = ("_" + a.only_loci.replace(",", "-")) if a.only_loci else ""
    work = (Path(a.work) if a.work else out / "work") / (tag.strip("_") or "all")
    parts = PM.partitions(ml)
    aln = {locus: {k.split()[0]: v for k, v in PM.read_fasta(ml / "alignments" / f"{locus}.fasta").items()}
           for locus, _, _ in parts}
    spec = {r["tip_label"]: r for r in PM.read_tsv(ml / "specimens.tsv")}
    its_scores = {}
    if G.path("benchmark/scores.tsv").exists():
        for r in PM.read_tsv(G.path("benchmark/scores.tsv")):
            its_scores[r["query"].removeprefix("L_")] = r
    # documented: the same rule the reading uses for reference specimens
    prov = {r["seq_id"]: r["provenance"] for r in PM.read_tsv(G.path("refset.tsv"))}
    doubtful = {r["seq_id"] for r in PM.read_tsv(G.path("doubtful_names.tsv"))} \
        if G.path("doubtful_names.tsv").exists() else set()

    def documented(s):
        recs = [r for r in s["all_records"].split("; ") if r]
        its = [r for r in recs if r.split(":")[-1] == s.get("ITS")] or recs
        return any(PM.counts_as_support(PM.Provenance(prov.get(r, "unknown"))) and r not in doubtful for r in its)

    tests = []
    for tip, s in spec.items():
        if s.get("role") != "ingroup" or not documented(s):
            continue
        loci = [locus for locus, _, _ in parts if aln[locus].get(tip, "").replace("-", "")]
        if not [x for x in loci if x != "ITS"]:
            continue
        its_row = its_scores.get(s.get("ITS", ""), {})
        if a.only_its_unresolved and its_row.get("outcome") != "unresolved":
            continue
        use = [x for x in loci if not a.only_loci or x in a.only_loci.split(",")]
        if not use:
            continue
        query = {f"{tip} locus={locus}": aln[locus][tip].replace("-", "") for locus in use}
        tests.append((a.genus, tip, query, str(work / tip), a.bin))
    print(f"{len(tests)} leave-one-out tests", flush=True)
    with ProcessPoolExecutor(a.jobs) as ex:
        results = dict(ex.map(one, tests))
    rows = []
    for _g, tip, query, _w, _b in tests:
        r, s = results[tip], spec[tip]
        name = s["name"]
        names = r.get("names", [])
        outcome = ("error" if r.get("status") == "error" else "none" if not names else
                   "right" if names == [name] else "group" if name in names else "wrong")
        its_row = its_scores.get(s.get("ITS", ""), {})
        rows.append(dict(tip=tip, name=name, loci=",".join(r.get("loci", [])), outcome=outcome,
                         reading_names="; ".join(names) or r.get("note", ""),
                         documented_in_clade=r.get("documented_in_clade", ""), clade_size=r.get("clade_size", ""),
                         sh_alrt=r.get("sh_alrt", ""), nearest_names="; ".join(r.get("nearest", {}).get("names", [])),
                         its_outcome=its_row.get("outcome", "not tested"), its_said=its_row.get("said", "")))
    with open(out / f"results{tag}.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    by = Counter(r["outcome"] for r in rows)
    unres = [r for r in rows if r["its_outcome"] == "unresolved"]
    summary = dict(
        built=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), genus=G.name, tests=len(rows),
        outcomes=dict(by), its_unresolved_tests=len(unres),
        its_unresolved_outcomes=dict(Counter(r["outcome"] for r in unres)),
        supported_threshold_sh_alrt=PM.SUPPORTED,
        method="leave-one-out; MAFFT --add --keeplength per locus; IQ-TREE 3 constrained search (-g) under "
               "concat.best_model.nex with SH-aLRT 1000; reading = smallest clade with SH-aLRT >= 80 holding a "
               "documented specimen")
    (out / f"summary{tag}.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))
    if not a.work:
        import shutil
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()
