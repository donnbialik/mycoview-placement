"""List every tree kept in reference-data/, in one table: reference-data/CATALOGUE.tsv.

Why: the trees are the heart of the tool. Anyone (a person or a later Claude session)
should be able to open one file and see which trees exist, where their files are,
when and how each was built, and how well it did in its benchmark.

The table is made from the files each build already writes (tree/build_info.json,
benchmark/calibration.json, benchmark/run_info.json, and for published-tree rebuilds
the IQ-TREE report), so it never has to be typed by hand.

  python scripts/tree_catalogue.py           # rewrite reference-data/CATALOGUE.tsv
  python scripts/tree_catalogue.py --check   # exit 1 if the table is out of date

Run it after any tree is built, rebuilt or benchmarked, and commit the table with the
tree. tests/test_tree_catalogue.py fails if someone forgets.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "reference-data"
OUT = DATA / "CATALOGUE.tsv"

COLUMNS = [
    "genus", "tree", "kind", "folder", "tree_file", "tree_sha256_16", "built", "tips",
    "refset_rows", "model", "outgroups", "ufboot_converged", "built_with",
    "benchmark_folder", "benchmark_run", "benchmark_right", "benchmark_wrong",
    "benchmark_unresolved", "raw_snapshot",
]

KIND = {
    "tree": "reference (used for verdicts)",
    "tree-roottest": "root test only (not used for verdicts)",
    "multilocus": "multi-locus, concatenated and partitioned (reference for curators; in genera with species_on_tree.tsv it can name Unresolved ITS queries, rules 0.12.0)",
}
GENUS_CHECK = "genus check for one sequence (reference for people, not used for verdicts)"


def sha16(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()[:16]


def rel(p: Path) -> str:
    return p.relative_to(ROOT).as_posix()


def benchmark(genus_dir: Path, tree_sha: str) -> dict:
    """Outcome of the genus's leave-one-out benchmark, if one is kept."""
    bench = genus_dir / "benchmark"
    if not (bench / "calibration.json").exists():
        return {}
    o = json.loads((bench / "calibration.json").read_text()).get("outcomes", {})
    run = json.loads((bench / "run_info.json").read_text()) if (bench / "run_info.json").exists() else {}
    used = (run.get("reference_set") or {}).get("tree/tree.treefile")
    note = run.get("built", "")
    if used and tree_sha and used != tree_sha:
        note += " (run on an older tree: rerun the benchmark)"
    return dict(benchmark_folder=rel(bench), benchmark_run=note, benchmark_right=o.get("right", 0),
                benchmark_wrong=o.get("wrong", 0), benchmark_unresolved=o.get("unresolved", 0))


def pipeline_rows(genus_dir: Path):
    raw = sorted((genus_dir / "raw").glob("sources_*.json.gz"))
    if not (genus_dir / "tree" / "build_info.json").exists() and (genus_dir / "benchmark").is_dir():
        yield dict(genus=genus_dir.name, tree="tree", kind="MISSING: benchmark kept here, tree not yet on this branch",
                   **benchmark(genus_dir, ""))
    for tree_dir in sorted(p for p in genus_dir.iterdir() if p.is_dir() and (p / "build_info.json").exists()):
        info = json.loads((tree_dir / "build_info.json").read_text())
        if (tree_dir / "concat.treefile").exists():  # scripts/build_multilocus.py
            gcf = tree_dir / "concord_gcf.cf.tree"
            yield dict(
                genus=genus_dir.name, tree=tree_dir.name, kind=KIND.get(tree_dir.name, KIND["multilocus"]),
                folder=rel(tree_dir), tree_file=rel(gcf if gcf.exists() else tree_dir / "concat.treefile"),
                tree_sha256_16=sha16(tree_dir / "concat.treefile"), built=info.get("built", ""),
                tips=info.get("specimens_kept", ""), refset_rows="",
                model=f"partitioned: {info.get('best_partition_model', '')} ({', '.join(info.get('loci', []))})",
                outgroups=" ".join(info.get("outgroup_tips", [])),
                ufboot_converged=info.get("ufboot_converged", ""),
                built_with=info.get("versions", {}).get("iqtree", ""),
                raw_snapshot=info.get("raw", ""),
            )
            continue
        tree_file = tree_dir / "tree.named.treefile"
        progs = info.get("programs", {})
        row = dict(
            genus=genus_dir.name, tree=tree_dir.name,
            kind=KIND.get(tree_dir.name, "other build"),
            folder=rel(tree_dir), tree_file=rel(tree_file) if tree_file.exists() else "",
            tree_sha256_16=sha16(tree_dir / "tree.treefile") if (tree_dir / "tree.treefile").exists() else "",
            built=info.get("built", ""), tips=info.get("tips", ""),
            refset_rows=info.get("refset_rows", ""),
            model=info.get("best_model_bic", "") + (f" ({info['model_chosen_by']})" if info.get("model_chosen_by") else ""),
            outgroups=" ".join(info.get("outgroups", [])),
            ufboot_converged=info.get("ufboot_converged", ""),
            built_with=progs.get("IQ-TREE", ""),
            raw_snapshot=" ".join(rel(r) for r in raw),
        )
        if tree_dir.name == "tree":
            row.update(benchmark(genus_dir, row["tree_sha256_16"]))
        yield row


def published_rows(genus_dir: Path):
    for reb in sorted(genus_dir.glob("published/*/rebuild")):
        study = reb.parent.name
        runs = [(reb, "ml", "rebuild of a published tree, ML + SH-aLRT (reference only)")]
        runs += [(d, "boot", "rebuild of a published tree, ML + 1,000 standard bootstraps (reference only)")
                 for d in sorted(reb.glob("full_run*")) if (d / "boot.contree").exists()]
        for folder, stem, kind in runs:
            report = folder / f"{stem}.iqtree"
            text = report.read_text(errors="replace") if report.exists() else ""
            m = re.search(r"Input data: (\d+) (?:taxa|sequences)", text)
            v = re.search(r"^IQ-TREE (?:multicore )?(?:version )?([0-9][^\s]*)", text, re.M)
            tree_file = folder / ("support_shalrt.treefile" if stem == "ml" else "boot.contree")
            yield dict(
                genus=genus_dir.name, tree=f"published/{study}" + ("" if stem == "ml" else f"/{folder.name}"),
                kind=kind, folder=rel(folder), tree_file=rel(tree_file),
                tree_sha256_16=sha16(tree_file), built="", tips=m.group(1) if m else "",
                refset_rows="", model="partitioned (see .iqtree)", outgroups="", ufboot_converged="",
                built_with=f"IQ-TREE {v.group(1)}" if v else "", raw_snapshot="",
            )


def build_table() -> str:
    rows = []
    for genus_dir in sorted(p for p in DATA.iterdir() if p.is_dir() and p.name != "genus-checks"):
        rows += list(pipeline_rows(genus_dir)) + list(published_rows(genus_dir))
    # reference-data/genus-checks/<check>/tree: one-off trees asking "is this sequence in genus X?" (kept one level
    # deeper so the placement tool never loads them as a genus)
    for check_dir in sorted(p for p in (DATA / "genus-checks").glob("*") if p.is_dir()):
        for row in pipeline_rows(check_dir):
            rows.append(dict(row, genus=f"genus-checks/{check_dir.name}", kind=GENUS_CHECK))
    buf = io.StringIO()
    w = csv.DictWriter(buf, COLUMNS, delimiter="\t", lineterminator="\n", restval="")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="only check that CATALOGUE.tsv is up to date")
    a = ap.parse_args()
    table = build_table()
    if a.check:
        if not OUT.exists() or OUT.read_text() != table:
            print("reference-data/CATALOGUE.tsv is out of date: run python scripts/tree_catalogue.py", file=sys.stderr)
            return 1
        print("CATALOGUE.tsv is up to date")
        return 0
    OUT.write_text(table)
    print(f"wrote {rel(OUT)} ({table.count(chr(10)) - 1} trees)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
