"""One command from sequences to the full verdict: `mycoview-placement run`.

    mycoview-placement run my.fasta --genus Clitocybula --out results/run1
    mycoview-placement run job.json --out results/run1          # an mv-placement-job/1 from the website

Steps, each explained for learners in docs/reading-a-result.md:
  1. Genus check: adjusted identity of each sequence to every genus the tool has built
     (scripts/find_genus.py). Shown as evidence; the genus the person chose is the tree used.
  2. Placement and species groups on that genus's tree (scripts/place_queries.py --query):
     EPA-ng placement, mPTP, ASAP, adjusted identity inside the calibrated range.
  3. The answer as an mv-placement-result/1 object (result.json), checked with the website's own
     rules before it is written.

The programs (mafft, trimal, raxml-ng, epa-ng, gappa, mptp, asap) are found on PATH, in --bin,
or in MYCOVIEW_BIN; ASAP in --asap, MYCOVIEW_ASAP, or as `asap` next to the others.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

from .genus import ROOT, list_genera, load_genus
from .result import JOB_CONTRACT, build_result, check_result, dumps

PROGRAMS = ("mafft", "trimal", "raxml-ng", "epa-ng", "gappa", "mptp")
OPTIONS = ("count_boundary_substitutions", "learn_mode")


class JobError(Exception):
    """A problem to tell the person in plain words (the job fails with this reason)."""


def read_tsv(p: Path) -> list[dict]:
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fasta_list(path: Path) -> list[tuple[str, str]]:
    out, name, buf = [], None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                out.append((name, "".join(buf)))
            name, buf = (line[1:].split() or [f"query_{len(out) + 1}"])[0], []
        elif line:
            buf.append(line)
    if name is not None:
        out.append((name, "".join(buf)))
    return out


def job_from_fasta(path: Path, genus: str, options: dict) -> dict:
    qs = [dict(label=k, sequence=v.replace("-", "").upper().replace("U", "T")) for k, v in read_fasta_list(path)]
    return dict(contract=JOB_CONTRACT, genus=genus, title=path.name, queries=qs, options=options)


def genus_slug(name: str) -> str:
    built = {load_genus(s).name.lower(): s for s in list_genera()
             if load_genus(s).path("tree", "tips.tsv").exists()}
    s = built.get((name or "").strip().lower())
    if not s:
        raise JobError(f"the tool has no reference tree for {name or '(no genus)'} yet; "
                       f"built genera: {', '.join(sorted(load_genus(x).name for x in built.values())) or 'none'}")
    return s


def search_path(bin_dir: str) -> str:
    """bin_dir first, then the usual PATH: the programs are looked up there by name."""
    return os.pathsep.join(x for x in (bin_dir, os.environ.get("PATH", "")) if x)


def find_tools(bin_dir: str = "", asap: str = "") -> tuple[str, str]:
    """(folder of the programs or '' for PATH, path to asap). Raises JobError naming what is missing."""
    bin_dir = bin_dir or os.environ.get("MYCOVIEW_BIN", "")
    search = search_path(bin_dir)
    missing = [p for p in PROGRAMS if not shutil.which(p, path=search)]
    if missing:
        raise JobError("programs not found: " + ", ".join(missing)
                       + (f" (looked in {bin_dir}, then PATH)" if bin_dir else " (looked on PATH)")
                       + "; run scripts/setup_mac.sh --check")
    asap = asap or os.environ.get("MYCOVIEW_ASAP", "") or shutil.which("asap", path=search) or ""
    if not asap or not os.access(asap, os.X_OK):
        raise JobError("ASAP not found; it decides species groups from distances, so the verdict can't be "
                       "given without it (run scripts/setup_mac.sh)")
    return bin_dir, asap


def _commit() -> str:
    try:
        p = subprocess.run(["git", "-C", str(ROOT), "status", "--porcelain", "--untracked-files=no"],
                           capture_output=True, text=True, timeout=10)
        if p.returncode or p.stdout.strip():
            return ""          # not a clean checkout: links point at main instead of a commit
        return subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True,
                              timeout=10).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def _edlib_version() -> str:
    try:
        from importlib.metadata import version
        return version("edlib")
    except Exception:
        return "unknown"


def _find_genus_module():
    spec = importlib.util.spec_from_file_location("mv_find_genus", ROOT / "scripts" / "find_genus.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


ACCESSION = re.compile(r"(?<![A-Za-z0-9])([A-Z]{1,2}_?\d{5,8}|UDB\d{6,9})(?:\.\d+)?(?![0-9])")
INAT = re.compile(r"(?:inat[a-z]*[:_ #]*|observations/)(\d{6,10})(?!\d)|(?<!\d)(\d{8,10})(?!\d)", re.I)


def same_records(job: dict, G) -> dict:
    """label -> (tip, how) for submitted sequences that are themselves references of the tree.

    A record already in the tree would otherwise be compared with itself (100% to its own copy). It is
    recognised by its GenBank/UNITE accession or iNaturalist number in the label, or, for a one-sequence
    job, in the title; the reference must also be at least 99% identical, so a typo can't hide another record."""
    from .identity import IdentityParams, align_and_score
    tips = read_tsv(G.path("tree", "tips.tsv"))
    its = {}
    name = None
    for line in open(G.path("tree", "its.fasta")):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            its[name] = []
        elif name:
            its[name].append(line)
    its = {k: "".join(v) for k, v in its.items()}
    by_acc, by_inat = {}, {}
    for t in tips:
        acc = t["seq_id"].split(":", 1)[-1].split(".")[0]
        by_acc[acc.upper()] = t["tip_label"]
        for m in re.finditer(r"inat[:_](\d+)", t["seq_id"] + " " + t["specimen"] + " " + t["tip_label"], re.I):
            by_inat[m.group(1)] = t["tip_label"]
    out = {}
    qs = job["queries"]
    for q in qs:
        text = q["label"] + (" " + (job.get("title") or "") if len(qs) == 1 else "")
        cands = []
        for m in ACCESSION.finditer(text):
            if m.group(1).upper() in by_acc:
                cands.append((by_acc[m.group(1).upper()], f"accession {m.group(1)}"))
        for m in INAT.finditer(text):
            n = m.group(1) or m.group(2)
            if n in by_inat:
                cands.append((by_inat[n], f"iNaturalist {n}"))
        for tip, how in cands:
            if tip in its and align_and_score(q["sequence"], its[tip], IdentityParams()).identity >= 0.99:
                out[q["label"]] = (tip, how)
                break
    return out


def check_job(job: dict) -> None:
    if job.get("contract") != JOB_CONTRACT:
        raise JobError(f"this is not an {JOB_CONTRACT} job")
    qs = job.get("queries") or []
    if not qs:
        raise JobError("the job has no sequences")
    labels = [q.get("label") for q in qs]
    if len(set(labels)) != len(labels):
        raise JobError("the same label is used twice")
    for q in qs:
        if not q.get("sequence") or not set(q["sequence"].upper()) <= set("ACGTRYSWKMBDHVN"):
            raise JobError(f"{q.get('label')}: the sequence is empty or has letters that are not DNA")
    extra = set(job.get("options") or {}) - set(OPTIONS)
    if extra:
        raise JobError("unknown options: " + ", ".join(sorted(extra)))


def run_job(job: dict, out: Path, *, threads: int = 4, bin_dir: str = "", asap: str = "",
            paper_files: list[dict] | None = None, progress=lambda note: None) -> dict:
    """Run a whole job and return the mv-placement-result/1 object (also written to out/result.json)."""
    check_job(job)
    slug = genus_slug(job.get("genus", ""))
    G = load_genus(slug)
    bin_dir, asap = find_tools(bin_dir, asap)
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    (out / "job.json").write_text(json.dumps(job, indent=1) + "\n")
    labels = [q["label"] for q in job["queries"]]
    seqs = {str(i): q["sequence"].upper() for i, q in enumerate(job["queries"], 1)}
    # sequences are numbered, so labels with odd characters can't break a program
    opts = job.get("options") or {}

    progress(f"checking which genus each of {len(labels)} sequences is closest to")
    fg = _find_genus_module()
    screen = fg.screen(seqs, fg.load_refs())
    for r in screen:
        # find_genus.py says which tree it would use next; here the tree is the one the person chose
        r["candidate_genus"] = r["candidate_genus"].split("; placing on the ")[0]
    screen_rows = {labels[int(r["query"]) - 1]: r for r in screen}
    notes = []
    for lab, r in screen_rows.items():
        if r["tree"] != slug:
            notes.append(f"{lab}: placed on the {G.name} tree as asked, but the genus check says: {r['candidate_genus']}")

    same = same_records(job, G)
    for lab, (tip, how) in same.items():
        notes.append(f"{lab}: this record ({how}) is already reference {tip} of the {G.name} tree, so that "
                     f"reference was left out for this sequence, as the benchmark does, instead of comparing it with itself")
    # one placement run for all ordinary sequences, plus one per sequence that is itself a reference
    groups = [("", [k for k, lab in zip(seqs, labels) if lab not in same])]
    groups += [(same[lab][0], [k]) for k, lab in zip(seqs, labels) if lab in same]
    env = dict(os.environ, PATH=search_path(bin_dir))   # every program is found by name, bin_dir first
    rows, details, run_info = [], [], None
    for i, (hide, keys) in enumerate(g for g in groups if g[1]):
        progress(f"placing on the {G.name} tree (EPA-ng, mPTP, ASAP, identity)"
                 + (f", with reference {hide} left out" if hide else ""))
        pdir = out / ("placement" if i == 0 else f"placement_{i}")
        fa = out / f"queries_{i}.fasta"
        fa.write_text("".join(f">{k}\n{seqs[k]}\n" for k in keys))
        cmd = [sys.executable, str(ROOT / "scripts" / "place_queries.py"), "--genus", slug, "--query", str(fa),
               "--out", str(pdir), "--threads", str(threads), "--asap", asap]
        if hide:
            cmd += ["--hide", hide]
        if opts.get("count_boundary_substitutions"):
            cmd.append("--count-boundary-substitutions")
        with open(out / f"place_{i}.log", "w") as log:
            p = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=env)
        if p.returncode:
            tail = (out / f"place_{i}.log").read_text().strip().splitlines()[-5:]
            raise JobError("the placement step stopped: " + " | ".join(tail)[-1500:])
        rows += read_tsv(pdir / "results.tsv")
        details += json.load(open(pdir / "query_details.json"))
        info = json.load(open(pdir / "run_info.json"))
        if run_info is None or not hide:
            run_info = info
    order = {k: i for i, k in enumerate(seqs)}
    rows.sort(key=lambda r: order[r["query"].split("_", 2)[2]])

    result = build_result(
        job, labels, rows, details, run_info, json.load(open(G.path("tree", "build_info.json"))),
        json.load(open(G.path("benchmark", "calibration.json"))) if G.path("benchmark", "calibration.json").exists() else {},
        G.dir, screen_rows, _edlib_version(), commit=_commit(), paper_files=paper_files, notes=notes,
        hidden={labels[int(k) - 1]: v for k, v in ((k, same.get(labels[int(k) - 1])) for k in seqs) if v})
    problems = check_result(result, job)
    if problems:
        raise JobError("the result would be refused by the website: " + "; ".join(problems[:10]))
    (out / "result.json").write_text(dumps(result))
    return result


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="mycoview-placement run", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help="FASTA of sequences, or an mv-placement-job/1 JSON file")
    ap.add_argument("--genus", default="", help="genus tree to use (needed with FASTA; a job names its own)")
    ap.add_argument("--out", required=True, help="folder for this run (result.json and the working files)")
    ap.add_argument("--threads", type=int, default=int(os.environ.get("MYCOVIEW_THREADS", "4")))
    ap.add_argument("--bin", default="", help="folder holding the programs (default: MYCOVIEW_BIN, then PATH)")
    ap.add_argument("--asap", default="", help="ASAP binary (default: MYCOVIEW_ASAP, then asap next to the others)")
    ap.add_argument("--count-boundary-substitutions", action="store_true")
    ap.add_argument("--learn-mode", action="store_true", help="add a guided walk-through to each verdict")
    a = ap.parse_args(argv)
    path = Path(a.input)
    if path.suffix.lower() == ".json":
        job = json.load(open(path))
    else:
        if not a.genus:
            ap.error("--genus is needed with a FASTA file (for example --genus Clitocybula)")
        job = job_from_fasta(path, a.genus, dict(count_boundary_substitutions=a.count_boundary_substitutions,
                                                learn_mode=a.learn_mode))
    try:
        result = run_job(job, Path(a.out), threads=a.threads, bin_dir=a.bin, asap=a.asap,
                         progress=lambda n: print("..", n, file=sys.stderr))
    except JobError as e:
        print(f"stopped: {e}", file=sys.stderr)
        return 2
    for q in result["queries"]:
        print(f"{q['label']}\t{q['verdict']}\t{q['verdict_reason']}")
    print(f"\nfull result: {Path(a.out) / 'result.json'}", file=sys.stderr)
    return 0
