"""Rebuild a person's version of a reviewer tree: infer the tree again from the tips they kept.

A version (website "My version", contract mv-tree-version/1) lists tips left out and an outgroup. The website
hands the analysis computer an mv-rebuild-job/1 naming the tree file; the tree file carries the alignment the tree
was built from (alignment.data_gz_base64, exporter 0.14+). This module:

  1. keeps the alignment rows of the kept tips (the sequences are NOT aligned again: the master alignment is the
     one the curated tree was built from, and realigning a subset would make a different, unreviewed alignment);
  2. removes the columns that are now only gaps;
  3. ITS trees: trims with trimAl -gappyout, as the master tree was (its alignment is MAFFT before trimming).
     Multi-locus trees: their alignment is already the trimmed concatenation, so it is not trimmed again; each locus
     stays its own partition;
  4. runs IQ-TREE 3: ModelFinder (per partition for multi-locus), 1000 ultrafast bootstraps and 1000 SH-aLRT tests,
     rooted on the version's outgroup (or the master tree's, when the person chose none);
  5. returns mv-rebuild-result/1: the tree, the model, the alignment exactly as analysed, the steps with their
     citations, the commands, the credits and any warnings.

    mycoview-placement rebuild --job job.json --tree tree.json --out folder     # by hand, for testing
The worker runs it for rebuild jobs it collects from the website (worker.py).
"""
from __future__ import annotations

import base64
import gzip
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path

from . import __version__
from .run import JobError, search_path
from .treemethods import CITE, cites

RESULT_CONTRACT = "mv-rebuild-result/1"
JOB_CONTRACT = "mv-rebuild-job/1"
MIN_TIPS = 4
SEED = 12345
GAPS = set("-?.")


def _now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def read_alignment(bundle: dict) -> list[tuple[str, str]]:
    a = bundle.get("alignment") or {}
    data = a.get("data_gz_base64")
    if not data:
        raise JobError("this tree file carries no alignment, so it cannot be rebuilt here (publish it again with "
                       "exporter 0.14 or newer, which puts the alignment inside the tree file)")
    raw = gzip.decompress(base64.b64decode(data))
    if a.get("fasta_sha256") and hashlib.sha256(raw).hexdigest() != a["fasta_sha256"]:
        raise JobError("the alignment inside the tree file does not match its fingerprint")
    rows, name, buf = [], None, []
    for line in raw.decode().splitlines():
        if line.startswith(">"):
            if name is not None:
                rows.append((name, "".join(buf)))
            name, buf = line[1:].split()[0], []
        elif name is not None:
            buf.append(line.strip())
    if name is not None:
        rows.append((name, "".join(buf)))
    return rows


def locus_ranges(bundle: dict) -> list[tuple[str, int, int]]:
    """[(locus, first column, last column)], 1-based, for multi-locus trees (as the website's locusRanges)."""
    out, at = [], 1
    for l in bundle.get("loci") or []:
        n = int((bundle.get("alignment_lengths") or {}).get(l, 0))
        out.append((l, at, at + n - 1))
        at += n
    return out


def drop_gap_columns(rows: list[tuple[str, str]], parts: list[tuple[str, int, int]]):
    """Rows without the columns that are gaps in every kept row, and the partitions renumbered (a partition left
    with no column is dropped)."""
    n = len(rows[0][1])
    keep = [any(s[i] not in GAPS for _, s in rows) for i in range(n)]
    new_rows = [(name, "".join(c for c, k in zip(s, keep) if k)) for name, s in rows]
    new_parts, at = [], 1
    for l, a, b in parts:
        w = sum(keep[a - 1:b])
        if w:
            new_parts.append((l, at, at + w - 1))
            at += w
    return new_rows, new_parts, n - sum(keep)


def fasta_text(rows) -> str:
    return "".join(f">{n}\n" + "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n" for n, s in rows)


def program_version(exe: str, arg: str, pattern: str) -> str:
    try:
        out = subprocess.run([exe, arg], capture_output=True, text=True, timeout=60)
        m = re.search(pattern, out.stdout + out.stderr)
        return m.group(1) if m else ""
    except OSError:
        return ""


def _run(cmd: list[str], cwd: Path, log: Path) -> None:
    with open(log, "a") as fh:
        fh.write("$ " + " ".join(cmd) + "\n")
        fh.flush()
        p = subprocess.run(cmd, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT)
    if p.returncode:
        tail = log.read_text(errors="replace").splitlines()[-15:]
        raise JobError(f"{Path(cmd[0]).name} stopped with an error: " + " | ".join(tail)[-1500:])


def _parse(newick: str):
    """Newick -> nested lists of tip names (enough to read tips and groups; lengths and labels are skipped)."""
    s, i = newick.strip(), 0

    def node():
        nonlocal i
        if s[i] == "(":
            i += 1
            kids = [node()]
            while s[i] == ",":
                i += 1
                kids.append(node())
            i += 1                                   # ')'
            while i < len(s) and s[i] not in ",);":   # support label and length
                i += 1
            return kids
        j = i
        while s[i] not in ":,);":
            i += 1
        name = s[j:i].strip()
        while i < len(s) and s[i] not in ",);":
            i += 1
        return name
    return node()


def _tips(n) -> list[str]:
    return [n] if isinstance(n, str) else [t for c in n for t in _tips(c)]


def _leaves(newick: str) -> list[str]:
    return _tips(_parse(newick))


def _clades(newick: str) -> list[set]:
    out = []

    def walk(n):
        if isinstance(n, list):
            out.append(set(_tips(n)))
            for c in n:
                walk(c)
    walk(_parse(newick))
    return out


def run_rebuild(job: dict, bundle: dict, out: Path, *, threads: int = 4, bin_dir: str = "",
                progress=lambda text: None) -> dict:
    if job.get("contract") != JOB_CONTRACT:
        raise JobError(f"not a rebuild job ({job.get('contract')})")
    started = _now()
    t0 = time.time()
    out.mkdir(parents=True, exist_ok=True)
    log = out / "rebuild.log"
    search = search_path(bin_dir)
    iqtree = shutil.which("iqtree3", path=search) or shutil.which("iqtree2", path=search)
    trimal = shutil.which("trimal", path=search)
    if not iqtree:
        raise JobError("IQ-TREE (iqtree3) not found; run scripts/setup_mac.sh")

    ids = [t[0] for t in bundle["tips"]]
    drop = set(job.get("drop") or [])
    unknown = sorted(drop - set(ids))
    if unknown:
        raise JobError(f"{len(unknown)} tip(s) of this version are not on the tree file (e.g. {', '.join(unknown[:3])})")
    keep = [i for i in ids if i not in drop]
    if len(keep) < MIN_TIPS:
        raise JobError(f"keep at least {MIN_TIPS} tips to rebuild")
    master_og = [str(o).removeprefix("genbank:") for o in bundle.get("outgroups") or []]
    own_og = [t for t in job.get("outgroup") or [] if t in keep]
    og = own_og or [t for t in master_og if t in keep]
    warnings: list[str] = []
    if job.get("outgroup") and len(own_og) < len(job["outgroup"]):
        warnings.append("Some outgroup tips were left out of the version, so they could not root it.")
    if not og:
        warnings.append("None of the outgroup tips are in this version, so the tree is drawn with IQ-TREE's default "
                        "root (the first tip): choose an outgroup in your version.")

    multi = len(bundle.get("loci") or []) > 1
    rows_all = dict(read_alignment(bundle))
    missing = [t for t in keep if t not in rows_all]
    if missing:
        raise JobError(f"the alignment lacks {len(missing)} kept tip(s) (e.g. {', '.join(missing[:3])})")
    rows = [(t, rows_all[t]) for t in keep]
    parts = locus_ranges(bundle) if multi else []
    rows, parts, removed = drop_gap_columns(rows, parts)
    if multi and len(parts) < len(bundle.get("loci") or []):
        gone = [l for l in bundle["loci"] if l not in [p[0] for p in parts]]
        warnings.append(f"No kept tip has {', '.join(gone)}, so that locus is left out.")
    sub = out / "subset.fasta"
    sub.write_text(fasta_text(rows))
    progress(f"{len(keep)} tips kept; {removed:,} empty columns removed")

    commands, steps = [], []
    analysed = sub
    trim_text = ""
    if not multi:
        if not trimal:
            raise JobError("trimAl not found; run scripts/setup_mac.sh")
        cmd = [trimal, "-in", sub.name, "-out", "subset.trimmed.fasta", "-gappyout"]
        _run(cmd, out, log)
        commands.append("trimal -in subset.fasta -out subset.trimmed.fasta -gappyout")
        analysed = out / "subset.trimmed.fasta"
        trimmed = []
        name, buf = None, []
        for line in analysed.read_text().splitlines():
            if line.startswith(">"):
                if name:
                    trimmed.append((name, "".join(buf)))
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
        if name:
            trimmed.append((name, "".join(buf)))
        trim_text = f" trimAl kept {len(trimmed[0][1]):,} of {len(rows[0][1]):,} columns."
        rows = trimmed
        analysed.write_text(fasta_text(rows))     # one layout, so the fingerprint is stable

    prefix = "rebuild"
    cmd = [iqtree, "-s", analysed.name, "-m", "MFP", "-B", "1000", "-alrt", "1000", "-T", str(threads),
           "-seed", str(SEED), "--prefix", prefix, "-redo"]
    if multi:
        pfile = out / "partitions.nex"
        pfile.write_text("#nexus\nbegin sets;\n" + "".join(f"  charset {l} = {a}-{b};\n" for l, a, b in parts) + "end;\n")
        cmd += ["-p", pfile.name]
    if og:
        cmd += ["-o", ",".join(og)]
    progress(f"IQ-TREE started on {len(keep)} tips, {len(rows[0][1]):,} columns")
    _run(cmd, out, log)
    commands.append(" ".join(Path(c).name if "/" in c else c for c in cmd))
    newick = (out / f"{prefix}.treefile").read_text().strip()
    report = (out / f"{prefix}.iqtree").read_text(errors="replace")
    m = re.search(r"Best-fit model according to BIC:\s*(\S+)", report)
    model = m.group(1) if m else ""
    if multi:
        best = out / f"{prefix}.best_scheme.nex"
        if best.exists():
            ms = re.findall(r"^\s*(\S+)\s*:\s*([^,;]+)", best.read_text().split("charpartition", 1)[-1], re.M)
            if ms:
                model = "partitioned: " + ", ".join(f"{p} {mod.strip()}" for mod, p in ms)
    model = model or "see rebuild.iqtree"
    m = re.search(r"Log-likelihood of the tree:\s*(-?[\d.]+)", report)
    lnl = float(m.group(1)) if m else None
    tips_on = _leaves(newick)
    if sorted(tips_on) != sorted(keep):
        raise JobError("IQ-TREE's tree does not hold exactly the kept tips")
    if og and len(og) > 1 and set(og) not in _clades(newick) and set(keep) - set(og) not in _clades(newick):
        warnings.append("Your outgroup is not one group on the rebuilt tree; IQ-TREE rooted it on the first outgroup tip.")

    iq_v = program_version(iqtree, "--version", r"IQ-TREE (?:multicore )?version (\S+)")
    tr_v = program_version(trimal, "--version", r"trimAl (v\S+)") if trimal and not multi else ""
    master_steps = (bundle.get("methods") or {}).get("steps") or []
    for s in master_steps:
        title = s.get("title", "")
        # Up to the alignment: an ITS tree is trimmed again below (its alignment is from before trimming).
        if title.startswith(("Build the tree", "How many loci")) or (not multi and title.startswith("Trim")):
            break
        steps.append({k: s[k] for k in ("title", "text", "program", "version", "cite") if k in s})
    n_master = len(ids)
    steps.append(dict(title="Keep the tips of this version",
                      text=f"{len(keep):,} of the master tree's {n_master:,} tips were kept, as chosen in the version "
                           f"\"{job['version'].get('name', '')}\". Their rows were taken from the master alignment "
                           f"({'the trimmed, joined loci' if multi else 'MAFFT, before trimming'}); the sequences were "
                           f"not aligned again. {removed:,} columns that were gaps in every kept row were removed.",
                      cite=[]))
    if not multi:
        steps.append(dict(title="Trim", program="trimAl", version=tr_v,
                          text="-gappyout, as for the master tree." + trim_text, cite=cites("trimAl")))
    steps.append(dict(title="Build the tree", program="IQ-TREE", version=iq_v,
                      text=("Maximum likelihood with a model per partition (" + ", ".join(f"{l} {b - a + 1:,} columns" for l, a, b in parts)
                            + "; ModelFinder, partitions that fit the same model merged, branch lengths linked in proportion): "
                            if multi else "Maximum likelihood; model chosen by ModelFinder (BIC): ")
                           + f"{model.removeprefix('partitioned: ')}. Support: SH-aLRT (1000 replicates) / ultrafast bootstrap "
                           f"(1000 replicates). Rooted on {len(og)} outgroup tip{'' if len(og) == 1 else 's'}"
                           + (" chosen for this version" if own_og else " of the master tree") + f". Random seed {SEED}.",
                      cite=cites("IQ-TREE", "ModelFinder", *(("partitions",) if multi else ()), "UFBoot", "SH-aLRT")))
    text = analysed.read_text()
    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, mtime=0, compresslevel=9) as gz:
        gz.write(text.encode())
    credits = [f"IQ-TREE {iq_v} ({CITE['IQ-TREE'][0]})", f"ModelFinder ({CITE['ModelFinder'][0]})",
               f"UFBoot ({CITE['UFBoot'][0]})", f"SH-aLRT ({CITE['SH-aLRT'][0]})"]
    if multi:
        credits.append(f"Partitioned models ({CITE['partitions'][0]})")
    else:
        credits.append(f"trimAl {tr_v} ({CITE['trimAl'][0]})")
    credits.append(f"Rebuild: mycoview-placement {__version__} (https://github.com/donnbialik/mycoview-placement)")
    result = dict(
        contract=RESULT_CONTRACT,
        engine=dict(name="mycoview-placement", version=__version__),
        tree=dict(id=job["tree"]["id"], sha256=job["tree"]["sha256"]),
        version=dict(id=job["version"]["id"], state_sha256=job["version"]["state_sha256"], name=job["version"].get("name", "")),
        newick=newick, tips=len(tips_on), outgroup=og, model=model, log_likelihood=lnl,
        support=dict(what="SH-aLRT/UFBoot, 1000 replicates each, as IQ-TREE writes node labels", sh_alrt=1000, ufboot=1000),
        alignment=dict(sequences=len(rows), columns=len(rows[0][1]), sha256=hashlib.sha256(text.encode()).hexdigest(),
                       about=("the master tree's trimmed, joined loci, kept tips only, empty columns removed; one partition per locus"
                              if multi else "the master tree's MAFFT alignment, kept tips only, empty columns removed, then trimAl -gappyout"),
                       data_gz_base64=base64.b64encode(buf.getvalue()).decode()),
        methods=dict(steps=steps, commands=commands),
        credits=credits, warnings=warnings, started_at=started, finished_at=_now(),
        seconds=round(time.time() - t0, 1),
    )
    if multi:
        result["partitions"] = [list(p) for p in parts]
    (out / "result.json").write_text(json.dumps(result, indent=1) + "\n")
    return result


def main(argv: list[str] | None = None) -> int:
    import argparse
    ap = argparse.ArgumentParser(prog="mycoview-placement rebuild", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--job", required=True, help="mv-rebuild-job/1 JSON")
    ap.add_argument("--tree", required=True, help="the tree file the job names (mv-tree-review/1 JSON)")
    ap.add_argument("--out", required=True, help="folder for the work files and result.json")
    ap.add_argument("--threads", type=int, default=int(os.environ.get("MYCOVIEW_THREADS", 4)))
    ap.add_argument("--bin", default=os.environ.get("MYCOVIEW_BIN", ""))
    a = ap.parse_args(argv)
    job = json.loads(Path(a.job).read_text())
    raw = Path(a.tree).read_bytes()
    if job.get("tree", {}).get("sha256") and hashlib.sha256(raw).hexdigest() != job["tree"]["sha256"]:
        print("the tree file is not the one the job names (fingerprint differs)")
        return 1
    try:
        r = run_rebuild(job, json.loads(raw), Path(a.out), threads=a.threads, bin_dir=a.bin, progress=print)
    except JobError as e:
        print(f"rebuild failed: {e}")
        return 1
    print(f"rebuilt: {r['tips']} tips, model {r['model']}, {r['seconds']} s -> {Path(a.out) / 'result.json'}")
    return 0
