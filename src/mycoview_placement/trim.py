"""Cut each submitted sequence down to its ITS region before it is compared with anything (rules 0.7.0).

Why: the reference trees are built from the ITS region only (ITSx, scripts/build_tree.py), but a submitted
sequence can carry long stretches of the neighbouring genes. On 12 Dec 2026 a 913-base Helotiales sequence
began with 398 bases of SSU holding an insertion (likely a group I intron, common at the SSU 3' end in
Leotiomycetes). Compared whole, its best match in NCBI's curated set was 85.4%, below the family threshold,
so no tree was built; its ITS region alone matched at 94.3%.

How: ITSx with the same settings the tree builder uses (fungi, partial regions down to 50 bases). Where ITSx
finds the region, the sequence used from then on is ITS1 through ITS2 (what ITSx calls "full", or the partial
equivalent); the SSU and LSU flanks are left out. Where ITSx finds nothing, or ITSx is not installed, the
sequence is used as submitted and the result says so. Nothing inside the region is changed.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
from pathlib import Path

MIN_KEPT = 150            # a region shorter than this is not trusted; the sequence is used as submitted
REGIONS = ("SSU", "ITS1", "5.8S", "ITS2", "LSU")
_COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def _read_fasta(p: Path) -> dict:
    out, key = {}, None
    if not p.exists():
        return out
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            key = line[1:].split()[0].split("|")[0]
            out[key] = []
        elif key:
            out[key].append(line)
    return {k: "".join(v).upper() for k, v in out.items()}


def _positions(p: Path) -> dict:
    """{key: {region: (start, end)}} from ITSx's positions file (1-based, inclusive)."""
    out = {}
    if not p.exists():
        return out
    for line in open(p):
        parts = line.rstrip("\n").split("\t")
        if not parts or not parts[0]:
            continue
        regs = {}
        for f in parts[2:]:
            m = re.match(r"\s*(SSU|ITS1|5\.8S|ITS2|LSU):\s*(\d+)-(\d+)", f)
            if m:
                regs[m.group(1)] = (int(m.group(2)), int(m.group(3)))
        out[parts[0].split("|")[0]] = regs
    return out


def describe(info: dict) -> str:
    """The trimming of one sequence, in words for its evidence."""
    n = info["length"]
    if not info.get("trimmed"):
        return (f"Used as submitted ({n} bases): {info['why']}." if info.get("why")
                else f"Used as submitted ({n} bases).")
    regs = info.get("regions") or {}
    found = ", ".join(f"{r} {a}-{b}" for r in REGIONS if r in regs for a, b in [regs[r]])
    cut = []
    for r in ("SSU", "LSU"):
        if r in regs:
            a, b = regs[r]
            cut.append(f"{b - a + 1} bases of {r}")
    return (f"ITSx found {found} (of {n} bases). The {info['kept']} bases from ITS1 to ITS2 were compared, as "
            f"the reference trees are built from that region" + (f"; {' and '.join(cut)} were left out" if cut else "")
            + ". Flanking genes can hold insertions the references lack (e.g. SSU introns), which would lower "
            "the identity to every reference.")


def trim_queries(seqs: dict, workdir: Path, search: str, threads: int = 2) -> tuple[dict, dict]:
    """({key: sequence to use}, {key: info}) for {key: submitted sequence}. Never raises: if ITSx is missing
    or fails, every sequence is used as submitted and its info says why."""
    info = {k: dict(length=len(s), trimmed=False, why="") for k, s in seqs.items()}
    itsx = shutil.which("ITSx", path=search)
    if not itsx:
        for v in info.values():
            v["why"] = "ITSx is not installed on the analysis computer, so the ITS region was not cut out"
        return dict(seqs), info
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    fa = workdir / "submitted.fasta"
    fa.write_text("".join(f">q{k}\n{s}\n" for k, s in seqs.items()))
    try:
        with open(workdir / "itsx.log", "w") as log:
            subprocess.run([itsx, "-i", str(fa), "-o", str(workdir / "itsx"), "-t", "F", "--cpu", str(threads),
                            "--preserve", "T", "--partial", "50", "--save_regions", "none", "--graphical", "F"],
                           stdout=log, stderr=subprocess.STDOUT, check=True, timeout=900,
                           env={**os.environ, "PATH": search})
    except (subprocess.SubprocessError, OSError) as e:
        for v in info.values():
            v["why"] = f"ITSx did not run ({str(e)[:200]}), so the ITS region was not cut out"
        return dict(seqs), info
    region = _read_fasta(workdir / "itsx.full_and_partial.fasta")
    pos = _positions(workdir / "itsx.positions.txt")
    out = {}
    for k, s in seqs.items():
        r = region.get(f"q{k}", "")
        rc = s.translate(_COMP)[::-1]
        if not r:
            info[k]["why"] = "ITSx did not find the ITS region in it"
            out[k] = s
        elif len(r) < MIN_KEPT:
            info[k]["why"] = f"the ITS region ITSx found is only {len(r)} bases, too short to rely on"
            out[k] = s
        elif r not in s and r not in rc:
            info[k]["why"] = "ITSx's region is not a plain stretch of the submitted sequence"
            out[k] = s
        elif len(r) == len(s):
            info[k]["why"] = "it is the ITS region already, with no flanking genes"
            out[k] = s
        else:
            out[k] = r
            info[k].update(trimmed=True, kept=len(r), regions=pos.get(f"q{k}", {}))
    return out, info
