#!/usr/bin/env python3
"""Build a genus's ITS reference tree from its refset.tsv.

Steps (each is explained for learners in reference-data/clitocybula/tree/README.md;
settings that differ between genera come from reference-data/<genus>/genus.json):

1. Cut out the ITS region (ITS1 + 5.8S + ITS2) with ITSx, so that every sequence
   covers the same stretch of DNA and the bits of SSU/LSU at the ends are dropped.
2. Drop sequences that cover less than 80% of the region, or that have more than
   1% ambiguous bases (spec, "Curation").
3. Keep one sequence per specimen (spec, "Collapse identical sequences from the
   same collection; keep one per specimen"). With "share_identical_tips" in genus.json,
   sequences with the same name and identical ITS also share one tip (identical_copies.tsv).
4. Drop rows listed in tree_exclusions.tsv (curator decisions, each with a reason).
5. Align with MAFFT (L-INS-i), trim with trimAl (-gappyout), infer with IQ-TREE
   (ModelFinder, 1,000 SH-aLRT and 1,000 UFBoot replicates), root on the outgroup.

Needs ITSx, mafft, trimal and iqtree3 on PATH (versions are written to
build_info.json). Standard library only otherwise.

    python scripts/build_tree.py --genus clitocybula --threads 4
    python scripts/build_tree.py --genus clitocybula --outgroup genbank:EU623712.1 --out /tmp/roottest
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mycoview_placement.genus import load_genus, tip_label as label  # noqa: E402
MIN_COVERAGE = 0.80
MAX_AMBIGUOUS = 0.01
PROV_RANK = {"type": 0, "published": 1, "expert_vouchered": 2, "specialist_unvouchered": 2.5, "expert_unvouchered": 3,
             "sequence_derived": 4, "unknown": 5}


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fasta(path):
    seqs, key = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            key = line[1:].split("|")[0].split()[0]
            seqs[key] = []
        elif key:
            seqs[key].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def run(cmd, log, **kw):
    log.write("$ " + " ".join(map(str, cmd)) + "\n")
    log.flush()
    return subprocess.run(cmd, check=True, stdout=kw.pop("stdout", log), stderr=log, **kw)


def version(cmd):
    try:
        p = subprocess.run(cmd, capture_output=True, text=True)
        out = (p.stdout + p.stderr).strip().splitlines()
        hit = [l.strip() for l in out if l.strip().startswith("Version:")]
        if hit:
            return hit[0]
        return next((l.strip() for l in out if re.search(r"\d+\.\d+", l)), out[0] if out else "?")
    except FileNotFoundError:
        return "not found"


def itsx_cut(by_label, raw, work, itsx_args, a, log):
    """ITSx's full_and_partial and full regions, by label. With --itsx-cache, results are kept per distinct
    sequence (keyed by the sequence, the ITSx version and its settings) and only new sequences are run."""
    seq_of = {lab: r["sequence"].upper().replace("U", "T") for lab, r in by_label.items()}
    cache = Path(a.itsx_cache) if a.itsx_cache else None
    store = {}
    if cache:
        ver = version(["ITSx", "--help"]).replace("Version:", "").strip()
        key = hashlib.sha256(json.dumps([ver, itsx_args]).encode()).hexdigest()[:12]
        cfile = cache / f"itsx_{key}.json.gz"
        if cfile.exists():
            try:
                store = json.loads(gzip.decompress(cfile.read_bytes()))
            except (OSError, ValueError):
                store = {}
    h = {lab: hashlib.sha256(sq.encode()).hexdigest() for lab, sq in seq_of.items()}
    todo = [lab for lab in by_label if h[lab] not in store]
    its, full = {}, {}
    if todo:
        raw = work / "itsx_input.fasta" if cache else raw     # input.fasta keeps every sequence
        with open(raw, "w") as fh:
            for lab in todo:
                fh.write(f">{lab}\n{seq_of[lab]}\n")
        run(["ITSx", "-i", raw, "-o", work / "itsx", "--cpu", a.threads] + itsx_args, log)
        fp = read_fasta(work / "itsx.full_and_partial.fasta") if (work / "itsx.full_and_partial.fasta").exists() else {}
        fu = read_fasta(work / "itsx.full.fasta") if (work / "itsx.full.fasta").exists() else {}
        for lab in todo:
            store[h[lab]] = [fp.get(lab), fu.get(lab)]
    for lab in by_label:
        p, f = store[h[lab]]
        if p is not None:
            its[lab] = p
        if f is not None:
            full[lab] = f
    log.write(f"ITSx: {len(todo)} of {len(by_label)} sequences run"
              + (f"; {len(by_label) - len(todo)} from the saved results in {cache}" if cache else "") + "\n")
    if cache:
        try:
            cache.mkdir(parents=True, exist_ok=True)
            tmp = cfile.with_suffix(".tmp")
            tmp.write_bytes(gzip.compress(json.dumps(store, separators=(",", ":")).encode(), mtime=0))
            tmp.replace(cfile)
        except OSError:
            pass
    return its, full


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", default="clitocybula", help="folder under reference-data (default clitocybula)")
    ap.add_argument("--refset")
    ap.add_argument("--outgroups-file")
    ap.add_argument("--outgroup", action="append",
                    help="seq_id of an outgroup row (repeatable; default: genus.json)")
    ap.add_argument("--exclusions")
    ap.add_argument("--outside", help="rows kept in the tree as neighbours but marked as not this genus "
                                      "(default: genus.json outside_file)")
    ap.add_argument("--neighbours", action="append",
                    help="TSV(s) in refset format with other genera to include as labelled neighbours "
                         "(default: genus.json neighbour_files); pass --no-neighbours to leave out")
    ap.add_argument("--no-neighbours", action="store_true")
    ap.add_argument("--out")
    ap.add_argument("--threads", default="4")
    ap.add_argument("--seed", default="20261206")
    ap.add_argument("--ufboot-max", type=int, default=1000,
                    help="most UFBoot rounds while support values settle (IQ-TREE -nm; default 1000)")
    ap.add_argument("--fast", action="store_true", help="exploratory: skip UFBoot/SH-aLRT")
    ap.add_argument("--itsx-cache", default="",
                    help="folder of saved ITSx results, one per distinct sequence (on-the-fly sets, engine 0.17.2); "
                         "only sequences not in it go to ITSx. ITSx cuts each sequence on its own, so the result "
                         "is the same as running ITSx on all of them")
    a = ap.parse_args()
    G = load_genus(a.genus)
    DATA = G.dir
    a.refset = a.refset or DATA / "refset.tsv"
    a.outgroups_file = a.outgroups_file or DATA / "outgroup_candidates.tsv"
    a.exclusions = a.exclusions or DATA / "tree_exclusions.tsv"
    a.outside = a.outside or (DATA / G.outside_file if G.outside_file else DATA / "outside_genus.tsv")
    a.out = a.out or DATA / "tree"
    outgroups = a.outgroup or G.outgroup
    if not outgroups:
        sys.exit(f"no outgroup: set \"outgroup\" in {DATA / 'genus.json'} or pass --outgroup")
    a.neighbours = [] if a.no_neighbours else (a.neighbours or G.neighbour_paths())

    out = Path(a.out)
    work = out / "work"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    log = open(out / "build.log", "w")

    refs = read_tsv(a.refset)
    og_rows = {r["seq_id"]: r for r in read_tsv(a.outgroups_file)}
    missing = [o for o in outgroups if o not in og_rows]
    if missing:
        sys.exit(f"outgroup not in {a.outgroups_file}: {missing}")
    rows = refs + [dict(og_rows[o], provenance="type" if "TYPE MATERIAL" in og_rows[o]["note"] else "unknown")
                   for o in outgroups]
    neighbour_ids = set()
    for nf in a.neighbours:
        for r in read_tsv(nf):
            neighbour_ids.add(r["seq_id"])
            rows.append(r)
    by_label = {}
    for r in rows:
        lab = label(r["seq_id"])
        assert lab not in by_label, f"duplicate label {lab}"
        by_label[lab] = r

    decisions = []  # one line per input row: kept or why dropped

    # 1. ITSx
    raw = work / "input.fasta"
    with open(raw, "w") as fh:
        for lab, r in by_label.items():
            fh.write(f">{lab}\n{r['sequence'].upper().replace('U', 'T')}\n")
    itsx_args = ["-t", "F", "--preserve", "T", "--partial", "50", "--save_regions", "all"]
    its, full = itsx_cut(by_label, raw, work, itsx_args, a, log)
    region_len = statistics.median(len(s) for k, s in full.items() if by_label[k]["seq_id"] not in outgroups)

    # 2. coverage and ambiguity
    passed = {}
    for lab, r in by_label.items():
        s = its.get(lab)
        if s is None:
            decisions.append((r, "dropped", "ITSx did not find both ITS1 and ITS2 (partial sequence)"))
            continue
        cov = len(s) / region_len
        amb = sum(c not in "ACGT" for c in s) / len(s)
        if r["seq_id"] in outgroups:
            passed[lab] = s
        elif cov < MIN_COVERAGE:
            decisions.append((r, "dropped", f"covers {cov:.1%} of the ITS region (< 80%)"))
        elif amb > MAX_AMBIGUOUS:
            decisions.append((r, "dropped", f"{amb:.1%} ambiguous bases (> 1%)"))
        else:
            passed[lab] = s

    # 3. curator exclusions
    excl = {}
    if Path(a.exclusions).exists():
        excl = {e["seq_id"]: e for e in read_tsv(a.exclusions)}
    for lab in list(passed):
        r = by_label[lab]
        if r["seq_id"] in excl and r["seq_id"] not in outgroups:
            e = excl[r["seq_id"]]
            decisions.append((r, "excluded", f"{e['reason']} (decided by {e['decided_by']})"))
            del passed[lab]

    # 4. one per specimen. The same voucher is often written differently on different records
    # ("TENN59432" and "TFB11487/TENN59432"; "A.Voltic 1" and "Avoltic1"), so specimens are
    # compared on their voucher parts: same specimen if one record's parts are all among the
    # other's. Records that share one part but disagree on another (e.g. two collector numbers
    # with one herbarium number) are left apart, since the records themselves conflict.
    def spec_parts(s):
        parts = [p for p in re.split(r"[/;,]", s or "") if p.strip()]
        if not parts or any(not (re.search(r"[A-Za-z]", p) and re.search(r"\d", p)) for p in parts):
            parts = [s or ""]          # a part without letters and digits (e.g. "2017/00898"): keep whole
        return frozenset("".join(x.upper() if x.isalpha() else x.lstrip("0") or "0"
                                 for x in re.findall(r"[A-Za-z]+|\d+", p)) for p in parts) - {""}
    groups, keys = {}, []
    for lab in passed:
        r = by_label[lab]
        parts = spec_parts(r["specimen"]) if r["specimen"] else frozenset()
        home = next((k for k, kp in keys if parts and (parts <= kp or kp <= parts)), None)
        if home is None:
            home = r["specimen"] or r["seq_id"]
            if parts:
                keys.append((home, parts))
        groups.setdefault(home, []).append(lab)
    keep = []
    for spec, labs in groups.items():
        labs.sort(key=lambda l: (PROV_RANK.get(by_label[l]["provenance"], 9), -len(passed[l]), l))
        keep.append(labs[0])
        for l in labs[1:]:
            same = "identical" if passed[l] == passed[labs[0]] else "different"
            decisions.append((by_label[l], "collapsed",
                              f"same specimen {spec} as {by_label[labs[0]]['seq_id']} ({same} ITS)"))
    # 4b. identical copies share a tip (genus.json "share_identical_tips"; Pluteus, Donn 2026-12-08):
    #     sequences with the same name and exactly the same ITS add nothing to the tree's shape, so
    #     only the best-documented one becomes a tip. The others are listed in identical_copies.tsv
    #     with the tip that stands for them, and placement results name them as copies of that tip.
    copies = []
    if G.share_identical_tips:
        # "identical" = same length, every position agreeing, an ambiguity code agreeing with the bases it
        # allows (Y with C), as adjusted identity scores it (rules 0.10.0; the three Ramaria sp. 'PNW10'
        # records differ only at Y/C and had stayed three tips). Records are grouped with the first group
        # whose first record they match, best-documented and least ambiguous first.
        from mycoview_placement.identity import same_sequence
        groups_by = {}
        order = sorted((l for l in keep if by_label[l]["seq_id"] not in outgroups),
                       key=lambda l: (PROV_RANK.get(by_label[l]["provenance"], 9),
                                      sum(c not in "ACGT" for c in passed[l]), l))
        for lab in order:
            r = by_label[lab]
            # neighbours share tips too (an on-the-fly tree's neighbour genera can hold many copies); the
            # key holds the role, so a neighbour and an ingroup record never share a tip
            bucket = groups_by.setdefault((r["seq_id"] in neighbour_ids, r["name"]), [])
            home = next((g for g in bucket if same_sequence(passed[g[0]], passed[lab])), None)
            if home is None:
                bucket.append([lab])
            else:
                home.append(lab)
        same = {(k, i): labs for k, b in groups_by.items() for i, labs in enumerate(b)}
        dropped_copies = set()
        for _k, labs in same.items():
            if len(labs) < 2:
                continue
            for l in labs[1:]:
                dropped_copies.add(l)
                copies.append((l, labs[0]))
                decisions.append((by_label[l], "collapsed",
                                  f"identical ITS{'' if passed[l] == passed[labs[0]] else ' (differing only at ambiguity codes)'} and same name as {by_label[labs[0]]['seq_id']} (shares its tip)"))
        keep = [l for l in keep if l not in dropped_copies]
    for lab in keep:
        decisions.append((by_label[lab], "kept", ""))
    keep.sort(key=lambda l: (by_label[l]["seq_id"] not in outgroups, l))

    with open(out / "tree_input_log.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["seq_id", "tip_label", "name", "provenance", "specimen", "its_length", "status", "reason"])
        for r, status, why in sorted(decisions, key=lambda d: (d[1] != "kept", d[0]["seq_id"])):
            lab = label(r["seq_id"])
            w.writerow([r["seq_id"], lab, r["name"], r["provenance"], r["specimen"],
                        len(its[lab]) if lab in its else "", status, why])

    with open(out / "identical_copies.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["tip_label", "seq_id", "name", "provenance", "specimen", "source_url", "copy_of_tip"])
        for l, tip in sorted(copies):
            r = by_label[l]
            w.writerow([l, r["seq_id"], r["name"], r["provenance"], r["specimen"], r["source_url"], tip])

    its_fa = out / "its.fasta"
    with open(its_fa, "w") as fh:
        for lab in keep:
            fh.write(f">{lab}\n{passed[lab]}\n")

    # 5. align, trim, infer
    aln = out / "alignment.fasta"
    with open(aln, "w") as fh:
        # --threadit 0: the refinement rounds run on one thread, so the same input always gives the
        # same alignment (with threaded refinement MAFFT's result depends on thread timing)
        strategy = {"localpair": ["--localpair", "--maxiterate", "1000"],   # L-INS-i (default)
                    "auto": ["--auto"]}[G.mafft_strategy]                 # MAFFT picks by data size
        run(["mafft", *strategy, "--thread", a.threads, "--threadit", "0", "--reorder", its_fa],
            log, stdout=fh)
    trimmed = out / "alignment.trimmed.fasta"
    run(["trimal", "-in", aln, "-out", trimmed, "-gappyout", "-colnumbering"], log,
        stdout=open(work / "trimal_columns.txt", "w"))
    og_labels = [label(o) for o in outgroups]
    # genus.json "root_with_outside": rows of the outside file that belong to the outgroup's genus (Panaeolus:
    # North American "Panaeolus sp." records that sit in the Staktophyllus clade) root the tree together with the
    # outgroup, so the root falls between the two genera and not inside the outgroup genus
    if G.root_with_outside and Path(a.outside).exists():
        tip_set = set(keep)
        og_labels += [label(e["seq_id"]) for e in read_tsv(a.outside)
                      if e.get("root") == "yes" and label(e["seq_id"]) in tip_set]
    prefix = out / "tree"
    # model: ModelFinder (MFP) unless genus.json fixes one (Pluteus: GTR+G, as Justo et al. 2011)
    cmd = ["iqtree3", "-s", trimmed, "-m", G.tree_model or "MFP", "-o", ",".join(og_labels), "-T", a.threads,
           "--seed", a.seed, "--prefix", prefix, "-redo"]
    if not a.fast:
        # --ufboot-max: how many rounds IQ-TREE may run while the support values settle (its default
        # is 1,000). Whether they settled is recorded in build_info.json as ufboot_converged.
        cmd += ["-B", "1000", "-alrt", "1000", "-nm", str(a.ufboot_max)]
    run(cmd, log)

    # tip table: what each tip is and whether it counts as this genus
    outside = {e["seq_id"]: e for e in read_tsv(a.outside)} if Path(a.outside).exists() else {}
    with open(out / "tips.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["tip_label", "seq_id", "name", "provenance", "specimen", "role", "role_reason", "source_url"])
        for lab in keep:
            r = by_label[lab]
            if r["seq_id"] in outgroups:
                role, why = "outgroup", "root of the tree"
            elif r["seq_id"] in neighbour_ids:
                role, why = G.neighbour_role, "other genus, added to test placements"
            elif r["seq_id"] in outside:
                e = outside[r["seq_id"]]
                role, why = G.neighbour_role, f"{e['reason']} (decided by {e['decided_by']})"
            else:
                role, why = "ingroup", ""
            w.writerow([lab, r["seq_id"], r["name"], r["provenance"], r["specimen"], role, why, r["source_url"]])
    # same tree with readable tip names, for viewing (FigTree, iTOL)
    nwk = open(f"{prefix}.treefile").read()
    def readable(m):
        r = by_label[m.group(1)]
        nm = re.sub(r"[^A-Za-z0-9.'-]+", "_", r["name"]).replace("'", "")
        tag = {"outgroup": "OUTGROUP_"}.get("outgroup" if r["seq_id"] in outgroups else "", "")
        tag = tag or (G.tip_tag if r["seq_id"] in outside or r["seq_id"] in neighbour_ids else "")
        return f"{tag}{nm}|{m.group(1)}|{r['provenance']}"
    named = re.sub(r"(?<=[(,])([A-Za-z0-9._-]+)(?=:)", lambda m: readable(m) if m.group(1) in by_label else m.group(1), nwk)
    open(out / "tree.named.treefile", "w").write(named)

    aln_seqs = read_fasta(aln)
    trim_seqs = read_fasta(trimmed)
    iq = open(f"{prefix}.iqtree").read()
    model = (re.search(r"Best-fit model according to BIC:\s*(\S+)", iq)
             or re.search(r"Model of substitution:\s*(\S+)", iq))
    info = {
        "built": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "genus": G.name,
        "refset_rows": len(refs),
        "outgroups": outgroups,
        "neighbour_files": [os.path.relpath(Path(n).resolve(), ROOT) for n in a.neighbours],
        "its_region_median_length": region_len,
        "tips": len(keep),
        "dropped": sum(d[1] == "dropped" for d in decisions),
        "excluded": sum(d[1] == "excluded" for d in decisions),
        "collapsed": sum(d[1] == "collapsed" for d in decisions),
        "identical_copies_sharing_a_tip": len(copies),
        "mafft_strategy": G.mafft_strategy,
        "alignment_columns": len(next(iter(aln_seqs.values()))),
        "trimmed_columns": len(next(iter(trim_seqs.values()))),
        "best_model_bic": model.group(1) if model else None,
        "model_chosen_by": f"genus.json tree_model ({G.tree_model})" if G.tree_model else "ModelFinder (BIC)",
        "ufboot_converged": None if a.fast else "did not converge" not in open(f"{prefix}.log").read(),
        "seed": a.seed,
        "programs": {
            "ITSx": version(["ITSx", "--help"]).replace("Version:", "").strip(),
            "HMMER": version(["hmmscan", "-h"]),
            "MAFFT": version(["mafft", "--version"]),
            "trimAl": version(["trimal", "--version"]),
            "IQ-TREE": version(["iqtree3", "--version"]),
        },
        "commands": "see build.log",
    }
    json.dump(info, open(out / "build_info.json", "w"), indent=2)
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()
