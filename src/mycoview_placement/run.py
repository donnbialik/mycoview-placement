"""One command from sequences to the full verdict: `mycoview-placement run`.

    mycoview-placement run my.fasta --out results/run1                       # the tool decides the genus
    mycoview-placement run my.fasta --genus Clitocybula --out results/run1
    mycoview-placement run job.json --out results/run1          # an mv-placement-job/1 from the website

Steps, each explained for learners in docs/reading-a-result.md:
  0. Finding the group (orient.py): adjusted identity to NCBI's curated fungal ITS set names the
     family and genus the closest matches agree on (Vu et al. 2019 thresholds).
  1. Genus check: adjusted identity of each sequence to every genus the tool has built
     (scripts/find_genus.py). With a chosen genus, that tree is used; without one (automatic), each
     sequence goes to the tree that fits it (choose_tree), or to none, with a result saying where it belongs.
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
from . import orient as orient_mod
from . import excerpt as excerpt_mod
from . import RULES_VERSION, ondemand
from . import membership as membership_mod
from . import trim as trim_mod
from .result import (CITATIONS, JOB_CONTRACT, _link, build_result, check_result, dumps, merge_results,
                     walkthrough)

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


def refseq_aliases() -> dict:
    """Accession (no version) -> the other accessions of the same record: a RefSeq copy (NR_...) and the GenBank
    record(s) NCBI says it is identical to, both ways (reference-data/orientation/refseq_sources.tsv.gz)."""
    path = orient_mod.DB_DIR / "refseq_sources.tsv.gz"
    out: dict[str, set] = {}
    if not path.exists():
        return out
    import gzip
    with gzip.open(path, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            nr = r["refseq"].split(".")[0].upper()
            for src in filter(None, r["source"].split(",")):
                g = src.split(".")[0].upper()
                out.setdefault(nr, set()).add(g)
                out.setdefault(g, set()).add(nr)
    return out


def same_records(job: dict, G) -> dict:
    """label -> (tip, how) for submitted sequences that are themselves references of the tree.

    A record already in the tree would otherwise be compared with itself (100% to its own copy). It is
    recognised by its GenBank/UNITE accession or iNaturalist number in the label, or, for a one-sequence
    job, in the title; a RefSeq copy (NR_...) and the GenBank record it was copied from count as the same
    record. The reference must also be at least 99% identical, so a typo can't hide another record."""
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
    by_acc, by_inat, alias_of = {}, {}, {}
    aliases = refseq_aliases()
    for t in tips:
        acc = t["seq_id"].split(":", 1)[-1].split(".")[0].upper()
        by_acc[acc] = t["tip_label"]
        for other in aliases.get(acc, ()):
            by_acc.setdefault(other, t["tip_label"])
            alias_of[other] = acc
        for m in re.finditer(r"inat[:_](\d+)", t["seq_id"] + " " + t["specimen"] + " " + t["tip_label"], re.I):
            by_inat[m.group(1)] = t["tip_label"]
    # records that share a tip as identical copies (genus.json share_identical_tips): matched the same way,
    # compared with the tip's ITS; hiding one takes it off the tip's copies (place_queries --hide)
    copies = G.path("tree", "identical_copies.tsv")
    for c in (read_tsv(copies) if copies.exists() else []):
        lab, tip = c["tip_label"], c["copy_of_tip"]
        if tip not in its:
            continue
        its[lab] = its[tip]
        acc = c["seq_id"].split(":", 1)[-1].split(".")[0].upper()
        by_acc.setdefault(acc, lab)
        for other in aliases.get(acc, ()):
            by_acc.setdefault(other, lab)
            alias_of.setdefault(other, acc)
        for m in re.finditer(r"inat[:_](\d+)", c["seq_id"] + " " + c["specimen"] + " " + lab, re.I):
            by_inat.setdefault(m.group(1), lab)
    out = {}
    qs = job["queries"]
    for q in qs:
        text = q["label"] + (" " + (job.get("title") or "") if len(qs) == 1 else "")
        cands = []
        for m in ACCESSION.finditer(text):
            a = m.group(1).upper()
            if a in by_acc:
                how = f"accession {m.group(1)}" + (f", a copy of {alias_of[a]} (NCBI RefSeq)" if a in alias_of else "")
                cands.append((by_acc[a], how))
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


AUTO_WORDS = ("", "auto", "automatic")


def is_auto(job: dict) -> bool:
    return str(job.get("genus") or "").strip().lower() in AUTO_WORDS


def built_genera() -> dict:
    """genus name -> slug, for every genus with a built tree."""
    return {load_genus(s).name: s for s in list_genera() if load_genus(s).path("tree", "tips.tsv").exists()}


def choose_tree(screen_row: dict, orientation: dict | None, built: dict) -> tuple[str, str]:
    """(slug or '', why) for one sequence in automatic mode.

    1. NCBI's curated set names a genus that has a built tree: that tree.
    2. NCBI's curated set names a genus with no tree, and its match is closer than any built genus's own
       references (labelled neighbours don't count: they are other genera): no tree (the sequence belongs
       elsewhere; the genus is logged as wanted).
    3. Otherwise the built tree the genus check found (its labelled neighbours are there to judge
       membership), if any reference in it is within the check's floor, and the membership check
       (membership.py, rules 0.13.0) finds nothing that puts the sequence outside that genus.
    4. Otherwise no tree."""
    g = orient_mod.named_genus(orientation or {})
    best_orient = (orientation or {}).get("best_identity", 0.0)
    best_built = _best_built_identity(screen_row)
    if g and g in built:
        return built[g], f"NCBI's curated set names the genus {g}, which has a reference tree"
    if g and best_orient > best_built:
        return "", f"NCBI's curated set names the genus {g} ({best_orient:.1%}), which has no reference tree yet"
    if screen_row.get("tree"):
        name = load_genus(screen_row["tree"]).name
        m = membership_check(screen_row["tree"], screen_row, orientation)
        if not m["belongs"]:
            return "", (f"the closest built tree is {name}, but the sequence is not in that genus: "
                        + "; ".join(m["reasons"]))
        return screen_row["tree"], (f"closest built tree: {name} (genus check: {screen_row['candidate_genus'].split('; placing on the ')[0]})")
    return "", f"no built tree is close enough; NCBI's curated set places it in {_where(orientation or {})}"


def _where(o: dict) -> str:
    """The finest rank the orientation could name, in words."""
    for rk in ("genus", "family", "order"):
        n = ((o.get("ranks") or {}).get(rk) or {}).get("name", "")
        if n:
            closer = "" if rk == "genus" else f" (no closer rank can be named: best match {o.get('best_identity', 0):.1%})"
            return f"the {rk} {n}{closer}"
    return "a group NCBI's curated set can't name"


def best_in_genus(screen_row: dict, genus: str) -> tuple[float, str]:
    """(identity, name) of the closest reference of the genus's own, from the genus check's by_genus text."""
    for part in (screen_row.get("by_genus") or "").split(" | "):
        m = re.match(rf"{re.escape(genus)} (\d+(?:\.\d+)?)% \((.*)\)$", part.strip())
        if m:
            return float(m.group(1)) / 100, m.group(2)
    return 0.0, ""


def membership_check(slug: str, screen_row: dict, orientation: dict | None) -> dict:
    """Is the sequence in this curated genus at all (membership.py, rules 0.13.0)?"""
    ident, name = best_in_genus(screen_row, load_genus(slug).name)
    return membership_mod.check(slug, ident, name, orientation)


def _membership_evidence(m: dict, ref: str, chosen: bool = False) -> dict:
    if m["belongs"]:
        res = m["text"]
    elif chosen:
        res = (m["text"] + f" So it was not placed on the {m['genus']} tree you chose (any sequence lands "
               f"somewhere on a tree, so a verdict there would mean nothing); the tool looked for where it belongs instead.")
    else:
        res = m["text"] + f" So the {m['genus']} tree was not used."
    return dict(method=f"Is it {m['genus']} at all? (membership check: family, genus named by NCBI's curated set, known range)",
                result=res, explanation_url=_link(ref, "is-it-this-genus-at-all"))


def _best_built_identity(screen_row: dict) -> float:
    """Best identity to any built genus's own (ingroup) references, from the genus check's by_genus text."""
    vals = [float(x) for x in re.findall(r"(\d+(?:\.\d+)?)% \(", screen_row.get("by_genus", ""))]
    return max(vals) / 100 if vals else 0.0


def _orientation_evidence(o: dict, ref: str) -> dict:
    from .result import _link
    return dict(method="Finding the group: adjusted identity to NCBI's curated fungal ITS set (RefSeq)",
                result=o["summary"], explanation_url=_link(ref, "finding-the-group"))


def _orientation_nearest(o: dict, k: int = 5) -> list[dict]:
    out = []
    for h in o.get("top", [])[:k]:
        ours = h.get("source") == orient_mod.SUPPLEMENT_SOURCE
        out.append(dict(name=h["name"], accession=h["accession"],
                        provenance="type_material" if h["type_material"] else "unknown",
                        counts_as_support=bool(h["type_material"]), identity=h["identity"],
                        query_covered=h["query_covered"],
                        role=("orientation reference (MycoView type supplement, not NCBI)" if ours
                              else "orientation reference (NCBI RefSeq ITS)"),
                        source_url=f"https://www.ncbi.nlm.nih.gov/nuccore/{h['accession']}",
                        lineage="; ".join(x for x in (h.get("order"), h.get("family"), h.get("genus")) if x),
                        why_listed=("closest among MycoView's own type sequences for names NCBI's curated set lacks"
                                    if ours else "closest in NCBI's curated fungal ITS set")))
    return out


def _no_tree_query(label: str, o: dict | None, screen_row: dict, why: str, built: dict, ref: str) -> dict:
    from .result import _link
    o = o or {}
    g = orient_mod.named_genus(o)
    where = _where(o)
    ev = []
    if o:
        ev.append(_orientation_evidence(o, ref))
    ev.append(dict(method="Genus check: adjusted identity to every genus the tool has built",
                   result=(f"Closest genus: {screen_row['candidate_genus']}. Best per genus: "
                           f"{screen_row['by_genus'] or 'none'}. Closest single reference: "
                           f"{screen_row['closest_reference']}."),
                   explanation_url=_link(ref, "genus-check")))
    ev.append(dict(method="Choosing the tree", result=f"No tree used: {why}.",
                   explanation_url=_link(ref, "choosing-the-tree")))
    reason = (f"No curated tree for this group yet: the closest references place it in {where}. The tool judges "
              f"species only on a genus it has built (built: {', '.join(sorted(built)) or 'none'}), so this "
              f"is where to look, not a verdict on the species.")
    return dict(label=label, verdict="unresolved", verdict_reason=reason, evidence=ev,
                nearest=_orientation_nearest(o), tree=None, wanted_genus=g or None)


def _tree_reused_text(info: dict) -> str:
    """Engine 0.21.2: say when the tree was the one saved from an earlier job with exactly the same inputs."""
    r = info.get("tree_reused")
    if not r:
        return ""
    return (f" The tree itself was not rebuilt: an earlier job built it on {str(r.get('built', ''))[:10]} from exactly "
            "the same references, settings and program versions (same random seed), so it is the tree a new build "
            "would make.")


def _fetch_coverage_text(info: dict) -> str:
    """Whether every record was fetched (engine 0.8.0). Older on-the-fly sets carry no coverage: say nothing new."""
    cov = info.get("coverage") or {}
    short = []
    for g, c in sorted(cov.items()):
        for src, label in (("genbank", "GenBank"), ("inat", "iNaturalist")):
            r = c.get(src) or {}
            if r and not r.get("complete", True):
                short.append(f"only {r['fetched']} of {r['total']} {label} records of {g} (the rest were not read)")
    saved = sorted({(g, (c.get("genbank") or {}).get("saved", ""), (c.get("genbank") or {}).get("new_or_changed", 0)
                     + 0) for g, c in cov.items() if (c.get("genbank") or {}).get("mode") == "saved copy"})
    copy = "".join(f"; {g} read from the analysis computer's saved copy (first downloaded {d[:10]}) and brought up "
                   f"to date with the records added or changed since" for g, d, _n in saved)
    if short:
        return "; ".join(short) + copy
    return ("every record found was read" + copy) if cov else "how complete the fetch was was not recorded"


def _broad_query(q: dict, info: dict, o: dict | None, why: str, fly_skip: str, ref: str) -> dict:
    """A sequence placed on the broad tree: the placement is kept as evidence of the lineage, and the verdict is
    unresolved whatever mPTP and ASAP said, because a tree of a few records per genus cannot judge species."""
    o = o or {}
    placed = q.get("verdict_reason", "").strip().rstrip(".")
    q["tree"] = info["name"]
    q["reference_mode"] = "broad"
    q["wanted_genus"] = orient_mod.named_genus(o) or None
    span = f"{info['records']} records from {len(info['genera'])} genera"
    q["evidence"].insert(0, dict(
        method="Broad tree (no genus-level tree could be built)",
        result=(f"Built for this job from NCBI's curated fungal ITS set alone (nothing fetched): the {span} nearest "
                f"the sequence ({info['types']} from type material; identity {info['farthest']:.1%} to "
                f"{info['nearest']:.1%}), at most {ondemand.BROAD_PER_GENUS} per genus so the tree spans the "
                f"neighbourhood, rooted on {info['outgroup']} (the nearest type record outside the {info['rank']} "
                f"{info['lineage']}). It shows which named lineages the sequence sits nearest. It is not a tree to "
                "judge species on: each genus has only a few records, so the species groups that mPTP and ASAP "
                "draw on it, and the verdict they would give, are not used." + _tree_reused_text(info)),
        explanation_url=_link(ref, "broad-tree")))
    q["evidence"].insert(0, dict(
        method="Choosing the tree",
        result=(f"No genus-level tree: {why}" + (f"; no on-the-fly tree either: {fly_skip}" if fly_skip else "")
                + ". So a broad tree was built instead."),
        explanation_url=_link(ref, "choosing-the-tree")))
    if o:
        q["evidence"].insert(0, _orientation_evidence(o, ref))
    q["verdict"] = "unresolved"
    q["verdict_reason"] = (
        f"Placed on a broad tree only ({span} in the {info['rank']} {info['lineage']}), because no genus-level "
        f"tree could be built. Use it to see which named lineages the sequence sits nearest, not to judge the "
        f"species; on its own terms the tree read: {placed[:1500]}. Treat that reading as a pointer to the "
        f"genera to build a proper tree for, nothing more.")
    return q


def _float(x) -> float | None:
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return None if v != v else v


def _kept_text(st: dict) -> str:
    """What the on-the-fly tree holds, in words (rules 0.10.0: places go to distinct sequences, not records)."""
    if "distinct_sequences" not in st:            # a set built before 0.10.0
        return (f"kept the {st['kept']} nearest usable records ({st['types']} from type material; identity "
                f"{st['farthest']:.1%} to {st['nearest']:.1%})")
    out = (f"kept the {st['distinct_sequences']} distinct sequences nearest it and every record carrying one of them "
           f"({st['kept']} records; {st['types']} from type material; identity {st['farthest']:.1%} to {st['nearest']:.1%})")
    if st.get("lineages_added"):
        out += (f", with {st['lineages_added']} documented species added so the tree covers the genus's named lineages, "
                "not only the nearest ones")
    if st.get("tips"):
        out += (f". On the tree, records with the same name and identical ITS share one tip: {st['tips']} tips, "
                f"{st.get('identical_copies', 0)} records listed as identical copies of a tip (each is still named in the "
                "closest references), so many copies of one sequence don't crowd the tree or split the placement weight")
        if st.get("copies_listed_not_built"):
            out += (f". Past {ondemand.MAX_COPIES} records of one name on one sequence, the rest ({st['copies_listed_not_built']}) "
                    "were listed as copies without going through the tree builder (identical over the stretch this "
                    "sequence covers)")
    return out


def _neighbour_text(st: dict) -> str:
    """Type sequences of neighbouring genera, and records taken out of the ingroup (rules 0.11.0)."""
    out = ""
    if st.get("neighbour_types"):
        out += (f"To test the genus, {st['neighbour_types']} type sequences of neighbouring genera "
                f"({', '.join(st.get('neighbour_type_genera', [])[:8])}"
                + (f", family {st['family']}" if st.get("family") else "") + ") from NCBI's curated set are on the tree"
                + (f" ({len(st['neighbour_types_dropped'])} more chosen but dropped by the tree builder: "
                   f"{', '.join(x.split(':', 1)[-1] for x in st['neighbour_types_dropped'])})"
                   if st.get("neighbour_types_dropped") else "") + ". ")
    mis = st.get("misfits") or []
    if mis:
        by = {}
        for m in mis:
            by.setdefault((m["genus"], m["support"]), []).append(m)
        out += ("Records filed as " + st.get("ingroup", "?") + " but sitting among another genus's type sequences "
                "are treated as that genus, not counted: " + "; ".join(
                    f"{len(ms)} with {g} (support {sup}), e.g. {ms[0]['name']} {ms[0]['seq_id'].split(':', 1)[-1]}"
                    for (g, sup), ms in by.items()) + ". ")
    return out


def _mptp_mode_text(info: dict) -> str:
    """How mPTP's mode was chosen for an on-the-fly tree (from the placement's run_info.json)."""
    try:
        ri = json.load(open(Path(info["root"]).parent / "onthefly" / "placement" / "run_info.json"))
    except (OSError, ValueError, KeyError):
        return ""
    sc = ri.get("mptp_mode_scores") or {}
    if not sc:
        return ""
    part = "; ".join(f"{m}: {v['groups']} group{'s' if v['groups'] != 1 else ''}, {v['agreement']:.0%} of {v['pairs']} documented-record pairs right"
                     for m, v in sc.items() if v.get("agreement") is not None)
    return (f"mPTP mode {ri.get('mptp_mode')}, chosen on the reference tree alone by agreement with documented "
            f"names ({part}). " if part else "")


def _read_fasta(p: Path) -> dict:
    out, k = {}, None
    if not p.exists():
        return out
    for line in p.read_text().splitlines():
        if line.startswith(">"):
            k = line[1:].split()[0]
            out[k] = []
        elif k:
            out[k].append(line.strip())
    return {k: "".join(v).upper() for k, v in out.items()}


def _best_spot(tips_at: list | None, info: dict) -> str | None:
    """'beside Umbelopsis ramanniana PX928741.1' or 'below a group of 5 records' for the caption."""
    if not tips_at:
        return None
    if len(tips_at) == 1:
        t = tips_at[0]
        i = info.get(t) or {}
        return f"beside {i.get('name') or t} {(i.get('seq_id') or t).split(':', 1)[-1]}"
    return f"below a group of {len(tips_at)} records"


def tree_excerpts(G, pdirs: list, labels: list, tree_kind: str, rooted_on: str) -> dict:
    """label -> {text, caption, records} for every query placed in these placement folders."""
    tips = {r["tip_label"]: r for r in read_tsv(G.path("tree", "tips.tsv"))}
    its = _read_fasta(G.path("tree", "its.fasta"))
    ref_text = G.path("tree", "tree.treefile").read_text()
    from . import RULES_VERSION
    out = {}
    for pdir in pdirs:
        gf = pdir / "setA_grafted.newick"
        if not gf.exists():
            continue
        grafted = gf.read_text()
        qseqs = _read_fasta(pdir / "queries.raw.fasta")     # as identity scored them (rules 0.17.0: differences)
        rows = [r for r in read_tsv(pdir / "results.tsv") if r.get("set") in ("A", "query")]
        qtips = {r["query"] for r in rows}
        for r in rows:
            k = r["seq_id"].split(":", 1)[-1]
            if not k.isdigit():
                continue
            lab = labels[int(k) - 1]
            try:
                d = excerpt_mod.draw(grafted, ref_text, r["query"], tips, its, f"this sequence ({lab})", qtips,
                                     query_seq=qseqs.get(r["query"], ""))
            except Exception as e:            # a drawing problem must never stop a result
                out[lab] = dict(text="", caption=f"The tree excerpt could not be drawn ({type(e).__name__}).")
                continue
            try:
                w = float(r.get("best_lwr") or "nan")
                w = None if w != w else w
            except ValueError:
                w = None
            out[lab] = dict(text=d["text"], records=len(d["tips"]), clade_references=d["clade_refs"],
                            tree_references=d["whole_tree_refs"],
                            caption=excerpt_mod.caption(tree_kind=tree_kind, placement_weight=w,
                                                        rooted_on=rooted_on, rules=RULES_VERSION,
                                                        identical_weight=_float(r.get("identical_refs_weight")),
                                                        identical_refs=int(r["identical_refs"]) if str(r.get("identical_refs") or "").isdigit() else None,
                                                        moved_from=_best_spot(d.get("moved_from"), tips),
                                                        drawn_with=d.get("identical_refs"),
                                                        differences=bool(d.get("differences"))))
    return out


def _place_on_tree(job: dict, slug: str, keys: list, labels: list, seqs: dict, out: Path, *, threads: int,
                   bin_dir: str, asap: str, screen_rows: dict, notes: list, paper_files, progress,
                   root: Path | None = None, tree_kind: str = "curated reference tree") -> dict:
    """Placement, mPTP, ASAP and identity on one genus tree for the sequences in keys; the result
    object for those sequences (checked as a whole later). root: where the genus folder lives
    (an on-the-fly reference set lives in the job's folder)."""
    G = load_genus(slug, root)
    sub_labels = {labels[int(k) - 1] for k in keys}
    same = {lab: v for lab, v in same_records(job, G).items() if lab in sub_labels}
    for lab, (tip, how) in same.items():
        notes.append(f"{lab}: this record ({how}) is already reference {tip} of the {G.name} tree, so that "
                     f"reference was left out for this sequence, as the benchmark does, instead of comparing it with itself")
    groups = [("", [k for k in keys if labels[int(k) - 1] not in same])]
    groups += [(same[labels[int(k) - 1]][0], [k]) for k in keys if labels[int(k) - 1] in same]
    env = dict(os.environ, PATH=search_path(bin_dir))   # every program is found by name, bin_dir first
    if root:
        env["MYCOVIEW_DATA_ROOT"] = str(root)
    rows, details, run_info, pdirs = [], [], None, []
    gout = out / slug
    gout.mkdir(parents=True, exist_ok=True)
    for i, (hide, ks) in enumerate(g for g in groups if g[1]):
        progress(f"placing on the {G.name} tree (EPA-ng, mPTP, ASAP, identity)"
                 + (f", with reference {hide} left out" if hide else ""))
        pdir = gout / ("placement" if i == 0 else f"placement_{i}")
        fa = gout / f"queries_{i}.fasta"
        fa.write_text("".join(f">{k}\n{seqs[k]}\n" for k in ks))
        cmd = [sys.executable, str(ROOT / "scripts" / "place_queries.py"), "--genus", slug, "--query", str(fa),
               "--out", str(pdir), "--threads", str(threads), "--asap", asap]
        if hide:
            cmd += ["--hide", hide]
        if (job.get("options") or {}).get("count_boundary_substitutions"):
            cmd.append("--count-boundary-substitutions")
        with open(gout / f"place_{i}.log", "w") as log:
            p = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=env)
        if p.returncode:
            tail = [l.strip() for l in (gout / f"place_{i}.log").read_text().strip().splitlines() if l.strip()]
            # the last line is the error itself (e.g. "StepFailed: raxml-ng stopped (exit 1): ..."); the lines
            # above it are the traceback, kept in the log
            last = re.sub(r"^[\w.]*(Error|Failed|Exception)\w*: ", "", tail[-1]) if tail else "no message"
            raise JobError("the placement step stopped: " + last[-600:])
        pdirs.append(pdir)
        rows += read_tsv(pdir / "results.tsv")
        details += json.load(open(pdir / "query_details.json"))
        info = json.load(open(pdir / "run_info.json"))
        if run_info is None or not hide:
            run_info = info
    part = build_result(
        job, labels, rows, details, run_info, json.load(open(G.path("tree", "build_info.json"))),
        json.load(open(G.path("benchmark", "calibration.json"))) if G.path("benchmark", "calibration.json").exists() else {},
        G.dir, screen_rows, _edlib_version(), commit=_commit(), paper_files=paper_files, notes=[],
        hidden={lab: v for lab, v in same.items()})
    og = next((tips["name"] for tips in read_tsv(G.path("tree", "tips.tsv")) if tips.get("role") == "outgroup"), "the outgroup")
    ex = tree_excerpts(G, pdirs, labels, tree_kind, og)
    pos = tree_positions(pdirs, labels)
    for q in part["queries"]:
        if ex.get(q["label"], {}).get("text"):
            q["tree_excerpt"] = ex[q["label"]]
        if q["label"] in pos:
            q["tree_position"] = pos[q["label"]]
    return part


def tree_positions(pdirs: list, labels: list) -> dict:
    """label -> where EPA-ng put the sequence on the reference tree (place_queries.py tree_positions.json), so the
    website's reviewer tree viewer can draw it and show its row in the alignment view."""
    out = {}
    for pdir in pdirs:
        f = pdir / "tree_positions.json"
        if not f.exists():
            continue
        pos = json.loads(f.read_text())
        for r in read_tsv(pdir / "results.tsv"):
            if r.get("set") not in ("A", "query") or r["query"] not in pos:
                continue
            k = r["seq_id"].split(":", 1)[-1]
            if k.isdigit():
                out[labels[int(k) - 1]] = pos[r["query"]]
    return out


def run_job(job: dict, out: Path, *, threads: int = 4, bin_dir: str = "", asap: str = "",
            paper_files: list[dict] | None = None, progress=lambda note: None) -> dict:
    """Run a whole job and return the mv-placement-result/1 object (also written to out/result.json).

    With a genus, every sequence goes on that genus's tree (as before). Without one ("automatic"),
    each sequence is first oriented with NCBI's curated fungal ITS set and the genus check, then placed on
    the tree that fits it; sequences no built tree fits get a result that says where they belong."""
    check_job(job)
    auto = is_auto(job)
    built = built_genera()
    chosen = "" if auto else genus_slug(job.get("genus", ""))
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    notes: list[str] = []
    (out / "job.json").write_text(json.dumps(job, indent=1) + "\n")
    labels = [q["label"] for q in job["queries"]]
    seqs = {str(i): q["sequence"].upper() for i, q in enumerate(job["queries"], 1)}
    # sequences are numbered, so labels with odd characters can't break a program
    ref = _commit() or "main"

    # the ITS region only, as the reference trees are built (trim.py, rules 0.7.0)
    progress("cutting out the ITS region of each sequence (ITSx)")
    seqs, trim_info = trim_mod.trim_queries(seqs, out / "its_region", search_path(bin_dir or os.environ.get("MYCOVIEW_BIN", "")),
                                            threads=max(1, min(threads, 4)))

    progress(f"checking which genus each of {len(labels)} sequences is closest to")
    fg = _find_genus_module()
    screen = fg.screen(seqs, fg.load_refs())
    screen_by_key = {r["query"]: r for r in screen}
    screen_rows = {}
    for r in screen:
        r = dict(r)
        r["candidate_genus"] = r["candidate_genus"].split("; placing on the ")[0]
        screen_rows[labels[int(r["query"]) - 1]] = r

    orientation, orient_version, db = {}, "", None
    try:
        progress("finding the family and genus with NCBI's curated fungal ITS set")
        db = orient_mod.load_db()
        orientation = orient_mod.orient(seqs, db)
        orient_version = db.version
    except FileNotFoundError:
        if auto:
            raise JobError("the orientation reference (NCBI's curated fungal ITS set) is missing on the analysis "
                           "computer; run scripts/setup_mac.sh to fetch the latest code, which includes it")
        notes.append("The orientation step was skipped: NCBI's curated fungal ITS set is not on the analysis computer.")

    targets, whys, members = {}, {}, {}
    for k in seqs:
        if auto:
            targets[k], whys[k] = choose_tree(screen_by_key[k], orientation.get(k), built)
            if screen_by_key[k].get("tree"):
                members[k] = membership_check(screen_by_key[k]["tree"], screen_by_key[k], orientation.get(k))
        else:
            # rules 0.13.0: a sequence outside the chosen genus is not placed on its tree (placement always lands
            # somewhere, so the verdict would mean nothing); it is routed as in automatic mode instead
            members[k] = membership_check(chosen, screen_by_key[k], orientation.get(k))
            if not members[k]["belongs"]:
                t, why = choose_tree(screen_by_key[k], orientation.get(k), built)
                if t == chosen:
                    t, why = "", why
                targets[k] = t
                whys[k] = (f"you chose {load_genus(chosen).name}, but the sequence is not in that genus (see "
                           f"\"Is it {load_genus(chosen).name} at all?\"); instead: {why}")
                notes.append(f"{labels[int(k) - 1]}: not {load_genus(chosen).name}, so it was not placed on that tree: "
                             + members[k]["reasons"][0] + ".")
                continue
            targets[k], whys[k] = chosen, f"the genus chosen for this job ({load_genus(chosen).name})"
            r = screen_by_key[k]
            if r["tree"] != chosen:
                notes.append(f"{labels[int(k) - 1]}: placed on the {load_genus(chosen).name} tree as asked, but the "
                             f"genus check says: {screen_rows[labels[int(k) - 1]]['candidate_genus']}")
            g = orient_mod.named_genus(orientation.get(k) or {})
            if g and g != load_genus(chosen).name:
                notes.append(f"{labels[int(k) - 1]}: NCBI's curated fungal ITS set names the genus {g}, not "
                             f"{load_genus(chosen).name}; the verdict below is on the {load_genus(chosen).name} tree as asked")

    by_tree: dict[str, list] = {}
    for k in seqs:
        by_tree.setdefault(targets[k], []).append(k)
    parts = {}
    tools_missing = ""
    if any(by_tree):                 # the placement programs are needed only when some sequence gets a tree
        bin_dir, asap = find_tools(bin_dir, asap)
    elif by_tree.get(""):   # every sequence needs a tree built for it; without the programs, say so
        try:
            bin_dir, asap = find_tools(bin_dir, asap)
        except JobError as e:
            tools_missing = f"the placement programs are not installed ({str(e)[:300]})"
    for slug, keys in by_tree.items():
        if slug:
            parts[slug] = _place_on_tree(job, slug, keys, labels, seqs, out, threads=threads, bin_dir=bin_dir,
                                         asap=asap, screen_rows=screen_rows, notes=notes, paper_files=paper_files,
                                         progress=progress)

    # no curated tree fits: build a reference set and tree for the job from GenBank and iNaturalist (rules 0.6.0)
    fly, fly_skip = {}, {}
    blasted: dict[str, dict] = {}           # one NCBI BLAST search per distinct sequence (rules 0.9.0)
    # (rules 0.13.0: also for a sequence that is not in the genus chosen for the job)
    if by_tree.get("") and tools_missing:
        for k in by_tree[""]:
            fly_skip[k] = tools_missing
    elif by_tree.get(""):
        groups: dict[tuple, list] = {}
        cands: dict[tuple, dict] = {}
        net = ondemand.Net()
        def blast(q):
            if q not in blasted:
                progress("NCBI's curated set can't name the genus: asking NCBI BLAST which GenBank records are nearest")
                blasted[q] = ondemand.blast_hits(q, net)
                b = blasted[q]
                progress(f"NCBI BLAST search {b['rid']} answered (search {b.get('tries', 1)}): {len(b['hits'])} hits"
                         + (f", best {b['hits'][0]['name']} {b['hits'][0]['identity']:.1%}" if b["hits"] else ""))
            return blasted[q]
        for k in by_tree[""]:
            try:
                c = ondemand.choose_candidates(orientation.get(k) or {}, (orientation.get(k) or {}).get("_query") or seqs[k],
                                               labels[int(k) - 1], net, blast=blast)
                groups.setdefault(tuple(c["genera"]), []).append(k)
                cands.setdefault(tuple(c["genera"]), c)
            except ondemand.Skip as e:
                fly_skip[k] = str(e)
        for i, (genera, keys) in enumerate(groups.items()):
            fdir = out / f"onthefly_{i + 1}"
            try:
                progress(f"no curated tree fits: building a reference set for {', '.join(genera)}")
                o = orientation[keys[0]]
                info = ondemand.build([(orientation[k] or {}).get("_query") or seqs[k] for k in keys], o, fdir,
                                      threads=threads, bin_path=bin_dir, progress=progress, net=net,
                                      cand=cands[genera])
                part = _place_on_tree(job, ondemand.SLUG, keys, labels, seqs, fdir, threads=threads, bin_dir=bin_dir,
                                      asap=asap, screen_rows=screen_rows, notes=notes, paper_files=paper_files,
                                      progress=progress, root=Path(info["root"]),
                                      tree_kind="on-the-fly reference set built for this job, not curated")
                parts[f"onthefly_{i + 1}"] = part
                for k in keys:
                    fly[k] = info
            except ondemand.Skip as e:
                for k in keys:
                    fly_skip[k] = str(e)
            except Exception as e:       # a failed fetch or build leaves the orientation-only result
                for k in keys:
                    fly_skip[k] = f"building it failed ({str(e)[:600]})"
            if cands[genera].get("leads") and any(k in fly_skip for k in keys):
                for k in keys:           # keep what the leads found, so a failed build doesn't hide it
                    fly_skip[k] += f" [the genera to fetch had been chosen: {cands[genera]['text']}]"

    # still no tree: a broad tree from NCBI's curated set, which is on this computer (ondemand.build_broad).
    # It shows the lineage, never a species, so the verdict on it is always unresolved.
    broad, broad_skip = {}, {}
    rest = [k for k in by_tree.get("", []) if k not in fly]
    if rest and tools_missing:
        for k in rest:
            broad_skip[k] = tools_missing
    elif rest:
        bgroups: dict[str, list] = {}
        for k in rest:
            lead = (((orientation.get(k) or {}).get("ranks") or {}).get("order") or {}).get("leading") or "?"
            bgroups.setdefault(lead, []).append(k)
        for i, keys in enumerate(bgroups.values()):
            bdir = out / f"broad_{i + 1}"
            try:
                info = ondemand.build_broad([(orientation.get(k) or {}).get("_query") or seqs[k] for k in keys], bdir,
                                            threads=threads, bin_path=bin_dir, db=db, progress=progress)
                part = _place_on_tree(job, ondemand.BROAD_SLUG, keys, labels, seqs, bdir, threads=threads,
                                      bin_dir=bin_dir, asap=asap, screen_rows=screen_rows, notes=notes,
                                      paper_files=paper_files, progress=progress, root=Path(info["root"]),
                                      tree_kind="broad tree of NCBI RefSeq records, for the lineage only, not species")
                parts[f"broad_{i + 1}"] = part
                for k in keys:
                    broad[k] = info
            except ondemand.Skip as e:
                for k in keys:
                    broad_skip[k] = str(e)
            except Exception as e:       # a failed build leaves the orientation-only result
                for k in keys:
                    broad_skip[k] = f"building it failed ({str(e)[:300]})"

    by_label = {}
    for slug, part in parts.items():
        for q in part["queries"]:
            q["tree"] = load_genus(slug).name if not slug.startswith(("onthefly_", "broad_")) else None
            by_label[q["label"]] = q
    wanted = []
    for k in seqs:
        lab = labels[int(k) - 1]
        o = orientation.get(k)
        if k in fly:
            info = fly[k]
            q = by_label[lab]
            q["tree"] = info["name"]
            q["reference_mode"] = "on_the_fly"
            st = info["stats"]
            q["evidence"].insert(0, dict(
                method="On-the-fly reference set (no curated tree for this group)",
                result=(f"Built for this job from {info['genbank']} GenBank and {info['inat']} iNaturalist ITS records of "
                        f"{', '.join(info['genera'])} (fetched {info['fetched'][:10]}; {_fetch_coverage_text(info)})"
                        + (f"; genera chosen because {info['candidates']}" if info.get("candidates") else "")
                        + f"; {_kept_text(st)}, rooted on {info['outgroup']}. Species groups are judged inside "
                        f"{st.get('ingroup', '?')}, the genus of the nearest record ({st.get('ingroup_records', '?')} records); "
                        f"the other genera stay on the tree as neighbours. {_neighbour_text(st)}{_mptp_mode_text(info)}Names are as filed, not curated, and "
                        f"the identity range is the general fungal threshold (98.41%, Vu et al. 2019), not one "
                        f"calibrated for these genera.{_tree_reused_text(info)}"),
                explanation_url=_link(ref, "on-the-fly-reference-set")))
            q["evidence"].insert(0, dict(
                method="Choosing the tree",
                result=f"No curated tree fits ({whys[k]}), so a tree was built for this job.",
                explanation_url=_link(ref, "choosing-the-tree")))
            if o:
                q["evidence"].insert(0, _orientation_evidence(o, ref))
            q["verdict_reason"] = (q["verdict_reason"].rstrip().rstrip(".") + ". Read this as provisional: the tree was built for this job "
                                   "from records as filed (names not curated, no benchmark).")
            g = orient_mod.named_genus(o or {})
            if g:
                wanted.append(g)
        elif k in broad:
            q = _broad_query(by_label[lab], broad[k], o, whys[k], fly_skip.get(k, ""), ref)
            if q["wanted_genus"]:
                wanted.append(q["wanted_genus"])
        elif targets[k]:
            q = by_label[lab]
            q["evidence"].insert(0 if auto else 1, dict(
                method="Choosing the tree", result=f"Placed on the {load_genus(targets[k]).name} tree: {whys[k]}.",
                explanation_url=_link(ref, "choosing-the-tree")))
            if o:
                q["evidence"].insert(0, _orientation_evidence(o, ref))
        else:
            why = (whys[k] + (f"; no on-the-fly tree either: {fly_skip[k]}" if k in fly_skip else "")
                   + (f"; no broad tree either: {broad_skip[k]}" if k in broad_skip else ""))
            q = _no_tree_query(lab, o, screen_rows[lab], why, built, ref)
            if q["wanted_genus"]:
                wanted.append(q["wanted_genus"])
            by_label[lab] = q
    queries = [by_label[lab] for lab in labels]
    for k, q in zip(seqs, queries):
        m = members.get(k)
        tested_tree = chosen or screen_by_key[k].get("tree")
        if not m or (m["belongs"] and targets[k] != tested_tree):
            continue                 # automatic mode chose another tree for another reason: this check isn't the story
        at = next((i for i, e in enumerate(q["evidence"]) if e.get("method") == "Choosing the tree"),
                  min(1, len(q["evidence"])))
        q["evidence"].insert(at, _membership_evidence(m, ref, chosen=bool(chosen)))
        if not m["belongs"] and chosen:
            q["verdict_reason"] = (f"Not {m['genus']}, the genus chosen for this job: " + m["reasons"][0]
                                   + f" (all the reasons under \"Is it {m['genus']} at all?\"). Where it belongs instead: "
                                   + q["verdict_reason"])
    for k, q in zip(seqs, queries):
        q["evidence"].insert(0, dict(method="Preparing the sequence: ITS region cut out with ITSx",
                                     result=trim_mod.describe(trim_info[k]), explanation_url=_link(ref, "preparing-the-sequence")))
    if (job.get("options") or {}).get("learn_mode"):
        for q in queries:
            if "walkthrough" not in q:
                q["walkthrough"] = walkthrough(q)

    result = merge_results(job, list(parts.values()), queries, orient_version, _edlib_version(), _commit(),
                           paper_files, notes, auto)
    if members:
        result["methods"].append(dict(
            name="membership check", version=f"MycoView rules {RULES_VERSION} (reference-data/<genus>/tree/membership.json, orientation/genus_rules.tsv)",
            citation=("Vu D., Nilsson R.H. & Verkley G.J.M. 2022. Dnabarcoder: an open-source software package for "
                      "analysing and predicting DNA sequence similarity cutoffs for fungal sequence identification. "
                      "Mol. Ecol. Resour. 22: 2793-2809. doi:10.1111/1755-0998.13651 (why genus cutoffs are set per group)"),
            used_for="deciding whether a sequence is in a curated genus before its tree is used"))
    used_blast = list(blasted.values())
    if used_blast:
        result["methods"].append(dict(
            name="NCBI BLAST", version=f"blastn megablast, {used_blast[0]['database']}, Fungi[Organism] "
                                       f"(searched {used_blast[0]['searched'][:10]}; search "
                                       f"{', '.join(b['rid'] for b in used_blast)})"[:200],
            citation=CITATIONS["NCBI BLAST"], used_for="choosing which genera to fetch when NCBI's curated set can't name the genus"))
    if wanted:
        result["wanted_genera"] = sorted(set(wanted))
        notes_line = ("No curated tree yet for: " + ", ".join(sorted(set(wanted)))
                      + ". Logged on the analysis computer as wanted genera.")
        result["notes"].append(notes_line)
    problems = check_result(result, job)
    if problems:
        raise JobError("the result would be refused by the website: " + "; ".join(problems[:10]))
    (out / "result.json").write_text(dumps(result))
    return result


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="mycoview-placement run", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help="FASTA of sequences, or an mv-placement-job/1 JSON file")
    ap.add_argument("--genus", default="", help="genus tree to use; leave out to let the tool decide for each sequence")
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
        job = job_from_fasta(path, a.genus or "Auto", dict(count_boundary_substitutions=a.count_boundary_substitutions,
                                                learn_mode=a.learn_mode))
    try:
        result = run_job(job, Path(a.out), threads=a.threads, bin_dir=a.bin, asap=a.asap,
                         progress=lambda n: print("..", n, file=sys.stderr))
    except JobError as e:
        print(f"stopped: {e}", file=sys.stderr)
        return 2
    for q in result["queries"]:
        print(f"{q['label']}\t{q.get('tree') or 'no tree'}\t{q['verdict']}\t{q['verdict_reason']}")
    print(f"\nfull result: {Path(a.out) / 'result.json'}", file=sys.stderr)
    return 0
