#!/usr/bin/env python3
"""Build a genus's multi-locus tree: records of the same specimen joined across loci, one
alignment per locus, a partitioned concatenated tree, a tree per locus, and concordance factors.

Why: ITS alone can't separate some species, and an ITS tree's deep branches are often weak.
Other loci (nrLSU, SSU, tef1, rpb1, rpb2) carry signal at other depths. A tree built from all
loci of the same specimens is the backbone published revisions use (Panaeolus: He et al. 2026,
IMA Fungus 17:e167329, six loci; Cheng & Bau 2026, J Fungi 12:182, four loci). The ITS reference
tree (build_tree.py) stays the one the placement tool uses; this tree is the check on it.

Settings come from the "multilocus" block of reference-data/<genus>/genus.json (keys explained in
src/mycoview_placement/genus.py). Input: the all-loci fetch kept in
reference-data/<genus>/raw/multilocus_sources_<date>.json.gz (scripts/fetch/fetch_sources.js,
fetchGenBankAllLoci + fetchINat per DNA Barcode field).

Steps (--step prepare, then --step trees; "all" runs both):

prepare
 1. Records: GenBank (all loci) and iNat observation fields. Left out (each listed in
    records.tsv with the reason): whole-genome scaffolds, patents, organisms the curator excluded,
    and records holding none of the loci used.
 2. Which locus a record holds is read from its GenBank annotation (definition line and features).
    Ribosomal records (ITS, LSU, SSU) are cut with ITSx 1.1.3: ITS = ITS1 + 5.8S + ITS2; LSU and SSU
    = what lies after ITS2 / before ITS1 in the same record. A ribosomal record where ITSx finds no ITS
    gives its whole sequence to the one locus its annotation names. Protein-coding loci (tef1, rpb1,
    rpb2) are used whole. A piece counts only if it is at least the locus's minimum length.
 3. Names: the curator's name corrections (name_corrections.tsv), else the GenBank organism.
 4. Specimens: records are joined when (a) their voucher, strain, culture or isolate numbers match
    (compared on letters and digits; a record with several numbers joins one whose numbers are all
    among its own, as in build_tree.py; a number needs letters and digits and at least 4 characters;
    iNaturalist observation numbers count as numbers; when both records give a voucher or culture
    collection number, only those are compared, because strain and isolate fields often hold
    per-sequence lab codes), or (b) a published table lists them on the
    same row (multilocus.link_tables). Records of different names are never joined unless one of the
    names is only "<Genus> sp." or a genus.
 5. One sequence per specimen and locus: fewest ambiguous bases (at most 1%), then longest.
 6. Specimens kept: those with at least two loci, and the outgroup specimens.
 7. Per locus: MAFFT (L-INS-i up to 1,000 sequences, else --auto; --adjustdirectionaccurately),
    trimAl -gappyout. A piece whose median p-distance to the rest of its locus is above
    MAX_MEDIAN_P (0.4) is dropped as not homologous (e.g. an LSU piece from a region the others do
    not cover), and specimens then left with one locus are dropped too. Concatenated with a NEXUS
    partition file, one partition per locus.

trees
 8. IQ-TREE 3 per locus: ModelFinder, 1,000 UFBoot and 1,000 SH-aLRT.
 9. IQ-TREE 3 on the concatenation: partitioned model (ModelFinder with MERGE, edge-linked
    proportional branch lengths), 1,000 UFBoot and 1,000 SH-aLRT.
10. Concordance: gene concordance (gCF, from the per-locus trees) and site concordance (sCF, 100
    quartets) on every branch of the concatenated tree (Minh et al. 2020, Mol Biol Evol 37:2727).
    A branch with high bootstrap but low gCF is one only some loci support.

    python scripts/build_multilocus.py --genus panaeolus --step prepare
    python scripts/build_multilocus.py --genus panaeolus --step trees --threads 8
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import statistics
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mycoview_placement.genus import load_genus  # noqa: E402

LOCUS_RE = {
    "ITS": re.compile(r"internal transcribed spacer|\bits ?1\b|\bits ?2\b|5\.8s", re.I),
    "LSU": re.compile(r"large subunit ribosomal|\b28s\b|\b25s\b|\blsu\b|large ribosomal subunit", re.I),
    "SSU": re.compile(r"small subunit ribosomal|\b18s\b|\bssu\b", re.I),
    "tef1": re.compile(r"elongation factor|\btef[- ]?1|\bef[- ]?1", re.I),
    "rpb1": re.compile(r"\brpb1\b|rna polymerase ii largest|polymerase ii large subunit", re.I),
    "rpb2": re.compile(r"\brpb2\b|second largest subunit", re.I),
}
RIBOSOMAL = ("ITS", "LSU", "SSU")
MITO_RE = re.compile(r"mitochondri", re.I)
WGS_RE = re.compile(r"whole genome|scaffold|contig", re.I)
PATENT_RE = re.compile(r"^(JP|WO|US|EP|KR|CN) \S+[-/]", re.I)
INAT_FIELDS = {"DNA Barcode ITS": "ITS", "DNA Barcode LSU": "LSU", "DNA Barcode SSU": "SSU",
               "DNA Barcode TEF1": "tef1", "DNA Barcode RPB1": "rpb1", "DNA Barcode RPB2": "rpb2"}
INAT_NUM_RE = re.compile(r"(?:inat\w*|inaturalist\S*)\D{0,8}(\d{6,10})", re.I)
# A locus piece whose median p-distance to the other sequences of its trimmed alignment is above this
# is not aligned to homologous sites (random sequences differ at about 0.6-0.75 of sites; the most
# distant genuine piece in Panaeolus, a Bolbitius rpb2, is at 0.33). Example: LSU D7-D8 pieces
# (DQ071763, DQ071765) from a region the other LSU records do not cover, at 0.55.
MAX_MEDIAN_P = 0.4
DEFAULT_MIN = {"ITS": 350, "LSU": 400, "SSU": 400, "tef1": 300, "rpb1": 300, "rpb2": 300}


def read_tsv(p: Path) -> list[dict]:
    lines = [l for l in p.read_text(encoding="utf-8").splitlines() if not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def read_fasta(p: Path) -> dict[str, str]:
    out, key = {}, None
    if not p.exists():
        return out
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            key = line[1:].split("|")[0].split()[0]
            out[key] = []
        elif key:
            out[key].append(line)
    return {k: "".join(v) for k, v in out.items()}


def median_p(k: str, aln: dict) -> float | None:
    """Median p-distance from sequence k to the others, over sites where both have a base (pairs that
    share fewer than 100 such sites are skipped)."""
    a = aln[k].upper()
    ds = []
    for o, b in aln.items():
        if o == k:
            continue
        m = d = 0
        for x, y in zip(a, b.upper()):
            if x in "ACGT" and y in "ACGT":
                m += 1
                d += x != y
        if m >= 100:
            ds.append(d / m)
    return statistics.median(ds) if ds else None


def run(cmd, log, **kw):
    log.write("$ " + " ".join(map(str, cmd)) + "\n")
    log.flush()
    return subprocess.run(list(map(str, cmd)), check=True, stdout=kw.pop("stdout", log), stderr=log, **kw)


def version(cmd):
    try:
        p = subprocess.run(cmd, capture_output=True, text=True)
        lines = (p.stdout + p.stderr).strip().splitlines()
        hit = [l.strip() for l in lines if l.strip().startswith("Version:")]
        return hit[0] if hit else next((l.strip() for l in lines if re.search(r"\d+\.\d+", l)), "?")
    except FileNotFoundError:
        return "not found"


def number_parts(*fields: str) -> frozenset:
    """Specimen numbers of a record, compared on letters and digits ("AH:52866" = "AH52866")."""
    parts = set()
    for f in fields:
        for m in INAT_NUM_RE.findall(f or ""):
            parts.add("INAT" + m.lstrip("0"))
        for p in re.split(r"[/;,()]| and ", f or ""):
            if INAT_NUM_RE.search(p):
                continue
            key = "".join(x.upper() if x.isalpha() else x.lstrip("0") or "0"
                          for x in re.findall(r"[A-Za-z]+|\d+", p))
            if len(key) >= 4 and re.search(r"[A-Z]", key) and re.search(r"\d", key):
                parts.add(key)
    return frozenset(parts)


def loose_name(n: str, genus: str) -> bool:
    w = n.replace("[", "").replace("]", "").split()
    return len(w) < 2 or w[1] in ("sp.", "cf.", "aff.") or w[0] != genus


class UF:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, i):
        while self.p[i] != i:
            self.p[i] = self.p[self.p[i]]
            i = self.p[i]
        return i

    def union(self, i, j):
        self.p[self.find(i)] = self.find(j)


def prepare(G, cfg, out: Path, threads: str, log) -> dict:
    genus = G.name
    loci = cfg.get("loci", list(DEFAULT_MIN))
    min_len = {**DEFAULT_MIN, **cfg.get("min_length", {})}
    raw = sorted(G.dir.glob("raw/multilocus_sources_*.json.gz"))[-1]
    d = json.loads(gzip.decompress(raw.read_bytes()))
    corr = {r["seq_id"]: r["corrected_name"] for r in read_tsv(G.path("name_corrections.tsv"))} \
        if G.path("name_corrections.tsv").exists() else {}
    rules = {r["filed_name"]: r["use_name"] for r in read_tsv(G.path("name_rules.tsv"))} \
        if G.path("name_rules.tsv").exists() else {}
    excl_org = cfg.get("exclude_organisms", [])
    excl_rec = {r["accession"]: r["reason"] for r in cfg.get("exclude_records", [])}

    # 1-2. records and loci
    records, report = [], []
    seen = set()
    for r in d["genbank"] + d.get("genbank_extra", []) + d.get("genbank_outgroup", []):
        if r["acc"] in seen:
            continue
        seen.add(r["acc"])
        feats = " ".join(" ".join([f.get("key", ""), f.get("gene", ""), f.get("product", ""), f.get("note", "")])
                         for f in r.get("features", []))
        text = f"{r['def']} {feats}"
        why = ""
        if any(r["org"].startswith(x) for x in excl_org):
            why = "organism excluded by the curator"
        elif r["acc"].split(".")[0] in excl_rec:
            why = excl_rec[r["acc"].split(".")[0]]
        elif PATENT_RE.match(r["def"]):
            why = "patent sequence"
        elif WGS_RE.search(r["def"]):
            why = "whole-genome scaffold or contig"
        ann = [l for l in loci if LOCUS_RE[l].search(text) and not (l in RIBOSOMAL and MITO_RE.search(text))]
        if not why and not ann:
            why = "none of the loci used"
        sid = f"genbank:{r['acc']}"
        name = corr.get(sid) or rules.get(r["org"]) or r["org"]
        rec = {"id": sid, "acc": r["acc"], "name": name, "filed_name": r["org"], "annot": ann,
               "type": r.get("type_material", "") or ("type (NCBI filter)" if r.get("ncbi_type_filter") else ""),
               "vnumbers": number_parts(r.get("voucher", ""), r.get("culture", "")),
               "numbers": number_parts(r.get("voucher", ""), r.get("strain", ""), r.get("culture", ""),
                                       r.get("isolate", "")),
               "voucher": r.get("voucher") or r.get("strain") or r.get("culture") or r.get("isolate") or "",
               "country": r.get("country", ""), "seq": r["seq"].upper().replace("U", "T"), "why": why}
        records.append(rec)
    for key, obs in d.get("inat", {}).items():
        field = key.split("|", 1)[1]
        locus = INAT_FIELDS.get(field)
        if locus not in loci:
            continue
        for o in obs:
            sid = f"inat:{o['id']}/{locus}"
            name = corr.get(f"inat:{o['id']}") or rules.get(o["taxon"]) or o["taxon"]
            records.append({"id": sid, "acc": sid, "name": name, "filed_name": o["taxon"], "annot": [locus],
                            "type": "", "numbers": frozenset({f"INAT{o['id']}"}), "vnumbers": frozenset(), "voucher": f"iNat {o['id']}",
                            "country": o.get("place", ""), "seq": o["its"].upper().replace("U", "T"), "why": ""})
    for r in records:
        if r["why"]:
            report.append((r, r["why"], ""))
    usable = [r for r in records if not r["why"]]

    # ITSx on the ribosomal records
    work = out / "work"
    work.mkdir(parents=True, exist_ok=True)
    ribo = [r for r in usable if set(r["annot"]) & set(RIBOSOMAL)]
    lab = {f"r{i}": r for i, r in enumerate(ribo)}
    with open(work / "ribosomal.fasta", "w") as fh:
        for k, r in lab.items():
            fh.write(f">{k}\n{r['seq']}\n")
    run(["ITSx", "-i", work / "ribosomal.fasta", "-o", work / "itsx", "-t", "F", "--cpu", threads,
         "--preserve", "T", "--partial", "50", "--save_regions", "all"], log)
    its = read_fasta(work / "itsx.full_and_partial.fasta")
    lsu = read_fasta(work / "itsx.LSU.fasta")
    ssu = read_fasta(work / "itsx.SSU.fasta")
    pieces = []  # (record, locus, sequence)
    for k, r in lab.items():
        got = {}
        if k in its:
            got["ITS"] = its[k]
            if k in lsu:
                got["LSU"] = lsu[k]
            if k in ssu:
                got["SSU"] = ssu[k]
        else:
            named = [l for l in r["annot"] if l in ("LSU", "SSU")]
            if len(named) == 1 and "ITS" not in r["annot"]:
                got[named[0]] = r["seq"]
        for l, s in got.items():
            if l in loci:
                pieces.append((r, l, s))
    for r in usable:
        for l in r["annot"]:
            if l not in RIBOSOMAL:
                pieces.append((r, l, r["seq"]))
    kept_pieces = []
    for r, l, s in pieces:
        amb = sum(c not in "ACGT" for c in s) / max(len(s), 1)
        if len(s) < min_len[l]:
            report.append((r, f"{l} piece shorter than {min_len[l]} bp ({len(s)} bp)", l))
        elif amb > 0.01:
            report.append((r, f"{l} piece has {amb:.1%} ambiguous bases (> 1%)", l))
        else:
            kept_pieces.append((r, l, s))

    # 4. specimens
    recs = sorted({id(r): r for r, _, _ in kept_pieces}.values(), key=lambda r: r["id"])
    idx = {id(r): i for i, r in enumerate(recs)}
    uf = UF(len(recs))
    by_part = defaultdict(list)
    for i, r in enumerate(recs):
        for p in r["numbers"]:
            by_part[p].append(i)

    def names_ok(a, b):
        return a["name"] == b["name"] or loose_name(a["name"], genus) or loose_name(b["name"], genus)

    links = []
    for i, r in enumerate(recs):
        cands = {j for p in r["numbers"] for j in by_part[p] if j != i}
        for j in cands:
            s = recs[j]
            # both name a voucher (or culture collection number): the voucher decides, since strain
            # and isolate fields often hold per-sequence lab codes ("oka600", "oka603") for one specimen
            a_, b_ = (r["vnumbers"], s["vnumbers"]) if r["vnumbers"] and s["vnumbers"] else (r["numbers"], s["numbers"])
            if a_ and b_ and (a_ <= b_ or b_ <= a_) and names_ok(r, s):
                uf.union(i, j)
    base_ix = defaultdict(list)
    for i, r in enumerate(recs):
        base_ix[r["acc"].split(".")[0]].append(i)
    for t in cfg.get("link_tables", []):
        rows = read_tsv(ROOT / "reference-data" / "published_tables" / t)
        by_row = defaultdict(list)
        for row in rows:
            by_row[(row["name_in_paper"], row["collection"])].append(row["accession"].split(".")[0])
        for (n, coll), accs in by_row.items():
            ix = [i for a in accs for i in base_ix.get(a, [])]
            for i in ix[1:]:
                if names_ok(recs[ix[0]], recs[i]):
                    uf.union(ix[0], i)
                    links.append((t, coll))
    groups = defaultdict(list)
    for i in range(len(recs)):
        groups[uf.find(i)].append(i)

    # 5-6. one sequence per locus per specimen; keep specimens with >= 2 loci (+ outgroups)
    og_acc = {a.split(".")[0] for a in cfg.get("outgroup", [])}
    pieces_by_rec = defaultdict(list)
    for r, l, s in kept_pieces:
        pieces_by_rec[id(r)].append((l, s, r))
    specimens = []
    for g in groups.values():
        rs = [recs[i] for i in g]
        names = sorted({r["name"] for r in rs if not loose_name(r["name"], genus)}) or sorted({r["name"] for r in rs})
        best = {}
        for r in rs:
            for l, s, rr in pieces_by_rec[id(r)]:
                amb = sum(c not in "ACGT" for c in s)
                key = (amb / len(s), -len(s), rr["id"])
                if l not in best or key < best[l][0]:
                    best[l] = (key, s, rr)
        is_og = any(r["acc"].split(".")[0] in og_acc for r in rs)
        sp = {"names": names, "records": rs, "loci": {l: (s, rr) for l, (_, s, rr) in best.items()},
              "outgroup": is_og, "type": "; ".join(sorted({r["type"] for r in rs if r["type"]})),
              "voucher": next((r["voucher"] for r in rs if r["voucher"]), ""),
              "country": next((r["country"] for r in rs if r["country"]), "")}
        specimens.append(sp)
    kept = [s for s in specimens if len(s["loci"]) >= 2 or s["outgroup"]]

    # labels: Name | voucher | first accession  (letters, digits and _ only, for tree programs)
    def safe(x):
        return re.sub(r"[^A-Za-z0-9.]+", "_", x).strip("_")
    used = set()
    for s in kept:
        first = sorted(rr["acc"] for _, rr in s["loci"].values())[0]
        lab_ = safe(f"{s['names'][0]}|{s['voucher'][:30]}|{first}")
        while lab_ in used:
            lab_ += "_b"
        used.add(lab_)
        s["label"] = lab_

    # 7. alignments
    aln_dir = out / "alignments"
    aln_dir.mkdir(parents=True, exist_ok=True)
    lengths = {}
    for l in loci:
        seqs = {s["label"]: s["loci"][l][0] for s in kept if l in s["loci"]}
        if len(seqs) < 4:
            continue
        raw_f = work / f"{l}.raw.fasta"
        with open(raw_f, "w") as fh:
            for k, v in seqs.items():
                fh.write(f">{k}\n{v}\n")
        strat = ["--localpair", "--maxiterate", "1000"] if len(seqs) <= 1000 else ["--auto"]
        with open(work / f"{l}.mafft.fasta", "w") as fh:
            run(["mafft", *strat, "--adjustdirectionaccurately", "--thread", threads, "--threadit", "0",
                 "--reorder", raw_f], log, stdout=fh)
        # MAFFT marks reversed sequences with _R_: strip it so labels match across loci
        txt = (work / f"{l}.mafft.fasta").read_text().replace(">_R_", ">")
        (work / f"{l}.mafft.fasta").write_text(txt)
        run(["trimal", "-in", work / f"{l}.mafft.fasta", "-out", aln_dir / f"{l}.fasta", "-gappyout"], log)
        aln = read_fasta(aln_dir / f"{l}.fasta")
        lengths[l] = len(next(iter(aln.values())))
    # 7b. drop pieces not aligned to homologous sites, then specimens left with one locus
    dropped_labels = set()
    for l in list(lengths):
        aln = read_fasta(aln_dir / f"{l}.fasta")
        bad = {k: m for k, m in ((k, median_p(k, aln)) for k in aln) if m is not None and m > MAX_MEDIAN_P}
        for s in kept:
            if s["label"] in bad:
                r = s["loci"].pop(l)[1]
                report.append(({"id": r["id"], "name": s["names"][0], "filed_name": r.get("filed_name", "")},
                               f"{l} piece dropped: median p-distance {bad[s['label']]:.2f} to the other {l} "
                               f"sequences (> {MAX_MEDIAN_P}), not aligned to homologous sites", l))
        if bad:
            dropped_labels |= set(bad)
    if dropped_labels:
        gone = {s["label"] for s in kept if len(s["loci"]) < 2 and not s["outgroup"]}
        kept = [s for s in kept if s["label"] not in gone]
        for l in list(lengths):
            has = {s["label"] for s in kept if l in s["loci"]}
            aln = {k: v for k, v in read_fasta(aln_dir / f"{l}.fasta").items() if k in has}
            cols = [i for i in range(lengths[l]) if any(v[i] not in "-?Nn" for v in aln.values())]
            with open(aln_dir / f"{l}.fasta", "w") as fh:
                for k, v in aln.items():
                    fh.write(f">{k}\n{''.join(v[i] for i in cols)}\n")
            lengths[l] = len(cols)
    # concatenation
    order = [l for l in loci if l in lengths]
    alns = {l: read_fasta(aln_dir / f"{l}.fasta") for l in order}
    with open(out / "concatenated.fasta", "w") as fh:
        for s in kept:
            row = "".join(alns[l].get(s["label"], "-" * lengths[l]) for l in order)
            fh.write(f">{s['label']}\n{row}\n")
    pos, parts = 1, []
    for l in order:
        parts.append(f"  charset {l} = {pos}-{pos + lengths[l] - 1};")
        pos += lengths[l]
    (out / "partitions.nex").write_text("#nexus\nbegin sets;\n" + "\n".join(parts) + "\nend;\n")

    # tables
    with open(out / "specimens.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["tip_label", "name", "other_names", "voucher", "country", "type", "role", "n_loci",
                    *order, "all_records"])
        for s in kept:
            w.writerow([s["label"], s["names"][0], "; ".join(s["names"][1:]), s["voucher"], s["country"],
                        s["type"], "outgroup" if s["outgroup"] else "ingroup", len(s["loci"]),
                        *[s["loci"][l][1]["acc"] if l in s["loci"] else "" for l in order],
                        "; ".join(sorted(r["id"] for r in s["records"]))])
    with open(out / "records.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["record", "name", "filed_name", "locus", "outcome"])
        for r, why, l in report:
            w.writerow([r["id"], r["name"], r["filed_name"], l, why])
    counts = {l: sum(1 for s in kept if l in s["loci"]) for l in order}
    summary = {
        "built": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "raw": str(raw.relative_to(ROOT)), "loci": order, "alignment_lengths": lengths,
        "specimens_all": len(specimens), "specimens_kept": len(kept),
        "specimens_by_locus": counts,
        "specimens_by_n_loci": {n: sum(1 for s in kept if len(s["loci"]) == n) for n in range(1, len(order) + 1)},
        "ingroup_with_protein_locus": sum(1 for s in kept if not s["outgroup"]
                                          and set(s["loci"]) & {"tef1", "rpb1", "rpb2"}),
        "names_in_tree": len({s["names"][0] for s in kept}),
        "joined_by_published_tables": len(links),
        "outgroup_tips": [s["label"] for s in kept if s["outgroup"]],
    }
    (out / "prepare_summary.json").write_text(json.dumps(summary, indent=1))
    return summary


def concord(out: Path, threads: str, seed: str, log) -> None:
    """Gene and site concordance factors (Minh et al. 2020) on the concatenated tree. IQ-TREE 3 refuses
    --gcf together with --scfl, so they are two runs. Site concordance uses the merged partition scheme
    and models that the concatenated run chose (concat.best_scheme.nex), on the fixed tree (-te; -t would
    start a new tree search)."""
    run(["iqtree3", "-t", out / "concat.treefile", "--gcf", out / "loci.treefiles",
         "--prefix", out / "concord_gcf", "-redo"], log)
    scheme = out / "concat.best_scheme.nex"
    run(["iqtree3", "-te", out / "concat.treefile", "-s", out / "concatenated.fasta",
         "-p", scheme if scheme.exists() else out / "partitions.nex", "--scfl", "100",
         "-T", threads, "--seed", seed, "--prefix", out / "concord_scf", "-redo"], log)


def write_info(out: Path, og: list, threads: str, seed: str) -> dict:
    prep = json.loads((out / "prepare_summary.json").read_text())
    model = ""
    for line in (out / "concat.iqtree").read_text().splitlines():
        if line.startswith("Best-fit model"):
            model = line.split(":", 1)[1].strip()
    info = {"built": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), "outgroup_tips": og,
            "best_partition_model": model, "seed": seed, "threads": threads,
            "concordance": ["concord_gcf.cf.tree", "concord_scf.cf.tree"],
            "ufboot_converged": "did not converge" not in (out / "concat.log").read_text(errors="replace"),
            "versions": {"ITSx": version(["ITSx", "--help"]).replace("Version:", "").strip(),
                         "mafft": version(["mafft", "--version"]), "trimal": version(["trimal", "--version"]),
                         "iqtree": version(["iqtree3", "--version"])}}
    (out / "build_info.json").write_text(json.dumps({**prep, **info}, indent=1))
    return info


def outgroup_tips(cfg, out: Path) -> list:
    spec = read_tsv(out / "specimens.tsv")
    return [s["tip_label"] for s in spec if s["role"] == "outgroup" and
            any(a in s["all_records"] for a in cfg.get("root", []))] or \
           [s["tip_label"] for s in spec if s["role"] == "outgroup"]


def trees(G, cfg, out: Path, threads: str, seed: str, log) -> dict:
    og = outgroup_tips(cfg, out)
    prep = json.loads((out / "prepare_summary.json").read_text())
    gene_dir = out / "loci"
    gene_dir.mkdir(exist_ok=True)
    for l in prep["loci"]:
        aln = read_fasta(out / "alignments" / f"{l}.fasta")
        og_here = [o for o in og if o in aln]
        run(["iqtree3", "-s", out / "alignments" / f"{l}.fasta", "-m", "MFP", "-B", "1000", "-alrt", "1000",
             "-T", threads, "--seed", seed, "--prefix", gene_dir / l, "-redo",
             *(["-o", ",".join(og_here)] if og_here else [])], log)
    run(["iqtree3", "-s", out / "concatenated.fasta", "-p", out / "partitions.nex", "-m", "MFP+MERGE",
         "-B", "1000", "-alrt", "1000", "-T", threads, "--seed", seed, "--prefix", out / "concat",
         "-o", ",".join(og), "-redo"], log)
    with open(out / "loci.treefiles", "w") as fh:
        for l in prep["loci"]:
            fh.write((gene_dir / f"{l}.treefile").read_text())
    concord(out, threads, seed, log)
    return write_info(out, og, threads, seed)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", required=True)
    ap.add_argument("--step", choices=["prepare", "trees", "concord", "all"], default="all",
                    help="concord: only the concordance factors and build_info.json, on trees already built")
    ap.add_argument("--out")
    ap.add_argument("--threads", default="4")
    ap.add_argument("--seed", default="20261214")
    a = ap.parse_args()
    G = load_genus(a.genus)
    cfg = G.multilocus
    if not cfg:
        sys.exit(f"no \"multilocus\" block in {G.path('genus.json')}")
    out = Path(a.out) if a.out else G.path("multilocus")
    if a.step in ("prepare", "all"):
        if out.exists():
            shutil.rmtree(out)
    out.mkdir(parents=True, exist_ok=True)
    log = open(out / f"build_{a.step}.log", "w")
    if a.step in ("prepare", "all"):
        print(json.dumps(prepare(G, cfg, out, a.threads, log), indent=1))
    if a.step in ("trees", "all"):
        print(json.dumps(trees(G, cfg, out, a.threads, a.seed, log), indent=1))
    if a.step == "concord":
        concord(out, a.threads, a.seed, log)
        print(json.dumps(write_info(out, outgroup_tips(cfg, out), a.threads, a.seed), indent=1))


if __name__ == "__main__":
    main()
