"""On-the-fly reference sets: place a sequence when no curated tree fits it (rules 0.6.0).

When the orientation (orient.py) finds where a sequence belongs but the tool has no curated tree for that
group, this module builds a reference set for the job, with the same scripts that build the curated genera:

  1. Candidate genera: every genus among the NCBI RefSeq records within 3 points of the best match
     (at most 3), so a sequence that sits between two genera is judged on a tree holding both.
  2. Fetch: every ITS record of those genera from GenBank (E-utilities) and every iNaturalist observation
     with a DNA Barcode ITS field (API v1), in the same raw format as scripts/fetch/fetch_sources.js.
     Both are read to the end (engine 0.8.0: the old stop after ~1,000 iNat records missed every newer one,
     e.g. Ramaria sp. 'PNW10' for iNat 417378280). Only past a safety ceiling (MAX_*_PER_GENUS) is a fetch cut
     short, and then the result says how many records were left out.
     UNITE is not fetched (its pages are slow to read); the methods say so.
  3. build_refset.py and assign_provenance.py, unchanged: one row per physical record, NR_ copies folded
     into their GenBank records, the same rule-based provenance (type, published, expert, sequence-derived,
     unknown) and the same list of confirmed experts as the curated genera.
  4. Keep the records nearest the query (adjusted identity): up to 150, plus every type record of the
     candidate genera (up to 40), at least 10 per genus where it has them, identical sequences once.
  5. Outgroup: the nearest NCBI RefSeq type record of another family (failing that, another genus).
  6. build_tree.py, unchanged (ITSx, MAFFT, trimAl, IQ-TREE with SH-aLRT and UFBoot, rooted on the outgroup).
  7. Placement, mPTP, ASAP and identity as for a curated genus. There is no benchmark for an on-the-fly set,
     so identity uses the general fungal species threshold of Vu et al. 2019 (98.41%), and every result says
     the reference set is uncurated and the identity range uncalibrated.

Everything is written to the job's folder (MYCOVIEW_DATA_ROOT points the scripts there); nothing is added to
reference-data/. With MYCOVIEW_NO_FETCH=1 (tests, or no network) no set is built and the result says so.
"""
from __future__ import annotations

import gzip
import json
import os
import subprocess
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

from . import orient as orient_mod
from .identity import IdentityParams, align_and_score

ROOT = Path(__file__).resolve().parents[2]
SLUG = "onthefly"
MAX_GENERA = 3
MAX_REFS = 150
MAX_TYPES = 40
MIN_PER_GENUS = 10
MAX_GENBANK_PER_GENUS = 25000      # safety ceilings only; a fetch that reaches one says so in the result
MAX_INAT_PER_GENUS = 25000
GENBANK_BATCH = 200
SPECIES_THRESHOLD = 0.9841          # Vu et al. 2019, general fungal species threshold (ITS)
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
INAT = "https://api.inaturalist.org/v1/"


class Skip(Exception):
    """No on-the-fly set for this sequence; the message says why, in words for the result."""


# ----------------------------------------------------------------------------- candidates

def candidate_genera(o: dict) -> list[str]:
    """Genera of the NCBI records within 3 points of the best match, nearest first (at most 3)."""
    if not o or o.get("best_identity", 0) < orient_mod.THRESHOLDS["family"]:
        raise Skip(f"the best match in NCBI's curated set is {o.get('best_identity', 0):.1%}, below the family "
                   f"threshold ({orient_mod.THRESHOLDS['family']:.1%}), too far from any named record to choose "
                   "which genera to fetch")
    out = []
    for h in o.get("near", []):
        g = h.get("genus")
        if g and g not in out:
            out.append(g)
        if len(out) == MAX_GENERA:
            break
    if not out:
        raise Skip("no named genus among the closest records of NCBI's curated set")
    return out


def choose_outgroup(o: dict, genera: list[str], db) -> dict | None:
    """The nearest RefSeq type record of another family (else another genus), as a refset row."""
    fams = {h.get("family") for h in o.get("near", []) if h.get("genus") in genera}
    by_acc = {m["accession"]: (m, s) for m, s in zip(db.meta, db.seqs)}
    hits = list(o.get("top_all", o.get("top", [])))
    query = o.get("_query")
    order = next((h.get("order") for h in o.get("near", []) if h.get("order")), "")
    if query and order:
        # the prefilter's 300 records can all be the query's own genera: score the order's other type records too
        seen = {h["accession"] for h in hits}
        extra = [(m, s) for m, s in zip(db.meta, db.seqs) if m.get("order") == order and m["type_material"] == "yes"
                 and m.get("family") not in fams and m.get("genus") not in genera and m["accession"] not in seen]
        for m, s in extra[:400]:
            a = align_and_score(query, s, IdentityParams())
            if a.coverage_a >= 0.6:
                hits.append(dict(accession=m["accession"], identity=a.identity, type_material=True,
                                 genus=m.get("genus", ""), family=m.get("family", "")))
        hits.sort(key=lambda h: -h["identity"])
    for rule in ("family", "genus"):
        for h in hits:
            if not h["type_material"] or h.get("genus") in genera:
                continue
            if rule == "family" and (not h.get("family") or h["family"] in fams):
                continue
            m, s = by_acc[h["accession"]]
            return dict(seq_id=f"genbank:{m['accession']}", name=m["name"], provenance="type", specimen="",
                        source_url=f"https://www.ncbi.nlm.nih.gov/nuccore/{m['accession']}",
                        curator="on-the-fly outgroup (nearest RefSeq type of another " + rule + ")",
                        note=f"TYPE MATERIAL (NCBI RefSeq); {m.get('family') or '?'}; {m['title']}", sequence=s)
    return None


# ----------------------------------------------------------------------------- fetch (as fetch_sources.js)

class Net:
    def __init__(self, gap: dict | None = None):
        self.next = {}
        self.gap = gap or {"eutils.ncbi.nlm.nih.gov": 0.4, "api.inaturalist.org": 1.1}

    def get(self, url: str, tries: int = 4) -> bytes:
        host = urllib.parse.urlparse(url).netloc
        for i in range(tries):
            wait = self.next.get(host, 0) - time.time()
            if wait > 0:
                time.sleep(wait)
            self.next[host] = time.time() + self.gap.get(host, 0.5)
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "mycoview-placement (on-the-fly reference set)"})
                with urllib.request.urlopen(req, timeout=120) as r:
                    return r.read()
            except Exception:
                if i == tries - 1:
                    raise
                time.sleep(2 * (i + 1))
        raise RuntimeError("unreachable")


def fetch_genbank(genus: str, net: Net, report: dict | None = None) -> list[dict]:
    """Every ITS record of the genus: type records first, then the rest through the E-utilities history server
    (esearch alone stops at 10,000 ids). report, if given, gets {total, fetched, complete}."""
    term = f'{genus}[Organism] AND (ITS OR "internal transcribed spacer" OR 5.8S)'
    search = lambda t, n, **kw: json.loads(net.get(EUTILS + "esearch.fcgi?" + urllib.parse.urlencode(
        dict(db="nucleotide", retmode="json", retmax=n, term=t, **kw))))["esearchresult"]
    type_ids = search(f"({term}) AND sequence_from_type[Filter]", 10000)["idlist"]
    hist = search(term, 0, usehistory="y")
    total = int(hist.get("count", 0))
    batches = [dict(id=",".join(type_ids[i:i + GENBANK_BATCH])) for i in range(0, len(type_ids), GENBANK_BATCH)]
    batches += [dict(WebEnv=hist["webenv"], query_key=hist["querykey"], retstart=i, retmax=GENBANK_BATCH)
                for i in range(0, min(total, MAX_GENBANK_PER_GENUS), GENBANK_BATCH)]
    type_ids = set(type_ids)
    out, seen = [], set()
    for batch in batches:
        xml = net.get(EUTILS + "efetch.fcgi?" + urllib.parse.urlencode(
            dict(db="nucleotide", rettype="gb", retmode="xml", **batch)))
        for s in ET.fromstring(xml).findall("GBSeq"):
            txt = lambda tag: (s.findtext(tag) or "").strip()
            if txt("GBSeq_accession-version") in seen:
                continue
            seen.add(txt("GBSeq_accession-version"))
            quals = {}
            for f in s.findall("GBSeq_feature-table/GBFeature"):
                if f.findtext("GBFeature_key") != "source":
                    continue
                for qu in f.findall("GBFeature_quals/GBQualifier"):
                    k, v = qu.findtext("GBQualifier_name"), qu.findtext("GBQualifier_value") or ""
                    if k:
                        quals[k] = quals[k] + "; " + v if k in quals else v
            refs = [f"{r.findtext('GBReference_title') or ''} | {r.findtext('GBReference_journal') or ''} | "
                    f"{r.findtext('GBReference_pubmed') or ''} | " for r in s.findall("GBSeq_references/GBReference")]
            gi = next((x.text[3:] for x in s.findall("GBSeq_other-seqids/GBSeqid") if (x.text or "").startswith("gi|")), "")
            out.append(dict(acc=txt("GBSeq_accession-version"), gi=gi, def_=txt("GBSeq_definition"),
                            org=txt("GBSeq_organism"), voucher=quals.get("specimen_voucher", ""),
                            isolate=quals.get("isolate", ""), strain=quals.get("strain", ""),
                            culture=quals.get("culture_collection", ""), type_material=quals.get("type_material", ""),
                            country=quals.get("geo_loc_name") or quals.get("country", ""),
                            collected_by=quals.get("collected_by", ""), identified_by=quals.get("identified_by", ""),
                            collection_date=quals.get("collection_date", ""), note=quals.get("note", ""),
                            refs=" || ".join(refs), seq=txt("GBSeq_sequence").upper(),
                            ncbi_type_filter="yes" if gi in type_ids else ""))
    for g in out:                                   # the JS fetch writes "def"; keep the same key
        g["def"] = g.pop("def_")
    if report is not None:
        report.update(total=max(total, len(out)), fetched=len(out), complete=total <= MAX_GENBANK_PER_GENUS)
    return out


def inat_taxon_id(genus: str, net: Net) -> int | None:
    j = json.loads(net.get(INAT + "taxa?" + urllib.parse.urlencode(dict(q=genus, rank="genus", is_active="true"))))
    for t in j.get("results", []):
        if t.get("name", "").lower() == genus.lower():
            return t["id"]
    return None


def fetch_inat(taxon_id: int, net: Net, field: str = "DNA Barcode ITS", report: dict | None = None) -> list[dict]:
    """Every observation of the taxon with the ITS field, oldest first, read to the last page.
    report, if given, gets {total, fetched, complete} (fetched counts observations read, usable or not)."""
    out, above, read, total, complete = [], 0, 0, None, False
    while read < MAX_INAT_PER_GENUS:
        page = json.loads(net.get(INAT + "observations?" + urllib.parse.urlencode(
            {"taxon_id": taxon_id, f"field:{field}": "", "per_page": 200, "order_by": "id", "order": "asc",
             "id_above": above})))
        if total is None:
            total = int(page.get("total_results") or 0)
        res = page.get("results", [])
        if not res:
            complete = True
            break
        read += len(res)
        for o in res:
            fields = {}
            for ofv in o.get("ofvs", []):
                v = ofv.get("value") or ""
                name = ofv.get("name", "")
                seqlike = ("DNA Barcode" in name or "Sequence Variant" in name) and len(v) >= 50 and all(
                    c in "ACGTRYKMSWBDHVN- \n\r\t" for c in v.upper())
                fields[name] = {"seq": "".join(v.split()).upper()} if seqlike else v
            its = fields.pop(field, None)
            if not isinstance(its, dict):
                continue
            out.append(dict(id=o["id"], taxon=(o.get("taxon") or {}).get("name", ""),
                            rank=(o.get("taxon") or {}).get("rank", ""), quality=o.get("quality_grade", ""),
                            license=o.get("license_code") or "", observed_on=o.get("observed_on") or "",
                            place=o.get("place_guess") or "", n_ids=len(o.get("identifications") or []),
                            fields=fields, its=its["seq"]))
        above = res[-1]["id"]
    else:
        complete = read >= (total or 0)
    if report is not None:
        report.update(total=max(total or 0, read), fetched=read, complete=complete)
    return out


def pack(genbank: list, inat: list, genera: list, taxon_ids: dict, fetched: str) -> dict:
    """The raw snapshot layout of scripts/pack_raw_snapshot.py (every sequence once, records point to it)."""
    seqs, index = [], {}

    def idx(s):
        s = s.strip().upper()
        if s not in index:
            index[s] = len(seqs)
            seqs.append(s)
        return index[s]
    gb = [{**g, "seq": idx(g["seq"])} for g in genbank if g.get("seq")]
    ina = []
    for o in inat:
        fields = {k: (idx(v["seq"]) if isinstance(v, dict) and v.get("seq") else v) for k, v in o["fields"].items()}
        ina.append({**o, "fields": fields, "its": idx(o["its"])})
    return {"fetched": fetched, "sources": {
        "genbank": "NCBI E-utilities esearch/efetch nucleotide; term: <genus>[Organism] AND (ITS OR \"internal "
                   f"transcribed spacer\" OR 5.8S), every record (safety ceiling {MAX_GENBANK_PER_GENUS} per genus); genera: {', '.join(genera)}",
        "inat": f"iNaturalist API v1 observations with DNA Barcode ITS, every page (safety ceiling {MAX_INAT_PER_GENUS} per genus); taxa {taxon_ids}",
        "unite": "not fetched for on-the-fly sets",
        "note": "fetched for one placement job; iNat observer logins and coordinates not kept"},
        "seqs": seqs, "genbank": gb, "inat": ina, "unite": []}


# ----------------------------------------------------------------------------- build

def _run(cmd: list, env: dict, log: Path) -> None:
    with open(log, "a") as fh:
        fh.write("$ " + " ".join(map(str, cmd)) + "\n")
        fh.flush()
        p = subprocess.run(list(map(str, cmd)), stdout=fh, stderr=subprocess.STDOUT, env=env)
    if p.returncode:
        tail = log.read_text().strip().splitlines()[-4:]
        raise RuntimeError(f"{Path(str(cmd[1])).name} stopped: " + " | ".join(tail)[-800:])


def _read_tsv(p: Path) -> list[dict]:
    import csv
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _write_tsv(p: Path, rows: list[dict], cols: list[str]) -> None:
    import csv
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def select(rows: list[dict], queries: list[str], genera: list[str]) -> tuple[list[dict], dict]:
    """Records nearest any of the queries plus the candidate genera's types, identical sequences once."""
    scored = []
    for r in rows:
        s = r["sequence"]
        if len(s) < 200 or sum(c not in "ACGT" for c in s) > 0.01 * len(s):
            continue
        best = None
        for query in queries:
            a = align_and_score(query, s, IdentityParams())
            if a.coverage_a >= 0.6 and (best is None or a.identity > best):
                best = a.identity
        if best is None:
            continue
        r = dict(r, _id=best, _genus=(r["name"].split() or [""])[0])
        scored.append(r)
    scored.sort(key=lambda r: (-r["_id"], r["provenance"] != "type"))
    keep, seen = [], set()

    def add(r):
        if r["seq_id"] in {k["seq_id"] for k in keep} or r["sequence"] in seen:
            return False
        seen.add(r["sequence"])
        keep.append(r)
        return True
    types = [r for r in scored if r["provenance"] == "type" and r["_genus"] in genera][:MAX_TYPES]
    for r in types:
        add(r)
    for g in genera:
        n = sum(1 for k in keep if k["_genus"] == g)
        for r in (x for x in scored if x["_genus"] == g):
            if n >= MIN_PER_GENUS:
                break
            n += add(r)
    for r in scored:
        if len(keep) >= MAX_REFS + len(types):
            break
        add(r)
    stats = dict(fetched_rows=len(rows), usable=len(scored), kept=len(keep),
                 types=sum(1 for k in keep if k["provenance"] == "type"),
                 by_genus={g: sum(1 for k in keep if k["_genus"] == g) for g in genera},
                 nearest=keep and max(k["_id"] for k in keep), farthest=keep and min(k["_id"] for k in keep))
    return keep, stats


def build(queries: list[str], o: dict, workdir: Path, *, threads: int = 4, bin_path: str = "", db=None,
          net: Net | None = None, progress=lambda s: None) -> dict:
    """Build the on-the-fly reference set and tree for one sequence. Returns
    {root, slug, genera, stats, outgroup, name}; raises Skip (no set: the reason) or RuntimeError (a step failed)."""
    if os.environ.get("MYCOVIEW_NO_FETCH"):
        raise Skip("fetching is switched off on the analysis computer (MYCOVIEW_NO_FETCH)")
    db = db or orient_mod.load_db()
    genera = candidate_genera(o)
    outgroup = choose_outgroup(o, genera, db)
    if not outgroup:
        raise Skip("no type record of another genus near enough in NCBI's curated set to root the tree")
    net = net or Net()
    root = Path(workdir) / "onthefly_root"
    gdir = root / SLUG
    (gdir / "raw").mkdir(parents=True, exist_ok=True)
    genbank, inat, taxa, coverage = [], [], {}, {}
    for g in genera:
        progress(f"fetching {g} records from GenBank and iNaturalist")
        coverage[g] = dict(genbank={}, inat={})
        genbank += fetch_genbank(g, net, coverage[g]["genbank"])
        tid = inat_taxon_id(g, net)
        taxa[g] = tid
        if tid:
            inat += fetch_inat(tid, net, report=coverage[g]["inat"])
    fetched = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    (gdir / "raw" / "sources.json.gz").write_bytes(gzip.compress(json.dumps(pack(genbank, inat, genera, taxa, fetched),
                                                                             separators=(",", ":")).encode(), mtime=0))
    name = " + ".join(genera) + " (on-the-fly)"
    (gdir / "genus.json").write_text(json.dumps(dict(
        genus=name, outgroup=[outgroup["seq_id"]], outgroup_decided_by=outgroup["curator"],
        raw_snapshot="raw/sources.json.gz", neighbour_files=[], mptp_mode="auto"), indent=1))
    env = dict(os.environ, MYCOVIEW_DATA_ROOT=str(root),
               PATH=(bin_path + os.pathsep if bin_path else "") + os.environ.get("PATH", ""))
    log = gdir / "build.log"
    progress(f"building the reference set ({len(genbank)} GenBank, {len(inat)} iNaturalist records)")
    _run([sys.executable, ROOT / "scripts" / "build_refset.py", "--genus", SLUG], env, log)
    _run([sys.executable, ROOT / "scripts" / "assign_provenance.py", "--genus", SLUG], env, log)
    rows = _read_tsv(gdir / "refset.tsv")
    cols = list(rows[0].keys()) if rows else ["seq_id", "name", "provenance", "specimen", "source_url", "curator", "note", "sequence"]
    keep, stats = select(rows, queries, genera)
    if len(keep) < 4:
        raise Skip(f"only {len(keep)} usable records found for {', '.join(genera)}: too few to build a tree")
    # the genus of the record nearest the sequence is the ingroup; the other candidate genera stay on the tree as
    # labelled neighbours (as on a curated tree), so mPTP and ASAP delimit species inside one genus only
    ingroup = keep_genus = max(keep, key=lambda r: r["_id"])["_genus"]
    inner = [r for r in keep if r["_genus"] == ingroup]
    outer = [r for r in keep if r["_genus"] != ingroup]
    if len(inner) < 4:
        raise Skip(f"only {len(inner)} usable records of {ingroup}: too few to build a tree")
    stats.update(ingroup=keep_genus, ingroup_records=len(inner), neighbour_records=len(outer))
    (gdir / "refset_fetched.tsv").write_bytes((gdir / "refset.tsv").read_bytes())
    _write_tsv(gdir / "refset.tsv", inner, cols)
    _write_tsv(gdir / "neighbour_lineages.tsv", outer, cols)
    _write_tsv(gdir / "outgroup_candidates.tsv", [outgroup], cols)
    others = [g for g in genera if g != ingroup]
    name = f"{ingroup} (on-the-fly" + (f"; neighbours {', '.join(others)})" if others else ")")
    cfg = json.loads((gdir / "genus.json").read_text())
    cfg.update(genus=name, neighbour_files=["neighbour_lineages.tsv"] if outer else [])
    (gdir / "genus.json").write_text(json.dumps(cfg, indent=1))
    progress(f"building the tree ({len(keep)} references, outgroup {outgroup['name']})")
    _run([sys.executable, ROOT / "scripts" / "build_tree.py", "--genus", SLUG, "--threads", str(threads)], env, log)
    (gdir / "benchmark").mkdir(exist_ok=True)
    (gdir / "benchmark" / "calibration.json").write_text(json.dumps(dict(
        genus=name, source="general",
        note=("Not benchmarked: an on-the-fly reference set. The identity range is the general fungal species "
              "threshold of Vu et al. 2019 (98.41%), not one measured for these genera."),
        identity=dict(range_lower_bound=SPECIES_THRESHOLD, source="Vu et al. 2019, general"),
        pendant=dict(cutoff=0.15, source="tool default")), indent=1))
    info = dict(root=str(root), slug=SLUG, name=name, genera=genera, stats=stats, outgroup=outgroup["name"],
                outgroup_accession=outgroup["seq_id"], fetched=fetched, genbank=len(genbank), inat=len(inat),
                inat_taxa=taxa, coverage=coverage)
    (gdir / "onthefly.json").write_text(json.dumps(info, indent=1))
    return info
