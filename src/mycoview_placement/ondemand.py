"""On-the-fly reference sets: place a sequence when no curated tree fits it (rules 0.6.0).

When the orientation (orient.py) finds where a sequence belongs but the tool has no curated tree for that
group, this module builds a reference set for the job, with the same scripts that build the curated genera:

  1. Candidate genera: every genus among the NCBI RefSeq records within 3 points of the best match
     (at most 3), so a sequence that sits between two genera is judged on a tree holding both.
     When NCBI's curated set can't name the genus (best match below the genus threshold, 94.3%), the genus
     may simply have no record there (Camarophyllopsis has none: iNat 375587948 was 80% to everything in
     it, yet 100% to GenBank records). Then two more leads are used (rules 0.9.0): an NCBI BLAST search of
     GenBank (megablast, core_nt, fungi), and the genus in the name filed with the record (the label the
     website gives an iNaturalist or GenBank record). Leads are pooled by identity; the genera within 3
     points of the best go on the tree, and the filed genus is always fetched. These names only choose what
     to fetch; they are never counted as support.
  2. Fetch: every ITS record of those genera from GenBank (E-utilities; 100 to 10,000 bases, so genome and
     chromosome records are left out) and every iNaturalist observation
     with a DNA Barcode ITS field (API v1), in the same raw format as scripts/fetch/fetch_sources.js.
     Both are read to the end (engine 0.8.0: the old stop after ~1,000 iNat records missed every newer one,
     e.g. Ramaria sp. 'PNW10' for iNat 417378280). Only past a safety ceiling (MAX_*_PER_GENUS) is a fetch cut
     short, and then the result says how many records were left out.
     UNITE is not fetched (its pages are slow to read); the methods say so.
  3. build_refset.py and assign_provenance.py, unchanged: one row per physical record, NR_ copies folded
     into their GenBank records, the same rule-based provenance (type, published, expert, sequence-derived,
     unknown) and the same list of confirmed experts as the curated genera.
  4. Keep the sequences nearest the query (adjusted identity), counted as distinct sequences, not records
     (rules 0.10.0): up to 150, plus every type record of the candidate genera (up to 40), at least 10 per genus
     where it has them, and one record of each documented species the tree would otherwise lack (up to 40).
     Every record carrying a chosen sequence is kept; on the tree, records with the same name and identical ITS
     share one tip (share_identical_tips) and are listed as its identical copies.
  5. Outgroup: the nearest NCBI RefSeq type record of another family (failing that, another genus).
  6. build_tree.py, unchanged (ITSx, MAFFT, trimAl, IQ-TREE with SH-aLRT and UFBoot, rooted on the outgroup).
  7. Placement, mPTP, ASAP and identity as for a curated genus. There is no benchmark for an on-the-fly set,
     so identity uses the general fungal species threshold of Vu et al. 2019 (98.41%), and every result says
     the reference set is uncurated and the identity range uncalibrated.

If no such set can be had (the best match is below the family threshold, fetching is off, too few records, or a
step fails), build_broad() makes a broad tree from NCBI's curated set alone (rules 0.7.0, end of this file), so
every sequence is placed on some tree; the verdict on a broad tree is always unresolved.

Everything is written to the job's folder (MYCOVIEW_DATA_ROOT points the scripts there); nothing is added to
reference-data/. With MYCOVIEW_NO_FETCH=1 (tests, or no network) no set is built and the result says so.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timedelta, timezone
from pathlib import Path

from . import orient as orient_mod
from .identity import IdentityParams, align_and_score
from .provenance import Provenance, counts_as_support

ROOT = Path(__file__).resolve().parents[2]
SLUG = "onthefly"
MAX_GENERA = 3
MAX_REFS = 150
MAX_TYPES = 40
MIN_PER_GENUS = 10
MAX_COPIES = 10         # records of one name on one sequence sent to the tree builder; the rest are listed
MAX_LINEAGES = 40       # documented species added so the tree covers the genus's named lineages
MAX_GENBANK_PER_GENUS = 25000      # safety ceilings only; a fetch that reaches one says so in the result
MAX_INAT_PER_GENUS = 25000
GENBANK_BATCH = 200
MIN_SLEN, MAX_SLEN = 100, 10000   # GenBank records outside this length are not ITS records
SPECIES_THRESHOLD = 0.9841          # Vu et al. 2019, general fungal species threshold (ITS)
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
INAT = "https://api.inaturalist.org/v1/"
BLAST = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
BLAST_DB = "core_nt"               # NCBI's default nucleotide database for web BLAST since 2024
BLAST_HITS = 100
BLAST_MAX_WAIT = 300               # seconds per search; NCBI asks that one search be polled at most once a minute
BLAST_TRIES = 2                    # a search still waiting is dropped and sent once more (searches can stall at
                                   # NCBI: two from the Mac on 14 Dec 2026 stayed WAITING over 30 minutes, while
                                   # the same search sent again was READY in 1.3 minutes)
BLAST_MIN_COVER = 0.6              # a BLAST hit must cover this share of the query to count as a lead
CANDIDATE_WINDOW = 0.03            # genera within 3 points of the best lead go on the tree
NEIGHBOUR_TYPES_PER_GENUS = 3      # rules 0.11.0: type sequences of each neighbouring genus put on the tree
NEIGHBOUR_TYPES_MAX = 30           # at most this many in all
NEIGHBOUR_GENERA_MIN = 2           # fewer neighbouring genera in the family: take more from the order
SUPPORT_SH, SUPPORT_UF = 80.0, 95.0  # a well-supported group (IQ-TREE's guidance), as place_queries.py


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


# ----------------------------------------------------------------------------- more leads (rules 0.9.0)

_NOT_GENUS = re.compile(r"(?i)^(uncultured|unidentified|unclassified|unknown|fungal|fungi|fungus|environmental|"
                        r"mycorrhizal|endophytic|soil|basidiomycete|ascomycete|agaricomycete|agaric|mushroom)$"
                        r"|(ales|aceae|mycetes|mycota|mycotina|mycetidae|ineae|phyceae)$")


def plausible_genus(word: str) -> bool:
    """A capitalised single word that is not a higher rank or a placeholder ('Uncultured', 'Clavariaceae')."""
    return bool(re.fullmatch(r"[A-Z][a-z]{2,}", word or "")) and not _NOT_GENUS.search(word)


def filed_genus(label: str) -> str:
    """The genus in the name filed with a record, as the website labels it: iNat_<number>_<name> or
    <accession>_<name> (e.g. iNat_375587948_Camarophyllopsis_sp._'VA01', OR238881.1_Clitocybula_fuscostriata).
    '' for any other label (a pasted sequence is 'query_1')."""
    m = re.match(r"(?i)^(?:inat[_:#-]?\d+|[A-Z]{1,6}_?\d{5,}(?:\.\d+)?)_+([A-Za-z]+)", label or "")
    g = m.group(1) if m else ""
    g = g[:1].upper() + g[1:]
    return g if plausible_genus(g) else ""


class BlastError(Exception):
    pass


def blast_hits(query: str, net: "Net", *, sleep=time.sleep, max_wait: int = BLAST_MAX_WAIT,
               tries: int = BLAST_TRIES) -> dict:
    """NCBI BLAST (URL API) of the sequence against GenBank's nucleotide records of fungi: megablast, core_nt,
    Fungi[Organism]. Returns {rid, database, searched, hits: [{accession, name, genus, identity, cover}], tries},
    best first. Polls as NCBI's guidelines ask (no sooner than the estimate, then once a minute); a search with
    no answer after max_wait is dropped and sent again, up to tries searches in all."""
    stalled = []
    for i in range(tries):
        try:
            out = _blast_once(query, net, sleep=sleep, max_wait=max_wait)
            out["tries"] = i + 1
            return out
        except _Stalled as e:
            stalled.append(str(e))
    raise BlastError(f"NCBI BLAST gave no answer: searches {', '.join(stalled)} each waited "
                     f"{max_wait // 60} minutes")


class _Stalled(Exception):
    pass


def _blast_once(query: str, net: "Net", *, sleep, max_wait: int) -> dict:
    put = net.get(BLAST + "?" + urllib.parse.urlencode(dict(
        CMD="Put", PROGRAM="blastn", MEGABLAST="on", DATABASE=BLAST_DB, ENTREZ_QUERY="Fungi[Organism]",
        HITLIST_SIZE=BLAST_HITS, QUERY=query, TOOL="mycoview-placement"))).decode("utf-8", "replace")
    m = re.search(r"RID = (\S+)", put)
    if not m:
        raise BlastError("NCBI BLAST did not accept the search")
    rid = m.group(1)
    rtoe = re.search(r"RTOE = (\d+)", put)
    waited = min(max(int(rtoe.group(1)) if rtoe else 30, 10), 120)
    sleep(waited)
    while True:
        info = net.get(BLAST + "?" + urllib.parse.urlencode(dict(CMD="Get", FORMAT_OBJECT="SearchInfo", RID=rid))
                       ).decode("utf-8", "replace")
        st = re.search(r"Status=(\w+)", info)
        st = st.group(1) if st else "UNKNOWN"
        if st == "READY":
            break
        if st != "WAITING":
            raise BlastError(f"NCBI BLAST search {rid} ended with status {st}")
        if waited >= max_wait:
            raise _Stalled(rid)
        sleep(60)
        waited += 60
    j = json.loads(net.get(BLAST + "?" + urllib.parse.urlencode(dict(CMD="Get", FORMAT_TYPE="JSON2_S", RID=rid))))
    search = j["BlastOutput2"][0]["report"]["results"]["search"]
    qlen = max(1, int(search.get("query_len") or len(query)))
    hits = []
    for h in search.get("hits", []):
        d = (h.get("description") or [{}])[0]
        hs = (h.get("hsps") or [{}])[0]
        if not hs.get("align_len"):
            continue
        name = d.get("sciname") or ""
        hits.append(dict(accession=d.get("accession", ""), name=name, genus=(name.split() or [""])[0],
                         identity=hs["identity"] / hs["align_len"],
                         cover=(abs(hs["query_to"] - hs["query_from"]) + 1) / qlen))
    hits.sort(key=lambda h: -h["identity"])
    return dict(rid=rid, database=BLAST_DB, searched=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                hits=hits)


def genus_family(genus: str, net: "Net") -> str:
    """The family NCBI Taxonomy files the genus under ('' if none or not found)."""
    try:
        ids = json.loads(net.get(EUTILS + "esearch.fcgi?" + urllib.parse.urlencode(dict(
            db="taxonomy", retmode="json", term=f"{genus}[Scientific Name] AND genus[Rank]"))))["esearchresult"]["idlist"]
        if not ids:
            return ""
        x = ET.fromstring(net.get(EUTILS + "efetch.fcgi?" + urllib.parse.urlencode(dict(db="taxonomy", retmode="xml",
                                                                                         id=ids[0]))))
        for t in x.findall("Taxon/LineageEx/Taxon"):
            if t.findtext("Rank") == "family":
                return t.findtext("ScientificName") or ""
    except Exception:
        pass
    return ""


def choose_candidates(o: dict, query: str = "", label: str = "", net: "Net | None" = None, *,
                      blast=None) -> dict:
    """The genera to fetch for one sequence, and where each lead came from:
    {genera, leads: [{genus, identity, source, record}], filed, blast: {rid, ...} | None, blast_error, text}.

    NCBI's curated set names the genus (best match at or above the genus threshold): as candidate_genera().
    Otherwise its leads are pooled with an NCBI BLAST search of GenBank and the genus of the filed name, so a
    genus with no record in the curated set can still get a tree. Raises Skip when no lead is near enough."""
    best_rs = (o or {}).get("best_identity", 0)
    no_fetch = bool(os.environ.get("MYCOVIEW_NO_FETCH"))
    if best_rs >= orient_mod.THRESHOLDS["genus"] or no_fetch or (net is None and blast is None):
        genera = candidate_genera(o)
        return dict(genera=genera, leads=[], filed="", blast=None, blast_error="",
                    text=f"the genera of the closest records in NCBI's curated set ({', '.join(genera)})")
    leads: dict[str, dict] = {}

    def lead(g, ident, source, rec):
        if plausible_genus(g) and (g not in leads or ident > leads[g]["identity"]):
            leads[g] = dict(genus=g, identity=ident, source=source, record=rec)
    for h in (o or {}).get("top_all") or (o or {}).get("near") or []:
        if h.get("genus") and h.get("query_covered", 1) >= orient_mod.MIN_COVER:
            lead(h["genus"], h["identity"], "NCBI's curated set", h.get("accession", ""))
    bl, err = None, ""
    try:
        bl = blast(query) if blast else blast_hits(query, net)
        for h in bl["hits"]:
            if h["cover"] >= BLAST_MIN_COVER:
                lead(h["genus"], h["identity"], "GenBank (NCBI BLAST)", h["accession"])
    except Exception as e:           # BLAST is a help, not a requirement: say so and go on without it
        err = f"NCBI BLAST could not be used ({str(e)[:200]})"
    filed = filed_genus(label)
    ranked = sorted(leads.values(), key=lambda d: -d["identity"])
    best = ranked[0]["identity"] if ranked else 0.0
    genera = [d["genus"] for d in ranked if d["identity"] >= best - CANDIDATE_WINDOW][:MAX_GENERA]
    if best < orient_mod.THRESHOLDS["family"]:
        genera = []                  # too far from every named record to choose by sequence
    if filed and filed not in genera:
        genera.append(filed)
    if not genera:
        why = (f"the best match in NCBI's curated set is {best_rs:.1%}"
               + (f" and in GenBank (NCBI BLAST) {max((h['identity'] for h in bl['hits'] if h['cover'] >= BLAST_MIN_COVER), default=0):.1%}"
                  if bl else "")
               + f", below the family threshold ({orient_mod.THRESHOLDS['family']:.1%}), too far from any named "
               "record to choose which genera to fetch" + (f"; {err}" if err else ""))
        raise Skip(why)
    parts = []
    for g in genera:
        d = leads.get(g)
        if d and d["identity"] >= best - CANDIDATE_WINDOW and best >= orient_mod.THRESHOLDS["family"]:
            src = d["source"] + (f", search {bl['rid']}" if bl and d["source"].startswith("GenBank") else "")
            parts.append(f"{g} ({d['identity']:.1%} to {d['record']} in {src})")
        else:
            parts.append(f"{g} (the genus in the name filed with the record)")
    text = ("NCBI's curated set can't name the genus (best match " + f"{best_rs:.1%}" + "), so the leads were pooled: "
            + "; ".join(parts) + (f". {err}" if err else "")
            + ". These names only choose which records to fetch; they are not counted as support")
    return dict(genera=genera, leads=ranked[:10], filed=filed, blast=(None if bl is None else
                dict(rid=bl["rid"], database=bl["database"], searched=bl["searched"], hits=len(bl["hits"]),
                     tries=bl.get("tries", 1))),
                blast_error=err, text=text)


def choose_outgroup(o: dict, genera: list[str], db, extra_families: set | None = None) -> dict | None:
    """The nearest RefSeq type record of another family (else another genus), as a refset row.
    extra_families: the families of candidate genera that have no record in NCBI's curated set."""
    fams = {h.get("family") for h in o.get("near", []) if h.get("genus") in genera} | set(extra_families or ())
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


def _type_row(m: dict, s: str, curator: str) -> dict:
    return dict(seq_id=f"genbank:{m['accession']}", name=m["name"], provenance="type", specimen="",
                source_url=f"https://www.ncbi.nlm.nih.gov/nuccore/{m['accession']}", curator=curator,
                note=f"TYPE MATERIAL (NCBI RefSeq); {m.get('family') or '?'}; {m['title']}", sequence=s)


def neighbour_types(queries: list[str], ingroup: str, genera: list[str], db, family: str, skip=()) -> list[dict]:
    """Type sequences of the genera next to the ingroup, so the tree tests the genus as well as the species
    (rules 0.11.0).

    Before 0.11.0 an on-the-fly tree held the candidate genera's own records and one outgroup from another
    family, so it could say which species a sequence sits with but not whether it is in that genus at all: the
    Camarophyllopsis tree for iNat 375587948 had no Hodophilus or Clavaria on it. Now the NCBI RefSeq type
    records of the other genera in the ingroup's family go on the tree as labelled neighbours: the nearest
    NEIGHBOUR_TYPES_PER_GENUS of each genus, nearest genera first, at most NEIGHBOUR_TYPES_MAX. When the family
    has fewer than NEIGHBOUR_GENERA_MIN other genera with a usable record, the nearest genera of other families
    in the same order fill in. skip: seq_ids already on the tree (the outgroup)."""
    by_genus: dict[str, list] = {}
    order = next((m.get("order") for m in db.meta if m.get("genus") == ingroup and m.get("order")), "")
    if not order and family:
        order = next((m.get("order") for m in db.meta if m.get("family") == family and m.get("order")), "")
    for tier in ("family", "order"):
        if tier == "order" and (len(by_genus) >= NEIGHBOUR_GENERA_MIN or not order):
            break
        for m, sq in zip(db.meta, db.seqs):
            g = m.get("genus", "")
            if (m.get("type_material") != "yes" or not g or g in genera or g == ingroup
                    or f"genbank:{m['accession']}" in skip):
                continue
            if tier == "family" and (not family or m.get("family") != family):
                continue
            if tier == "order" and (m.get("order") != order or m.get("family") == family):
                continue
            best = None
            for q in queries:
                a = align_and_score(q, sq, IdentityParams())
                if a.coverage_a >= 0.6 and (best is None or a.identity > best):
                    best = a.identity
            if best is not None:
                by_genus.setdefault(g, []).append((best, m, sq, tier))
    ranked = sorted(by_genus.items(), key=lambda kv: -max(x[0] for x in kv[1]))
    out = []
    for g, rows in ranked:
        for best, m, sq, tier in sorted(rows, key=lambda x: -x[0])[:NEIGHBOUR_TYPES_PER_GENUS]:
            if len(out) >= NEIGHBOUR_TYPES_MAX:
                return out
            where = f"another {family} genus" if tier == "family" else f"a genus of another family in {order}"
            out.append(dict(_type_row(m, sq, f"on-the-fly neighbour: NCBI RefSeq type of {where}, added to test "
                                             f"whether the sequence is {ingroup} (rules 0.11.0)"), _id=best, _genus=g))
    return out


def misfits(tree_text: str, tips: list[dict], ingroup: str) -> list[dict]:
    """Records filed under the ingroup genus that sit among another genus's type sequences (rules 0.11.0).

    GenBank keeps old names: every "Camarophyllopsis phaeophylla" is Hodophilus phaeophyllus, and a genus
    fetch brings them in as Camarophyllopsis. A record is taken out of the ingroup (shown as a neighbour, never
    counted as support for the ingroup's species) when it sits in the group formed by another genus's type
    sequences on the tree, and that group is trustworthy:
      - it is the largest well-supported group (SH-aLRT >= 80, UFBoot >= 95) that holds that genus's type
        sequences (at least 2) and no type sequence of any other genus on the tree,
      - it holds no type sequence of the ingroup,
      - and it holds at most half of the ingroup's records (a group that size is no longer "another genus").
    Documented records of the ingroup inside do not stop it: GenBank's "C. phaeophylla" records cite the paper
    that calls them Hodophilus.
    Returns [{tip_label, seq_id, name, genus, support, types}] for the records taken out."""
    root = _parse_newick(tree_text)
    info = {t["tip_label"]: t for t in tips}
    ingroup_tips = {k for k, t in info.items() if t["role"] == "ingroup"}
    types_of: dict[str, set] = {}
    for k, t in info.items():
        if t["role"].startswith("neighbour") and t["provenance"] == "type":
            types_of.setdefault((t["name"].split() or [""])[0], set()).add(k)
    out, taken = [], set()

    def clean(node, types):
        """The group at node holds only this genus's types (all of them), no ingroup type and at most half the
        ingroup: (inside, support or None when not well supported), else None (stop climbing)."""
        if node is None or node.parent is None:
            return None
        below = set(_tips(node))
        inside = below & ingroup_tips
        if any(info[k]["provenance"] == "type" for k in inside) or len(inside) > len(ingroup_tips) / 2:
            return None
        other_types = {k for k in below if info[k]["provenance"] == "type" and k not in ingroup_tips
                       and info[k]["role"] != "outgroup"}
        if other_types != types:
            return None              # the group holds another genus's types as well: not this genus's group
        sh, uf = _support(node.label)
        ok = sh is not None and sh >= SUPPORT_SH and uf >= SUPPORT_UF
        return inside, (f"{sh:g}/{uf:g}" if ok else None)
    for g, types in sorted(types_of.items()):
        if len(types) < 2 or g == ingroup:
            continue
        # climb from the group the genus's types form while it stays this genus's group; the largest
        # well-supported group on the way decides (the types' own group can be weakly supported: Hodophilus on
        # the iNat 375587948 tree was 84.7/55, its parent 100/100 with 16 records filed as Camarophyllopsis)
        node, best = _mrca(root, types), None
        while node is not None:
            got = clean(node, types)
            if got is None:
                break
            if got[1]:
                best = got
            node = node.parent
        if not best or not best[0]:
            continue
        inside, sup = best
        for k in sorted(inside - taken):
            taken.add(k)
            out.append(dict(tip_label=k, seq_id=info[k]["seq_id"], name=info[k]["name"], genus=g,
                            support=sup, types=len(types)))
    return out


class _N:
    __slots__ = ("name", "label", "children", "parent")

    def __init__(self):
        self.name, self.label, self.children, self.parent = "", "", [], None


def _parse_newick(text: str) -> "_N":
    text = text.strip().rstrip(";")
    pos = 0

    def parse():
        nonlocal pos
        n = _N()
        if text[pos] == "(":
            pos += 1
            while True:
                c = parse()
                c.parent = n
                n.children.append(c)
                if text[pos] == ",":
                    pos += 1
                    continue
                pos += 1
                break
        m = re.match(r"([^:,()\[\];]*)(?::[0-9.eE+-]+)?", text[pos:])
        pos += m.end()
        if n.children:
            n.label = m.group(1)
        else:
            n.name = m.group(1)
        return n
    return parse()


def _tips(n: "_N"):
    if not n.children:
        yield n.name
    for c in n.children:
        yield from _tips(c)


def _mrca(root: "_N", names: set) -> "_N | None":
    best = None

    def walk(n):
        nonlocal best
        here = set(_tips(n))
        if names <= here:
            best = n
            for c in n.children:
                walk(c)
    walk(root)
    return best


def _support(label: str) -> tuple:
    try:
        a, b = label.split("/")[:2]
        return float(a), float(b)
    except (ValueError, AttributeError):
        return None, None


# ----------------------------------------------------------------------------- fetch (as fetch_sources.js)

class Net:
    # A server that says "too many requests" (HTTP 429) or "busy" (503) is waited out, as long as it asks
    # (Retry-After) or else 30 s, 60 s, 120 s, 240 s, 300 s: about 12.5 minutes in all before the job gives up.
    # Before this (16 Dec 2026, job 21), one "normal_throttling" reply from iNaturalist ended the on-the-fly tree
    # after three short waits of 2-6 s, and a Russula sequence fell back to the broad tree.
    THROTTLE_WAITS = (30, 60, 120, 240, 300)
    MAX_RETRY_AFTER = 600

    def __init__(self, gap: dict | None = None, sleep=time.sleep):
        self.next = {}
        self.gap = gap or {"eutils.ncbi.nlm.nih.gov": 0.4, "api.inaturalist.org": 1.1,
                           "blast.ncbi.nlm.nih.gov": 10.0}   # NCBI BLAST: at most one request every 10 s
        self.sleep = sleep
        self.throttled = 0                                   # how many "slow down" replies were waited out

    def _open(self, req):
        return urllib.request.urlopen(req, timeout=120)

    def get(self, url: str, tries: int = 4) -> bytes:
        host = urllib.parse.urlparse(url).netloc
        failures = throttles = 0
        while True:
            wait = self.next.get(host, 0) - time.time()
            if wait > 0:
                self.sleep(wait)
            self.next[host] = time.time() + self.gap.get(host, 0.5)
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "mycoview-placement (on-the-fly reference set)"})
                with self._open(req) as r:
                    return r.read()
            except urllib.error.HTTPError as e:
                if e.code in (429, 503):
                    if throttles == len(self.THROTTLE_WAITS):
                        raise
                    pause = _retry_after(e.headers.get("Retry-After") if e.headers else None)
                    pause = min(pause, self.MAX_RETRY_AFTER) if pause is not None else self.THROTTLE_WAITS[throttles]
                    throttles += 1
                    self.throttled += 1
                    self.sleep(pause)
                    continue
                failures += 1
                if failures == tries:
                    raise
                self.sleep(2 * failures)
            except Exception:
                failures += 1
                if failures == tries:
                    raise
                self.sleep(2 * failures)


def _retry_after(value: str | None) -> float | None:
    """Seconds asked for by a Retry-After header (a number of seconds or an HTTP date), or None."""
    if not value:
        return None
    value = value.strip()
    if value.isdigit():
        return float(value)
    try:
        from email.utils import parsedate_to_datetime
        return max(0.0, (parsedate_to_datetime(value) - datetime.now(timezone.utc)).total_seconds())
    except (TypeError, ValueError):
        return None


def fetch_genbank(genus: str, net: Net, report: dict | None = None, since: str = "") -> list[dict]:
    """Every ITS record of the genus: type records first, then the rest through the E-utilities history server
    (esearch alone stops at 10,000 ids). report, if given, gets {total, fetched, complete}.
    since ("YYYY/MM/DD"): only records added or changed from that day on (the saved-copy refresh, engine 0.17.2);
    type records are always read again."""
    # SLEN: ITS records (with SSU/LSU flanks or the whole rDNA operon) are well under 10,000 bases; the "ITS"
    # term also matches genome and chromosome records (Botrytis has many), which are not wanted and once broke
    # the reference-set step (a field over 131,072 characters; 12 Dec 2026)
    term = f'{genus}[Organism] AND (ITS OR "internal transcribed spacer" OR 5.8S) AND {MIN_SLEN}:{MAX_SLEN}[SLEN]'
    search = lambda t, n, **kw: json.loads(net.get(EUTILS + "esearch.fcgi?" + urllib.parse.urlencode(
        dict(db="nucleotide", retmode="json", retmax=n, term=t, **kw))))["esearchresult"]
    type_ids = search(f"({term}) AND sequence_from_type[Filter]", 10000)["idlist"]
    hist = search(f"({term}) AND {since}:3000[MDAT]" if since else term, 0, usehistory="y")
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
            if not MIN_SLEN <= len(txt("GBSeq_sequence")) <= MAX_SLEN:
                continue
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


def fetch_inat(taxon_id: int, net: Net, field: str = "DNA Barcode ITS", report: dict | None = None,
               since: str = "") -> list[dict]:
    """Every observation of the taxon with the ITS field, oldest first, read to the last page.
    report, if given, gets {total, fetched, complete} (fetched counts observations read, usable or not), and their
    ids if it holds an "ids" key. since (ISO date): only observations updated from then on (the saved-copy refresh)."""
    out, above, read, total, complete, ids = [], 0, 0, None, False, []
    while read < MAX_INAT_PER_GENUS:
        params = {"taxon_id": taxon_id, f"field:{field}": "", "per_page": 200, "order_by": "id", "order": "asc",
                  "id_above": above}
        if since:
            params["updated_since"] = since
        page = json.loads(net.get(INAT + "observations?" + urllib.parse.urlencode(params)))
        if total is None:
            total = int(page.get("total_results") or 0)
        res = page.get("results", [])
        if not res:
            complete = True
            break
        read += len(res)
        ids += [o["id"] for o in res]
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
        if "ids" in report:              # asked for by fetch_genus, to square a saved copy with the current count
            report["ids"] = ids
    return out


# ----------------------------------------------------------------------------- saved copies (engine 0.17.2)
# Every on-the-fly job used to download its genus again (Russula, 16 Dec 2026: 17,444 GenBank and 11,158 iNat
# records, 8.6 of the job's 42 minutes; the same download had been made the day before). Each genus's download is
# now kept on the analysis computer and refreshed with only the records added or changed since. The records used are
# the same as a full download; only when the saved copy can't be squared with the current counts (records withdrawn,
# a fetch cut short) is the whole genus read again. A copy older than CACHE_MAX_DAYS is never used.

CACHE_MAX_DAYS = 14
CACHE_OVERLAP_DAYS = 2          # refresh from a little before the saved copy's date (clock and indexing lag)


def _itsx_cache_args() -> list:
    """build_tree.py's --itsx-cache next to the saved downloads: ITSx results kept per distinct sequence."""
    d = cache_dir()
    return ["--itsx-cache", str(d.parent / "itsx")] if d else []


def cache_dir() -> Path | None:
    v = os.environ.get("MYCOVIEW_FETCH_CACHE", "")
    if v.lower() in ("off", "0", "no"):
        return None
    return Path(v) if v else Path.home() / "mycoview" / "cache" / "fetch"


# ----------------------------------------------------------------------------- saved trees (engine 0.21.1)
#
# A tree is reused only when everything that goes into it is the same: the reference files byte for byte (refset,
# neighbours, outgroup, genus.json, any exclusions), the tree-building code, the thread count and the version of
# every program. build_tree.py runs IQ-TREE with a fixed seed, so the saved tree is the tree a new build would
# make, and nothing in the result changes. It saves time mainly when a sequence is run again (a rerun after a rule
# change) before new records reach the references; two different sequences almost never pick the same set.
# The folder sits next to the saved downloads and follows the same switch (MYCOVIEW_FETCH_CACHE=off: nothing saved).

TREE_CACHE_KEEP = 100           # newest saved trees kept (a tree folder is a few MB)
TREE_INPUTS = ("genus.json", "refset.tsv", "neighbour_lineages.tsv", "outgroup_candidates.tsv",
               "tree_exclusions.tsv", "outside_genus.tsv")
TREE_PROGRAMS = (["ITSx", "--help"], ["hmmscan", "-h"], ["mafft", "--version"], ["trimal", "--version"],
                 ["iqtree3", "--version"])


def tree_cache_dir() -> Path | None:
    d = cache_dir()
    return d.parent / "trees" if d else None


def _program_version(cmd: list, env: dict) -> str:
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=60)
    except (OSError, subprocess.TimeoutExpired):
        return "missing"
    out = (p.stdout + p.stderr).strip().splitlines()
    hit = [l.strip() for l in out if l.strip().startswith("Version:") or re.search(r"\d+\.\d+", l)]
    return hit[0] if hit else "?"


def tree_key(gdir: Path, threads: int, env: dict) -> str:
    """Fingerprint of everything that decides the tree build_tree.py makes in gdir/tree."""
    h = hashlib.sha256()
    parts = [("threads", str(threads).encode())]
    for name in TREE_INPUTS:
        f = gdir / name
        parts.append((name, f.read_bytes() if f.exists() else b"(none)"))
    for f in (ROOT / "scripts" / "build_tree.py", ROOT / "src" / "mycoview_placement" / "genus.py"):
        parts.append((f.name, f.read_bytes()))
    for cmd in TREE_PROGRAMS:
        parts.append((cmd[0], _program_version(cmd, env).encode()))
    for name, data in parts:
        h.update(name.encode() + b"\0" + hashlib.sha256(data).digest())
    return h.hexdigest()


def build_tree_cached(slug: str, gdir: Path, threads: int, env: dict, log: Path,
                      where: Path | None = None) -> dict | None:
    """Run build_tree.py for gdir, or copy in the tree saved from an earlier job with the same fingerprint.
    Returns {key, built} when a saved tree was used, else None. A tree is saved right after it is built, before
    anything later in the job adds to its folder."""
    where = tree_cache_dir() if where is None else where
    out = gdir / "tree"
    key = tree_key(gdir, threads, env) if where else ""
    saved = where / key if where else None
    if saved and (saved / "COMPLETE").exists():
        if out.exists():
            shutil.rmtree(out)
        shutil.copytree(saved / "tree", out)
        os.utime(saved)
        built = (saved / "COMPLETE").read_text().strip()
        with open(log, "a") as fh:
            fh.write(f"# tree reused: saved tree {key[:16]} (built {built}) has exactly the same inputs\n")
        return dict(key=key, built=built)
    _run([sys.executable, ROOT / "scripts" / "build_tree.py", "--genus", slug, "--threads", str(threads)]
         + _itsx_cache_args(), env, log)
    if saved:
        try:
            tmp = where / f".{key}.tmp"
            if tmp.exists():
                shutil.rmtree(tmp)
            shutil.copytree(out, tmp / "tree")
            (tmp / "COMPLETE").write_text(datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ") + "\n")
            if saved.exists():
                shutil.rmtree(saved)
            tmp.rename(saved)
            old = sorted((p for p in where.iterdir() if p.is_dir() and not p.name.startswith(".")),
                         key=lambda p: p.stat().st_mtime)
            for p in old[:-TREE_CACHE_KEEP]:
                shutil.rmtree(p, ignore_errors=True)
        except OSError as e:     # saving is a convenience: never let it stop the job
            with open(log, "a") as fh:
                fh.write(f"# tree not saved for reuse: {e}\n")
    return None


def _gb_count(genus: str, net: Net) -> int:
    term = f'{genus}[Organism] AND (ITS OR "internal transcribed spacer" OR 5.8S) AND {MIN_SLEN}:{MAX_SLEN}[SLEN]'
    j = json.loads(net.get(EUTILS + "esearch.fcgi?" + urllib.parse.urlencode(
        dict(db="nucleotide", retmode="json", retmax=0, term=term))))
    return int(j["esearchresult"].get("count", 0))


def _base(acc: str) -> str:
    return acc.split(".")[0]


def fetch_genus(genus: str, net: Net, coverage: dict, *, now: datetime | None = None,
                where: Path | None = None) -> tuple[list, int | None, list]:
    """(GenBank records, iNat taxon id, iNat records) of one genus, from the saved copy refreshed with what changed
    since, or downloaded whole. coverage gets {genbank: report, inat: report}; each report also says how it was read
    (mode: "full" or "saved copy", saved: the copy's first download, new_or_changed)."""
    now = now or datetime.now(timezone.utc)
    where = cache_dir() if where is None else where
    path = (where / f"{re.sub(r'[^A-Za-z0-9]+', '_', genus)}.json.gz") if where else None
    saved = None
    if path and path.exists():
        try:
            saved = json.loads(gzip.decompress(path.read_bytes()))
            age = (now - datetime.fromisoformat(saved["refreshed"].replace("Z", "+00:00"))).days
            if age > CACHE_MAX_DAYS or saved.get("version") != 1:
                saved = None
        except (OSError, ValueError, KeyError):
            saved = None
    tid = inat_taxon_id(genus, net)
    gb_rep, in_rep = coverage.setdefault("genbank", {}), coverage.setdefault("inat", {})
    result = None
    if saved and saved.get("taxon_id") == tid:
        since = datetime.fromisoformat(saved["refreshed"].replace("Z", "+00:00")) - timedelta(days=CACHE_OVERLAP_DAYS)
        new_gb = fetch_genbank(genus, net, {}, since=since.strftime("%Y/%m/%d"))
        gb = {_base(g["acc"]): g for g in saved["genbank"]}
        types = {_base(g["acc"]) for g in new_gb if g.get("ncbi_type_filter")}
        for g in gb.values():               # the type filter is read again in full each time
            if g.get("ncbi_type_filter") and _base(g["acc"]) not in types:
                g["ncbi_type_filter"] = ""
        for g in new_gb:
            gb[_base(g["acc"])] = g
        gb_total = _gb_count(genus, net)
        ina, ids, in_total, r = dict((o["id"], o) for o in saved["inat"]), set(saved["inat_ids"]), None, {"ids": []}
        if tid:
            new_in = fetch_inat(tid, net, report=r, since=since.strftime("%Y-%m-%d"))
            for i in r.get("ids", []):
                ina.pop(i, None)            # read again: kept only if it still has a usable ITS
            for o in new_in:
                ina[o["id"]] = o
            ids |= set(r.get("ids", []))
            count = json.loads(net.get(INAT + "observations?" + urllib.parse.urlencode(
                {"taxon_id": tid, "field:DNA Barcode ITS": "", "per_page": 0})))
            in_total = int(count.get("total_results") or 0)
        squares = len(gb) == gb_total and (not tid or len(ids) == in_total)
        if squares:
            changed = len(new_gb) + len(r.get("ids", []))
            result = (sorted(gb.values(), key=lambda g: (not g.get("ncbi_type_filter"), g["acc"])), tid,
                      sorted(ina.values(), key=lambda o: o["id"]), ids)
            mode = dict(mode="saved copy", saved=saved["first"], new_or_changed=changed)
            gb_rep.update(total=gb_total, fetched=len(gb), complete=True, **mode)
            in_rep.update(total=in_total or 0, fetched=len(ids), complete=True, **mode)
    if result is None:
        gb_list = fetch_genbank(genus, net, gb_rep)
        in_rep["ids"] = []
        ina_list = fetch_inat(tid, net, report=in_rep) if tid else []
        result = (gb_list, tid, ina_list, set(in_rep.get("ids", [])))
        gb_rep["mode"] = in_rep["mode"] = "full"
        saved = None
    in_rep.pop("ids", None)
    gb_list, tid, ina_list, ids = result
    if path and gb_rep.get("complete") and (not tid or in_rep.get("complete")):
        try:
            path.parent.mkdir(parents=True, exist_ok=True)
            stamp = now.strftime("%Y-%m-%dT%H:%M:%SZ")
            tmp = path.with_suffix(".tmp")
            tmp.write_bytes(gzip.compress(json.dumps(dict(
                version=1, genus=genus, taxon_id=tid, first=(saved or {}).get("first", stamp), refreshed=stamp,
                genbank=gb_list, inat=ina_list, inat_ids=sorted(ids)), separators=(",", ":")).encode(), mtime=0))
            tmp.replace(path)
        except OSError:
            pass                            # a copy that can't be saved only costs the next job a full download
    return gb_list, tid, ina_list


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
                   f"transcribed spacer\" OR 5.8S) AND {MIN_SLEN}:{MAX_SLEN}[SLEN], every record (safety ceiling {MAX_GENBANK_PER_GENUS} per genus); genera: {', '.join(genera)}",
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


def _span(aligned_query: str, aligned_ref: str) -> str:
    """The reference's bases in the columns from the query's first base to its last (its overhangs left out)."""
    cols = [i for i, c in enumerate(aligned_query) if c != "-"]
    return aligned_ref[cols[0]:cols[-1] + 1].replace("-", "") if cols else ""


def _genus_of(r: dict, genera: list[str], home: dict | None) -> str:
    """The candidate genus a record belongs to (see select)."""
    first = (r["name"].split() or [""])[0]
    fetched = (home or {}).get(r["seq_id"].split("/", 1)[0]) or []
    if not fetched or first in fetched:
        return first
    return next((g for g in genera if g in fetched), first)


def add_overflow_copies(tree_dir: Path, overflow: list[dict]) -> int:
    """List records kept back by MAX_COPIES as identical copies of the tip standing for their kept namesake
    (tree/identical_copies.tsv). Returns how many could be listed (a namesake can itself be dropped by the
    tree builder, e.g. too short; then its overflow is not listed and the result counts it)."""
    from .genus import tip_label
    tips = {r["tip_label"] for r in _read_tsv(tree_dir / "tips.tsv")}
    path = tree_dir / "identical_copies.tsv"
    cols = ["tip_label", "seq_id", "name", "provenance", "specimen", "source_url", "copy_of_tip"]
    rows = _read_tsv(path) if path.exists() else []
    tip_of = {r["tip_label"]: r["copy_of_tip"] for r in rows}
    added = []
    for r in overflow:
        mate = tip_label(r["_copy_of"])
        tip = mate if mate in tips else tip_of.get(mate)
        if tip:
            added.append(dict(tip_label=tip_label(r["seq_id"]), seq_id=r["seq_id"], name=r["name"],
                              provenance=r["provenance"], specimen=r.get("specimen", ""),
                              source_url=r.get("source_url", ""), copy_of_tip=tip))
    _write_tsv(path, rows + added, cols)
    return len(added)


def _firm(name: str) -> bool:
    """A described species name (genus + epithet; not sp./cf./aff., no quotes), as place_queries.firm_name."""
    w = name.split()
    return len(w) == 2 and "'" not in name and w[1] not in ("sp.", "cf.", "aff.")


def _documented(p: str) -> bool:
    try:
        return counts_as_support(Provenance(p))
    except ValueError:
        return False


def select(rows: list[dict], queries: list[str], genera: list[str],
           home: dict | None = None) -> tuple[list[dict], dict]:
    """Records for the tree, chosen by distinct sequence (rules 0.10.0).

    The places on the tree go to distinct sequences, not records: records whose stretch matching the query is
    the same, base for base, count as one sequence. The places are filled with the candidate genera's types,
    at least MIN_PER_GENUS per genus, then the sequences nearest the query (MAX_REFS), then one record of each
    documented species of the candidate genera the tree would otherwise lack (MAX_LINEAGES), so the tree
    covers the genus's named lineages and not only the query's close neighbourhood.

    Every record that shares a chosen sequence comes along, whatever its name: none is dropped. build_tree.py
    then gives records with the same name and identical ITS one tip (genus.json share_identical_tips) and
    lists the others as identical copies of it; records with identical ITS but different names keep their own
    tips, so the disagreement shows. Before 0.10.0 a second record with the same sequence was dropped.

    Past MAX_COPIES records of one name on one sequence (Botrytis cinerea: hundreds), the rest are not sent to
    the tree builder; they are marked _copy_of (a kept record of that name and sequence) and listed as identical
    copies of its tip after the tree is built (add_overflow_copies), so none goes missing from the results.

    home: seq_id -> the candidate genera whose fetch returned the record. A record's genus is the genus it was
    fetched under (the first word of its name when it was fetched under that genus too): GenBank and iNaturalist file
    records under the genus by taxonomy, while the name can be an old one ([Cortinarius] riederi for a
    Thaxterogaster), a section (Vibratiles) or another genus's provisional (Phlegmacium sp. 'NC01')."""
    scored = []
    for r in rows:
        s = r["sequence"]
        if len(s) < 200 or sum(c not in "ACGT" for c in s) > 0.01 * len(s):
            continue
        best, key = None, None
        for query in queries:
            a = align_and_score(query, s, IdentityParams())
            if a.coverage_a >= 0.6 and (best is None or a.identity > best):
                # the record's own bases over the stretch the query covers (flanking SSU/LSU left out, so
                # copies of one ITS sequence with different flanks are one sequence here)
                best, key = a.identity, _span(a.aligned_a, a.aligned_b) or s
        if best is None:
            continue
        scored.append(dict(r, _id=best, _key=key, _genus=_genus_of(r, genera, home)))
    scored.sort(key=lambda r: (-r["_id"], r["provenance"] != "type"))
    by_key: dict[str, list[dict]] = {}
    for r in scored:
        by_key.setdefault(r["_key"], []).append(r)
    chosen: list[str] = []          # sequence keys, in the order they were chosen
    why: dict[str, str] = {}

    def add(r, reason):
        if r["_key"] in why:
            return False
        why[r["_key"]] = reason
        chosen.append(r["_key"])
        return True
    types = [r for r in scored if r["provenance"] == "type" and r["_genus"] in genera]
    n_types = 0
    for r in types:
        if n_types >= MAX_TYPES:
            break
        n_types += add(r, "type")
    for g in genera:
        n = sum(1 for k in chosen if by_key[k][0]["_genus"] == g)
        for r in (x for x in scored if x["_genus"] == g):
            if n >= MIN_PER_GENUS:
                break
            n += add(r, "genus minimum")
    for r in scored:
        if len(chosen) >= MAX_REFS + n_types:
            break
        add(r, "nearest")
    # named lineages the tree would otherwise lack: one record (the nearest) per documented species name
    have = {x["name"] for k in chosen for x in by_key[k]}
    n_lin = 0
    for r in scored:
        if n_lin >= MAX_LINEAGES:
            break
        if (r["_genus"] in genera and _firm(r["name"]) and _documented(r["provenance"])
                and r["name"] not in have):
            have.add(r["name"])
            n_lin += add(r, "lineage")
    keep, overflow = [], 0
    for k in chosen:
        first_of: dict[str, str] = {}
        n_of: dict[str, int] = {}
        for x in by_key[k]:
            n_of[x["name"]] = n_of.get(x["name"], 0) + 1
            if n_of[x["name"]] > MAX_COPIES:
                keep.append(dict(x, _why=why[k], _copy_of=first_of[x["name"]]))
                overflow += 1
                continue
            first_of.setdefault(x["name"], x["seq_id"])
            keep.append(dict(x, _why=why[k]))
    stats = dict(fetched_rows=len(rows), usable=len(scored), distinct_sequences=len(chosen), kept=len(keep),
                 copies_listed_not_built=overflow,
                 sharing_a_sequence=len(keep) - len(chosen), lineages_added=n_lin,
                 types=sum(1 for k in keep if k["provenance"] == "type"),
                 by_genus={g: sum(1 for k in keep if k["_genus"] == g) for g in genera},
                 nearest=keep and max(k["_id"] for k in keep), farthest=keep and min(k["_id"] for k in keep))
    return keep, stats


def build(queries: list[str], o: dict, workdir: Path, *, threads: int = 4, bin_path: str = "", db=None,
          net: Net | None = None, progress=lambda s: None, cand: dict | None = None) -> dict:
    """Build the on-the-fly reference set and tree for one sequence. Returns
    {root, slug, genera, stats, outgroup, name}; raises Skip (no set: the reason) or RuntimeError (a step failed).
    cand: choose_candidates()'s answer, if already made (else the genera come from NCBI's curated set alone)."""
    if os.environ.get("MYCOVIEW_NO_FETCH"):
        raise Skip("fetching is switched off on the analysis computer (MYCOVIEW_NO_FETCH)")
    db = db or orient_mod.load_db()
    net = net or Net()
    cand = cand or dict(genera=candidate_genera(o), text="")
    genera = list(cand["genera"])
    # a genus with no record in NCBI's curated set: ask NCBI Taxonomy for its family, so the outgroup comes
    # from another family (Camarophyllopsis: Clavariaceae, like its nearest curated records)
    in_db = {m.get("genus") for m in db.meta}
    extra = {f for f in (genus_family(g, net) for g in genera if g not in in_db) if f}
    outgroup = choose_outgroup(o, genera, db, extra)
    if not outgroup:
        raise Skip("no type record of another genus near enough in NCBI's curated set to root the tree")
    root = Path(workdir) / "onthefly_root"
    gdir = root / SLUG
    (gdir / "raw").mkdir(parents=True, exist_ok=True)
    genbank, inat, taxa, coverage, home = [], [], {}, {}, {}
    for g in genera:
        progress(f"fetching {g} records from GenBank and iNaturalist")
        coverage[g] = dict(genbank={}, inat={})
        gb, tid, ina = fetch_genus(g, net, coverage[g])
        genbank += gb
        for x in gb:
            home.setdefault(f"genbank:{x['acc']}", []).append(g)
        taxa[g] = tid
        inat += ina
        for x in ina:
            home.setdefault(f"inat:{x['id']}", []).append(g)
    fetched = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    (gdir / "raw" / "sources.json.gz").write_bytes(gzip.compress(json.dumps(pack(genbank, inat, genera, taxa, fetched),
                                                                             separators=(",", ":")).encode(), mtime=0))
    name = " + ".join(genera) + " (on-the-fly)"
    (gdir / "genus.json").write_text(json.dumps(dict(
        genus=name, outgroup=[outgroup["seq_id"]], outgroup_decided_by=outgroup["curator"],
        raw_snapshot="raw/sources.json.gz", neighbour_files=[], mptp_mode="auto",
        share_identical_tips=True), indent=1))
    env = dict(os.environ, MYCOVIEW_DATA_ROOT=str(root),
               PATH=(bin_path + os.pathsep if bin_path else "") + os.environ.get("PATH", ""))
    log = gdir / "build.log"
    progress(f"building the reference set ({len(genbank)} GenBank, {len(inat)} iNaturalist records)")
    _run([sys.executable, ROOT / "scripts" / "build_refset.py", "--genus", SLUG], env, log)
    _run([sys.executable, ROOT / "scripts" / "assign_provenance.py", "--genus", SLUG], env, log)
    rows = _read_tsv(gdir / "refset.tsv")
    cols = list(rows[0].keys()) if rows else ["seq_id", "name", "provenance", "specimen", "source_url", "curator", "note", "sequence"]
    keep, stats = select(rows, queries, genera, home)
    overflow = [r for r in keep if r.get("_copy_of")]
    keep = [r for r in keep if not r.get("_copy_of")]
    if len(keep) < 4:
        raise Skip(f"only {len(keep)} usable records found for {', '.join(genera)}: too few to build a tree")
    # the genus of the record nearest the sequence is the ingroup; the other candidate genera stay on the tree as
    # labelled neighbours (as on a curated tree), so mPTP and ASAP delimit species inside one genus only
    ingroup = keep_genus = max(keep, key=lambda r: r["_id"])["_genus"]
    inner = [r for r in keep if r["_genus"] == ingroup]
    outer = [r for r in keep if r["_genus"] != ingroup]
    if len(inner) < 4:
        raise Skip(f"only {len(inner)} usable records of {ingroup}: too few to build a tree")
    # type sequences of the genera around the ingroup, so the tree tests the genus too (rules 0.11.0)
    family = next((m.get("family") for m in db.meta if m.get("genus") == ingroup and m.get("family")), "") \
        or genus_family(ingroup, net)
    have = {r["seq_id"] for r in keep} | {outgroup["seq_id"]}
    ntypes = neighbour_types(queries, ingroup, genera, db, family, skip=have)
    outer += ntypes
    stats.update(ingroup=keep_genus, ingroup_records=len(inner), neighbour_records=len(outer), family=family,
                 neighbour_types=len(ntypes),
                 neighbour_type_genera=sorted({r["_genus"] for r in ntypes}))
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
    reused = build_tree_cached(SLUG, gdir, threads, env, log)
    try:
        bi = json.loads((gdir / "tree" / "build_info.json").read_text())
        stats.update(tips=bi.get("tips"), identical_copies=bi.get("identical_copies_sharing_a_tip", 0))
    except (OSError, ValueError):
        pass
    # records filed under the ingroup that sit among another genus's types: shown as neighbours (rules 0.11.0)
    tips_path = gdir / "tree" / "tips.tsv"
    if tips_path.exists() and (gdir / "tree" / "tree.treefile").exists():
        tips = _read_tsv(tips_path)
        # count the neighbour types that reached the tree (the tree builder can drop one, e.g. too short for ITSx)
        on_tree = {t["seq_id"] for t in tips}
        placed = [r for r in ntypes if r["seq_id"] in on_tree]
        stats.update(neighbour_types=len(placed), neighbour_type_genera=sorted({r["_genus"] for r in placed}),
                     neighbour_types_dropped=[r["seq_id"] for r in ntypes if r["seq_id"] not in on_tree])
        out_rows = misfits((gdir / "tree" / "tree.treefile").read_text(), tips, ingroup)
        if out_rows:
            role = f"neighbour_not_{SLUG}"
            gone = {r["tip_label"]: r for r in out_rows}
            for t in tips:
                if t["tip_label"] in gone:
                    r = gone[t["tip_label"]]
                    t["role"] = role
                    t["role_reason"] = (f"filed as {ingroup}, but sits among {r['types']} {r['genus']} type sequences "
                                        f"(group support {r['support']}): treated as not {ingroup} (rules 0.11.0)")
            _write_tsv(tips_path, tips, list(tips[0].keys()))
            _write_tsv(gdir / "misfits.tsv", out_rows, list(out_rows[0].keys()))
        if out_rows:
            stats.update(ingroup_records=stats["ingroup_records"] - len(out_rows))
        stats.update(misfits=[dict(seq_id=r["seq_id"], name=r["name"], genus=r["genus"], support=r["support"])
                              for r in out_rows])
    if overflow:
        listed = add_overflow_copies(gdir / "tree", overflow)
        stats.update(identical_copies=stats.get("identical_copies", 0) + listed,
                     copies_not_listed=len(overflow) - listed)
    (gdir / "benchmark").mkdir(exist_ok=True)
    (gdir / "benchmark" / "calibration.json").write_text(json.dumps(dict(
        genus=name, source="general",
        note=("Not benchmarked: an on-the-fly reference set. The identity range is the general fungal species "
              "threshold of Vu et al. 2019 (98.41%), not one measured for these genera."),
        identity=dict(range_lower_bound=SPECIES_THRESHOLD, source="Vu et al. 2019, general"),
        pendant=dict(cutoff=0.15, source="tool default")), indent=1))
    info = dict(root=str(root), slug=SLUG, name=name, genera=genera, stats=stats, outgroup=outgroup["name"],
                outgroup_accession=outgroup["seq_id"], fetched=fetched, genbank=len(genbank), inat=len(inat),
                inat_taxa=taxa, coverage=coverage, candidates=cand.get("text", ""), blast=cand.get("blast"),
                leads=cand.get("leads", []), tree_reused=reused)
    (gdir / "onthefly.json").write_text(json.dumps(info, indent=1))
    return info


# ----------------------------------------------------------------------------- broad tree (last resort, rules 0.7.0)
#
# When no genus-level tree can be had (the curated trees don't fit, and the on-the-fly set was skipped or
# failed), the sequence still gets a tree: one built from NCBI's curated fungal ITS set alone, which is on the
# analysis computer, so nothing is fetched. It shows which named lineages the sequence sits nearest. It is not
# a tree to judge species on: records are few per genus and span genera or families, so every result placed
# on it is "unresolved" and says why (run.py).

BROAD_SLUG = "broadtree"
BROAD_MAX = 60             # records on the tree (besides the outgroup)
BROAD_PER_GENUS = 3        # at most this many per genus, so the tree spans the neighbourhood
BROAD_MIN = 6
BROAD_PROGRAMS = ("ITSx", "hmmscan", "mafft", "trimal", "iqtree3")


def _scored(queries: list[str], db, n: int = 300) -> list[dict]:
    """The n nearest records of NCBI's set to any query (adjusted identity), best identity first. Records
    covering under 60% of the query are kept only if nothing covers more (a sequence far from everything)."""
    best: dict[int, dict] = {}
    for q in queries:
        cands, strand = orient_mod._candidates(db, q, n)
        for i in cands:
            a = align_and_score(strand, db.seqs[i], IdentityParams())
            if i not in best or a.identity > best[i]["identity"]:
                best[i] = dict(i=i, identity=a.identity, cover=a.coverage_a)
    rows = sorted(best.values(), key=lambda h: (-h["identity"], h["i"]))
    covered = [h for h in rows if h["cover"] >= orient_mod.MIN_COVER]
    return covered if len(covered) >= BROAD_MIN else rows


def _refrow(m: dict, s: str, why: str) -> dict:
    typ = m.get("type_material") == "yes"
    return dict(seq_id=f"genbank:{m['accession']}", name=m["name"], provenance="type" if typ else "unknown",
                specimen="", source_url=f"https://www.ncbi.nlm.nih.gov/nuccore/{m['accession']}",
                curator=f"broad tree (NCBI RefSeq ITS; {why})",
                note=("TYPE MATERIAL (NCBI RefSeq); " if typ else "NCBI RefSeq; ")
                + "; ".join(x for x in (m.get("class"), m.get("order"), m.get("family")) if x) + f"; {m['title']}",
                sequence=s)


def broad_select(queries: list[str], db) -> tuple[list[dict], dict, str, str]:
    """(records, outgroup record, rank, lineage name): the nearest records of NCBI's set, at most
    BROAD_PER_GENUS per genus, and the nearest type record outside the lineage they share, as outgroup."""
    hits = _scored(queries, db)
    if len(hits) < BROAD_MIN:
        raise Skip(f"only {len(hits)} records of NCBI's curated set share enough with this sequence to build a tree")
    per_genus: dict[str, int] = {}
    picked, seen = [], set()
    for h in hits:
        m, s = db.meta[h["i"]], db.seqs[h["i"]]
        g = m.get("genus") or m["name"].split()[0]
        if per_genus.get(g, 0) >= BROAD_PER_GENUS or s in seen:
            continue
        per_genus[g] = per_genus.get(g, 0) + 1
        seen.add(s)
        picked.append(h)
        if len(picked) >= BROAD_MAX:
            break
    # the lineage the nearest records share: the finest of order, class, phylum that most of the nearest 10 agree on
    near = [db.meta[h["i"]] for h in picked[:10]]
    rank, lineage = "kingdom", "Fungi"
    for rk in ("order", "class", "phylum"):
        names = [m.get(rk) for m in near if m.get(rk)]
        if names:
            top = max(set(names), key=names.count)
            if names.count(top) >= 0.7 * len(near):
                rank, lineage = rk, top
                break
    # outgroup: the nearest type record outside that lineage (one rank up if possible), scored against the query
    up = {"order": "class", "class": "phylum", "phylum": None}.get(rank)
    anchor = next((m.get(up) for m in near if up and m.get(up)), "") if up else ""
    chosen = {h["i"] for h in picked}
    def outside(m):   # a record counts as outside only if it names a different lineage at that rank (a blank
        return rank == "kingdom" or (m.get(rank) and m.get(rank) != lineage)   # rank may well sit inside it)
    pool = [i for i, m in enumerate(db.meta) if m.get("type_material") == "yes" and i not in chosen
            and outside(m) and (not anchor or m.get(up) == anchor)]
    if not pool:
        pool = [i for i, m in enumerate(db.meta) if m.get("type_material") == "yes" and i not in chosen and outside(m)]
    q = queries[0]
    cands, strand = orient_mod._candidates(db, q, 2000)
    pool_set = set(pool)
    order = [i for i in cands if i in pool_set][:200] or pool[:200]
    best_og = None
    for i in order:
        a = align_and_score(strand, db.seqs[i], IdentityParams())
        if a.coverage_a >= orient_mod.MIN_COVER and (best_og is None or a.identity > best_og[1]):
            best_og = (i, a.identity)
    if best_og is None:          # nothing outside covers enough: root on the farthest picked record instead
        far = picked.pop()
        best_og = (far["i"], far["identity"])
    og = _refrow(db.meta[best_og[0]], db.seqs[best_og[0]], f"outgroup: nearest type record outside the {rank} {lineage}")
    recs = [_refrow(db.meta[h["i"]], db.seqs[h["i"]], f"{h['identity']:.1%} to the sequence") | {"_id": h["identity"]}
            for h in picked]
    return recs, og, rank, lineage


def build_broad(queries: list[str], workdir: Path, *, threads: int = 4, bin_path: str = "", db=None,
                progress=lambda s: None) -> dict:
    """Build the broad tree from NCBI's curated set for one group of sequences. Returns the same kind of
    dict as build(); raises Skip (no tree: the reason) or RuntimeError (a step failed)."""
    import shutil
    search = (bin_path + os.pathsep if bin_path else "") + os.environ.get("PATH", "")
    missing = [p for p in BROAD_PROGRAMS if not shutil.which(p, path=search)]
    if missing:
        raise Skip("the tree programs are not installed on the analysis computer (" + ", ".join(missing) + ")")
    db = db or orient_mod.load_db()
    recs, og, rank, lineage = broad_select(queries, db)
    root = Path(workdir) / "broad_root"
    gdir = root / BROAD_SLUG
    gdir.mkdir(parents=True, exist_ok=True)
    cols = ["seq_id", "name", "provenance", "specimen", "source_url", "curator", "note", "sequence"]
    _write_tsv(gdir / "refset.tsv", recs, cols)
    _write_tsv(gdir / "outgroup_candidates.tsv", [og], cols)
    name = f"{lineage} (broad tree from NCBI RefSeq)"
    (gdir / "genus.json").write_text(json.dumps(dict(
        genus=name, outgroup=[og["seq_id"]], outgroup_decided_by=og["curator"], neighbour_files=[],
        mptp_mode="auto"), indent=1))
    env = dict(os.environ, MYCOVIEW_DATA_ROOT=str(root), PATH=search)
    log = gdir / "build.log"
    progress(f"no genus-level tree: building a broad tree of the {len(recs)} nearest NCBI RefSeq records "
             f"({rank} {lineage}), outgroup {og['name']}")
    reused = build_tree_cached(BROAD_SLUG, gdir, threads, env, log)
    (gdir / "benchmark").mkdir(exist_ok=True)
    (gdir / "benchmark" / "calibration.json").write_text(json.dumps(dict(
        genus=name, source="general",
        note=("Not benchmarked: a broad tree of NCBI RefSeq records across genera, for orientation only. The identity "
              "range is the general fungal species threshold of Vu et al. 2019 (98.41%)."),
        identity=dict(range_lower_bound=SPECIES_THRESHOLD, source="Vu et al. 2019, general"),
        pendant=dict(cutoff=0.15, source="tool default")), indent=1))
    ids = [r["_id"] for r in recs]
    genera = sorted({r["name"].split()[0] for r in recs})
    info = dict(root=str(root), slug=BROAD_SLUG, name=name, kind="broad", rank=rank, lineage=lineage,
                records=len(recs), types=sum(r["provenance"] == "type" for r in recs), genera=genera,
                nearest=max(ids), farthest=min(ids), outgroup=og["name"], outgroup_accession=og["seq_id"],
                orientation_db=getattr(db, "version", ""), tree_reused=reused)
    (gdir / "broad.json").write_text(json.dumps(info, indent=1))
    return info
