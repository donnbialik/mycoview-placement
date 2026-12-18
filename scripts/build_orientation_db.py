"""Build the orientation reference: NCBI's curated fungal ITS RefSeq set with full taxonomy.

The orientation step (src/mycoview_placement/orient.py) uses it to say which family and genus a
sequence belongs to before any genus tree is chosen, so the tool can start from nothing but a
sequence.

Source: NCBI RefSeq Targeted Loci, fungal ITS (BioProject PRJNA177353; Schoch et al. 2014,
Database 2014: bau061). Curated by NCBI; many records are from type material, which NCBI marks in
the title ("from TYPE material").

    python scripts/build_orientation_db.py                 # writes reference-data/orientation/
    python scripts/build_orientation_db.py --email you@x   # NCBI asks for a contact address

Also writes refseq_sources.tsv.gz: for each RefSeq record (NR_...), the GenBank record(s) it is a copy of, from
NCBI's own comment ("The reference sequence is identical to EU623761"). The engine uses it to recognise a submitted
NR_ record whose original is already a tree reference under its GenBank number (and the other way round).
    python scripts/build_orientation_db.py --sources-only   # just that table, from the existing record list

Writes (dated, so every result can say which version it used):
  reference-data/orientation/refseq_its_fungi.fasta.gz   >accession, sequence
  reference-data/orientation/refseq_its_fungi.tsv.gz     accession, name, taxid, kingdom..genus, type_material
  reference-data/orientation/build_info.json             date, record count, query, SHA-256 of both files
Runs in a few minutes; uses only the Python standard library.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reference-data" / "orientation"
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
QUERY = "PRJNA177353[BioProject]"
RANKS = ("kingdom", "phylum", "class", "order", "family", "genus")
BATCH = 400


def get(endpoint: str, params: dict, email: str, tries: int = 5) -> bytes:
    params = dict(params, tool="mycoview-placement", **({"email": email} if email else {}))
    data = urllib.parse.urlencode(params).encode()
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(E + endpoint, data=data), timeout=120) as r:
                body = r.read()
            time.sleep(0.4)  # NCBI asks for at most 3 requests a second without an API key
            return body
        except Exception as e:  # network hiccup or NCBI busy: wait and try again
            if i == tries - 1:
                raise
            print(f"  retry {endpoint} after {e}", file=sys.stderr)
            time.sleep(3 * (i + 1))
    raise RuntimeError("unreachable")


SOURCE_RE = re.compile(r"(?:identical to|derived from)\s+((?:[A-Z]{1,2}_?\d{5,8}(?:\.\d+)?(?:\s*(?:,|and)\s*)?)+)")
ACC_RE = re.compile(r"[A-Z]{1,2}_?\d{5,8}(?:\.\d+)?")


def refseq_sources(accessions: list[str], email: str) -> dict[str, list[str]]:
    """NR_ accession -> the GenBank accession(s) NCBI says it is identical to or derived from."""
    out: dict[str, list[str]] = {}
    for i in range(0, len(accessions), 200):
        gb = get("efetch.fcgi", dict(db="nuccore", id=",".join(accessions[i:i + 200]), rettype="gb", retmode="text"), email).decode()
        for rec in gb.split("\n//"):
            v = re.search(r"^VERSION\s+(\S+)", rec, re.M)
            c = re.search(r"^COMMENT(.*?)(?=^\S)", rec + "\nEND", re.M | re.S)
            if not v or not c:
                continue
            m = SOURCE_RE.search(" ".join(c.group(1).split()))
            if m:
                out[v.group(1)] = ACC_RE.findall(m.group(1))
        print(f"  sources {min(i + 200, len(accessions))}/{len(accessions)}", file=sys.stderr)
    return out


def write_sources(out: Path, src: dict[str, list[str]]) -> Path:
    path = out / "refseq_sources.tsv.gz"
    with gzip.GzipFile(path, "wb", mtime=0) as fh:
        fh.write(("refseq\tsource\n" + "".join(f"{k}\t{','.join(v)}\n" for k, v in sorted(src.items()))).encode())
    return path


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--email", default=os.environ.get("NCBI_EMAIL", ""),
                    help="contact address NCBI asks for (default: NCBI_EMAIL)")
    ap.add_argument("--out", default=str(OUT))
    ap.add_argument("--sources-only", action="store_true", help="only (re)build refseq_sources.tsv.gz")
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if a.sources_only:
        with gzip.open(out / "refseq_its_fungi.tsv.gz", "rt") as fh:
            accs = [r["accession"] for r in csv.DictReader(fh, delimiter="\t")]
        path = write_sources(out, refseq_sources(accs, a.email))
        info = json.loads((out / "build_info.json").read_text())
        info.setdefault("files", {})[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        (out / "build_info.json").write_text(json.dumps(info, indent=1) + "\n")
        print(f"wrote {path}", file=sys.stderr)
        return 0

    s = json.loads(get("esearch.fcgi", dict(db="nuccore", term=QUERY, usehistory="y", retmax=0, retmode="json"), a.email))
    n = int(s["esearchresult"]["count"])
    web, key = s["esearchresult"]["webenv"], s["esearchresult"]["querykey"]
    print(f"{n} records for {QUERY}", file=sys.stderr)

    seqs: dict[str, str] = {}
    meta: dict[str, dict] = {}
    for start in range(0, n, BATCH):
        fa = get("efetch.fcgi", dict(db="nuccore", WebEnv=web, query_key=key, retstart=start, retmax=BATCH,
                                     rettype="fasta", retmode="text"), a.email).decode()
        acc = None
        for line in fa.splitlines():
            if line.startswith(">"):
                acc = line[1:].split()[0]
                seqs[acc] = ""
            elif acc:
                seqs[acc] += line.strip().upper()
        sm = json.loads(get("esummary.fcgi", dict(db="nuccore", WebEnv=web, query_key=key, retstart=start,
                                                  retmax=BATCH, retmode="json"), a.email))["result"]
        for uid in sm.get("uids", []):
            d = sm[uid]
            meta[d["accessionversion"]] = dict(title=d["title"], taxid=str(d["taxid"]))
        print(f"  {min(start + BATCH, n)}/{n}", file=sys.stderr)

    taxids = sorted({m["taxid"] for m in meta.values()})
    lineage: dict[str, dict] = {}
    for i in range(0, len(taxids), 200):
        xml = get("efetch.fcgi", dict(db="taxonomy", id=",".join(taxids[i:i + 200]), retmode="xml"), a.email)
        for t in ET.fromstring(xml).findall("Taxon"):
            tid = t.findtext("TaxId")
            row = {r: "" for r in RANKS}
            for x in t.findall("LineageEx/Taxon"):
                r = x.findtext("Rank")
                if r in row:
                    row[r] = x.findtext("ScientificName") or ""
            if t.findtext("Rank") in row:
                row[t.findtext("Rank")] = t.findtext("ScientificName") or ""
            row["species"] = t.findtext("ScientificName") or ""
            lineage[tid] = row
        print(f"  taxonomy {min(i + 200, len(taxids))}/{len(taxids)}", file=sys.stderr)

    rows = []
    for acc, sq in seqs.items():
        m = meta.get(acc)
        if not m or not sq:
            continue
        lin = lineage.get(m["taxid"], {})
        name = lin.get("species") or re.sub(r"\s+ITS region.*$", "", m["title"])
        rows.append(dict(accession=acc, name=name, taxid=m["taxid"], **{r: lin.get(r, "") for r in RANKS},
                         type_material="yes" if "type material" in m["title"].lower() else "no",
                         title=m["title"]))
    rows.sort(key=lambda r: r["accession"])

    fasta_path, tsv_path = out / "refseq_its_fungi.fasta.gz", out / "refseq_its_fungi.tsv.gz"
    old = read_previous(out)
    with gzip.GzipFile(fasta_path, "wb", mtime=0) as fh:
        fh.write("".join(f">{r['accession']}\n{seqs[r['accession']]}\n" for r in rows).encode())
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    with gzip.GzipFile(tsv_path, "wb", mtime=0) as fh:
        fh.write(buf.getvalue().encode())
    src_path = write_sources(out, refseq_sources([r["accession"] for r in rows], a.email))
    info = dict(
        source="NCBI RefSeq Targeted Loci, fungal ITS",
        query=QUERY, records=len(rows), type_material=sum(r["type_material"] == "yes" for r in rows),
        built=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        citation=("Schoch C.L. et al. 2014. Finding needles in haystacks: linking scientific names, reference "
                  "specimens and molecular data for Fungi. Database 2014: bau061. doi:10.1093/database/bau061"),
        files={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (fasta_path, tsv_path, src_path)},
    )
    (out / "build_info.json").write_text(json.dumps(info, indent=1) + "\n")
    if old is not None:
        record_changes(out, old, rows, seqs, info["built"])
    print(json.dumps(info, indent=1))
    return 0


def read_previous(out: Path):
    """The set as it stood before this rebuild: {accession: (name, genus, family, sequence)}, or None."""
    tsv, fa = out / "refseq_its_fungi.tsv.gz", out / "refseq_its_fungi.fasta.gz"
    if not (tsv.exists() and fa.exists()):
        return None
    seqs, key = {}, None
    with gzip.open(fa, "rt") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                key = line[1:].split()[0]
                seqs[key] = []
            elif key:
                seqs[key].append(line)
    with gzip.open(tsv, "rt") as fh:
        return {r["accession"]: (r["name"], r["genus"], r["family"], "".join(seqs.get(r["accession"], [])))
                for r in csv.DictReader(fh, delimiter="\t")}


def record_changes(out: Path, old: dict, rows: list, seqs: dict, built: str) -> None:
    """Rule 7 of the NCBI curated-set review: say what each rebuild added, removed, renamed or changed, newest first,
    in reference-data/orientation/CHANGES.md (NCBI does withdraw and rename records)."""
    new = {r["accession"]: (r["name"], r["genus"], r["family"], seqs[r["accession"]]) for r in rows}
    base = lambda a: a.split(".")[0]
    old_b, new_b = {base(a): a for a in old}, {base(a): a for a in new}
    added = sorted(set(new_b) - set(old_b))
    removed = sorted(set(old_b) - set(new_b))
    renamed, changed = [], []
    for b in sorted(set(old_b) & set(new_b)):
        o, n = old[old_b[b]], new[new_b[b]]
        if o[:3] != n[:3]:
            renamed.append(f"{new_b[b]}: {o[0]} ({o[2] or 'no family'}) -> {n[0]} ({n[2] or 'no family'})")
        if o[3] != n[3] or old_b[b] != new_b[b]:
            changed.append(f"{old_b[b]} -> {new_b[b]}")
    lst = lambda xs, f: "\n".join(f"- {f(x)}" for x in xs[:200]) + (f"\n- ... and {len(xs) - 200} more" if len(xs) > 200 else "")
    sec = [f"## Rebuild of {built[:10]}", "",
           f"{len(new)} records (was {len(old)}): {len(added)} added, {len(removed)} removed, {len(renamed)} renamed or "
           f"moved to another genus or family, {len(changed)} with a new version or sequence.", ""]
    if removed:
        sec += ["Removed (withdrawn or suppressed by NCBI):", lst(removed, lambda b: f"{old_b[b]} {old[old_b[b]][0]}"), ""]
    if renamed:
        sec += ["Renamed or moved:", lst(renamed, str), ""]
    if added:
        sec += ["Added:", lst(added, lambda b: f"{new_b[b]} {new[new_b[b]][0]}"), ""]
    if changed:
        sec += ["New version or sequence:", lst(changed, str), ""]
    path = out / "CHANGES.md"
    head = ("# Changes to our copy of NCBI's curated fungal ITS set\n\nWritten by scripts/build_orientation_db.py "
            "at each rebuild, newest first (NCBI curated-set review, rule 7).\n\n")
    prev = path.read_text().split("\n\n", 2)[2] if path.exists() and path.read_text().startswith("# Changes") else ""
    path.write_text(head + "\n".join(sec) + "\n" + prev)


if __name__ == "__main__":
    sys.exit(main())
