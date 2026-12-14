"""Write reference-data/<genus>/name_corrections.tsv from a specialist's published table and name rules.

For a genus where a curator has chosen whose names to follow (Panaeolus: Pietro Voto, Donn
Bialik 2026-12-14), the corrections come from two written sources, in this order:

1. A published table that gives, record by record, the paper's current name for GenBank records
   (reference-data/published_tables/<file>.tsv with columns accession, name_in_paper; --table).
   A row changes a record only when the record's filed name differs from the paper's name, and
   (when the table has a name_in_genbank column) only while the record is still filed under the
   name the paper saw: a record renamed since then is listed for a curator instead.
   Names the paper gives only as "<Genus> sp." or with "?" are not used (the paper was unsure).
   --placeholder-table: a table used only for records GenBank still files under a placeholder name
   ("<Genus> sp. MQH-2024a"): the paper that described the species names them (He et al. 2026).
2. Name rules (reference-data/<genus>/name_rules.tsv: filed_name, use_name, source, note) for
   records the table does not list: every record filed under filed_name gets use_name.

Rows a curator wrote by hand (decided_by not starting with "rule:") are kept as they are and win.
The output has the columns place_queries.py, score_benchmark.py and make_neighbours.py read.

Run: python scripts/make_name_corrections.py --genus panaeolus --table voto2024_panaeolus.tsv \\
         --decided-by "Donn Bialik (2026-12-14, card): follow Voto's names"
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mycoview_placement.genus import load_genus  # noqa: E402

COLUMNS = ["seq_id", "name_as_filed", "corrected_name", "decided_by", "date", "reason"]


def read_tsv(p: Path) -> list[dict]:
    lines = [l for l in p.read_text(encoding="utf-8").splitlines() if not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", required=True)
    ap.add_argument("--table", action="append", default=[], help="file in reference-data/published_tables/")
    ap.add_argument("--placeholder-table", action="append", default=[],
                    help="published table used only for records GenBank still files under a placeholder "
                         "(\"<Genus> sp. ...\" or the genus alone): the paper that described the species")
    ap.add_argument("--decided-by", required=True, help="who chose to follow these sources, and when")
    a = ap.parse_args()
    G = load_genus(a.genus)
    out = G.path("name_corrections.tsv")
    refset = read_tsv(G.path("refset.tsv"))
    # records of other loci (multi-locus genera): the all-loci fetch, so their names follow the same sources
    have = {r["seq_id"] for r in refset}
    for raw in sorted(G.dir.glob("raw/multilocus_sources_*.json.gz"))[-1:]:
        d = json.loads(gzip.decompress(raw.read_bytes()))
        for g in d["genbank"] + d.get("genbank_extra", []):
            if f"genbank:{g['acc']}" not in have:
                refset.append({"seq_id": f"genbank:{g['acc']}", "name": g["org"]})
                have.add(f"genbank:{g['acc']}")
    by_base = {}
    for r in refset:
        if r["seq_id"].startswith(("genbank:", "unite:")):
            by_base.setdefault(r["seq_id"].split(":", 1)[1].split(".")[0], []).append(r)

    kept = [r for r in read_tsv(out) if not r["decided_by"].startswith("rule:")] if out.exists() else []
    done = {r["seq_id"] for r in kept}
    rows, today = list(kept), date.today().isoformat()
    held: list[str] = []

    genus = G.name

    def placeholder(n: str) -> bool:
        w = n.replace("[", "").replace("]", "").split()
        return len(w) < 2 or w[1] in ("sp.", "cf.", "aff.")

    # Names the record-level tables only ever rename away (every record GenBank files under the name is
    # given another name, none is kept under it): the primary author does not accept the name, so a
    # placeholder table that gives it out (another author's concept) is held for a curator.
    renamed_away, kept_names = set(), set()
    for t in a.table:
        for p in read_tsv(ROOT / "reference-data" / "published_tables" / t):
            was, new = p.get("name_in_genbank", "").strip(), p["name_in_paper"].strip()
            kept_names.add(new)
            if was and was != new:
                renamed_away.add(was)
    rejected = renamed_away - kept_names

    for t in a.table + a.placeholder_table:
        only_placeholders = t in a.placeholder_table
        tp = ROOT / "reference-data" / "published_tables" / t
        head = tp.read_text(encoding="utf-8").splitlines()[0].lstrip("# ").strip()
        for p in read_tsv(tp):
            new = p["name_in_paper"].strip()
            w = new.split()
            if "?" in new or new.endswith(" sp.") or len(w) < 2 or not w[0][:1].isupper() or w[1][:1].isdigit():
                continue
            for r in by_base.get(p["accession"].split(".")[0], []):
                if r["seq_id"] in done or r["name"] == new:
                    continue
                if only_placeholders and not placeholder(r["name"]):
                    continue
                if only_placeholders and new in rejected:
                    held.append(f"{r['seq_id']}\tfiled now: {r['name']}\tpaper's name: {new}, a name the "
                                f"record-level table never keeps\t{head}")
                    continue
                was = p.get("name_in_genbank", "").strip()
                if was and r["name"] != was and not (len(was) >= 12 and r["name"].startswith(was)):  # typo-cut names
                    # GenBank's name changed since the paper read it (often to a provisional name):
                    # a newer judgment the paper did not see, so a curator decides
                    held.append(f"{r['seq_id']}\tfiled now: {r['name']}\tpaper read it as: {was}\t"
                                f"paper's name: {new}\t{head}")
                    continue
                rows.append({"seq_id": r["seq_id"], "name_as_filed": r["name"], "corrected_name": new,
                             "decided_by": (f"rule: published table, for a GenBank placeholder name; {a.decided_by}"
                                            if only_placeholders else f"rule: published table; {a.decided_by}"),
                             "date": today,
                             "reason": f"{head}: {p['accession']} ({p.get('collection', '')}) is {new}"})
                done.add(r["seq_id"])

    rules_path = G.path("name_rules.tsv")
    rules = {r["filed_name"]: r for r in read_tsv(rules_path)} if rules_path.exists() else {}
    for r in refset:
        rule = rules.get(r["name"])
        if not rule or r["seq_id"] in done:
            continue
        rows.append({"seq_id": r["seq_id"], "name_as_filed": r["name"], "corrected_name": rule["use_name"],
                     "decided_by": f"rule: name_rules.tsv; {a.decided_by}", "date": today,
                     "reason": f"{rule['source']}: {rule['note']}"})
        done.add(r["seq_id"])

    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: r["seq_id"]))
    by = {}
    for r in rows:
        k = f"{r['name_as_filed']} -> {r['corrected_name']}"
        by[k] = by.get(k, 0) + 1
    print(f"{out.relative_to(ROOT)}: {len(rows)} rows ({len(kept)} by hand)")
    if held:
        print(f"not changed, for a curator ({len(held)}): the record's name changed since the paper read it, "
              f"or the paper's name is one the record-level table does not accept")
        for h in held:
            print("  " + h)
    for k, n in sorted(by.items(), key=lambda x: -x[1]):
        print(f"  {n:4d}  {k}")


if __name__ == "__main__":
    main()
