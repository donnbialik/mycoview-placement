"""Pack a browser fetch into a genus's raw source snapshot.

The fetch (scripts/fetch/fetch_sources.js, run in a browser tab because the build
machines have no direct network access to NCBI, iNaturalist or UNITE) produces two
JSON files:
  genbank_inat.json  {"genbank": [...], "inat": [...], "inat_taxon": <id>}
  unite.json         [{"sh", "name", "dist", "n", "ref", "chosen", "reps": [...]}, ...]
with sequences written out in full. This script stores every distinct sequence once
(`seqs`) and points records at it by index, the same layout as
reference-data/clitocybula/raw/sources_2026-12-06.json.gz, so build_refset.py reads
any genus the same way.

Rules:
- GenBank records with no sequence are dropped (counted in the summary).
- A UNITE member keeps its sequence only if GenBank's fetch does not already hold
  that accession (otherwise seq = -1 and the GenBank record is used).
- iNat sequence fields (DNA Barcode ITS #2, variants) become indices.
- No observer logins or coordinates are fetched; nothing personal beyond what the
  public record pages show by name (collector, identifier) is kept.

Run:
  python scripts/pack_raw_snapshot.py --genus megacollybia --genbank-inat g.json \
      --unite u.json --fetched 2026-12-06T15:30:00Z --unite-taxon-id 125699
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genus", required=True, help="folder name under reference-data, e.g. megacollybia")
    ap.add_argument("--genbank-inat", required=True, type=Path)
    ap.add_argument("--unite", required=True, type=Path)
    ap.add_argument("--fetched", required=True, help="ISO time the fetch ran")
    ap.add_argument("--unite-taxon-id", required=True)
    ap.add_argument("--unite-version", default="10.2")
    ap.add_argument("--genbank-source", default="",
                    help="how the GenBank records were fetched, when not the ITS-only fetch "
                         "(e.g. the all-loci fetch split by scripts/fetch/split_multilocus_fetch.py)")
    a = ap.parse_args()

    genus = a.genus.capitalize()
    gi = json.loads(a.genbank_inat.read_text())
    unite = json.loads(a.unite.read_text())

    seqs: list[str] = []
    index: dict[str, int] = {}

    def idx(s: str) -> int:
        s = s.strip().upper()
        if s not in index:
            index[s] = len(seqs)
            seqs.append(s)
        return index[s]

    genbank, dropped = [], []
    for g in gi["genbank"]:
        if not g.get("seq"):
            dropped.append(g["acc"])
            continue
        genbank.append({**g, "seq": idx(g["seq"])})
    gb_acc = {g["acc"].split(".")[0] for g in genbank}

    inat = []
    for o in gi["inat"]:
        fields = {}
        for k, v in o["fields"].items():
            fields[k] = idx(v["seq"]) if isinstance(v, dict) and v.get("seq") else v
        inat.append({**o, "fields": fields, "its": idx(o["its"])})

    for sh in unite:
        for r in sh["reps"]:
            # UNITE's member table can show "EU623677(13)": accession plus how many identical
            # sequences it stands for; keep the two apart
            m = re.fullmatch(r"(.+?)\((\d+)\)", r["acc"].strip())
            if m:
                r["acc"], r["count"] = m.group(1), int(m.group(2))
            r.setdefault("count", 1)
            s = r.get("seq") or ""
            r["seq"] = idx(s) if s and r["acc"].split(".")[0] not in gb_acc else -1

    out = {
        "fetched": a.fetched,
        "sources": {
            "genbank": a.genbank_source or (
                f"NCBI E-utilities esearch/efetch nucleotide; term: {genus}[Organism] AND (ITS OR "
                f"\"internal transcribed spacer\" OR 5.8S); type flag: sequence_from_type[Filter] and /type_material"),
            "inat": f"iNaturalist API v1 observations taxon_id={gi.get('inat_taxa') or gi['inat_taxon']} "
                    "with observation field DNA Barcode ITS",
            "unite": f"UNITE {a.unite_version} SH search, threshold 1.5%, taxon {genus} "
                     f"(UNITE taxon id {a.unite_taxon_id}), SH pages",
            "note": "iNat observer logins and coordinates removed from this snapshot; see each observation page",
        },
        "seqs": seqs, "genbank": genbank, "inat": inat, "unite": unite,
    }
    day = a.fetched[:10]
    dest = ROOT / "reference-data" / a.genus / "raw" / f"sources_{day}.json.gz"
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(gzip.compress(json.dumps(out, separators=(",", ":")).encode(), mtime=0))
    print(json.dumps({"written": str(dest.relative_to(ROOT)), "genbank": len(genbank),
                      "genbank_dropped_no_sequence": dropped, "inat": len(inat), "unite_sh": len(unite),
                      "unite_members": sum(len(s["reps"]) for s in unite), "unique_sequences": len(seqs)}, indent=1))


if __name__ == "__main__":
    main()
