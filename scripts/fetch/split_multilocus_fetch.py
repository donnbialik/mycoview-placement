"""Split an all-loci browser fetch into the ITS inputs that pack_raw_snapshot.py reads.

The all-loci fetch (fetch_sources.js fetchGenBankAllLoci + fetchINat for each DNA Barcode
field, saved as one .json.gz bundle) holds every GenBank record of the genus up to 12 kb.
The ITS reference tree needs only the records that hold ITS, in the layout of the older
ITS-only fetch. This script writes that layout and a list of what it left out and why.

Rules (written down so a curator can check them):
- A record holds ITS when its definition line or a feature (key, gene, product, note)
  names ITS1, ITS2, 5.8S or "internal transcribed spacer". This is the same test as the
  Entrez text query the ITS-only fetch used, applied to the fields we keep.
- Left out of the ITS set (and listed in the exclusions file):
  * whole-genome scaffolds and contigs ("whole genome", "scaffold", "contig" in the definition);
  * patent sequences;
  * records of animals that share a fungal genus name (--exclude-organism, e.g. the sea slug
    Galeropsis monodonta, which NCBI files under a homonym of the fungal genus Galeropsis).
- Records of the outgroup genus (--outgroup-organism) are left out of the ingroup set and
  written to a separate file, so they become outgroup rows, never ingroup references.
- iNat: the ITS observations of every taxon fetched are merged (one list).

Run:
  python scripts/fetch/split_multilocus_fetch.py --bundle panaeolus_genbank_inat_2026-12-14.json.gz \
      --unite panaeolus_unite_2026-12-14.json.gz --unite-genus Panaeolus --outgroup-organism Staktophyllus --outgroup-organism guttulatus \
      --exclude-organism "Galeropsis monodonta" --out /tmp/panaeolus-fetch
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
from pathlib import Path

ITS_RE = re.compile(r"internal transcribed spacer|\bits ?1\b|\bits ?2\b|5\.8s", re.I)
WGS_RE = re.compile(r"whole genome|scaffold|contig", re.I)
PATENT_RE = re.compile(r"^(JP|WO|US|EP|KR|CN) \S+[-/]", re.I)


def text_of(r: dict) -> str:
    feats = " ".join(" ".join([f.get("key", ""), f.get("gene", ""), f.get("product", ""), f.get("note", "")])
                     for f in r.get("features", []))
    return f"{r['def']} {feats}"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bundle", required=True, type=Path)
    ap.add_argument("--unite", required=True, type=Path)
    ap.add_argument("--unite-genus", required=True, help="key of the UNITE fetch to keep (taxon of the genus)")
    ap.add_argument("--outgroup-organism", action="append", default=[],
                    help="text in the GenBank organism name of outgroup records, e.g. Staktophyllus; "
                         "repeat for synonyms filed under the ingroup genus, e.g. 'guttulatus'")
    ap.add_argument("--exclude-organism", action="append", default=[])
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()

    b = json.loads(gzip.decompress(a.bundle.read_bytes()))
    u = json.loads(gzip.decompress(a.unite.read_bytes()))
    a.out.mkdir(parents=True, exist_ok=True)

    seen, ingroup, outgroup, excluded = set(), [], [], []
    for r in b["genbank"] + b.get("genbank_extra", []):
        if r["acc"] in seen:
            continue
        seen.add(r["acc"])
        why = ""
        if any(r["org"].startswith(x) for x in a.exclude_organism):
            why = "animal sharing the genus name (excluded organism)"
        elif PATENT_RE.match(r["def"]):
            why = "patent sequence"
        elif WGS_RE.search(r["def"]):
            why = "whole-genome scaffold or contig"
        elif not ITS_RE.search(text_of(r)):
            why = "no ITS in this record (other locus; used by the multi-locus tree)"
        if why:
            excluded.append({"acc": r["acc"], "org": r["org"], "why": why})
            continue
        # keep only the fields the ITS fetch had
        keep = {k: r[k] for k in ("acc", "gi", "def", "org", "voucher", "isolate", "strain", "culture",
                                  "type_material", "country", "collected_by", "identified_by",
                                  "collection_date", "note", "refs", "seq", "ncbi_type_filter")}
        (outgroup if any(x.lower() in r["org"].lower() for x in a.outgroup_organism) else ingroup).append(keep)

    inat = []
    taxa = b.get("inat_taxa", {})
    for key, obs in b["inat"].items():
        if key.endswith("|DNA Barcode ITS"):
            inat.extend(obs)
    main_taxon = next(iter(taxa.values())) if taxa else ""
    (a.out / "genbank_inat.json").write_text(json.dumps({"genbank": ingroup, "inat": inat, "inat_taxon": main_taxon, "inat_taxa": taxa}))
    (a.out / "genbank_outgroup_genus.json").write_text(json.dumps(outgroup))
    (a.out / "unite.json").write_text(json.dumps(u["unite"][a.unite_genus]))
    (a.out / "its_exclusions.tsv").write_text(
        "acc\torganism\twhy\n" + "".join(f"{e['acc']}\t{e['org']}\t{e['why']}\n" for e in excluded))
    counts = {}
    for e in excluded:
        counts[e["why"]] = counts.get(e["why"], 0) + 1
    print(json.dumps({"its_ingroup_genbank": len(ingroup), "outgroup_genus_genbank": len(outgroup),
                      "inat_its": len(inat), "unite_sh": len(u["unite"][a.unite_genus]),
                      "excluded": counts}, indent=1))


if __name__ == "__main__":
    main()
