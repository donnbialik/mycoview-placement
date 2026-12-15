"""Build MycoView's type supplement to NCBI's curated fungal ITS set (rule 4 of the NCBI curated-set review).

NCBI's curated set (RefSeq Targeted Loci) lacks many species whose type sequences we already hold in our curated
reference sets: on 15 Dec 2026, 47 of 110 type-sequenced Pluteus names, 18 of 23 Panaeolus and 3 of 6 Clitocybula,
and it has no Camarophyllopsis at all. The orientation step ("Finding the group", src/mycoview_placement/orient.py)
reads this supplement beside NCBI's set. Every record keeps the label "MycoView type supplement" so a result never
passes one off as NCBI's. Donn approved this on 15 Dec 2026 (card "Yes, all nine"; spec section "How far to trust
NCBI's curated set").

Which records go in:
  - rows whose provenance is "type" in a curated reference set (reference-data/<genus>/refset.tsv and
    reference-data/genus-checks/*/refset.tsv), plus the unmarked types in reference-data/hidden_types.tsv;
  - only names NCBI's set does not already hold, and never a record NCBI already copied into its set
    (refseq_sources.tsv.gz);
  - at least 450 bases, so a partial read can't outvote a full ITS;
  - never a reference the membership check found misfiled (reference-data/<genus>/tree/membership.json);
  - one record per name: the longest.
Lineage: the most common lineage of the genus in NCBI's set; a genus NCBI lacks takes its lineage from
reference-data/orientation/genus_lineage.tsv (with the paper it rests on). The family corrections in genus_rules.tsv
are not applied here: the orientation step keeps NCBI's families, and the membership check applies the corrections.

    python scripts/build_type_supplement.py      # writes reference-data/orientation/type_supplement.{fasta,tsv}.gz
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "reference-data"
ORIENT = DATA / "orientation"
MIN_LEN = 450
RANKS = ("kingdom", "phylum", "class", "order", "family", "genus")
csv.field_size_limit(sys.maxsize)


def _tsv(path: Path) -> list[dict]:
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _acc(seq_id: str) -> str:
    return seq_id.split(":", 1)[-1].split(".")[0].upper()


def refsets() -> list[tuple[str, Path]]:
    out = [(p.parent.name, p) for p in sorted(DATA.glob("*/refset.tsv"))]
    out += [(f"genus-checks/{p.parent.name}", p) for p in sorted(DATA.glob("genus-checks/*/refset.tsv"))]
    return out


def misfiled() -> set[str]:
    bad = set()
    for p in DATA.glob("*/tree/membership.json"):
        for m in json.loads(p.read_text()).get("misfiled", []):
            bad.add(_acc(m.get("seq_id") or m.get("tip", "")))
    return bad


def main() -> None:
    rs = _tsv(ORIENT / "refseq_its_fungi.tsv.gz")
    rs_names = {r["name"] for r in rs}
    copied = {_acc(r["source"]) for r in _tsv(ORIENT / "refseq_sources.tsv.gz")}
    lineage_of: dict[str, tuple] = {}
    by_genus: dict[str, Counter] = {}
    for r in rs:
        if r["genus"]:
            by_genus.setdefault(r["genus"], Counter())[tuple(r[k] for k in RANKS)] += 1
    for g, c in by_genus.items():
        lineage_of[g] = c.most_common(1)[0][0]
    extra = {r["genus"]: r for r in _tsv(ORIENT / "genus_lineage.tsv")}
    bad = misfiled()

    seq_of: dict[str, tuple[str, str]] = {}          # accession -> (sequence, refset)
    cands: list[dict] = []
    for where, path in refsets():
        for r in _tsv(path):
            seq_of[_acc(r["seq_id"])] = (r["sequence"].upper().replace("U", "T"), where)
            if r["provenance"] == "type":
                cands.append(dict(acc=_acc(r["seq_id"]), seq_id=r["seq_id"], name=r["name"], where=where,
                                  evidence=f"provenance 'type' in reference-data/{where}/refset.tsv"))
    for r in _tsv(DATA / "hidden_types.tsv"):
        if r["type_kind"] in ("holotype", "isotype", "epitype", "neotype", "lectotype") and r["accession"].upper() in seq_of:
            cands.append(dict(acc=r["accession"].upper(), seq_id=f"genbank:{r['accession']}", name=r["name"],
                              where=seq_of[r["accession"].upper()][1],
                              evidence=f"{r['type_kind']} not marked in GenBank (reference-data/hidden_types.tsv: {r['source'][:160]})"))

    chosen: dict[str, dict] = {}
    skipped = Counter()
    for c in cands:
        s = seq_of.get(c["acc"], ("", ""))[0]
        g = c["name"].split()[0].strip("[]'\"")
        why = ("name already in NCBI's set" if c["name"] in rs_names else
               "already copied into NCBI's set" if c["acc"] in copied else
               "misfiled reference" if c["acc"] in bad else
               f"shorter than {MIN_LEN} bases" if len(s) < MIN_LEN else
               "not a formal name" if (len(c["name"].split()) < 2 or re.search(r"\bsp\.|\bcf\.|\baff\.|'", c["name"])) else
               "no lineage for the genus" if g not in lineage_of and g not in extra else "")
        if why:
            skipped[why] += 1
            continue
        if c["name"] not in chosen or len(s) > len(chosen[c["name"]]["seq"]):
            lin = lineage_of.get(g) or tuple(extra[g].get(k, g) for k in RANKS)
            chosen[c["name"]] = dict(c, seq=s, lineage=lin,
                                     lineage_source=("NCBI's set, same genus" if g in lineage_of else
                                                     f"genus_lineage.tsv ({extra[g]['source']})"))

    ORIENT.mkdir(parents=True, exist_ok=True)
    rows = sorted(chosen.values(), key=lambda r: r["name"])
    fa, tsv = ORIENT / "type_supplement.fasta.gz", ORIENT / "type_supplement.tsv.gz"
    with gzip.GzipFile(fa, "wb", mtime=0) as fh:
        fh.write("".join(f">{r['acc']}\n{r['seq']}\n" for r in rows).encode())
    with gzip.GzipFile(tsv, "wb", mtime=0) as fh:
        lines = ["\t".join(("accession", "name", "taxid", *RANKS, "type_material", "title", "source", "evidence",
                            "lineage_source"))]
        for r in rows:
            lines.append("\t".join((r["acc"], r["name"], "", *r["lineage"], "yes",
                                    f"{r['name']} ITS; type sequence from MycoView's curated set ({r['where']})",
                                    "MycoView type supplement", r["evidence"], r["lineage_source"])))
        fh.write(("\n".join(lines) + "\n").encode())
    info_p = ORIENT / "build_info.json"
    info = json.loads(info_p.read_text())
    info["type_supplement"] = dict(
        records=len(rows), built=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        rule="MycoView type sequences for names NCBI's curated set lacks (NCBI curated-set review, 15 Dec 2026)",
        files={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (fa, tsv)},
        by_genus=dict(Counter(r["lineage"][5] for r in rows)), skipped=dict(skipped))
    info_p.write_text(json.dumps(info, indent=1) + "\n")
    print(f"type supplement: {len(rows)} records; by genus {info['type_supplement']['by_genus']}; skipped {dict(skipped)}")


if __name__ == "__main__":
    main()
