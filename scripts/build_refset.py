"""Build reference-data/<genus>/refset.tsv from the genus's raw source snapshot.

Input: reference-data/<genus>/raw/sources_<date>.json.gz (genus.json can pin one),
fetched from NCBI GenBank (E-utilities), iNaturalist (API v1) and UNITE
(SH pages) by scripts/fetch/fetch_sources.js and packed by scripts/pack_raw_snapshot.py. Every sequence is stored once in `seqs`; records point to it by index.

Rules (written down so a curator can check them):
- One row per physical record. NCBI RefSeq copies (NR_...) are folded into the
  INSD record with the same sequence and voucher; the NR_ accession goes in the note.
- An iNaturalist observation that cites a GenBank accession, or that a GenBank
  record cites (e.g. "OMDL iNat # 182749103"), is folded into that GenBank row.
  The GenBank sequence is kept; if the iNat sequence differs, the note says so.
- iNat observations with no GenBank record become rows of their own
  (seq_id inat:<id>); extra variants (Sequence Variant A/B, DNA Barcode ITS #2)
  become rows inat:<id>/<variant> with the same specimen.
- UNITE species hypotheses (1.5% threshold) are attached by accession, and by
  identical sequence for members UNITE lists without an INSD accession.
  UNITE-only sequences (UDB...) become rows unite:<acc>.
- Type material is flagged in the note from GenBank /type_material and NCBI's
  sequence_from_type filter. Provenance is left "unknown" everywhere for the
  curator; nothing here decides what a name rests on.
- `name` is the name as recorded by the source (GenBank organism, iNat taxon,
  UNITE name). Other names seen for the same record are listed in the note.

Run: python scripts/build_refset.py --genus clitocybula
"""
from __future__ import annotations

import argparse
import csv
import sys
import gzip
import json
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mycoview_placement.genus import load_genus  # noqa: E402

COLUMNS = ["seq_id", "name", "provenance", "specimen", "source_url", "curator", "note", "sequence"]

INAT_GB_FIELDS = ("Genbank Accession Number", "GenBank number (URL)", "GenBank URL (ITS)", "Accession Number")
VOUCHER_FIELDS = ("Voucher Number(s)", "Voucher Number", "Herbarium Catalog Number", "PDD voucher number",
                  "Collection #", "Personal Herbarium ID", "Herbarium ID", "CollectionID",
                  "Collection identifier", "Collection Number (DTL)",
                  "Cornell Plant Pathology Herbarium (CUP) Accession Number")
NAME_FIELDS = ("Provisional Species Name", "Barcode Inferred Species or Name", "Species Name Override",
               "Mushroom Observer Consensus Name")
VARIANT_FIELDS = {"Sequence Variant A (DNA Barcode ITS)": "variant-A",
                  "Sequence Variant B (DNA Barcode ITS)": "variant-B",
                  "DNA Barcode ITS #2": "its-2"}
ACC_RE = re.compile(r"\b([A-Z]{1,2}_?\d{5,8})(?:\.\d+)?\b")
INAT_IN_GB_RE = re.compile(r"(?:iNat\w*|inaturalist\S*)\D{0,6}(\d{6,10})", re.I)


def base_acc(acc: str) -> str:
    return acc.split(".")[0]


def vkey(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9]", "", str(s)).upper()


def same_voucher(refseq_v: str, insd_v: str) -> bool:
    """RefSeq and INSD write the same voucher differently: "AH:52866" / "AH52866",
    "TENN:059430" / "TFB11485/TENN59430". Same if equal on letters and digits, or if the
    RefSeq herbarium code and number (leading zeros dropped) both appear in the INSD voucher."""
    if vkey(refseq_v) and vkey(refseq_v) == vkey(insd_v):
        return True
    m = re.fullmatch(r"\s*([A-Za-z]+)\s*[:\s-]?\s*0*(\d+)\s*", str(refseq_v))
    if not m:
        return False
    code, num = m.group(1).upper(), m.group(2)
    return any(c.upper() == code and n.lstrip("0") == num
               for c, n in re.findall(r"([A-Za-z]+)\s*[:\s-]?\s*(\d+)", str(insd_v)))


def clean(s: str) -> str:
    return " ".join(str(s).replace("\t", " ").split())


OVERRIDE = "Species Name Override"
ON_THE_FLY = ("onthefly",)   # sets built for one job (ondemand.py SLUG); curated genera keep their names as built


def inat_label(o, use_override: bool) -> tuple[str, str]:
    """(name, note) for an iNat row. Rules 0.15.0, on-the-fly sets only (Donn Bialik, 17 Dec 2026): the name is the
    observation's Species Name Override when it has one, since that is the name its sequence was checked against
    (iNat 239839799 is filed as Lactarius griseus, override L. cinereus, and its ITS is identical to L. cinereus
    records). The override is never support (assign_provenance.py: sequence_derived); the community taxon is noted."""
    taxon = clean(o["taxon"])
    v = o["fields"].get(OVERRIDE, "")
    v = clean(v) if isinstance(v, str) else ""
    if not use_override or not v or v == taxon or len(v.split()) < 2:
        return taxon, ""
    return v, f"named by its {OVERRIDE}; iNat community taxon {taxon or 'none'}"


def main(genus: str = "clitocybula") -> dict:
    g_ = load_genus(genus)
    use_override = genus in ON_THE_FLY
    RAW, OUT, SUMMARY = g_.raw_path(), g_.path("refset.tsv"), g_.path("build_summary.json")
    d = json.loads(gzip.decompress(RAW.read_bytes()))
    S = d["seqs"]

    # ---- UNITE: accession -> SH, sequence -> SH --------------------------------
    sh_by_acc: dict[str, list[str]] = defaultdict(list)
    sh_by_seq: dict[int, list[str]] = defaultdict(list)
    unite_only = []  # reps whose sequence UNITE holds but GenBank snapshot does not
    for sh in d["unite"]:
        label = f"{sh['sh']} ({clean(sh['name']) or 'no name on SH page'}; 1.5%)"
        for rep in sh["reps"]:
            sh_by_acc[base_acc(rep["acc"])].append(label)
            if rep["seq"] >= 0:
                sh_by_seq[rep["seq"]].append(label)
                unite_only.append((sh, rep))

    # ---- GenBank: fold NR_ into INSD twins -------------------------------------
    gb = d["genbank"]
    insd = [g for g in gb if not g["acc"].startswith("NR_")]
    refseq = [g for g in gb if g["acc"].startswith("NR_")]
    by_seq_insd = defaultdict(list)
    for g in insd:
        by_seq_insd[g["seq"]].append(g)
    nr_into: dict[str, list[str]] = defaultdict(list)
    kept_nr = []
    for g in refseq:
        # same sequence and same voucher (compared on letters and digits only: "AH:52866" = "AH52866")
        same_v = [t for t in by_seq_insd.get(g["seq"], []) if same_voucher(g["voucher"], t["voucher"])]
        twins = same_v or by_seq_insd.get(g["seq"], [])
        if twins:
            nr_into[twins[0]["acc"]].append(g["acc"])
            # NCBI often flags the type on the RefSeq copy only: the INSD twin of the same
            # voucher inherits it (never a twin matched on sequence alone)
            if same_v and (g["type_material"] or g["ncbi_type_filter"]) and not twins[0]["type_material"]:
                twins[0]["type_material"] = (g["type_material"] or "type") + f" (from RefSeq copy {g['acc']})"
                twins[0]["ncbi_type_filter"] = twins[0]["ncbi_type_filter"] or g["ncbi_type_filter"]
        else:
            kept_nr.append(g)
    gb_rows = insd + kept_nr
    gb_by_base = {base_acc(g["acc"]): g for g in gb_rows}
    for t_acc, nrs in nr_into.items():
        for nr in nrs:
            gb_by_base.setdefault(base_acc(nr), gb_by_base[base_acc(t_acc)])

    # ---- iNat <-> GenBank links ------------------------------------------------
    inat_by_id = {o["id"]: o for o in d["inat"]}
    inat_for_gb: dict[str, list[int]] = defaultdict(list)
    linked_inat: set[int] = set()
    for o in d["inat"]:
        for k in INAT_GB_FIELDS:
            for acc in ACC_RE.findall(o["fields"].get(k, "")):
                g = gb_by_base.get(acc)
                if g and o["id"] not in inat_for_gb[g["acc"]]:
                    inat_for_gb[g["acc"]].append(o["id"])
                    linked_inat.add(o["id"])
    for g in gb_rows:
        text = " ".join([g["isolate"], g["note"], g["voucher"], g["def"]])
        for m in INAT_IN_GB_RE.findall(text):
            oid = int(m)
            if oid in inat_by_id and oid not in inat_for_gb[g["acc"]]:
                inat_for_gb[g["acc"]].append(oid)
                linked_inat.add(oid)
            elif oid not in inat_by_id:
                inat_for_gb.setdefault("_external_" + g["acc"], []).append(oid)

    def inat_specimen(o) -> str:
        for k in VOUCHER_FIELDS:
            v = clean(o["fields"].get(k, ""))
            if v:
                herb = clean(o["fields"].get("Herbarium Name", ""))
                return f"{herb} {v}".strip() if herb and herb not in v else v
        return ""

    def inat_names(o) -> list[str]:
        out = []
        for k in NAME_FIELDS:
            v = o["fields"].get(k, "")
            v = clean(v) if isinstance(v, str) else ""
            if v:
                out.append(f"{k}: {v}")
        return out

    rows = []
    gb_seq_ids = set()

    def sh_note(acc: str, seq_idx: int) -> str:
        shs = list(dict.fromkeys(sh_by_acc.get(base_acc(acc), [])))
        how = "by accession"
        if not shs:
            shs = list(dict.fromkeys(sh_by_seq.get(seq_idx, [])))
            how = "by identical sequence"
        return f"UNITE SH {', '.join(shs)} [{how}]" if shs else ""

    for g in gb_rows:
        notes = []
        tm = clean(g["type_material"])
        if tm or g["ncbi_type_filter"]:
            notes.append("TYPE MATERIAL: " + (tm or "flagged by NCBI sequence_from_type")
                         + (" (GenBank /type_material; NCBI sequence_from_type)" if tm and g["ncbi_type_filter"]
                            else " (GenBank /type_material)" if tm else ""))
        if nr_into.get(g["acc"]):
            notes.append("RefSeq copy: " + ", ".join(nr_into[g["acc"]]))
        if g["acc"].startswith("NR_"):
            notes.append("RefSeq record with no INSD twin in this snapshot")
        s = sh_note(g["acc"], g["seq"])
        if s:
            notes.append(s)
        specimen = clean(g["voucher"]) or clean(g["culture"]) or clean(g["strain"])
        inats = inat_for_gb.get(g["acc"], [])
        other_names = []
        for oid in inats:
            o = inat_by_id[oid]
            diff = "" if o["its"] == g["seq"] else f"; iNat ITS differs ({len(S[o['its']])} bp vs {len(S[g['seq']])} bp)"
            notes.append(f"iNat https://www.inaturalist.org/observations/{oid} ({clean(o['taxon'])}, {o['quality']}{diff})")
            other_names += inat_names(o)
            if not specimen:
                specimen = inat_specimen(o)
        ext = inat_for_gb.get("_external_" + g["acc"], [])
        if ext:
            notes.append("cites iNat " + ", ".join(f"https://www.inaturalist.org/observations/{i}" for i in ext)
                         + " (no ITS on that observation in the iNat snapshot)")
            if not specimen:
                specimen = f"inat:{ext[0]}"
        if not specimen and inats:
            specimen = f"inat:{inats[0]}"
        if other_names:
            notes.append("other names: " + "; ".join(dict.fromkeys(other_names)))
        meta = [x for x in (clean(g["country"]), clean(g["collection_date"]),
                            ("leg. " + clean(g["collected_by"])) if g["collected_by"] else "",
                            ("det. " + clean(g["identified_by"])) if g["identified_by"] else "") if x]
        if meta:
            notes.append(" | ".join(meta))
        ref = clean(g["refs"].split(" | ")[0]) if g["refs"] else ""
        if ref:
            notes.append("ref: " + ref)
        seq = S[g["seq"]]
        if len(seq) < 300:
            notes.append(f"short ({len(seq)} bp)")
        rows.append({"seq_id": f"genbank:{g['acc']}", "name": clean(g["org"]), "provenance": "unknown",
                     "specimen": specimen, "source_url": f"https://www.ncbi.nlm.nih.gov/nuccore/{g['acc']}",
                     "curator": "", "note": "; ".join(notes), "sequence": seq})
        gb_seq_ids.add(g["seq"])

    # iNat observations without a GenBank record
    n_inat_rows = 0
    gb_row_for_inat = {oid: r for r in rows for oid in
                       [int(m) for m in re.findall(r"inaturalist\.org/observations/(\d+) \(", r["note"])]}
    for o in d["inat"]:
        linked = o["id"] in linked_inat
        spec = (gb_row_for_inat[o["id"]]["specimen"] if linked else "") or inat_specimen(o) or f"inat:{o['id']}"
        variants = [] if linked else [("", o["its"])]
        for k, tag in VARIANT_FIELDS.items():
            v = o["fields"].get(k)
            if isinstance(v, int) and v >= 0 and v != o["its"]:
                if linked and S[v] == gb_row_for_inat[o["id"]]["sequence"]:
                    continue
                variants.append((tag, v))
        for tag, idx in variants:
            notes = [f"iNat {o['quality']}, {o['n_ids']} IDs, {clean(o['place'])}, {o['observed_on']}, "
                     f"license {o['license'] or 'none (all rights reserved)'}"]
            notes += inat_names(o)
            cited = sorted({a for k in INAT_GB_FIELDS for a in ACC_RE.findall(str(o["fields"].get(k, "")))})
            if cited and not linked:
                notes.append("cites GenBank " + ", ".join(cited) + " (not in this ITS set)")
            for k in ("Sequencing technology", "Reads in Consensus (RiC)"):
                v = clean(o["fields"].get(k, ""))
                if v:
                    notes.append(f"{k}: {v}")
            s = sh_note("", idx)
            if s:
                notes.append(s)
            if idx in gb_seq_ids:
                notes.append("sequence identical to a GenBank record in this set (not cited by either side)")
            if len(S[idx]) < 300:
                notes.append(f"short ({len(S[idx])} bp)")
            name, why = inat_label(o, use_override)
            if why:
                notes.append(why)
            if tag:
                notes.append(f"extra sequence on the observation ({tag})"
                             + (f"; main sequence is {gb_row_for_inat[o['id']]['seq_id']}" if linked else ""))
            rows.append({"seq_id": f"inat:{o['id']}" + (f"/{tag}" if tag else ""), "name": name,
                         "provenance": "unknown", "specimen": spec,
                         "source_url": f"https://www.inaturalist.org/observations/{o['id']}",
                         "curator": "", "note": "; ".join(notes), "sequence": S[idx]})
            n_inat_rows += 1

    # UNITE-only sequences
    seen = set()
    n_unite_rows = 0
    for sh, rep in unite_only:
        if rep["acc"] in seen or base_acc(rep["acc"]) in gb_by_base:
            continue
        seen.add(rep["acc"])
        notes = [f"UNITE SH {sh['sh']} ({clean(sh['name'])}; 1.5%) [member]",
                 f"INSD name: {clean(rep['insd_name'])}" if rep.get("insd_name") else "",
                 f"area: {clean(rep['area'])}" if rep.get("area") else ""]
        rows.append({"seq_id": f"unite:{rep['acc']}", "name": clean(rep["unite_name"]), "provenance": "unknown",
                     "specimen": "", "source_url": f"https://unite.ut.ee/bl_forw_sh.php?sh_name={sh['sh']}",
                     "curator": "", "note": "; ".join(x for x in notes if x), "sequence": S[rep["seq"]]})
        n_unite_rows += 1

    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    summary = {
        "fetched": d["fetched"], "sources": d["sources"],
        "input": {"genbank": len(gb), "genbank_refseq_NR": len(refseq), "inat": len(d["inat"]),
                  "unite_sh": len(d["unite"]), "unique_sequences": len(S)},
        "output_rows": len(rows),
        "rows_by_source": {"genbank": len(gb_rows), "inat": n_inat_rows, "unite": n_unite_rows},
        "refseq_folded": sum(len(v) for v in nr_into.values()),
        "inat_folded_into_genbank": len(linked_inat),
        "type_material_rows": sum(r["note"].startswith("TYPE MATERIAL") for r in rows),
        "rows_with_unite_sh": sum("UNITE SH" in r["note"] for r in rows),
        "rows_with_specimen": sum(bool(r["specimen"]) for r in rows),
    }
    SUMMARY.write_text(json.dumps(summary, indent=2) + "\n")
    return summary


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", default="clitocybula", help="folder under reference-data (default clitocybula)")
    print(json.dumps(main(ap.parse_args().genus), indent=2))
