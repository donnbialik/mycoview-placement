"""The reliability-by-identity table shown with every genus call (rule 5 of the NCBI curated-set review).

From scenarios.py's per_query.tsv.gz (each record tested with its own species left out): in each identity band, how
often the single closest other record was in the same genus as NCBI files it, for all fungi and for Agaricales.
    python scripts/refseq_review/reliability_table.py per_query.tsv.gz   # writes reference-data/orientation/genus_reliability.tsv
"""
import csv, gzip, sys
from pathlib import Path
OUT = Path(__file__).resolve().parents[2] / "reference-data" / "orientation" / "genus_reliability.tsv"
BANDS = [0, .85, .885, .90, .92, .943, .96, .97, .98, .99, 1.001]

def main(path):
    rows = [r for r in csv.DictReader(gzip.open(path, "rt"), delimiter="\t") if r["scenario"] == "species_out" and r["best"]]
    out = []
    for lo, hi in zip(BANDS, BANDS[1:]):
        b = [r for r in rows if lo <= float(r["best"]) < hi]
        a = [r for r in b if r["order"] == "Agaricales"]
        pct = lambda x: f"{100 * sum(r['best_genus'] == r['genus'] for r in x) / len(x):.1f}" if x else ""
        out.append(dict(low=lo, high=hi, all_pct=pct(b), all_n=len(b), agaricales_pct=pct(a), agaricales_n=len(a),
                        source="NCBI curated-set review 2026-12-15 (scripts/refseq_review)"))
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(out[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(out)
    print(open(OUT).read())

if __name__ == "__main__":
    main(sys.argv[1])
