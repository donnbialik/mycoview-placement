#!/usr/bin/env bash
# Rebuild the Antonin et al. 2019 (Fungal Biology 123: 431-447) tree from its Table 1 GenBank numbers,
# following the paper's methods (section 2.2) as closely as available programs allow.
# Deviations are listed in reference-data/clitocybula/published/antonin2019/README.md.
# Needs: ITSx 1.1.3 (+HMMER), MAFFT 7.221, Gblocks 0.91b, IQ-TREE 1.5.3, MrBayes 3.2.6, python with dendropy.
# Usage: scripts/published/run_antonin2019.sh <workdir> [fast|full]
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
P=$ROOT/reference-data/clitocybula/published/antonin2019
W=${1:?workdir}; MODE=${2:-fast}; THREADS=${THREADS:-4}
mkdir -p "$W"; cd "$W"
gunzip -c "$P/genbank_sequences.tsv.gz" > seqs.tsv
awk -F'\t' '{print ">"$1"\n"$3}' seqs.tsv > all.fasta
ITSx -i all.fasta -o itsx --cpu "$THREADS" --save_regions all --preserve T --partial 50 > itsx.log 2>&1
export WORK=. TABLE="$P/table1_as_transcribed.tsv"
python "$ROOT/scripts/published/antonin2019_build_matrix.py"
mafft --auto --thread "$THREADS" its.fasta > its.aln
mafft --auto --thread "$THREADS" lsu.fasta > lsu.aln
# Gblocks "less stringent": smaller final blocks (b4=5) and gap positions allowed (b5=h)
for p in its lsu; do Gblocks $p.aln -t=d -b4=5 -b5=h -e=.gb > /dev/null || true; done
python "$ROOT/scripts/published/antonin2019_concat.py"
iqtree-omp -s concat.phy -spp partitions.nex -m TESTNEW -nt "$THREADS" -seed 12345 -pre ml
if [ "$MODE" = full ]; then
  # the paper's support: standard nonparametric bootstrap, 1000 replicates
  iqtree-omp -s concat.phy -spp ml.best_scheme.nex -b 1000 -nt "$THREADS" -seed 12345 -pre boot
  # the paper ran MrBayes 3.0 for 80 million generations
  python "$ROOT/scripts/published/antonin2019_make_mrbayes.py" 80000000
  mb mrbayes_input.nex > mb.log
else
  # fast check: SH-aLRT (1000) on the ML tree
  iqtree-omp -s concat.phy -spp ml.best_scheme.nex -te ml.treefile -alrt 1000 -nt "$THREADS" -seed 12345 -pre alrt
fi
