#!/bin/bash
#SBATCH -J igi_realised
#SBATCH -c 8 --mem=48G -t 24:00:00
#SBATCH --array=1-2
# Realised alt reads per designed variant, per library. See catalog/realised_counts.py for what is
# exact here (the allele fraction) and what is not (the read counts are per RECORD, not per base).
#
# WHY IT IS A STAGE OF ITS OWN. `detection_class` is an arithmetic prediction from purity, copy
# number and a reference depth. It says what a library SHOULD show. Nothing said what each library
# actually got, so a variant that was never called could not be separated into "the caller missed
# reads that were there" and "no alt read was ever written" -- different failures, and only one of
# them belongs in a recall denominator. Measured on chr17 of IGI-SYN-SEQ-01 under release 20261119,
# one of 31 covered variants predicted `marginal` had ZERO alt reads in the tumour exome.
#
# WALL CLOCK. The cost is one pass over each readmap. The exome maps are ~68 M lines and run in
# minutes; the WGS maps are ~1e9 lines, which is why `--counts-cache-dir` exists -- the per-record
# counts are computed once per library and every later invocation reuses them. awk does the scan
# where it is available (see truth_af.record_counts), Python is the fallback.
#
# NOT IN 99_drive. This measures a finished release rather than building one, and it is useful
# against any release whose merged maps still exist. Run it by hand after the merge stages.
set -euo pipefail
source "${IGI_ENV:?export IGI_ENV=/path/to/jobs/env.sh before submitting}"
source "$(dirname "$IGI_ENV")/lib.sh"

d=${DATASETS[$((SLURM_ARRAY_TASK_ID-1))]}
M=$IGI_RELEASE/merged/$d              # exome
G=$IGI_RELEASE/wgs_merged/$d          # wgs
RNA=$IGI_RELEASE/rna/$d
R=$IGI_RELEASE/realised; mkdir -p "$R/$d"
CACHE=$R/$d/counts_cache

cd "$IGI_REPO/catalog"

args=()
for lib in tumor normal; do
  rec=$M/${d}_${lib}_records.tsv.gz
  rmp=$M/${d}_${lib}_readmap.tsv.gz
  [ -s "$rec" ] && [ -s "$rmp" ] && args+=(--library "wes_${lib}:$rec:$rmp")
done
for lib in tumor normal; do
  rec=$G/${d}_${lib}_wgs_records.tsv.gz
  rmp=$G/${d}_${lib}_wgs_readmap.tsv.gz
  [ -s "$rec" ] && [ -s "$rmp" ] && args+=(--library "wgs_${lib}:$rec:$rmp")
done
tx=$RNA/${d}_full_rna_transcripts.tsv
[ -s "$tx" ] && args+=(--rna-transcripts "$tx")

[ ${#args[@]} -gt 0 ] || { echo "no library maps found for $d under $IGI_RELEASE"; exit 1; }

OUT=$R/$d/${d}.realised_counts.tsv
python3 realised_counts.py \
  --dataset "$d" --catalog-dir output --design design.yaml \
  "${args[@]}" --counts-cache-dir "$CACHE" --out "$OUT"

[ -s "$OUT" ] || { echo "MISSING: $OUT was never written"; exit 1; }
n=$(( $(wc -l < "$OUT") - 1 ))
echo "DONE $d: $n variants measured -> $OUT  $(date)"
