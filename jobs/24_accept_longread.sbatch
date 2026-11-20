#!/bin/bash
#SBATCH -J igi_accept_lr
#SBATCH -c 24 --mem=64G -t 24:00:00
#SBATCH --array=1-4
# Acceptance for the four long-read WGS arms. Nothing read them before this stage existed.
#
# WHY. `22_accept_wgs` opens the two SHORT-read WGS libraries; `93_align_qc` aligns a sample of a
# long-read TUMOUR library and measures how the reads behave as reads. So for the life of the project
# no check had ever asked what a long-read library SAYS, and no check had opened a long-read NORMAL at
# all. The 2026-11-18 audit did, and found every long-read normal carrying every truncal somatic SNV
# and indel in the catalog -- pooled alt fraction 0.50 where the design says 0, in all four normals of
# both datasets. ClairS recalled 0 of ~2,000 truncal events on HiFi and ONT as a result. The generator
# bug is fixed (the `use_events` guard in derived.py); this is the check that would have caught it, and
# which has to exist so it cannot come back.
#
# CHROMOSOMES. chr8, chr17 and chrX, chosen so every clonality tier is represented without aligning a
# whole genome four times: chr8 carries the MYC amplicon (T_amp) and 8p loss (T_LOH), chr17 is LOH on
# both arms in both datasets (T_LOH, T_het), and chrX is hemizygous in these two male samples (T_hem)
# and carries the sex-chromosome depth check that found both datasets sequenced male X and Y at full
# autosomal depth. Subclonal tiers fall out of all three.
#
# RETRY. A failed check exits IGI_EXIT_VERDICT, not 1, so 99_drive does not retry a deterministic
# verdict. See lib.sh.
set -euo pipefail
source "${IGI_ENV:?export IGI_ENV=/path/to/jobs/env.sh before submitting}"
source "$(dirname "$IGI_ENV")/lib.sh"

# task -> (dataset, platform). 1,2 = ds-01 hifi/ont; 3,4 = ds-02 hifi/ont.
i=$((SLURM_ARRAY_TASK_ID - 1))
d=${DATASETS[$((i / 2))]}
PLAT=$([ $((i % 2)) -eq 0 ] && echo hifi || echo ont)

ACCEPT_CHROMS=(chr8 chr17 chrX)
A=$IGI_RELEASE/longread_bams/$d/$PLAT
R=$IGI_RELEASE/longread_acceptance/$d
mkdir -p "$A" "$R"
assert_write_path "$A"
assert_write_path "$R"

MM2_IMG=$IGI_REF/imgs/quay.io_biocontainers_minimap2_2.28--h577a1d6_4.sif
[ -f "$MM2_IMG" ] || { echo "missing minimap2 image $MM2_IMG"; exit 1; }

if [ "$PLAT" = hifi ]; then PRESET=map-hifi; else PRESET=map-ont; fi

# One merged BAM per library over the chosen chromosomes. Per-chromosome libraries are aligned
# separately and merged, so a chromosome that has to be rebuilt does not force the others to realign.
for lib in tumor normal; do
  parts=()
  for c in "${ACCEPT_CHROMS[@]}"; do
    if [ "$PLAT" = hifi ]; then
      src=$IGI_RELEASE/pacbio/$d/${d}_${c}_${lib}_hifi.bam
    else
      src=$IGI_RELEASE/ont_wgs/$d/${d}_${c}_${lib}_ont_wgs.fastq.gz
    fi
    [ -s "$src" ] || { echo "missing $PLAT $lib library $src"; exit 1; }
    out=$A/${d}_${c}_${lib}.bam
    # A BAM older than the library it came from is REBUILT, not kept: grading a stale alignment is how
    # a release gets scored on data it no longer contains (build-reference section 22).
    if [ ! -s "$out" ] || [ "$src" -nt "$out" ]; then
      rm -f "$out" "$out.bai"
      if [ "$PLAT" = hifi ]; then
        singularity exec -B "$IGI_BIND" "$IGI_SAMTOOLS_IMG" samtools fastq -@4 "$src" \
          > "$A/${c}_${lib}.fq" 2> "$A/${c}_${lib}.fastq.err"
        reads=$A/${c}_${lib}.fq
      else
        reads=$src
      fi
      singularity exec -B "$IGI_BIND" "$MM2_IMG" \
        minimap2 -ax "$PRESET" -t 22 -R "@RG\tID:${d}_${c}_${lib}_${PLAT}\tSM:${d}_${lib}\tPL:$([ "$PLAT" = hifi ] && echo PACBIO || echo ONT)" \
        "$IGI_FASTA_NOALT" "$reads" 2> "$A/${c}_${lib}.mm2.err" \
        | singularity exec -B "$IGI_BIND" "$IGI_SAMTOOLS_IMG" samtools sort -@4 -m 2G -o "$out" - \
        || { tail -20 "$A/${c}_${lib}.mm2.err"; exit 1; }
      rm -f "$A/${c}_${lib}.fq"
    fi
    parts+=("$out")
  done
  merged=$A/${d}_${lib}.bam
  if [ ! -s "$merged" ] || [ "${parts[0]}" -nt "$merged" ]; then
    rm -f "$merged" "$merged.bai"
    singularity exec -B "$IGI_BIND" "$IGI_SAMTOOLS_IMG" samtools merge -@4 -f "$merged" "${parts[@]}"
  fi
  singularity exec -B "$IGI_BIND" "$IGI_SAMTOOLS_IMG" samtools index "$merged"
done

cd "$IGI_REPO/catalog"
REPORT=$R/${d}_${PLAT}.json
python3 accept_longread.py --dataset "$d" --catalog-dir output --design design.yaml \
  --tumor-bam "$A/${d}_tumor.bam" --normal-bam "$A/${d}_normal.bam" \
  --reference "$IGI_FASTA_NOALT" --chroms "$(IFS=,; echo "${ACCEPT_CHROMS[*]}")" \
  --arms-bed "$IGI_ARMS_BED" --paths "$IGI_PATHS" --platform "$PLAT" \
  --work "$R/work_$PLAT" --report "$REPORT" || true

# Read the verdict out of the report rather than off the exit code, for the reason section 22 records:
# a stage that exits 0 having written failed checks reports a pass.
[ -s "$REPORT" ] || { echo "MISSING REPORT: $REPORT was never written"; exit 1; }
read -r n f < <(python3 -c \
  "import json;d=json.load(open('$REPORT'));print(len(d['checks']),d.get('n_fail',0))" 2>/dev/null \
  || echo "0 0")
[ "${n:-0}" -gt 0 ] || { echo "EMPTY REPORT: $REPORT ran no checks"; exit 1; }
if [ "${f:-0}" -gt 0 ]; then
  verdict_fail "FAILED CHECKS: $f of $n long-read check(s) failed for $d $PLAT"
fi
echo "DONE $d $PLAT: $n checks, 0 failed $(date)"
