#!/bin/bash
#SBATCH -J igi_stage_ver
#SBATCH -c 4 --mem=8G -t 24:00:00
set -euo pipefail
source "${IGI_ENV:?export IGI_ENV=/path/to/jobs/env.sh}"
# Stage a release into the RAFT workspace as VERSIONED COPIES, which is what the workspace has
# actually held since 20261026 and what 70_stage_inputs.sh does NOT produce.
#
# 70_stage_inputs.sh writes unversioned SYMLINKS into scratch. That was the original convention and
# the links from 2026-10-10 are still sitting at the top of fastqs/<ds>/full/, dangling, pointing at
# an $IGI_WORK/release path that no longer exists. The staged releases consumers actually use are
# versioned copies on nextgenout5:
#
#   fastqs/<ds>/full/20261102/IGI-SYN-SEQ-01_20261102_full_rna_R1.fastq.gz
#   bams/<ds>/full/20261102/IGI-SYN-SEQ-01_20261102_tumor_hifi.bam
#   metadata/<ds>/truth/20261102/
#   metadata/<ds>/lens.IGI-SYN-SEQ-01.20261102.with-alleles.manifest
#
# Copies, not links, because the release lives on scratch, which the input manifest marks
# `durable: no`. A benchmark's answer key behind a link to a cleanable filesystem is a loss waiting
# to happen; the reads can be rebuilt from the recipe, but only if someone notices they are gone.
#
# FILE SELECTION IS NOT REIMPLEMENTED HERE. 70_stage_inputs.sh already knows which files are the
# final deliverables and which are mid-rebuild (its fresher_than_inputs guard), so this builds that
# script's symlink farm in a throwaway directory and copies what the farm points at. Reimplementing
# the selection would be a second source of truth that drifts.
VER=$(basename "${IGI_RELEASE:?}"); VER=${VER#release-}
DST=${IGI_RAFT_WS:-$HOME/raft}/inputs
TMP=$(mktemp -d "${TMPDIR:-/tmp}/stagefarm.XXXXXX")
trap 'rm -rf "$TMP"' EXIT
DRY=${DRY_RUN:-0}
echo "staging $IGI_RELEASE as version $VER -> $DST  (dry=$DRY)"

# DRY_RUN must NOT reach the farm builder: the farm is scratch scaffolding that this script
# reads, so it is built for real even on a dry run. Inheriting DRY_RUN=1 here silently yields
# an empty farm and a staging run that copies nothing while reporting success.
DRY_RUN=0 IGI_RAFT=$TMP bash "$IGI_REPO/jobs/70_stage_inputs.sh" >"$TMP/farm.log" 2>&1 || {
  echo "FATAL: 70_stage_inputs.sh failed building the farm"; tail -20 "$TMP/farm.log"; exit 1; }
echo "farm built: $(grep -c . <<<"$(find "$TMP/inputs" -type l)") links"

# Insert the version after the dataset name, keeping whatever separator follows it: the Illumina
# names use '_' and the 10x names use '-', and both conventions are already on disk from 20261102.
versioned() {  # versioned <basename> <dataset>
  local b="$1" ds="$2" rest sep
  rest="${b#"$ds"}"; sep="${rest:0:1}"
  printf '%s%s%s%s' "$ds" "$sep" "$VER" "$rest"
}

n_copy=0; n_skip=0; n_bytes=0
for kind in fastqs bams; do
  [ -d "$TMP/inputs/$kind" ] || continue
  while IFS= read -r l; do
    src=$(readlink -f "$l") || continue
    [ -e "$src" ] || { echo "  skip (target absent): $l"; n_skip=$((n_skip+1)); continue; }
    rel=${l#"$TMP/inputs/$kind/"}            # <ds>/<full|chr1to6>/<name>
    ds=${rel%%/*}; sub=${rel#*/}; sub=${sub%%/*}
    new=$(versioned "$(basename "$l")" "$ds")
    out="$DST/$kind/$ds/$sub/$VER"
    if [ "$DRY" = 1 ]; then echo "  would copy -> $kind/$ds/$sub/$VER/$new"; n_copy=$((n_copy+1)); continue; fi
    mkdir -p "$out"
    # -p keeps mtimes so downstream staleness checks compare BUILD times, not copy times.
    if [ -e "$out/$new" ] && [ "$out/$new" -nt "$src" ]; then n_skip=$((n_skip+1)); continue; fi
    cp -p "$src" "$out/$new.part" && mv -f "$out/$new.part" "$out/$new"
    n_bytes=$((n_bytes + $(stat -c %s "$out/$new")))
    n_copy=$((n_copy+1))
  done < <(find "$TMP/inputs/$kind" -type l | sort)
done

# Metadata. The truth bundle goes under its own version directory; the manifests keep the flat
# layout the workspace already has, with the version in the filename AND rewritten into File_Prefix.
# Without that rewrite a manifest resolves against unversioned basenames that no longer exist here.
for d in ${IGI_DATASETS:-IGI-SYN-SEQ-01 IGI-SYN-SEQ-02}; do
  tsrc="$IGI_RELEASE/truth/$d"
  if [ -d "$tsrc" ]; then
    if [ "$DRY" = 1 ]; then echo "  would copy $(find "$tsrc" -type f | wc -l) truth file(s) -> metadata/$d/truth/$VER/"
    else mkdir -p "$DST/metadata/$d/truth/$VER"; cp -p -r "$tsrc"/. "$DST/metadata/$d/truth/$VER/"
         echo "  truth -> metadata/$d/truth/$VER/ ($(find "$tsrc" -type f | wc -l) files)"; fi
  fi
  msrc="$IGI_RELEASE/manifests/$d"
  [ -d "$msrc" ] || continue
  for m in "$msrc"/*.manifest; do
    [ -e "$m" ] || continue
    nm=$(basename "$m"); pre="lens.$d"; rest="${nm#"$pre"}"
    case "$rest" in
      .chr1to6.*) new="${pre}.chr1to6.${VER}${rest#.chr1to6}" ;;
      *)          new="${pre}.${VER}${rest}" ;;
    esac
    if [ "$DRY" = 1 ]; then echo "  would write metadata/$d/$new"; continue; fi
    # Column 4 is File_Prefix; rewrite it the same way the filenames were rewritten.
    awk -F'\t' -v OFS='\t' -v ds="$d" -v ver="$VER" '
      NR==1 { print; next }
      { p=$4; r=substr(p, length(ds)+1); sep=substr(r,1,1); $4 = ds sep ver r; print }
    ' "$m" > "$DST/metadata/$d/$new"
  done
  echo "  manifests -> metadata/$d/ ($(ls "$msrc"/*.manifest 2>/dev/null | wc -l) files)"
done

echo "copied $n_copy  skipped $n_skip  bytes $(numfmt --to=iec $n_bytes 2>/dev/null || echo $n_bytes)"
