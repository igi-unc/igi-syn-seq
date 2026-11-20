# Build jobs

The scripts that actually produce IGI-SYN-SEQ. `docs/build-reference.md` explains what each stage does
and what to edit to change a behaviour; this file is how to run them.

These are SLURM array jobs over the Python drivers in `catalog/`. The design specification describes a
Nextflow pipeline — that is the intended end state and does not exist yet.

## Setup

```bash
cp jobs/env.example.sh jobs/env.sh     # untracked; edit the paths
export IGI_ENV=$PWD/jobs/env.sh        # sbatch propagates the environment, which is how jobs find it
```

No tracked file contains an absolute path. `jobs/env.sh` and `config/sites/*.paths.yaml` are the only
two places a path belongs.

## Order

```bash
./jobs/submit.sh 01_catalog.sbatch                 # designed catalog      ~1 h x 2
                                                   # first run after 2026-11-19 also rebuilds the
                                                   # annotation cache (~2 min): the gene-type set
                                                   # changed, and the cache records which set it was
                                                   # built with. Both array tasks may rebuild it at
                                                   # once. Each writes its OWN temp file and renames
                                                   # it into place, so that is wasteful but safe. It
                                                   # was not safe when they shared one temp name:
                                                   # see 39c378e, which cost a whole submission.
./jobs/submit.sh 02_background.sbatch              # passenger background  ~2 min x 2
./jobs/submit.sh 10_wes.sbatch                     # exomes, 96 tasks      <16 h
./jobs/submit.sh 11_merge.sbatch                   # merge + prove name uniqueness
./jobs/submit.sh 12_rna.sbatch                     # bulk RNA, 16 GB      ~2 h x 2
./jobs/submit.sh 13_align.sbatch                   # bwa mem for acceptance
./jobs/submit.sh 14_accept.sbatch                  # acceptance, DNA
./jobs/submit.sh 15_accept_rna.sbatch              # acceptance, RNA + class presence
./jobs/submit.sh 20_wgs_illumina.sbatch            # short-read WGS, 96 tasks
./jobs/submit.sh 21_wgs_pacbio.sbatch              # HiFi WGS, 96 tasks
./jobs/submit.sh 22_align_wgs_tumor.sbatch         # bwa mem on the merged tumour WGS (needs 50_merge)
./jobs/submit.sh 23_align_wgs_normal.sbatch        # bwa mem on the merged normal WGS (needs 50_merge)
./jobs/submit.sh 22_accept_wgs.sbatch              # acceptance, short-read WGS; needs 22's and 23's BAMs
./jobs/submit.sh 30_kinnex_bulk.sbatch             # Kinnex bulk RNA, pre- and post-skera BAMs
./jobs/submit.sh 31_kinnex_sc.sbatch               # Kinnex single cell + cell roster + clonotypes
./jobs/submit.sh 32_tenx_gex.sbatch                # 10x 5' v2 gene expression (Cell Ranger naming)
./jobs/submit.sh 33_tenx_tcr.sbatch                # 10x 5' V(D)J (TCR)
./jobs/submit.sh 40_ont_wgs.sbatch                 # ONT WGS, 96 tasks
./jobs/submit.sh 41_ont_bulk_rna.sbatch            # ONT bulk cDNA
./jobs/submit.sh 42_ont_sc_rna.sbatch              # ONT single-cell cDNA
```

Then the stages that turn per-chromosome output into deliverables, derive the chr1to6 release, and stage
the result. These were missing from this list for a while, which made the post-rebuild sequence something
you had to reconstruct:

```bash
./jobs/submit.sh 50_merge_longread.sbatch          # merge per-chromosome long reads, 12 tasks
./jobs/submit.sh 72_pacbio_pbi.sbatch              # .pbi per merged PacBio library (samtools merge omits it)
./jobs/submit.sh 90_subset_map.sbatch              # record -> chromosome map, 2 tasks; read by every filter
./jobs/submit.sh 90_subset_chr1to6.sbatch          # chr1to6 for the six whole-library arms, 12 tasks
./jobs/submit.sh 91_merge_chr1to6.sbatch           # merge the chr1-6 shards of the four per-chromosome arms
./jobs/submit.sh 24_accept_longread.sbatch         # acceptance, long-read WGS; aligns chr8/17/X itself
./jobs/submit.sh 74_truth_bundle.sbatch           # truth bundle (design S11) + RAFT manifests
./jobs/70_stage_inputs.sh                          # symlink the release into the RAFT workspace (not sbatch)
python3 catalog/qa_release.py --release <release> --out qa.json --samtools "<cmd>"
python3 catalog/tests/test_guards.py               # the delivery guards; no cluster, no data, 0.2 s
python3 catalog/tests/test_audit_20261118.py       # the 2026-11-18 audit fixes; no cluster, 1 s
python3 catalog/accept_single_cell.py --dataset <ds> \
    --cells <...>_cells.tsv --molecules <...>_gex_molecules.tsv.gz \
    --transcripts <...>_gex_transcripts.tsv --report sc.json   # cell-type expression
```

`90_subset_map` must be re-run before `90_subset_chr1to6` whenever an arm has been rebuilt, because the
map is derived from that dataset's regenerated transcript manifest. `70_stage_inputs.sh` holds back any
chr1to6 deliverable older than what it was derived from, so a stale subset cannot be staged as current --
see build-reference §15.3 for the incident that made that necessary.

## Building a candidate release

`70_stage_inputs.sh` stages the release into the RAFT workspace as **symlinks**, so the deliverables have
no copy of their own: a builder writing into the live release root changes what the workspace serves the
moment it writes, with no staging step left to hold anything back and no old library to compare against.

So a rebuild of delivered data goes into a new root. `IGI_RELEASE` names it and every stage reads it:

```bash
export IGI_RELEASE=$IGI_WORK/release-$(date +%Y%m%d)
./jobs/73_populate_release_root.sh --from $IGI_WORK/release --to $IGI_RELEASE \
  --arm wes --arm wgs --arm pacbio --arm 'rna:*_full_rna*' \
  --except 'IGI-SYN-SEQ-02_chr*_normal*'          # what the rebuild writes; nothing matching is linked
```

The candidate root then holds links to the arms the rebuild does not touch, so the merge, subset and
acceptance stages see a complete release without copying terabytes. `--except` is what makes it safe: a
shell redirect follows a symlink, so a link left where the rebuild will write would have the job overwrite
the live release while believing it writes somewhere else. The script proves no such link exists rather
than reporting that it tried, and `IGI_RELEASE=$IGI_WORK/release` is still the default, so nothing changes
for an ordinary build.

Stage it with `IGI_RELEASE=... ./jobs/submit.sh 71_stage_after_merge.sbatch`, which is a deliberate step
and prints the root it repointed the workspace at.

## Re-running one arm

Stages `10`-`21` and the Kinnex/10x/ONT builders rebuild unconditionally; none of them skips existing
output. So a rebuild is a resubmission of the same array, and the seeds derive from
`SLURM_ARRAY_TASK_ID`, which means the same task ids reproduce the same library. The 96-task arrays index
`i = TASK-1`, `c = CHROMS_ALL[i%24]`, `j = i/24`, `l = LB[j%2]`, `d = DATASETS[j/2]`, so **ds-01 is tasks
1-48 and ds-02 is 49-96**; the 2-task arrays use task 1 for ds-01 and task 2 for ds-02.

After rebuilding any arm, the chr1to6 subsets derived from it are stale and the merges above have to be
re-run.

## Shared shell helpers

`jobs/lib.sh` is sourced next to `$IGI_ENV` and holds site-independent helpers -- currently the GNU sort
buffer, which has to be derived from the step's allocation because sort sizes its default buffer from the
machine's physical memory and never reads the cgroup limit (build-reference §16).

`02` must follow `01`: the background model reserves the positions the designed catalog occupies so the
two can never collide. `10`, `12`, `20` and `21` are independent of each other and can run together; all
four depend on `01` and `02`. Chain them with `--dependency=afterok:<jobid>`.

Stages `10`-`21` are per-chromosome, so a partial failure is re-run by resubmitting the same array with
`--array=<failed ids>`. They do **not** skip work that already exists -- a re-run rebuilds and overwrites,
which is what makes a resubmission clean rather than leaving a mixture of old and new output. An earlier
version of this file claimed they skip; they do not.

## Measurement jobs

`measure/` fits the constants the builders use. These are run once and re-run only to recalibrate; their
outputs are committed under `catalog/resources/`.

```bash
./jobs/submit.sh measure/art_profile.sbatch        # Illumina per-cycle quality profile
./jobs/submit.sh measure/gc_bias.sbatch            # capture efficiency vs interval GC
./jobs/submit.sh measure/longread_measure.sbatch   # PacBio and Kinnex length/accuracy
```

Two more are run directly rather than through sbatch, because each needs a real BAM streamed through
`samtools view` and takes minutes rather than hours:

```bash
# Kinnex MAS adapters and array structure, decoded out of skera's own tags
samtools view segmented.bam > seg.sam
python3 jobs/measure/fit_mas_adapters.py --sam seg.sam \
  --out-fasta catalog/resources/kinnex_mas8_adapters.fasta \
  --out-profile catalog/resources/kinnex_mas8_profile.json

# Kinnex size selection: real segment lengths against the simulated molecule lengths
awk -F'\t' '$1!~/^@/{print length($10)}' seg.sam > seglen.txt
python3 jobs/measure/fit_kinnex_size_selection.py --real-lengths seglen.txt \
  --manifest <dataset>_full_rna_transcripts.tsv \
  --out catalog/resources/kinnex_size_selection.json
```

`measure/fit_gc_bias.py` and `measure/measure_longread.py` can also be run directly, and the second is
how a simulated long-read output is checked against its target.

Every single-cell assay (`31`, `32`, and the TCR and ONT single-cell arms when written) must run with the
**same seed, 9100**. The cell roster and the molecule pool are derived from it, so a different seed gives a
different roster and a barcode stops meaning one cell across assays -- the one property the single-cell
design exists to provide.

## Four things that will bite

**Read-name uniqueness is proved, not assumed.** `11_merge.sbatch` sorts the merged read names and fails
the job if the count of distinct names differs from the count of reads. An earlier build had 667,090 of
1,000,832 record ids duplicated because ids restarted at 1 on each chromosome, and the integrity check of
the day passed anyway — it verified that names *resolve*, not that they are *unique*. Do not remove that
check to save wall time.

**`zcat | head` fails under `set -o pipefail`.** `head` exits once satisfied, `zcat` takes SIGPIPE, and
pipefail turns that into a failed pipeline. This killed two jobs. Where subsampling is unavoidable the
scripts turn pipefail off around it and verify the record count afterwards; elsewhere they use
`tail -n +2`, which reads to EOF.

**A held task is a silent stop, so watch for the hold and not just for failure.** On 2026-10-12 a
two-second cluster-wide launch failure put 56 tasks across four jobs into
`launch_failed_requeued_held`; nothing ran for the next 1 h 56 m and no failure was ever reported,
because requeue-held is a `PENDING` state with no exit code and no end time. The pending reason is not in
`sacct`, so a watcher built on job states cannot see it:

```bash
squeue -u "$USER" -h -o '%i|%j|%T|%r' | awk -F'|' '$4 ~ /[Hh]eld/'   # both spellings SLURM uses
for i in <ids>; do scontrol release "$i"; done                        # once the cause is understood
```

Nothing needs cleaning up after a launch failure -- the batch script never started, so no partial output
exists -- but check *why* before releasing: a blip wants a release, an unreachable `WorkDir` or
unwritable log directory would be released straight back into failing. Note also that
`--array=1-96%6` does not bound the damage: the scheduler tries the next task the moment one fails, so a
single transient fault cascades through every remaining task in seconds. §31 of `docs/build-reference.md`
has the measurements.

**`afterok` on an array is all-or-nothing across every task, so cancelling one task kills every dependent
job.** After one task of `50_merge_longread` was cancelled to rebuild it, three stages still sat on
`afterok:<arrayjob>_*` -- `72_pacbio_pbi`, `23_align_wgs_normal`, `22_accept_wgs`. All three would have
gone to `DependencyNeverSatisfied` the moment the last running task finished, hours later, with the
cancellation looking like the cause of three unrelated failures. Name the tasks a stage actually needs:

```bash
# merge_lr layout: asy=ASSAYS[i/4], j=i%4, l=LB[j%2], d=DATASETS[j/2]
#   tasks 1-4 wgs   5-8 pacbio   9-12 ont_wgs      (odd=tumour, even=normal; 1,2=ds-01, 3,4=ds-02)
--dependency=afterok:<merge_lr>_1:<merge_lr>_3     # the tumour WGS merges only
```

Two of the three needed nothing at all -- their inputs had completed hours earlier -- so they were
resubmitted bare and `72_pacbio_pbi` finished in minutes. Work out what a stage actually consumes before
giving it a dependency on a whole array; `scontrol update Dependency=` is refused once the dependency
names a cancelled or failed job, so the only remedy afterwards is cancel and resubmit.
