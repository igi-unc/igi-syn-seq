# Audit findings: release 20261102 against LENS v2.0.0-dev

Audit date: 2026-11-18. Repo at `7c6abb5`. Written for the agent that builds the next release.

**Status: every item is OPEN.** The audit was read-only; no code, data or truth file was changed.

## What was audited

| | Path |
|---|---|
| LENS runs | `~/raft/projects/lens-v2.0.0-dev-igi-syn-seq-01-20261102`, `~/raft/projects/lens-v2.0.0-dev-igi-syn-seq-02-20261102` |
| Truth bundles | `~/raft/inputs/metadata/IGI-SYN-SEQ-0{1,2}/truth/20261102/` |
| Design | `config/design.yaml`, `docs/IGI-SYN-SEQ-design.md` |

Everything below was measured from LENS outputs, the aligned BAMs in the LENS work directories, and
the truth bundles. Items marked *measured in reads* do not depend on any caller's behaviour.

## Work order

| ID | Item | Owner | Needs rebuild |
|---|---|---|---|
| G1 | Long-read normals carry truncal somatic SNV/indels | generator | all four long-read WGS arms, both datasets |
| G2 | chrX/chrY at autosomal depth in male datasets | generator | every DNA arm |
| G3 | 10x GEX has one expression profile for all cell types | generator | sc GEX arms |
| T1 | Splice-causal SNVs missing from `somatic.vcf.gz` | truth bundle | no (truth only) |
| T2 | ds-02 `T_LOH` tier is mostly inside the MHC | design | stage 1 if changed |
| T3 | ds-02 `A1` tier is below detection | design | stage 1 if changed |
| T4 | HLA class I baseline TPM far too low | generator resource | RNA arms |
| T5 | sc tumour fraction 35 % against bulk purity 0.70 / 0.45 | design decision | document or change |
| T6 | No host-virus chimeric RNA | generator | RNA arms |
| T7 | 19 fusions / 99 SVs against 20 / 100 in `design.yaml` | design or truth | no |
| T8 | Normal WGS depth and long-read tumour depth | design decision | optional |
| L1-L6 | LENS-side problems | LENS, not this repo | no |

G1 is the only item that invalidates a whole class of results (long-read somatic SNV/indel calling).
Do it first.

---

## Generator bugs

### G1. Long-read WGS normals carry every truncal somatic SNV/indel

*Measured in reads.* Affects HiFi and ONT, ds-01 and ds-02.

**Symptom.** ClairS recalls 0 of the truncal truth events (`T_het`, `T_LOH`, `T_amp`) on HiFi and ONT
in both datasets; they are absent even from the unfiltered ClairS VCF. Subclone A recall on ds-01 HiFi
is 0.71, so the caller is working.

**Evidence.** Pileups at 33 truncal SNVs per dataset, pooled alt fraction:

| Library | `T_het` sites | Designed |
|---|---|---|
| ds-01 HiFi normal | 0.50 | 0 |
| ds-01 ONT normal | 0.50 | 0 |
| ds-02 HiFi normal | 0.50 | 0 |
| ds-02 ONT normal | 0.50 | 0 |
| ds-01 HiFi / ONT tumour | 0.51 / 0.49 | 0.336 |
| ds-02 HiFi / ONT tumour | 0.50 / 0.46 | 0.295 |

`T_LOH` sites: normals 0.44-0.50; tumours about 0.75 against a designed 0.538 (ds-01) / 0.45 (ds-02).
The tumour VAFs are inflated because the normal-cell fraction of the tumour library carries the
variants too.

**Cause.** `catalog/igi_catalog/derived.py`:

```python
# line 526
clone = "T" if (src == "NORMAL" or kind == "pre_cna") else src
...
# line 577 - `events` is passed with no NORMAL guard
seq = rearrange.realise(env.genome, env.germline, events, env.clones, clone, hap, segs,
                        mei_sequence=insert_sequence_factory(...), only_pre_cna=pre_only)
```

A NORMAL source is given `clone = "T"` and the full `events` set, so it receives every clone-T SNV and
indel. SVs and translocations in the same function are guarded (`... if src != "NORMAL" else []`),
which is why Severus still finds 47 of 50 (ds-01) and 52 of 60 (ds-02) truncal SVs on HiFi, and why
fusions and the integrated virus are unaffected.

The short-read path is correct and is the model to copy:

```python
# catalog/igi_catalog/pipeline.py:342
use = [] if src == "NORMAL" else evs
```

`rna.py` (around line 113) is also guarded. `catalog/run_pacbio_wgs.py` and `catalog/run_ont.py` pass
`events` to `build_derived` unconditionally, so the guard has to live in `derived.py`.

**Fix.** Pass an empty event set to `rearrange.realise` when `src == "NORMAL"`. Check every other
`realise` call in `derived.py` (partner-chromosome plans for translocations) for the same omission.

**Rebuild.** All four long-read WGS arms (HiFi tumour, HiFi normal, ONT tumour, ONT normal) in both
datasets. The tumour arms need it too, because their normal-cell fraction is wrong.

**Acceptance check to add.** `22_accept_wgs` covers short reads only. Add a long-read check that:

1. reads the NORMAL library at truncal truth SNVs and requires alt fraction about 0 (sequencing-error level);
2. reads the TUMOUR library at the same sites and requires the pooled VAF to match `expected_vaf_dna`.

One-site reproduction (use the reference the BAM was aligned to):

```bash
samtools mpileup -r chr1:1312488-1312488 -f <ref.fa> -Q0 -q0 -B <long-read normal BAM>
```

**History.** The unguarded call is present at least as far back as commit `0a44310` (2026-10-03), so
earlier releases are probably affected. Their staged data was not checked.

### G2. chrX and chrY are sequenced at full autosomal depth in two male datasets

*Measured in reads.* Both datasets are declared male. Every DNA arm is affected.

- ds-01 WGS normal mean depth: chr1 29.8x, chrX 29.8x, chrY 30.4x. ds-02 is the same.
- HiFi reads per Mb on chrX equals the autosomes.
- Germline genotypes on chrX/chrY are correctly haploid. Only the dosage is wrong: a male sample
  should show about half the autosomal depth on the non-PAR parts of chrX and chrY.
- Consequence seen in LENS: Sequenza reports `female_flag TRUE` / sex unknown for both datasets.

**Fix.** Emit one copy, not two, of non-PAR chrX and of chrY for a male sample, in the normal source
and as the starting state of tumour clones, across the short-read and long-read paths. Decide how the
PARs are handled and write it in the design doc.

**Acceptance check to add.** Depth ratio chrX(non-PAR)/autosome and chrY/autosome about 0.5 in each
normal library.

### G3. 10x GEX has one expression profile for all 11 truth cell types

*Measured in reads* (Cell Ranger counts joined to `cells.tsv`).

- Marker levels per 10k UMI are the same in every truth cell type, CD8 T cells included: CD3E about
  0.2, EPCAM about 4.5, KRT8 about 5.8. Only UMI depth differs between types.
- SingleR gives every truth type the same mix of labels (Epithelial / Tissue_stem / Fibroblasts).
- Tumour against normal still separates through copy number: 1,371 of 1,385 called tumour cells are
  truth tumour cells in ds-01.
- This contradicts `docs/IGI-SYN-SEQ-design.md` section 9, which says immune and stromal cell-type
  profiles come from the IPISRC044 UCSF SCG1 data.

**Fix.** Give each truth cell type its own expression profile as section 9 describes, or change
section 9 to say cell types are labels only.

**Acceptance check to add.** For each truth cell type, its canonical markers (for example CD3E and
CD8A for CD8 T, MS4A1 for B, EPCAM for tumour) are enriched against the other types.

---

## Truth bundle and design

### T1. Splice-causal SNVs are missing from `somatic.vcf.gz`

All 15 splice-causal SNVs per dataset are in the reads (called at 12-14 of 15 on WES and WGS) but are
listed only in `splice_events.tsv`. A scorer that uses the VCF counts them as false positives.
Add them to `somatic.vcf.gz` with a tier or INFO tag that marks them as splice-causal.

### T2. ds-02 `T_LOH` tier is confounded with the MHC

49 of the 62 designed events in chr6:28.5-33.5 Mb are `T_LOH`, and 48 of the 73 designed `T_LOH` SNVs
sit in that window, because it is the only LOH region on chr1-6. ds-02 `T_LOH` SNV recall is
0.32-0.40 against 0.84 in ds-01; outside the MHC it is 23 of 25. Add a second LOH region outside the
MHC, or cap how many `T_LOH` events the MHC window may hold.

### T3. ds-02 `A1` tier is below detection

Expected VAF is about 0.015 (CCF 0.10, purity 0.45, CN 4). Recall is 0.05-0.12 on every assay. That is
190 of the 874 designed events. Either raise the A1 CCF, or label the tier as a below-detection
negative control in the truth bundle so scorers exclude it from recall.

### T4. HLA class I baseline TPM is far too low

`catalog/resources/tcga_brca_basal.transcript_tpm.tsv.gz` holds per-transcript medians, which
collapse for the polymorphic class I genes:

| Gene | Median used | Mean |
|---|---|---|
| HLA-A | 66.5 | 259 |
| HLA-B | 52.2 | 437 |
| HLA-C | 2.9 | 208 |

Salmon on ds-01 gives HLA-A 27, HLA-B 18, HLA-C 0.8 TPM against B2M 6,055. Consequences in LENS:
seq2HLA calls HLA-C homozygous (`C*12:03`), arcasHLA calls `C*04:456Q`, and the consensus drops
`C*04:01`. Use gene-level values for HLA-A, -B and -C (and check the class II genes for the same
artefact).

### T5. Single-cell tumour fraction does not follow bulk purity

1,400 of 4,000 truth cells (35 %) are tumour in both datasets; bulk purity is 0.70 and 0.45. If this
is intended, state it in the design doc and data sheets; otherwise derive it from purity.

### T6. No host-virus chimeric RNA

`rna_assembly.py: viral_records` emits standalone per-CDS viral transcripts (TPM 80 expressed, 8 low).
The integrated HPV16 produces no host-virus fusion transcript, so LENS reports 0 chimeric reads. Add
chimeric transcripts across the integration junction for integrated viruses, and record them in
`viral_integrations.tsv`.

### T7. Counts are one short of `design.yaml`

The bundle holds 19 fusions and 99 SVs; `design.yaml` says 20 and 100. Find the dropped event (likely
one fusion and its SV) and either restore it or correct the design counts.

### T8. Depth choices worth revisiting

- Normal WGS at 30x lets germline leak into Strelka2 somatic calls on LOH arms: 717 of 1,674
  unexplained ds-01 Strelka2 WGS calls are truth germline alleles.
- Long-read tumour libraries are only about 30x, which limits subclonal recall.

### Open question on splice truth

For some splice events the truth target junction TPM is higher than the gene TPM. Not verified
whether this is a units issue or intended; check `splice_events.tsv` against
`expression.tumor_bulk.tsv`.

---

## LENS-side problems (not this repo; listed so they are not mistaken for data bugs)

- **L1. The MHC is effectively invisible.** The reference includes ALT contigs and bwa-mem2 / pbmm2
  are not run alt-aware, so chr6:28.5-33.5 Mb reads split across about eight copies at MAPQ about 0.
  WGS normal depth there is 3.7x of 30x. Designed MHC events called: 0 of 18 in ds-01; 7 of 62 (WES)
  and 3 of 62 (WGS) in ds-02. 315 of the 1,681 unmatched ds-01 HiFi calls are in chr6:30-35 Mb. The
  TAP1/TAP2 "no detected mutation" result rests on that depth.
- **L2. Kinnex viral counting misses HPV16.** 0 HPV16 reads reported, yet the ds-02 Kinnex bulk
  library holds 8,203 HPV16 molecules. `pbmm2 align --preset ISOSEQ` runs without `--unmapped`, so
  non-host reads are dropped; EBV survives only because chrEBV is in the host reference (732 emitted,
  576 counted). ONT bulk finds about 11,000 HPV16 reads.
- **L3. ds-02 HLA typing was not exercised.** ds-01 ran the no-alleles manifest, ds-02 the
  with-alleles one, so this run says nothing about the ds-02 HLA graft from typing. The ds-02
  `hla_stats` file also has different columns and allele format from ds-01.
- **L4. LOHHLA on WGS.** NA for ds-01; misses `B*27:05` in ds-02 (p = 0.30). WES is correct in both.
- **L5. ds-02 purity/ploidy on WGS.** Sequenza picks 0.31 / 1.9 and FACETS 0.61 / 1.9 against a truth
  of 0.45 / about 3.9 (WGD). Sequenza on WES gets 0.45 / 3.7.
- **L6. Others.** Mutect2 filters half the `T_amp` SNVs (recall 0.48-0.50; Strelka2 1.00). LongGF
  output is empty.

---

## What passed (do not regress)

| Area | ds-01 | ds-02 |
|---|---|---|
| Inputs resolved to 20261102 files | 15 of 15 | 15 of 15 |
| Short-read truncal recall, observed AF matches expected | 0.98 (WES het SNVs) | 0.93 |
| Hotspots called, WES and WGS | 12 of 12 | 12 of 12 |
| WGS truncal background SNV recall | 0.93 | 0.93 |
| Bulk purity | Sequenza 0.70, FACETS 0.69 | Sequenza WES 0.45 |
| Fusions, Arriba / STAR-Fusion | 19 / 16 of 19 | 19 / 18 of 19 |
| SVs, GRIPSS | 92 of 99 | 81 of 99 |
| Truncal SVs, Severus HiFi | 47 of 50 | 52 of 60 |
| OptiType on DNA | 6 of 6 in all four libraries | not run |
| LOHHLA on WES | all 3 lost alleles | both lost alleles |
| Cell Ranger cells of 4,000 | 3,886 | 3,909 |
| Clonotype TRBs recovered of 300 | 256 | 258 |

Single-cell clone fractions match the designed CCFs, and WES misses the `deep_intronic` tier as
designed.

## Not verified

- **Splice neoantigens.** Only 1 of 30 (ds-01) and 2 of 30 (ds-02) designed splice best-peptides reach
  the final LENS report. The designed exon-skip junction for TSPYL2 is present in the RNA; where the
  others are lost was not determined.
- **Earlier releases** were not checked for G1.
- **Not examined:** the chr1to6 subsets, ERV and CTA TPM accuracy, MEIs / xTea, ONT and Kinnex isoform
  quantification.

## Audit scripts

The scripts and intermediate tables are in a session scratch directory that is **not durable**; copy
anything needed before it is cleaned:

`/datastore/scratch/users/spvensko/claude-321499/-home-spvensko-dev-igi-syn-seq/17982f5b-50b0-4267-b828-b7ab37ce4233/scratchpad/`

`recall.py` and `pivot.py` (small-variant recall by tier and caller), `pile.sh` and `pile_lr.tsv` (G1
pileups), `lr_truncal.py`, `fp.py` and `hififp.py` (unmatched calls), `sv.py`, `fus.py`, `sc.py`,
`spl.py`, `final.py` (designed neoantigens traced to the final report).
