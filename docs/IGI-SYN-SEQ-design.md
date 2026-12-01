# IGI-SYN-SEQ synthetic multi-assay tumor datasets: design specification

Status: draft v0.2 (2026-09-24); defaults marked **[default]** were accepted by the owner on 2026-09-24 (see Decisions log). Owner: Steven Vensko. Generator repo: `~/dev/igi-syn-seq`.
Decisions marked **[default]** were delegated and can be overridden before generation starts.

## 0. Decisions log

| Date | Decision |
|---|---|
| 2026-09-24 | All **[default]** choices below accepted (tumor architectures, catalog counts, 4,000-cell composition, depths, ~700 GB per full release pair). |
| 2026-09-24 | Tumor expression baseline: TCGA-BRCA basal-like samples (PanCanAtlas `Subtype_mRNA = Basal`, 193 samples, 191 present in the UCSC Xena Toil kallisto transcript-TPM table) rather than a new salmon run. |
| 2026-09-24 | ERV tumor-specific vs tumor-associated labels use the pan-normal reference shipped with lens-v2.0.0-dev-alt (`pan_normal_and_mtec_exp.95th_perc.homo_sapiens.quant.sf` and `erv_pep_exp_norm_and_mtec.homo_sapiens.tsv`) for now. |
| 2026-09-24 | IGI-SYN-SEQ-02 phasing: WhatsHap read-backed blocks scaffolded by SHAPEIT5 statistical phasing (1000 Genomes GRCh38 panel). |
| 2026-11-19 | **Sex-chromosome dosage.** Both datasets are male and both were sequenced at full autosomal depth on chrX and chrY. Non-PAR chrX and chrY now carry one copy, chrX's PARs two and chrY's none (they are N-masked in the reference). A truncal variant there is tier `T_hem`, not `T_LOH`. |
| 2026-11-19 | **IGI-SYN-SEQ-02 gains a 4q LOH arm.** The MHC was its only LOH region on chr1-6, so the chr1-6 placement rule drove 49 of 82 designed `T_LOH` SNVs into a window an alt-unaware aligner cannot read. A named low-mappability window may now hold at most 25 % of any one clonality tier. |
| 2026-11-19 | **Cell-type expression profiles are curated marker panels**, not fitted from the IPISRC044 SCG1 data as section 9 previously claimed. See section 9. |
| 2026-11-19 | **The MHC genes take the cohort MEAN TPM**, not the per-transcript median, which collapses for polymorphic loci (HLA-C 3.0 against 222.9). |
| 2026-11-19 | **Below-detection events are labelled rather than removed.** `detection_class` in the truth bundle; IGI-SYN-SEQ-02's `A1` tier is a designed negative control at ~1.5 expected ALT reads. |
| 2026-11-23 | **A non-tumour cell takes a matched-normal expression baseline**, the 113 TCGA-BRCA solid-tissue normals of the same UCSC Xena Toil matrix as the tumour cohort. The tumour baseline above applies only to the tumour samples being generated. See build-reference section 38. |
| 2026-11-24 | **The normal cohort's tissue heterogeneity is left in.** TCGA solid-tissue normals are adjacent tissue, so the baseline carries 0.177 % skeletal/cardiac muscle (breast adjacent tissue reaches the chest wall) and 0.030 % liver in the normal fraction. Not filtered: a normal fraction cleaner than any measured tissue would teach a consumer the wrong thing about their own data. A pure cell-type reference would be a separate resource, not a filtered version of this one. |
| 2026-09-24 | Germline SVs are part of both baselines: Q100 `stvar` calls >= 50 bp for HG002 (~46,500, TRF-annotated by GIAB); for IPISRC044 a short-read caller on the normal WGS (Manta proposed, pending), since the IPISRC044 "ONT" data turned out to be single-cell cDNA, not genomic; both annotated for gene overlap and predicted consequence. |

## 1. Goals

- A fully synthetic, fully known-truth human tumor/normal dataset that exercises every LENS
  antigen source (SNV, InDel, fusion, SV, CTA/self, viral, ERV, splice) across every assay LENS
  consumes, including long-read and single-cell.
- Variants span a **spectrum of evidence** so the dataset serves both as positive control
  ("flagpost" events) and for setting detection thresholds (VAF, depth, expression,
  allelic expression, binding, sequence context, clonality).
- Every event is reflected consistently in every assay in which it is physically observable.
- Tumor architecture modeled on **triple-negative breast cancer (TNBC)**.
- A full-genome release plus a **chr1to6 subset** that mirrors the full release but runs fast.

## 2. Dataset naming and layout

Two independent datasets share one catalog design (the IGI-SYN-SEQ family) but differ in
germline baseline and tumor architecture. Each is its own RAFT dataset with its own manifest:

| Dataset | Germline baseline | Sex | Architecture |
|---|---|---|---|
| `IGI-SYN-SEQ-01` | HG002 (GIAB Q100 phased assembly calls) | male | diploid, purity 0.70, no WGD, HRD (SBS3) |
| `IGI-SYN-SEQ-02` | IPISRC044 (public for download; called + phased here) | male | WGD, purity 0.45, APOBEC-dominated |

Both baselines are male. TNBC in a male host is biologically unusual but has no simulation
cost; the benefit is that HG002 is the PacBio reference sample (public Revio HiFi WGS, Kinnex
bulk, Kinnex sc + matched 10x 5' Illumina) which is what makes accurate long-read error models
possible. If a female baseline is later wanted, HG004 (HG002's mother, GIAB trio-phased) is a
drop-in swap of the baseline VCF only. **[default: keep HG002 and IPISRC044]**

Provenance of the two baselines, per the owner, 2026-10-12: IPISRC044 is public for download,
and the derived IGI-SYN-SEQ data will not be distributed. Those are two separate permissions and
both are needed before anything leaves here: the first makes it legitimate to build from, the
second is why `publish_haplotype_windows` (decision D12) leaves IPISRC044 false while HG002,
GIAB material consented for redistribution, is true. "Not distributed" is the premise the
release rests on rather than a property of the files, so the guards keep enforcing D12 on the
delivered tree -- `make_truth_bundle.py` refuses to write a delivered file that names an
unconsented baseline, with `design.yaml` and `MANIFEST.json` exempt because recording what a
release was built from is what they are for. If distribution is ever wanted, that is a new
decision and D12 is where it belongs, not a flag on the build.

Each dataset has two releases: `full` and `chr1to6`. Manifest values, using `IGI-SYN-SEQ-01`
as the example: `Dataset` = `IGI-SYN-SEQ-01` or `IGI-SYN-SEQ-01-chr1to6`; `Patient_Name` =
`IGI-SYN-SEQ-01` (one synthetic patient per dataset).

RAFT workspace placement (relative to the RAFT workspace root, `$RAFT`), per dataset:

```
inputs/fastqs/IGI-SYN-SEQ-01/<full|chr1to6>/   Illumina FASTQs (WES T/N, bulk RNA, 10x GEX, 10x TCR)
inputs/bams/IGI-SYN-SEQ-01/<full|chr1to6>/     PacBio unaligned BAMs (+ .pbi) and derived FASTQs
inputs/metadata/IGI-SYN-SEQ-01/                manifests, truth bundle, design tables, README
```

## 3. Samples per dataset

| Sample | Assay | Platform | Depth / size [default] | Delivered as |
|---|---|---|---|---|
| tumor WES | WES, hg38_exome.bed | Illumina PE150 | 150x on-target | FASTQ R1/R2 |
| normal WES | WES | Illumina PE150 | 100x | FASTQ |
| tumor bulk RNA | RNA-Seq, polyA, **unstranded** | Illumina PE150 | 80 M pairs | FASTQ |
| tumor bulk WGS | WGS, short read | Illumina PE150 | **100x** | FASTQ R1/R2 |
| normal bulk WGS | WGS, short read | Illumina PE150 | 30x | FASTQ |
| tumor WGS | HiFi WGS | PacBio Revio | 30x | `*.hifi_reads.bam` + `.pbi` + FASTQ |
| normal WGS | HiFi WGS | PacBio Revio | 30x | same |
| tumor Kinnex bulk RNA | Kinnex full-length (MAS 8-mer array) | PacBio Revio | 15 M segmented reads | pre-skera `hifi_reads.bam` **and** post-skera `segmented.bam` |
| tumor Kinnex scRNA | Kinnex single-cell (MAS 8-mer array carrying 16 cDNAs), 10x 5' v2 cDNA | PacBio Revio | 4,000 cells, ~12 M segmented reads | pre-skera + post-skera BAMs |
| tumor 10x 5' GEX | scRNA-Seq 5' v2 | Illumina | 4,000 cells, ~40k reads/cell | FASTQ (Cell Ranger naming) |
| tumor 10x 5' TCR | scTCR-Seq V(D)J | Illumina | ~5k reads/cell | FASTQ |
| tumor ONT scRNA | single-cell cDNA, 10x 5' structure | Oxford Nanopore R10.4.1 | 4,000 cells, ~10 M reads | FASTQ |
| tumor ONT bulk RNA | cDNA, full length | Oxford Nanopore R10.4.1 | ~20 M reads | FASTQ |
| tumor ONT WGS | WGS, long read | Oxford Nanopore R10.4.1 | 30x | FASTQ |
| normal ONT WGS | WGS, long read | Oxford Nanopore R10.4.1 | 30x | FASTQ |

Fifteen sample types per dataset. Earlier notes in this file and in the channel log said ten, eleven,
thirteen and fourteen; those predate one or more of the 2026-10-01 decisions to add Illumina bulk WGS
(samples 4-5) and to mirror all four PacBio sample types in ONT (samples 12-15). Build status per sample
type is tracked in `build-reference.md` §1, which is the one place to look.

**Confirmed 2026-10-02, after a wrong turn worth recording.** The single-cell array really does carry 16
cDNAs: a real array read contains a median of 16 10x TSOs (mean 15.1, p90 16) over 2,000 reads averaging
17,092 bp, against a single-cDNA median of 952 bp. On the way to that I briefly concluded it was an 8-mer,
from weaker evidence -- nine adapters each appearing once per read, and 83 % of skera's segments carrying a
single TSO -- and edited this table to say so. Both observations were real; the inference was not. 12 % of
skera's output is whole un-segmented arrays averaging 8.6 TSOs, which is where the other eight cDNAs were
hiding. The adapter layout remains unresolved and is the one open item for this assay; see
`build-reference.md` §6.3.

**What that compromise costs, measured 2026-10-11.** Nine adapters bracket the first eight cDNAs and the
remaining eight are concatenated directly, so `isoseq refine` sees the double-stuffed eighth segment as a
concatemer and discards it: 12.6 % of segments, and roughly half of the designed molecules, never reach
the cell matrix. `bcstats` recovers 3,707 of the 4,000 cells. The cells and clonotypes that do arrive are
correct -- this is a yield loss, not a truth defect -- but a consumer scoring recall against the truth
table will measure it, so the number belongs here rather than in a log. Resolving the MAS-16 adapter
layout is what fixes it.

**Strandedness, corrected 2026-10-11.** The bulk RNA row above said "stranded" from the design intent;
salmon calls both delivered libraries unstranded, and `build-reference.md` §20.5 records the measurement.
The table now says what the data are. Nothing downstream in LENS depends on the strand for bulk RNA, so
this is a specification correction rather than a defect, but the two documents disagreed for nine days
and the one describing the data wins.

The Kinnex sc, 10x GEX and 10x TCR libraries derive from the same 4,000 cells and share
barcodes and UMIs (independent molecule sampling from a common per-cell molecule pool).
ONT scRNA samples that same pool, so a barcode means the same cell in all four single-cell libraries.
No normal RNA. LENS v2.0.0-dev-alt enters Kinnex sc at the segmented-BAM stage
(`lens.nf` line ~58), so the segmented BAM is the LENS input and the pre-skera BAM is for
validating skera itself.

**Tumour WGS depth, revised 2026-10-02.** It was 30x and is now 100x. 30x is a germline-grade depth and
could not see this dataset's own subclones: at 30x the truncal clone yields 10.5 expected alt reads in
IGI-SYN-SEQ-01 and 6.8 in IGI-SYN-SEQ-02, while clone A at CCF 0.40 yields 4.2 and clone A1 at CCF 0.10
yields 1.3 and 0.7. A dataset built to test subclonal neoantigen calling cannot ship a WGS arm that only
exercises truncal calling. At 100x the subclones give 4-14 alt reads and the truncal clone 22-35. Normal
stays at 30x. Tumour WES at 150x remains marginal for the lowest-CCF subclones -- IGI-SYN-SEQ-02 clone A1
sits at 3.4 expected alt reads -- and raising it to 250-300x is an open option, not yet taken.

Storage estimate (full, both datasets): **at least 680 GB** for the sample types costed below, dominated
by the twelve 30x WGS libraries; the long-read and single-cell RNA assays are on top of that and not yet
estimated. Derived from measured bytes per base rather than guessed: 0.761 for a HiFi BAM and 0.441 for
gzipped Illumina FASTQ, both taken from the chr21 validation runs.

| Component | Size |
|---|---|
| 4 PacBio HiFi WGS BAMs | 283 GB |
| 4 ONT WGS FASTQ | ~186 GB (at ~0.50 bytes/base, not yet measured) |
| 4 Illumina WGS FASTQ | 164 GB |
| 4 exomes, merged | 29 GB (measured) |
| 2 bulk RNA | 21 GB (measured) |
| Kinnex, 10x, ONT RNA | not yet estimated |

The previous figure of ~700 GB predates the six Illumina and ONT WGS libraries and counted only the HiFi
BAMs; it was coincidentally close for the wrong reason.

## 4. Germline baselines

- **IGI-SYN-SEQ-01 / HG002**: hg38-projected phased diploid VCF from the HPRC/GIAB HG002 assembly
  (SNV + indel + SV), plus HG002 HLA alleles from clinical typing, trio-phased and concordant with
  the diploid assembly (Chin et al. 2020, Nat Commun 11:4794, Supplementary Table 4):
  maternal A*01:01:01G, B*35:08:01G, C*04:01:01G, DRB1*10:01:01G, DQA1*01:01:01G, DQB1*05:01:01G;
  paternal A*26:01:01G, B*38:01:01G, C*12:03:01G, DRB1*04:02:01, DQA1*03:01:01G, DQB1*03:02:01G.
  Manifest `Alleles` (class I, two-field): HLA-A*01:01,HLA-A*26:01,HLA-B*35:08,HLA-B*38:01,HLA-C*04:01,HLA-C*12:03.
  The HLA LOH event in section 5.1 removes the paternal haplotype (A*26:01/B*38:01/C*12:03).
- **IGI-SYN-SEQ-02 / IPISRC044**: LENS's germline VCFs are exome-restricted, so a genome-wide set is
  built here: DeepVariant (WGS model) on the blood-normal Illumina WGS, then SHAPEIT5 statistical phasing
  (1000G GRCh38 panel) scaffolded by WhatsHap read-backed blocks. IPISRC044 has **no long-read DNA**: the
  "ONT" files are ONT sequencing of the T1 10x 5' single-cell cDNA library (polyA, 10x adapters, median
  read 291 bp), so read-backed phasing comes from short reads only and SHAPEIT5 carries the genome-wide
  phase. Germline SVs must come from a short-read caller on the normal WGS (Manta proposed), annotated
  for gene overlap. Procedure: `baseline-references.md`. HLA alleles A*01:01 homozygous, B*08:01 /
  B*27:05, C*01:02 / C*07:01: stated by the manifest without provenance, and independently confirmed by
  typing the patient's own recovered MHC reads (OptiType 1.3.5, all six calls identical). The MHC was
  initially empty because alt-aware alignment had diverted the reads onto the reference's 525 HLA
  contigs; realigning them to a primary-only reference restored 7,532 records in chr6:28-34 Mb against
  1,822 before, of which 46% are heterozygous.
- A pathogenic **BRCA1** germline frameshift is added to both baselines (TNBC/HRD
  realism; wild-type allele lost somatically, section 5).
- Germline variants are also deliberately placed in a subset of CTA and ERV ORFs
  (section 6) to exercise germline-aware peptide generation.

### 4.1 Designed germline alleles

Each dataset carries a pathogenic germline allele on top of its baseline genotype. It is not a
neoantigen source, but it has to be in the sequence: it is present in both the tumour and the normal
library, it is why the somatic loss of heterozygosity at that locus matters, and a caller that reports
it as somatic is making a mistake the benchmark should be able to see.

Both datasets carry BRCA1 c.68_69delAG (the 185delAG founder allele), p.Glu23ValfsTer17, phased onto the
haplotype that survives the truncal 17q loss so the tumour retains only the pathogenic copy. The allele
is specified by coding position and resolved against the annotation at build time, then checked against
the expected codon, wild-type residue and consequence before it is written; a hardcoded genomic
coordinate would be silently wrong on a different annotation release. The resulting VCF is the dataset's
own `germline.vcf.gz`, and the baseline it was built from is recorded alongside it.

## 5. Tumor architecture (TNBC)

Shared driver logic, dataset-specific parameters.

### 5.1 IGI-SYN-SEQ-01 / HG002 (purity 0.70, ploidy ~2.3, no WGD)

Clone tree: `T` (truncal, CCF 1.0) -> `A` (CCF 0.40) -> `A1` (CCF 0.12, nested in A);
`B` (CCF 0.25, sibling of A). Sum of sibling CCFs 0.65 <= 1.

| Clone | Drivers / arm events |
|---|---|
| T | TP53 R248Q + 17p LOH; RB1 frameshift + 13q LOH; PTEN homozygous focal deletion (SV, 10q23); BRCA1 wild-type allele lost (17q LOH); MYC 8q24 focal amp CN 12; 1q gain CN 3; 5q loss; 8p loss; 16q loss; HLA LOH on 6p (loses one haplotype: A*26:01/B*38:01/C*12:03); chromothripsis on 5p (~60 breakpoints); HRD tandem-duplication phenotype (~100 TDs, 1-10 kb, genome-wide) |
| A | PIK3CA H1047R; EGFR focal amp CN 8 |
| A1 | NF1 frameshift |
| B | KMT2C nonsense; one private in-frame fusion |

Signatures: SBS3 0.60, SBS1 0.15, SBS5 0.15, SBS13 0.10; indels ID6-dominated
(deletions with microhomology). Background genome-wide burden ~1 mut/Mb
(~3,000 SNV, ~300 indel), almost all non-coding.

Expected VAF tiers at purity 0.70: truncal LOH region ~0.54, truncal amplified (MYC
region) up to ~0.8, truncal het ~0.35, clone A ~0.14, clone B ~0.09, clone A1 ~0.04.

### 5.2 IGI-SYN-SEQ-02 / IPISRC044 (purity 0.45, WGD, ploidy ~3.6)

Same clone topology with four clones (T, A, A1, B) at CCF 1.0 / 0.35 / 0.10 / 0.30.
Drivers: TP53 frameshift + LOH (pre-WGD, so 0 wild-type copies out of 4 total at the
locus after WGD), RB1 whole-gene deletion, PTEN nonsense + LOH, BRCA1 germline + LOH,
MYC amp CN 20, EGFR amp in A, PIK3CA E545K in T, 4q LOH (added 2026-11-19: the MHC was otherwise this
dataset's only LOH region on chr1-6, which confounded the whole `T_LOH` tier with MHC mappability),
chromothripsis on chr3p, HLA LOH losing the B*27:05 / C*01:02 haplotype (hap1), matching
`design.yaml`; the retained haplotype carries B*08:01 / C*07:01. Signatures: SBS2+13 0.50, SBS3 0.20, SBS1+5 0.30; ~4 mut/Mb
background (~12,000 SNV, ~1,200 indel). Post-WGD private mutations have 1 of ~4 copies,
which pushes many events into the low-VAF regime (truncal het post-WGD ~0.12).

Tumor-in-normal contamination: 0 % **[default off; parameter available]**.

## 6. Designed variant catalog

### 6.1 Evidence-spectrum axes

Every designed event carries a tier label on each axis in the truth bundle.

| Axis | Tiers |
|---|---|
| clonality | T-LOH, T-amp, T-het, A, B, A1 (grid axis); `T_hem` is carried as a label but is **not** an axis |
| expression (gene TPM) | 0, ~1, ~10, ~100, ~1000 |
| allelic expression of mutant allele | balanced 0.5, silenced 0.1, dominant 0.9 (subset only) |
| MHC-I binding (patient HLA, netMHCpan %rank) | strong <=0.5, weak 0.5-2, non >2 |
| sequence context | clean-unique; homopolymer >=6; low-mappability/segdup; within 30 bp of germline het; somatic pair within one codon or <=150 bp; exon edge (<=10 bp from capture boundary); deep intronic/UTR (WGS-only) |
| capture | WES on-target vs off-target |
| detection | `detectable` / `marginal` / `below_detection`, from expected ALT reads at the deepest DNA library's depth |

**`T_hem` and why it is not an evidence axis.** Both baselines are male, so non-PAR chrX and chrY are
hemizygous in the germline. One haplotype having no copies there is not loss of heterozygosity, and the
expected VAF is different: a truncal variant on the single X sits at the purity itself (0.70 in -01)
against 0.54 for a real truncal LOH site, so pooling the two would mix two populations. It is a label on
the affected rows and in the acceptance reports; making it a seventh clonality axis would create fifteen
grid cells per dataset that only the sex chromosomes could fill.

**`detection_class`.** Expected ALT reads at the reference depth declared in `design.yaml`
(`detection:`, currently the 100x tumour WGS): at or below 3 is `below_detection`, up to 8 is
`marginal`. IGI-SYN-SEQ-02's `A1` tier -- CCF 0.10 behind purity 0.45 on a four-copy background, an
expected VAF of about 0.015 -- is `below_detection`, and that is 190 of its 874 designed events. They
are kept deliberately: a benchmark needs a below-detection negative control, and a scorer should put
them outside its recall denominator rather than count a correct caller as having missed them.

**Flagpost** = truncal, LOH/amplified (VAF >= 0.5), TPM >= 100, balanced, strong binder,
clean context, exon center. ~40 flagposts across all classes.

### 6.2 Counts per dataset

| Class | Designed count | Composition |
|---|---|---|
| SNV, missense core grid | 300 | 6 clonality x 5 expression x 3 binding cells, ~3-4 replicates each, clean context |
| SNV, missense context strata | 150 | 6 context strata x 25 |
| SNV, nonsense | 60 | incl. NMD-escape (last exon) vs NMD-sensitive |
| SNV, synonymous | 40 | negatives; a few create cryptic splice sites (count under splice) |
| SNV, start-loss / stop-loss | 20 | |
| SNV, hotspot flagposts | 12 | TP53 R248Q/R273H, PIK3CA H1047R/E545K, KRAS G12D, BRAF V600E, IDH1 R132H, etc. |
| InDel, frameshift del / ins | 80 / 60 | lengths 1-10, long tail 11-50; neo-ORF lengths span 1-60 aa |
| InDel, in-frame del / ins | 40 / 30 | |
| InDel, homopolymer context | 40 | PacBio-hard indels |
| Gene fusions | 20 | 4 flagposts; in-frame, out-of-frame, and read-through with no DNA breakpoint (tumor-associated); mechanism follows from the partners' positions and orientations. Exome visibility is not a quota: a breakpoint is visible when it falls in the padded, merged capture intervals used for generation, and each run's junctions table is authoritative. Until 2026-11-19 the plan held exactly 20 partner pairs and a pair with no usable exon junction was simply lost, so both catalogs shipped 19; the plan now carries spares and the designer warns if it still falls short |
| SVs (non-fusion designed) | 100 (exome-visible 22 in -01 and 26 in -02, by the same interval rule as fusions; until 2026-11-19 rounding each SV type independently made the plan 99 entries long before any event was attempted, so both catalogs shipped 99) | DEL 25 (50 bp-5 Mb log-spaced), DUP 20, INV 15, TRA 15, INS 15 (10 L1/Alu/SVA MEIs, 5 novel sequence), complex 10; 50 land in coding sequence: exon-deleting in-frame 15, out-of-frame 15, whole-gene loss 10, intragenic exon dup 10 |
| SVs, structured background | ~160 | chromothripsis cluster (~60) + HRD tandem dups (~100) |
| Viruses | 3 | HPV16 integrated at 8q24 inside the MYC amplicon, E6/E7 expressed, host-virus fusion transcript (emitted since 2026-11-19 -- before that the integration produced standalone per-CDS viral transcripts and no chimera at all, so a chimeric-read caller saw nothing; it is 200 bp of host joined to the viral early region, named in `viral_integrations.tsv`), junction visible in WGS/RNA but not WES, the site being outside the bait set (D8); EBV episomal ~5 copies/cell, low expression, plus trace 0.05 copies/cell in the blood normal (realistic negative); HPV18 episomal in clone B only, unexpressed |
| CTAs | 15 | 5 expression tiers x 3; 3-4 restricted to a subclone (single-cell heterogeneity). **The variant-carrying CTAs in this row have never been built.** The row has long read "4 carry germline coding variants, 3 carry somatic missense"; `design_ctas` places no variant of either kind, `causal_variant` is populated only for splice rows, and as of the 20261130 catalog not one SNV or indel in either dataset lands in any of the 30 CTA genes -- in any sequence context. The variant designer draws from every representative transcript on the primary chromosomes, so ~15 CTA genes out of ~20,000 means random placement yields an expected overlap near 0.2 genes: the intersection is empty by sampling, not by exclusion, and it will not fill in on its own. Until a CTA is deliberately given a variant, no test in the catalog measures variant calling inside a cancer-testis antigen -- which is the hard case, because the CTA families (GAGE, SSX, CT47, GOLGA6, MAGEA) are exactly the paralogous, repeat-rich loci where callers fail. See §14 |
| ERVs | 30 | split by the measured pan-normal reference rather than a fixed quota: tumor-specific at or below 0.05 TPM in normals, tumor-associated 0.05-5 TPM, the rest unexpressed negatives. Tier sizes are whatever the reference yields for the loci sampled, so these are targets not guarantees and each run records its achieved counts. Observed: 10/4/16 in -01, 10/5/15 in -02. A locus with no measurement is skipped rather than assigned |
| Splice variants | 30 | tumor-specific 15 = somatic splice-site/cryptic variants causing exon skip 5, intron retention 3, cryptic 5' 3, cryptic 3' 2, novel exon 2; tumor-associated 15 = annotated isoform switch 10 + novel junction with no DNA cause 5 |
| Negative controls | ~110 | 30 low-depth germline hets that mimic somatic; 30 A>I RNA-editing sites (RNA-only); 20 processed-pseudogene parent mismatches; 10 germline variants in CTA/ERV (**not built** -- same gap as the CTA row above); 20 somatic SNVs in unexpressed genes |
| MNV, same codon | 25 | added 2026-11-26; two bases of one codon as a single record, every one mistranslating if split into SNVs (§6.5) |
| Germline het in epitope | 30 | added 2026-11-26; 15 cis + 15 trans, each naming the phantom peptide the opposite pipeline emits (§6.5) |
| HLA-loss escape | 20 | added 2026-11-26; strong binder only on a lost allele, `presentation_class: lost_to_hla_loh` (§6.5) |
| Predictor-discordant | 25 | added 2026-11-26; netMHCpan and MHCflurry on opposite sides of 500 nM. Skipped where no second predictor is configured (§6.5) |

Totals per dataset: ~620 designed coding SNVs, ~250 designed indels, 25 MNVs, 20 fusions,
~260 SVs, 3 viruses, 15 CTAs, 30 ERVs, 30 splice events, plus signature-driven background.
Coding burden is ~10x a real TNBC by design.

### 6.3 Placement rules

- >= 50 % of every class and every tier cell placed on chr1to6 so the subset preserves the
  spectrum. HLA (6p) and IGK (2p) are inside the subset; TRA/TRB/TRG (chr14/7) are not.
- Fusion partners chosen from LENS's fusion reference where possible plus novel pairs.
- CTA and ERV loci drawn from `references/homo_sapiens/cta_self` and the HERV annotation in
  `gencode.v37.annotation.with.hervs.gtf`.
- Peptide binding evaluated against each patient's HLA with netMHCpan at design time. MHCflurry runs
  as a second opinion on each event's best peptide and allele; the truth bundle records both, and
  `predictor_concordance` says whether they agree across the 500 nM binder boundary. The binding
  TIERS remain netMHCpan's alone (§6.5).

### 6.4 HLA loss and the two binding tiers (owner decision D4)

LENS ranks candidates against all of a patient's alleles, but a tumour that has lost an HLA haplotype
cannot present through the alleles on it. Both numbers are real, so the truth bundle carries both.

Per event: `binding_tier` / `best_rank_el` / `best_allele` / `best_peptide` over all six alleles;
`binding_tier_retained` / `best_rank_el_retained` / `best_allele_retained` / `best_peptide_retained`
over the alleles the tumour retains; and `best_allele_is_lost`, true when the best all-allele result
belongs to a lost allele. `<dataset>.hla_loh.tsv` lists every allele in every clone with its haplotype
assignment, copy number, lost flag and the CNA label responsible.

The evidence grid is filled on the **all-allele** tier, because that matches how LENS ranks today. The
retained tier is an additional column. Scoring a caller follows the same split: ranking against the
all-allele tier, and the warning a caller should emit about unusable alleles against the lost-allele flag.

Both datasets lose haplotype 1 over `chr6:28,500,000-33,500,000`:

| Dataset | Lost | Retained |
|---|---|---|
| IGI-SYN-SEQ-01 | A\*26:01, B\*38:01, C\*12:03 | A\*01:01, B\*35:08, C\*04:01 |
| IGI-SYN-SEQ-02 | B\*27:05, C\*01:02 | A\*01:01, B\*08:01, C\*07:01 |

Dataset 01 loses a full haplotype and therefore one allele of each class I gene. Dataset 02 keeps
A\*01:01 because it is homozygous, so only B and C are affected.

Which allele sits on which haplotype is not something a SNV-level phased VCF settles, so the arrangement
is declared in `design.yaml` with its basis recorded. For IGI-SYN-SEQ-02 it follows linkage
disequilibrium: A\*01:01-B\*08:01-C\*07:01 is the 8.1 ancestral haplotype and B\*27:05 travels with
C\*01:02. OptiType on the recovered normal returned exactly the six manifest alleles, which confirms the
genotype but not the phase. For IGI-SYN-SEQ-01 the B-C linkages are likewise established but which
haplotype is maternal is still unverified.

Because the lost alleles account for a large share of best hits -- about 50 % of events in dataset 01 and
36 % in dataset 02 -- the two tiers differ for a substantial fraction of the catalog, which is the point
of carrying both.

### 6.5 Four cases the catalog could not test (added 2026-11-26)

Each of these existed in the datasets only by accident of the draw, or not at all. The common thread
is that a benchmark which does not *declare* a case cannot measure it: the failure gets discovered by
whoever runs the pipeline, after the fact, with nothing to check the discovery against.

**A true multi-nucleotide variant** — `counts.mnv_same_codon`, class `mnv`, ids `MNV-`.

Two bases of one codon changed together and emitted as a single record. The failure under test is a
caller that splits a dinucleotide variant into two SNVs: applied one at a time each half yields a
*different* residue from the one the pair really produces, so the annotator downstream reports two
missense changes the protein never contains and any neoantigen built on them is fictional. The
catalog could not test it — the closest designed SNV pair in either dataset is 3 bp apart, far enough
that no caller would merge them.

Every one is required to mistranslate (the real residue differs from **both** single-base residues),
and each half is required to read as ordinary missense on its own — neither synonymous, neither a
stop. A split caller therefore produces two plausible wrong answers rather than one obviously broken
one, which is the version that survives review. Only pairs adjacent in the *genome* are taken, so a
codon broken across an intron is skipped rather than written as a record spanning a splice site.
`mnv_components` gives the two single-base changes and `mnv_split_aa_changes` what each would say
alone.

Fixing this exposed a representation bug: `mutate_protein` reached `d % 3 == 0` with `d == 0` and
called every same-length multi-base substitution an `inframe_deletion` of zero bases. Nothing had
ever sampled one, so it had never surfaced.

**A germline het inside the designed epitope** — `counts.germline_in_epitope`, both arms.

A phased germline het inside the 9-mer but in a *different codon* from the somatic change. Which
peptide is real depends on phase, and the two naive pipelines fail on opposite arms:

| Arm | True peptide carries | Fails a pipeline that |
|---|---|---|
| `cis` | both the germline and somatic change | predicts from the reference proteome |
| `trans` | the somatic change only | personalises the proteome but ignores phase |

Both arms are designed so the comparison is a measurement rather than an anecdote; the ALPL and ITM2C
cases in earlier releases were accidents nobody declared. Each row carries the peptide on all three
backgrounds — `epitope_true_peptide`, `epitope_refbg_peptide`, `epitope_phaseblind_peptide` — plus
`epitope_phantom_peptide`, the peptide the pipeline that gets *this* arm wrong emits. It exists on
neither haplotype, so it is a designed false positive and is named outright rather than left to be
rediscovered.

Two conditions keep the set from being vacuous, both found by measuring real candidates rather than
by reasoning: the germline het must be **missense** (a synonymous het leaves all three backgrounds
identical — 3 of the first 6 eligible candidates were synonymous), and the phantom must actually
differ from the true peptide (a het inside the 8-residue window need not fall inside the *best*
peptide). Every het in the window contributes to the backgrounds, not just the one the row is named
for, so `epitope_germline_n_in_window` says when more than one does.

**An epitope lost to HLA LOH** — `counts.hla_loss_escape`, and `presentation_class` on every row.

`detection_class` says whether a variant can be *seen* in the reads. `presentation_class` says
whether, having been seen, it can be *presented*, and the two failures are not the same failure:

- `presented` — a binder survives on a retained allele
- `lost_to_hla_loh` — a binder exists over all six alleles but none over the retained ones
- `not_presented` — no binder either way; nothing was lost because nothing was there

An event whose only strong binder sits on an allele the designed LOH removes is **absent by
construction**, exactly as a `below_detection` event is, and a presentation-recall denominator
containing it is measuring the copy-number design rather than the pipeline. The grid is filled on the
all-allele tier (§6.4), so before this these existed only by chance.

**Predictor disagreement** — `counts.predictor_discordant`, `design.binding.binder_aff_nM`.

netMHCpan and MHCflurry on opposite sides of the 500 nM binder boundary for the same peptide and
allele. Affinity is compared, not %rank: netMHCpan runs with `-BA`, so both emit nM and the
comparison is like for like. The tiers stay netMHCpan's; this is recorded alongside them as
`predictor_concordance`, so a pipeline running the other predictor is scored against truth that says
where the two disagree instead of truth that never mentions it.

Optional by construction: without `mhcflurry_cmd` in `paths.yaml` the set is skipped, the field is
empty, and the rest of the catalog is byte-identical.

### 6.6 The indel ladder, and why indels needed one (added 2026-11-26)

Indels were sampled with a length drawn from a fixed list and a VAF that fell out of whichever clone
the event landed in. Measured on release 20261102, that produced two problems that look like results
and are not:

- **Nine deletions of 21 bp or more existed across both datasets, and all nine were missed.** That
  is not a measurement of long-deletion sensitivity. A caller could have been perfect or useless on
  the class and the number would not have moved.
- **VAF ran off into a tail of the undetectable**, so sensitivity could not be read as a curve: the
  low end was dominated by events no depth could have shown.

`indel_ladder` in `design.yaml` makes both axes declared rather than emergent.

**Size.** Every reachable cell of (size bin × insertion/deletion × frame class) is filled to
`per_cell`, over bins 1, 2, 3, 4–10, 11–20, 21–50 and >50 bp. Three cells **cannot exist** — an
in-frame indel is a multiple of three, so there is no in-frame indel of 1 or 2 bp, and no frameshift
of exactly 3 — and the summary names them under `structurally_empty` so a reader does not mistake an
impossibility for a shortfall. `indel_length` is signed: negative deleted, positive inserted.

**VAF.** Each event is given a target from `vaf_steps` and placed on the (clone, haplotype, timing)
combination nearest it at that locus; `vaf_target` and the achieved `expected_vaf_tumor` are both
recorded, so the ladder states its own accuracy. Two findings from building it:

- A rung the dataset cannot reach is **refused, not approximated**. Filling it with the nearest
  achievable value would label those events as a rung they do not belong to. The tolerance is 30 %
  of target with a 0.01 floor, chosen so the rungs are provably disjoint — at 35 % the 5 % and 10 %
  windows overlapped at 0.066 and an event's rung depended on which was tried first.
- The low rungs need an **amplified** locus. A subclone at these purities bottoms out near 4 % on a
  diploid locus (IGI-SYN-SEQ-01: A1 at CCF 0.12 behind purity 0.70 gives 0.042); only a larger
  copy-number denominator goes below that. Rungs are therefore assigned least-filled-first rather
  than by rotation, so every amplified candidate is spent where rungs are scarce.

**Position, compounds and negatives.** `transcript_position_class` labels where in the transcript the
indel falls and how its consequence resolves — `spans_splice_site`, `first_codon`, `exon_boundary`,
`nmd_escape`, `nmd_target`, `tail_into_3utr`, `tail_crosses_exon_junction`, `inframe_creates_stop`,
`inframe_removes_stop` — several of which can apply at once. `indel_compound` adds delins, an indel
with an adjacent SNV in cis, and two frameshifts that restore frame in cis with the identical pair in
trans, where the frame is never restored: the records are the same in both arms and only the
haplotype differs, so a caller that ignores phase reports the same thing for two different proteins.
`indel_negatives` adds in-frame deletions whose every junction 9-mer already occurs elsewhere in the
proteome — `novel_9mers: 0` — which look like neoantigen sources to a pipeline that does not check.

**`designed_test`** names what each event is for, so a fate table scores itself instead of requiring
the reader to reconstruct the intent from the other columns.

### 6.7 Expected peptides, and the catalog's identity

**`expected_peptide`** is the peptide an event's own haplotype really produces, with in-phase
germline applied, alongside `expected_protein_tail` (the novel residues) and
`expected_peptide_rank_el`. The published `best_peptide` is computed on the **reference** protein;
for a substitution that is usually the same thing, but a frameshift's neo-ORF runs from the break to
the new stop through whatever germline variation the haplotype carries, and nothing recorded the
difference. Germline **indels** inside the CDS are excluded from the background, because they would
move the coordinate map every position in the designer is expressed against; that limit is recorded
rather than worked around. Subject to D12: the sequence is withheld where a baseline's reconstructed
haplotype may not be redistributed, while the rank, which discloses nothing on its own, is published.

**`catalog_id`** identifies the recipe — design document, baselines, annotation and designer source —
and is written to `<dataset>.catalog_id.txt` and into the summary. `catalog_digest` covers the output
tables. The problem it exists for: the catalog regenerated on 2026-11-23 under the audit fixes does
not describe the reads delivered as release 20261102, because every event id moved when the RNG
stream was consumed differently, and **nothing in either artefact said so**. A truth table and a BAM
look equally valid side by side, and scoring the wrong pair returns a number rather than an error —
the worst failure mode available to a benchmark, because it is silent and it is plausible.

### 6.8 Isoform-inclusive expression (added 2026-11-26)

`gene_tpm` is the sum over **every** annotated isoform of the gene. That is not what the RNA reads
carry. `rna_assembly` hands every transcript of the gene to `RnaBuilder.add_transcripts`, each at its
**own** cohort TPM, and `transcriptome.exon_sequence` applies the edit set per exon span with
`strict=False` — so an isoform whose exons do not contain the variant's position produces no read for
it, silently. There is no isoform assignment step anywhere in the simulator: the per-isoform split is
the TCGA-BRCA basal cohort's empirical split, inherited per ENST, not modelled.

Four new columns say what the reads can actually deliver, from `Expression.isoform_inclusive`:

| column | meaning |
|---|---|
| `isoform_exonic_tpm` | TPM summed over isoforms whose **exons** contain the variant |
| `isoform_coding_tpm` | the same, restricted to isoforms where it is also inside the **CDS** |
| `isoform_tpm_fraction` | `isoform_exonic_tpm / gene_tpm` |
| `n_isoforms_carrying` / `n_isoforms` | how many of the gene's isoforms contain it |

They reach `somatic.vcf.gz` as `ISOTPM`, `ISOCODTPM`, `ISOFRAC`, `NISOCARRY`, `NISO`.

**The size of the problem, measured.** Over 400 sampled coding bases of GENCODE v37 against the
cohort baseline, `isoform_tpm_fraction` has median 0.93 — but p10 0.53, and 8.5 % of sites fall below
0.50. The worst sampled case is CTNND1, which declares **87.3 TPM at a position only 6.1 TPM of
isoform can carry** (12 of 41 isoforms), and MCF2L at 17.5 TPM with 0.4 TPM reaching the variant
(1 of 32). Such a variant is designed as firmly expressed, delivered in almost no reads, and a
scorecard cannot tell that from an RNA caller missing it. `ARIH1` shows why exonic and coding are
separate: 6.7 TPM of isoform transcribes the base, 1.5 TPM translates it.

The fraction exceeds 1.0 at 10.5 % of sites, because an isoform absent from the TPM table inherits
the gene's mean (`Expression.transcript`) and so adds expression the gene sum never counted.
`isoform_inclusive` calls `transcript()` per isoform — the same call the read builder makes — rather
than re-deriving the fallback, so the column agrees with the reads by construction instead of by
coincidence. Across the whole transcriptome the fallback is close to neutral (1,023,268 against the
table's 1,000,000, a 1.02× inflation); it is a **per-gene** redistribution, concentrated in genes
with many unquantified isoforms, not a transcriptome-wide bias.

**The per-variant tier.** `expression_tier` is a property of the **gene** a variant was assigned to
at design time. `expression_tier_isoform` (`EXPTIER_ISO` in the VCF) is a property of the **variant**,
derived from `isoform_coding_tpm` — the isoforms it is actually coding in. Both are published because
they answer different questions, but a scorer asking whether a variant's peptide could be expressed
wants the second. Measured on the shipped catalogs, **14.6 % (ds-01) and 14.2 % (ds-02) of coding
variants drop at least one tier**, and **15 per dataset carry a designed binder that falls to T0** —
SEM1 worst, a frameshift in a gene at 340.0 TPM with 0.02 TPM of coding isoform behind it (2 of 24
isoforms), and SORBS2 at 42.8 → 0.10 (3 of 65). The tier uses the coding figure rather than the
exonic one because a variant in the UTR of one isoform and the CDS of another makes a peptide only
from the second, while the first still contributes RNA reads; use `isoform_exonic_tpm` for a
detectability question and this for a presentation question.

**The stop codon is coding here**, though GENCODE's CDS excludes it. Without that, every stop-loss
variant scored `isoform_coding_tpm` 0.0 — the variant sits ON the stop codon, so no isoform looked
like it coded there, and before the fix all ten of the worst tier drops in both datasets were
stop-loss (VTCN1: 0.00 against a gene TPM of 106.6, carrying a designed strong binder). `CodingModel`
already appends those three bases; `isoform_inclusive` has to use the same convention or the two
disagree about what coding means.

Two read-builder filters are deliberately **not** modelled here, because both are properties of a
library rather than of the design: `RnaBuilder`'s `min_tpm` floor, which a designed event on the gene
lifts anyway, and the `len(seq) < 150` drop for short isoforms.

## 7. Cross-assay reflection matrix

| Event class | WES T | WES N | bulk RNA | HiFi WGS T | HiFi WGS N | Kinnex bulk | Kinnex sc | 10x GEX | 10x TCR |
|---|---|---|---|---|---|---|---|---|---|
| somatic SNV/indel (exonic) | yes | no | yes if expressed, ASE-weighted | yes, phased | no | yes if expressed | per cell, clone-restricted | per cell (5' bias) | no |
| somatic SNV/indel (deep intronic) | off-target only | no | intron retention only | yes | no | no | no | no | no |
| germline variants | yes | yes | yes | yes | yes | yes | yes | yes | no |
| CNA / LOH / HLA LOH | depth + BAF | baseline | ASE, dosage | depth + BAF, phased | baseline | dosage | dosage per cell (scevan) | dosage per cell | no |
| fusion (with DNA breakpoint) | if breakpoint captured | no | chimeric reads | split/spanning reads | no | full-length chimeric | per cell | 5'-end chimeric | no |
| read-through fusion | no | no | yes | no | no | yes | yes | yes | no |
| SV | if breakpoint captured | no | if transcribed | yes | no | if transcribed | if transcribed | rarely | no |
| virus integrated | no (see below) | no | host-virus + viral transcripts | junction + viral reads | no | yes | yes | yes | no |
| virus episomal | off-target | trace EBV | yes | yes | trace EBV | yes | yes | yes | no |
| CTA / ERV expression | germline vars only | germline vars only | yes | germline vars only | germline vars only | yes | per cell | per cell | no |
| splice (somatic-caused) | causal variant | no | junction | causal variant | no | full-length isoform | per cell | 5' only | no |
| splice (associated) | no | no | junction | no | no | full-length isoform | per cell | 5' only | no |
| TCR clonotypes | no | no | TRA/TRB reads at bulk level | germline loci | germline loci | some TCR transcripts | some TCR transcripts | 5' TCR reads | yes |

**Cancer-testis antigens are expressed regardless of their cohort baseline (owner decision D6).** A CTA
is silent in somatic tissue and de-repressed in tumour, and discovering that de-repression is the point of
including the class. Its tumour expression therefore comes from the designed `target_expression_tier`
(T1 1.5, T10 15, T100 120, T1000 600 TPM), never from the expression baseline, which reads essentially
zero for a testis-restricted gene in a breast cohort. A zero baseline suppresses only the gene's ordinary
reference transcript; it never suppresses the CTA record. Twelve of the fifteen CTAs per dataset are
expressed at their designed tier.

The remaining three per dataset sit in the T0 tier and are deliberately **not** expressed. They are
negative controls: a discovery tool that calls them is wrong, and they are there to catch that. They are
not a gap in coverage.

CTAs are expressed from both haplotypes, because de-repression is epigenetic and acts on both alleles.
Emitting from one would make every germline heterozygous site inside a CTA read as homozygous, and these
are variant-dense genes.

**Integrated virus and the exome (owner decision D8).** The HPV16 integration at chr8:127,400,000 sits
outside the bait set and its flanking bands, so it produces no exome reads at all and the row above reads
no rather than off-target. The site was chosen to sit inside the MYC amplicon, which is where such an
integration biologically belongs, and the owner declined to move it to make it capturable. Viral
integration is therefore detectable from WGS, RNA and the single-cell assays, and not from WES. Where a
designed convenience and realism conflict, this dataset prefers realism and says so.

## 8. Single-cell design (4,000 cells)

**The single-cell tumour fraction is deliberately not the bulk purity.** Both datasets are 35 % tumour
cells against bulk purities of 0.70 and 0.45, and that is the design rather than an oversight.
Dissociation does not sample a tumour the way a bulk extraction does: epithelial tumour cells are
systematically under-recovered against lymphocytes in a real 10x run, so a 0.70-pure bulk and a 35 %
tumour suspension describe the same tumour. The number is declared per dataset in `design.yaml`
(`single_cell.tumor_fraction`) rather than left as a constant in the code, and both it and the purity
are in the truth bundle. A consumer that expects the two to agree is reading one of them wrong.

Composition **[default]**: tumor 35 % (split by clone: T-only 35 %, A 40 %, A1 12 % of A,
B 25 % of tumor cells, so per-cell genotypes reproduce the CCFs), CD8 T 18 % (exhausted,
effector, memory), CD4 T 9 %, Treg 3 %, B 5 %, plasma 3 %, macrophage/monocyte 12 %,
DC 2 %, CAF 8 %, endothelial 4 %, NK 1 %. Doublets 6 %, ambient RNA 3 %.
10x 5' v2 chemistry (16 bp barcode from `737K-august-2016.txt`, 10 bp UMI, TSO),
matching `references/single_cell/10x_5prime_v2_pacbio_kinnex`.

TCR: ~1,200 T cells with productive paired alpha/beta (10 % alpha-dual), ~300 clonotypes,
power-law expansion (top 10 clonotypes hold ~30 % of T cells); 5 flagpost clonotypes
mapped in the truth bundle to specific flagpost neoantigens.

Junctions are recombined from the real germline rather than invented. A CDR3 runs from the conserved
cysteine at IMGT 104, contributed by the V gene, to the phenylalanine of the J gene's `FGXG` motif at
IMGT 118; `catalog/resources/vdj_germline.json` holds exactly those nucleotides, plus the framework either
side, for the 58 functional V and 63 functional J genes GENCODE v37 carries over GRCh38. `vdj.recombine`
trims each end by whole codons, inserts a GC-rich N region free of stops and cysteines, and keeps the
result in frame. Measured over 3,000 draws: beta CDR3 length mean 13.9 (real ~14), alpha 13.5 (real
~13.5), 100 % anchored C..F, 0 % internal cysteine, 0 stops.

This replaced random peptides -- the literal string `CAS` or `CAV`, uniform draws over all twenty amino
acids, then `F`. That produced junctions like `CASCAWCQESIIYPATQVF`, which no selected repertoire
contains, and worse, left the junction unrelated to the V and J genes the truth table named, so a caller
that correctly recovered the V gene from the framework would have been scored wrong. The N-region
nucleotides are still drawn rather than taken from a real repertoire, so junction length and composition
are realistic but the clonotypes are not any individual's.

Tumor cells' expression reflects CNA dosage (for scevan) and clone-restricted CTAs.

### 7.1 Illumina short-read WGS (owner decision, 2026-10-01)

Samples 4 and 5 of fifteen. The design previously had WGS only as PacBio HiFi, so the only short-read DNA was
the exome pair. Most somatic callers and copy-number tools are tuned on short-read WGS and an exome cannot
substitute for one off-target, so both tumour and normal are added at 30x.

It is the exome path without the capture step. `WesBuilder` already rebuilds each interval on every clone
and haplotype that retains it, applies germline and somatic edits in reference coordinates, weights depth
by absolute copy number, substitutes a junction contig where a rearrangement sits, and names reads uniquely
across chromosomes; none of that is capture-specific. Three differences:

- Intervals are 5 Mb windows tiling the chromosome rather than bait regions, so there is no on-target or
  off-target distinction and no flanking bands. Windows keep a chromosome from being held in memory twice.
- **The GC model is flat.** The measured curve is *capture efficiency*, fitted from how much sequence the
  baits pulled down at each GC, and applying it without baits would impose a bias with no cause. Real WGS
  carries a milder PCR-driven GC bias which this does not model: a known limitation, recorded rather than
  approximated with the wrong curve.
- Depth is uniform, so copy number is the only thing modulating it.

Read names occupy a different slice of the flowcell coordinate space from the exome's, so an exome and a
WGS library from the same dataset can be held together without colliding.

Acceptance needs its own arm for this assay: the existing depth and allele-fraction checks measure over
capture intervals, and for WGS they have to work on genome windows instead.

### 8.1 ONT single-cell RNA (owner decision, 2026-10-01)

Sample 12 of fifteen. Kinnex single cell already covers long-read single cell, so what ONT adds is
**platform diversity**: its indel-heavy homopolymer errors break variant calling and isoform assignment
differently from HiFi's, and a pipeline tuned on one platform is exactly what a benchmark should expose.

The error model is fitted from IPISRC044's own ONT single-cell RNA, which is the best provenance in the
dataset: the same individual as IGI-SYN-SEQ-02 and the same assay being simulated, sequenced 2025-07-17 on
a PromethION with `dna_r10.4.1_e8.2_400bps_sup@v4.3.0`. Measured on 100,000 reads: mean length 910 (sd
461, median 843), accuracy 0.9822 (Q17.5).

pbsim3 cannot reach modern ONT at all. Both its ONT models produce about 84 % accuracy, a nine-fold higher
error rate than the real reads, and unlike HiFi there is no consensus step to recover it; the model named
"HQ" is marginally worse than the plain one. Badread's `nanopore2023` model reproduces the real reads
closely: length 917 (460), accuracy 0.9800 (Q17.0).

The real reads are used as the target and as parameters only, never as material to edit. Editing them
would give a perfect error profile but would carry that patient's own somatic variants into the
background, make the truth set incomplete, and redistribute real patient reads — a larger version of what
D12 required removing. Nothing of the individual's sequence reaches the release.

This assay shares the per-cell roster with Kinnex single cell, 10x 5' GEX and 10x TCR, so a barcode has
one cell type, one clone and one clonotype across all four libraries.

## 9. Expression baseline

Tumor-cell expression baseline: the median transcript-level TPM across TCGA-BRCA basal-like
tumors (PanCanAtlas `Subtype_mRNA = Basal`; 191 of 193 samples are in the UCSC Xena Toil
`tcga_Kallisto_tpm` table, GENCODE v23 transcript IDs, log2(TPM+0.001)). Transcript IDs are
mapped to the LENS annotation (GENCODE v37) by stable ENST ID, dropping version suffixes;
transcripts absent from v23 inherit their gene's mean. A single sample is not used because
the goal is a plausible basal-like profile, not a specific patient. Designed events override
the baseline for their genes (expression tier).

**The baseline is the cohort MEAN, not the median** (`expression_statistic` in `design.yaml`), and the
reason is arithmetic rather than a judgement about robustness. A TPM profile sums to 1,000,000, and only
a linear summary preserves that through an average over samples: the mean of a sum is the sum of the
means, and a median is not additive. Measured over all 197,044 transcripts of the shipped table:

| Statistic | Sum over all transcripts |
|---|---|
| per-transcript median | 743,417 |
| per-transcript mean | 1,000,000 |

So the median baseline was 74 % of a transcriptome, and the missing quarter came off whichever genes
split their expression variably between isoforms, because that is exactly when a per-transcript median
understates a gene. Per gene, mean/median is 1.27x at the median gene and 5.56x at p99.

The polymorphic MHC loci are the tail of that distribution, not a separate problem: summed over each
gene's transcripts, HLA-A 66.7 against a mean of 288.9, HLA-B 60.1 / 536.1, HLA-C 3.0 / 222.9, HLA-DRA
0.9 / 142.8. A sample whose HLA alleles are far from GRCh38 loses its reads there outright, so the
per-sample distribution is bimodal and the median lands in the failed mode. HLA-C at 3 TPM is absent,
not low, and the delivered libraries showed it: salmon measured HLA-C at 0.8 TPM in IGI-SYN-SEQ-01
against B2M at 6,055, seq2HLA called it homozygous and the consensus dropped the C\*04:01 the design
declares.

This replaced a per-gene override that named the MHC genes alone -- the right diagnosis applied too
narrowly, fixing the genes somebody had looked at and leaving the same bias on every other gene.
Switching the statistic leaves 86 % of genes in the same expression tier; the 14 % that move all move
up by one. What is given up is robustness to an outlier sample, which for a baseline whose job is to be
a plausible, correctly normalised profile matters less than a total that adds up.

**The transcriptome now includes immunoglobulin and T-cell-receptor segments.** The annotation was
built from `protein_coding` and `lncRNA` only, so IG and TR constant and variable genes were absent at
any abundance: 27,026 TPM of IG_C and 16,780 of IG_V, 4.4 % of a real transcriptome, concentrated in
the most abundant transcript family an immune-infiltrated tumour has (IGKC alone is 11,480 TPM). B and
plasma cells had no immunoglobulin and T cells no TRAC in any single-cell library. `KEEP_TYPES` in
`igi_catalog/annotation.py` now carries them, and the annotation cache records the gene types it was
built with so widening them forces a rebuild instead of silently returning the old set. Variant,
fusion and structural design is unaffected: `representative_transcripts` still keeps `protein_coding`,
so nothing somatic is designed into a hypermutated locus.

### 9.1 Cell-type expression profiles (corrected 2026-11-19)

**What this section used to say, and why it was wrong.** It claimed immune and stromal cell-type
profiles came from the IPISRC044 UCSF SCG1 data. No such profile existed anywhere in the generator.
Every single-cell assay drew from one abundance table -- the bulk tumour baseline -- scaled only by
clone copy number and per-cell UMI yield, so all eleven truth cell types had the same expression:
measured on the delivered 20261102 10x GEX, a CD8 T cell carried EPCAM at 4.5 and KRT8 at 5.8 per 10k
UMI, the same as a tumour cell, with CD3E at 0.2. SingleR gave every truth type the same
Epithelial/Tissue_stem/Fibroblast mix. Tumour and normal still separated, but by copy number, which is
a different axis -- which is why every check that asked whether the libraries carried clone structure
passed.

**What they are now.** `catalog/resources/cell_type_profiles.json`: curated marker panels giving, per
cell type, a multiplier over the bulk baseline. 14 gene programs and about 180 genes, covering lineage
markers for all eleven types plus the suppression that matters most -- the baseline is a bulk TUMOUR,
so a non-epithelial cell must switch the epithelial program OFF rather than merely not raise it, and a
tumour cell must shed the infiltrate the bulk carries (CD3E at 13.6 TPM, PTPRC at 11.3).

**What they are not.** They are not fitted from measured single-cell data. The SCG1 data is on disk
only as raw FASTQ; deriving per-type profiles from it would need a Cell Ranger and clustering run that
is not in this repository, and the result would be one patient's TME expression, which the release
model (D9) cannot redistribute and a stranger could not reproduce. A committed panel is reproducible by
anyone who clones the repo. It buys marker-level separation and cell-type annotation; it does not claim
to reproduce the covariance structure of a real tumour microenvironment, and it should not be used to
benchmark anything that depends on one.

**Immunoglobulin and T-cell-receptor segments** are addressed as families, with a `*` prefix, because
the loci hold hundreds of genes: `IGHV*` alone is over a hundred and a panel naming each one would miss
whichever the annotation adds next. They were absent from the transcriptome entirely until 2026-11-19
(see section 9's note on `KEEP_TYPES`), which left B and plasma cells with no immunoglobulin and T cells
with no TRAC.

The folds are solved against the measured baseline rather than guessed, because the bulk profile is
already 2.88 % immunoglobulin: at fold F a plasma cell lands at 2.88F/(2.88F + 97.12) of its
transcriptome, so F = 15 gives about 31 %, which is where real plasma cells sit. Simulated against the
cohort baseline before any rebuild, the panel gives:

| Cell type | Immunoglobulin share | TCR share |
|---|---|---|
| plasma | 39 % | off |
| B | 8.6 % | off |
| CD8 T / CD4 T / Treg | off | 1.4 % |
| every other type | off | off |

NK cells get no T-cell receptor: they are TCR-negative, and their identity rests on NKG7, GNLY and
KLRF1. The 10x TCR arm does not depend on any of this -- it is built from recombined V(D)J germline,
not from this transcript set.

`catalog/accept_single_cell.py` checks the result with an independent marker list. Simulated on the
baseline, all 23 canonical markers clear it and the epithelial program reads 0.07 per 10k outside
tumour cells against 4.81 within.

## 10. Read simulation and error models

| Assay | Simulator | Error/quality model source |
|---|---|---|
| Illumina WES/WGS-style | ART (art_illumina) with custom profiles + fragment model; GC bias and capture efficiency from real IPISRC044 WES | `art_profiler_illumina` on IPISRC044 WES reads |
| Illumina bulk RNA | molecule sampler (per-haplotype, per-clone transcriptome) -> fragmentation -> ART | IPISRC044 RNA reads; positional 3' bias fitted from real data |
| 10x 5' GEX / TCR | custom molecule sampler writing R1 (BC+UMI+TSO) and R2 with ART qualities | IPISRC044 SCG1/TCR reads |
| PacBio HiFi WGS | pbsim3 (quality-score model, multi-pass -> ccs) | HG002 Revio HiFi public data |
| Kinnex bulk / sc | Badread over MAS arrays built from full-length molecules; 8-mer array for both, 10x 5' v2 cDNA structure and polyA for single cell | HG002 Kinnex bulk `segmented.bam` (adapters and array structure decoded from skera's tags) and HG002 Kinnex sc `0-CCS` arrays (10x structure and segment lengths) |

PacBio outputs are written as unaligned BAM with Revio-style read names, `RG`/`PU`,
and HiFi tags (`np`, `rq`, `ec`), indexed with `pbindex`; skera is run to produce the
segmented BAM so the delivered pair is exactly what a Revio run yields.

Three constraints of that format are not optional and were each found by a tool refusing the output
rather than by reading a specification:

- The `@RG` `ID` must be **eight hexadecimal digits** (real ones look like `b0776b05`). pbbam parses it as
  a number, so `ID:synthetic` aborts `pbindex` with `ERROR: stoul` and leaves a 65-byte index reporting
  zero reads.
- The `@RG` must carry **`PU`**, the movie name. skera names each segment `<movie>/<zmw>/ccs/<qs>_<qe>`
  and takes the movie from `PU`, not from the read name it was handed; without it every segment name
  begins with a slash.
- Every field of the movie name after the instrument must be **decimal**, because pbbam parses the date
  and time fields as numbers.

**The HiFi error rate is about 5x real, and the quality scores do not say so.** Simulated from the plain
reference, where the alignment is ground truth, these reads measure 0.99089 accuracy (9.11e-03 error/bp)
while their quality strings claim 0.99833 (1.67e-03/bp). Real HiFi is 1.77e-03/bp. Badread's qscore model
floors the relationship between requested identity and reported quality, so the two cannot both be matched;
the identity request was tuned against the quality-derived figure, which is the reads' claim about
themselves rather than their content. The homopolymer indel enrichment is 3.24x against a real 4.34x, so
errors do concentrate in homopolymers but less than in real HiFi. Both are open; see CHANNEL.md [23].

**`np` is fabricated, and nothing should trust it as a pass count.** Badread applies an error model per
read with no pass structure, so there are no passes behind these reads at all. The `np` written here is
drawn from the real HG002 distribution so that a tool filtering on pass count sees a realistic
distribution rather than a single constant, but it is a plausible number, not a measurement: it does not
describe how the read was produced, and the read's accuracy was not obtained by consensus over that many
passes. `ec` inherits the same caveat, being derived from `np`. Any analysis that treats `np` as evidence
about consensus depth is reading something that was invented.

`np` is drawn per read from the empirical distribution measured off the real HG002 BAMs
(`catalog/resources/pacbio_np_model.json`: median 7, mean 7.60, p10 4, p90 13) and `ec` is `np` times the
measured `ec/np` ratio of 1.130. A single constant `np` leaves a caller filtering on pass count with
nothing to filter on. `np` is not derived from each read's own `rq`, even though that would be more
self-consistent, because Badread's per-read accuracy spread is narrower than Revio's -- sd 0.00089 against
a p10-p90 span 2.6x wider in the real data -- so deriving it would give a far too tight `np` distribution.
The read's `rq` remains computed from its own simulated qualities.

**Long-read FASTQ headers carry no truth.** Badread writes the source reference, strand and coordinates
into every genomic read's description and the source molecule id into every RNA read's, plus
`error-free_length` and `read_identity`, which do not exist in real data. The description is stripped and
written to `*_read_map.tsv.gz` instead, which is the same thing `readnames.shuffle_and_rename` does for
the Illumina arms.

All simulators run from containers (none are installed on the cluster; only wgsim,
samtools and bcftools are on PATH). Workload runs under SLURM.

### 10.1 Off-target capture coverage

A hybrid-capture library is not confined to its bait set. Probes pull down the sequence flanking each
bait, so coverage decays outward over a kilobase or two rather than stopping at the bait edge, and a
thin background covers the rest of the genome. Building only on-target reads would leave every base
outside the bait set at exactly zero depth, which no real exome shows and which makes off-target
copy-number signal, mapping artefacts near baits and off-target germline calls impossible to exercise.

The exome builder therefore emits three extra interval sets alongside the bait set, each at a depth
relative to the on-target depth:

| Set | Distance from a bait | Relative depth |
|---|---|---|
| proximal | 1-500 bp | 0.15 |
| mid | 501-2,000 bp | 0.02 |
| distal | random windows clear of every bait | 0.012 |

The depths are means over each band, not the peak at the bait edge, since real flank coverage decays
within a couple of hundred bases.

Measured on the full release (68,112,282 pairs per tumour library): 78.2 % of reads fall inside the
capture intervals the builder uses, 15.3 % proximal, 4.9 % mid and 1.6 % distal, identical to within a
tenth of a point across both datasets and matching the 78.0 % that the band sizes and depths predict
independently. An uncapped chr6 library gave 77.6 %, so the figure is stable from one chromosome to the
whole genome. That figure depends
entirely on which interval list it is measured against, and both numbers matter:

- Against the builder's capture intervals, which are the bait list padded by 100 bp and merged across
  200 bp gaps, the library is **77.6 % on target**. The padding is 2.19 Mb of the 6.42 Mb total, so a
  third of what this definition calls on target is really bait flank.
- Against the raw bait list (4.23 Mb over 11,091 baits on chr6), the same library is about **51 % on
  target**, which is where a real exome measured by Picard `HsMetrics` normally sits. This figure is
  calculated from the interval sizes rather than from an alignment, so treat it as an estimate until a
  BAM confirms it.

The distal set samples the genome-wide background rather than tiling it: any window it covers looks like
real off-target sequence, but the untiled remainder contributes nothing, so the library's total
off-target read count is lower than a real one. Local depth realism is the more useful property for a
benchmark, so it is the one preserved.

Every set runs through the same clone, haplotype and copy-number machinery as the bait set, so loss of
heterozygosity and amplification are visible off-target as well. A rearrangement junction is handed out
once across all four sets, because the bands overlap the bait flanks and the same junction would
otherwise be counted twice. The record map records which set each source record came from.

### 10.2 Passenger background

Designed events are the ones a caller is meant to find. On their own they give a tumour genome whose
only somatic differences are the ones under test, which is not what a caller sees and makes any
false-positive rate measured against it meaningless. Each dataset therefore carries a passenger
background at its configured `background_mut_per_mb`, drawn from a mixture of COSMIC v3.4 SBS profiles:
SBS3-dominant for IGI-SYN-SEQ-01 (HRD), APOBEC-dominant for IGI-SYN-SEQ-02.

A 96-channel is drawn first and a matching trinucleotide position second. This is the convention the
COSMIC profiles are written in, so the realised spectrum reproduces the profile without a
context-frequency correction. Passengers are assigned to clones by branch, avoid both germline variants
and the spans of designed events, and those landing in coding sequence are annotated and scored through
netMHCpan. A passenger missense in a well expressed gene is a genuine neoepitope; a truth set that
omitted it would score a caller's correct answer as a false positive.

## 11. Truth bundle (`inputs/metadata/IGI-SYN-SEQ-01/truth/`, likewise for -02)

- `germline.phased.vcf.gz` (SNV/indel/SV) with haplotype IDs.
- `somatic.vcf.gz` with INFO: clone, CCF, expected VAF per assay, tier labels, flagpost flag,
  chr1to6 flag, neoantigen peptides and binding ranks, `DETECT` (`detectable` / `marginal` /
  `below_detection`) and `EXPALT`. **It includes the causal splice-site SNVs**, flagged
  `SPLICE_CAUSAL` with `MECHANISM` and `EXONINDEX`: they are designed somatic base changes, they are in
  the reads and callable (12-14 of 15 per dataset on WES and WGS), and until 2026-11-19 they were in
  `splice_events.tsv` only, so a scorer reading the VCF counted every one as a false positive.
- `cna.seg` (per clone, per haplotype copy number), `hla_loh.tsv`.
- `sv.bedpe`, `fusions.tsv`, `viral_integrations.tsv` (with `chimeric_transcript`,
  `chimeric_host_flank_bp` and `chimeric_tpm_fraction` for an integrated virus),
  `viral_copy_number.tsv`.
  - `sv.tsv` coordinates follow the VCF convention: an **insertion has no reference span**, so `end`
    equals `start` and `size` is the length of the inserted element, not the distance between two
    coordinates. Mobile-element rows previously published a span of kilobases to megabases that the
    event never touched.
  - Coding SVs declare their RNA consequence: `rna_novel_junction`, `rna_frame`,
    `rna_junction_peptide`, `rna_transcript_len`, `rna_exons_lost`/`_gained` and
    `expected_transcript_fraction`. These are derived from the same `transcriptome.sv_exons` that
    builds the rearranged transcript into the RNA libraries, so the truth and the reads cannot
    disagree about what the SV did.
  - `fusions.tsv`'s `in_frame` means **the 3' partner is read in its own native frame**, not that the
    join is codon-aligned on the 5' side. `three_prime_phase` is the offset that decides it. The two
    questions differ whenever the retained 3' CDS segment does not begin on a codon boundary of its
    own transcript, which is most of the time.
- `splice_events.tsv`: every designed splice event, both subclasses, with the novel junction declared
  — `junction_donor_pos` / `junction_acceptor_pos` under the convention stated on each row
  (`flanking_exon_bases_1based_forward_strand`: donor is the LAST base of the upstream exon, acceptor
  the FIRST base of the downstream exon, both 1-based forward-strand), the motifs in transcript
  orientation, `junction_reading_frame`, `junction_annotated_in_gencode`, and
  `expected_junction_read_fraction`. Intron retention declares `retained_intron_start`/`_end` and both
  exon↔intron boundaries instead, because it has no junction. `causal_event_id` joins to
  `splice_causal.tsv`, which ships separately under its own name.
- **There is no `erv_expression.tsv` or `cta_expression.tsv`, and there never has been.** ERV and CTA
  truth are the `class == erv` and `class == cta` rows of `expression.tumor_bulk.tsv`. The line that
  promised two separate files cost a reviewer time looking for them; it is corrected rather than
  implemented, because one expression table with a class column is the better shape.
- `expression.tumor_bulk.tsv` (expected TPM per transcript per clone and mixed). ERV rows carry
  `locus_aa_length` (gEVE `AA_length`, the whole locus) and `orf_aa_length` (gEVE `Met_AA_length`, the
  post-Met ORF a consumer translating gEVE reads) as separate columns — they disagree on 98% of gEVE's
  33,969 loci — plus `host_gene`/`host_gene_normal_tpm`/`nesting`, which are an INDEPENDENT read on
  tumour specificity: the ERV tier and the screen that tests it otherwise share one pan-normal file,
  so a locus that file never measured reads 0 on both sides and the agreement proves nothing.
- `cells.tsv` (barcode, cell type, clone, doublet flag), `clonotypes.tsv` (barcode, TRA/TRB CDR3,
  V/J, flagpost antigen link), `negatives.tsv`.
- `manifests/` : LENS manifests for full and chr1to6, with HLA alleles filled.
- `design.yaml`, `seed.txt`, generator version.

## 12. chr1to6 subset

Derived from the full release, not re-simulated. Built in two halves, because the release is built
in two halves.

**Per-chromosome arms** (WES, Illumina WGS, PacBio HiFi WGS, ONT WGS) are simulated one
chromosome at a time, so their subset is the chr1-chr6 shards **merged into one library per
sample** (`jobs/91_merge_chr1to6.sbatch`). The merge is not cosmetic: lens-v2.0.0-dev's
`preflight_resolve_inputs` gathers every file whose name starts with `File_Prefix` and then fails
hard on more than one BAM, so PacBio's six shards cannot be addressed by any prefix; and with the
release's chromosome-first names (`<ds>_chr1_tumor_wgs_R1`) no prefix selects one assay's six
chromosomes without also selecting the other assays'.

**Whole-library arms** (bulk RNA, 10x GEX, Kinnex bulk, Kinnex sc, ONT bulk RNA, ONT sc RNA) are
filtered read by read by `catalog/subset_chr1to6.py`
(`jobs/90_subset_map.sbatch`, then `jobs/90_subset_chr1to6.sbatch`).

**Selection is by truth map, not by alignment**, which departs from this section's original
wording. Each library ships a read-level truth sidecar naming the transcript record every read
came from, and a read is kept when that record's locus is on chr1-6. Three reasons:

1. *It is the rule the other ten arms use.* A per-chromosome shard holds the reads whose SOURCE
   locus is on that chromosome. Selecting the RNA arms by where an aligner puts them would make
   the subset release use two different definitions of "on chr1-6" depending on the assay.
2. *It is exact* -- no MAPQ, multimapping or soft-clip judgement.
3. *It is cheap* -- aligning these twelve libraries (276 GB of reads) would cost more than
   simulating them did.

What alignment would have added is the read whose source is on chr7 but which maps into chr1-6
anyway. Those reads are excluded, and that is stated rather than discovered.

Per source class: reference and splice transcripts resolve through the GENCODE transcript, ERV and
CTA through their event's locus, a **fusion is kept if either partner** is on chr1-6 (it is one
molecule and half of it is in the subset), and **viral transcripts are kept unconditionally** --
there is no human chromosome to test, and this section keeps viral reads.

- 10x GEX and Kinnex sc keep all barcodes but only chr1to6 molecules. Measured at full scale:
  10x GEX retains **3,972 and 3,977 of 4,000** barcodes (the rest are cells whose every molecule
  was off-target, so there is nothing to keep), ONT sc RNA retains 4,000 of 4,000, and reads drop
  to 34-38 % of full -- which is the UMI depth Cell Ranger cell calling has to work at. "All
  barcodes" is therefore 99.3 %, not 100 %, and the per-arm JSON reports the number.
- **10x TCR is kept complete** because TRA/TRB/TRG lie outside chr1to6. It is linked under
  `full/` only -- a second link under the same name made `<ds>-TCR_S1_L001` match four FASTQs --
  and the chr1to6 manifest points at that same file.
- Truth bundle filtered to chr1to6 events; manifests regenerated as
  `lens.<ds>.chr1to6.{with,no}-alleles.manifest` with `Dataset` = `<ds>-chr1to6`.

**Caveat, Kinnex single-cell.** A single-cell array carries sixteen cDNAs but the kit has only
nine adapters, so `skera` returns the last bracketed segment as molecules 7-15 concatenated (§10
records this as an open adapter-layout caveat). A segment is kept if **any** molecule in it is on
chr1-6, so that one segment almost always survives: measured molecule purity is **0.494**, against
1.000 for Kinnex bulk where one segment is one molecule. Half the molecules in the Kinnex sc
subset are therefore off-target. That is the adapter-layout caveat surfacing, not a new defect,
and each arm's `*_chr1to6_<arm>.json` reports the purity so the size of it stays visible.

**Caveat, event coverage.** §4 asks for >= 50 % of every class and tier cell on chr1to6. Measured
against the truth tables' own `chr1to6` flags, only SNVs (77 %/75 %) and viral integrations
(67 %) clear that; indels are 34 %/32 %, SVs 23 %/34 %, fusions 26 %/40 %, splice 23 %/37 %, CTA
20 %/27 %, ERV 40 %/40 %. The subset is a fast end-to-end exercise of the pipeline, not a
proportional miniature of the full truth set, and raising the non-SNV classes would mean
re-running the designer and invalidating every library built from it.

## 13. Generator pipeline

Nextflow DSL2 in `~/dev/igi-syn-seq`, containerized, seeded, parameterized by `design.yaml`
(so a different catalog or baseline can be regenerated). Stages:

0. `baseline`: fetch/construct phased germline per dataset.
1. `catalog`: seeded catalog design (Python): pick loci per tier, evaluate peptides with
   netMHCpan/mhcflurry, emit truth tables.
2. `genomes`: per-clone, per-haplotype genome FASTAs with CNA multiplicities and SVs;
   viral contigs and integrations.
3. `transcriptomes`: per-clone haplotype-aware transcript sets with designed isoforms,
   fusions, ERVs, CTAs, and expression vectors.
4. `simulate`: per-assay read simulation with clone/purity mixing.
5. `package`: BAM/FASTQ naming, pbindex, skera, manifests, README.
6. `subset`: chr1to6 derivation.
7. `validate`: align back, check VAF/depth/expression against truth, run Cell Ranger and
   skera/lima/isoseq dry-runs, run LENS chr1to6 end to end.

## 14. Open items

- **Put a variant in a CTA, and put one of them in the homopolymer stratum.** `design_ctas` places
  none, so §6.2's "4 germline coding variants, 3 somatic missense" and the negative-control row's "10
  germline variants in CTA/ERV" describe events that do not exist. The cheapest honest fix is to let the
  CTA designer hand its chosen genes to the SNV/indel designer as a forced-placement list, rather than
  hope the random draw finds them. Two of the resulting variants should be placed in a homopolymer run
  >=6 (the §6.1 context stratum, 40 PacBio-hard indels at §6.2): a CTA in a homopolymer is the case that
  tests paralog-rich mapping and long-read indel error at once, and today neither stratum intersects the
  other. Catalog-only -- no read generator changes -- so it lands in the next catalog regeneration, not
  in release-20261130. Full item list, with the rest of the CTA lane's requests and the deferred truth
  columns, in `docs/catalog-backlog.md`.
- Obtain a Kinnex single-cell read set (UCSF raw T1 BAM preferred; ENA LongBench as fallback).
- Cell Ranger for validating the 10x outputs: run from the community-built nf-core image
  (`quay.io/nf-core/cellranger:9.0.1`; 10.0.0 also available) under singularity, with the 10x GRCh38 2024-A
  GEX and 7.1.0 V(D)J references. 10x's EULA governs use; the image is not redistributed by us.
