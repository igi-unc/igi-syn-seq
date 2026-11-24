# Catalog resources

Reference material the catalog designer and read builders depend on. Provenance and licensing for each
is recorded here and in `docs/catalog-design-notes.md`.

## Expression baselines

`tcga_brca_basal.transcript_tpm.tsv.gz`, `tcga_brca_basal.samples.txt` -- the TUMOUR baseline.
`tcga_brca_normal.transcript_tpm.tsv.gz`, `tcga_brca_normal.samples.txt` -- the MATCHED-NORMAL one.

Per-transcript summary TPM over a TCGA-BRCA cohort from the UCSC Xena Toil recompute, plus the
contributing sample barcodes. Cohort summaries only, never per-sample values. The tumour table is 191
basal-like tumours (PanCanAtlas `Subtype_mRNA = Basal`); the normal table is the 113 solid-tissue
normals (barcode `-11`) of the same matrix, built by the same recipe so the two are comparable.

**Which one a record reads is a property of the record, not of the library.** `TUMOR` records take the
tumour table, `NORMAL` records the normal one, so one switch covers the `(1 - purity)` fraction of
every bulk library and every non-tumour cell of the single-cell arms. Until 2026-11-20 there was only
the tumour table and every cell type read it, which put cancer-testis antigens in fibroblasts at a
tumour cell's level. `expression_tsv_normal` unset falls back to the old behaviour and says so in the
log.

**What the normal cohort is, including the awkward part.** TCGA solid-tissue normals are tissue
adjacent to the tumour, not a sorted or purified reference. Breast adjacent tissue reaches the chest
wall, so this cohort carries skeletal and cardiac muscle: in the assembled normal fraction a muscle
panel is 0.177 % of the library and a liver panel 0.030 %, where against the tumour table they were
0.010 % and 0.013 %. That is left in deliberately. Filtering it would publish a baseline purer than
any measured normal tissue, and a synthetic normal fraction that is unnaturally clean teaches a
consumer the wrong thing about their own data. A pure cell-type reference is a different resource,
not a filtered version of this one.

Both are built by `catalog/make_expression_baseline.py`, which takes one pass over the Xena matrix and
writes both. It reproduces the shipped tumour table exactly -- 197,044 of 197,044 transcripts on all
four columns -- so the recipe here is the recipe that table came from, not a reconstruction of it.

One trap is worth naming, because it cost a day and produced a confidently wrong result. Xena's matrix
is transcripts x samples with the transcript id in column 1, so a sample's 1-based `cut` column is its
0-based position among the samples PLUS TWO. Off by one, every column is a different patient -- and
**the obvious sanity check cannot see it**, because every column of a TPM matrix sums to 1,000,000
whichever patient it belongs to. The builder reads the header back after cutting and compares it field
by field; that is the check that catches this, and a totals check is not.

**The generator reads the MEAN column**, set by `expression_statistic` in design.yaml. A TPM profile
sums to 1,000,000 and only a linear summary preserves that across samples -- the mean of a sum is the
sum of the means, a median is not additive. Over all 197,044 transcripts here the medians sum to
743,417 and the means to exactly 1,000,000, so the median column is not a transcriptome. The shortfall
falls on genes that split expression variably between isoforms, of which the polymorphic MHC loci are
the extreme (HLA-C 3.0 against a mean of 222.9). See `igi_catalog/expression.py`.

## Cell-type expression profiles

`cell_type_profiles.json`

Per-cell-type multipliers over whichever baseline the record reads, for the four single-cell assays.
A non-tumour cell type multiplies the NORMAL baseline, so the profile shapes a normal transcriptome
rather than re-shaping a tumour one. 14 gene
programs and about 180 genes covering all eleven truth cell types.

**These are curated marker panels, not a profile fitted from measured single-cell data.** Design
section 9 used to claim the immune and stromal profiles came from the IPISRC044 UCSF SCG1 data; no such
profile ever existed in the generator, and every cell type shared the bulk tumour baseline until
2026-11-19. Fitting one from SCG1 would need a Cell Ranger and clustering run that is not in this
repository, and would produce one patient's TME expression -- which owner decision D9 cannot
redistribute and a stranger could not reproduce. A committed panel can be reproduced by anyone who
clones the repo.

The baseline is a bulk TUMOUR profile, so the panels do two things rather than one: raise each type's
lineage markers, and switch OFF the programs the baseline carries for other cell types. A fibroblast
must suppress the epithelial program, and a tumour cell must suppress the infiltrate the bulk contains
(CD3E at 13.6 TPM, PTPRC at 11.3).

`excluded_not_in_transcript_set` records the genes a multiplier could never reach -- immunoglobulin and
T-cell-receptor constant genes, which the RNA builder filters out by `gene_type` -- rather than leaving
them in a panel where they would silently do nothing.

What they buy: marker-level separation and cell-type annotation. What they do not: the covariance
structure of a real tumour microenvironment. `catalog/accept_single_cell.py` checks the result with an
independent marker list.

## COSMIC signatures

`cosmic_v3.4_sbs_subset.tsv`

Five COSMIC v3.4 SBS profiles (GRCh38) used by the passenger background model. Provenance in the file
header.

## ART quality profiles

`ipisrc044_novaseqx_R1.profile.txt`, `ipisrc044_novaseqx_R2.profile.txt`

Per-cycle base-quality profiles for `art_illumina -1/-2`, fitted with `art_profiler_illumina` from
4,000,000 read pairs of the IPISRC044 Personalis blood-normal WGS (NovaSeq X, instrument LH00499),
150 cycles.

The design asks for a profile from IPISRC044 WES, but this patient has no 150 bp exome: the BostonGene
exomes are 101 bp (normal) and 140 bp (tumour) while the design specifies PE150. A per-cycle quality
profile is a property of the sequencer run rather than the capture, and capture effects are modelled
separately, so the profile comes from the 150 bp WGS and PE150 is kept.

The fitted profile carries the four-level quality binning these instruments use, Q3/Q13/Q25/Q41, in
place of the continuous scores of ART's stock HS25 (HiSeq 2500) model. Some tools behave differently on
binned qualities; that is a property of current data, and the benchmark should show it rather than hide
it behind a 2013 error model.
