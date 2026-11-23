# Catalog designer

Seeded, config-driven selection and specification of every designed event in IGI-SYN-SEQ-01 and -02.
No site paths live in this directory: the design is `design.yaml`, and file locations come from a
local `paths.yaml` (template: `paths.example.yaml`).

```bash
python3 -m igi_catalog.designer --design design.yaml --paths /local/paths.yaml \
    --dataset IGI-SYN-SEQ-01 --out output/            # add --scale 0.05 for a smoke test
```

Requirements: Python 3.9+, `pysam`, `pyyaml`; netMHCpan 4.1 reachable through the command template in
`paths.yaml` (a container command works); reference FASTA with `.fai`; GENCODE v37 GTF; the phased germline
VCF of the baseline individual; capture BED; UCSC `rmsk` (bgzip + tabix) and merged `genomicSuperDups` BEDs;
chromosome-arm BED; the expression baseline shipped in `resources/`.

## Outputs per dataset (`output/`)
| File | Content |
|---|---|
| `<ds>.snv_indel.tsv` | one row per designed SNV/indel: locus, alleles, gene, consequence, haplotype, clone, timing, clonality tier, expected tumor VAF, multiplicity, local copy number, gene TPM and tier, allelic-expression setting, binding tier with best peptide/allele/%rank, wild-type counterpart peptide and its rank plus agretopicity, context stratum and raw context features, flagpost and chr1to6 flags, wild-type/mutant haplotype and protein windows, `detection_class` / `expected_alt_reads_at_reference_depth` (see design section 6.1), and `window_variant_offset`, where ALT sits in the haplotype window -- not the flank width, because a germline indel upstream shifts it |
| `<ds>.snv_indel.diffcards.txt` | one card per event: reference, both germline haplotypes, mutant haplotype with the change marked, wild-type vs mutant protein window with the first changed residue marked |
| `<ds>.snv_indel.summary.json` | counts by class, tier and context; grid fill; chr1to6 fraction |
| `<ds>.fusions.tsv` | one row per designed fusion: partners and transcripts, exon junction, genomic breakpoints, DNA mechanism, frame, fusion protein length, junction window, clone and expected DNA VAF, expression and binding tiers, WES visibility |
| `<ds>.fusions.diffcards.txt` | one card per fusion: the junction shown against both parent transcripts |
| `<ds>.svs.tsv` | structural variants: type, span, size, haplotype and clone, expected DNA VAF, affected exons and computed coding effect, capture visibility |
| `<ds>.viruses.tsv` | viral integrations and episomes: accession, host junction, copies per cell, expression, trace copies in the normal, and for an expressed integration the host-virus `chimeric_transcript` with its host flank and TPM share |
| `<ds>.expressed.tsv` | CTAs, ERVs and splice variants: target expression, normal-panel expression, tumour-specific versus tumour-associated status, causal splice variant where there is one, and peptide with allele and %rank. A splice event's `target_tumor_junction_tpm` is `junction_fraction_of_gene` of its own gene's TPM, so an isoform switch moves expression within the gene rather than past it |

## Validation

```bash
python3 validate_catalog.py --table output/<ds>.snv_indel.tsv --reference /path/GRCh38.fa
```

Eight self-consistency checks, non-zero exit on failure so it can gate a regression run: REF alleles agree
with the reference; the mutant window carries ALT at the offset the row records; window lengths track the indel
size; expected VAF is a probability; median VAF decreases down the clonality ladder; a binding tier implies
a peptide and `na` implies none; the recorded tier matches the recorded %rank; and a wild-type counterpart
is a same-length, different peptide.

`resources/tcga_brca_basal.transcript_tpm.tsv.gz` is the tumor expression baseline: per-transcript TPM
across 191 TCGA-BRCA basal-like tumors (PanCanAtlas `Subtype_mRNA = Basal`) from the UCSC Xena Toil kallisto
table; `resources/tcga_brca_basal.samples.txt` lists the samples.
`resources/tcga_brca_normal.transcript_tpm.tsv.gz` is the matched-normal baseline, the 113 solid-tissue
normals (barcode `-11`) of the same matrix by the same recipe. TUMOR records read the first, NORMAL records
the second, so the tumor cohort describes the tumor and nothing else. `make_expression_baseline.py` builds
both. The baseline reads the cohort MEAN
(`expression_statistic` in design.yaml): a TPM profile sums to 1e6 and only the mean preserves that
through a summary over samples, where the per-transcript medians sum to 743,417. See
`igi_catalog/expression.py`.

`resources/cell_type_profiles.json` gives each single-cell truth cell type its own expression profile as
multipliers over that baseline. Curated marker panels, not fitted from measured single-cell data --
design section 9.1 says exactly what that licenses.

Module map: `annotation` (GTF, CDS/protein, coordinate mapping, in-silico mutation), `genome`, `intervals`,
`expression`, `germline` (phased haplotype windows), `context` (strata), `clones` (clone tree, copy number,
expected VAF), `binding` (netMHCpan), `diffcards`, `snv_indel` (the designer), `designer` (CLI).
