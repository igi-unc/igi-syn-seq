# Catalog backlog: deferred truth and design items

Everything here is **catalog-only** — it changes `catalog/igi_catalog/*` and the truth tables, not the
read generators. None of it can reach `release-20261130`, whose catalog was built on 2026-11-30 and is
feeding a running build; changing a designer mid-build desynchronises HEAD from the catalog in flight,
which is the provenance problem the expert reviews raised in the first place. These land in the next
catalog regeneration.

Status recorded against the **20261130 catalog** (`catalog/output/*.tsv`), not against any shipped
release. Several expert requests were already satisfied by the 2026-11-26/30 work and are marked so, so
nobody re-implements them.

---

## 1. CTA lane

Source: `~/lens-v2.0.0-experts/cta/NOTES-FOR-GENERATOR.md`, revised 2026-12-01. Its measurements are
from `release-20261102`; the A-items below were re-checked against the 20261130 catalog.

### Stale — do not action as written

- **A1 GAGE12C never generated** and **A2 TSPY4 paralog collapse**: both records are **gone**. Neither
  `GAGE12C` nor `TSPY4` appears in either dataset's `expressed.tsv` in the 20261130 catalog — the CTA
  gene draw changed. The specific defects cannot be reproduced and should not be chased.
- The *class* of problem in A2 survives and A2's request still stands (see 1.2): the new draw is just as
  paralog-dense — GAGE1, GAGE2A, CT47A5, CT47A7, GOLGA6D, GOLGA6L7, SSX1, SSX2.

### Already satisfied — do not re-implement

- **B7, expressed CTA whose best binder is on a lost allele.** Present in both datasets. ds-01: GAGE2A
  (T10), CCDC168 (T100), CRISP2 (T100) all carry `best_allele_is_lost=True` at non-zero tiers. ds-02:
  PAGE1 (T100), CT47A5 (T1000), C17orf50 (T100), and others.

### Open

**1.1 — Put a variant in a CTA, and put one of them in a homopolymer. (B3 + B8; highest value)**

`design_ctas` places no variant of any kind. §6.2 of the design doc has long promised "4 carry germline
coding variants, 3 carry somatic missense" and the negative-control row promises "10 germline variants
in CTA/ERV"; none were ever built. Verified on the 20261130 catalog: `causal_variant` is blank on all 30
CTA rows in both datasets, and **not one SNV or indel in either dataset falls in any of the 30 CTA
genes, in any sequence context**.

It is not an exclusion rule. The variant designer draws from every representative transcript on the
primary chromosomes minus drivers (`snv_indel.py:129`), so ~15 CTA genes out of ~20,000 gives an
expected overlap near 0.2 — the empty intersection is what random sampling predicts and it will not fill
in on a reseed.

Fix: have the CTA designer hand its chosen genes to the SNV/indel designer as a forced-placement list.
Then place, at minimum:

- one **somatic missense** in an expressed CTA (B3) — tests the lane seam: is a gene that is both
  de-repressed and mutated reported once or twice?
- one **heterozygous coding indel inside a homopolymer run >= 6** at T100 (B8), declared with its
  expected consequence (`frameshift` vs `inframe_indel`), present in ONT and HiFi as well as Illumina.
- a **negative-control twin**: a homopolymer >= 6 inside a CTA CDS with *no* variant, where ONT is
  expected to produce spurious indels.

Why the homopolymer case specifically: the expert measured haplotype-specific 8-11mers on a 300-residue
protein — one missense yields 76, one in-frame codon deletion 80, one **frameshift 752**. A single
spurious base gives a 10x inflation, and every one of those peptides sits in a gene on the curated CTA
list, so it passes every tumour-specificity check downstream and arrives looking like a family of
high-quality antigens. All three of -01's incidentally haplotype-differing CTAs are plain substitutions,
so the pipeline has never been shown a CTA whose two haplotype proteins differ in length.

The `homopolymer >= 6` context stratum and the 40 PacBio-hard homopolymer indels already exist (§6.1,
§6.2). Nothing occupies the intersection with the CTA class, and that intersection is where paralog
mapping and long-read indel error are tested at once.

**1.2 — A per-CTA field saying what the reads were simulated from. (A2 + B9; one field serves both)**

Add `expected_quant_transcript` (and/or `paralog_ambiguous`) recording whether a record's reads were
simulated from the exact declared transcript sequence or from a family-shared sequence, and whether
assignment to a sibling is an acceptable outcome. Without it, "the reads were never generated" and "the
reads exist and EM gave them to a paralog" are indistinguishable without re-running a salmon
measurement — and that is the distinction that matters most.

The same field answers B9: for a multi-transcript CTA gene, declaring *which transcript* is expressed
separates "salmon spread reads across isoforms" from "the gene really does express two isoforms".

**1.3 — A CTA carrying a phased heterozygous germline coding SNV. (B1)**

One CTA at T100 with a het missense in the CDS, phased, positioned so the two haplotype proteins differ
at a residue **inside a peptide predicted to bind one of the dataset's alleles**. The incidental cases
(HG002 germline background) have no declared expected answer. Expected: two peptides differing at that
position, both with read support, `differs_between_haplotypes=yes`.

**1.4 — The same variant, unphased. (B2)**

A declared unphased het inside a CTA CDS. Currently 0 of ~97,600 dropped unphased sites fall inside
expressed CTA CDS, because these datasets have chromosome-length phase blocks. "Could not phase" is
indistinguishable from "reference" in the report, and that is untested only because the data is
unrealistically easy.

**1.5 — A deliberate identical-peptide paralog pair, one expressed, one silent. (B4)**

One per dataset, with a declared expectation for which gene gets credit. Currently tested by one
accident on -01 (SPATA31A*) and not at all on -02.

**1.6 — A CTA expressed in the mTEC/normal reference. (B5)**

Declared as "should be downranked on tolerance grounds", to turn `cta_mean_mtec_tpm` /
`cta_gene_detectable_normal_tissues` from decoration into a tested gate. Partially present by accident —
CRISP2 sits at `normal_tissue_tpm_p95` 1.13 and SPATA32 at 0.93 — but nothing declares the expectation.

**1.7 — A CTA near the expression threshold. (B6)**

The filter is a transcriptome-wide 50th percentile on log2(TPM+1): measured 0.82 TPM on -01, 0.76 on
-02. The tier ladder jumps T0 (0) -> T1 (1.5), so the edge is never exercised. One CTA at ~0.9 TPM
would test whether the cut is where people believe it is. Needs a tier off the ladder.

**1.8 — A CTA whose expression is carried only by the long-read libraries. (B9, second half)**

Below the short-read threshold, clearly present in ONT/Kinnex, so the long-read evidence path has a
positive control instead of only corroborating what short reads already found.

### Declaration-only (no read changes)

**1.9 (C1)** — put the tier->TPM mapping (T1 1.5, T10 15, T100 120, T1000 600) in the truth file or
MANIFEST, not only in design doc §7.

**1.10 (C2)** — state that `best_peptide` / `best_peptide_retained` are **advisory**. 6 of 12 expressed
CTAs had their declared best peptide in the LENS set; that is expected (different predictor, cut and
length range) but reads like a 50% failure rate.

**1.11 (C3)** — declare each long-read library's simulated per-base error rate in the MANIFEST, and
whether the error model is uniform or homopolymer-weighted. Measured from NM tags: `ar-ont-bulk-rna`
0.9749 identity, `ar-kinnex-bulk` 0.9948, `ar-kinnex-sc` 0.9965. At 0.9749 only ~50% of reads genuinely
carrying a 9mer contain it without an error, which decides whether an exact-match counter is usable at
all. Whether the model is homopolymer-weighted is exactly what 1.1's test depends on.

**1.12 (C4)** — add an explicit `role: negative_control` column. The docs say the T0 records are
deliberately unexpressed; the file only shows `target_expression_tier == 'T0'`.

---

## 2. Truth columns deferred from the 2026-11-30 round

Deferred so the build could start; each is a column on an event that already exists.

- Binding columns on `sv.tsv` and `viral_integrations.tsv` (HLA review item 5, second half). Cheap now
  that `rna_junction_peptide` exists.
- Virus per-CDS expression truth (virus items 10-12).
- MAPQ0 / ALT-contig region labelling (long-read item 6).
- `MULT` on `passenger_background.tsv` rows (long-read item 5).
- Distance-to-5'-end per variant (single-cell item 6).
- CTA exact-transcript-vs-family-shared flag — **superseded by 1.2 above**, same field.

---

## 3. Unresolved question

A genuinely independent normal-expression resource (GTEx or HPA) for the intergenic ERV loci. The
host-gene columns added in `fdf40aa`/`cd3410d` cover the 7 of 30 nested loci by measuring a different
feature, but the intergenic ones still rest on the same LENS pan-normal file that sits on both sides of
the test.
