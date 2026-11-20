# Response to the 2026-11-18 audit

Audit: `docs/audit-20261118-lens-v2-findings.md`, written against release 20261102 and repo `7c6abb5`.
This answers it item by item. Work done 2026-11-19.

**Status: every generator and truth-bundle item is addressed in code, as are the six further issues
this work surfaced (see the end of this document and `build-reference.md` §37). Nothing is rebuilt
yet** -- the next release build has not been submitted, and the fixes change what stage 1 produces, so
the 20261102 data on disk and in `~/raft/inputs` still has every defect the audit describes. See
`docs/build-reference.md` §36.6 for the run order; §37.7 adds only an annotation-cache rebuild, which
`01_catalog` does by itself.

| ID | Item | Done | Rebuild it forces |
|---|---|---|---|
| G1 | long-read normals carry truncal somatic variants | fixed | all four long-read WGS arms, both datasets |
| G2 | chrX/chrY at autosomal depth | fixed | stage 1 + every DNA arm |
| G3 | one expression profile for all cell types | fixed | every RNA-family arm |
| T1 | splice SNVs missing from `somatic.vcf.gz` | fixed | truth bundle only |
| T2 | ds-02 `T_LOH` confounded with the MHC | fixed | stage 1 |
| T3 | ds-02 `A1` below detection | labelled | stage 1 (column only) |
| T4 | HLA class I baseline TPM | fixed | stage 1 + every RNA arm |
| T5 | sc tumour fraction vs bulk purity | documented, value unchanged | nothing |
| T6 | no host-virus chimeric RNA | fixed | every RNA arm |
| T7 | 19 fusions / 99 SVs | fixed | stage 1 |
| T8 | depth choices | **not taken** -- see below | — |
| L1-L6 | LENS-side | not this repo; one note below | — |

---

## Generator bugs

### G1. Long-read normals carried every truncal somatic SNV and indel

Fixed in `catalog/igi_catalog/derived.py`: a NORMAL source is realised with an empty event set. There is
exactly one `realise` call in production code and the partner-chromosome plans for translocations flow
through it, so the audit's "check every other `realise` call" resolves to that one. The clone argument
is deliberately left as `"T"` -- a normal cell has no clone of its own and the germline is identical on
every copy -- so the event set is the guard, which is what makes this the right place for it.

Pinned by `test_the_long_read_normal_is_realised_with_no_somatic_event` and
`test_the_normal_fraction_of_a_tumour_library_is_also_clean`.

The acceptance check the audit asked for is `catalog/accept_longread.py`, run by
`jobs/24_accept_longread.sbatch`. It does both halves: the normal's pooled alt fraction at designed
somatic sites must sit at sequencing-error level (ceiling 0.03, against an ONT per-base error of about
1.8 % and the 0.50 the defect produced), and the tumour's pooled fraction per tier must match
`expected_vaf_dna` within the same sampling-error bound `acceptance.py` uses. Both are needed: the
normal check alone passes a library that contains nothing, and the tumour check alone cannot separate a
correct mixture from a contaminated one.

**History confirmed.** The unguarded call is in `0a44310` (2026-10-03), so 20261012, 20261026, 20261028
and 20261102 all carry it. Their staged data was not re-examined.

### G2. chrX and chrY at full autosomal depth

Fixed by giving the clone model a real notion of what a locus starts from:
`CloneModel.base_at(chrom, pos, germline=)`. Full detail in `build-reference.md` §36.2. The short
version: a male gets one copy of non-PAR chrX and chrY, chrX's PARs keep two and chrY's get none,
because chrY's PARs are hard-masked to N in this reference (measured, N fraction 1.0000) and every PAR
read a real male gives comes back on chrX.

The audit asked for the PAR handling to be decided and written down; it is, in design §0 and §6.1 and
in the `PAR_GRCH38` docstring.

A truncal variant on a male's single X is the new tier **`T_hem`**, not `T_LOH`, with the expected VAF
that follows (the purity itself, 0.70 in ds-01, against 0.54 for a real LOH site). It is a label, not a
seventh grid axis; the grid now requires a diploid germline baseline.

Acceptance: `check_sex_chromosome_depth` in `acceptance.py`, gated on chrX so it runs once per dataset,
on both the tumour and the normal. chrX is asserted within 15 % of the expected ratio; chrY is asserted
one-sided, because its non-PAR sequence is ampliconic and a mapped depth well under half the autosome is
ordinary, while a depth *at* the autosome is the defect.

### G3. One expression profile for all eleven cell types

Fixed, and design §9 corrected -- it claimed profiles from the IPISRC044 SCG1 data that never existed
in the generator. The audit offered "give each type a profile as section 9 describes, or change section
9 to say cell types are labels only"; this does the first, with the second's honesty about provenance.

`catalog/resources/cell_type_profiles.json` holds curated marker panels: 14 gene programs, ~180 genes,
per-cell-type multipliers over the bulk tumour baseline. **Not fitted from measured single-cell data** --
the SCG1 data is on disk only as raw FASTQ, fitting it would need a Cell Ranger and clustering run that
is not in this repository, and the product would be one patient's TME expression, which D9 cannot
redistribute and a stranger could not reproduce. Design §9.1 states exactly what the panels do and do
not license.

Simulated per-10k levels before the rebuild, as a check on the fold values: tumour EPCAM 5.5 against
0.0-0.1 in every other type; CD8A 5.0 in CD8 T against 0.06 elsewhere; COL1A1 125.8 in CAF against 0.7;
PECAM1 10.9 in endothelial against 0.01; FOXP3 5.8 in Treg against 0.07.

Acceptance: `catalog/accept_single_cell.py`, with its own marker list rather than the resource's.
**Validated against the delivered 20261102 data, where it fails as it should**: EPCAM measured 10.7 to
14.3 per 10k in *every* cell type, with tumour at 11.5 -- not even the highest.

One real limitation surfaced while building the panel and is recorded rather than quietly fixed: the
RNA builder keeps `gene_type` `protein_coding` and `lncRNA` only, so immunoglobulin and T-cell-receptor
**constant** genes are not in the record set at all. B and plasma cells carry no immunoglobulin and T
cells no TRAC in the gene-expression libraries. Widening the filter would change every RNA arm's
content well beyond this audit, so it is listed in the resource under `excluded_not_in_transcript_set`
and in design §9.1 as an owner decision. The 10x TCR arm is unaffected.

---

## Truth bundle and design

### T1. Splice-causal SNVs now in `somatic.vcf.gz`

`make_truth_bundle.py` folds `splice_causal.tsv` into the VCF, flagged `SPLICE_CAUSAL` with `MECHANISM`
and `EXONINDEX`. `run_splice_causal.py` does not compute an expected VAF, so it is computed here from
the same clone model `cna.seg` is written from. Verified: 888 records for ds-01 and 889 for ds-02
against 873/874 before, 15 flagged in each, karyotypic order preserved.

### T2. ds-02 `T_LOH` was a measurement of the MHC

Both of the audit's options, because neither alone is sufficient.

The mechanism, confirmed: ds-02's only LOH region on chr1-6 was the 5 Mb MHC, against 137.7 Mb of
chr1-6 LOH in ds-01 (chr5q). `chr1to6_min_fraction` requires half of every tier on chr1-6, so the
chr1-6 half of ds-02's `T_LOH` picks could only come from the MHC. A cap alone would therefore have
traded a confounded tier for an absent one.

* **ds-02 gains a 4q LOH arm** (`cn: [2, 0]`), a recurrent event in basal-like breast cancer, large and
  gene-bearing, on chr1-6. This is a change to the dataset's architecture and is flagged as such: it is
  the item here an owner is most likely to want to revisit.
* **`placement.low_mappability_windows`** caps any named window at a share of one clonality tier, the
  MHC at 25 %. A candidate in a spent window goes to the back of the queue rather than out of it, so a
  quota can never leave a grid cell empty.

ds-01 needs no second region and is left alone; only 10 of its 93 `T_LOH` SNVs are in the MHC.

### T3. ds-02 `A1` is labelled, not raised

The audit offered raising the CCF or labelling the tier. **Labelled**, because raising it changes what
the dataset *is* and a benchmark wants a below-detection negative control; the defect was shipping one
unlabelled.

`detection_class` on every designed SNV, indel, fusion and SV, from `design.yaml` `detection:`
(reference depth 100x, the tumour WGS): `below_detection` at or under 3 expected ALT reads, `marginal`
to 8, else `detectable`. ds-02 `A1` at VAF 0.0155 is 1.55 ALT reads -> `below_detection`; ds-01 `A1` at
0.042 is 4.2 -> `marginal`. Carried into the VCF as `DETECT` and `EXPALT`.

**This remains an owner decision.** Raising ds-02's `A1` CCF is a one-line change to `design.yaml` and
forces the same rebuild the other stage-1 items already force, so it can still be taken at no extra
cost if the owner prefers a detectable tier to a labelled control.

### T4. HLA baseline TPM

**Superseded by the genome-wide fix in §37.1 of `build-reference.md`.** This item first shipped as a
per-gene override list naming class I, class II and TAP1/TAP2. Measuring the rest of the table showed
the same bias on every gene -- the per-transcript medians sum to 743,417 against the means' exact
1,000,000, because a median is not additive -- so `expression_statistic: mean` replaces the list and
the list is gone. The MHC numbers below are unchanged; they are simply no longer a special case.

Measured effect, gene-level:

| Gene | Before | After |
|---|---|---|
| HLA-A | 66.7 | 288.9 |
| HLA-B | 60.1 | 536.1 |
| HLA-C | 3.0 | 222.9 |
| HLA-DRA | 0.9 | 142.8 |
| HLA-DQB1 | 45.7 | 113.3 |

The audit asked to check class II for the same artefact: it is there, and worse -- HLA-DRA is
non-polymorphic at the protein level but its locus still loses reads, and 0.9 TPM for DRA in a tumour
with immune infiltrate is absent, not low.

**The adjacent observation that turned out to be the real finding.** The same bias depresses non-MHC
genes too, most visibly ACTB at 138.9 against a mean of 755.6. Following it up produced the
measurement above: the median baseline was 74 % of a transcriptome. EPCAM (304 against 333) and KRT8
(392 against 474) are the ordinary case where the two statistics agree, which is why only 14 % of genes
change expression tier when the statistic does.

### T5. Single-cell tumour fraction

Intended, and now stated. `single_cell.tumor_fraction` is declared per dataset in `design.yaml` at the
0.35 both datasets already used, with the reasoning in design §8: dissociation under-recovers
epithelial tumour cells against lymphocytes, so a 0.70-pure bulk and a 35 % tumour suspension describe
the same tumour. `composition_for(0.35)` is byte-identical to the shipped default, so **the cell roster
does not move** -- barcodes, cell types, clones and clonotypes are unchanged.

### T6. Host-virus chimeric RNA

`rna_assembly._host_chimera` emits one chimeric transcript per expressed integrated virus: 200 bp of
host sequence 5' of the integration site joined to the viral early region, which for HPV16 carries E6
and E7. It takes 35 % of the virus's designed TPM out of the per-CDS records rather than adding to
them, so total viral expression is unchanged and only its shape differs. Recorded in
`viral_integrations.tsv` as `chimeric_transcript`, `chimeric_host_flank_bp` and
`chimeric_tpm_fraction`, with the geometry shared through `junctions.CHIMERA_*` so the table and the
reads cannot describe different molecules.

The 200 bp leader is set by the 5' chemistry: `FIVE_PRIME_WINDOW` is 450 bp and R2 is 90 bp, so the
500 bp first chosen would have put the junction beyond the reach of 10x GEX, Kinnex single cell and ONT
single cell -- the chimera would have existed and been invisible in three of the four arms that should
show it.

### T7. The dropped fusion and SV

Two independent causes, both fixed.

* **The SV plan was 99 entries long before anything was attempted.** `round(25*5/9) + round(20*5/9) +
  3*round(15*5/9)` is 14+11+8+8+8 = 49 against a required 50. Replaced with a largest-remainder
  allocation, pinned by a test over several totals.
* **A fusion with no usable exon junction was lost rather than replaced.** The plan held exactly
  `n_total` partner pairs; it now carries spares, and both designers log a warning if they still fall
  short.

Design §6.2's "achieved" figures, which were stale, are corrected.

### T8. Depth choices -- not taken

Deliberately left alone, as the audit marks it optional.

* **Normal WGS at 30x** lets germline leak into Strelka2 somatic calls on LOH arms. 30x is a realistic
  normal depth and a benchmark that removes the condition stops testing a caller's handling of it. The
  truth bundle carries the germline VCF, so the 717 affected ds-01 calls are identifiable as germline by
  any scorer that uses it.
* **Long-read tumours at 30x** is the stated design (§3) and matches a real Revio or PromethION run.
  Raising it is a cost decision, not a defect.

Both would force a rebuild of the arms concerned and neither is a correctness problem, so they are left
for the owner rather than changed inside an audit response.

### The open question on splice truth

**Confirmed as a real inconsistency. Not a units problem, and not yet fixed.**

The cause is one line. `expressed_classes.py:327` draws `target_tumor_junction_tpm` as
`rng.uniform(5, 80)`, with no reference to the gene it belongs to, so it routinely lands above the
gene's own baseline: **23 of 30 splice events in IGI-SYN-SEQ-01 and 20 of 30 in IGI-SYN-SEQ-02**.
TSPYL2 is the clearest -- gene 8.91 TPM, junction target 62.54 TPM, seven times the gene.

What then happens in the reads is not the natural reading of either column. `add_splice_isoform` sets
the isoform's TPM to that target and declares `reconcile="redistribute"`, whose documented contract is
that "the designed record takes a share of the gene's existing budget, so the reference transcripts
scale down by that amount and the gene's total is unchanged". When the target exceeds the budget the
factor `(have - redistribute) / have` floors at zero: the gene's reference transcripts go to **zero**,
the isoform keeps its full abundance, and the gene's delivered total becomes the junction target --
7x its baseline for TSPYL2, with the wild-type isoform gone entirely. So the junction TPM IS delivered;
what is wrong is that the gene's total expression is inflated, the redistribute contract is silently
broken for two thirds of these events, and `gene_tpm` in the truth table describes neither the baseline
the gene was given nor the level the library carries.

**FIXED 2026-11-19.** The target is now a drawn fraction of the gene, 0.20 to 0.70, recorded beside it
as `junction_fraction_of_gene`, so an isoform switch moves expression within its gene as the
`redistribute` contract says. `reconcile_designed` additionally refuses to zero a gene: an over-budget
record is scaled into 95 % of the gene's expression and the build log names it, because a truth table
that overstates what the reads can carry is the failure this branch exists to remove. See
`build-reference.md` §37.5.

---

## LENS-side items

L1-L6 are not this repository and nothing here changes them. One is worth a note from this side:

**L1, the MHC.** The cap in T2 reduces how much of the designed catalog depends on that window, but it
does not make the window readable. Until the aligners run alt-aware, or against a primary-only
reference, chr6:28.5-33.5 Mb stays at about an eighth of its nominal depth and the designed MHC events
stay largely uncallable. The `low_mappability_windows` list is the right place to record any other
window found to have the same property.

---

## New findings from this work

Not in the audit; found while answering it. **All six are now fixed**, with the measurements and
reasoning in `docs/build-reference.md` §37 and 11 further regression tests.

1. **A single cell was sampling every clone's genome at once.** The builder emits a transcript record
   set per clone, each with that clone's edits in its sequence; the molecule pool selected across all
   of them, because the tuple's only clone marker is set for designed classes and empty for every
   reference transcript. On the delivered data the reference records carry clone shares NORMAL 0.309 /
   T 0.242 / A 0.194 / B 0.173 / A1 0.083, so **69 % of the molecules a NORMAL cell drew came from
   tumour-clone records** and carried somatic variants, and a clone-B cell drew clone A's sequences.
   Per-cell clone FRACTIONS were right throughout -- they come from copy-number dosage, which is why
   the audit found them correct and why this was invisible. Fixed: the tuple carries the record's
   clone, a cell samples only its own, and a tuple that cannot say is refused. (§37.3)
2. **Copy-number dosage was applied twice** in the single-cell path: the record's abundance already
   carries it and `_scale_for` multiplied by the per-haplotype copy ratio again. On IGI-SYN-SEQ-02's
   MYC amplicon the hap1 record holds 4.5x and was multiplied by a further 9x. Fixed. (§37.3)
3. **Designed transcripts were not clone-weighted.** A reference transcript carries `* w`, the clone's
   share of sequenced molecules; a designed one did not, so fusion CD74-ROS1 measured abundance 1.000
   in each of T, A, A1 and B -- four times its target against a reference gene's purity-weighted 0.70,
   and the two sides of `reconcile_designed` were in different units. Fixed. (§37.4)
4. **The expression baseline was not a transcriptome.** The per-transcript medians sum to 743,417
   against the means' exact 1,000,000, because a median is not additive. The MHC was the tail of that
   distribution rather than a separate problem, so the per-gene override T4 first shipped is replaced
   by `expression_statistic: mean`. 86 % of genes keep their expression tier. (§37.1)
5. **Immunoglobulin and TCR genes were absent from the transcriptome entirely** -- 4.4 % of a real one,
   including IGKC at 11,480 TPM. Fixed in `annotation.KEEP_TYPES`, with the cache now recording the
   gene types it was built with so the change cannot be silently ignored on a machine that already has
   one. The designer is untouched: the representative set is still 19,730 protein-coding transcripts.
   (§37.2)
6. **Two validator defects, one hiding the other.** `validate_catalog.py` read D12's `withheld`
   placeholder as sequence and failed all 874 ds-02 rows; underneath that, it asserted ALT at a fixed
   offset 20 of a window that is a HAPLOTYPE, so a germline indel upstream shifts it and
   `IGI-SYN-SEQ-01-IND-0155` at offset 19 was reported as a defect while nothing was really asserted
   about the other 872. The offset is now computed, verified against the window produced, recorded as
   `window_variant_offset`, and read from the row. (§37.6)
4. **`validate_catalog.py` could not be run on IGI-SYN-SEQ-02 at all, and this was fixed.** Owner
   decision D12 withholds reconstructed haplotype windows for an unconsented baseline, and the designer
   writes the literal string `withheld` in their place. The validator read that as sequence and failed
   all 874 rows on two checks, so the one dataset whose baseline most needs checking produced a wall of
   failures that were correct behaviour -- and any real failure among them would have been invisible.
   It now skips withheld windows, **reports how many it skipped**, and says plainly when it has
   asserted nothing. ds-02 passes; ds-01 is down to the one genuine row below.
5. **One IGI-SYN-SEQ-01 row has its diff-card window off by one.** `IGI-SYN-SEQ-01-IND-0155`
   (chr7:100,826,981, a 12 bp in-frame deletion) carries its REF at offset 19 of `wt_hap_window`
   instead of the 20 the card convention fixes. The cause is the one `place()` already documents: the
   emitted `pos`/`ref`/`alt` are left-aligned for VCF comparability while the window is built around
   the designer's own un-normalised coordinate, and for this event left-alignment moved the position by
   one. **The reads are not affected** -- they are built from `pos`/`ref`/`alt`, which are correct, and
   the window's own length check passes -- so this is a diff-card presentation defect, not a truth
   defect. Left as a reported finding rather than fixed: the honest repairs are to build the card from
   the normalised coordinate or to drop the fixed-offset convention, and both are changes to how every
   card is rendered. All of this predates the audit.
