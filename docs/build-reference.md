# IGI-SYN-SEQ build reference

How each deliverable is actually produced, so that one aspect can be corrected without rebuilding
everything. For *why* a choice was made see `IGI-SYN-SEQ-design.md` (specification) and
`catalog-design-notes.md` (design rationale and measurements). This document is the operational map:
which code runs, what it reads, what it writes, what it costs, and what to edit to change a given
behaviour.

Two things to know before using it:

- **The build is sbatch arrays over Python drivers, not Nextflow.** Section 13 of the design
  specification describes a Nextflow DSL2 pipeline. That is the intended end state; it does not exist.
  What produced the current release is `catalog/run_*.py` launched by the job scripts in `jobs/`, whose
  `README.md` gives the run order. Where the two disagree, this document is correct.
- **Stages are independently re-runnable and that is the point.** Every stage writes a file and the
  next stage reads it. Changing a read simulator does not re-run netMHCpan; changing the catalog does
  not re-measure a quality profile. The dependency table in §7 says what a given edit forces.

## 1. The fifteen sample types

Per dataset (`IGI-SYN-SEQ-01` from HG002, `IGI-SYN-SEQ-02` from IPISRC044). "Built" means release-scale
reads exist; "accepted" means a release-scale acceptance stage ran over them and passed. The two are
deliberately separate columns, because for most sample types only the first is true. Status verified
against the release tree on 2026-10-12, not from memory -- every row below has full-release files for
both datasets, built 2026-10-09/10.

| # | Sample | Builder | Built | Accepted |
|---|---|---|---|---|
| 1 | tumor WES 150x | `run_wes.py` | **yes** | 44/44 (`14_accept`) |
| 2 | normal WES 100x | `run_wes.py` | **yes** | never examined -- see §24 |
| 3 | tumor bulk RNA 80M pairs | `run_rna.py` | **yes** | 5/5 (`15_accept_rna`) |
| 4 | tumor bulk WGS 30x Illumina | `run_wgs.py` | **yes** | 40/40 (`22_accept_wgs`) |
| 5 | normal bulk WGS 30x Illumina | `run_wgs.py` | **yes**, FASTQs only | not aligned, so never examined |
| 6 | tumor WGS 30x PacBio HiFi | `run_pacbio_wgs.py` | **yes** | no acceptance stage |
| 7 | normal WGS 30x PacBio HiFi | `run_pacbio_wgs.py` | **yes** | no acceptance stage |
| 8 | tumor Kinnex bulk RNA | `run_kinnex_bulk.py` | **yes** | consumer preflight only |
| 9 | tumor Kinnex scRNA (10x 5' v2) | `run_kinnex_sc.py` | **yes** | consumer preflight only |
| 10 | tumor 10x 5' GEX | `run_tenx_gex.py` | **yes** | Cell Ranger count only |
| 11 | tumor 10x 5' TCR | `run_tenx_tcr.py` | **yes** | Cell Ranger vdj only -- see §25 |
| 12 | tumor ONT scRNA | `run_ont.py --assay sc_rna` | **yes** | no acceptance stage |
| 13 | tumor ONT bulk RNA | `run_ont.py --assay bulk_rna` | **yes** | no acceptance stage |
| 14 | tumor ONT WGS | `run_ont.py --assay wgs` | **yes** | no acceptance stage |
| 15 | normal ONT WGS | `run_ont.py --assay wgs` | **yes** | no acceptance stage |

The "Accepted" column is the honest picture of coverage, and it is thin. **Three** of fifteen sample
types have passed a release-scale acceptance stage (1, 3, 4); two more are built but never opened
(2, 5); the remaining **ten** have no acceptance stage, and four of those (8-11) have only a weaker
consumer-side check. The counts here previously read "eleven" and "two", which leaves two accepted
rather than the three the table shows -- found on 2026-10-14 while building the dataset infographic
from this table, which is the kind of error a second reader of the same numbers catches. That is the gap §24 came out of --
a defect in four ds-02 normal libraries survived because nothing in the suite ever looked at a normal
library.

Earlier counts of "thirteen" and "fourteen" in the channel log were wrong; 15 is the count after the
2026-10-01 decisions to add Illumina bulk WGS and to mirror the four PacBio sample types in ONT. The
design specification's §3 table lists 12 and predates the ONT bulk RNA and ONT WGS decisions.

Samples 9–12 share one per-cell roster, so a barcode means the same cell in all four. That coupling
lives in `cells.py`/`molecules.py` and is described in §5.

## 2. Configuration: three files, three different jobs

| File | Tracked | Holds | Change it to |
|---|---|---|---|
| `catalog/design.yaml` | yes | what the datasets *are*: clone trees, purity, CNAs, event counts per tier, hotspot list, HLA haplotypes, seed | change the biology or the catalog size |
| `config/sites/unc-lccc.paths.yaml` | yes | where inputs live *and* every measured simulator constant | move to another site, or recalibrate a simulator |
| `catalog/paths.example.yaml` | yes | the same keys with placeholder values, as the documented contract | add a new input key |

Site files contain absolute paths, which is why they are per-site and why no other tracked file may
contain one. A new site copies `paths.example.yaml`; `validate_catalog.py` fails on a missing key
rather than silently defaulting.

Keys read by each driver, extracted from the code rather than from memory:

| Driver | `design.yaml` keys | `paths.yaml` keys |
|---|---|---|
| `igi_catalog.designer` | `baseline` `clones` `hla` `sex` `seed` `tiers` `counts` `hotspots` | `gtf` `annotation_cache` `reference_fasta` `expression_tsv` `expression_tsv_normal` `germline_vcf` `exome_bed` `rmsk_bed` `segdups_bed` `netmhcpan_cmd` `netmhcpan_threads` `erv_loci` `erv_all_loci` `cta_gene_list` `pan_normal_quant` `arms_bed` |
| `run_background.py` | `background_mut_per_mb` `signatures` `clones` `sex` | as designer, plus the COSMIC subset |
| `run_germline_spikein.py` | `baseline` `sex` `cna` | `germline_vcf` `germline_vcf_baseline` |
| `run_splice_causal.py` | — | `reference_fasta` |
| `run_wes.py` | `purity` `clones` | `art_cmd` `exome_bed` `gc_bias_curve` `art_profile_r1` `art_profile_r2` `viral_fasta` `reference_fasta` |
| `run_wgs.py` | `purity` `clones` | `art_cmd` `art_profile_r1` `art_profile_r2` `viral_fasta` `reference_fasta` |
| `run_rna.py` | `purity` `clones` | `art_cmd` `viral_fasta` `reference_fasta` `expression_tsv` `expression_tsv_normal` |
| `run_pacbio_wgs.py` | `purity` `clones` | `badread_cmd` `samtools_cmd` `pacbio_length_mean` `pacbio_length_sd` `pacbio_identity` `pacbio_error_model` `pacbio_qscore_model` `pacbio_chunk_bp` `pacbio_chunk_timeout_s` |

## 3. Stage 1 — the catalog

`python3 -m igi_catalog.designer --design design.yaml --paths <site> --dataset <D> --out output/`
(`jobs/01_catalog.sbatch`, array 1-2, 24 cores / 64 GB / ~1 h per dataset, dominated by netMHCpan.)

Writes to `catalog/output/`, all tracked, all deterministic given `seed`:

| File | Content |
|---|---|
| `<D>.snv_indel.tsv` | designed SNVs and indels with clonality / expression / binding / context tiers |
| `<D>.snv_indel.summary.json` | the grid fill report: which (clonality x expression x binding) cells were satisfiable |
| `<D>.fusions.tsv`, `.svs.tsv`, `.viruses.tsv`, `.expressed.tsv`, `.hla_loh.tsv` | the other antigen classes |
| `<D>.splice_causal.tsv` | splice-altering variants; a *genomic* edit, so read builders take it via `--extra-events` |
| `<D>.germline_spikein.tsv` | designed germline alleles, from `run_germline_spikein.py` |
| `<D>.background.tsv` | passenger mutations, from `run_background.py` |
| `*.diffcards.txt` | per-event debugging cards |

The three auxiliary drivers exist separately because they are expensive and orthogonal: the background
model is a whole-genome signature draw (~2 min, 2,926 mutations at 1.0 mut/Mb), the germline spike-in
rewrites a VCF, and the splice designer needs only the genome. Re-running the designer does not re-run
them, so **a designer change requires re-running `run_background.py` only if the reserved-position set
changes** — the background model reserves designed positions so the two never collide.

Binding is netMHCpan `%rank_EL` over the patient's own alleles, and HLA loss is applied twice: a
`by_binding_tier` before loss and `by_binding_tier_retained` after. For `IGI-SYN-SEQ-02`, 36 events
have their best allele on the lost haplotype and 22 change tier as a result. Anything that reads a
binding tier must say which of the two it means.

## 4. Stages 2-4 — short-read builders

`run_wes.py` and `run_wgs.py` share `pipeline.py`; `run_rna.py` uses `rna.py`. All three follow the
same shape and it is worth stating once:

1. Build the clone/haplotype set from `clones.py` (`excl` exclusive fractions, `cn()` per region,
   pre- vs post-CNA event timing).
2. For each target region, rebuild the sequence per (clone, haplotype) that retains it, in **reference
   coordinates** — `genome_build.haplotype_sequence()` applies germline, designed, background and extra
   events to a fresh window rather than mapping positions through indels. This is why allele fractions
   come out right by construction instead of being corrected afterwards.
3. Group identical requests into *sources*, keyed `(src, hap, kind, pid, gc_bin)`, write one FASTA per
   source, and give ART a per-source depth equal to the clone's molecule share times haplotype copy
   number times GC factor.
4. Shuffle and rename (`readnames.py`) into instrument-style names, emitting a read map that ties every
   read back to its source record.

**Regions.** WES uses capture intervals from `exome_bed` plus off-target bands
(`pipeline.off_target_bands()`, design §10.1). WGS uses `whole_chromosome()` in 5 Mb windows with a
flat `GcBias(None)` — the GC curve is *capture efficiency* and does not apply without a capture.

**Read names must not collide across the 96 independent array tasks.** Two mechanisms, both needed:
`NAME_SPACE_STRIDE = 4_000_000_000` offsets the read index by chromosome ordinal, and the record id
carries a per-chromosome `record_prefix`. The second was added after the first release: without it
record ids restarted at 1 on every chromosome and 667,090 of 1,000,832 were duplicated — and the
integrity check passed anyway, because it was checking that names resolve, not that they are unique.
`jobs/11_merge.sbatch` now proves uniqueness by sorting, and fails the job if it does not hold.

**Cost.** WES at release scale: 96 tasks, 8 cores / 48 GB, under 16 h wall; 215M read pairs total.
RNA: 2 tasks, 16 cores / **320 GB**, 6h31m and 6h45m, 76.5M pairs each. The RNA memory is high because
`--min-tpm 0.01` keeps roughly three times the records that the 0.5 default would.

**`--min-tpm` is a benchmark-correctness parameter, not a performance knob.** LENS filters expression at
`-p 50 --exclude-zeros`, the median of the sample's own non-zero TPM, so truncating the low tail raises
that bar and shifts every downstream expression threshold. A 0.5 floor puts p50 at 0.895 against a real
0.115 (7.8x inflated); 0.01 puts it at 0.168 (1.5x). The floor is set so truncation comes from
sequencing depth, not from the generator.

## 5. Single-cell coupling (unbuilt, designed)

`cells.py` builds the roster: `power_law_sizes()` solves the exponent numerically for a target top-10
clone share, and the tumour split is derived from `clones.excl` with a hard check that the exclusive
fractions sum to 1. It does **not** read clone fractions from prose — an earlier version hardcoded them
and silently disagreed with `design.yaml`.

`molecules.py` builds one pool of (cell, transcript, UMI) molecules, abundance scaled by the clone's
copy number at that locus; `_scale_for()` returns 0 for transcripts of non-descendant clones and for
zero-copy haplotypes. Kinnex sc, 10x GEX, 10x TCR and ONT scRNA each sample that one pool
independently, which is what makes a barcode mean the same cell in all four.

## 6. Long-read builders

### 6.1 Kinnex bulk RNA (MAS-seq 8-mer)

A Kinnex library ligates several full-length cDNAs into one long molecule separated by known adapters and
sequences that as a single HiFi read; `skera split` cuts it back into segments. So the builder constructs
*arrays*, not segments, and hands the splitting to the real skera -- segmenting it ourselves would make the
pre-skera BAM pointless, since the reason to ship it is that skera's own output is reproduced.

    transcript records (shared with bulk RNA via rna_assembly.assemble)
      -> molecules sampled by abundance x size selection
      -> arrays A0 S0 A1 S1 ... S7 A8, forward frame only
      -> badread, one full-length read per array
      -> pre-skera BAM with zm/np/rq  ->  real `skera split`  ->  segmented BAM

Each link was tested rather than assumed:

| Assumption | Test | Result |
|---|---|---|
| badread emits a whole short reference as one read | 30 synthetic arrays | all 32 reads started at 0 and ran to the end |
| skera accepts a synthetic BAM | `samtools import` output | **fails**: "Bam record missing the read quality tag". `pacbio_bam.py` writes `zm`/`np`/`rq` |
| skera recovers what was built | 22 arrays | 22/22 segment counts exact, 153/159 lengths within 2 % |
| the adapter set is in one frame | build all-forward, ask skera | coherent ascending/descending runs per ZMW |

**The adapter set was recovered from real data**, not transcribed from a kit document, which also guarantees
the simulated arrays are segmentable by the same skera that produced the reference set. skera writes a
MessagePack `ds` tag on every segment carrying each adapter's label and observed sequence;
`jobs/measure/fit_mas_adapters.py` decodes it. The tags also give the grammar, and one of them does not mean
what it looks like: `dl` is the **left adapter index**, not a segment count, and `di` is the segment index.

Two modelling decisions matter more than they look:

1. **Molecules are sampled by abundance alone, not abundance x length.** Kinnex yields one read per molecule
   and TPM is already length-normalised. On the release manifest the two weights give mean cDNA lengths of
   1,788 bp and 4,197 bp, a 2.3x error in which transcripts dominate the library.
2. **Size selection is fitted and it is doing heavy lifting.** Even with the right weight the molecules run
   short against real segments (p10 498 bp against 1,355), so
   `jobs/measure/fit_kinnex_size_selection.py` fits an efficiency per length bin, normalised to an
   abundance-weighted mean of 1. The corrections reach 50x suppression at 500-750 bp, and they are not pure
   chemistry: the real segments are HG002 and the molecules come from a TCGA-BRCA basal baseline, so the
   ratio also carries a transcriptome difference and the low-abundance short tail a 0.01 TPM floor keeps.
   Checking that the corrected density matches the real one is an identity, not a validation.

Orientation is supplied by badread choosing a strand per read, so arrays are built in the forward frame
only. Randomising it in both places was a real bug: arrays built with the array-level flip disabled still
came back from skera 60 % reverse.

**Validated on chr21** (40,000 molecules, 5,791 arrays, 7m53s): the whole chain ran and the output matches
real Kinnex on every statistic that was not an input.

| | simulated | real |
|---|---|---|
| segment length mean / sd | 2,263 / 900 | 2,223 / 935 |
| median / p90 | 1,854 / 3,283 | 1,974 / 3,374 |
| reverse-oriented segments | 50.8 % | 52.5 % |
| complete 8-segment arrays | 74.6 % | 77.1 % |
| mean segments per array | 6.882 | 6.908 |

The length agreement is the validation the size-selection curve needed, since the identity check could not
provide one: without the curve the molecules would average 1,788 bp against a real 2,223.

Two residual notes. The p10 comes out at 1,637 bp against a real 1,355, so the curve slightly over-corrects
the short end. And of 38,903 segments, **none of the 33,728 in complete arrays violate the adapter grammar**;
530 of the 5,175 in incomplete arrays do, which is expected rather than a defect -- an array that lost a
middle segment does not follow `dl = k - di` any more than it follows `dl = di`.

The fill passes behaved as predicted to within a few tenths of a percent: 36.94 %, 13.73 % and 4.96 % of
arrays still missing after each pass against a predicted 36.8 %, 13.5 % and 5.0 %, leaving 2.09 % never
sequenced, whose molecules the array map records as such.

### 6.3 Kinnex single-cell RNA (MAS 16-mer, 10x 5' v2)

Same array machinery as bulk, with the molecules being 10x 5' v2 cDNAs drawn from the shared per-cell pool
so a barcode and UMI mean the same molecule here as in 10x gene expression, 10x TCR and ONT single cell.

**The 10x segment architecture was recovered from the real arrays**, not from a kit document, by orienting
segments against the barcode whitelist and taking a column-wise consensus. 96.1 % of real segments carry a
whitelist barcode at offset 22 and the layout that follows is exact:

| offset | content | evidence |
|---|---|---|
| 0-22 | `CTACACGACGCTCTTCCGATCT` TruSeq R1 primer | 100 % column agreement |
| 22-38 | 16 bp cell barcode | in the whitelist |
| 38-48 | 10 bp UMI | 27 % agreement, i.e. random |
| 48-61 | `TTTCTTATATGGG` 10x 5' v2 TSO | found at offset 48 = 22+16+10 in 96.8 % |
| 61.. | cDNA, then polyA (median 29 bp), then `GTACTCTGCGTTGATACCACTGCTT` | modal 25 bp tail |

**Sixteen cDNAs per array, and how I got it wrong first.** A real array read carries a median of 16 TSOs
(mean 15.1, p90 16) over 17,092 bp, against a single-cDNA median of 952 bp. That is direct and settles it.

I first concluded the array was an 8-mer and edited the design specification to say so. The evidence for
that was real but insufficient: all nine bulk adapters appear about once per read, and 83 % of the segments
skera returns carry exactly one TSO, one R1 primer and one barcode. What I missed is that 12 % of skera's
output is whole un-segmented arrays averaging **8.64 TSOs** -- the other eight cDNAs were in there. A base
check would have caught it earlier: skera's segments cover 96 % of the read bases, so 7.6 segments per read
at a 952 bp median cannot be the whole story. My first attempt at that check used a 2,000-read file against
a 3,093-read skera run and so reported an impossible 148 %, which I took as a measurement artifact instead
of pursuing.

**The adapter layout is not resolved, and that is this assay's open item.** Nine adapters are identified and
no tenth is detectable: inside the un-segmented blocks every high-multiplicity motif is per-cDNA 10x
structure -- the R1 primer, the TSO, the polyA-SMART junction at about six copies per block -- rather than a
distinct array adapter. Nine adapters cannot bracket sixteen segments, so some cDNA boundaries must be
adapter-free, joined where one cDNA's SMART primer meets the next one's R1 primer. `MasArrays.build_sc`
therefore brackets the first eight boundaries with the known adapters and joins the rest directly, which
**reproduces what skera demonstrably does to the real data** -- about six clean single-cDNA segments per read
plus one large block -- rather than asserting a chemistry. Built arrays come out at 16,924-18,122 bp against
a real 17,092. Substituting the true MAS-16 adapter list, from PacBio or from any reference segmented BAM
for the single-cell kit, would remove the assumption.

**Single-cell size selection is fitted separately** (`kinnex_sc_size_selection.json`), because the 10x cDNA
distribution differs sharply from bulk: median 952 bp against 1,974, mean 1,072 against 2,223, max 4,876.
The curve is fitted only on segments carrying exactly one TSO and one R1 primer. Fitting it on skera's raw
output instead put 12 % of density at 7-15 kb and demanded a 6x boost there, which would have reproduced the
un-segmented-array artifact as though it were biology.

**Validated against the real single-cell arrays**, on the metrics that were not inputs:

| | synthetic | real |
|---|---|---|
| segments per read (skera) | 7.93 | 7.607 |
| mean segment length | 2,276 | 2,155 |
| full arrays (skera) | 96.3 % | 92.5 % |
| single-cDNA fraction | 76.7 % | 81.6 % |
| single-cDNA median / mean length | 1,036 / 1,140 | 952 / 1,072 |
| whitelist barcode at offset 22 | 93.3 % | 96.1 % |

That last row was 0.0 % on the first attempt, and it is the one worth remembering. A 1-2 bp random spacer
inserted at every adapter boundary shifted each segment's contents by 1-2 bp, so the barcode sat at 23 or 24
and a tool indexing it at a fixed offset would have found nothing -- while 89 % of the barcodes were present
and correct, so every other check passed. skera reports that spacer, but at array ENDS; it does not belong at
interior boundaries. The residual 23-25 offsets after the fix are HiFi indels shifting the frame, 21 segments
of 971.

**Captured molecule sets nest across assays rather than overlapping partially.** `mean_molecules` is
molecules *captured*, so it is legitimately assay-specific -- 10x gene expression uses 8,000 per cell and
Kinnex single cell 10,600, the latter set so that a 12 M post-skera segment target is reachable. Because
both draw from one RNG stream keyed on the barcode, the smaller capture is an exact prefix of the larger:
verified at 100 % overlap, with the 8,000-molecule set a strict subset of the 10,600-molecule set.

That is a simplification, and in the generous direction. Two independent library preps of the same cell
would overlap partially, not nest; perfect nesting maximises cross-assay agreement, which is what a truth
set wants but is not what two real captures do. A consumer comparing UMI counts per cell between the two
assays will see a systematic difference that is capture depth rather than biology.

**A defect fixed in the shared machinery.** `MoleculePool.draw` drew from one pool-wide random stream, so the
molecules a cell received depended on how many cells had been drawn before it. Gene expression and Kinnex
asking for the same cell got different molecules, and drawing the same cell twice from one pool did not even
agree with itself -- the exact opposite of the cross-assay consistency the module exists to provide. It is
now seeded per barcode and is a pure function of the cell, verified across call orders.

### 6.2 PacBio HiFi WGS

`run_pacbio_wgs.py`. Shape:

1. `rearrange.py` produces the derived chromosome per clone/haplotype, including SVs.
2. `split_fasta()` chunks it at `pacbio_chunk_bp` (20 Mb).
3. A `ThreadPoolExecutor` runs Badread over the chunks, 8 concurrent, each with
   `pacbio_chunk_timeout_s` and up to 3 retries.
4. Chunks are combined newline-safely with a framing assertion, then converted to a `hifi_reads` BAM.

Four lessons are baked into that list and each cost real time:

- A blocking `subprocess.run` loop managed 5 chunks/hour. The thread pool does ~98/hour.
- Piping Badread to `gzip` deadlocked, leaving six shells at 0% CPU holding executor slots. The gzip
  was removed (the output is converted to BAM anyway) and the timeout added so a hang cannot be silent.
- `cat` over chunks is not newline-safe: 6 of 54 chunk FASTQs lacked a trailing newline and
  concatenation merged records. Hence the explicit framing assertion.
- Running this on the login node alongside other work dropped throughput 18x. It runs under sbatch.

**Badread's flags do not mean what they appear to.** Realized identity is offset from the requested
value by **+0.43 points for PacBio and −0.22 for ONT cDNA** — not a constant, so each model is
calibrated separately against real reads and the calibrated value is what `paths.yaml` stores.
`ERRHMM-ONT-HQ` measured marginally *worse* than plain `nanopore2023`. pbsim3 was rejected: its
`--accuracy-mean` is ignored, both methods returning 0.964 regardless.

## 7. Measured constants: provenance and re-measurement

Everything below is fitted from real data. Each row says what to re-run to change it.

| Constant(s) | Value | Measured from | Re-measure with |
|---|---|---|---|
| `art_profile_r1/r2` | 4-level Q3/Q13/Q25/Q41 | 4M pairs, IPISRC044 blood-normal WGS, NovaSeq X LH00499, 150 cycles | `jobs/measure/art_profile.sbatch` |
| `gc_bias_curve` | 0.40 at 30-35% GC to 1.25 at 60-65%, mean-1 normalised | 161,618 capture intervals, IPISRC044 WES normal | `jobs/measure/gc_bias.sbatch`, which calls `fit_gc_bias.py` |
| `pacbio_length_mean/sd` | 16689 / 4593 | 200k reads, HG002 Revio HiFi | `jobs/measure/longread_measure.sbatch` |
| *realised* `sd` | ~4,870 | measured across 29 release chromosomes | see the note below |
| `pacbio_identity` | `99.4,99.8,0.5` (targets 0.99823) | same | same job, then apply the +0.43 offset |
| `kinnex_segment_length_mean/sd` | 2224 / 933 | 200k post-skera segmented reads | same job |
| `ont_identity` | request `98.41` for a 0.9822 target | IPISRC044 R10.4.1 SUP scRNA, 2025-07-17 | `measure_longread.py`; the ONT cDNA model runs ~0.19 points low |
| `ont_length_mean/sd` | 910 / 461 | same | **applies to ONT scRNA only; see the caveat below** |
| `ont_wgs_length_mean/sd`, `..._identity_target` | 19117 / 15530, 0.98676 | ONT open-data `giab_2025.01/basecalling/sup/HG002/PAW70337` | `measure_longread.py`; the BAM is remote, see `ont_wgs_bam` |
| expression baseline | per-transcript median TPM | 191 TCGA-BRCA basal-like tumours, UCSC Xena Toil recompute | not yet tracked; the original job is in scratch |
| `background_mut_per_mb`, `signatures` | 1.0 mut/Mb; SBS3 0.6 / SBS1 0.15 / SBS5 0.15 / SBS13 0.1 | COSMIC v3.4, TNBC-typical | edit `design.yaml` |

Two notes on these:

- The ART profile comes from WGS, not WES, because IPISRC044 has no 150 bp exome (BostonGene exomes are
  101 bp normal / 140 bp tumour). A per-cycle quality profile is a property of the run, not the capture,
  and capture is modelled separately by the GC curve.
- GIAB's own HG002 ONT is all R9.4-era (2D reads from 2016, Guppy v2/v3) and unusable as an R10.4.1
  target, which is why the ONT WGS parameters come from ONT's open-data bucket instead.
- `ont_wgs_length_sd` ≈ `mean` with a long tail. **Verified**: Badread reproduces it. At a requested
  19,117/15,530 the realised distribution is mean 18,554 and sd 15,378 -- within 2.9 % and 1.0 % -- with a
  median of 14,134, a p90 of 38,554 and a maximum of 129,812, which is the shape real ONT gives. The gamma
  length model therefore handles sd ≈ mean, which had been the open risk for this assay.
- **ONT RNA read length is set by the molecule, not by a parameter, and only the single-cell target is
  measured.** For the ONT RNA assays one molecule is one read, so the read-length distribution comes from
  the transcript and the size-selection curve rather than from `ont_length_mean`. Against the real
  IPISRC044 ONT scRNA median of 910 bp, the simulated single-cell reads come out at 1,129 bp -- 24 % long,
  because the size curve is fitted on Kinnex single cell rather than on ONT. The bulk ONT arm has **no real
  reference at all**: the only IPISRC044 ONT data is single cell, so bulk uses the Kinnex bulk size curve as
  the best available proxy and comes out at 2,216 bp against nothing to compare it with. Neither figure
  should be quoted as validated; obtaining real ONT bulk cDNA would settle it.
- ONT genomic identity is calibrated like PacBio's and in the opposite direction: Badread's realised value
  runs about **0.49 points below** the request (98.409 for a requested 98.9), against PacBio's +0.43 above.
  `ont_wgs_identity` is therefore 99.17 to land on the measured 0.98676. Three models, three different
  offsets, none of them the flag's face value.
- **Badread's realised length spread runs about 6 % wide.** Across 29 release chromosomes the mean read
  length is 16,768 bp against a target 16,689 (+0.5 %) and the accuracy 0.99830 against 0.99823, both well
  within tolerance -- **but that accuracy is derived from the quality strings, not from an alignment, and
  the two differ by 5.4x.** Measured against the reference on reads simulated from it, the true accuracy is
  0.99089 (error 9.11e-03/bp) while the quality strings claim 0.99833 (1.67e-03/bp). Real HiFi is
  1.77e-03/bp, so the delivered reads carry about 5.1x the error rate of real HiFi. `pacbio_identity` is a
  mean request of 99.4 % and the reads deliver on it; the request was tuned until the quality-derived number
  matched real, which drove the wrong quantity to agreement. See CHANNEL.md [23].
  inside tolerance, but the standard deviation is consistently 4,870 against 4,593. It is a systematic
  property of Badread's gamma length model rather than sampling noise -- every one of the 29 chromosomes is
  high, across both datasets and both libraries -- so a caller that is sensitive to the read-length tail
  will see a slightly broader distribution than a real Revio run gives. Correcting it would mean narrowing
  the requested `pacbio_length_sd` below the measured value, which trades a documented bias for an
  undocumented one; it is left as a recorded characteristic.
- `fit_gc_bias.py` reproduces the committed `ipisrc044_wes_gc_bias.json` exactly from the saved
  `bedcov.txt`, all 15 bins and both the factors and the captured-base shares. Before it was written the
  curve was a one-off computation with no script, so it could not be re-derived or corrected.

## 8. What to change, and what it forces

| To change | Edit | Then re-run | Cost |
|---|---|---|---|
| clone tree, purity, CNAs | `design.yaml` `clones`/`purity`/`cna` | designer, background, **all read builders** | full rebuild |
| event counts or tier grid | `design.yaml` `counts`/`tiers` | designer, then all read builders | full rebuild |
| a hotspot / flagpost | `design.yaml` `hotspots` | designer, then all read builders | full rebuild |
| passenger rate or signature mix | `design.yaml` `background_*`/`signatures` | `run_background.py`, then read builders | ~2 min + rebuild |
| HLA alleles or which haplotype is lost | `design.yaml` `hla` | designer (re-scores binding), then read builders | full rebuild |
| Illumina quality model | `art_profile_r1/r2` | affected read builders only | per-assay |
| capture GC behaviour | `gc_bias_curve` | `run_wes.py` only | WES only |
| exome target set | `exome_bed` | designer (context annotation) and `run_wes.py` | WES + catalog |
| WES or WGS depth | `--depth` in the job script | that builder only | per-assay |
| RNA depth or expression floor | `--pairs` / `--min-tpm` | `run_rna.py` only | RNA only |
| long-read length or identity | `pacbio_*` / `ont_*` in site paths | that long-read builder only | per-assay |
| long-read chunking or timeout | `pacbio_chunk_bp` / `_timeout_s` | that builder; output is unchanged | per-assay |
| read-name style | `readnames.py` | affected builders **and** `release_merge` uniqueness check | per-assay |

The column that matters is the third. Only four kinds of edit force a full rebuild, and all four are
changes to what the datasets *are*. Everything about how they are *sequenced* is per-assay.

## 9. Validation

`acceptance.py` runs per chromosome against an aligned BAM and the truth bundle; `class_presence.py`
checks that every designed antigen class produced reads.

Current state: **44/44 on both datasets, zero failures** — 40 per-chromosome checks (ten chromosomes x
four) plus four read-level checks. Re-established after fixing defects 12 and 13, and worth stating plainly
that the earlier reported figure was not fully earned: the junction checks in it were comparing a merged
library's 87 events against a per-chromosome expectation of 3, under the wrong seed. With correct per-chromosome
seeds all eighteen junction checks pass on exact equality, and all four of the failures the fix exposed
were the checker's seed rather than the generator -- in each case the expected set under the build's own
seed matches what was placed exactly.

The read-level checks: no duplicate names in 400,000 sampled, no name carrying truth information, every one
of 68.1 M and 68.2 M reads tracing to a source record, and 78.2 % on target, matching an independent 78.0 %
prediction. Alongside: 4/4 alignments at 99.99 % mapped, RNA truth-vs-realised correlation 0.994, and every
designed record of all six classes represented (fusion 39/39, erv 102/102, splice 132/132, cta 69/69,
virus 9/9). The three headline LOH events verified at 0.897/0.980 (TP53 17p), 0.859/0.925 (BRCA1 17q) and
0.700/0.725 (RB1 13q).

Fourteen defects have been found in the acceptance suite itself, four of them visible only at release
scale. They are listed in `catalog-design-notes.md` §14. The pattern worth carrying forward: **six of the
fourteen were checks that passed on data that was wrong.** An interval-count floor of 20 skipped an
11-interval amplicon; a depth baseline required the same chromosome, which chr13p and chr17 cannot
satisfy; a baseline neutrality probe tested only a window midpoint and crossed into LOH; the read-map
integrity check verified resolution rather than uniqueness; and the junction check compared a merged
library's 87 events against 3 expected on one chromosome with `>=`, which hid a seed mismatch that had
made the expected and placed sets completely disjoint. When adding a check, state what it would fail on,
then confirm that it does.

The two assays validated only on chr21 were each checked against their real-data target rather than
against themselves:

| Assay | Measured | Target | Source of target |
|---|---|---|---|
| PacBio HiFi | length 16,788 sd 4,916, accuracy 0.99830 (Q27.7) | 16,689 sd 4,593, 0.99823 (Q27.5) | HG002 Revio HiFi |
| Illumina WGS | 3,703,101 pairs, 0.974 of callable-base expectation | — | chr21 is 18.6 % N |

The WGS figure is the one to be careful with: measured against raw chromosome length it looks like a 21 %
shortfall, and it is not one. 8,671,409 of chr21's 46,709,983 bases are N, and yield follows callable
bases. The remaining 2.6 % is ART declining reads near N runs and window edges. Judge any WGS yield
against callable bases.

**Short-read WGS has an acceptance arm** (`acceptance.py --assay wgs`, run by `jobs/22_accept_wgs.sbatch`).
It measures depth over the reference's non-N runs instead of capture intervals, does not apply the GC curve,
and requires every designed breakpoint on the chromosome to be placed, which is stricter than the exome's
test. It has not been run at release scale because there is no release-scale WGS yet. **The long-read assays
still have no acceptance arm**, which is now the largest open gap.

## 10. Open items


- 10x 5' GEX and TCR builders; ONT scRNA, bulk RNA and WGS builders.
- ONT WGS identity calibration, and verification that Badread's length model handles sd ~ mean with a
  551 kb tail (§7).
- Release-scale runs of Illumina WGS and PacBio HiFi; both are validated only on chr21.
- Whether tumour WES should rise from 150x. At 150x the lowest-CCF subclones are marginal to invisible:
  IGI-SYN-SEQ-02 clone A1 gives 3.4 expected alt reads and clones A and B about 10-12, which is why
  acceptance excludes those tiers from the allele-fraction check as too thin. Tumour WGS has been raised
  from 30x to 100x for the same reason; the exome has not.
- An acceptance arm for the long-read assays. The short-read WGS arm exists (`--assay wgs`, §9) but has
  not yet been run at release scale, because there is no release-scale WGS to run it against.
- Resolve HG002 haplotype parentage against HG003/HG004.
- The input manifest's checksums (`catalog-freeze.txt` covers the catalog inputs; the 28-row
  `input-manifest.tsv` does not yet carry them).
- Push the local commits; request GitHub GC for the rewritten history; close the forks and PRs.

---

## 11. Review findings of 2026-10-05 and what each one changed

Eight defects were found by review of the delivered data. Four were in the packaging and were repaired in
place; three needed the reads simulated again; one was a measurement that turned out to be right once the
correct target was used. The distinction is worth keeping: a packaging defect costs one streaming pass
over the library, a read defect costs the whole arm.

| # | Defect | Root cause | Fix | Cost |
|---|---|---|---|---|
| B1 | Every ONT read header carried the source reference, strand and position, or the source molecule id | Badread's default description, never stripped; `readnames` fixed this for the Illumina arms only | `longread.combine_fastq(map_path=...)` strips it into `*_read_map.tsv.gz`; `repair_longread.py --what ont` for delivered files | 1 pass over 396 GB |
| B2 | HiFi BAMs had 11 fields, no tags, UUID names, no `@RG`, no `.pbi` | `run_pacbio_wgs.py` built them with `samtools import` while `pacbio_bam.write_hifi_bam` sat unused next to it | `write_hifi_bam` in the builder; `repair_longread.py --what hifi` for the 4 delivered BAMs | 1 pass over 290 GB |
| B3 | Kinnex segment names were `/1/ccs/17_2371` | `@RG` had no `PU`, and skera takes the movie from `PU` | `pacbio_bam.header` sets `PU`/`PM`; repair then re-runs `skera split` | 1 pass + 4 skera runs |
| B4 | `np:i:8` constant across a library while `rq` varied per read | `np_passes` pinned to the profile's mean | `draw_np` from `resources/pacbio_np_model.json` | same pass as B2/B3 |
| B5 | ONT bulk RNA reads averaged 910 bp in a library the design calls "cDNA, full length" | `run_ont.py` applied the single-cell model, fitted from 10x 5' sc cDNA, to `bulk_rna` as well | `ont_bulk_rna_length_mean/_sd` = 2091/843, measured on real HG002 Kinnex FLNC | **re-simulate 2 libraries** |
| B6 | 10x read names were `@IGI-SYN-SEQ-01:1`; R1 qualities had 663 distinct strings in 20,000 reads | the two 10x builders never used `readnames.illumina_name`; `r1_quality` was a flat two-level draw | `illumina_name` with a name-space slice; `r1_quality` draws per cycle from `resources/tenx_r1_quality.json` | **re-simulate 4 libraries** |
| B7 | CDR3s were random peptides with internal cysteines, unrelated to the V/J the truth table named | `cells.CellRoster._cdr3` drew uniformly over 20 amino acids | `vdj.recombine` from `resources/vdj_germline.json`; clonotype table gains V/J/C, `cdr3_nt` and `flagpost_antigen` | **re-simulate 2 libraries** |

### 11.1 The R1 quality target was R1, not R2

The review compared 10x R1's 663 distinct quality strings against R2's 19,461 and read the gap as a
defect in R1. Half right. Measuring the real IPISRC044 library gives **2,819** distinct strings in 20,000
reads over the first 26 cycles, because real R1 is only 26 four-level-binned cycles (`#*9I`, so
Q2/Q9/Q24/Q40) and genuinely has low variety. R2's 19,461 was never the right target. The per-cycle model
now gives 2,947 against that real 2,819, and the old 663 was indeed wrong.

### 11.2 Why the roster did not have to be rebuilt for B7

`CellRoster` has one shared random stream, and after the clonotype loop it uses it to assign doublets and
partner barcodes. Those draws are already inside four delivered libraries -- Kinnex single cell, ONT
single cell and 10x GEX, both datasets -- which share the roster. Swapping the junction generator without
replacing its consumption of that stream would have shifted every later draw and silently changed which
cells are doublets.

`CellRoster._burn_legacy_cdr3` therefore still takes the old generator's draws and throws the value away.
Verified by rebuilding the roster and diffing it against the delivered `IGI-SYN-SEQ-01_full_cells.tsv`:
`barcode`, `cell_type`, `clone`, `umi_scale`, `clonotype`, `is_doublet` and `partner_barcode` differ in
**0 of 4,000** cells, while `trb`, `tra` and `tra2` differ in all of them. Only the 10x TCR arm needed
rebuilding.

### 11.3 Fitted resources added

| File | Measured from | Holds |
|---|---|---|
| `resources/pacbio_np_model.json` | 300k reads of `HG002_PacBio-Revio_m84039_230928_213653_s3.hifi_reads.bam`; 200k of the Kinnex `segmented.bam` | empirical `np` CDF and `ec/np` ratio, separately for HiFi WGS and Kinnex |
| `resources/tenx_r1_quality.json` | 500k R1 reads each of `DSCOLAB_IPISRC044_T3_SCG1` and `..._T3_TCR1` | per-cycle quality distributions for GEX and TCR |
| `resources/vdj_germline.json` | GENCODE v37 TR segments over GRCh38 | per V the CDR3 nucleotides from the conserved Cys, per J those to the conserved Phe, plus framework |

### 11.4 Verification

The repaired HiFi BAM was put through the PacBio toolchain rather than inspected by eye: `pbindex` indexes
it (949 of 949 reads), `pbindexdump` reads the index, `extracthifi` keeps 949 of 949, `zmwfilter` parses
the hole numbers and `bam2fastq` round-trips it. `skera split` on a repaired Kinnex BAM produces
`m84000_260101_000000_s0/1/ccs/17_1856` with the segment coordinates unchanged from the original run, so
the arrays still line up with their truth rows.

---

## 12. Focal copy-number events, and why they were missing

Found by acceptance, not by review: `PTEN_homdel` came back with an observed depth ratio of **1.0** against
an expected 0.30, and `RB1_homdel` **1.03** against 0.379. The expectation was right -- 0.30 is 1 minus
purity, which is exactly what a homozygous deletion should leave -- so the libraries were wrong.

Three builders had the same defect in three different sizes.

| Arm | Copy number evaluated | Consequence |
|---|---|---|
| Illumina WGS | once per 5 Mb window, at the midpoint | a 0.3 Mb event has a 6 % chance of containing the midpoint, so focal events were absent |
| PacBio HiFi WGS | **once per chromosome**, at `chrom_len // 2` | no CNA represented at all unless it spans the chromosome midpoint |
| ONT WGS | **once per chromosome**, at `chrom_len // 2` | same |

The windows and the whole-chromosome plan were both shortcuts that assumed copy number is constant over
the span they stand for. That assumption is what was never checked.

### 12.1 The fix

`Clones.cn_boundaries(chrom)` returns every 1-based coordinate where copy number can change, across all
clones and both the CNA and designed-SV interval indexes.

- **Illumina**: `run_wgs.whole_chromosome` splits at those boundaries before tiling. Every window is now
  copy-number-uniform, which is the property the midpoint shortcut always assumed. chr10 goes from 27
  windows to 29, and the new 0.40 Mb window at 87,700,001 is `PTEN_homdel` itself.
- **Long read**: `derived.cn_slices` cuts the *derived* chromosome into copy-number-uniform pieces and
  `build_derived` computes a coverage per piece. A piece whose weight is zero is not simulated, which is
  what a deletion is. Mapping reference boundaries onto derived coordinates goes through
  `rearrange.coordinate_map`, so it survives inversions and insertions.

`run_pacbio_wgs.py` also stopped carrying its own copy of the derived-chromosome loop. The copies had
drifted: this fix landed in `derived.py` and would silently have missed PacBio.

### 12.2 Verification

Summed plan weight at the event over the same at a control locus on the same chromosome:

| Event | at event | control | ratio | expected | old (midpoint, whole chromosome) |
|---|---|---|---|---|---|
| PTEN_homdel | 0.3000 | 1.0000 | 0.300 | 0.30 | 1.0000 |
| RB1_homdel | 0.3793 | 1.0000 | 0.379 | 0.379 | 1.0000 |
| MYC_amp | 4.5000 | 0.6500 | 6.923 | — | 1.0000 |

End to end on chr10, PacBio: `T_hap0_all_s000` spans 1-87,700,000 and stops exactly at the boundary;
slice `s001` is skipped for T, A, A1 and B on both haplotypes; `NORMAL` keeps every slice. 46 slices
across the ten derived copies, 38 simulated, 8 with no copies.

`check_cn_windows.py` asserts the Illumina property permanently. It tests boundary **containment**
(`start < c <= end`), not sampled copy-number states: a first version sampled each window's start,
midpoint and end and reported zero straddled windows on chr10 and chr13 -- the two chromosomes whose
focal deletions were entirely missing -- because the event sits in the window's interior and none of the
three points touches it. On the old tiling the containment check fails 14 of 264 windows over five
chromosomes; on the new one, 0 of 275.

### 12.3 What this cost

Rebuilding all three WGS arms is 504 task-hours, measured from the previous runs rather than estimated:
48 Illumina tumour tasks at 4.23 h, 48 normal at 1.30 h, 96 PacBio at 1.41 h, 96 ONT at 1.08 h. Wall
clock is set by how much of the 105-job association limit is free, not by the work: 29.7 h at 17
concurrent slots, 7.2 h at 70.

`50_merge_longread.sbatch` had to be fixed before any of it could land. All three merges were guarded with
`[ -s "$out" ] ||`, so with the previous merged libraries in place the merge would have skipped all twelve
tasks and reported success, leaving the deliverables identical to the ones the rebuild existed to replace
-- and acceptance would then have passed against the old data. `stale()` rebuilds when the output is
missing, empty, or older than its newest input.


### 12.4 Memory requests, and why they are a throughput decision

The QOS caps total memory per user (4,500 G here), not just the job count, so an over-request does not buy
safety -- it buys fewer concurrent tasks. Measured peak RSS over every prior task of each arm:

| Arm | tasks measured | mean RSS | peak RSS | requested | now |
|---|---|---|---|---|---|
| Illumina WGS | 362 | 10.3 G | 45.8 G | 48 G | 48 G, unchanged -- the tail is already close |
| PacBio HiFi WGS | 282 | 6.0 G | 11.6 G | 64 G | **24 G** |
| ONT WGS | 314 | 7.2 G | 39.6 G | 64 G | **48 G** |
| ONT bulk RNA | 3 | 25.7 G | 27.7 G | 320 G | **48 G** |
| ONT single-cell RNA | 3 | 23.1 G | 23.2 G | 320 G | **48 G** |
| bulk RNA | 3 | 2.7 G | 4.5 G | 320 G | **16 G** |
| 10x GEX | 4 | 7.8 G | 7.9 G | 320 G | **24 G** |
| Kinnex bulk | 2 | 8.0 G | 8.2 G | 320 G | **24 G** |
| Kinnex single-cell | 4 | 33.6 G | 46.6 G | 320 G | **64 G** |

The ONT RNA rows were written here before the scripts were changed, and for a while the table recorded an
intention rather than a fact: `41_ont_bulk_rna.sbatch` and `42_ont_sc_rna.sbatch` still asked for 320 G
after this section said they asked for 48 G. They now match. A table that describes the build is only
useful if it is checked against the build, so the numbers above were regenerated from `sacct` accounting
rather than copied forward.

The cost of getting this wrong was concrete twice in one day. The ONT bulk RNA job sat at
`QOSMaxMemoryPerUser` indefinitely asking for 320 G against a 29 G peak, and an ETA was reported for a job
that had never started. Then the ONT WGS array went two and a half hours without being given a single slot
while PacBio ran beside it, both asking 64 G, because memory was saturated at 4,496 of 4,500 G.

Size the request from the measured peak plus headroom for the tail, not from the mean and not from a round
number.


## 13. The chr1to6 subset

The subset exists so an end-to-end LENS run takes hours rather than days. Design §12 asked for it to be
derived from the full release "by alignment, not re-simulated"; it is derived from the full release by
**truth map**, and §12 now records that departure and the reasons. The short version: the per-chromosome
arms' subset is already defined by source locus, so defining the RNA arms' subset by where an aligner put
the reads would have left the subset release using two different meanings of "on chr1-6"; the truth map is
exact where an aligner is not; and the reads already carry the sidecars that make it free.

Two jobs and one script:

| Step | Runs | Produces |
|---|---|---|
| `jobs/90_subset_map.sbatch` | 2 tasks, ~1 min | `$IGI_WORK/subset/<ds>.chr1to6_records.tsv.gz` |
| `jobs/91_merge_chr1to6.sbatch` | 16 tasks | `<arm>_chr1to6/<ds>/<ds>_chr1to6_*` for WES, WGS, ONT WGS, PacBio |
| `jobs/90_subset_chr1to6.sbatch` | 12 tasks | `<arm>/<ds>/<ds>_chr1to6_<arm>*` for the six RNA arms |

### 13.1 The record map

`catalog/subset_chr1to6.py map` writes one row per transcript record: `rec`, `source`, the chromosomes it
resolves to, and the keep flag. Resolution is per source class -- GENCODE transcript for `reference` and
`splice_isoform`, the designed event's locus for `erv`/`cta`/`fusion`, and unconditional keep for `virus`.
A record that resolves to **nothing aborts the map**, because an unresolved source class would silently
shrink the subset; that check is why the map is trustworthy rather than merely produced.

Cross-checked against the truth tables' own `chr1to6` flags: 75 of 75 expressed events agree in both
datasets. Result: 442,380 of 1,226,495 records on chr1-6 for ds-01 (36.1 %) and 463,011 of 1,259,951 for
ds-02 (36.7 %).

### 13.2 Streaming, and the lockstep assertion

Every arm streams its deliverable and its truth sidecar **in lockstep and asserts the read names agree**,
read by read, rather than trusting that they do. The sidecars were written in emission order, but an arm
that was ever resumed or re-merged could have broken that, and a silent misalignment would mislabel every
read downstream. All reads and writes go through `pigz`; the gzip module is the bottleneck on a 49 GB
FASTQ.

### 13.3 Kinnex: which molecule is a segment?

An array is built `adapter_0 m_0 adapter_1 m_1 ... adapter_k`, so `skera split` returns one segment per
bracketed molecule and the segment's molecule index is **`min(dl, dr)`** of its two adapter tags. Taking
the minimum rather than `dl` is what makes it orientation-agnostic: about half the arrays are sequenced
reverse and come back with `dl > dr`. Verified on both libraries, both orientations and on short arrays.

Two things this surfaced, neither of which a naive implementation would have noticed:

- **4.2 % of ZMWs have fewer segments than molecules.** `skera` moved the rest to `non_passing.bam`.
  Harmless -- `min(dl, dr)` still identifies the molecule for the segments that remain, which is why
  counting segments in order would have been wrong.
- **0.019 % of segments carry an adapter index past the end of their array.** HiFi error on a 17 bp
  adapter occasionally makes adapter *j* look like *j+1*. Such a segment cannot be attributed, so it is
  **kept** and counted (`segments_unattributed`): keeping it adds a little background, while dropping it
  would remove reads nothing can account for, and an unexplained hole in a benchmark library is worse than
  an unexplained extra read.

### 13.4 Verification before launch

Each of the four code paths was run against truncated copies of the real deliverables and checked by an
independent reimplementation, not by eye:

| Arm | Checked | Result |
|---|---|---|
| bulk RNA | R1, R2 and readmap against the keep set, record by record | 38,074 of 100,000 pairs, identical order and content |
| Kinnex bulk | output BAM names against a separate recomputation | 76,996 of 199,995 segments, identical; `@RG`/`PU` preserved |
| Kinnex sc | molecule purity, barcodes | 85,342 of 199,995 segments, purity 0.494, 4,000 barcodes |
| ONT sc RNA | reads, molecules, barcodes | 69,170 of 200,000 reads, 4,000 barcodes |

At full scale the kept fractions are 34-38 % across the six arms. One number from the truncated runs did
not survive: 10x GEX retains **3,972 / 3,977 of 4,000** barcodes rather than all of them, because a few
cells have no chr1-6 molecule at all. §12 now says 99.3 % instead of "all".

### 13.5 Naming is a correctness requirement

`preflight_resolve_inputs` walks every search directory recursively and matches on the basename, so
`inputs/fastqs/<ds>/full` and `.../chr1to6` are one namespace. Every chr1to6 name therefore carries a
`chr1to6` label the full name lacks, and `make_lens_manifest.py` **fails** if any `File_Prefix` is a
prefix of another, within or across releases. 10x TCR is the single row whose two releases name the same
file, and it is linked under `full/` only.


## 14. The PacBio error floor, and the quality strings

F24 found that the delivered HiFi reads carried 5.1x the error their quality strings claimed. The follow-up
established two separate facts, and only one of them is fixable here.

### 14.1 Every long-read identity setting had been calibrated against the wrong thing

`jobs/measure/measure_longread.py` derives accuracy from the base-quality string, and from `rq` for a real
HiFi BAM. For a REAL read that is a fair measurement: the quality string is the instrument's own estimate.
For a SIMULATED read it is not a measurement at all. Badread builds sequence from an error model and
qualities from a separate qscore model, and nothing couples them.

`jobs/measure/alignment_identity.py` measures identity from NM over the aligned length, on reads simulated
from an unmodified reference window so the alignment is ground truth.
`jobs/81_calibrate_identity.sbatch` sweeps every setting.

ONT came out fine, and errs in the harmless direction:

| setting | request | true identity | target | verdict |
|---|---|---|---|---|
| `ont_wgs_identity` | 99.17 | ~0.9883 | 0.98676 | ~12 % too clean |
| `ont_identity` (cDNA) | 98.41 | ~0.9812 | 0.98220 | ~6 % too noisy |

For both, the quality strings UNDERSTATE accuracy (ratio 0.54-0.93), which does not touch the sequence.
No ONT change was made.

### 14.2 PacBio has an error floor, not a calibration offset

Across six requests the EXCESS over the nominal error rate is constant rather than proportional:

| request | nominal error | true error | excess | indel share |
|---|---|---|---|---|
| 99.4 | 6.0e-03 | 9.12e-03 | 3.12e-03 | 91 % |
| 99.7 | 3.0e-03 | 5.99e-03 | 2.99e-03 | 90 % |
| 99.85 | 1.5e-03 | 4.41e-03 | 2.91e-03 | 88 % |
| 99.95 | 0.5e-03 | 3.53e-03 | 3.03e-03 | 86 % |
| 99.99 | 0.1e-03 | 3.17e-03 | 3.07e-03 | 85 % |
| **100** | **0** | **3.05e-03** | **3.05e-03** | 84 % |

Asking for perfect reads still returns 3.05e-03/bp (Q25.2). Badread's `pacbio2021` model therefore cannot
produce real HiFi, whose error is 1.77e-03: the best it can do is **1.72x real**, and `--identity` has no
effect at the limit. `pacbio_identity` is set to the floor, `"100,100,0"`, which is 1.72x real instead of
the 5.15x that `99.4` delivered.

The floor is a per-base property, not a per-read one, which had to be checked rather than assumed: the
three arms driven by `pacbio_identity` deliver very different read lengths, and the Kinnex arms were
resubmitted at the new setting before this check returned. A 2 kb cDNA read floors in the same place as a
16.7 kb genomic one:

| case | read length | true error | true Q | true/claimed |
|---|---|---|---|---|
| genomic (`pacbio`) | 16.7 kb | 3.05e-03 | 25.15 | 5.152 |
| cDNA (`kinnex`) | 2.0 kb | **2.92e-03** | 25.34 | 4.989 |

4 % apart on a QA band of +/-0.0020, so one `pacbio_qual_error_scale` covers all three arms and no arm
needed re-queueing. Had the cDNA floor differed materially, the Kinnex libraries -- the longest-wall-time
arms in the build, at 20-44 h each -- would have had to be rebuilt a third time.

**Reaching real HiFi needs a different simulator, and that decision is not made here.** Note that the
pbsim3 + ccs route's figure of `rq 0.99754` came from the quality estimate too, by the same method §14.1
invalidates, so it is not established either; whichever route is tried next must have ITS true error
measured by alignment first. pbsim3's error models were also removed from this site as non-durable.

### 14.3 The quality strings were ours to fix, and the first fix did not work

The true/claimed error ratio is **5.15 at every request**, because the qscore model is keyed to the
REQUESTED identity rather than the realised one. So raising `--identity` improves the sequence and leaves
the claim exactly as optimistic as before -- reads at the floor would assert Q32.3 while carrying Q25.2.

That assertion is the F24 defect itself, and unlike the floor it is entirely in our hands, because we write
the BAM. `pacbio_bam.rescale_quality` multiplies each base's error probability by
`pacbio_qual_error_scale` before the read is written, which preserves the per-position structure of the
qscore model; `rq` then follows from the rescaled array rather than needing a correction of its own.

Setting that scale to the measured 5.15 was the obvious move and it was **not enough**. Measured on the
delivered ds-01 HiFi BAM after the first rebuild, the reads claimed 0.997802 -- with `rq` matching the
quality string exactly, so the wiring was right -- against a true 0.996948. Still 1.39x optimistic, not
1.00x.

**The correction saturates.** The error mass is concentrated on a handful of very bad bases:

| Phred | bases | share of claimed error mass |
|---|---|---|
| Q3 | 523 | 8.8 % |
| Q4 | 1,124 | 15.0 % |
| Q5 | 1,162 | 12.3 % |
| Q6 | 1,155 | 9.7 % |

**45.8 % of the claimed error mass sits on the 0.08 % of bases at Q3-Q7**, and those are exactly the bases
whose error probability cannot be multiplied by five without exceeding 1. Over 5.0 M bases:

| | mean implied error | identity |
|---|---|---|
| raw badread claim | 5.95e-04 | 0.999405 |
| x5.15, uncapped arithmetic | 3.07e-03 | 0.996935 |
| x5.15 as actually applied | **2.20e-03** | 0.997801 |

An effective 3.70x against the 5.15x asked for.

The scale that lands on the measured true error is **10.0**, solved numerically. Two independent quality
distributions -- 16.7 kb genomic and 2.0 kb cDNA -- solve to the same value, which is why one constant
still covers all three arms.

A second measured property decided the exact number. BAM Phred is integer and every input here is an
integer, so a constant scale shifts every base by the same whole number of decibels: the achievable
aggregate moves in ~1 dB steps and **no scale lands exactly on the target**. The two candidate plateaus:

| scale | genomic claimed/true | cDNA claimed/true |
|---|---|---|
| 7.5 - 8.91 | 0.93x (optimistic) | 0.95x |
| **9.0 - 11.0** | **1.05x (pessimistic)** | **1.07x** |

10.0 is taken from the pessimistic plateau, because a read understating its own accuracy is harmless where
overstating it is the defect being fixed -- the same rule already applied to the ONT arms in §14.1. Within
that plateau 10.0 is chosen because it is exactly 10 dB and so needs no rounding at all: the boundary
between the two plateaus sits at scale 8.9125, where a config float a few thousandths either way flips
every base by a whole Phred. Sitting a constant on that edge would have made the delivered qualities
depend on float rounding.

`rescale_quality` therefore applies the correction as the integer decibel shift it actually is, computed
once from the scale, rather than per base where it would sit on that edge. The rewrite was checked to be
bit-identical to the per-base form across the whole Phred range at every scale tried, so the only thing
that changed the output was the constant.

**Delivered result, measured on a rebuilt BAM rather than predicted:**

| | claimed error/bp | claimed identity | `rq` | vs true 3.05e-03 |
|---|---|---|---|---|
| scale 5.15 (first attempt) | 2.198e-03 | 0.997802 | 0.997802 | **0.72x -- optimistic** |
| scale 10.0, predicted | 3.210e-03 | 0.996790 | — | 1.05x |
| scale 10.0, **delivered** | **3.202e-03** | **0.996798** | 0.996801 | **1.049x -- pessimistic** |

Prediction and delivery agree to 0.3 %, and `rq` tracks the quality string to six decimals, so it is still
being derived from the rescaled array rather than carrying its own figure. The reads now assert slightly
more error than they carry, which is the direction that cannot mislead.

All three PacBio arms read `pacbio_identity` and all three are wired to the scale
(`run_pacbio_wgs.py`, `run_kinnex_bulk.py`, `run_kinnex_sc.py`), so all three were rebuilt again. They were
cancelled 1 h 20 m into their run to do it: the alternative was letting 20-44 h of Kinnex wall time
complete and then discarding it.

### 14.4 The QA accuracy target had to move, and why that is not moving the goalposts

`qa_release.py` derives accuracy from the quality strings, so with those calibrated the PacBio targets
become the simulator's own true accuracy, 0.99695, not real HiFi's 0.99823. The check now asks "do the
reads describe themselves correctly", which is answerable, instead of "did Badread reach real HiFi", which
it cannot. The gap is a simulator limit and belongs in this document, not in a check that fails on every
release.

The target stays at the measured true accuracy 0.99695 rather than moving to the 0.99679 the reads now
claim, because the point of the check is that the two agree. The ~1 dB quantization residue from §14.3 is
absorbed by the tolerance deliberately: delivered 0.996790 against target 0.99695 is 0.00016, well inside
the +/-0.0015 allowed for `pacbio` and the +/-0.0020 for the two Kinnex arms. If a future change puts a
delivered claim outside that band, the right response is to re-solve the scale, not to widen the band.

## 15. A VCF ALT column is not restricted to sequence

Reported from a LENS run: Cell Ranger refused the ds-01 10x GEX reads because they contained a literal
`*`. The report's diagnosis was exactly right, and the stray character turned out to be the mild half of
the defect.

`germline_edits` appended whatever allele the haplotype genotype selected straight into the sequence. The
HG002 Q100 VCF uses the spanning-deletion allele `*` at **157,318 of 5,945,526 records (2.65 %)**, always
as the second ALT of a multiallelic site. Keeping multiallelic records -- which was right, and which put
178,123 HG002 genotypes back into the sequence -- is what let these reach the builder. IPISRC044 has none,
because its VCF went through SHAPEIT5 normalisation, which is why ds-02 was clean and ds-01 was not.

### 15.1 Why the character was the smaller problem

`*` in VCF means "this allele is removed by a spanning deletion recorded elsewhere", so the correct action
is to apply **nothing**: the deletion's own edit already removes those bases. Instead `EditSet.apply`
replaced `len(REF)` reference bases with the single character `*`, so each affected site did two wrong
things at once:

```
 74,017  sites where a haplotype selected `*`
960,223  reference bases deleted across the two haplotypes, mean 13 bp, longest REF 63,066
  2.65%  of VCF records carry a `*` ALT; ds-02: zero
```

Delivered ds-01 reads carried the character at roughly 692 per million in bulk RNA, 7 in 10x GEX and 6 in
WGS, and 18 per 2 M records in the Kinnex bulk BAM. But nearly a megabase of spurious deletion per dataset
would read to a germline caller as **74,017 false-positive deletions absent from the truth VCF**. The
character blocked one tool loudly; the deletions would have quietly distorted every variant-calling result
on ds-01, which is the failure mode a truth set exists to prevent.

### 15.2 The fix, at one chokepoint

- `germline_edits` treats `*` as a no-op and counts them in `spanning_deletion_alleles`, so the skip is
  reported rather than silent.
- `EditSet.add` **rejects any allele outside `ACGTN`**. That is the single chokepoint every edit passes
  through, so no future source can reintroduce this. `rna.py` had spliced `.edits` in directly in four
  places, walking past the check; those now go through a validating `extend()`, which also carries the
  counter across.
- `qa_release.py` gained `check_alphabet`: every delivered base must be `ACGTN`, over both FASTQ and BAM.

The last point is the lesson worth keeping. The release already had checks on read length, accuracy, read
names, truth-map resolution and format conformance, and **not one of them asked whether the delivered
bases were bases**. A length check cannot see this; an accuracy check cannot either. The check was verified
both ways round -- it fires on the old ds-01 and passes on ds-02.

`EditSet.add` is also the model for §16.2: decide the constraint once, where everything must pass, rather
than at each call site.

### 15.3 Verification and blast radius

Verified on `chr1:750000-1000000`, the window carrying the first affected records: both haplotypes build
with zero non-base characters, with 2 and 4 spanning-deletion alleles correctly skipped, and the new guard
fires on a deliberately malformed allele.

All of ds-01 was regenerated except **10x TCR**, which is built from GENCODE V/J germline anchors rather
than the individual's genome; it was checked empirically for `*` across its whole library and had none.

**The reported blocker is resolved, and verified by complete count.** 10x GEX was the arm Cell Ranger
refused, so it is the one that had to be checked exhaustively rather than sampled -- Cell Ranger fails the
whole run on one character, so a sampled zero would have proved nothing:

```
IGI-SYN-SEQ-01-GEX_S1_L001_R1_001.fastq.gz   846 M   non-ACGTN over the FULL library: NONE
IGI-SYN-SEQ-01-GEX_S1_L001_R2_001.fastq.gz   4.8 G   non-ACGTN over the FULL library: NONE
```

Every read of all 140,980,551 pairs, both the barcode/UMI read and the cDNA read. The rebuild also wrote
**140,980,551** pairs against the pre-rebuild library's 140,980,551, so the seed derivation still
reproduces the same library and the rebuild changed the bases and nothing else. 4,000 cells, 7 h 10,
peak RSS 8.25 G against the 24 G this arm was reduced to.

**Confirmed on the worst-affected arm too.** ONT bulk RNA carried the highest rate of `*` of any deliverable,
4,147 non-ACGTN characters per 300,000 reads, which is about 13,800 per million. The rebuilt arm
(2026-10-08 18:15 to 23:42, 5 h 27, 49.8 GB) measures **zero across the full library** -- every read of
all 47 GB, not a sample.

Being exact about what that does and does not establish, since the two fixes landed hours apart: this build
contains the `*` fix (committed 16:40) but **not** the §17 ambiguity-code normalisation (22:19), because
Python loads its modules when the process starts. So the result validates the `*` fix and says nothing
about the other one. The arm's freedom from ambiguity codes has the same cause as 10x GEX's -- its reads
come from expressed transcripts, so one of the reference's 94 positions would have to fall inside an
expressed exon.

Its peak RSS was 20.6 G against the 320 G it was still requesting, which independently supports the 48 G
this arm was reduced to in §12.4.
ds-01's chr1to6 subsets and merges had to be redone as well, because they were derived from the corrupt
reads. `70_stage_inputs.sh` now holds back **any** chr1to6 deliverable older than what it was derived
from, which was not a hypothetical precaution: this fix invalidated every ds-01 library while that
dataset's chr1to6 subsets were still being written from the old reads.


## 16. A memory request does not bound GNU sort

§12.4 right-sized every arm from its measured peak. One of those cuts then failed: `igi_rna` task 1 for
ds-01 was OOM-killed at 16 G on 2026-10-08, and not inside the Python builder but inside GNU `sort`:

```
subprocess.CalledProcessError: Command '['sort', '-T', ..., '-k1,1', '-o', sorted.tsv, keyed.tsv]'
    died with <Signals.SIGKILL: 9>
slurmstepd: error: Detected 1 oom_kill event in StepId=11577347.batch
```

### 16.1 Why the request was never the bound

`readnames.shuffle_and_rename` keys every read by a seeded digest, sorts on disk, and renames in the sorted
order. Its docstring said "the peak memory is the sort buffer rather than the library". That was true as
written and false in effect, because nothing bounded the sort buffer.

GNU sort chooses its default buffer from the machine's **physical** memory. It does not read the cgroup
limit that a SLURM step runs under. On this cluster's 503 G nodes it will therefore try to hold the whole
input, whatever `--mem` said:

| | input | peak RSS | wall |
|---|---|---|---|
| `sort` (default buffer) | 0.93 G | **1003 M** -- the entire input | 6.15 s |
| `sort -S 128M` | 0.93 G | **134 M** | 7.44 s |

So the buffer tracked library size, and the 320 G request had not bounded anything either -- it merely
happened to exceed whatever sort chose. The accounting shows the same thing at release scale: the
full-library RNA arm peaked at **59.8 G**, against a keyed intermediate of about 51 G for 80 M pairs
(~638 B per record). The arm was not using 59.8 G to simulate reads; it was using it to sort them.

This also reframes §12.4. Four arms route through this sort -- bulk RNA, exome, Illumina WGS and all three
ONT arms via `longread.py` -- so their measured peaks were substantially the sort's appetite for the
library rather than the cost of simulation. Illumina WGS peaking at 45.8 G against a 48 G request was the
clearest symptom: that is a per-chromosome keyed file, not a working set.

### 16.2 The fix

Derive the buffer from the step's own allocation, so a step's footprint is a property of the job and not of
whichever node it lands on. A quarter of the allocation, floored at 256 M and capped at 8 G, leaves room
for the Python process, the gzip writers and sort's per-thread overhead, which all sit alongside the
buffer. Outside SLURM the floor applies -- slower, but it cannot be killed.

The same rule is written twice, because both a Python and a shell caller need it, and each is marked as
the other's counterpart:

- `sort_buffer_mb` / `sort_buffer_arg` in `catalog/igi_catalog/readnames.py`, spliced into the `sort` call.
- `sort_buffer_mb` / `sort_buffer_arg` in `jobs/lib.sh`, a new tracked, site-independent companion to the
  untracked `env.sh`, sourced by the three merge scripts whose read-name uniqueness proof also ran an
  unbounded `sort -u` over a whole library (`11_merge`, `50_merge_longread`, `91_merge_chr1to6`). Those had
  not failed yet; they were the same latent bug one node size away.

`EditSet.add` in §15.2 was a single chokepoint that every edit had to pass. This is the
same shape of fix: the buffer is decided in one place per language rather than at each call site.

### 16.3 Confirmed on the workload that failed

The rerun of ds-01 bulk RNA sorted the real file inside the allocation that had killed it:

```
keyed.tsv    48.4 GB     written 23:36   (the intermediate the unbounded sort wanted in RAM)
sorted.tsv   48.4 GB     written 23:44   (complete -- the sort took about 8 minutes)
peak RSS      8.84 G     against a 16 G allocation
```

So a 48.4 GB sort now runs with a step footprint of 8.84 G -- the 4 G buffer plus the Python process and
the gzip writers alongside it -- where before the buffer alone grew toward the size of the input and the
step was OOM-killed at 1 h 44. The 48.4 GB measured here is close to the ~51 GB predicted from 80 M pairs
at ~638 B per record, and it is the number that explains the old 59.8 G release-scale peak in §16.1.

The external merge is not the bottleneck anyone might fear: eight minutes for 48.4 GB across roughly a
dozen runs, against a 21 % penalty measured on the small case.

And at this scale the penalty is immaterial, because the sort was never the expensive part. The ds-02 arm
built with the *unbounded* sort took **6.89 h** end to end (24,812 s, 76.5 M pairs, 5.14 GB R1), and ds-01
is tracking the same shape: 27 min of record assembly, about 65 min of ART, **8 min of sorting**, and the
rest writing three gzip streams. The sort is roughly 2 % of the runtime, so a 21 % penalty on it is a
rounding error -- which is worth stating, because "bound the buffer and it will get slower" is the obvious
objection to §16.2 and the measurement says it does not matter here.

The write-out is what dominates, and that is a separate, untouched opportunity: `shuffle_and_rename`
writes R1, R2 and the read map through Python's `gzip` at default compression, single-threaded. Nothing
about the sort fix changed it, and it has not been optimised.

### 16.4 The fix changes no output, so nothing needs rebuilding

Buffer size could in principle change the order of records whose keys tie, which would change which read
receives which Illumina name. It does not. GNU sort's last-resort comparison falls back to the whole line
when the keys compare equal, and whole lines here are unique, so the order is total. Checked against a
400,000-record file deliberately collapsed onto 2,000 distinct keys -- about 200 ties per key:

```
-S 1M  -S 8M  -S 64M  -S 1024M  unbounded   ->  all md5 1ff0aeb126149fa19ae1e8a35c766514
```

Byte-identical at every buffer size. Libraries already built with the unbounded sort are therefore valid,
and only the OOM-killed ds-01 bulk RNA arm had to be rerun. Correctness of the rename itself was
re-verified independently: names unique, R1 and R2 in step, the read-name map aligned to the FASTQ order,
and every source record recovered.

### 16.5 What is still open

`run_rna.py` has no resume path -- it re-assembles records and re-simulates every bin on each invocation.
Rerunning the killed task therefore cost the full ~1 h 45 m rather than just the sort. That is a deliberate
trade for now: the alternative is caching 50 G intermediates, and this build has twice shipped or graded
stale data when a step trusted an output that merely existed (see the note at the top of `11_merge.sbatch`).

The post-fix peaks have not been re-measured. Every arm's request above was sized against a sort that was
free to take the library, so several are now larger than they need to be -- Illumina WGS most of all. They
should be re-measured once the current rebuild drains, and this table revised against that, not against
the figures here.

### 16.6 The driver silently lowered three stages' memory requests

Same family as §16.1, one layer up, found while reading the driver's remaining stages rather than by a
failure. An sbatch **command-line** option beats an in-script `#SBATCH` directive. `99_drive.sbatch`
passes a flat `--mem` per stage, so for three stages the number written in the script had no effect at
all and the driver's smaller number won:

| stage | script asks | driver gave | measured peak |
|---|---|---|---|
| `22_accept_wgs.sbatch` | 64G | 32G | no OOM in 14 h of a running job |
| `14_accept.sbatch` | 64G | 32G | **2.4 GB** (`11559137_2`, MaxRSS 2,379,535K) |
| `15_accept_rna.sbatch` | 96G | 32G | **never run** |

Nothing had failed from this, which is why it went unnoticed for the whole release: the exome acceptance
needs 2.4 GB and would pass at 4G, so 32G was never close to tight, and both numbers were comfortable
for entirely different reasons than the ones written down. The stage that matters is `15_accept_rna`,
which has no `sacct` history at all -- its 96G is the only figure in that table that is still a guess, and
guessing low on it costs an OOM, a retry and up to twelve hours of wall clock to learn nothing.

`run_stage` now treats its `--mem` as a **floor** rather than a value: it reads the script's own
`#SBATCH --mem=` and honours the larger, replacing only the `--mem` element so other sbatch arguments
survive. Tested against all six stages the driver submits -- the three above are raised, the three whose
two numbers already agree are untouched, and a case with `--mem` neither first nor last keeps its
neighbours.

This does not reach the driver already in flight. SLURM copies a batch script at submit time, so
`11579857` will still offer 32G when it reaches the exome and RNA acceptances. The exome is safe by
measurement; the RNA stage will either fit or OOM once and be retried at 48G by the escalation path,
which is the behaviour that makes leaving it alone preferable to restarting a driver 24 hours into a
chain.

The lesson repeats §16.1's exactly: a number that is written down, reviewed and plausible can still have
no effect. Both cases were found by asking what *bounds* the resource, not by reading what requests it.

### 16.7 The driver outlived by its own chain, and nothing said so

Found in the same reading pass, and worse than §16.6 because it had already cost the build two stages.
`99_drive.sbatch` ran with `-t 24:00:00`. It hit that limit at 2026-10-11 09:45:36 -- exactly
`1-00:00:04` elapsed -- **four minutes after submitting `22_accept_wgs`**, which carries a 40 h limit of
its own (§20.2's sibling: raised from 24 h earlier in this release) and was 14 h into a ~21 h run.

So the driver died with the job it had just launched still going. `14_accept` and `15_accept_rna` were
never submitted, and the chain stopped with nothing reporting that it had stopped. The driver's log ends
mid-sentence on a submission line:

    [10-10 19:33:00] 22_accept_wgs.sbatch attempt 1 submitted as 11580376 --mem=32G
    (nothing further; TIMEOUT at 09:45:36)

This is the self-healing driver's one blind spot, and it is structural rather than a bug in any check: a
watchdog that dies cannot report its own death, and every guard written for this release checks the
BUILD. Nothing checks the thing that runs the guards. The specific failure was silent in the ordinary
way -- `sacct` says `TIMEOUT` and the log simply ends -- and the two missing stages would have shown up
only as acceptance reports that never appeared, which is the same shape as §17.6.4: the absence of
evidence, and no one reading for it.

The limit is now `7-00:00:00`. The arithmetic was never close: the chain's own stages total well over
24 h with `22_accept_wgs` alone allowed 40, the driver costs 1 CPU and 2 G to sit and wait, and this
partition's `MaxTime` is infinite. The cheapest resource in the build was the only one bounding it.

The two orphaned stages were submitted by hand, each at its OWN memory request rather than the driver's
flat 32G -- 64G for the exome, 96G for the RNA -- which is the §16.6 fix applied by hand to the run that
was already in flight. Neither depends on the WGS acceptance; the driver only sequenced them, so both
run alongside it.

## 17. IUPAC ambiguity codes in delivered reads

Found while verifying that §15's alphabet check passes on the rebuilt ds-01 arms. It does -- rebuilt WES
and ONT WGS carry no `*` -- but the check surfaced a second, unrelated population of non-ACGTN characters
that had been in the delivered data all along.

Delivered ONT WGS reads carry IUPAC ambiguity codes, roughly 90 characters per 20,000 reads, in both
tumour and normal and across several chromosomes:

```
ds-01 chr10 normal   24 R  22 W  17 Y  13 M  12 K
ds-01 chr10 tumour   17 R  14 W  13 Y   6 M   6 K
ds-01 chr13 tumour   11 Y   5 R   5 K   3 M
ds-01 chr17 normal    8 R   7 Y
ds-02 chr1  tumour    6 Y   6 K   3 R   1 M
```

These are not ours. They are in the references:

| source | ambiguity codes |
|---|---|
| `reference_fasta` (GRCh38, what the builders read), chr1-chrY | **94** |
| of which chr10 | 36 -- R 13, Y 8, W 6, K 4, M 3, S 1, B 1 |
| chr17 12 · chr2 9 · chr3 7 · chr22 5 · chrX 5 · chr7 4 | chr9/12/13/21 3 · chr1 2 · chr6/chr16 1 |
| chr4, chr5, chr8, chr11, chr14, chr15, chr18-chr20, chrY | none |
| `virus_unmasked.02ec8.fa` | **497** -- Y 190, R 162, W 42, M 35, S 34, K 34 |

Note that this is `reference_fasta`, the full assembly the builders read via `Genome`, not the `noalt`
build used for alignment. The first draft of this section counted the noalt file; the primary-chromosome
totals happen to agree at 94, but they are different files and the one that matters is the one the
generator opens.

That both the tumour and the normal library carry them in proportion to coverage identifies the reference,
rather than a designed event, as the source, and the counts line up: chr10 holds 36 of the 94 positions and
a 20,000-read sample covers that chromosome about 2.8 times, which is the 88 characters observed.

**All of it is the reference, and none of it is the viral set.** This needed checking rather than
assuming, because the characters in the reads do not match the reference's at first glance -- chr13's reads
carry `R` and `M` where chr13's three positions are 2 Y and 1 K. The explanation is strand:
complement(Y) = R and complement(K) = M, and Badread emits minus-strand reads. Grouping both the reference
and the reads into complement classes resolves it exactly:

| | reference classes | observed in reads | classes with no reference source |
|---|---|---|---|
| chr3 | RY 4, W 2, BV 1 | RY 14, W 16, BV 17 | none |
| chr10 | RY 21, W 6, KM 7, S 1, BV 1 | RY 41, W 22, KM 25 | none |

So the viral reference's 497 codes are a *latent* source rather than a contributing one: nothing observed
in delivered reads requires them. They still matter, because `viral_records` feeds viral sequence into
expressed transcripts, and they are normalised along with everything else.

They show up in ONT WGS and not in the short-read arms for a simple reason: a 19 kb read has a few hundred
times the chance of spanning one of 94 isolated positions than a 150 bp read does, and the exome arms only
cover captured exons.

### 17.1 Why this had to be fixed before anything had failed

**Written before §17.6.** Something has failed since: razers3, on the exome. The arguments below
were made on first principles while no consumer had yet complained, and they held up -- but note
that the one they lean on, Cell Ranger, is not the one that broke.

Appearing in only one assay is a property of this seed, not a safety margin:

- **No instrument emits them.** A real sequencer reading an ambiguous locus reports a definite base or N;
  the ambiguity lives in the reference's knowledge, not in the molecule. A synthetic read carrying `Y` is
  not realistic however faithful it is to the FASTA.
- **Strict consumers refuse them**, and that is exactly how §15 surfaced: Cell Ranger rejects any base
  outside ACGTN, and it fails the whole run on one character rather than dropping the read. A full scan of
  the ONT WGS and exome arms found that short reads are *not* immune: `IGI-SYN-SEQ-01_chr21_tumor_R1`
  carries one `M` in an 80,000-read sample, from one of chr21's three positions falling in a captured
  exon. Counted completely since (§17.6.2): chr10 normal R1 carries one `R` in 1,860,880 reads. A sampled zero therefore proves nothing about a library -- 300,000 reads of 10x GEX measured zero,
  but the delivered library is ~140 M reads, and the relevant question is whether it contains *one*
  character, not what its rate is. `rna_assembly.viral_records` also puts raw viral sequence into
  *expressed* transcript records, and the viral reference holds 497 codes.
- **`revcomp` does not complement them.** `genome.COMP` maps only `ACGTNacgtn`, so an ambiguity code
  survives reverse-complementing **unchanged** -- `revcomp("ACGTRY")` returns `"YRACGT"`, where `Y` should
  become `R` and `R` become `Y`. This is a defect in the helper rather than an observed corruption, and the
  distinction is worth keeping straight. The paths that would reach it are minus-strand transcripts
  (`transcriptome.py:33`), inverted SV segments (`rearrange.py:148`) and fusion partners, all of which feed
  delivered reads. But the one strand-flipped case actually found in the data runs the other way: chr3's
  single `B` appears as `V` on minus-strand reads, which is the *correct* complement, produced by Badread's
  own strand handling. So the latent defect is real and the delivered evidence for it is not; normalising
  at `Genome.seq` removes the class either way, because `revcomp` then only ever sees ACGTN.

  Tracing that `V` is also what caught an error in this section's first draft. `V` appears in no reference
  -- not GRCh38, not the viral set -- so it looked like a third source. It is chr3's `B` reverse
  complemented, and the two reads carrying it sit at one locus with identical flanks.

### 17.2 N, not a definite base

They become `N`. Resolving each code to one of its constituent bases would be more realistic, but it would
put a definite base at a position no truth table records, and a caller would report it as a variant absent
from the truth VCF. That is the §15 mistake in miniature -- writing something into the sequence that the
truth set does not account for. Callers skip N.

`genome.normalize_bases` does the translation, applied at `Genome.seq`, which is the single chokepoint for
reference access, plus the two viral fetches that do not go through it (`junctions.viral_junctions` and
`rna_assembly.viral_records`). Verified against the real reference: chr1 and chr3 both go from the counts
above to clean. This is the §15.2 shape of fix again -- one place that everything passes.

### 17.3 Why QA fails on any non-ACGTN character, in every arm

**This section previously argued for a WARN tier, and that argument was wrong. It is kept here, as the
reasoning it was, because the way it failed is the useful part.**

The original rule made the verdict depend on who reads the file:

| characters | arm | verdict (ORIGINAL, SUPERSEDED) |
|---|---|---|
| `*`, `<DEL>`, breakend notation | any | **FAIL** -- a symbolic allele; a generator defect |
| `R Y S W K M B D H V` | 10x GEX, 10x TCR | **FAIL** -- Cell Ranger refuses the run on one character |
| `R Y S W K M B D H V` | everything else | **WARN** -- reference ambiguity; clears on next rebuild |

The justification was that a FAIL nobody acts on teaches people to ignore failures, and that for the DNA
arms a FAIL would be exactly that, since "minimap2, pbmm2 and bwa all tolerate ambiguity codes, the rate
is ~2e-7 per base, and the arms clear whenever each is next built".

Every clause of that is true. The conclusion still did not hold, because the premise was **an enumeration
of the consumers I happened to know**, and a reference dataset does not get to decide what reads it. It
was falsified within a day, by §17.6: OptiType's `razers3` aborts while loading its first chunk --

```
seqan::ParseError: Unexpected character 'Y' found.
```

-- because SeqAn's reader accepts only A, C, G, T and N. It killed HLA typing on the ds-01 normal exome
through all seven retries, in the arm the table above had classified as tolerant, while every aligner in
the same run read the file without complaint.

The rule is therefore unconditional:

| characters | arm | verdict |
|---|---|---|
| anything outside `ACGTN` | **any** | **FAIL**, naming which of the two causes it is |

There is no WARN tier. The cost of the absolute guarantee is low -- `genome.normalize_bases` removes the
codes at source, so the only arms that can fail are those built before it, which need rebuilding anyway --
and the cost of the conditional one was a user's pipeline failing seven times on data we had checked and
passed. Tolerating a defect because the tools *we* tested survive it is how both §15 and §17 reached
someone else's run instead of being caught here.

### 17.4 What still carries them

Measured, not inferred. A scan of every ONT WGS and exome deliverable in both datasets (80,000-read sample
per file) found:

| arm | files carrying codes | note |
|---|---|---|
| ds-01 ONT WGS | 17 | chr2, 3, 6, 7, 9, 10, 12, 13, 16, 17, 21, 22, X |
| ds-02 ONT WGS | 19 | same mechanism, different seed |
| ds-01 exome | 1 | `chr21_tumor_R1`, a single `M` in 80,000 reads |
| ds-02 exome | 0 | at this sample size |

### 17.5 The normalisation works, and ds-01's arms are a per-task mixture

An accident of timing produced a clean natural experiment. The normalisation was committed at 22:19:57,
every job of the 2026-10-08 rebuild was submitted before it, and Python imports its modules when a process
starts -- so within a 48-task array, tasks scheduled before that minute ran the old code and tasks
scheduled after ran the new one. For the ds-01 PacBio array, **28 tasks started before and 20 after**.

chr10 appears twice in that array, once per library, on either side of the line. Same chromosome, same 36
reference positions, same reference file; the only difference is which code the process loaded:

```
chr10 tumour  (task 10, started 21:57:43, old code)   73 Y  50 R  36 W  31 M  27 K  6 S  2 V  2 B
chr10 normal  (task 34, started 22:26:46, new code)   none
```

227 characters against zero. That is the normalisation verified on delivered data rather than on a unit
test, and the character counts are themselves consistent with §17's complement-class argument -- Y/R at
73/50, M/K at 31/27, W and S self-complementing, and the B/V pair at 2/2.

It also means **no arm of ds-01 is uniformly normalised**, and which tasks are depends on when SLURM
happened to schedule them. When this was written, §17.3 made that a WARN rather than a defect outside the
10x arms, and the conclusion drawn here was that uniform normalisation "is not worth doing on its own
account". **§17.6 overturns that.** The mixture is a defect in every arm that carries a code, the dirty
units have to be rebuilt, and §17.6.3 records which they are and how they were identified -- by complete
measurement, not by this inference.

Illumina WGS and HiFi WGS were not scanned exhaustively; by the mechanism they carry codes at a rate
between the exome's and ONT's, since they are whole-genome but short or shorter.

The exome hit is the one that matters for the decision in §17.3, because it shows short reads are not
immune and therefore that a sampled zero on a 10x arm is not evidence of a clean library.

So the 10x arms were checked properly rather than sampled. **Both ds-02 GEX R2 libraries are clean over
their entire length** -- every read of the ~140 M-read full release and the ~50 M-read chr1to6 subset, zero
non-ACGTN characters:

```
IGI-SYN-SEQ-02-GEX_S1_L001_R2_001.fastq.gz           non-ACGTN: NONE   (full library, 5.0 GB)
IGI-SYN-SEQ-02-chr1to6-GEX_S1_L001_R2_001.fastq.gz   non-ACGTN: NONE   (full library, 1.9 GB)
```

Cell Ranger will therefore run on ds-02 as delivered, and §17.3's FAIL rule for the 10x arms is a guard
against a future build rather than a description of a current failure. The reason the exome can carry a
code while GEX does not is that a GEX read has to come from an *expressed* transcript, so one of the 94
positions must fall inside an expressed exon, where exome capture only requires it to fall inside a
captured one.

### 17.6 razers3, and three defects in the check that was supposed to catch this

Reported from downstream on 2026-10-09: `optitype_razers3` failed on `nd-wes-normal`, all seven attempts,
exit 1, aborting while loading its first 10M-read chunk with `seqan::ParseError: Unexpected character 'Y'
found`. The report did not name the dataset and **it is ds-02**, not ds-01 as I first assumed -- see
§17.6.4, where the character itself turns out to identify the dataset. The diagnosis that came with it was correct in every particular -- the codes come from the
reference rather than the VCF, `Genome.seq` returned the fetched sequence unchanged, the `*` fix's
`EditSet` guard validates VCF alleles and not reference bases, and the proposed fix was to translate
non-ACGTN to N at the `fetch(...).upper()` return in `genome.py`.

That is the fix that had already been committed, at that exact line, in `6ad1796` -- the report was
written against the pre-fix file. The useful content of the report was therefore not the fix but the
**evidence that two of my judgement calls were wrong**, and a LENS-side `tr` to N was correctly declined
as masking a data problem.

#### 17.6.1 The verdict was wrong

See §17.3. razers3 is the consumer the WARN tier assumed did not exist.

#### 17.6.2 The check sampled, and never read R2

`check_alphabet` had been reading 400,000 lines -- 100,000 reads -- off the front of each file. The report
put the exome rate at "one Y and one M in the first 2M reads", which is the whole problem: only 94
reference positions are ambiguous, a targeted assay covers few of them, and the resulting rate is about
**one offending read per million**. Measured on the library that broke razers3:

```
IGI-SYN-SEQ-01_chr10_normal_R1.fastq.gz   1,860,880 reads
  complete scan : R x1
  100k sample   : none          <-- what the check reported
```

A sample can witness contamination. It cannot establish absence at a rate below its own resolution, and
absence is precisely what every consumer of these files depends on. The check now counts completely.

**The library that actually aborted razers3 settles the argument past any doubt.** Complete count of
ds-02's staged normal exome, the file the failing run opened:

```
ds-02 normal R1   32,391,933 reads   Y x1   M x2   B x1   W x1
ds-02 normal R2   32,391,933 reads   Y x2   M x2   S x1   W x1
```

**One `Y`, in 4,858,789,950 bases.** That is 2.06e-10 per base, and it failed HLA typing seven times. The
reporter saw "one Y and one M in the first 2M reads" and that is the entire library's worth of `Y`. The old
100,000-read sample covered 0.309 % of the file, so it would have reported `none` **99.69 % of the time** --
and a sample ten times larger would still miss it nine times in ten. There is no sample size that makes
this detectable short of reading the whole file, which is the definition of the thing a sample cannot do.

Note also what is *absent*: no `*` anywhere in ds-02, as expected from its SHAPEIT5-normalised VCF, which
is what makes an ambiguity code the first illegal character razers3 meets there and is how the dataset was
identified (§17.6.4).

Two further gaps found while fixing that one:

- **R2 was never examined.** The globs ended at `*_R1.fastq.gz` and `*_R1_001.fastq.gz`, so half of every
  paired library went unread -- including the 10x R2 that carries the cDNA and is the only mate Cell
  Ranger aligns. The earlier full-library 10x verifications in §17.5 happened to be done by hand on R2;
  the automated check could not have reproduced them.
- **A read failure was indistinguishable from a clean library.** The complete scan runs without `head` in
  the pipeline so `pipefail` can stay on, and a decompression or `samtools` error is now reported as
  `FAIL (could not read the file)` rather than as zero offences.

Completeness had to be made affordable or it would simply be skipped, which is how a check stops being a
check. The scan's inner loop tests `/[^ACGTNacgtn]/` before calling `gsub`, because `gsub` rebuilds the
string on every read it touches:

| inner loop | one exome library (1.86 M reads) | result |
|---|---|---|
| `gsub` on every read | 105 s | `R x1` |
| regex pre-test first | **11 s** | `R x1` |

I found this the honest way: my first pass over the 3.1 GB reference used `gsub` unconditionally and ran
for over ten minutes before I killed it; with the pre-test it is 32 s.

#### 17.6.3 Which units actually need rebuilding, by measurement

The 94 ambiguous positions are not spread evenly, so the repair can be targeted. Counted fresh from the
build reference (`Homo_sapiens.assembly38.fa`, the FASTA the generators read -- not the `noalt` build):

| chrom | n | breakdown | | chrom | n | breakdown |
|---|---|---|---|---|---|---|
| chr10 | 36 | R13 Y8 W6 K4 M3 B1 S1 | | chr12 | 3 | Y2 M1 |
| chr17 | 12 | Y5 R3 K2 S1 W1 | | chr13 | 3 | Y2 K1 |
| chr2 | 9 | Y4 W2 K1 M1 R1 | | chr21 | 3 | M2 R1 |
| chr3 | 7 | Y3 W2 B1 R1 | | chr9 | 3 | Y2 R1 |
| chr22 | 5 | R2 Y2 W1 | | chr1 | 2 | M1 R1 |
| chrX | 5 | Y2 R1 S1 W1 | | chr16 | 1 | R1 |
| chr7 | 4 | Y2 R1 S1 | | chr6 | 1 | Y1 |

**No ambiguous position exists on chr4, chr5, chr8, chr11, chr14, chr15, chr18, chr19, chr20 or chrY.**
The DNA arms are generated per chromosome, and each task reads only its own chromosome, so those ten
chromosomes cannot carry a code and their tasks do not need re-running -- 10 of 24 chromosomes, which is
42 % of the per-chromosome tasks in every DNA arm.

That is an inference, though, and §17.6.2 is a lesson about trusting inference over measurement. So the
rebuild set is decided by `jobs/92_scan_alphabet.sbatch`, which counts every base of all 612 delivered
files (~1.3 TB) 96-wide in about 40 minutes, against ~33 h serially. It scans the **per-chromosome units
rather than the merged libraries**, because those units are exactly the array tasks that build them: a
dirty file names the task to re-run. It also catches anything the chromosome inference would miss, such as
the viral reference's 497 codes reaching an RNA arm, where they do not arrive by chromosome at all.

#### 17.6.4 The rebuild regenerated the reads; the libraries a consumer opens are nine days older

The most consequential thing found while answering "so are the ds-01 files valid now?" is not about the
alphabet at all.

The 2026-10-08 rebuild regenerated the **per-chromosome** reads of every arm. No merge re-ran afterwards.
The deliverables are the *merged* libraries, and the staged inputs are symlinks to them, so every file a
consumer actually opens still dates from before the rebuild:

```
merged/ (exome)                      09-30 20:27      per-chromosome wgs inputs   10-09 05:09
ont_wgs_merged/                      10-06 15:42      per-chromosome pacbio       10-09 01:26
pacbio_merged/                       10-07 09:51
{wes,wgs,ont_wgs,pacbio}_chr1to6/    10-08 16:32-18:45
```

Each stage does compare mtimes and would have refused to ship stale output -- that guard exists because
this build shipped stale data twice already (§11) -- so nothing would have been *delivered* wrongly. But
"all nine arms completed, no failures" is not the same statement as "the release is current", and reading
it as the latter is what the question exposed.

This is also how the razers3 report resolves. The staged exome both datasets' symlinks resolve to is the
Sep 30 merge, and complete counts of those two libraries disagree in a way that identifies the dataset:

```
ds-01 normal R1   47,074,635 reads   * x4433   R x1   K x2
ds-01 normal R2   47,074,635 reads   * x4580   W x1   M x1
```

ds-01's exome contains **no `Y` at all**, so it cannot be the library that aborted on `Y`; ds-02's VCF is
SHAPEIT5-normalised and carries no `*`, so an ambiguity code is the first thing razers3 would meet there.
The nextflow log confirms it independently -- `Unexpected character` appears only under
`lens-v2.0.0-dev-igi-syn-seq-02`.

Two things follow, and the second is the uncomfortable one:

- **ds-01's staged exome would have failed razers3 too**, on a `*` rather than a `Y`, and about 4,500
  times more often. Which dataset reported first is an accident of which run reached OptiType.
- **Those ~9,000 `*` characters are the §15 defect, still sitting in a staged library on 2026-10-09**,
  nine days after it was diagnosed and a day after it was fixed and the reads were regenerated. The fix
  was real and the regenerated reads are clean; the delivery path was never re-run. A fix that has not
  reached the file the consumer opens has not reached the consumer.

`qa_release.check_currency` now asks this of the release as a whole, because a per-stage mtime guard only
fires when that stage runs and the failure here was a stage *not running*. Run against the tree as it
stood, it reports **12 of 16 assembled deliverables stale** -- two of which I had not found by hand:

```
merged/ds-01          194.6 h      pacbio_merged/ds-02    66.7 h
wgs_merged/ds-01      112.6 h      wgs_merged/ds-02       45.6 h
ont_wgs_merged/ds-01   76.9 h      ... 7 more, to wes_chr1to6/ds-01 at 1.8 h
```

A PASS from it is not a validity claim, and the clearest case is `merged/ds-02`: it passes because its
exome inputs are also from Sep 30, and that is the library that aborted razers3. Currency and validity are
separate questions -- §17.6.2's check answers the second.

#### 17.6.6 Normalising to N makes ART mask the window, which is a real side effect

The rebuilt exome merges came out with different read counts, and the difference is not noise:

```
ds-01 normal   47,074,635  ->  47,074,726   (+91)
ds-02 normal   32,391,933  ->  32,391,905   (-28)
```

ds-01 gaining is expected -- the `*` fix (§15) restored 960,223 reference bases that had been silently
deleted, so there is more territory to capture. **ds-02 losing reads needed explaining**, because ds-02
has no `*` anywhere and `normalize_bases` does not change sequence length. It is `art_illumina`:

```
-nf  --maskN    the cutoff frequency of 'N' in a window size of the read length for masking genomic
                regions.  NOTE: default: '-nf 1' to mask all regions with 'N'.
```

**ART's default masks every region containing a single N within a read length.** Turning an ambiguity code
into an N therefore does not produce a read with an N in it -- it removes the reads over that window
entirely. So every ART-based arm (exome, Illumina WGS, both 10x arms) now has a ~150 bp coverage hole at
each of the 94 ambiguous positions, and ds-01's +91 is the net of restored territory minus those holes.

This is a trade, and it is worth stating which way it was made and why it was not re-made:

| | delivered bases | coverage at the 94 positions |
|---|---|---|
| `-nf 1` (current) | no ambiguity codes, no N from this source | ~150 bp hole per position in short-read arms |
| `-nf 0` | reads carrying N | continuous |

N is in the legal alphabet, so `-nf 0` would also satisfy razers3 and Cell Ranger -- both accept N. The
argument for it is that an artificial zero-coverage window is a stranger artefact in a truth set than a
read with an N, and the long-read arms are inconsistent with the short-read ones either way, since Badread
does not mask and its reads do span these positions carrying N.

**Not changed, deliberately.** The magnitude is 28-91 reads in 32-47 million, and ~14 kb of masked window
genome-wide; acting on it would mean rebuilding every ART arm a third time for an effect four orders of
magnitude below any measurement the release makes. It is recorded here as a known artefact and an owner
decision rather than silently chosen: if the zero-coverage windows matter for a CNV or coverage-uniformity
check, `-nf 0` is a one-flag change and a full rebuild.

### 17.6.5 The scan reported COMPLETED having skipped 36 files

The release-wide scan finished `96 COMPLETED`, no failures, and had examined **576 of 612 files**. Six
tasks wrote one result line each instead of six or seven:

```
[1] IGI-SYN-SEQ-01_chr1to6_kinnex_bulk_segmented.bam -> 5610724   *=11
slurm_script: line 48: read: read error: 0: Stale file handle
SCAN TASK 1 DONE
```

Every task would build the shared file list via tmp+`mv` if it found none. The `mv` is atomic, so that
looked safe -- but a task that already had the list **open** lost its NFS file handle the moment another
task's `mv` replaced the inode. A `while read` loop treats a failed read as end of input, so the loop
exited normally, the script printed `DONE`, and the exit status was 0.

**This is the defect the scan exists to find, occurring in the scan.** It is the same shape as every other
one in this release:

| where | reported | actually |
|---|---|---|
| stage guards (§11) | success | skipped the rebuild because an output existed |
| `check_alphabet` (§17.6.2) | `none` | sampled 0.3 % of a library that aborts razers3 |
| overnight rebuild (§17.6.4) | nine arms COMPLETED | no merge ran; deliverables nine days stale |
| this scan | 96 COMPLETED | 36 files never examined |

Each one reported success without having done the work, and each was caught by something other than the
check itself. Three changes, the third being the general one:

- **One writer.** Task 1 builds the list and nobody else writes it, so no inode is replaced under a
  reader.
- **Read it once.** `mapfile` pulls the list into memory before any scanning, so no descriptor stays open
  across the scan and nothing done to the file afterwards can truncate the loop.
- **Completeness is part of the result.** The task counts what it was assigned, counts what it finished,
  and exits 1 on a mismatch. "36 files went unexamined behind exit 0" must not be expressible, and the
  only way to get that is for the job to assert its own coverage rather than infer it from not having
  crashed.

The run also produced **43 `ERROR` rows** -- 35 exome, 8 PacBio -- files being rewritten by the concurrent
rebuilds as the scan read them. That is `pipefail` doing its job: without it the truncated read would have
reported *clean*, which is the dangerous answer rather than merely a wrong one. They are re-scanned once
the rebuilds drain.

## 18. Regression tests for the guards

`catalog/tests/test_guards.py` pins down the guards added on 2026-10-08 and 2026-10-09. It needs no
cluster and no data, takes 0.2 s, and runs either as `python3 catalog/tests/test_guards.py` or under
pytest. **16 tests.**

Each guard is tested because its entire value is doing what it claims, and this build has three times now
shipped or graded data behind a check that did not:

| test | what would otherwise go unnoticed |
|---|---|
| `check_alphabet` verdicts | a `*` passing, or an ambiguity code being tolerated in any arm -- the WARN tier razers3 falsified (§17.3) |
| the scan is complete, not sampled | the check reverting to a sample, which reported `none` on the library that aborted razers3 (§17.6.2) |
| both mates are examined | R2 going unread, as it did -- the only mate Cell Ranger aligns |
| `sort_buffer_mb` | the buffer drifting back to something the allocation does not bound (§16) |
| `normalize_bases` | an ambiguity code dropped from the translation table (§17) |
| `revcomp` after normalisation | the uncomplemented-ambiguity path reopening |
| `rescale_quality` is an integer dB shift | the per-base form creeping back, which sits on the knife edge at scale 8.9125 (§14.3) |
| `rescale_quality` saturates | the reasoning for 10.0 over the measured 5.15 being lost |
| `check_currency` | a stage not running, leaving a deliverable older than its inputs (§17.6.4) -- the one failure mode no per-stage guard can see |
| SAM `*` is not a base | the placeholder for "no sequence stored" being graded as a symbolic allele |
| `drop_empty_records` | a zero-length skera segment shipping, and `@RG`/`PU` being lost in the rewrite |
| ART strand recovery | R2 going back to whatever strand ART drew (§19) |
| `art_chunk_index` | positional pairing returning, which shifts the truth map after a skipped window (§19.4) |
| the R2 strand check | an unstranded library passing QA |

The suite is checked by mutation rather than only by running it green, because a test that cannot fail is
worth nothing. Each line below is a real edit to the source, the suite run, and the edit reverted:

```
baseline                              16/16
the scan samples by default again     15/16   <- the §17.6 defect, reintroduced
the globs stop at R1 again            14/16
the WARN tier restored for DNA arms   13/16
sort-buffer cap removed               15/16
normalisation table drops V and B     15/16
Phred shift forced to 0               14/16
currency comparison never fires       15/16
currency check iterates nothing       15/16
strand check never fails              15/16
orientation made a no-op              14/16
chunk index always returns 0          15/16
quality not reversed with the read    15/16
```

One procedural note, because it cost me a check twice -- I made the same mistake again while mutating the
R2 strand check: **commit before mutating.** I reverted a mutation
with `git checkout --` on a file whose new function was not yet committed, and discarded the function along
with the mutation. Everything above was re-measured with the tree clean first.

The WARN mutation breaking three tests rather than one is the useful signal: the verdict is asserted per
arm, in aggregate, and in the wording that names razers3, so restoring the tolerant rule cannot pass by
satisfying one of them.

`revcomp("ACGTRY") == "YRACGT"` is asserted deliberately, documenting the untreated behaviour rather than
the desired one, so that anyone who fixes `COMP` properly is told that this test encodes the old contract.

## 19. 10x R2 was unstranded, because ART drew either strand and `-na` discarded the record

The third generator defect, and the second reported by a downstream consumer rather than caught here.

### 19.1 What failed

`cellranger_count` on ds-02 `ar-gex-tumor`, four attempts, exit 1:

```
Unable to distinguish between [SC5P-R2, SC3Pv2] chemistries based on the R2 read mapping
Total Reads = 100000   Mapped reads = 92806   Sense reads = 45140   Antisense reads = 44751
```

Cell Ranger infers chemistry from R2 strand bias -- a real 5' v2 library is almost entirely antisense, a
3' library almost entirely sense -- so a coin flip matches no chemistry and the pipestance stops before
counting a single read. Nothing else was wrong: the metadata says 10x 5' v2 and R1 is the expected 26 bp.

### 19.2 Cause

Both `run_tenx_gex.py` and `run_tenx_tcr.py` build an ART input FASTA of sense 5' windows and run

```
art_illumina ... -l 90 -ss HS25 -rs <seed> -na
```

`art_illumina` samples **either strand with equal probability**, and `-na` suppresses exactly the ALN file
that records which strand each read was drawn from. Whatever ART emitted was written straight out as R2,
so the orientation was lost at the point it was decided.

### 19.3 The fix, and two things about the method

Drop `-na`, read the strand from the ALN, and orient every R2 antisense (`tenx.orient_antisense`),
reversing the quality string alongside the sequence. Verified through the real code path on 400 ART reads:

| | sense | antisense |
|---|---|---|
| before | 217 | 183 |
| **after** | **0** | **400** |

Two measurements that shaped the method rather than being assumed:

- **Reads are bit-identical with and without `-na`** at the same `-rs`, checked before writing the fix.
  So the ALN costs nothing in reproducibility -- `-na` was never buying anything but a deleted file.
- **Recovering the strand by substring test does not work.** The obvious alternative -- ask whether the
  read or its reverse complement is a substring of the window -- holds only for error-free reads, and
  under HS25 most reads carry an error. The ALN is exact.

The direction is antisense because that is what 5' chemistry produces: the barcode and UMI are
incorporated at the transcript's 5' end by template switching, so R1 reads the 5' end in sense and R2
reads back toward it. Cell Ranger's own definitions encode this -- SC5P-R2 expects antisense, SC3Pv2
sense -- and its detector decides between them on the observed bias.

### 19.4 A second defect in the same loops

Both builders write the ART input as `>m{i}` indexed over the chunk, but **skip** any record whose window
is shorter than the read length:

```python
w = five_prime_window(seq_by_rec[rec])
if len(w) < R2_LEN:
    continue                      # record i is never written
```

and then paired the k-th read in the FASTQ with `chunk[k]`. One skipped short transcript therefore shifted
**every subsequent read onto the wrong barcode, UMI and truth-map record** -- a silent truth corruption,
not a read defect, so no alphabet or length check could ever have seen it. Both loops now key on the index
ART carries through in the read id, which removes the assumption that the FASTQ is dense.

### 19.5 The check that should have existed

`qa_release.check_tenx_r2_strand`, and the useful property is that it needs **no reference and no
aligner**: reads sharing a truth-map record were drawn from the same 5' window, so they must agree in
orientation. Under a random strand draw an informative pair disagrees half the time; in a correct library,
never. It therefore detects the defect without knowing which direction is correct -- the direction is
asserted separately, in the generator, against Cell Ranger's definitions.

Run against the delivered libraries it fails all six at a coin flip, which also settled that **TCR is
affected rather than merely suspected** (the report could not confirm it, since `cellranger vdj` had not
been reached):

```
ds-01 GEX full      2006 same / 1996 opposite        ds-01 GEX chr1to6   1994 / 2007
ds-02 GEX full      1997 same / 2003 opposite        ds-02 GEX chr1to6   2018 / 1982
ds-01 TCR           2184 same / 2233 opposite
ds-02 TCR           2290 same / 2264 opposite
```

One note on building that check, because it is the same trap in miniature: my first test fixture made its
window from `"ACGT" * 40` and `"GATC" * 40`, and **each of those repeats is its own reverse complement**,
so every seed matched in both orientations and the check reported PASS on a deliberately unstranded
library. The fixture was wrong, not the check. A palindromic sequence is exactly the input that makes an
orientation test vacuous, which is a reason to build fixtures from random sequence rather than from
something readable.

### 19.5.1 Verified on the rebuilt libraries, and a stale-derivative catch

Re-run after the GEX rebuild (`11578048`, both datasets, ~6 h 55 each), the same check now separates the
rebuilt libraries from the derivatives cleanly:

```
ds-01 GEX full      4004 same / 0 opposite    PASS        ds-01 GEX chr1to6   1993 / 2007   FAIL
ds-02 GEX full      4030 same / 0 opposite    PASS        ds-02 GEX chr1to6   2024 / 1977   FAIL
ds-01 TCR           6189 same / 0 opposite    PASS
ds-02 TCR           4553 same / 0 opposite    PASS
```

This is the **first direct evidence on GEX**. Before the rebuild only TCR could be shown correct, via the
shipped `cdr3_nt`; GEX direction is still not assertable from the truth map (§20.1), but orientation
*consistency* is, and 4004/0 against a prior 2006/1996 is the whole distinction between a stranded and an
unstranded library.

The two FAILs are the chr1to6 GEX subsets, dated Oct 8 16:38 against a full GEX rebuilt Oct 9 18:24 --
**stale derivatives of the unstranded build, not a defect in the fix.** `90_subset_chr1to6` carries no
skip guard and regenerates unconditionally, and it works by filtering the source FASTQs
(`subset_chr1to6.filter_paired`) rather than re-simulating, so the subsets inherit the orientation of
whatever they are built from and will pass once the driver reaches that stage.

Worth keeping as a pattern: a content check found a currency problem. `check_currency` exists precisely
because a deliverable can be valid and obsolete at once, and here the orientation check reported the same
staleness independently, from the data rather than from mtimes.

### 19.6 What this costs

GEX and TCR regenerate for both datasets -- `32_tenx_gex --array=1-2`, `33_tenx_tcr --array=1-2`. The ~7 h
GEX arm is the long pole. Note that the 10x arms were the ones previously verified **clean** on the
alphabet by complete count, which is worth stating plainly: a library can be correct in every base and
still be unusable, and no amount of checking the alphabet would have found this.

## 20. What is still not checked

Asked directly whether the next build will have the same problems. The three reported defects will not
recur silently -- each is fixed at source, each has a check, a test and a measured mutation, and the
alignment check of §19.7 would independently catch two of the three. But that is not the same as saying
the next build is clean, and the honest reason is visible in how all three were found: **a consumer hit
them, because nothing here asserted the property.** Every check in this document was written after a
failure. So the useful thing to record is not the list of what is now checked but the list of what is
still not, because that is where the next one will come from.

### 20.1 Unasserted properties, as of 2026-10-11

| property | state | why it matters |
|---|---|---|
| truth-map bijection | **not checked** | every read name should appear exactly once in the truth map and vice versa. Resolution is checked; bijection is not, so a duplicated or orphaned mapping passes |
| read-name uniqueness per delivered library | **partial** | the merges prove it for the arms they build; no release-level check covers the rest |
| designed small variants actually present at the designed VAF | **partial** | acceptance checks allele fractions by tier, on some chromosomes. §19.4's junction defect was found through exactly this check failing, so the coverage of it is the live question |
| insert-size distribution shape | **not checked** | the mean is measured; a bimodal or truncated distribution would pass |
| 10x barcode whitelist membership | **now checked** | every distinct barcode in the first 100,000 reads of all four 10x libraries is a member of the real 737,280-barcode v2 whitelist (GEX 11/11, TCR 80/80, both datasets). Sampling is sound here and not for IUPAC: a generator drawing from the wrong source fails everywhere at once, not once in billions of bases. The whitelist `paths.yaml` names is 12,533,760 bytes / 737,280 lines. I had recorded it as "only 139 bytes, a placeholder" -- that was the length of a SYMLINK's target path, which `stat -c %s` reports instead of the file's size; `stat -Lc %s` or `wc -l` shows the real thing |
| GEX R2 direction on delivered data | **checkable, not yet checked** | recorded as *not checkable* on the grounds that its truth map carries a record id rather than sequence. True of the map alone, and too strong: the record names a transcript, the GTF gives that transcript's strand, so aligning R2 and asking whether it is antisense to its OWN gene settles direction. What cannot settle it is the genomic plus fraction, which is ~0.5 for a stranded GEX library because its genes sit on both strands -- that mis-banding failed two good libraries (§20.3) |
| Kinnex primer structure | **known gap** | the synthetic Kinnex bulk reads carry no primers; real Iso-Seq reads do |
| coverage uniformity and the CN ladder genome-wide | **partial** | per-tier allele fractions are checked at designed sites, not coverage across the genome |
| the delivered allele fraction against the design, with no aligner in the path | **now checked** | `truth_af.py` reads it out of the truth map's own read counts: the copies carrying a variant over every copy of the interval. Added 2026-10-11 after two failed checks on a correct release turned out to be measuring the design, the generator, bwa and samtools' BAQ default all at once (§23) |
| the ~150 bp ART masking holes at the 94 IUPAC positions | **known, documented** | §17.6.6; a deliberate trade, not yet an owner decision |
| chr1to6 truth consistency against the full release | **not checked** | the subsets are re-cut, and nothing asserts that a subset's truth is the full release's truth restricted |
| bulk RNA strandedness | **measured, now stated** | salmon's `-l a` detection, over the chain LENS actually runs, calls both bulk RNA libraries unstranded (`IU`; §20.5). Nothing asserts it and nothing needs to while the consumer auto-detects -- but a manifest or config that declared a stranded protocol for this arm would be declaring something false |
| the preflight invokes each tool the way LENS does | **partial** | bulk RNA was running a salmon mode LENS never calls, against a path that could not satisfy it, so the row could not have passed on any release (§20.5, fixed). The other eleven rows were written against their module scripts; nothing re-reads those scripts when a module changes, so this can rot again silently |
| every designed expression class reaches the RNA library | **now assertable** | this is the only statement in the release that ERVs, splice isoforms and CTAs reached the reads at all -- no chr1-to-6 slice carries them and the exome acceptance cannot test an expression class -- and `class_presence.py` reported it without being able to fail: an empty manifest gave an empty verdict and a job that printed DONE. It now exits 2 when nothing was measured, when a designed class has no record, or when a designed class's records are wholly silent; a class that is merely thin stays a number, because the expression floor is supposed to leave records silent (§22.2) |
| chr1to6 subset newer than the full it was filtered from | **now checked** | was the widest hole in this table and not in it: `check_subset_currency`, added 2026-10-10 after it had already shipped four defective deliverables. See §20.2 |

### 20.2 The hole that was not in this table

On 2026-10-10 a complete alphabet scan found `*` characters in ds-01's chr1to6 RNA -- in all
29,234,616 records of both mates -- two days after that defect was fixed and the full RNA regenerated.
Sampled scans then found the same in ds-01's chr1to6 ONT bulk RNA and ONT sc RNA, and the orientation
check found both chr1to6 GEX subsets still unstranded. Four defective deliverables, one cause:

**the subset was filtered from the full before the full was fixed, and nothing ever re-cut it.**

`check_currency` could not see any of it. It compares an assembled deliverable against the
per-chromosome directory it was built from, which covers wes, wgs, ont_wgs and pacbio. The other six
arms store the chr1to6 file *beside* its source in one directory, so there is no input directory and
`ASSEMBLED_FROM` cannot express the relationship. The check reported 14 of 16 stale that morning and
was right about all 14 -- while being structurally blind to the four that actually mattered, because
they were not in its model of the release at all.

`check_subset_currency` closes it, and the cost comparison is the lesson. Finding these by content took
a complete 231 M-record scan plus four sampled scans, several hours of wall clock. The mtime comparison
reports every one of them in under a second:

```
rna/ds-01            subset Oct 8 16:38  source Oct 9 08:08   FAIL stale by 15.5 h
ont_sc_rna/ds-01     subset Oct 8 16:29  source Oct 8 20:33   FAIL stale by  4.1 h
ont_bulk_rna/ds-01   subset Oct 8 16:48  source Oct 8 23:40   FAIL stale by  6.9 h
tenx_gex/ds-01       subset Oct 8 16:38  source Oct 9 18:24   FAIL stale by 25.8 h
tenx_gex/ds-02       subset Oct 8 16:38  source Oct 9 18:28   FAIL stale by 25.8 h
```

Two things worth keeping from how this went. **Sampling was the right tool here and the wrong tool for
IUPAC**, and the difference is frequency, not rigour: the `*` allele comes from 2.65 % of the HG002 Q100
records, so when present it is in thousands of reads and a 1 M-read sample is conclusive; a single `Y`
in 4.86 Gbase defeats any sample, which is why `check_alphabet` is complete. Choosing between them
requires knowing the defect's prevalence, not a general preference.

And **only ds-01 was ever affected by `*`**, in every arm, because the defect came from HG002's Q100
VCF and ds-02's baseline is IPISRC044. Every ds-02 file measured clean -- chr1to6 and full, RNA and both
ONT arms. A per-dataset defect looks like a flaky check until its source is named.

### 20.3 A band copied by analogy failed two correct libraries

`check_alignment` banded `plus_strand_fraction` at 0.00-0.15 for both 10x arms, and the reasoning was
written down: the rebuilt TCR measures 0.000, the library Cell Ranger refused measured about 0.5, so a
figure near 0.5 means unstranded. That is sound for TCR and false for GEX, and the rebuild proved it --
the two GEX libraries, independently verified stranded at 4004/0 and 4030/0 molecule-mate consistency,
measured 0.50219 and 0.50826 and FAILED.

The quantity is the fraction of reads on the **genomic** plus strand. TCR reads come from TRA and TRB,
whose transcripts sit on one strand, so antisense R2 maps minus almost everywhere and 0.000 is real.
GEX reads come from genes across the genome, roughly half on each strand, so antisense R2 maps plus for
the minus-strand genes and minus for the plus-strand ones. A correctly stranded GEX library measures
about 0.5 -- which is also what an unstranded one measures. The number carries no signal here, so it is
not banded any more, rather than banded more loosely.

The lesson is narrower than "measure, don't guess", because this band *was* measured. It was measured on
one arm and carried to another whose geometry differs, and the write-up recorded the measurement while
dropping the condition it depended on. §17.3 is the same shape -- a WARN tier justified by an
enumeration of the consumers I happened to know -- and so is §21.5, where I predicted the exome junction
counts would rise by carrying a 5 Mb interval's collision rate onto a 5 kb one.

### 20.4 The pattern worth acting on

Three of the four defects I found in my own work this release were in the CHECKS, not the data: the
alphabet check sampled 0.3 % of a library, the release scan reported 96 COMPLETED having skipped 36
files, and the BAM check called all 12 delivered BAMs truncated because it omitted `-u`. My checks have
been wrong about as often as the generator has.

That is the argument for the one thing that would change the odds more than any further check written
here: **run the consumer on a slice before delivering.** Every one of the three defects was found by
LENS, in minutes, on data that had passed everything this release asserts -- the `*` by Cell Ranger, the
IUPAC by razers3, the orientation by Cell Ranger's chemistry detector. The chr1to6 release exists and is
2.5x smaller than the full one (chr1-6 is 1.232 Gb of 3.088 Gb of primary sequence, 39.9 %; an earlier
version of this line said "~8x", which no measurement supports). A LENS run over it, as a gate before the full release is staged, tests
every assumption at once, including the ones nobody has written down.

That is a decision for the owner rather than something to adopt unilaterally, because it costs a pipeline
run per build and it couples the release to a specific consumer version. It is recorded here as the
highest-value change available, not as a plan already made.

### 20.5 The consumer preflight ran a mode the consumer never runs

§20.4 argues that running the real consumer is worth more than any further check written here. It is,
and this is the condition it depends on: a preflight is only as faithful as its invocation.

Two of the fourteen preflight rows were red, and had been since the stage was written. Both were salmon
on bulk RNA, both exited 1 with no parse-error signature, and the report said what it was designed to
say -- *check its reference and resources before blaming the reads*. The reference was the problem, but
not in a way that pointed anywhere useful:

    salmon quant -i <path> -l A -1 R1 -2 R2 --validateMappings
    Error: .../references/GRCh38.GENCODEv37/versionInfo.json doesn't seem to exist.
           Please try re-building the salmon index.

The path is a reference bundle, not a salmon index, so the row could never have passed. More to the
point, **LENS does not run salmon that way.** `rna_quant.nf` calls `gffread_make_tx_fa` and then
`salmon_aln_quant`, whose script line is

    salmon quant --threads N -t <transcript fasta> -l a -a <alignment>

alignment-based quantification over a transcriptome BAM -- and the BAM comes from STAR
`--quantMode TranscriptomeSAM`, which the preflight was already producing one row earlier. The check
tested selective-alignment mode, a different algorithm reading different inputs, against a path that
could not satisfy it. It would have reported FAIL on a perfect release and PASS on nothing.

The fix makes the row the chain it is in LENS. `consumer_preflight.py` now takes a LIST of stages rather
than one command, and bulk RNA is one row running two tools in order, stopping at the first failure:

| stage | invocation |
|---|---|
| `star` | `--genomeDir <ctat star idx> --readFilesIn R1 R2 --quantMode TranscriptomeSAM` |
| `salmon_aln` | `quant -t <transcript fasta> -l a -a <that transcriptome BAM>` |

Both stages in one task rather than two array rows, for two reasons that are not stylistic. Sibling
array tasks have no ordering, so a separate salmon row could start before the BAM it reads exists; and
STAR is what sets this stage's 48G request, so running it once per dataset keeps that to one task.

The transcript FASTA needs names matching the BAM's `@SQ` set. The CTAT bundle that supplies the STAR
index ships `ref_annot.cdna.fa` built from the same GENCODE v37 annotation -- 232,170 transcripts, bare
`ENST` ids as the first whitespace token, exactly the 232,170 references STAR emits -- so the preflight
needs no gffread step of its own. It is in `jobs/env.sh` as `IGI_TX_FASTA`, untracked, because it is a
site path.

Verified on delivered data before the change was wired in, which is the order that matters here: the
chain was run by hand over the existing ds-01 transcriptome BAM. salmon reported *Checking that provided
alignment files have consistent headers . . . done*, auto-detected the library type as `IU`, counted
2,816,738 fragments in its equivalence classes out of ~2.99 M pairs in the 5 % slice, exited 0, and
wrote a `quant.sf` with 60,691 transcripts carrying reads.

Two things that fell out of it, neither a defect:

* salmon called the bulk RNA **unstranded** (`IU`, *strandedness:unstranded*). That is a property to
  state rather than discover downstream -- `-l a` detects it correctly either way, but a manifest or
  config that asserts a stranded protocol for this arm would be asserting something false.
* `replaced 9352 non-ACGT nucleotides with random nucleotides` is salmon speaking about the **reference**,
  not the release: GRCh38's IUPAC positions (§17), reaching a consumer through the transcript FASTA.
  The delivered reads are ACGTN by complete scan over all 612 files.

`check_consumer_preflight` now names the stage that spoke. "star_salmon failed" sends you to the wrong
tool half the time; the verdict reads *FAIL (star_salmon at stage salmon_aln exited 1 ...)* and the value
column carries `1/2 stages`. Both halves are pinned by
`test_consumer_preflight_names_the_failing_stage_of_a_chain`, and both mutations -- dropping the stage
name, dropping the stage count -- were confirmed to fail the test.

The lesson is the same shape as §20.3 and §21.5, one layer up. There the measurement was real and its
precondition was dropped; here the consumer was real and its *invocation* was assumed. A check that runs
the right tool the wrong way does not merely fail to catch defects -- it occupies the column where the
verdict should be, and reports a fault in the data for something that was never about the data.

## 21. One junction per interval: five events lost and the interval's coverage wiped

All seven pre-existing acceptance failures -- five junction-count and two chr6 allele-fraction --
had a single cause in the interval builder, and my earlier written account of both classes was
wrong. I had recorded the junction failures as the *check* over-counting what was placeable, and
the chr6 failures as 1.4-1.6 sigma sampling noise. The checks were right; the builder was wrong.

`junction_at` returned ONE junction per interval, and the contig then **replaced the whole
interval**. Two consequences, which is why the failures looked like two unrelated problems:

### 21.1 Events lost to collision

WGS intervals are 5 Mb, so two designed breakpoints on the same clone and haplotype within 5 Mb
collided and only the first was realised -- absent from the library while the truth table claimed
it. All six unplaced events are explained by it:

| dataset | chrom | interval | clone/hap | lost behind |
|---|---|---|---|---|
| ds-01 | chr13 | 57.70-62.70 Mb | T/1 | SV-0040 behind SV-0036 |
| ds-01 | chr17 | 60.10-65.10 Mb | T/0 | SV-0044 behind SV-0016 |
| ds-01 | chr8  | 35.00-40.00 Mb | T/1 | SV-0047 behind SV-0025 |
| ds-02 | chr1  | 148.40-153.40 Mb | A1/1 | SV-0094 behind SV-0063 |
| ds-02 | chr17 | 60.10-65.10 Mb | T/0 | SV-0058 *and* FUS-0018 behind SV-0016 |

The ds-02 chr17 interval held **three** breakpoints and emitted one.

### 21.2 Coverage wiped, which is what failed on chr6

A 5 Mb interval replaced by a 1.2 kb contig (FLANK=600) left that copy contributing about
1/4,000th of its sequence. Every one of ds-01's 10 chr6 `T_LOH` sites sits inside a
junction-replaced T hap0 interval, and `T_LOH` was the only tier that failed (24 % deviation
against a 12 % bound). No other tier had a site in those intervals -- which is why this presented
as a tier-specific statistical problem rather than as missing coverage.

### 21.3 The fix: splice, do not replace

`junctions_in()` returns every junction in the interval (each still handed out once overall), and
`splice_junctions(seq, start1, jns)` excises each contig's own window and emits the contig as its
own record. Interval length is conserved.

Affects **Illumina WGS and the exome only** -- both use the interval builder. ONT and PacBio go
through `derived.py`/`build_derived` and were never subject to it.

### 21.4 Verified on the rebuilt output

Measured on the rebuild, not inferred. All five junction checks, run through the real
`check_classes_present` with strict equality (so over-placing fails too):

| dataset | chrom | result |
|---|---|---|
| ds-01 | chr13 | PASS -- 8 events of 8 designed |
| ds-01 | chr17 | PASS -- 5 of 5 |
| ds-01 | chr8  | PASS -- 5 of 5 (6 junctions; one event contributes two breakpoints) |
| ds-02 | chr1  | PASS -- 11 of 11 |
| ds-02 | chr17 | PASS -- 7 of 7 |

Coverage, from read counts per record via the readmap, against the correct baseline of the **same
clone and haplotype** on ds-01 chr6:

| copy | junction intervals | plain siblings | ratio |
|---|---|---|---|
| T hap0  | 203,879 | 198,186 | 102.9 % |
| A1 hap0 | 69,815  | 68,071  | 102.6 % |

Each junction interval now yields two records -- the spliced interval (~204,000 reads) and the
junction contig itself (49 reads). Under the old code the contig was all that remained, so the
interval produced ~49 reads where it should produce ~204,000: a factor of 4,150, matching the
5 Mb / 1.2 kb ratio the code implies. The allele fractions themselves still need the aligned BAM
to confirm, so §21.2's two failures are evidenced by mechanism here, not yet by their own check.

### 21.5 The exome barely moved, and that is correct

Exome tumour junction counts came back 95 (ds-01) and 93 (ds-02), against 95 and 92 before. I had
predicted both would rise, carrying the WGS collision count onto a builder whose intervals are
500-5,507 bp rather than 5 Mb. Measured: ds-01 has **zero** exome intervals holding more than one
junction, so 95 was never wrong there; ds-02 has exactly one
(chr8:127,398,423-127,403,422, clone T, hap 0), giving the +1. Interval length conservation shows
up instead as a small read-count rise: ds-01 +1,715, ds-02 +610.

The exome was biased in both directions by the old code -- a 1.2 kb contig inflated an interval
smaller than itself and deflated the larger ones by up to 4.6x -- so the near-identical count is
not evidence the exome was unaffected, only that collisions were rare in it.

## 22. A glob is not a coverage assertion, and the exome passed 44/44

The exome acceptance ran on 2026-10-11, passed every check it makes -- **44 of 44 on each dataset, zero
failures, including the five junction-count checks that were failing before §21's fix** -- and then
exited 1:

    [IGI-SYN-SEQ-01 reads] all 4 checks passed
    EMPTY REPORT: .../IGI-SYN-SEQ-01_class_presence.json ran no checks
    1 report(s) ran no checks; that is a failure, not a pass

The guard was right about the file and wrong about whose file it was. `14_accept.sbatch` ends by sweeping
`$O/$d/*.json` and failing if any report has no `checks` key, which is a good guard: the per-chromosome
loop uses `|| true` so one bad chromosome does not abandon the rest, and that swallows the exit code
`acceptance.py` uses to say it ran nothing. But `15_accept_rna.sbatch` writes **into the same directory**,
and its `${d}_class_presence.json` is a summary document -- designed counts, reachable counts, observed
counts per class -- with no `checks` key at all and no reason to have one. The glob found a correct file,
applied another stage's schema to it, and failed a stage that had just passed everything.

It surfaced because I submitted the two stages in parallel after the driver died (§16.7), so the RNA
stage wrote `class_presence.json` at 09:46:54 while the exome stage was still running and swept the
directory at 09:53. Under the driver's sequential order it would have been hidden on a first build and
appeared on every rebuild thereafter, which is worse.

### 22.1 The third time, and what the fix is

`22_accept_wgs.sbatch` carries a comment recording the same mistake already:

> This scans `$R`, the acceptance reports -- not `$O`, which holds the builder's 48 per-chromosome meta
> files. Pointed at `$O` it found no "checks" key in any of them and would have failed every single run.

Same shape: a glob over a directory, a schema assumed for whatever it returns. Both instances were fixed
by *re-aiming the glob*, which is why there was a third.

Both guards now name the reports the stage owns, built from the same chromosome list the loop runs:

    ACCEPT_CHROMS=(chr1 chr2 chr5 chr6 chr8 chr10 chr13 chr17 chr21 chrX)
    for c in "${ACCEPT_CHROMS[@]}"; do expect+=("$O/$d/${d}_${c}.json"); done
    expect+=("$O/$d/${d}_reads.json")

One list drives both the work and the expectation, so they cannot drift. Naming the set is also strictly
**stronger** than any glob, which is the part worth keeping: a glob over what exists cannot notice a
report that was never written, and a chromosome whose acceptance died before writing anything is exactly
the case the `|| true` is there to tolerate. The new guard reports `MISSING REPORT: ... was never
written` for that, where the old one reported nothing at all.

Verified on four cases, run verbatim out of the script:

| case | old guard | new guard |
|---|---|---|
| the real 11 reports | PASS | PASS (`11 reports, every one with checks`) |
| one report deleted | **PASS -- silently** | FAIL, `MISSING REPORT` |
| one report with `checks: []` | FAIL | FAIL, `EMPTY REPORT` |
| a foreign no-checks file beside them | **FAIL -- the false positive** | PASS, not swept |

This is the same lesson as §20.5 from the other direction. There a check ran the right tool the wrong
way; here a check read the right directory with the wrong ownership. In both cases the verdict column
held a statement about my harness while reading as a statement about the release -- and in both the data
was fine.


### 22.2 The file the glob tripped over could not fail either

Chasing the false positive put the RNA stage's own guard under the same question, and it answered worse.

`15_accept_rna.sbatch` runs two commands. The first, `acceptance.py`, already asserts its own coverage:
it exits 1 on a failed check and **2 on zero checks**, with a comment saying why -- `all 0 checks passed`
in a log a human skims is indistinguishable from a real pass. This stage calls it without `|| true`, so
`set -e` carries that verdict out of the job. That half was sound.

The second, `class_presence.py`, wrote its numbers and exited 0 whatever they were. That is the document
behind the release's strongest RNA claim: no chr1-to-6 slice can exercise ERVs, splice isoforms or CTAs,
and the exome acceptance cannot test an expression class at all, so this file is the **only** statement
that every designed class reached the library. Hand it an empty manifest and `rna` is `{}`, the verdict's
three fields are all empty, nothing says so, and the job prints `DONE`. The release that just passed
would have passed identically with no RNA in it.

What it now refuses, measured against the real manifests first (the reports came back byte-identical,
exit 0, so the guard costs the passing case nothing):

| condition | what it means | verdict |
|---|---|---|
| manifest given, no records parsed | nothing was measured about any class | exit 2 |
| a designed class with no record in the manifest | the class never reached the library | exit 2 |
| a designed class whose records all drew zero pairs | the class is in the manifest and silent | exit 2 |
| some records of a class drew zero pairs | thin, and legitimate under the floor | reported, exit 0 |

The last row is the line worth drawing. `reference` sits there on both datasets by design -- 968,499 of
1,226,144 transcripts produced reads on ds-01, 931,151 of 1,259,570 on ds-02 -- because the 0.01
expression floor is supposed to leave transcripts silent. A guard that failed on that would fail every
correct release, which is how the band in §20.3 came to fail two correct libraries. So the count stays a
number and only a *wholly* silent designed class is an error.

All three refusals were mutation-tested by doctoring a copy of the real ds-01 manifest, and the test that
pins them was itself mutation-tested against the pre-guard file -- it reports `exit 0` where it wants 2.
The report is still written when the verdict is no, because the numbers are the diagnosis.

The stage also now names the two reports it owns, as §22 does, for the one failure neither exit code can
cover: a report the job believed it wrote that is not on disk.

### 22.3 Two checks failed and the job reported COMPLETED

The WGS acceptance finished after 21 hours: ds-01 clean at 40/40, ds-02 at **38/40**, with two failed
allele-fraction checks. Both tasks ended `COMPLETED`, both printed `DONE`, and the driver would have
treated the stage as clean and moved on.

Three things can be wrong with a report: it is absent, it ran no checks, or it ran them and they failed.
§22 fixed the first and kept the second. The third -- the only one the stage exists to find -- was never
asked about. The guard counted `len(checks)` and stopped there, so a report full of failures counted as
a good report. The `|| true` on the per-chromosome loop swallows `acceptance.py`'s exit 1 for exactly the
reason it swallows exit 2, which is the argument the §22 comment already made about zero-check runs; it
applies verbatim to failed ones and I did not apply it.

Both guards now read `n_fail` back out of each report they own and separate the two outcomes:

| what happened | message | exit |
|---|---|---|
| a report is missing or unparseable | `MISSING REPORT` / `EMPTY REPORT` | 1 |
| a report ran checks and some failed | `FAILED CHECKS: n check(s) failed across m report(s)` | 1 |
| every owned report ran checks, none failed | `DONE <ds>: n reports, every one with checks, 0 failed` | 0 |

The two exits read differently on purpose. A missing report means the stage did not do its work and a
retry is sensible; failed checks mean the stage did all of its work and *the release* did not pass, which
is a result, not a transient -- the driver's retry will re-run the checks in minutes (the BAM is cached)
and reach the same answer, then give up loudly, which is the correct outcome for a content failure.

Run verbatim out of the script against the real reports: ds-01 exits 0, ds-02 exits 1 naming
`IGI-SYN-SEQ-02_chr5.json x1 IGI-SYN-SEQ-02_chr6.json x1`. Mutation-tested on a copy of the real ds-01
set across all four paths -- report deleted, `checks: []`, one check flipped to `pass: false`, and a
report replaced with unparseable text (which reads as `EMPTY REPORT`, since a report that cannot be
parsed has not been shown to contain anything).

That makes three guards in one day whose verdict was about the harness rather than the release, and the
common shape is now unmistakable: each one asked a question that was *adjacent* to the one that mattered.
Does a file exist, rather than is it the file I own. Does the tool run, rather than does it run the way
the consumer runs it. Did checks happen, rather than did they pass.

## 23. Two failed checks, a correct release, and a measurement that was three things at once

`allele fractions by tier` failed on IGI-SYN-SEQ-02's WGS arm, on chr5 and chr6, in the tumour het tier:

    chr5  T_het 15% > 14% bound (3.2 sigma), 54 sites
    chr6  T_het 13% > 12% bound (3.4 sigma), 107 sites

ds-01 came back 40/40 clean. The reports read as a statement that ds-02's allele fractions are off design.
They are not. **The release is correct, and the check is measuring the design, the generator, the aligner
and samtools' defaults all at once, then attributing the total to the generator.**

### 23.1 What the numbers said before the right measurement existed

Four things were visibly true, and three of them pointed the wrong way.

| observation | what it suggested | verdict |
|---|---|---|
| ds-02 T_het below expectation on 9 of 9 chromosomes, ds-01 scattered around 1.0 | ds-02 is the broken one, and ds-02 is the one with WGD | real, and not about WGD |
| effective purity solves to 0.34-0.38 in every CN and multiplicity group against a designed 0.45 | a purity shortfall | the consistency was real; the cause was not purity |
| two chr6 sites read almost exactly the catalog's multiplicity-1 value at their locus (0.152 and 0.167 against an expected 0.3103, where mult=1 is 0.1552) | a WGD mutation reached one copy instead of two | **wrong**; the truth map puts both at 0.304-0.309 |
| chr6's T_LOH tier at 0.981 while T_het on the same chromosome is 0.870 | not purity, not depth: both tiers see the same purity | the clue that mattered |

The multiplicity story should have died earlier than it did. A site carries one or two mutant copies and
nothing between, so a copy-count error is bimodal: a quarter of sites at half their expectation, the rest
exact. The data were a smooth 0.85 with two low outliers, which is the shape of a continuous loss, not a
discrete miscount. I had the argument and did not apply it.

### 23.2 The ruler, measured on something whose answer is known

Germline hets in the normal library sit at 0.5 whatever the purity, copy number or WGD, so they test the
measurement and nothing else. 2,755 of them on chr17, called from a BAQ-off pileup and re-read with BAQ
on at the identical positions:

    BAQ off : mean non-reference fraction 0.4991   mean depth 76.9
    BAQ on  : mean non-reference fraction 0.4910   mean depth 75.6

So the pileup with `-B` reads a true 0.5 as 0.4991, and BAQ costs 1.6 % of it on the mean. The mean
understates the effect badly, because it is not a smooth shift: most sites are untouched and a few are
destroyed outright --

    0.500 -> 0.000   depth 84 -> 42
    0.481 -> 0.000   depth 81 -> 42
    0.473 -> 0.000   depth 91 -> 42

-- where the depth halves because every alt-carrying read is dropped. That is what produced the strangest
feature of the per-site table, the 11 bp pair at chr5:168,460,728 and 168,460,739 reading 0.33 and 0.45 of
expectation while their chromosome averaged 0.85. BAQ penalises clustered mismatches hardest, and two
designed variants 11 bp apart are a cluster. `acceptance.py` now passes `-B`, and the reasoning is in the
comment on `pileup`.

Paired at all 35 failing sites, BAQ accounts for about 2.5 points of a 13-point deficit:

| tier | BAQ on (as the check ran) | BAQ off |
|---|---|---|
| ds-02 chr5 T_het | 0.850 | 0.875 |
| ds-02 chr6 T_het | 0.870 | 0.894 |

### 23.3 The release's own account of what it wrote

The remaining ~11 points are in the reads as aligned, which is a different claim from being in the reads.
The truth map settles it without an aligner in the path: `records.tsv.gz` lists every simulated interval
copy as (chrom, start, end, population, haplotype, copy_kind) and `readmap.tsv.gz` maps every read to the
copy it came from. Each 5 Mb window carries 18 copies -- four tumour populations x two haplotypes x
{`all`, `pre_cna`}, plus two normal -- all on identical coordinates, so reads per copy are directly
comparable. For a truncal pre-CNA variant on haplotype 1 at four copies, 8 of the 18 carry the alt and
the fraction is 0.9/2.9 = 0.3103, which is the catalog's number to four places.

Measured that way on the exome arm, over the same 35 sites:

    mean designed 0.2662, mean truth 0.2657, ratio 0.998

No site off by more than 3 %, and the two that looked like single-copy sites at 0.49 and 0.54 of
expectation in the pileup come back at 0.995 and 0.981.

The exome arm is not the arm that failed, though, and the two arms are generated by different code paths,
so the same measurement was run on the WGS arm's own truth map -- chr5 and chr6, every tier, 56 million
reads in the tumour het tier alone against 27 thousand in the exome:

| tier | sites | reads | designed | written | ratio |
|---|---|---|---|---|---|
| T_LOH | 52 | 59,769,580 | 0.4370 | 0.4370 | 1.000 |
| T_het | 39 | 56,160,281 | 0.2682 | 0.2682 | 1.000 |
| A | 34 | 50,302,944 | 0.0598 | 0.0598 | 1.000 |
| B | 30 | 43,283,063 | 0.0514 | 0.0514 | 0.999 |
| A1 | 33 | 48,021,375 | 0.0169 | 0.0169 | 1.000 |

Four places of agreement on the tier that failed, on the chromosomes it failed on, in the arm it failed
in. **The generator wrote what the design asked for.**
The deficit appears between the FASTQ and the pileup: roughly an eighth of the alt-carrying reads at these
sites are not recovered by bwa plus samtools at `-q 20 -Q 15`, and that loss is a property of the path
every consumer will use, not of the release.

### 23.4 Two checks, two different questions

`catalog/truth_af.py` is the measurement above, as a check that can fail. It reads the clone tree out of
`design.yaml` rather than assuming one -- a variant in subclone A is carried by A and by A1 beneath it,
and by neither T nor B, which is right for three of the six tiers and wrong for the other three -- and it
honours `copy_kind`, since a variant that arose after the copy-number change is absent from the copy that
predates it. That is the same statement as the catalog's multiplicity column, arrived at independently.

The division of labour is now explicit:

| check | fails when | is that a defect? |
|---|---|---|
| `truth_af.py` | the generator and the design disagree | **yes** |
| `allele fractions by tier` | a consumer cannot recover what the generator wrote | no, but worth knowing |

The second check's bound was never drawn with that distinction in mind, which is why it is the one that
goes red on a correct release. With `-B` its two failing tiers land at 12.5 % against a 14.1 % bound and
10.6 % against 11.6 %, so both now pass -- and passing for a better reason than before is still not the
same as the bound meaning what it appears to mean. The recovery loss is real and stays documented here.

This is the fourth verdict in one day that was about the harness rather than the release, and the first
that cost real time: a glob that swept a neighbour's file, a preflight that ran a mode the consumer never
runs, a guard that never asked whether checks passed, and now a bound that compares a design against an
alignment and names the generator. The shape repeats -- each asked a question *adjacent* to the one that
mattered -- and the defence is the same every time: measure the thing whose answer you already know. The
germline hets at 0.5 and the truth map's own read counts are both that, and either one would have settled
this in an hour.

### 23.5 The re-run, and the margin that is left

The WGS arm was resubmitted with the `-B` pileup, the fail-counting guard and `truth_af.py` in the path.
Both tasks completed and both datasets reach **40 pass, 0 fail**, each ending on the line the new guard
writes -- `10 reports, every one with checks, 0 failed` -- which is now a claim about outcomes and not
merely about files existing. `truth_af.py` measured 873 sites for -01 and 874 for -02 with no failures,
tier ratios spanning 0.9996 to 1.0010. The generator wrote what the design asked for, on the arm that
failed, genome-wide rather than on two chromosomes.

The two tiers that failed before land where the arithmetic said they would:

| | expected | observed | deviation | bound (max of 3 sigma, 10 %) | margin |
|---|---|---|---|---|---|
| -02 chr5 T_het | 0.2417 | 0.2114 | 12.5 % | 14.0 % | 1.5 points |
| -02 chr6 T_het | 0.2921 | 0.2612 | 10.6 % | 11.5 % | 0.9 points |

That is a pass on a quantity whose true value is an eighth of the alt reads lost in recovery, held inside
the bound by nine-tenths of a point in one case. Any release that shifts depth or site count slightly will
put it back in the red while the data stay correct. The bound is sound as written -- a per-tier sampling
error with a floor is the right shape, and it is why -01's chr8 A1 survives a 44 % deviation on 34 sites
while -02's chr8 T_amp nearly fails on a 2 % one at 2.7 sigma -- but it is drawn around *design
conformance* and what it measures is *consumer recovery*. The number to put in its place is the recovery
loss itself, and that wants measuring across more than two chromosomes before anyone picks it.

## 24. Every IGI-SYN-SEQ-02 normal library was written at 69 % of its designed depth

Found 2026-10-11 by an independent review of the release, not by any check in it.

Normal WES is 69x against a designed 100x; normal Illumina WGS, HiFi and ONT are 20.7x against 30x. The
per-chromosome JSON shows it directly -- ds-02 normal HiFi chr10 plans 10.34x per haplotype where ds-01
plans 15.0, and 15.0 x 0.6897 = 10.35.

### 24.1 The arithmetic

`source_plan(..., tumor=False)` returns a flat diploid plan: two haplotypes, weight 1.0 each, summing to
2.0. Its own comment says "the normal library is diploid everywhere." That plan was then divided by the
**tumour** mixture denominator:

```
depth_denominator = purity * sum(excl) * sum(base) + (1 - purity) * 2
  ds-01: 0.70 * 1 * 2 + 0.30 * 2 = 2.0000     normal factor 2/2.0 = 1.0000
  ds-02: 0.45 * 1 * 4 + 0.55 * 2 = 2.9000     normal factor 2/2.9 = 0.6897
```

Three call sites computed it: `pipeline.WesBuilder.__init__` (WES and Illumina WGS),
`derived.build_derived` (ONT WGS and HiFi), and `run_pacbio_wgs` locally. Note what `pipeline.py` already
had: `depth_denominator(...) if purity is not None else 2.0`. The `None` branch existed for exactly this
case and no caller used it -- `run_wes.py` reads purity from the design at line 43 and hands it to the
builder at line 55 whatever `--library` says.

### 24.2 Why nothing caught it

Two reasons, and the second is the one worth keeping.

**ds-01 cannot show it.** No WGD and purity 0.70 give a denominator of exactly 2.0, so ds-01's normal
libraries are correct by coincidence. Any check or test exercising one dataset would have passed.

**Every depth and allele-fraction check in the suite measures a ratio.** Allele fractions are ratios;
`depth by copy number` is a ratio between regions; `truth_af.py` is a ratio of delivered to designed. A
ratio within one library is blind to a constant factor on that library, by construction. And acceptance
runs on `${d}_tumor.bam` only -- it has never opened a normal BAM at all. §1's new "Accepted" column
exists because of this: eleven of fifteen sample types have no acceptance stage, and two more are built
but never examined.

This is the fifth entry in the §22-23 pattern and the first where the adjacent question hid a real
defect rather than inventing one. The four before it pointed at correct releases.

### 24.3 The fix and the two guards

`depth_denominator` now takes the same `tumor` flag that selects the plan, and returns 2.0 when it is
false. Deriving both from one argument is the point: the plan and its normaliser can no longer disagree.
All three call sites pass it.

`test_normal_library_depth_ignores_tumour_ploidy` asserts the denominator is 2.0 for every dataset in the
design and that a normal haplotype plans exactly half the requested depth, and separately that the
**tumour** denominator is unchanged -- a fix that flattened both would be just as wrong. It also asserts
that the design still contains a WGD dataset, because without one the test cannot see the defect it
exists for. Mutation tested in both directions: reverting the normal branch reports 2.9000 and 0.690,
flattening the tumour reports the tumour denominator.

`check_normal_depth` is the release-level counterpart. Absolute depth cannot be compared against the
design directly -- capture efficiency, duplicates and mapping loss put the delivered figure well below
the requested one, and a tolerance wide enough to absorb that is far too wide to notice 0.69. So the
tumour is the ruler: over the same copy-number-neutral captured bases both libraries lose the same
fraction to the same aligner, so

```
observed_normal / observed_tumor  ==  designed_normal / designed_tumor
```

and the recovery loss cancels. That is sensitive to exactly the defect it exists for and insensitive to
the one thing a design-versus-pileup comparison cannot separate from it -- the lesson of §23. A missing
normal BAM reports a **failure**, not a skip, because an unaligned normal is a normal whose depth has
never been measured. The WGS arm will report that until sample 5 is aligned.

### 24.4 What needs rebuilding

Four ds-02 libraries: normal WES, normal Illumina WGS, normal HiFi WGS, normal ONT WGS, plus their merges
and chr1to6 subsets. ds-01 is unaffected and needs nothing. No tumour library is affected, so every
acceptance result in §23 stands.

## 25. The 10x TCR library sequenced GEX's 5' window

`run_tenx_tcr.py` drew reads through `five_prime_window` -- 450 bp, the constant 5' GEX uses. That is
correct for GEX, whose chemistry template-switches at the 5' end and reads a short way in. A 5' V(D)J
library is a different enrichment built from the same cDNA: a nested PCR with primers **inside** the
constant region amplifies the whole V-through-C span, which is then fragmented and read across its
length, because CDR3 sits in the middle and no clonotype can be called without it.

Measured from the gene tables the builder itself assembles:

| | V framework | C region | C begins at | nt of C inside 450 bp |
|---|---|---|---|---|
| TRA | 303-459 (median 356) | TRAC, 978 nt | median 404 | **46** |
| TRB | 303-459 (median 356) | TRBC2, 758 nt | median 434 | **16** |

So the window ended essentially at the V-J/C boundary. Cell Ranger called a constant gene on 89 % of TRA
contigs and 17 % of TRB -- that 30-nucleotide median difference between the chains is the whole gap --
and found a productive TRA+TRB pair in 38 % of ds-01 cells and 54 % of ds-02.

**Not a truth defect.** All 1,532 contigs that did assemble were full-length and productive, so the
recombination, the CDR3 anchors, the clonotype roster and the per-cell truth were all correct. The
library under-reported its own correct truth, and a consumer scoring clonotype recall against the truth
table would have measured 38-54 % and blamed their tool.

`vdj_amplicon` replaces it: 5' end through a nested primer 250 nt into C, giving 653 nt median on TRA and
683 on TRB with 250 nt of constant region on both -- the real 10x V(D)J amplicon range. ART's `-f` now
comes from the amplicons' own mean length instead of a hard-coded 450, so the reads-per-molecule the job
was asked for is what ART is told to produce. Because the roster is untouched, seed 9100's shared cell
roster stays valid and no other single-cell library needs rebuilding.

`test_vdj_reads_reach_the_constant_region` asserts both chains with TRB carrying the point, and asserts
that the old window covered **less** of C than the new one, so the test can tell the fix from the defect.
The mutation back to 450 bp reports a median 46 nt, independently reproducing the table above.

## 26. Kinnex bulk segments began and ended in bare cDNA

The bulk builder gave its segments no Iso-Seq primers and no polyA tail, so nothing downstream could
orient or trim them. LENS's bulk path goes straight to `pbmm2` with no `lima`, and pigeon classified 34 %
of reads antisense and 51 % of isoforms novel-not-in-catalog -- against 0.01 % antisense and 89 %
full-splice-match for the single-cell library, which carries its 10x structure and does pass through
`lima`. §6 listed "Kinnex primer structure" as a known gap without its consequence, which is the reason
this was still open: a gap with no cost attached does not get prioritised.

### 26.1 The structure, recovered by measurement

The same method §6 used for the single-cell layout, against the real HG002 bulk `1-Sreads/segmented.bam`
rather than a kit document. 3,748 of 3,994 segments orient by the 3' SMART primer; the column consensus
over the oriented set is exact to position 50 and collapses to ~0.30 at 51, which is the cDNA start:

```
[0:22]   CTACACGACGCTCTTCCGATCT     TruSeq Read 1 primer        96-97 %
[22:30]  GTATGACG                   sample barcode              92 % carry this one
[30:50]  CAATGAAGTCGCAGGGTTGG       Iso-Seq Express 5' primer   92-97 %
[50:]    cDNA
...      polyA                      median 29, p10 26, p90 32
tail     GTACTCTGCGTTGATACCACTGCTT  SMART primer, revcomp       99-100 %
```

A naive consensus over **unoriented** reads reads 0.49 at every column and shows nothing: the real
library is 1,908 forward against 1,840 reverse before `lima`. Orienting first is what makes the structure
visible, and it is the same trap as §23's germline-het control -- the measurement has to be set up so the
answer can appear.

The polyA distribution matches what §6 independently measured for the single-cell library to within a
nucleotide, which is a useful consistency check on both.

### 26.2 The preflight passed a library with no primers

`consumer_preflight.py` set its verdict from `rc == 0`. `lima` exits 0 having found a valid primer pair
in one read of a thousand -- it writes whatever passed and reports success. So the stage ran the 10x
primer FASTA against a bulk library that had no primers at all and called it ok.

That is this script's own documented failure mode, committed a second time in the same file: §20.5
records it running a salmon mode LENS never calls, and the header comment already argues that a
verification stage which cannot fail is not a gate. Asking whether the tool **ran** rather than whether
it **did anything** is the same error one level down. It now counts reads in against reads out and fails
below a 50 % floor.

One thing fell out well: the 10x FASTA's two entries are `CTACACGACGCTCTTCCGATCT` and
`GTACTCTGCGTTGATACCACTGCTT`, which are exactly the outer primers the measurement above found on the real
bulk segments. So the preflight's existing reference is the right one for this library -- now that the
library has primers.

## 27. The truth bundle, the shared error stream, and the block-ordered libraries

Three more findings from the same 2026-10-11 review, all fixed in the generator, none needing a rebuild
of anything except what §24 already requires.

### 27.1 The truth bundle was never assembled

Design §2 and §11 put a truth bundle at `inputs/metadata/<dataset>/truth/`: a somatic VCF with clone,
CCF, expected VAF and tier labels in INFO, CNA segments per clone and haplotype, SV and fusion and viral
tables, expression tables, cells and clonotypes, the manifests, the design and the seed. The staged
metadata directory held the four manifests and a README.

What made this easy to miss is that **the truth all exists.** The catalog tables are in the repo under
`catalog/output/`; the read maps, molecule tables and cell rosters are on scratch beside the libraries
that used them. Nothing was lost. But scattered across two trees under three naming conventions is not a
deliverable, and a benchmark user handed the staged release has nothing to score against.

`catalog/make_truth_bundle.py` assembles it, and the design decision worth recording is what it refuses
to do. It does not write a partial bundle quietly: every §11 component is either written or named as
missing, and missing means a non-zero exit. `--allow-missing` exists for mid-build assembly and records
the gaps in `MANIFEST.json` as well as on stdout. This release has learned that particular lesson four
times (§20.1, §22, §23, §24) and the pattern is always the same -- a stage that produces something,
reports success, and does not say what it left out is worse than one that fails, because the gap then has
to be rediscovered from outside.

Assembled against ds-02 for a dry run: 874 somatic records, 10 CNA segments, eight designed-event
tables, 4,000 cells, 300 clonotypes, every file checksummed.

**Identifiers.** The VCF sample column is the synthetic dataset name, and `check_no_upstream_identifiers`
asserts afterwards that no delivered file in the bundle carries a non-consented baseline's accession --
ds-02's germline is called from a real donor and the baseline VCF still carries that donor's cohort
accession as its sample name. The forbidden set is derived from the design's own
`publish_haplotype_windows`, which is owner decision D12 and already records which baselines are
consented reference material: HG002 true, IPISRC044 false, "public dataset, but not consented for
redistribution". Deriving the policy from that flag rather than from a list in the script means a new
baseline cannot quietly opt out, and keeps one decision in one place. `design.yaml` and `MANIFEST.json`
are exempt, because recording provenance is what they are for; the distinction is between "this release
was built from IPISRC044", which belongs in the record, and an upstream accession appearing as a sample
name in data a tool will read.

Separately: design §2 calls IPISRC044 "public" with no citation, and `data-sources.md` gives it internal
paths only where every other source has a URL. That is an **owner decision**, not a code fix, and it
gates distribution rather than correctness.

### 27.2 Four single-cell libraries shared one read-error stream

`--seed 9100` is mandatory and three job headers say so: the cell roster and molecule pool are shared,
and that is what makes a cell the same cell in 10x GEX, 10x TCR, Kinnex sc and ONT sc. The same integer
was then handed to the read simulator, so the i-th GEX R2 quality string came out byte-identical to the
i-th TCR R2 string -- and to IGI-SYN-SEQ-02's, across all four libraries and both datasets.

Nothing downstream breaks. It is a tell, and it defeats any analysis that treats the assays as
independent measurements of the same cells. `readnames.stream_seed` scopes the simulator stream by
dataset and assay while leaving the roster seed shared, using `zlib.crc32` rather than `hash()` --
`hash()` is salted per process, which would make a build unreproducible.

While there: stripping badread's description left ONT headers as a bare UUID, which no basecaller emits.
`combine_fastq` now takes `run_meta` and writes `runid`, `flow_cell_id`, `protocol_group_id`,
`sample_id`, the basecall model and per-read `read=`/`ch=`. The truth still goes only to the separate
map, which is the point of stripping the description in the first place (§10.4).

### 27.3 Read order was a fingerprint, and it made one check test nothing

The merge stages concatenated the per-chromosome pieces with `cat`, so every delivered library is
chromosome-block ordered: ds-01's tumour WES begins with chr10 and its first 3.4 M pairs are chr10 and
chr11 only. The 10x FASTQs are cell-ordered -- the first 20,000 GEX reads come from two barcodes.

Reads *within* a chromosome are shuffled, so aligners are unaffected and no acceptance result in §23
depends on this. What does depend on it is anything taking a head-based slice, and two things do:

- `consumer_preflight.py` pushes "the first 5 %" of a library through each consumer. On the exome that
  slice contained **no chr6 reads at all**, so the razers3 and OptiType preflight -- whose entire purpose
  is the MHC region on chr6 -- tested a sample with none of it in. That is the §22 pattern again: the
  check ran, and it could not have answered the question it was asked.
- anyone running `zcat | head`, which is the first thing a new user does.

`catalog/interleave_fastq.py` replaces `cat` in all four merge paths. Weighted round robin by
largest-remaining-fraction: records counted once per input, then drawn so the chromosomes exhaust
together. On deliberately lopsided inputs every decile carries the library's exact composition. Both
mates advance from the same chosen input in one pass, so R1 record n stays mated to R2 record n --
cutting the mates independently is the §20.5 failure, and repeating it here would break every paired
consumer rather than one check.

**The cost is real and is stated in the job.** Concatenating gzip members needs no decompression and this
does; on the ~180 GB ONT WGS arm that is the difference between minutes and hours. It buys a library
whose head is representative, which is what the preflight assumed all along.

## 28. Rebuilding the release without overwriting it

The seven fixes in sections 24-27 all live in the generator. None of them reached a delivered byte until
the affected arms were rebuilt, which is this section.

### 28.1 The release root had to become a variable first

`70_stage_inputs.sh` stages the release into the RAFT workspace as **symlinks** -- deliberately, because
the release lives on scratch and the input manifest marks it `durable: no`, and a link makes that visible
rather than hiding it behind a copy that looks durable. The consequence had not been drawn: the
deliverables therefore have no copy of their own. Every builder wrote to a hard-coded
`$IGI_WORK/release`, so re-running any arm would have replaced what the workspace serves the instant it
wrote -- no staging step left to hold anything back, and no previous library to compare the new one
against, because the old bytes are gone. `~/raft/inputs` would have been untouched and would have served
different data.

`IGI_RELEASE` now names the root and defaults to `$IGI_WORK/release`, so nothing changes for an ordinary
build. A rebuild of delivered data sets it to a new directory and
`73_populate_release_root.sh` links in the arms the rebuild does not touch, so the merge, subset and
acceptance stages see a complete release without copying 6.9 TB.

`--except` is the whole point of that script. A shell redirect follows a symlink: a link left in place
where the rebuild will write makes the job overwrite the live release while believing it writes somewhere
else. The patterns are supplied rather than inferred, because only the caller knows which array ids they
are about to submit, and the script then **proves** no link in the destination matches one and that none
dangles -- rather than reporting that it tried.

### 28.2 What changes, and what does not

Derived from which modules each runner imports, not from which arms seemed suspect:

| arm | changed by | rebuilt |
|---|---|---|
| WES, Illumina WGS, HiFi WGS | §24, the normal-depth denominator | **ds-02 normal only** (array 73-96) |
| ONT WGS, ONT bulk RNA, ONT sc RNA | §27, scoped simulator stream + real run metadata | all of it |
| 10x TCR | §25 amplicon, §27 stream | both datasets |
| 10x GEX, Kinnex sc | §27 stream | both datasets |
| Kinnex bulk | §26 primers | both datasets |
| bulk RNA | nothing | not rebuilt |

ds-01's normal libraries are untouched because its denominator was already exactly 2.0 -- the coincidence
that made §24 invisible also means ds-01 needs nothing. No tumour library changes, so every acceptance
result in §23 stands. `run_rna.py` imports only `quality_model` and `shuffle_and_rename`, neither of
which moved, so bulk RNA is byte-identical and is linked in rather than rebuilt.

The three Illumina/PacBio arrays index `i = TASK-1`, `j = i/24`, `l = LB[j%2]`, `d = DATASETS[j/2]` with
`LB=(tumor normal)`, so **ds-02 normal is tasks 73-96** and the other 72 tasks per arm are not resubmitted.

### 28.3 Two gaps the rebuild exposed

**`13_align` could not re-run.** It tested `[ "$R1" -nt "$B" ]` with nothing in the script setting `R1`.
Under `set -u` that worked only when the BAM was absent, because `[ ! -s "$B" ]` short-circuits the `||`,
and died with "R1: unbound variable" on exactly the rebuild the mtime comparison exists to serve. The
comment above it describing the staleness check was describing a comparison that could not run.

**Nothing aligned the normal WGS.** `22_accept_wgs` aligns the tumour and `13_align` covers the exomes, so
`wgs_bams` held one BAM per dataset and acceptance had never opened a normal library -- which is the
mechanism behind §24.2: the arm the defect was in was not merely unchecked, it was unaligned, so no check
could have measured it even in principle. `23_align_wgs_normal.sbatch` is now a stage. It is separate from
`22` because wall clock is the risk there: 21:42 of a 40 h limit already, a timeout is retried at the same
limit, and the normal is 30x against the tumour's 100x so it would spend a third of the remaining margin.

### 28.4 §27's read-ordering fix had missed the chr1to6 merges

`11_merge`, `22_accept_wgs` and `50_merge_longread` were changed to interleave; `91_merge_chr1to6` was
not, so the chr1to6 deliverables kept the block order the full ones had just lost. Six chromosomes rather
than twenty-four is a smaller case of the same defect, not a different one, and chr1to6 is the release the
consumer preflight samples when the full one is too large.

Its shard lists are now asserted against the chromosome list as well. `shards` reports a missing file on
stderr and returns non-zero, but it runs inside a process substitution, where `set -e` cannot see it -- so
a missing chr3 gave a five-chromosome library and a job that printed DONE.

## 29. Two 10x libraries were not at their designed yield, and one was missing a length class

Both found by rebuilding, not by any check in the release. They are one defect with two faces, and the
reason it survived is the sharpest version of the §22-24 pattern.

### 29.1 The construction, and the arithmetic it depends on

The 10x builders put **one FASTA record per intended read**: `reads_for_molecule` appends a molecule to
the chunk once per read it should be sequenced, so a chunk of 375,000 records means 375,000 reads. Both
then asked ART for that via *fold coverage*:

```
GEX:  -f R2_LEN / 450.0 * 1.02      # commented "~1 read per record"
TCR:  -f R2_LEN / 450.0 * 1.02      # the same, through five_prime_window
```

ART draws `f * (L - l + 1) / l` reads per reference and **floors** the result. That expression equals ~1
only at `L = 450`. Measured directly, 200 records at each length at the GEX builder's own `f`:

```
  120 nt  0 reads     400 nt  0 reads     460 nt  1 read
  200 nt  0 reads     440 nt  0 reads    1000 nt  2 reads
  300 nt  0 reads     450 nt  1 read
```

### 29.2 GEX: every transcript under 450 nt was absent

`five_prime_window(seq)` returns the whole cDNA when it is *shorter* than the window, so a short
transcript's record is short, and a short record got no read at all. Against the transcript manifest the
ds-01 pool was drawn from:

| transcript length | in manifest | in the GEX library | covered |
|---|---|---|---|
| 0-200 | 2,458 | 0 | 0.0 % |
| 200-300 | 10,514 | 0 | 0.0 % |
| 300-400 | 27,032 | 0 | 0.0 % |
| 400-450 | 26,662 | 0 | 0.0 % |
| 450-500 | 35,057 | 21,955 | 62.6 % |
| 500-1000 | 413,027 | 255,820 | 61.9 % |
| 1000+ | 711,745 | 497,210 | 69.9 % |

66,666 transcript records with no reads between them; the 62-70 % above the threshold is ordinary pool
sampling. The library held 140,980,551 read pairs against a designed 160,000,000, and the missing 11.9 %
is one length class rather than a uniform shortfall.

This is a **quantitative truth defect**, not only a yield one: the designed expression profile contains
short transcripts and the library does not, and short transcripts are not a neutral class -- histones,
many chemokines and most ribosomal protein genes live there.

### 29.3 TCR: the window fix made the same arithmetic wrong

§25 replaced the 450 bp window with `vdj_amplicon`, which returns the amplicon's own length -- 653 nt
median on TRA, 683 on TRB, with spread. A fold coverage calibrated on the *mean* then gave a read to
everything above the mean and nothing to the rest: the first rebuild wrote 917,896 read pairs against
6,000,000. Measured on 800 records spread over 560-740 nt at that `f`: 100 reads, every one from the
740 nt records.

**The defect arrived with the fix.** `five_prime_window` truncating to exactly 450 nt is what made
`R2_LEN/450` exactly right, and the live release's TCR library is at 100.1 % of design for that reason.
A fix that changes the shape of the data can invalidate arithmetic elsewhere that was only ever correct
because of that shape.

### 29.4 Why nothing saw it

Every acceptance and QA figure in the release is computed **from the delivered library**: allele
fractions, depth ratios, length and accuracy distributions, truth-map resolution. Every one of them was
correct. The truth maps describe the reads that *were* written, accurately. **Reads that do not exist
appear in no ratio.**

And the two numbers that show it were already in the same file. Every builder wrote its target and its
delivered count into one meta JSON, and nothing compared them:

```
  tenx_gex   reads_per_cell_target 40,000 x cells 4,000 = 160,000,000   read_pairs_written 140,980,551
```

`run_kinnex_sc.py` even carries a comment about having had this exact defect once before -- "taking
--segments as a molecule count delivered 4.0 M segments against a 12 M target" -- and no guard came out
of it.

### 29.5 The fix, at both layers

`-c 1` in both builders: the count the loop actually means, independent of reference length. Each builder
now **asserts** its requested yield and exits non-zero outside 10 %, because a target recorded beside a
delivered figure that nothing compares is not a check.

`check_designed_yield` is the release-level counterpart, over every arm's meta, with per-arm tolerances
that are measured rather than chosen. A **missing** target is a failure, not a neutral note: an arm whose
yield cannot be checked is exactly what this exists to find. `check_yield_against_truth_map` answers the
weaker half -- whether the builder's own counter agrees with the map it wrote row by row -- for the arms
shipping one row per read.

Bulk RNA keeps fold coverage, deliberately. It is a shotgun of full-length cDNA, so reads *should* scale
with length times abundance, and a 0.01 TPM transcript drawing none is correct sampling rather than a
bug. Its bound is 15 % for that reason; a single global tolerance would either fail it or stop seeing GEX.

### 29.6 The fix, verified on a length ladder rather than on the library

Measured by running the real ART container on seven references of known length at `-l 90`, which is the
form of check §24 keeps arguing for -- something whose answer is known in advance:

| reference length | 150 | 200 | 300 | 400 | 450 | 500 | 1000 |
|---|---|---|---|---|---|---|---|
| `-c 1` (now) | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| `-f 0.204` (before) | **0** | **0** | **0** | **0** | 1 | 1 | 2 |

`0.204` is the old setting, `R2_LEN / 450 * 1.02`. ART draws `floor(f * (L - l + 1) / l)`, which crosses
1 at L = 441 -- so the cutoff sat a few nucleotides below the 450 nt window the constant was derived
from, and that is why the delivered table showed 0 % coverage in every bin under 450 and only 62.6 % at
450-500: the formula is marginal there, not comfortable. No reference, however short, can now be floored
to zero.

**The measurement that did not work is worth recording too.** The first attempt counted distinct records
with at least one read in the rebuilt library's molecule map: 820,924 for ds-01 against 774,985 before,
and 1,226,495 records designed. It looks like a coverage figure and is not one. The molecule map holds
one row per *delivered read*, so it can only enumerate records that got reads -- the denominator it was
compared against, the designed record count, is wrong because a low-expression record legitimately
receives no molecule and so can never receive a read. **Reads that do not exist appear in no ratio**, and
this was that same mistake committed while verifying the fix for it. The length-binned form needs the
manifest `74_truth_bundle` writes, and runs once that stage has.

One number the ladder does settle: with `-c 1` the read count equals the FASTA record count exactly, so
the rebuilt GEX library's 151,174,489 pairs against a designed 160,000,000 is not ART dropping anything.
It is the pool: 27,139,521 molecules at a designed 5.9 reads each is 160.1 M, and 151.17 M is 5.57 each.
That is inside the 10 % gate and is a rounding question in pool construction, not a length-class hole.

## 30. The ONT header was invented while a real one sat on disk

§27 stripped badread's description -- which carries the read's true coordinates, clone and identity --
and put run metadata back in its place, because a header consisting of a bare UUID is not something a
basecaller emits. The metadata it put back was *plausible*. It was not measured.

`$RAFT/inputs/fastqs/IPISRC044/assays/ONT/` holds a real PromethION R10.4.1 library, dorado
sup@v4.3.0, listed in `docs/data-sources.md` as a source this release already uses. 511,401 of its reads
settle the whole question:

| field | measured | the invented version |
|---|---|---|
| order | fixed, nine fields, on 511,400 of 511,401 | `ch` last instead of second |
| `read=` | **does not exist** | emitted |
| `runid` | one UUID for the run | 16 hex characters |
| `ch` | 15-2997, 2,664 distinct | `(n % 2624) + 1`, commented "Revio-class" -- a PacBio instrument |
| `start_time` | present; 1-second resolution, constant sub-second part, 835.6 reads/s | absent |
| `basecall_gpu` | `NVIDIA_A100_80GB_PCIe` | absent |
| `parent_read_id` | present; equals the read id on 96.5 % | absent |

The sub-second part is the detail worth keeping: `.369691` on every one of the 511,401 reads. It is the
run's start phase, not a per-read time, so emitting a varying fraction would be a signature no basecaller
produces. 2,664 distinct channels over a ~3,000-position flow cell is the other: the inactive pores are
real, so the builder draws from a fixed active subset rather than the full range.

This is §26's lesson arriving twice in one release. The Kinnex primers were recovered by measurement
rather than taken from a kit document, and then two sections later a header was invented with the real
one readable from the same filesystem.

### 30.1 Channels are drawn, not indexed

`channels[n_reads % len(channels)]` repeats channel order exactly every 2,664 reads. Uniform, correct in
distribution, and a periodicity no flow cell has. An LCG stepped once per read costs a multiply-add and
removes it; measured on 40,000 reads, 99 reads repeat their channel at the cycle length against 37,336
for the indexed version.

### 30.2 `check_ont_format` tested for a space

```python
leaky = [h for h in heads if " " in h]          # "the header carries a description"
```

The §22 pattern, and wrong in **both** directions at once:

* every real ONT header contains spaces -- nine fields separated by them -- so this would have failed all
  twenty ONT deliverables of a release whose headers had just been made correct;
* a header of nothing but a UUID, carrying no run metadata at all, passed it perfectly.

It now tests for the fields badread actually writes (`length=`, `error-free_length=`, `read_identity=`,
`strand,`) and, separately, that the layout matches `ONT_HEADER_FIELDS`. Both constants live in
`longread.py` where they were measured, so the builder and the check cannot drift apart.

### 30.3 An assertion that was wrong before it was right

The first version of the guard demanded all 2,664 channels appear in 12,000 reads. Coupon collector gives
2,635 expected; it got 2,634 and failed correct code. Equality on a sampled quantity is not an invariant,
and the fix is a ceiling plus a floor rather than a tighter sample.

## 31. A hold is a silent stop, and the watcher was not watching for one

At 2026-10-12T19:18:22, 56 tasks of the rebuild -- 42 of `ont_wgs`, 7 of `pacbio`, 5 of `wgs`, both of
`accept_wes` -- entered `launch_failed_requeued_held` inside a two-second window, across five nodes and
four jobs. Nothing ran for the next 1 h 56 m, and nothing said so.

The cause is not local to any job. The window is the tell:

| requeued at | node | tasks |
|---|---|---|
| 19:18:21-23 | fc830-9-0 | 26 |
| 19:18:22 | r650-9-0 | 21 |
| 19:18:22 | r660-9-3 | 7 |
| 19:18:22 | fc830-9-11, fc830-9-15 | 1 each |

Five nodes failing to launch simultaneously is a cluster-wide blip, not a node fault and not a script
fault: the batch script never began, so nothing partial was written and nothing needed cleaning up. The
likely trigger is the `WorkDir` NFS mount (`/home3`) becoming briefly unreachable, since a slurmd that
cannot `chdir` into the submit directory fails the launch before the script exists. Whatever the trigger,
the throttle turns one failure into a whole array: with `--array=1-96%6`, the scheduler tries the next
task the moment one fails, and the launch failure cascades through every remaining task in two seconds.
That is why 42 tasks were held when only 6 could ever have been running.

### 31.1 Requeue-held is a PENDING state

`scratchpad/watch_failures.sh` matched `FAILED|TIMEOUT|OUT_OF_MEMORY|CANCELLED|NODE_FAIL|BOOT_FAIL|
DEADLINE|PREEMPTED` and treated anything `RUNNING|PENDING|REQUEUED|SUSPENDED|RESIZING` as healthy. A held
task is `PENDING`, so all 56 counted as normal queueing. The watcher was not broken; it was answering
*did any job fail?* when the question that mattered was *is the chain still moving?* -- the same
adjacent-question failure as the four checks in §24, in the one piece of tooling whose whole job was to
notice.

The distinction matters more than it looks. A failure prints, exits, and gets noticed. A hold has no
terminal state, no exit code, no end time, and never clears itself. It is indefinite by construction, so
it is the one stop that an exit-code watcher cannot see and the one that costs the most wall clock.

The hold is also invisible to `sacct`, which carries `State` but not the pending `Reason`. Detecting it
needs `squeue -o '%r'`:

```bash
held=$(squeue -u "$USER" -h -o '%i|%j|%T|%r' | awk -F'|' '$4 ~ /[Hh]eld/ {print}')
```

The case-insensitive class covers both spellings SLURM uses: `launch failed requeued held` from the
scheduler and `JobHeldUser` / `JobHeldAdmin` from a person.

### 31.2 Report, do not release

The watcher reports held jobs and exits rather than releasing them. A transient blip wants a release --
`scontrol release` on all 56 brought them straight back to RUNNING and PENDING with no other change --
but a hold caused by something real, an unreachable `WorkDir` or an unwritable log directory, would be
released into failing again, forever, with the watcher dutifully releasing it each time. An automatic
retry loop around an unknown cause is how a two-hour stall becomes a two-day one.

### 31.3 What this does not excuse

The release had to be noticed by a human asking. Two hours is recoverable; the same hold landing on the
44 h Kinnex arm overnight would not have been. The check is cheap, the failure mode is silent, and the
only reason it was absent is that it was never imagined -- which is the argument for matching on
*everything that is not progress* rather than on a list of ways to fail.

## 32. A resume carried the pre-fix code across the fix

Two of the 96 ONT WGS tasks delivered the invented header of §30 -- the one the rebuild existed to
remove -- wearing an mtime from the middle of the rebuild. `IGI-SYN-SEQ-01` chr1 and chr8 tumour:

```
@8228d999-...  runid=25e3c5d225e3c5d2 flow_cell_id=PAW74653 ... read=1 ch=1        <- shipped
@c4036ca4-...  runid=6282e8ca-0be0-e3dd-6282-0be0e3dd6282 ch=609
               start_time=2025-10-10T00:11:33.369691-04:00 ... basecall_gpu=...     <- chr2, correct
```

The timeline is the whole explanation:

| time | event |
|---|---|
| 13:41 | `11589122` (ont_wgs) starts, pre-fix code |
| 14:19 | cancelled, to pick the fix up. Tasks 1, 7, 8, 9, 10 die mid-flight |
| 14:25 | `ad9d4aa`, the measured header, commits |
| 14:25 | `11589266` submitted; task 1 starts the same minute |
| 14:31 | task 1 finishes in **6 minutes** against a 20-120 min norm, `resuming: all.fq is complete` |

**Cancelling a job does not unwrite what its tasks already wrote.** Tasks 1 and 8 had got far enough to
finish `combine_fastq` and leave a whole `all.fq` in the work directory, and the work directory is keyed
to `$IGI_RELEASE` -- correctly, after §28 -- but not to the code. The resubmitted task found its
predecessor's output, skipped simulation *and combine*, compressed it, and reported success. The six
minutes were the compression.

Only two tasks of 96 were hit, and the narrowness is instructive rather than reassuring: `all.fq` is
deleted on success, so the window is exactly *cancelled after combine, before the delete*. Tasks 2-6 of
the same job had completed, cleaned up, and rebuilt correctly. A defect that needs a cancellation inside
a particular minute to appear is one that testing will not find and that a rebuild will reproduce only by
luck.

### 32.1 Three defects, one symptom

**The resume could not see which code wrote the file.** This is the one that corrupted data. The gate is
now a completion record written only after `combine_fastq` returns, carrying a SHA-256 over `run_ont.py`
and `longread.py` -- between them every byte of `all.fq` -- and a resume across a stamp mismatch is
refused and logged with both stamps.

**The resume could not see truncation, while claiming it could.** The old gate was
`_framed(cat) and os.path.getsize(cat) > 1_000_000`, and it then logged `all.fq is complete`. `_framed`
tests that a file **ends on a record boundary**, which is exactly where a killed combine leaves it,
because it writes whole records. The check could not detect truncation at any size, and the log line
asserted something nothing had tested. The record now carries the read count and the resume counts the
file.

**The resume skipped the read map, so a resumed task shipped a library with no truth.** `combine_fastq`
writes the FASTQ and `*_read_map.tsv.gz` in one pass; skipping it skipped both. This was true of every
resume ever taken, independent of the code-version problem, and it is what finally surfaced the other
two -- not as a header complaint but as `91_merge_chr1to6` failing two stages downstream with
`MISSING shard: ..._chr1_tumor_ont_wgs_read_map.tsv.gz`.

### 32.2 What caught it, and what would have

The read map's absence caught it, by making a downstream stage fail. That is the cheap end.

`qa_release.check_ont_format` would also have caught it: it walks every ONT deliverable, not a sample of
them, and compares the field order against the measured `ONT_HEADER_FIELDS`. But QA runs at the end of
the build, after the merges, so it would have condemned an 86 GB merged library and a 38 GB chr1to6
subset that had already been built from the bad shards -- both of which had to be deleted anyway. The
earlier signal was worth more than the better one.

What nothing would have caught is the version where the cancelled task had also written its read map
before dying. The headers would have been wrong, the map present and self-consistent, every downstream
stage happy, and only the end-of-build format check standing between that and a staged release. The
stamp is the only check in this section that does not depend on a second artefact happening to be
missing.

### 32.3 The general rule

A resume cache is only valid for the code that produced it. Any cached intermediate -- `all.fq` here, but
equally a merged library, an index, a conda environment -- needs an identity for the code that wrote it,
or a fix applied mid-build silently does not apply to anything already cached. "Is this file finished?"
and "is this file finished *and still what this code would produce*?" are different questions, and only
the second one is safe to resume from.

The stamp hashes whole files, so a comment or docstring change invalidates a resume that would in fact
have been safe -- and one did, within the hour, when `combine_fastq`'s docstring was corrected. That is
the right direction to be wrong in: the cost is re-simulating work, and the alternative, parsing out the
semantically significant parts, is a second thing that can be wrong about what affects the output. A
resume refused when it needn't have been is a slow build; a resume taken when it shouldn't have been is
two deliverables that look rebuilt and are not.

A related habit, cheaply learned here: **an unexpectedly fast task is evidence.** Six minutes against a
20-120 minute norm was in the log the whole time, in a line that also said `skipping simulation and
combine`. The arithmetic of a build is a check nobody has to write.

## 33. The MHC recovery was done, verified, and never pointed at

Reported from downstream on 2026-10-13: HLA typing on IGI-SYN-SEQ-02 looked "effectively monoallelic per
locus", while IGI-SYN-SEQ-01 looked properly heterozygous. The suggested explanation was that ds-02's HLA
region had been simulated from a single haplotype, with a question back to the generator about whether a
diploid HLA reference had been used.

It is worse than monoallelic, and the mechanism is not haplotype selection.

### 33.1 Both haplotypes were bare reference

`Germline.haplotype_seqs` builds each haplotype as GRCh38 plus that haplotype's germline variants. There is
no HLA allele sequence anywhere in the build: the only thing that makes a class I locus allele-specific is
the baseline VCF's content there. Measured through that same code path, over the three class I windows:

| | ds-01 hap0 vs hap1 | ds-02 hap0 vs hap1 |
|---|---|---|
| HLA-A | differs | **0 -- and both equal reference** |
| HLA-B | differs | **0 -- and both equal reference** |
| HLA-C | differs | **0 -- and both equal reference** |

(The ds-01 difference counts are not divergence estimates: the comparison is positional, so one indel
shifts everything after it. Only the zero/non-zero distinction is meaningful.)

So ds-02's delivered reads at HLA-A, -B and -C are GRCh38's own allele, in every arm, tumour and normal.
They are not B\*08:01 and they are not B\*27:05 -- they are neither. Two consequences follow, and the second
is the larger one:

- HLA typing on ds-02 cannot return the designed genotype, because the evidence for it is not in the reads.
- The designed `HLA_LOH_loses_hap1` has **no allelic signal at any class I locus**. §D3 already recorded
  that HLA-A LOH is undetectable in ds-02 because the donor is homozygous there; in fact all three loci are,
  for a different and unintended reason. The manifest still declares all six alleles, so a consumer typing
  from the reads disagrees with the truth bundle that ships beside them.

### 33.2 The cause was a stale pointer, not a missing step

The germline VCF counts tell the story on their own:

| chr6 window | ds-01 | ds-02 |
|---|---|---|
| class I, 29.6-31.4 Mb, records / het | 12,212 / 6,597 | 214 / **6** |
| HLA-A, -B, -C, records | 134 / 105 / 153 | **0 / 0 / 0** |

`jobs/03_mhc_recover.sbatch` had already fixed this. It ran on 2026-09-28 and recovered 7,532 PASS records
in chr6:28-34 Mb, 3,991 heterozygous -- HLA-A 32/0, HLA-B 93/64, HLA-C 105/100 -- and asserted those counts
rather than printing them. The merge back into the baseline and the re-phasing were then done by hand, and
they worked: `IPISRC044.germline.phased.final.v2.vcf.gz` (Sep 29 02:13) carries 7,532 records in the MHC,
3,926 heterozygous, **all 7,532 phased**, and is identical to `.final` everywhere outside chr6:28-34 Mb --
the two files differ by exactly 5,710 records, which is precisely the MHC swap.

`IGI-SYN-SEQ-02.germline.vcf.gz` was built at Sep 29 15:30, thirteen hours after `.v2` existed, from
`.final`, because `germline_vcf_baseline` still named `.final`. One key in one paths file.

The recovery job asserts its own output. Nothing asserted that the output was ever *used*, and the two
hand-run steps that produced `.v2` are documented nowhere -- `baseline-references.md` lists five steps and
stops at "verify". That is the §22 shape again: the work was done and the result never reached the thing
that consumes it.

### 33.3 Phase is half the fix, and the trap is quiet

A naive merge would not have worked. The recovered calls come out of DeepVariant unphased (`GT=0/1`), and
`Germline.haplotype_seqs` assigns alleles **by GT order, never consulting the phase flag**. Unphased calls
therefore put every alternate allele on hap1 and leave hap0 bare reference: one chimeric allele carrying
both real alleles' variants, and -- because `design.yaml` loses hap1 to the HLA LOH -- a tumour that reads
as homozygous reference. The record count would have looked correct throughout. `.v2` is fully phased, which
is why it is the right input and `.mhc` (2,318 of 7,532 phased) is not.

### 33.4 The guard

`check_hla_phasing` in `run_germline_spikein.py`, run on the VCF it has just written. For each class I locus
it compares the design's declared pair against the heterozygous calls present, and refuses when a locus
declared heterozygous has none, or has unphased ones. It asks a question whose answer is already known from
`design.yaml`, at the one step holding both the declaration and the file.

Verified against three inputs before being trusted:

| input | verdict |
|---|---|
| ds-02 as currently built | **REFUSED** -- HLA-B and HLA-C have no heterozygous call |
| ds-02 from `.v2` | PASS -- HLA-B 55/55 phased, HLA-C 104/104 phased, HLA-A 0 (homozygous by design) |
| ds-01 as currently built | PASS -- 111/74/55, all phased |

A guard that does not fire on the defect it was written for is worth nothing, so the first row is the one
that mattered.

### 33.5 What the rebuild costs

Smaller than it looks. `.v2` differs from `.final` only inside chr6:28-34 Mb, and **no designed somatic event
of any class lands there** -- 11,695 background SNVs, 874 snv_indel, 99 SVs, 20 fusions, 15 splice, 3
viruses, 1 germline spike-in, and zero in the MHC for ds-02. So the catalog does not move and the designer
does not re-run. What is needed is: repoint the key, rebuild `IGI-SYN-SEQ-02.germline.vcf.gz`, then rebuild
the ds-02 arms covering chr6 and the chr1to6 subsets and merged libraries that contain it.

`haplotype_seqs` already raises on a somatic edit that does not match its haplotype, so if a catalog event
did collide with a newly added germline record the read builder would fail loudly rather than quietly --
which is why rebuilding reads before re-running the designer is safe here.

## 34. The HLA LOH truth named the wrong three alleles, and the reads were right all along

Reported from downstream on 2026-10-13: LOHHLA on the IGI-SYN-SEQ-01 WES pair calls `A*01:01`, `B*35:08`
and `C*04:01` lost, at about 0.3x of normal coverage. The truth bundle named the other haplotype. The
conclusion offered was that the fix is in the truth bundle rather than in LENS, and that is correct.

The coverage figure is the first thing worth checking, because it tells you the measurement is sound
rather than a typing artefact. ds-01 is purity 0.70 with `cn: [1, 0]` over the HLA region, so in the
tumour the retained haplotype is at `0.70 x 1 + 0.30 x 1 = 1.0` and the lost one at `0.30 x 1 = 0.3`,
against 1.0 each in the normal. A lost allele should sit at **0.3x of normal**, which is what was
measured. The simulation did remove a haplotype; the only question is which alleles were on it.

### 34.1 The declaration was never derived from anything

`design.yaml`'s `hla_haplotypes` is the only thing that turns a lost haplotype *index* into allele names.
A SNV-level phased VCF does not name HLA alleles, so the arrangement was declared from linkage
disequilibrium, and the comment beside it said so: *"which haplotype is maternal is still unverified
(Q3), and the arrangement is what decides which alleles the 17q-style HLA loss takes, so it is declared
here rather than inferred."* Nothing checked it. `hla_loss.py` reads the declaration, the CNA removes
haplotype index 1, and the truth bundle prints whichever three alleles the declaration put there.

### 34.2 The reference already contains the answer

No external database is needed. GRCh38's analysis set ships **525 `HLA-*` allele contigs**, so every
declared two-field allele has a full-length sequence in the same FASTA the build already opens. Measure
by k-mer containment (k=31): reconstruct both haplotypes over the gene window from the VCF's own phase,
then ask what fraction of each allele contig's 31-mers appears in each haplotype, best of both
orientations. Containment rather than Jaccard because a reconstructed haplotype is reference-plus-variants
and so longer and noisier than the clean allele sequence.

| allele | containment in hap0 | containment in hap1 | sits on |
|---|---|---|---|
| A\*01:01 | 0.3711 | **0.9200** | hap1 |
| A\*26:01 | **0.9203** | 0.3697 | hap0 |
| B\*35:08 | 0.5841 | **1.0000** | hap1 |
| B\*38:01 | **0.9138** | 0.5375 | hap0 |
| C\*04:01 | 0.6303 | **0.9232** | hap1 |
| C\*12:03 | **0.9325** | 0.6210 | hap0 |

Three independent loci, six measurements, every one saying the declaration was **backwards**. hap1 --
the haplotype the CNA removes -- carries `A*01:01/B*35:08/C*04:01`. The reads were always correct; the
label described the wrong three alleles. LOHHLA and this measurement agree, and they share no inputs:
one reads the simulated reads, the other reads the VCF phase and the reference's allele contigs.

The two sources of evidence being independent is what makes this conclusive rather than circular. The
declaration came from LD reasoning in `design.yaml`; nothing in the pipeline had ever compared it to the
sequence it was supposed to describe.

### 34.3 ds-02 is not inverted

Checked before repointing ds-02 to the `.v2` baseline (section 33), because shipping the same inversion
there would have been the obvious way to make this worse:

| allele | hap0 | hap1 | sits on | declared |
|---|---|---|---|---|
| B\*08:01 | **0.7943** | 0.7096 | hap0 | hap0 |
| B\*27:05 | 0.6807 | **0.7536** | hap1 | hap1 |
| C\*07:01 | **0.6594** | 0.5129 | hap0 | hap0 |
| C\*01:02 | 0.4733 | **0.6198** | hap1 | hap1 |

Four of four agree with the declaration, so ds-02's `hla_haplotypes` stands. The margins are a fifth of
ds-01's -- 0.07 to 0.15 against 0.30 to 0.46 -- which is expected twice over: ds-02 is the less divergent
genotype, and its MHC comes from short-read DeepVariant calls rather than an assembly projection, so its
reconstructed haplotypes are less complete. Supportive, not conclusive. HLA-A is homozygous and carries
no phase information at all.

### 34.4 The guard, and why an indeterminate result does not fail the build

`hla_phase_check.verify_or_die`, called from `designer.py` where `HlaLoss` is constructed. It raises on a
clear inversion and prints every measurement, including the ones it cannot judge. Three outcomes short of
"ok" are distinguished, because they mean different things:

- **INVERTED** -- fatal. The truth bundle and the reads disagree about which alleles the tumour lost.
- **NO ALLELIC DIFFERENCE** -- fatal, and it is the section 33 defect seen from here: a locus declared
  heterozygous whose two haplotypes are byte-identical, so containment comes out *exactly* equal on both.
  `run_germline_spikein.py` refuses this earlier and more specifically, but this reading costs nothing and
  would otherwise have passed it as merely unmeasurable.
- **indeterminate** -- reported loudly, not fatal. Failing here would block a genotype for being less
  divergent, which is not a defect; the honest outcome is a visible "not checked".

Verified before being trusted, which given section 33 is the only way a guard earns anything:

| input | verdict |
|---|---|
| ds-01, corrected declaration | PASS, all six measurements agree |
| ds-01, the old declaration | **REFUSED**, all six flagged with their containments |
| ds-02 against `.v2` | PASS (HLA-A reported as homozygous, B and C ok) |
| ds-02 against the VCF currently in use | **REFUSED**, no allelic difference at B or C |

### 34.5 What this costs to fix

Nothing is rebuilt. The reads are correct and unchanged; only the label was wrong. `hla_haplotypes` for
ds-01 is flipped, and the catalog is re-scored: `HlaLoss` now reports `A*01:01/B*35:08/C*04:01` lost and
`A*26:01/B*38:01/C*12:03` retained, which is what LOHHLA measured.

Event *selection* is unaffected, which is what keeps this cheap. Per section 6.4 the evidence grid is
filled on the tier over all six alleles, and that set is the same whichever haplotype each allele sits on.
Only the retained-allele tier and the "best allele was lost" flag change, so the designer re-run is a
re-scoring over cached netMHCpan results rather than fresh prediction, followed by `74_truth_bundle`.

Measured after the fact, on the re-run (`11591433_1`): every non-HLA column of all four ds-01 tables is
byte-identical to the previous catalog, so "event selection is unaffected" is now a measurement rather
than an expectation. `best_allele_is_lost` falls 449 -> 273 and `tier_changed_by_hla_loss` 217 -> 125;
the old figures were inflated because the truth was scoring against the wrong retained pair.

## 35. `IGI_RELEASE` pointed at a candidate root, and the build still overwrote the live release

### 35.1 What happened

The ds-02 rebuild was pointed at `$IGI_WORK/release-20261012` rather than `$IGI_WORK/release`, so that a
rebuild could be reviewed before anything delivered was touched. Every one of the twelve submissions set
`IGI_RELEASE` explicitly and never relied on `env.sh`'s default. All twelve completed cleanly — 48 of 48
tasks on each of the four per-chromosome arms.

They also overwrote **361 files inside the live release**: 143 `wgs`, 141 `wes`, 72 `pacbio` and 5 `rna`,
every one of them IGI-SYN-SEQ-02, every one of them the tumour library except the five whole-library RNA
files. **Two were being served to a consumer** through `~/raft/inputs` — `IGI-SYN-SEQ-02_full_rna_R1`
and `_R2` — against an explicit instruction that nothing there be replaced without permission.

### 35.2 Why a candidate root is not an independent tree

`73_populate_release_root.sh` builds a candidate root by **symlinking the arms that are not being
rebuilt** back into `$IGI_WORK/release`, so the candidate reads as a complete release and a consumer
preflight run against it sees every arm. The candidate held 1,038 such links, concentrated in the read
arms: 406 in `wes`, 406 in `wgs`, 216 in `pacbio`, 10 in `rna`.

A symlink does not record which direction you reasoned about it from. A builder that opens
`$IGI_RELEASE/wes/IGI-SYN-SEQ-02/..._tumor_R1.fastq.gz` for writing follows the link and lands in the
live release. Where the tumour went through a link and the normal did not, the asymmetry is just which
files a previous partial rebuild had already materialised — which is why the damage is tumour-only and
looks arbitrary.

`--except` exists for exactly this: it leaves the arms being rebuilt unlinked. It depends on the operator
naming the same arms they are about to rebuild, and nothing compared the two sets.

### 35.3 The check that was run, and why it did not catch it

Before submitting, `~/raft/inputs` was checked for links pointing **into** the candidate root: zero of
26,614. That was read as "the candidate is unstaged, so it is safe to rebuild in place."

The question was backwards. `inputs -> candidate` was empty; the hazard was `candidate -> live`, and
`inputs -> live` is how the release is served. It is the easy direction to ask because it is a question
about the thing being protected rather than about the thing being run, and it returns a reassuring
number. Section 29's rule was "parameterise the output root and prove no link is in the write path" —
the first half was done and the second half was proved of a link that was not in the write path.

### 35.4 The guard

`assert_write_path` in `jobs/lib.sh` asks the only question that catches this, of the path actually about
to be written:

```bash
root=$(readlink -f "${IGI_RELEASE:?}")
find "$d" -type l   # any link whose readlink -f falls outside $root -> refuse, naming it
```

It needs no agreement between operator and script, because it is evaluated against `$O/$d` itself rather
than against a list of arms someone remembered to pass. Sixteen stages call it — all eleven read
builders, the three merges and the two alignments — at one `find` per task.

It was verified against the directory that caused the incident rather than a synthetic one:

| path | result |
|---|---|
| `release-20261012/wes/IGI-SYN-SEQ-02` (the arm that bit) | refuses, exit 1, naming the links |
| `release-20261012/ont_wgs/IGI-SYN-SEQ-02` (genuinely real) | passes |
| `release/wes/IGI-SYN-SEQ-02` with the live root as `IGI_RELEASE` | passes — the same links resolve inside it |

### 35.5 Blast radius, and what was not at risk

Every arm the driver writes into — `merged`, `bams`, `wgs_bams`, `wgs_merged`, `pacbio_merged`,
`ont_wgs_merged`, the four `*_chr1to6`, `subset`, `acceptance`, `wgs_acceptance` — holds **zero**
symlinks, so the merges, alignments, subsets and acceptance cannot extend this. The links are confined to
the read arms, which are finished. ds-01 was not rebuilt and none of its 677 links were written through.

`11590936_2` (ds-02 WGS acceptance) was cancelled 16 h in. Its input was overwritten underneath it while
it ran, so its verdict would have described a library that no longer existed: an invalid result, not a
late one. Task 1 (ds-01) was left running, because that data did not move.

The pre-rebuild bytes remain reproducible — the Sep 29 ds-02 germline VCF is intact in `~/raft/inputs`,
the previous catalog is at `f8cc5a7`, and selection is seeded — so restoring the two staged files is a
rebuild rather than a recovery. The owner chose to leave them and stage the new ds-02 as a whole.

## 36. The 2026-11-18 audit: what it found in the reads, and what each fix forces

`docs/audit-20261118-lens-v2-findings.md` is the audit; `docs/audit-20261118-response.md` answers it
item by item. This section is the builder's view: what changed in the generator, and what has to be
regenerated as a result.

Three of the findings were measured **in the reads**, not inferred from a caller's behaviour, and they
share a shape worth naming before the details. Each was invisible to the whole acceptance suite because
every check in it compares a ratio **within one library**:

* a somatic variant present in the normal cancels out of every tumour/normal allele-fraction ratio;
* a chromosome at twice its proper depth is uniform, so it cancels out of every depth ratio;
* one expression profile shared by every cell type cancels out of every per-cell-type comparison,
  because there was never a per-cell-type comparison.

A ratio is blind to a constant factor by construction. §24 recorded the same lesson for the normal
library's absolute depth and the fix then was one check that is not a ratio; these are three more.

### 36.1 The long-read normals carried every truncal somatic variant

`derived.py` sets `clone = "T"` for a NORMAL source -- correct, a normal cell has no clone and the
germline is the same on every copy -- and then handed that clone the full event set. So the only thing
standing between somatic sequence and a normal long-read library was an argument nobody had guarded.

Measured by the auditor at 33 truncal sites per dataset: pooled alt fraction **0.50 in all four
long-read normals** (HiFi and ONT, both datasets) where the design says 0, and the tumour libraries
inflated to 0.50 against a designed 0.336 because a tumour library's normal fraction carried them too.
ClairS recalled **0 of about 2,000 truncal events** on HiFi and ONT in both datasets; subclone A on
ds-01 HiFi recalled 0.71, so the caller was working.

The structural events in the same loop were already guarded (`... if src != "NORMAL" else []`), which
is why Severus still found 47 of 50 truncal SVs and only the small variants were wrong. The short-read
path has had `use = [] if src == "NORMAL" else evs` since it was written, and `rna.py` guards too. This
was the one path that did not, and it dates to at least `0a44310` (2026-10-03), so **every release back
to 20261012 is affected**.

The fix is the `use_events` guard in `derived.build_derived`. There is exactly one `realise` call in
production code, and the partner-chromosome plans flow through it, so one guard covers the lot.

**Forces: all four long-read WGS arms in both datasets.** The tumour arms too, because their normal
fraction is wrong.

### 36.2 chrX and chrY at full autosomal depth in two male datasets

`CloneModel.base` is the autosomal baseline and was used as *the* baseline everywhere, so a male's
non-PAR chrX and chrY were modelled as diploid. The germline genotypes were correctly haploid there --
`combine_phase.py` has emitted haploid GTs since the baselines were built -- so the defect was purely
dosage, which a genotype cannot show. ds-01 WGS normal measured chr1 29.8x, chrX 29.8x, chrY 30.4x, and
Sequenza reported `female_flag TRUE` for both datasets.

`CloneModel.base_at(chrom, pos, germline=)` now answers what a locus starts from. A male gets one copy
of non-PAR chrX and one of chrY on haplotype 0; chrX's PARs keep two and **chrY's PARs get none**,
because they are hard-masked to N in the analysis-set reference this project builds against (measured:
N fraction 1.0000 across both, against 0.0000 for chrY outside them), so every PAR read a real male
produces comes back on chrX. Giving chrY's PARs a copy would put three copies of PAR sequence into a
reference that can only represent two.

Everything that needed telling, in one place each: `source_plan` for both libraries, `CloneModel.cn`,
`CloneModel.vaf` (the normal fraction contributes one copy there, not two), `cn_boundaries` (a PAR edge
is a copy-number cut, or a long-read slice takes whichever side its probe landed on), `rna.dosage` and
`molecules.MoleculePool._scale_for`. The last two take the baseline **at the locus**, so an X-linked
gene is expressed at the cohort baseline rather than half of it -- dosage compensation makes male and
female X expression comparable, and the TCGA baseline being scaled is a cohort median.

A truncal variant on a male's single X is tier **`T_hem`**, not `T_LOH`: one haplotype having no copies
is how he was born, and the expected VAF is the purity itself (0.70) against 0.54 for a real LOH site.
The evidence grid now requires a diploid germline baseline, so the sex chromosomes cannot fill a `T_het`
or `T_LOH` cell.

**Forces: stage 1, and every DNA arm in both datasets** -- WES, short-read WGS, HiFi, ONT.

### 36.3 One expression profile for all eleven cell types

Covered in design §9.1. `molecules.CellTypeProfiles` applies a per-cell-type multiplier from
`catalog/resources/cell_type_profiles.json`, the abundance table is now cached per `(cell_type, clone)`
rather than per clone alone, and a roster cell type with no profile is a startup error rather than a
silent fallback to the bulk baseline. `RnaBuilder` keeps every gene the panel names regardless of
`--min-tpm`, because a marker's defining property is that it is near zero in a bulk tumour and the floor
is exactly the filter that would drop it.

**Forces: every RNA-family arm** -- bulk RNA, 10x GEX, 10x TCR, Kinnex bulk, Kinnex sc, ONT bulk RNA,
ONT sc RNA. The cell ROSTER does not move: `tumor_fraction` is now declared in `design.yaml` at the
0.35 it already used, and `composition_for(0.35)` is byte-identical to the shipped default, so barcodes,
cell types, clones and clonotypes are unchanged.

### 36.4 The smaller fixes, and what each one costs

| Item | Change | Forces |
|---|---|---|
| T1 splice SNVs absent from the VCF | `make_truth_bundle.py` folds in `splice_causal.tsv`, flagged `SPLICE_CAUSAL`, with a VAF computed from the same clone model `cna.seg` uses | truth bundle only |
| T2 `T_LOH` confined to the MHC | ds-02 gains a 4q LOH arm; `placement.low_mappability_windows` caps any named window at 25 % of a clonality tier | stage 1 |
| T3 `A1` below detection | `detection_class` on every designed row, from `design.yaml` `detection:` | stage 1 (column only) |
| T4 HLA baseline TPM | `expression_statistic: mean` for the whole baseline -- see §37.1, which supersedes the per-gene override this item first shipped | stage 1 + every RNA arm |
| T5 sc tumour fraction | declared per dataset, value unchanged | nothing |
| T6 no host-virus chimeric RNA | `rna_assembly._host_chimera`, geometry shared with the truth table through `junctions.CHIMERA_*` | every RNA arm |
| T7 19 fusions / 99 SVs | largest-remainder allocation and spare candidates in both designers | stage 1 |

On T6, the geometry is set by the chemistry and not by biology: `tenx.FIVE_PRIME_WINDOW` is 450 bp and
R2 is 90 bp, so a junction at the 500 bp first chosen would have sat beyond anything the three 5'
single-cell arms can reach and the chimera would have been invisible in exactly the libraries it was
added for. At 200 bp of host leader the junction is well inside the window with ~250 bp of viral
sequence after it.

### 36.5 What now checks these

| Stage | Checks | Cost |
|---|---|---|
| `jobs/24_accept_longread.sbatch` (new) | `accept_longread.py` on chr8, chr17 and chrX: the normal's pooled alt fraction at designed somatic sites must be at sequencing-error level, the tumour's must match the design per tier, and the sex chromosomes must be at half depth | 4 tasks, aligns 3 chromosomes x 2 libraries per task |
| `22_accept_wgs` | `check_sex_chromosome_depth`, gated on chrX so it runs once per dataset, on both libraries | seconds |
| `accept_single_cell.py` (new) | each truth cell type's canonical markers enriched against the strongest unrelated type, and the epithelial program off outside tumour cells | minutes, reads the molecule map |
| `catalog/tests/test_audit_20261118.py` (new) | 27 tests, one per finding, no cluster and no data | 1 s |

`accept_single_cell.py` carries its own marker list rather than reading
`cell_type_profiles.json`. A check that reads its subject's own configuration tests that a file was
loaded, not that the right thing is in it.

The long-read stage is the one that did not exist in any form. `22_accept_wgs` reads the two
short-read WGS libraries; `93_align_qc` aligns a sample of a long-read *tumour* and measures how the
reads behave as reads. No check had ever opened a long-read normal, and none had asked what any
long-read library *says*. That is why a defect this large lived in four delivered arms for three weeks
and in the generator for six.

### 36.6 Run order for the next release

Stage 1 moves, so everything downstream of it moves. The one arm not forced by a generator fix is the
exome -- but it IS forced by §36.2, because the sex-chromosome dosage applies to every DNA library.

```bash
./jobs/submit.sh 01_catalog.sbatch                 # T2, T3, T4, T7 and the G2 tier changes
./jobs/submit.sh 02_background.sbatch              # must follow 01
# then every arm: 10_wes, 12_rna, 20_wgs_illumina, 21_wgs_pacbio, 30/31 kinnex,
# 32/33 tenx, 40/41/42 ont  -- see jobs/README.md for the full order
./jobs/submit.sh 24_accept_longread.sbatch         # new; needs the merged long-read arms
python3 catalog/tests/test_audit_20261118.py       # no cluster; run it before submitting anything
```

**Every catalog event id moves.** The designer's random stream is consumed differently by the SV
allocation, the fusion backfill, the window cap and the diploid-baseline requirement in the grid, so
`SNV-0001` in the next release is not `SNV-0001` in 20261102. That is normal for a stage-1 change and
is the reason `which-catalog-scores-which-release` exists, but it means the 20261102 truth bundle
cannot score the next release and vice versa.

## 37. The six issues the audit response surfaced, and why each one was a measurement

§36 answered `docs/audit-20261118-lens-v2-findings.md`. These six were found while doing that: five
reported at the time and fixed afterwards, one fixed on the spot. None was in the audit, and each was
settled by measuring rather than by reading the code, which matters because three of them looked like
one thing and were another.

### 37.1 The expression baseline was not a transcriptome

A TPM profile sums to 1,000,000. That property survives an average over samples only if the average is
linear -- the mean of a sum is the sum of the means, and a median is not additive. Summed over all
197,044 transcripts of `resources/tcga_brca_basal.transcript_tpm.tsv.gz`:

```
sum of per-transcript median_tpm       743,417
sum of per-transcript mean_tpm       1,000,000
```

So the baseline every RNA arm was built from held 74 % of a transcriptome, and the missing quarter was
not spread evenly: it came off whichever genes split expression variably between isoforms, which is
exactly when a per-transcript median understates the gene it belongs to. Per gene, mean/median is 1.27x
at the median gene, 1.49x at p75 and 5.56x at p99.

The audit's T4 named the MHC and fixed it with a per-gene override list. That was the right diagnosis
applied too narrowly -- the MHC genes are the tail of this distribution, not a separate phenomenon, and
the list corrected the genes somebody had looked at while leaving the same bias on all the others.
`expression_statistic: mean` replaces it and the override list is gone, because two mechanisms for one
decision drift apart.

Cost: 86 % of genes do not change expression tier, and the 14 % that do all move up by one. What is
given up is robustness to an outlier sample. For a baseline whose job is a plausible, correctly
normalised profile rather than any one patient's, a total that adds up is worth more.

**Forces: stage 1 and every RNA arm.**

### 37.2 Immunoglobulin and T-cell-receptor genes were not in the transcriptome at all

`annotation.parse_gtf` kept `protein_coding` and `lncRNA`. Measured against the cohort baseline, that
left out 27,026 TPM of `IG_C_gene` and 16,780 of `IG_V_gene` -- 4.4 % of a real transcriptome,
concentrated in the most abundant transcript family an immune-infiltrated tumour has. IGKC alone is
11,480 TPM and would sit among the top transcripts in the library. Two of the eleven truth cell types
had no defining transcript: B and plasma cells carried no immunoglobulin, T cells no TRAC.

`KEEP_TYPES` now carries the IG and TR constant, variable and joining segments. The designer is
untouched -- `representative_transcripts` keeps `protein_coding`, so nothing somatic is designed into a
hypermutated locus, and the representative set is still 19,730 transcripts.

**The cache was the trap.** `load_or_build` was keyed on a path alone, so on any machine that already
had one, widening the gene types would have changed nothing at all: the loader would return the old
transcript set and the only symptom would be a library quietly missing 4 % of its transcriptome. The
cache now records the gene types it was built with and rebuilds when they differ, and is written
through a temporary file and `os.replace` so two concurrent builds cannot read a half-written one.

**Forces: the annotation cache, then every RNA arm.**

### 37.3 A single cell was sampling every clone's genome at once

The builder emits a separate transcript record per clone, each carrying that clone's germline and
somatic edits in its sequence and that clone's copy number in its abundance. `MoleculePool._scale_for`
selected across all of them, because the only clone marker in the transcript tuple is set for
DESIGNED-class records and is empty for every reference transcript -- so there was nothing to select
on. Measured on the delivered 20261102 bulk manifest, the reference records carry clone shares:

```
NORMAL 0.309   T 0.242   A 0.194   B 0.173   A1 0.083
```

So 69 % of the molecules a NORMAL cell drew came from tumour-clone records and carried somatic
variants, and a clone-B tumour cell drew clone A's sequences. Per-cell CLONE FRACTIONS were right
throughout, because those come from copy-number dosage -- which is why the audit found them correct and
why this was invisible to every check that asked whether the single-cell libraries carried clone
structure.

The tuple now carries the record's clone as element 8 and a cell samples only its own; a tuple that
cannot say is refused at construction rather than silently scoring every record zero and producing an
empty library from a run that reported success.

**Dosage was being applied twice, and that is the same defect.** The record's abundance is already
`base_tpm * cn[hap]/sum(base_at) * w`, and `_scale_for` multiplied by the per-haplotype copy ratio
again. On IGI-SYN-SEQ-02's MYC amplicon the hap1 record already holds 4.5x and was multiplied by a
further 9x. The second multiplication is gone; `w` is constant within one clone's record set and
cancels in the per-cell normalisation, which is what lets the abundance be used as it stands.

**Forces: every single-cell arm.**

### 37.4 Designed transcripts were not clone-weighted

A reference transcript's abundance carries `* w`, the clone's share of sequenced molecules. A designed
one did not: it was emitted at its full target TPM once per carrying clone. Measured on the delivered
manifest, fusion CD74-ROS1 carried abundance 1.000 in each of T, A, A1 and B -- four times its target,
against a reference gene's purity-weighted 0.70.

That put the two sides of `reconcile_designed` in different units, which is what made §37.5 worse than
it needed to be. Fixed by applying `w` in `add_designed`, as `add_transcripts` always did.

**Forces: every RNA arm.**

### 37.5 A splice target drawn without reference to its own gene

The auditor left this open, unsure whether it was a units problem. It is not. `expressed_classes.py`
drew `target_tumor_junction_tpm` as `rng.uniform(5, 80)`, with no reference to the gene, so it exceeded
the gene's own expression in **23 of 30 IGI-SYN-SEQ-01 events and 20 of 30 in -02**. TSPYL2 is the
clearest: gene 8.91 TPM, junction target 62.54.

The isoform is reconciled as `redistribute`, which promises the gene's total is unchanged. A target
above the budget drove the factor `(have - redistribute) / have` to zero, so the gene's wild-type
transcripts went to **zero** and the gene came out expressed entirely as its novel isoform, at a level
it never had. An isoform switch moves expression within a gene; the truth for it has to be stated that
way.

The target is now a drawn fraction of the gene, 0.20 to 0.70, recorded alongside it as
`junction_fraction_of_gene`. `reconcile_designed` additionally refuses to zero a gene: over-budget
records are scaled into `MAX_REDISTRIBUTE_SHARE` of it and the build log says so by name, because a
truth table that overstates what the reads can carry is the failure this whole branch exists to remove.

**Forces: stage 1 and every RNA arm.**

### 37.6 Two validator defects, one of which hid the other

`validate_catalog.py` could not be run on IGI-SYN-SEQ-02 at all. Owner decision D12 withholds
reconstructed haplotype windows for an unconsented baseline and the designer writes the literal string
`withheld`; the validator read that as sequence and failed all 874 rows on two checks. A wall of
failures that are correct behaviour hides any failure that is not, and this was on the dataset whose
baseline most needs checking.

Underneath it, check 2 asserted that ALT sits at offset 20 of the mutant window. The window is the
patient's HAPLOTYPE, so a germline indel upstream shifts it: `IGI-SYN-SEQ-01-IND-0155` sits at 19, and
the check called that one correct row a defect while asserting nothing about where the other 872
actually were. The card's caret was misplaced for the same reason.

`diffcards.haplotype_offset` now computes the offset from the germline edits and verifies it against
the window it produced, the designer records it as `window_variant_offset`, and the validator reads it
from the row. Withheld windows are skipped, counted, and reported -- a run that checked nothing says so
rather than printing a pass.

**Forces: stage 1 for the new column; the validator fix is immediate.**

### 37.7 What this adds to the rebuild

Nothing new. §36.6 already required stage 1 and every arm, and all six of these land inside that. The
one addition to the run order is that the **annotation cache is rebuilt**, which `01_catalog` does by
itself the first time it runs; it costs a few minutes and prints that it is doing so.

## 38. A tumour cohort was describing the tumour microenvironment

Reported from the delivered single-cell data: cancer-testis antigens are expressed in normal cells.
They were, and the cause is larger than the symptom.

### 38.1 One baseline for two kinds of cell

Every RNA builder read one expression table -- `resources/tcga_brca_basal.transcript_tpm.tsv.gz`, 191
TCGA-BRCA basal-like **tumours** -- and handed it to every clone and every cell type. A `NORMAL`
record is the `(1 - purity)` fraction of a bulk library and every non-tumour cell of the single-cell
arms, so a fibroblast, a T cell and a tumour cell were all drawn from a tumour cohort's
transcriptome. There was never a decision to do that; there was one table, and one table is what
every caller got.

CTAs are where it surfaces first because their tumour-to-normal ratio is the largest in the
transcriptome -- MAGEA3 is 475x. But nothing about the defect is specific to them. Every gene with a
tumour-normal difference was wrong in a non-tumour cell by that gene's ratio, including the markers
that define what the cell is: the baseline said a fibroblast expressed FABP4 at 1/50 of what adipose
tissue shows, and ESR1 at 1/10.

The requirement, stated by the owner: **TCGA tumour expression applies only to the tumour samples
being generated.**

### 38.2 The fix: a second table, chosen by the record

`expression_tsv_normal` adds a matched-normal baseline. `TUMOR` records read the tumour table,
`NORMAL` records read the normal one. One switch covers all three places non-tumour expression
appears -- the normal fraction of the bulk tumour libraries, the normal fraction of each single-cell
library, and the cell-type profiles of §37, which now multiply a normal transcriptome for a normal
cell instead of re-shaping a tumour one.

The normal table is the **113 solid-tissue normals (barcode `-11`)** of the same UCSC Xena Toil
matrix, built by the same recipe, so the two cohorts are comparable rather than merely adjacent.
Sample-type code matters here and is easy to get wrong twice over: `-01` is primary tumour, `-06`
metastatic, `-11` solid tissue normal, and PAM50's `Subtype_mRNA = "Normal"` means normal-**like**
tumours, which are tumours.

Measured through the real loader, tumour over normal:

```
MAGEA3  475x    MKI67   14.6x        ESR1    0.10x
MAGEA4  185x    TOP2A   15.5x        ADIPOQ  0.01x
CTAG1B  125x                         FABP4   0.02x
PRAME  47.5x
```

Over the 265-gene CTA list: 312.4 TPM against 61.6, and 49 genes above 1 TPM against 8.

Two parts of the change are not obvious from the requirement:

**The expression floor considers both baselines.** A transcript the tumour barely expresses can be
the thing a normal cell is made of -- that is what a marker is. Keeping the old floor would have
dropped those records before the normal baseline could speak.

**The pan-normal p95 ceiling stays on top of the CTA genes.** Adjacent normal breast is not pristine
tissue: field effects and a little tumour in the block both leak CTA signal into it. The cap and the
baseline answer different questions and neither subsumes the other.

`expression_tsv_normal` left unset falls back to the tumour table, which is the old behaviour, and
the builder logs that it did so.

### 38.3 The provenance gap, and the check that could not close it

The recipe that produced the shipped tumour table lived in a scratch directory, not in the repo.
`catalog/make_expression_baseline.py` now builds both tables in one pass over the Xena matrix.

It reproduces the shipped table **exactly** -- 197,044 of 197,044 transcripts matching to the
published precision on `median_tpm`, `mean_tpm`, `q90_tpm` and `frac_expressed_gt1` -- so the tumour
table is unchanged by this work and stage 1 does not re-run.

Getting there went badly in a way worth recording. The Xena matrix is transcripts x samples with the
transcript id in column 1, so a sample's 1-based `cut` column is its 0-based position among the
samples **plus two**. The first builder used plus one and cut the column immediately to the left of
every sample it meant to select. Column 1771 is `TCGA-A7-A0CE-11`; it cut 1772, `TCGA-AB-2820-03` --
a different patient, a different cancer, a different tissue.

That produced a confident, documented, entirely false conclusion: that the shipped baseline could not
be reproduced from its stated source (r = 0.934, 37.6 % agreement). It was reported as a provenance
failure and a decision was taken on it.

**The sanity check that was running could not have caught it.** Every column of a TPM matrix sums to
1,000,000 whichever patient it belongs to, so "the mean column sums to 1e6" passes just as happily on
the wrong 191 samples. The totals check was not weak evidence, it was *no* evidence, and it was being
read as reassurance. The correlation checks ran through the same shifted mapping and inherited the
error.

What catches it is reading the header back after cutting and comparing it field by field against the
barcodes that were asked for, which the builder now does and refuses to continue without. The general
form: **a check that passes on both the right and the wrong answer is not a check**, and an
invariant that holds by construction of the file format -- as summing to 1e6 does -- is usually one
of those.

### 38.4 What it actually changed, and what the CTA number hides

Measured on the assembled records of ds-01, the same `assemble()` the arms run, with and without
`expression_tsv_normal` and nothing else different:

```
                         NORMAL CTA share   tumour/normal ratio
without the normal table      0.0071 %            37.8x
with it                       0.0049 %            54.6x
```

So on CTAs specifically the baseline is worth **1.45x**, not the 55x the second column invites you to
read. The pan-normal p95 cap of §38.2 was already in the counterfactual and does the heavy lifting on
those 265 genes. Quoting the ratio as the gain would be crediting this change with the cap's work.

The CTA aggregate is simply the wrong place to look. The cap covers a gene list; the baseline covers
the transcriptome. Of the 19,276 genes above one part per million of the normal library, **6,101 --
31.7 % -- move by more than 2x**, and the record count rises by about 40,000 as the floor admits
transcripts a normal cell needs and a tumour cohort does not express. By panel, in parts per million
of the normal fraction:

```
skeletal/cardiac muscle     95.2 -> 1766.0    18.55x
adipose                    191.2 -> 6877.4    35.97x
liver                      126.2 ->  304.1     2.41x
breast epithelium         3296.4 -> 3013.2     0.91x
proliferation              522.1 ->   48.7     0.09x
```

Adipose up 36x and proliferation down 11x is the fix doing exactly its job: a non-tumour cell in a
breast sample should look like breast, not like a dividing tumour cell.

**The muscle row is not the fix doing its job, and it is a property of the resource.** TCGA
solid-tissue normals are adjacent tissue, and breast adjacent tissue reaches the chest wall, so the
cohort carries skeletal and cardiac muscle -- MYL2, MYL1, MYH2, CSRP3, CACNA1S appear in the normal
fraction where they were absent before. It is 0.177 % of the normal library, small but not invisible
to a consumer deconvoluting cell types out of the normal fraction. Liver adds another 0.030 %.

**Ratified by the owner 2026-11-24** and recorded in the design decisions log, so it is a decision
about the dataset rather than a builder's preference.

This is a real trade and the cleaner-looking option is the dishonest one. Filtering those genes out
would publish a baseline purer than any measured normal tissue, and a synthetic dataset whose normal
fraction is unnaturally clean teaches a consumer the wrong thing about their own data. A tumour
cohort describing a fibroblast is wrong by 10x to 100x on the genes that define the cell; adjacent
normal carrying 0.2 % muscle is right about breast and honest about where the tissue came from. If a
future consumer needs a pure cell-type reference, that is a different resource -- a sorted or
single-cell normal atlas -- not a filtered version of this one.

### 38.5 What this forces

**The seven RNA arms only.** Stage 1 is untouched: the designer reads `expr` for what the tumour does
with a gene, and `rna_assembly` reads `{dataset}.expressed.tsv` out of the finished catalog, so the
whole change sits downstream of the catalog. The DNA arms carry no expression at all.
