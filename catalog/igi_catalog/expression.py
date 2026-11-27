"""Expression baseline: per-transcript TPM table (GENCODE v23 IDs from Xena) mapped onto the working annotation."""
import gzip, math

class Expression:
    """Per-transcript cohort TPM across the 191 TCGA-BRCA basal-like samples, taken from the MEAN.

    THE MEAN, NOT THE MEDIAN, AND THE REASON IS ARITHMETIC. A TPM profile sums to 1,000,000 by
    definition, and that property has to survive the summary over samples or the result is not a
    transcriptome. The mean is linear, so the mean of a sum is the sum of the means and the total is
    preserved. The median is not, and the shortfall is not small -- measured over all 197,044
    transcripts in this table:

        sum of per-transcript median_tpm       743,417
        sum of per-transcript mean_tpm       1,000,000

    So the median baseline was only 74 % of a transcriptome, and the missing quarter was not spread
    evenly: it came off whichever genes split their expression variably between isoforms, because that
    is exactly when a per-transcript median understates the gene. Measured per gene, mean/median is
    1.27x at the median gene, 1.49x at p75 and 5.56x at p99.

    The MHC is the tail of that distribution rather than a separate problem. Summed over each gene's
    transcripts, median against mean: HLA-A 66.7 / 288.9, HLA-B 60.1 / 536.1, HLA-C 3.0 / 222.9,
    HLA-DRA 0.9 / 142.8. A sample whose HLA alleles are far from GRCh38 loses its reads there outright,
    so the per-sample distribution is bimodal and the median lands in the failed mode. HLA-C at 3 TPM
    is not low, it is absent, and the delivered libraries showed it: salmon measured HLA-C at 0.8 TPM
    on IGI-SYN-SEQ-01 against B2M at 6,055, seq2HLA then called it homozygous and the consensus dropped
    the C*04:01 the design declares.

    This replaced a per-gene override list that named the MHC genes alone. The list was the right
    diagnosis applied too narrowly: it fixed the genes somebody had looked at and left the same bias on
    every other gene. Switching the statistic fixes the cause, and moves 86 % of genes not at all --
    only 14 % change expression tier, every one of them upward by one.

    Robustness is the thing given up, and it is worth being explicit about: a mean is pulled by an
    outlier sample where a median is not. For a baseline whose job is to be a plausible, correctly
    normalised profile rather than any one patient's, a total that adds up matters more.
    """

    def __init__(self, tsv_gz, tx, statistic="mean"):
        self.tx_tpm = {}   # versionless ENST -> cohort TPM
        self.statistic = statistic
        column = {"mean": "mean_tpm", "median": "median_tpm"}.get(statistic)
        if column is None:
            raise ValueError(f"expression statistic must be 'mean' or 'median', got {statistic!r}")
        with gzip.open(tsv_gz, "rt") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            if column not in hdr:
                raise ValueError(f"{tsv_gz} has no {column} column; it carries {hdr}")
            i = hdr.index(column)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                self.tx_tpm[f[0].split(".")[0]] = float(f[i])
        self.total_tpm = sum(self.tx_tpm.values())
        # gene TPM = sum over that gene's transcripts present in the table; transcripts absent inherit the gene mean
        self.gene_tpm = {}; per_gene = {}
        for t in tx.values():
            v = self.tx_tpm.get(t.tid.split(".")[0])
            per_gene.setdefault(t.gene_id, []).append(v)
        for g, vs in per_gene.items():
            known = [v for v in vs if v is not None]
            self.gene_tpm[g] = sum(known) if known else 0.0
        self._per_gene = per_gene
        # The transcripts themselves, for `isoform_inclusive`. `_per_gene` holds only the TPMs and
        # cannot answer which isoforms contain a given base.
        self._tx_by_gene = {}
        for t in tx.values():
            self._tx_by_gene.setdefault(t.gene_id, []).append(t)
    def transcript(self, tid, gene_id=None):
        v = self.tx_tpm.get(tid.split(".")[0])
        if v is not None: return v
        if gene_id and gene_id in self._per_gene:
            known = [x for x in self._per_gene[gene_id] if x is not None]
            return (sum(known) / len(known)) if known else 0.0
        return 0.0
    def gene(self, gene_id): return self.gene_tpm.get(gene_id, 0.0)

    @staticmethod
    def _overlaps(segments, pos, span):
        """True if the 1-based closed interval [pos, pos+span-1] touches any (start, end) segment."""
        last = pos + max(1, span) - 1
        return any(s <= last and pos <= e for s, e in segments)

    @staticmethod
    def _cds_with_stop(t):
        """CDS segments plus the three stop-codon bases GENCODE leaves out.

        Without this, EVERY stop-loss variant scored `coding_tpm` 0.0 -- the variant sits ON the stop
        codon, which is outside `t.cds` by GENCODE's convention, so no isoform looked like it coded
        there. Measured on the shipped catalogs before the fix, all 10 of the worst tier drops in both
        datasets were stop-loss, several carrying a designed strong binder. `CodingModel` already
        appends these three bases for exactly this reason; the same convention has to hold here or the
        two disagree about what "coding" means.
        """
        segs = list(t.cds)
        if t.strand == "+":
            last = segs[-1][1]
            segs.append((last + 1, last + 3))
        else:
            first = segs[0][0]
            segs.append((max(1, first - 3), first - 1))
        return segs

    def isoform_inclusive(self, gene_id, pos, span=1):
        """TPM summed over the isoforms that would actually carry a variant at `pos`.

        WHY `gene()` IS THE WRONG DENOMINATOR FOR A VARIANT. `gene()` sums every annotated isoform of
        the gene, including the ones that splice the variant's exon out. The RNA reads do not work
        that way: `rna_assembly` hands every transcript of the gene to `RnaBuilder.add_transcripts`,
        each at its OWN cohort TPM from `transcript()`, and `transcriptome.exon_sequence` applies the
        edit set per exon span with `strict=False` -- so an isoform whose exons do not contain the
        position carries no variant and says nothing about it. A variant in a cassette exon of a
        300 TPM gene can therefore be designed as highly expressed and delivered in almost no reads,
        with the shortfall recorded nowhere. That is a truth artefact, and it is indistinguishable in
        a scorecard from an RNA caller missing the variant.

        Returns the sum over isoforms whose EXONS contain the span (`exonic_tpm`), the sum restricted
        to those where it is also inside the CDS and so can change a peptide (`coding_tpm`), the
        isoform counts, and `fraction` -- the exonic sum over the whole gene's, which is the number
        that says how badly `gene_tpm` overstates this variant.

        Per-isoform TPM comes from `transcript()`, the same call the read builder makes, so the
        unquantified-isoform fallback (inherit the gene's mean) is inherited identically rather than
        re-derived. Two read-builder filters are deliberately NOT modelled here, because both are
        properties of a library rather than of the design: `RnaBuilder`'s `min_tpm` floor, which a
        designed event on the gene lifts anyway, and the `len(seq) < 150` drop for short isoforms.
        """
        ts = self._tx_by_gene.get(gene_id) or []
        exonic = coding = 0.0
        n_exonic = n_coding = 0
        for t in ts:
            if not t.exons or not self._overlaps(t.exons, pos, span):
                continue
            v = self.transcript(t.tid, gene_id)
            exonic += v
            n_exonic += 1
            if t.cds and self._overlaps(self._cds_with_stop(t), pos, span):
                coding += v
                n_coding += 1
        total = self.gene(gene_id)
        return {"exonic_tpm": round(exonic, 3), "coding_tpm": round(coding, 3),
                "n_isoforms": len(ts), "n_isoforms_exonic": n_exonic, "n_isoforms_coding": n_coding,
                "fraction": round(exonic / total, 4) if total > 0 else 0.0}
    @staticmethod
    def tier(tpm):
        """Expression tiers used by the design: 0 (<0.5), 1 (~1), 10, 100, 1000 TPM."""
        if tpm < 0.5: return "T0"
        if tpm < 3: return "T1"
        if tpm < 30: return "T10"
        if tpm < 300: return "T100"
        return "T1000"
