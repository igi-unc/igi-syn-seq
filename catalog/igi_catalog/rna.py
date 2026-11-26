"""Bulk RNA construction: per-clone, per-haplotype transcripts at abundance-proportional depth.

Read depth per transcript has to follow its abundance. ART applies one fold-coverage to every sequence in
a FASTA, so transcripts are bucketed into log-spaced abundance bins and each bin is simulated at its own
coverage. Sixty bins over the roughly four-and-a-half logs of TPM in a tumour reproduce each transcript's
intended depth to within about 8 %, at the cost of sixty simulator invocations rather than one.

Allele-specific expression comes from the copy number of each haplotype in each clone, so a lost
haplotype contributes nothing and a gained one contributes proportionally more. A designed event can
override the split for its own gene (balanced, silenced or dominant).
"""
import math
import os
from collections import defaultdict

from .genome_build import EditSet, germline_edits, somatic_edits
from .transcriptome import exon_sequence

ASE_FRACTION = {"balanced": 0.5, "silenced": 0.1, "dominant": 0.9}

# What fraction of an NMD-sensitive transcript's molecules survive nonsense-mediated decay.
#
# The designer has labelled every nonsense and frameshift `nmd: sensitive` or `nmd: escape` -- escape
# meaning the premature stop falls in the last coding exon, where the decay machinery does not reach
# -- since the catalog was first written, and until 2026-11-26 NOTHING READ THE LABEL. A truncating
# variant produced mutant RNA at exactly the abundance of a wild-type one, so an RNA pipeline could
# recover a frameshift's mutant allele at full dose in a transcript that in a real sample would be
# largely degraded, and the NMD-escape class -- the one that matters for neoantigens, because those
# transcripts survive to be translated -- was indistinguishable from the targets in the reads.
#
# 0.25 is within the range reported for endogenous NMD targets, which is wide: decay efficiency
# varies several-fold between transcripts and the literature spans roughly 0.1 to 0.5 of wild-type.
# A single declared number is used rather than a per-gene draw so the effect stays legible in the
# truth table; it is in design.yaml so it can be moved without touching this module.
NMD_RETAINED_FRACTION = 0.25

# The most of a gene's expression budget that `redistribute` designed records may take. Below 1 so the
# wild-type isoform always survives: a gene expressed ONLY as its novel isoform is not an isoform
# switch, it is a gene replacement, and no splice event in the design asks for one.
MAX_REDISTRIBUTE_SHARE = 0.95


def haplotype_split(clones, clone, chrom, pos, ase=None, mutant_hap=None, nmd_hap=None,
                    nmd_retained=NMD_RETAINED_FRACTION):
    """Fraction of a gene's expression coming from each haplotype in one clone.

    Copy number sets the default split, so loss of heterozygosity silences a haplotype and a gain raises
    it. An allelic-expression setting on a designed event overrides the split for that gene, with the
    stated fraction going to the haplotype carrying the mutation.

    `nmd_hap` names a haplotype carrying an NMD-SENSITIVE truncating variant. Its share is scaled by
    `nmd_retained` and the result is deliberately NOT renormalised: nonsense-mediated decay destroys
    transcripts, it does not hand them to the other allele. The returned pair therefore sums to less
    than one, and since abundance is `base * dose * share`, the gene's total output falls -- which is
    the observable that makes an NMD target look different from an NMD escape in the reads.
    """
    a, b, _ = clones.cn(clone, chrom, pos)
    total = a + b
    if total == 0:
        return (0.0, 0.0)
    frac = (a / total, b / total)
    frac = _apply_nmd(_apply_ase(frac, ase, mutant_hap), nmd_hap, nmd_retained)
    return frac


def _apply_ase(frac, ase, mutant_hap):
    # An allelic-expression setting redistributes between haplotypes that exist. It can never give
    # expression to a haplotype with no copies, and "balanced" means "no override" rather than "50/50",
    # so a gene in a one-haplotype region keeps the copy-number split.
    if ase in (None, "", "balanced") or mutant_hap not in (0, 1):
        return frac
    if frac[0] <= 0 or frac[1] <= 0:
        return frac
    m = ASE_FRACTION.get(ase)
    if m is None:
        return frac
    return (m, 1 - m) if mutant_hap == 0 else (1 - m, m)


def _apply_nmd(frac, nmd_hap, retained):
    """Degrade the share on the haplotype carrying an NMD-sensitive truncating variant.

    No renormalisation, on purpose: see `haplotype_split`. A haplotype with no copies stays at zero,
    so a variant on a lost haplotype cannot be "degraded" into existence.
    """
    if nmd_hap not in (0, 1) or frac[nmd_hap] <= 0:
        return frac
    r = max(0.0, min(1.0, float(retained)))
    return (frac[0] * r, frac[1]) if nmd_hap == 0 else (frac[0], frac[1] * r)


def dosage(clones, clone, chrom, pos):
    """Expression scaling from local copy number, relative to this clone's own baseline ploidy.

    Total RNA per cell does not scale with whole-genome doubling, so the reference point is the clone's
    own ploidy rather than a fixed 2. Only departures from that baseline, gains and losses, change a
    gene's expression.

    The baseline is taken AT THE LOCUS, so a male's single chrX is its own reference and an X-linked
    gene is expressed at the cohort baseline rather than at half of it. Dosage compensation makes male
    and female X expression comparable in real data, and the TCGA baseline this scales is a cohort
    median, so halving it would be a defect rather than a correction.
    """
    a, b, _ = clones.cn(clone, chrom, pos)
    base = sum(clones.base_at(chrom, pos))
    return (a + b) / base if base else 0.0


class RnaBuilder:
    def __init__(self, env, ds_cfg, clone_weights, min_tpm=0.5, keep_genes=None,
                 cta_genes=None, pan_normal=None, expr_normal=None,
                 nmd_retained=NMD_RETAINED_FRACTION):
        self.env = env
        self.cfg = ds_cfg
        self.weights = clone_weights
        self.min_tpm = min_tpm
        # Genes kept whatever the bulk floor says. A cell-type marker is defined by being near zero in
        # the bulk tumour baseline -- FOXP3, CD1C, KLRF1 -- so the floor is exactly the filter that
        # would drop it, and the per-cell-type multiplier in `molecules.CellTypeProfiles` is applied at
        # draw time and cannot rescue a transcript that was never built. At the default --min-tpm 0.01
        # this costs one gene; at any higher floor it is the difference between a cell type having
        # markers and not.
        # The panel addresses gene families by prefix (`IGHV*`), so the keep-list has to as well, or
        # a wildcard key would be compared against a gene NAME, never match, and the family it stands
        # for would be the only part of the panel the floor could still drop.
        keys = set(keep_genes or ())
        self.keep_genes = {k for k in keys if not k.endswith("*")}
        self.keep_prefixes = tuple(sorted(k[:-1] for k in keys if k.endswith("*")))
        # Cancer-testis antigens in the NORMAL fraction. The expression baseline is a bulk TUMOUR
        # cohort (TCGA BRCA basal), so whatever CTA signal it carries came from the tumour cells in
        # those samples -- and handing that same TPM to a normal cell is how a cancer-testis antigen
        # ends up expressed in fibroblasts and T cells. The 15 DESIGNED CTAs were already safe, via
        # `reconcile: replace`; these are the other 264 on the list, which are ordinary reference
        # transcripts that no cell-type program covers, so they ran at fold 1.0 everywhere.
        #
        # Switching the baseline to the mean (the transcriptome then sums to 1,000,000 rather than
        # 743,417) made this 6.36x worse on the CTA set, against 1.27x at the median gene: a CTA is
        # near zero in most samples and high in a few, which is the exact shape the mean inflates.
        # MAGEA3/A4/A6 and the GAGE family went from absent to 10-14 TPM in every cell.
        #
        # The cap is per TRANSCRIPT at the pan-normal 95th percentile, not a flat zero, because the
        # list is not uniformly silent: PRAME and HORMAD1 do show real low normal expression and are
        # wanted as such, while MAGEA3 is genuinely zero. It is the same rule `reconcile: replace`
        # already applies to the designed CTAs, so the two cannot disagree.
        self.cta_genes = set(cta_genes or ())
        self.pan_normal = pan_normal or {}
        self.expr_normal = expr_normal
        self.cta_capped = 0
        self.records = []          # (id, clone, hap, sequence, abundance)
        self.ase_by_gene = {}
        self.nmd_by_gene = {}
        self.nmd_retained = nmd_retained
        self.events_by_gene = defaultdict(list)

    def index_events(self, events_rows):
        """Index allelic-expression settings by gene and by the clone that acquired the event.

        A gene can carry several events that disagree; the one with the highest expected VAF wins, since
        that is the allele most of the tumour's RNA would come from. The setting applies only in clones
        descended from the clone that acquired it.
        """
        best = {}
        for r in events_rows:
            g = r.get("gene")
            if not g:
                continue
            self.events_by_gene[g].append(r)
            ase = r.get("allelic_expression")
            if not ase:
                continue
            vaf = float(r.get("expected_vaf_tumor") or 0)
            key = g
            if key not in best or vaf > best[key][0]:
                best[key] = (vaf, ase, int(r.get("haplotype", 0) or 0), r.get("clone", "T"))
        self.ase_by_gene = {g: (v[1], v[2], v[3]) for g, v in best.items()}
        # Genes with an NMD-SENSITIVE truncating variant, and the haplotype and clone it is on. The
        # designer has labelled these since the catalog existed and nothing consumed the label; see
        # NMD_RETAINED_FRACTION. Highest expected VAF wins where a gene carries several, for the
        # same reason it does for allelic expression: that is the allele most of the RNA comes from.
        best_nmd = {}
        for r in events_rows:
            g = r.get("gene")
            if not g or r.get("nmd") != "sensitive":
                continue
            if r.get("consequence") not in ("nonsense", "frameshift"):
                continue
            vaf = float(r.get("expected_vaf_tumor") or 0)
            if g not in best_nmd or vaf > best_nmd[g][0]:
                best_nmd[g] = (vaf, int(r.get("haplotype", 0) or 0), r.get("clone", "T"))
        self.nmd_by_gene = {g: (v[1], v[2]) for g, v in best_nmd.items()}

    def add_transcripts(self, transcripts, events_by_chrom):
        """Reference transcripts, rebuilt on both haplotypes of every clone."""
        for t in transcripts:
            base = self.env.expr.transcript(t.tid, t.gene_id)
            # A transcript the TUMOUR barely expresses can still be the thing a normal cell is made
            # of -- that is what a cell-type marker IS -- so the floor has to consider both baselines
            # or the normal records would be dropped before the normal baseline could speak.
            floor_tpm = base if self.expr_normal is None else \
                max(base, self.expr_normal.transcript(t.tid, t.gene_id))
            if (floor_tpm < self.min_tpm and t.gene_name not in self.events_by_gene
                    and t.gene_name not in self.keep_genes
                    and not (self.keep_prefixes and t.gene_name.startswith(self.keep_prefixes))):
                continue
            mid = (t.start + t.end) // 2
            # What this transcript reaches in a non-tumour cell, from the MATCHED-NORMAL cohort
            # rather than the tumour one. Every non-tumour cell type draws NORMAL records, so this
            # one line covers the normal fraction of the bulk libraries and every non-tumour cell of
            # the single-cell arms. A tumour cohort's profile does not describe them: its signal
            # includes the tumour cells of those bulk samples, which is how a cancer-testis antigen
            # reached a fibroblast at a tumour cell's level. With no normal baseline configured this
            # falls back to the tumour one -- the old behaviour, which the caller logs as such.
            normal_base = base if self.expr_normal is None else \
                self.expr_normal.transcript(t.tid, t.gene_id)
            # The pan-normal ceiling stays on top of it. Adjacent-normal breast is not pristine --
            # field effects and a little tumour in the block both push CTA signal into it -- so a
            # transcript is still not allowed above what normal tissue anywhere actually shows.
            if t.gene_name in self.cta_genes:
                capped = min(normal_base, float(self.pan_normal.get(t.tid.split(".")[0], 0.0)))
                if capped < normal_base:
                    self.cta_capped += 1
                normal_base = capped
            ase, mut_hap, ase_clone = self.ase_by_gene.get(t.gene_name, (None, None, None))
            nmd_hap, nmd_clone = self.nmd_by_gene.get(t.gene_name, (None, None))
            for src, w in self.weights.items():
                clone = "T" if src == "NORMAL" else src
                if src == "NORMAL":
                    # A NORMAL cell carries no somatic truncation, so there is nothing to decay.
                    split, dose = (0.5, 0.5), 1.0
                else:
                    carries = ase_clone is not None and self.env.clones.is_descendant(clone, ase_clone)
                    nmd_here = (nmd_clone is not None
                                and self.env.clones.is_descendant(clone, nmd_clone))
                    split = haplotype_split(self.env.clones, clone, t.chrom, mid,
                                            ase if carries else None, mut_hap,
                                            nmd_hap=nmd_hap if nmd_here else None,
                                            nmd_retained=self.nmd_retained)
                    dose = dosage(self.env.clones, clone, t.chrom, mid)
                for hap in (0, 1):
                    share = split[hap]
                    if share <= 0:
                        continue
                    es = EditSet(t.chrom)
                    es.extend(germline_edits(self.env.germline, t.chrom, hap, t.start, t.end))
                    if src != "NORMAL":
                        es.extend(somatic_edits(events_by_chrom.get(t.chrom, []), self.env.clones,
                                                t.chrom, hap, clone, t.start, t.end))
                    seq = exon_sequence(self.env.genome, t, es)
                    if len(seq) < 150:
                        continue
                    self.records.append({
                        "id": f"{t.tid}|{src}|hap{hap}", "clone": src, "hap": hap, "source": "reference",
                        "gene": t.gene_name, "sequence": seq,
                        "abundance": (normal_base if src == "NORMAL" else base) * dose * share * w,
                        # the single-cell assays scale a molecule's abundance by the cell's clone copy
                        # number at the locus, so the locus has to travel with the record
                        "chrom": t.chrom, "pos": (t.start + t.end) // 2,
                    })

    def add_designed(self, records, events_by_chrom=None):
        """Fusion, ERV, splice-isoform, CTA and viral transcripts.

        A transcript belonging to a clone is expressed by that clone and every clone descended from it,
        so a truncal fusion appears in all tumour cells rather than only in the truncal population.

        A record may carry a `transcript` instead of a fixed `sequence`, in which case the sequence is
        built inside the clone and haplotype loop with that clone's germline and somatic edits applied.
        A cancer-testis antigen built from bare reference exons carries none of the variants designed
        into it, so its reads would contradict the truth table.
        """
        for rec in records:
            origin = rec.get("clone", "T")
            tpm = float(rec.get("tpm") or 0)
            t = rec.get("transcript")
            if tpm <= 0 or not (rec.get("sequence") or t is not None):
                continue
            for src, w in self.weights.items():
                if src == "NORMAL":
                    if not rec.get("in_normal"):
                        continue
                    share = float(rec.get("normal_tpm", 0)) / tpm if tpm else 0
                    if share <= 0:
                        continue
                elif not self.env.clones.is_descendant(src, origin):
                    continue
                else:
                    share = 1.0
                # Allelic expression of a designed class. A cancer-testis antigen or an ERV locus is
                # de-repressed epigenetically, which acts on both alleles, so emitting it from one
                # haplotype only makes every germline heterozygous site inside it read as homozygous. A
                # splice isoform caused by a somatic splice-site variant is genuinely confined to that
                # variant's haplotype; an isoform switch with no genomic cause is not.
                haps = rec.get("haplotypes")
                if haps is None:
                    haps = [int(rec.get("hap", 0) or 0)]
                if len(haps) > 1 and src != "NORMAL":
                    split = haplotype_split(self.env.clones, src, rec["chrom"], int(rec["pos"]))
                elif len(haps) > 1:
                    split = (0.5, 0.5)
                else:
                    split = None
                for hap in haps:
                    hshare = share * (split[hap] if split else 1.0)
                    if hshare <= 0:
                        continue
                    # `* w`: the clone's share of sequenced molecules, exactly as `add_transcripts`
                    # applies it to a reference transcript. Without it a designed transcript was
                    # emitted at its full target TPM once per carrying clone while the reference
                    # transcripts it is reconciled against were clone-weighted -- so the two sides of
                    # `reconcile_designed` were in different units, and a truncal designed class came
                    # out at 4x its target against a reference gene's purity-weighted 0.70. Measured on
                    # the delivered 20261102 bulk RNA manifest: fusion CD74-ROS1 carried abundance
                    # 1.000 in each of T, A, A1 and B, where its reference partner's four clone records
                    # summed to the purity.
                    self._emit(rec, t, src, hap, tpm, hshare * w, events_by_chrom)

    def _emit(self, rec, t, src, hap, tpm, share, events_by_chrom):
        """One record for this designed transcript on one clone and one haplotype."""
        seq = rec.get("sequence")
        if t is not None:
            es = EditSet(t.chrom)
            es.extend(germline_edits(self.env.germline, t.chrom, hap, t.start, t.end))
            if src != "NORMAL":
                es.extend(somatic_edits((events_by_chrom or {}).get(t.chrom, []), self.env.clones,
                                        t.chrom, hap, src, t.start, t.end))
            seq = exon_sequence(self.env.genome, t, es)
        if not seq or len(seq) < 150:
            return
        self.records.append({
            "id": f"{rec['id']}|{src}|hap{hap}", "clone": src, "hap": hap,
            "source": rec.get("source", "designed"), "gene": rec.get("gene", ""),
            "sequence": seq, "abundance": tpm * share,
            # as above: carried for the single-cell assays' copy-number scaling
            "chrom": rec.get("chrom") or (t.chrom if t is not None else ""),
            "pos": rec.get("pos") or ((t.start + t.end) // 2 if t is not None else 0),
            "reconcile": rec.get("reconcile", "add"),
            "reconcile_gene": rec.get("reconcile_gene") or rec.get("gene", ""),
            "normal_gene_tpm": rec.get("normal_gene_tpm"),
        })

    def reconcile_designed(self, log=print):
        """Make a designed transcript take its abundance from its gene instead of adding to it.

        Designed records were appended while the gene's reference transcripts stayed at full baseline, so
        a gene with a designed splice isoform expressed more in total than the same gene without one, and
        a cancer-testis antigen was emitted twice: once as the designed record at its tumour tier and
        once as the gene's own reference transcript at the cohort baseline, including in the normal
        fraction, which defeats the tumour specificity the class exists to test.

        Three behaviours, declared per record:

        `replace`     the designed record is the gene's tumour expression, so the reference transcripts
                      of that gene drop to zero in tumour clones and to the gene's normal-tissue level in
                      the normal fraction. Cancer-testis antigens.
        `redistribute` the designed record takes a share of the gene's existing budget, so the reference
                      transcripts scale down by that amount and the gene's total is unchanged. Splice
                      isoforms and the 5' partner of a fusion.
        `add`         a locus of its own rather than a gene's transcript, so nothing is taken away.
                      Endogenous retroviruses and viral transcripts.
        """
        ref, des = defaultdict(list), defaultdict(list)
        for r in self.records:
            if r["source"] == "reference":
                ref[(r.get("gene") or "", r["clone"])].append(r)
            else:
                # a fusion's display gene is "A-B", which matches no reference gene; the share comes off
                # the 5' partner, so grouping uses the gene the record declares it draws from
                des[(r.get("reconcile_gene") or r.get("gene") or "", r["clone"])].append(r)
        stats = defaultdict(int)
        for key, drecs in des.items():
            gene, clone = key
            if not gene:
                continue
            refs = ref.get(key)
            if not refs:
                continue
            have = sum(r["abundance"] for r in refs)
            if have <= 0:
                continue
            replace = [d for d in drecs if d.get("reconcile") == "replace"]
            redistribute = sum(d["abundance"] for d in drecs if d.get("reconcile") == "redistribute")
            if redistribute > have:
                # `redistribute` promises the gene's TOTAL is unchanged: the designed record takes a
                # share of the gene's budget and the reference transcripts give up exactly that much.
                # Asking for more than the budget cannot honour it. The old arithmetic floored the
                # factor at zero, which deleted the gene's wild-type isoform and let the designed
                # record stand at a level the gene never had -- silently, in 23 of 30 IGI-SYN-SEQ-01
                # splice events and 20 of 30 in -02, because the junction target was drawn without
                # reference to the gene. The designer now draws it as a fraction of the gene, so this
                # should not trigger; if it does, the records are scaled to fit and it is said out
                # loud, because a truth table that overstates what the reads can carry is the failure
                # mode this whole branch exists to remove.
                scale = (have * MAX_REDISTRIBUTE_SHARE) / redistribute
                for d in drecs:
                    if d.get("reconcile") == "redistribute":
                        d["abundance"] *= scale
                log(f"  WARNING {gene} in clone {clone}: designed transcripts asked for "
                    f"{redistribute:.3f} of a {have:.3f} budget; scaled to "
                    f"{MAX_REDISTRIBUTE_SHARE:.0%} of it. The truth table overstates this junction.")
                redistribute = have * MAX_REDISTRIBUTE_SHARE
                stats[f"over_budget/{clone}"] += 1
            if replace:
                if clone == "NORMAL":
                    # keep the gene at what normal tissue really shows, not at the cohort tumour median
                    normal = max((d.get("normal_gene_tpm") or 0) for d in replace)
                    factor = min(1.0, float(normal) / have) if normal else 0.0
                else:
                    factor = 0.0
                stats[f"replace/{clone}"] += 1
            elif redistribute > 0:
                factor = max(0.0, (have - redistribute) / have)
                stats[f"redistribute/{clone}"] += 1
            else:
                continue
            for r in refs:
                r["abundance"] *= factor
        if stats:
            log("  reconciled designed transcripts against their genes: "
                + ", ".join(f"{k} x{v}" for k, v in sorted(stats.items())))
        return dict(stats)

    # ------------------------------------------------------------------ depth
    def coverage_plan(self, target_pairs, read_len, n_bins=60):
        """Per-record coverage proportional to abundance, grouped into log-spaced bins.

        Returns [(bin_index, coverage, [records])] and the realised pair count.
        """
        live = [r for r in self.records if r["abundance"] > 0 and r["sequence"]]
        denom = sum(r["abundance"] * len(r["sequence"]) for r in live)
        if denom <= 0:
            return [], 0
        k = target_pairs * 2 * read_len / denom
        for r in live:
            r["coverage"] = k * r["abundance"]
        covs = [r["coverage"] for r in live]
        lo, hi = max(min(covs), 1e-6), max(covs)
        if hi <= lo:
            return [(0, max(hi, 0.01), live)], target_pairs
        step = (math.log10(hi) - math.log10(lo)) / n_bins
        bins = defaultdict(list)
        for r in live:
            idx = min(n_bins - 1, int((math.log10(max(r["coverage"], lo)) - math.log10(lo)) / step))
            bins[idx].append(r)
        plan = []
        pairs = 0
        for idx in sorted(bins):
            recs = bins[idx]
            # the bin's coverage is the abundance-weighted mean, so total reads are preserved
            w = sum(x["coverage"] * len(x["sequence"]) for x in recs)
            bp = sum(len(x["sequence"]) for x in recs)
            cov = w / bp if bp else 0
            if cov <= 0:
                continue
            for r in recs:
                r["bin"] = idx
                r["bin_coverage"] = cov     # what the simulator was actually given
            plan.append((idx, cov, recs))
            pairs += cov * bp / (2 * read_len)
        return plan, int(pairs)

    def assign_record_ids(self):
        """Give every record a stable id, reproducible from the seed rather than from `hash()`."""
        for i, r in enumerate(sorted(self.records, key=lambda x: (x["id"], x["clone"], x["hap"]))):
            r["rec"] = f"r{i:09d}"

    def write_bin(self, recs, path):
        """FASTA for one abundance bin. Record names are stable ids, not descriptions, so nothing about
        the source can be read off a read; the manifest maps the id back to clone, haplotype and gene."""
        with open(path, "w") as fh:
            for r in recs:
                fh.write(f">{r['rec']}\n")
                s = r["sequence"]
                for j in range(0, len(s), 60):
                    fh.write(s[j:j + 60] + "\n")
        return path

    def attach_counts(self, read_map_path, read_len):
        """Record how many pairs each transcript actually produced, alongside how many were planned.

        Fragment ends cost reads on short molecules, so the realised count is below the plan and the gap
        widens as abundance falls. Consumers of the truth bundle should use the observed column.
        """
        import gzip
        from collections import Counter
        counts = Counter()
        with gzip.open(read_map_path, "rt") as fh:
            next(fh, None)
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) > 1:
                    counts[parts[1]] += 1
        for r in self.records:
            r["planned_pairs"] = r.get("bin_coverage", 0) * len(r["sequence"]) / (2 * read_len)
            r["observed_pairs"] = counts.get(r.get("rec", ""), 0)

    def write_manifest(self, path):
        cols = ["rec", "id", "source", "gene", "clone", "hap", "length", "abundance",
                "ideal_coverage", "bin", "bin_coverage", "planned_pairs", "observed_pairs"]
        with open(path, "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in self.records:
                fh.write("\t".join(str(x) for x in [
                    r.get("rec", ""), r["id"], r["source"], r.get("gene", ""), r["clone"], r["hap"],
                    len(r["sequence"]), f"{r['abundance']:.8g}",
                    f"{r.get('coverage', 0):.8g}", r.get("bin", ""),
                    f"{r.get('bin_coverage', 0):.8g}",
                    f"{r.get('planned_pairs', 0):.1f}", r.get("observed_pairs", "")]) + "\n")
        return path
