"""SNV and small-indel designer: builds a scored candidate pool from the annotation and fills the evidence grid."""
import random
from collections import defaultdict

from .annotation import CodingModel, translate
from .clones import detection_class
from .binding import NetMHCpan, spanning_peptides
from .genome import left_align, revcomp
from .expression import Expression
from .context import ContextAnnotator
from .mhcflurry_pred import DEFAULT_BINDER_NM, concordance
from . import diffcards

PRIMARY = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
CHR1TO6 = {f"chr{i}" for i in range(1, 7)}
AA3 = {}  # not needed; single-letter codes used throughout

# Fields a specialised designer attaches to a candidate, carried into the event row by `place`.
# Keeping the list here rather than in each designer is what makes them appear in the TSV, the diff
# card and the VCF without three separate edits per new field.
DECLARED_FIELDS = (
    # --- multi-nucleotide variants (`mnv_same_codon`)
    "mnv_codon", "mnv_components", "mnv_split_aa_changes", "mnv_split_mistranslates",
    # --- a germline het inside the designed epitope (`germline_in_epitope`)
    "epitope_phase", "epitope_germline_variant", "epitope_germline_hap", "epitope_germline_aa",
    "epitope_germline_n_in_window",
    "epitope_true_peptide", "epitope_true_rank_el",
    "epitope_refbg_peptide", "epitope_refbg_rank_el",
    "epitope_phaseblind_peptide", "epitope_phaseblind_rank_el",
    "epitope_phantom_peptide",
    # --- the two predictors compared across the 500 nM boundary (`predictor_discordant`)
    "mhcflurry_aff_nM", "mhcflurry_allele", "predictor_concordance",
    # --- the indel size/VAF ladder and the compound and negative indel classes
    "designed_test", "indel_length", "size_bin", "vaf_target", "vaf_abs_error",
    "transcript_position_class", "novel_9mers", "novel_9mers_total",
    "delins_deleted", "delins_inserted",
    # --- the haplotype-aware expected peptide, for indels as well as substitutions
    "expected_peptide", "expected_peptide_rank_el", "expected_protein_tail",
)


class Candidate(dict):
    """A candidate somatic change with everything needed to place it in a tier cell."""


class SnvIndelDesigner:
    def __init__(self, env, ds_name, ds_cfg, cfg, rng):
        self.env = env            # namespace: genome, tx, rep, expr, germline, ctx, clones, netmhc, hla
        self.ds = ds_name
        self.dcfg = ds_cfg
        self.publish_windows = bool((cfg.get("publish_haplotype_windows") or {})
                                    .get(ds_cfg.get("baseline"), False))
        self.cfg = cfg
        self.rng = rng
        self._capped = self.capped_windows()
        self.driver_genes = {d[0] for evs in ds_cfg.get("drivers", {}).values() for d in evs}
        self.excluded = self._excluded_regions()
        self.models = {}
        self.claimed = defaultdict(set)   # chrom -> positions already occupied by a designed event
        self.events = []
        self.cards = []
        self.n_id = defaultdict(int)

    # ------------------------------------------------------------------ helpers
    def capped_windows(self):
        """Low-mappability windows the design caps, as (chrom, start, end, label, share_per_tier)."""
        out = []
        for w in ((self.cfg.get("placement") or {}).get("low_mappability_windows") or []):
            try:
                chrom, span = str(w["region"]).split(":")
                s, e = span.split("-")
                out.append((chrom, int(s), int(e), str(w.get("label") or w["region"]),
                            float(w.get("max_share_per_tier", 1.0))))
            except (KeyError, ValueError):
                continue
        return out

    def capped_window(self, chrom, pos1):
        """The label of the capped window holding this locus, or '' when it is in none of them."""
        for c, s, e, label, _share in self._capped:
            if chrom == c and s <= pos1 <= e:
                return label
        return ""

    def window_budget(self, n_per_tier):
        """How many picks of ONE clonality tier each capped window may supply."""
        return {label: max(1, int(round(share * n_per_tier)))
                for _c, _s, _e, label, share in self._capped}

    def _excluded_regions(self):
        """Regions where random events are not placed: chromothripsis arm, homozygous deletions."""
        cm = self.env.clones
        out = []
        ct = self.dcfg.get("chromothripsis")
        if ct:
            out.append(cm.region(ct["region"]))
        out += [(c, s, e) for c, s, e, _ in cm.regions_with(lambda a, b: a + b == 0)]
        return out

    def _excluded(self, chrom, pos1):
        return any(c == chrom and s < pos1 <= e for c, s, e in self.excluded)

    def model(self, t):
        if t.tid not in self.models:
            self.models[t.tid] = CodingModel(t, self.env.genome)
        return self.models[t.tid]

    def claim(self, chrom, pos1, ref_len=1):
        """Reserve the reference span of an event, refusing one that overlaps an existing event.

        Two events at one position, or an indel whose deletion swallows another event, cannot both be
        expressed in one haplotype sequence. The genome builder would silently drop one and the truth
        table would then describe a change the reads do not contain.
        """
        span = range(pos1, pos1 + max(1, ref_len))
        taken = self.claimed[chrom]
        if any(p in taken for p in span):
            return False
        taken.update(span)
        return True

    def next_id(self, prefix):
        self.n_id[prefix] += 1
        return f"{self.ds}-{prefix}-{self.n_id[prefix]:04d}"

    # ------------------------------------------------------------------ candidate generation
    def sample_sites(self, n_genes, per_gene, kinds, region_filter=None, gene_filter=None):
        """Random CDS positions in representative transcripts; returns candidates classified by consequence."""
        genes = [t for t in self.env.rep.values() if t.chrom in PRIMARY and t.gene_name not in self.driver_genes
                 and (gene_filter is None or gene_filter(t))]
        self.rng.shuffle(genes)
        out = []
        for t in genes:
            if len(out) >= n_genes * per_gene:
                break
            cm = self.model(t)
            if len(cm.protein) < 60 or "*" in cm.protein:
                continue
            for _ in range(per_gene):
                # the whole coding span including the start and stop codons: excluding them made genuine
                # start-loss and stop-loss impossible to sample
                i = self.rng.randrange(0, len(cm.map))
                gpos = cm.map[i]
                if self._excluded(t.chrom, gpos):
                    continue
                if region_filter and not region_filter(t.chrom, gpos):
                    continue
                cand = self._make_candidate(t, cm, gpos, kinds)
                if cand:
                    out.append(cand)
        return out

    def _make_candidate(self, t, cm, gpos, kinds):
        g = self.env.genome
        ref = g.seq(t.chrom, gpos - 1, gpos)
        alts = [b for b in "ACGT" if b != ref]
        self.rng.shuffle(alts)
        tries = []
        if "snv" in kinds:
            tries += [(ref, a) for a in alts]
        if "indel" in kinds:
            L = self.rng.choice([1, 1, 2, 3, 4, 5, 6, 9, 12, 15, 21, 30])
            # THE DELETION AND THE INSERTION ARE NOT BOTH OFFERED, AND THE REASON IS A MEASURED BIAS.
            # This used to append the deletion and then the insertion, so the insertion was reached
            # only when the deletion had already failed -- and what makes a deletion fail is running
            # off the end of a CDS segment. An insertion needs one anchor base and succeeds anywhere:
            # measured over 14,355 sampled coding positions, a deletion resolves at 99.3 % of sites
            # more than 20 bp from a CDS edge but only 60.5 % within 2 bp, while an insertion resolves
            # at 100 % everywhere. Try-order therefore turned "the deletion did not fit" into "emit an
            # insertion", and 48 % of all emitted insertions landed within 5 bp of a CDS edge against
            # ~1.5 % expected. In the shipped catalogs it was worse still: 59 % (ds-01) and 74 %
            # (ds-02) of insertions within 5 bp, against 3-6 % for deletions and substitutions.
            #
            # That is not a harmless skew. An insertion at an exon edge is aligned by STAR as a
            # shifted splice junction with the inserted bases as mismatches rather than as an I in the
            # CIGAR, so the whole class reads as undetectable, and the insertion lane measured
            # exon-edge alignment instead of insertion calling. Found by the LENS indel reviewer on
            # 2026-11-26 from six designed insertions whose alt allele no caller could see.
            #
            # Choosing the class BEFORE the position is tested decouples them. A refusal now costs a
            # candidate rather than silently converting it, which `sample_sites` recovers by drawing
            # another position.
            if self.rng.random() < 0.5:
                anchor = g.seq(t.chrom, gpos - 1, gpos + L)      # deletion: ref = anchor + L bases
                tries.append((anchor, anchor[0]))
            else:
                ins = "".join(self.rng.choice("ACGT") for _ in range(L))
                tries.append((ref, ref + ins))                   # insertion after the anchor base
        for r, a in tries:
            # a somatic allele overlapping a germline variant cannot be written unambiguously in
            # reference coordinates, and the haplotype edit would not apply; skip such sites
            if self.env.germline.overlaps_variant(t.chrom, gpos, len(r)):
                continue
            # The SAME check on the LEFT-ALIGNED span, which is the one that is published and the one
            # the diff card and the read builder apply. place() normalises every indel before writing
            # it, and inside a repeat that can walk the deletion tens of bases to the left -- into a
            # span this guard never looked at. A germline SNV there makes the somatic REF unmatchable
            # on that haplotype, and germline.haplotype_seqs raises rather than silently drop it:
            #     ValueError: somatic edit CGT>C ... does not match the haplotype sequence 'TGT'
            # which is what killed 11779191_1 at 1 h 21 on 2026-11-19. The bug is older than that --
            # the guard has always checked the unnormalised span -- and only surfaced when the window
            # budget changed which candidates get drawn. An SNV never moves, so this costs nothing
            # for the classes that dominate the catalog.
            if len(r) != len(a):
                npos, nref, _nalt = left_align(self.env.genome, t.chrom, gpos, r, a)
                if (npos, len(nref)) != (gpos, len(r)) and \
                        self.env.germline.overlaps_variant(t.chrom, npos, len(nref)):
                    continue
            if any(p in self.claimed[t.chrom] for p in range(gpos, gpos + len(r))):
                continue          # another designed event already occupies this span
            mprot, k, cons = cm.mutate_protein(gpos, r, a)
            if mprot is None:
                continue
            want = {"snv": ("missense", "nonsense", "synonymous", "start_loss", "stop_loss"),
                    "indel": ("frameshift", "inframe_insertion", "inframe_deletion")}
            if cons not in sum((want[k] for k in kinds), ()):
                continue
            return self._annotate(t, cm, gpos, r, a, mprot, k, cons)
        return None

    def indel_candidate(self, t, cm, gpos, length, kind):
        """One indel of an EXACT length at a given coding position, or None.

        `_make_candidate` draws its length from a fixed list, so nothing could ask for a 23 bp
        deletion and the catalog's size distribution was whatever that list produced -- which is how
        both datasets ended up with 9 deletions of 21 bp or more in total. The ladder asks by length.

        Carries the same guards as `_make_candidate`, including the left-aligned germline check: an
        indel inside a repeat normalises leftwards, and a germline variant in the span it lands on
        makes the somatic REF unmatchable on that haplotype.
        """
        g = self.env.genome
        if kind == "del":
            ref = g.seq(t.chrom, gpos - 1, gpos + length).upper()
            if len(ref) != length + 1 or any(b not in "ACGT" for b in ref):
                return None
            alt = ref[0]
        else:
            anchor = g.seq(t.chrom, gpos - 1, gpos).upper()
            if len(anchor) != 1 or anchor not in "ACGT":
                return None
            ref = anchor
            alt = anchor + "".join(self.rng.choice("ACGT") for _ in range(length))
        if self._excluded(t.chrom, gpos):
            return None
        if self.env.germline.overlaps_variant(t.chrom, gpos, len(ref)):
            return None
        npos, nref, _nalt = left_align(self.env.genome, t.chrom, gpos, ref, alt)
        if (npos, len(nref)) != (gpos, len(ref)) and \
                self.env.germline.overlaps_variant(t.chrom, npos, len(nref)):
            return None
        if any(p in self.claimed[t.chrom] for p in range(gpos, gpos + len(ref))):
            return None
        mprot, k, cons = cm.mutate_protein(gpos, ref, alt)
        if mprot is None or cons not in ("frameshift", "inframe_insertion", "inframe_deletion"):
            return None
        return self._annotate(t, cm, gpos, ref, alt, mprot, k, cons)

    def _annotate(self, t, cm, gpos, ref, alt, mprot, k, cons):
        f = self.env.ctx.features(t.chrom, gpos, cm)
        tpm = self.env.expr.gene(t.gene_id)
        c = Candidate(chrom=t.chrom, pos=gpos, ref=ref, alt=alt, gene=t.gene_name, gene_id=t.gene_id, transcript=t.tid,
                      consequence=cons, aa_index=k, wt_protein=cm.protein, mut_protein=mprot,
                      gene_tpm=round(tpm, 3), expression_tier=Expression.tier(tpm),
                      isoform_tpm=self.env.expr.isoform_inclusive(t.gene_id, gpos, len(ref)),
                      context_features=f, context=ContextAnnotator.stratum(f),
                      nmd="escape" if (cons in ("nonsense", "frameshift") and cm.is_last_coding_exon(gpos)) else
                          ("sensitive" if cons in ("nonsense", "frameshift") else "na"))
        c["aa_change"] = self._aa_change(cm.protein, mprot, k, cons)
        c["neo_window"] = self._neo_window(cm.protein, mprot, k, cons)
        return c

    @staticmethod
    def _aa_change(wt, mut, k, cons):
        """Protein-level description. `k` can sit at or past the end of the wild-type protein for
        stop-loss, so every index is guarded rather than assumed to be inside both strings."""
        if k is None:
            return ""
        w = wt[k] if wt and k < len(wt) else "?"
        m = mut[k] if mut and k < len(mut) else "?"
        if cons == "missense":
            return f"{w}{k + 1}{m}"
        if cons == "nonsense":
            return f"{w}{k + 1}*"
        if cons == "synonymous":
            return f"{w}{k + 1}="
        if cons == "frameshift":
            return f"{w}{k + 1}fs*{max(0, len(mut) - k)}"
        if cons in ("inframe_insertion", "inframe_deletion"):
            return f"{w}{k + 1}{'ins' if cons.endswith('insertion') else 'del'}"
        if cons == "stop_loss":
            return f"*{len(wt) + 1}ext*{max(0, len(mut) - len(wt))}"
        if cons == "start_loss":
            return f"M1?"
        return cons

    @staticmethod
    def _neo_window(wt, mut, k, cons):
        """Mutant protein fragment containing every peptide (8-11mer) that spans a changed residue."""
        if k is None or cons in ("synonymous", "nonsense"):
            return ""
        if cons in ("missense", "inframe_insertion", "inframe_deletion", "stop_loss"):
            n_changed = 1 if cons == "missense" else max(1, len(mut) - len(wt)) if cons != "inframe_deletion" else 1
            return mut[max(0, k - 10):k + n_changed + 10]
        if cons == "frameshift":
            return mut[max(0, k - 10):]          # whole neo-ORF
        return ""

    # ------------------------------------------------------------------ binding
    def _n_changed(self, c):
        """How many mutant residues a peptide must span to be a neoepitope."""
        cons = c["consequence"]
        if cons == "missense":
            return 1
        if cons == "inframe_insertion":
            return max(1, (len(c["alt"]) - len(c["ref"])) // 3)
        if cons == "inframe_deletion":
            return 1                      # the junction residue
        if cons in ("frameshift", "stop_loss", "start_loss"):
            mut, k = c["mut_protein"], c["aa_index"]
            return max(1, len(mut) - k) if (mut and k is not None) else 1
        return 1
        return 0

    def score(self, cands, lengths=(8, 9, 10, 11)):
        """Assign binding tiers: score every mutation-spanning peptide, discard peptides also present in
        the wild-type protein, and take the best remaining %rank_EL across the patient's alleles."""
        want = {}
        for c in cands:
            n = self._n_changed(c)
            if not n or c["aa_index"] is None or not c.get("mut_protein"):
                c["_mut_peps"], c["_wt_peps"] = set(), set()
                continue
            mp = spanning_peptides(c["mut_protein"], c["aa_index"], n, lengths)
            wp = spanning_peptides(c["wt_protein"], c["aa_index"], 1, lengths) if c.get("wt_protein") else set()
            c["_mut_peps"], c["_wt_peps"] = mp, wp
            for p in mp:
                want[p] = True
        if want:
            self.env.netmhc.predict(list(want), self.env.hla)
        for c in cands:
            neo = sorted(c.get("_mut_peps", set()) - c.get("_wt_peps", set()))
            res = self.env.netmhc.predict(neo, self.env.hla) if neo else {}
            best = None
            n_lt2 = 0
            for pep, al in res.items():
                r, allele, aff = NetMHCpan.best(al)
                if r <= 2.0:
                    n_lt2 += 1
                if best is None or r < best[0]:
                    best = (r, allele, aff, pep)
            if best:
                c["best_rank"], c["best_allele"], c["best_aff_nM"], c["best_peptide"] = round(best[0], 3), best[1], round(best[2], 1), best[3]
                c["binding_tier"] = NetMHCpan.tier(best[0])
            else:
                c["best_rank"] = c["best_allele"] = c["best_aff_nM"] = c["best_peptide"] = None
                c["binding_tier"] = "na"
            c["n_neopeptides_rank_lt2"] = n_lt2
            # Owner decision D4: the same event scored again over the alleles the tumour still has. A
            # tumour that has lost an HLA haplotype cannot present through the alleles on it, so both
            # numbers are real; the grid is filled on the all-allele tier because that is how LENS ranks.
            self._retained_fields(c, res, neo)
            c.pop("_mut_peps", None)
            c.pop("_wt_peps", None)
        self._score_wt_counterparts(cands)
        self._score_second_predictor(cands)
        return cands

    def _score_second_predictor(self, cands):
        """MHCflurry's affinity for the same best peptide and allele, and whether the two agree.

        Only the best (peptide, allele) pair of each candidate is submitted, not the whole spanning
        set: the question is whether the call the catalog publishes would survive a different
        predictor, and that call is about one pair. Doing it for every peptide would multiply the work
        by roughly thirty for a number nothing reads.
        """
        mf = getattr(self.env, "mhcflurry", None)
        if mf is None:
            return
        pairs = [(c["best_peptide"], c["best_allele"]) for c in cands
                 if c.get("best_peptide") and c.get("best_allele")]
        if not pairs:
            return
        got = mf.predict(pairs)
        thr = float(((self.cfg.get("binding") or {}).get("binder_aff_nM")) or DEFAULT_BINDER_NM)
        for c in cands:
            pep, allele = c.get("best_peptide"), c.get("best_allele")
            aff = got.get((pep, allele)) if pep and allele else None
            c["mhcflurry_aff_nM"] = round(aff, 1) if aff is not None else None
            c["mhcflurry_allele"] = allele if aff is not None else None
            c["predictor_concordance"] = concordance(c.get("best_aff_nM"), aff, binder_nM=thr)

    def _retained_fields(self, c, res, neo):
        """Binding over the retained alleles only, and whether the best allele is one the tumour lost."""
        rr, ral, _raff, rpep = NetMHCpan.best_over(res, neo, among=self.env.hla_retained)
        c["best_rank_el_retained"] = round(rr, 3) if rr is not None else None
        c["best_allele_retained"] = ral
        c["best_peptide_retained"] = rpep
        c["binding_tier_retained"] = NetMHCpan.tier(rr)
        c["best_allele_is_lost"] = bool(c.get("best_allele") and c["best_allele"] in self.env.hla_lost)

    @staticmethod
    def presentation_class(c):
        """Whether the designed epitope can be presented at all once HLA loss is accounted for.

        `detection_class` says whether a variant can be SEEN in the reads. This says whether, having
        been seen, it can be PRESENTED -- and the two failures are not the same failure. An event whose
        only binder sits on an allele the designed LOH removes is absent by construction, exactly as a
        below-detection event is, and a presentation-recall denominator that contains it is measuring
        the copy-number design rather than the pipeline. Audit follow-up (c), 2026-11-26.

          presented         a binder (strong or weak) survives on an allele the tumour retains
          lost_to_hla_loh   a binder exists over all six alleles but not over the retained ones
          not_presented     no binder either way; nothing was lost, there was nothing there
        """
        binds = ("strong", "weak")
        bt, btr = c.get("binding_tier", "na"), c.get("binding_tier_retained", "na")
        if bt not in binds:
            return "not_presented"
        return "presented" if btr in binds else "lost_to_hla_loh"

    # ------------------------------------------------------------------ haplotype-aware epitopes
    def _hap_protein(self, cm, edits):
        """The transcript's protein with single-base substitutions applied to its CDS.

        SNVs only, and every edit must land inside the CDS. An insertion or deletion would move every
        downstream base and `cm.map` -- the genomic/CDS coordinate map this whole module is expressed
        against -- would no longer describe the sequence. Returns None rather than a wrong protein when
        an edit does not match, because a silently skipped edit is a truth row describing a peptide the
        reads do not contain.
        """
        cds = list(cm.cds)
        for pos, ref, alt in edits:
            i = cm.pos_index.get(pos)
            if i is None:
                return None
            r, a = (ref, alt) if cm.t.strand == "+" else (revcomp(ref), revcomp(alt))
            if len(r) != 1 or len(a) != 1 or cds[i] != r:
                return None
            cds[i] = a
        prot = translate("".join(cds))
        stop = prot.find("*")
        return prot[:stop] if stop >= 0 else prot

    def _best_neopeptide(self, mut_prot, wt_prot, k, among=None):
        """Best (rank, allele, peptide) over the peptides that span residue `k` and are not in `wt_prot`."""
        if not mut_prot or k is None or k >= len(mut_prot):
            return None, None, None
        mp = spanning_peptides(mut_prot, k, 1)
        wp = spanning_peptides(wt_prot, k, 1) if wt_prot else set()
        neo = sorted(mp - wp)
        if not neo:
            return None, None, None
        res = self.env.netmhc.predict(neo, self.env.hla)
        r, allele, _aff, pep = NetMHCpan.best_over(res, neo, among=among)
        return (round(r, 3) if r is not None else None), allele, pep

    def _epitope_on_background(self, cm, bg_edits, pos, ref, alt):
        """(rank, allele, peptide) for the somatic change read on a given germline background."""
        wt = self._hap_protein(cm, bg_edits)
        mut = self._hap_protein(cm, list(bg_edits) + [(pos, ref, alt)])
        if wt is None or mut is None:
            return None, None, None
        k = 0
        while k < min(len(wt), len(mut)) and wt[k] == mut[k]:
            k += 1
        if k >= len(mut):
            return None, None, None
        return self._best_neopeptide(mut, wt, k)

    def _wt_counterpart(self, c):
        """The wild-type peptide occupying the same window as the best mutant peptide.

        Defined only where mutant and wild-type proteins stay in register (substitutions); an indel or
        frameshift shifts everything downstream, so no counterpart exists.
        """
        if c.get("consequence") not in ("missense", "start_loss", "stop_loss"):
            return None
        pep, mut, wt = c.get("best_peptide"), c.get("mut_protein"), c.get("wt_protein")
        if not pep or not mut or not wt:
            return None
        s = mut.find(pep)
        if s < 0 or s + len(pep) > len(wt):
            return None
        cand = wt[s:s + len(pep)]
        return cand if cand != pep and "*" not in cand and "X" not in cand else None

    def _score_wt_counterparts(self, cands):
        """Rank the wild-type version of each best mutant peptide, to separate a genuinely novel epitope
        from one whose wild-type counterpart binds just as well (low agretopicity)."""
        pairs = {}
        for c in cands:
            wtp = self._wt_counterpart(c)
            if wtp:
                pairs[c["best_peptide"]] = wtp
        if pairs:
            self.env.netmhc.predict(sorted(set(pairs.values())), self.env.hla)
        for c in cands:
            wtp = pairs.get(c.get("best_peptide"))
            c["wt_peptide"] = wtp
            c["wt_peptide_rank"] = c["agretopicity"] = None
            if not wtp:
                continue
            res = self.env.netmhc.predict([wtp], self.env.hla).get(wtp)
            if not res:
                continue
            allele = c.get("best_allele")
            vals = res.get(allele) or min(res.values(), key=lambda v: v[0])
            c["wt_peptide_rank"] = round(vals[0], 3)
            if c.get("best_aff_nM") and vals[2]:
                c["agretopicity"] = round(vals[2] / c["best_aff_nM"], 3)   # >1 means the mutant binds better

    # ------------------------------------------------------------------ placement
    def place(self, c, clone, subclass, flagpost=False, hap=None, pre_cna=None, ase="balanced", pair_with=None):
        # The emitted coordinates are normalised, the designer's own are not. Consequence and amino-acid
        # change were computed against the coding position, which must stay where the codon is; the VCF
        # representation has to be leftmost or it will not match a caller's normalised output. Both
        # describe the same edit and the builder reproduces the same sequence from either.
        #
        # NORMALISE BEFORE CLAIMING, AND CLAIM BOTH SPANS. Claiming only the designer's position let two
        # indels whose anchors differ but whose LEFT-ALIGNED anchors coincide both pass -- each claimed a
        # free designer position, and the normalisation then collapsed them onto one. The genome builder
        # refuses the second as `overlapping_edit`, which took out chr8 of IGI-SYN-SEQ-01 and chr13 of
        # IGI-SYN-SEQ-02 in release-20261126 (IND-0540/0542, IND-0530/0534, IND-0537/0538 -- all pairs
        # one left-alignment apart inside a repeat). Reserving the union of the two spans is what makes
        # the claim mean what its docstring says.
        npos, nref, nalt = left_align(self.env.genome, c["chrom"], c["pos"], c["ref"], c["alt"])
        lo = min(c["pos"], npos)
        hi = max(c["pos"] + max(1, len(c["ref"])), npos + max(1, len(nref)))
        if not self.claim(c["chrom"], lo, hi - lo):
            return None           # overlaps an event already placed
        cm = self.env.clones
        if hap is None:
            retained = cm.retained_haplotypes(clone, c["chrom"], c["pos"])
            hap = self.rng.choice(retained) if retained else 0
        if pre_cna is None:
            pre_cna = (clone == "T") and (self.rng.random() < 0.5 if cm.wgd else True)
        vaf, mults, tcn = cm.vaf(c["chrom"], c["pos"], hap, clone, pre_cna=pre_cna)
        a, b, cn_label = cm.cn(clone, c["chrom"], c["pos"])
        # A same-length allele longer than one base is a multi-nucleotide variant, not an indel. It was
        # reaching the "indel" class and an IND- id purely because the test was "is it one base".
        iso = c.get("isoform_tpm") or {"exonic_tpm": "", "coding_tpm": "", "fraction": "",
                                       "n_isoforms_exonic": "", "n_isoforms": ""}
        klass, prefix = (("snv", "SNV") if len(c["ref"]) == len(c["alt"]) == 1 else
                         ("mnv", "MNV") if len(c["ref"]) == len(c["alt"]) else ("indel", "IND"))
        ev = {
            "event_id": self.next_id(prefix),
            "dataset": self.ds, "class": klass, "subclass": subclass,
            "chrom": c["chrom"], "pos": npos, "ref": nref, "alt": nalt, "gene": c["gene"], "transcript": c["transcript"],
            "consequence": c["consequence"], "aa_change": c["aa_change"], "nmd": c["nmd"],
            "haplotype": hap, "clone": clone, "ccf": cm.ccf(clone), "timing": "pre_cna" if pre_cna else "post_cna",
            "clonality_tier": cm.clonality_tier(clone, c["chrom"], c["pos"], hap),
            "expected_vaf_tumor": round(vaf, 4), "multiplicity": mults.get(clone, 0), "tumor_cn_at_locus": round(tcn, 2), "cn_segment": cn_label,
            "gene_tpm": c["gene_tpm"], "expression_tier": c["expression_tier"], "allelic_expression": ase,
            # `gene_tpm` sums every isoform, including the ones that splice this position out. These
            # four say what the RNA reads can actually carry; see Expression.isoform_inclusive.
            "isoform_exonic_tpm": iso["exonic_tpm"], "isoform_coding_tpm": iso["coding_tpm"],
            "isoform_tpm_fraction": iso["fraction"], "n_isoforms_carrying": iso["n_isoforms_exonic"],
            "n_isoforms": iso["n_isoforms"],
            # THE PER-VARIANT TIER. `expression_tier` is a property of the GENE the variant was
            # assigned to at design time; this one is a property of the variant, derived from the
            # transcripts it is actually coding in. They are both published because they answer
            # different questions, but a scorer asking "could this variant's peptide be expressed"
            # wants this column. Derived from `isoform_coding_tpm`, not `isoform_exonic_tpm`: a
            # variant in the UTR of one isoform and the CDS of another makes a peptide only from the
            # second, while the first still contributes RNA reads. Use the exonic figure for an
            # RNA-detectability question and this one for a presentation question.
            "expression_tier_isoform": Expression.tier(iso["coding_tpm"] or 0.0)
                                       if iso["coding_tpm"] != "" else "",
            "binding_tier": c.get("binding_tier", "na"), "best_rank_el": c.get("best_rank"), "best_allele": c.get("best_allele"),
            "wt_peptide": c.get("wt_peptide"), "wt_peptide_rank_el": c.get("wt_peptide_rank"), "agretopicity": c.get("agretopicity"),
            "best_peptide": c.get("best_peptide"), "best_aff_nM": c.get("best_aff_nM"), "n_neopeptides_rank_lt2": c.get("n_neopeptides_rank_lt2", 0),
            # owner decision D4: the same scoring restricted to the alleles the tumour retains
            "binding_tier_retained": c.get("binding_tier_retained", "na"),
            "best_rank_el_retained": c.get("best_rank_el_retained"),
            "best_allele_retained": c.get("best_allele_retained"),
            "best_peptide_retained": c.get("best_peptide_retained"),
            "best_allele_is_lost": c.get("best_allele_is_lost", False),
            "context": c["context"],
            # Reported next to `context`, not inside it: `context` is exclusive, so an indel that is
            # both a homopolymer and an exon edge shows only one of them. See cds_edge_class.
            "cds_edge_class": ContextAnnotator.cds_edge_class(c["context_features"]),
            "flagpost": flagpost, "chr1to6": c["chrom"] in CHR1TO6, "paired_event": pair_with or "",
        }
        # What the deepest DNA library can actually show for this event, so a scorer can keep a
        # below-detection tier out of its recall denominator instead of counting it as a miss.
        ev["detection_class"], ev["expected_alt_reads_at_reference_depth"] = detection_class(vaf, self.cfg)
        # The presentation counterpart of `detection_class`: whether the designed epitope can be
        # presented AT ALL after HLA loss. An event whose only binder sits on a lost allele is a
        # designed absence, and counting it as a missed call measures the loss, not the pipeline.
        ev["presentation_class"] = self.presentation_class(c)
        # Declared fields the specialised designers attach to a candidate. They are carried through
        # here rather than set by each caller so that every table, VCF and diff card sees them the
        # same way, and so an event that is not of that kind simply has them empty.
        for k in DECLARED_FIELDS:
            if k in c:
                ev[k] = c[k]
        ev.update({f"ctx_{k}": v for k, v in c["context_features"].items()})
        self._card(ev, c)
        self.events.append(ev)
        return ev

    def _card(self, ev, c):
        dna, wt_w, mut_w, win_off = diffcards.dna_card(
            self.env.genome, self.env.germline, ev["chrom"], ev["pos"], ev["ref"], ev["alt"],
            ev["haplotype"])
        # Where ALT sits in the haplotype window. Recorded rather than assumed to be FLANK_NT: a
        # germline indel upstream shifts it, and a consumer that hardcodes 20 is reading one base to
        # the side for those events. Written even when the window itself is withheld (D12), since the
        # offset discloses nothing on its own and whoever regenerates the window locally needs it.
        ev["window_variant_offset"] = win_off
        prot, wt_p, mut_p = diffcards.protein_card(c["wt_protein"], c["mut_protein"], c["aa_index"], c["consequence"])
        # Reconstructed haplotype windows disclose a real individual's genotype over the window. They are
        # published only for a consented reference baseline; elsewhere the truth table names the window and
        # whoever runs the recipe regenerates the sequence locally from their own copy of the VCF, so
        # nothing is lost by not shipping it (owner decision D12).
        if self.publish_windows:
            ev["wt_hap_window"], ev["mut_hap_window"] = wt_w, mut_w
            ev["wt_protein_window"], ev["mut_protein_window"] = wt_p, mut_p
        else:
            # the protein windows go too: the wild-type one is this individual's own protein over the
            # window and the mutant one is built on their germline background, so both disclose germline
            # coding variation
            ev["wt_hap_window"] = ev["mut_hap_window"] = "withheld"
            ev["wt_protein_window"] = ev["mut_protein_window"] = "withheld"
        if not self.publish_windows:
            # keep the coordinates and the change, drop the reconstructed sequence lines
            dna = [l for l in dna if not any(l.strip().startswith(k) for k in ("ref ", "hap0", "hap1"))]
            dna.append("  sequence  withheld; regenerate locally from the baseline VCF (D12)")
            prot = [l for l in prot if not any(l.strip().startswith(k) for k in ("WT ", "MUT "))]
        title = f"{ev['gene']} {ev['aa_change']} {ev['consequence']}  clone={ev['clone']} tier={ev['clonality_tier']} VAF={ev['expected_vaf_tumor']} expr={ev['expression_tier']} bind={ev['binding_tier']} ctx={ev['context']}"
        extra = {"peptide": f"{ev['best_peptide']} {ev['best_allele']} rank {ev['best_rank_el']}" if ev["best_peptide"] else "none"}
        if ev.get("wt_peptide"):
            extra["wt pep"] = (f"{ev['wt_peptide']} rank {ev['wt_peptide_rank_el']}"
                               f"  (agretopicity {ev['agretopicity']})")
        self.cards.append(diffcards.render(ev["event_id"], title, dna, prot, extra))

    # ------------------------------------------------------------------ high-level design
    def design(self, log=print):
        cfg = self.cfg["counts"]
        tiers = self.cfg["tiers"]
        clones = list(self.env.clones.clones)
        # 1. hotspots (flagposts). The clone comes from the dataset's driver list where that names the
        # same change: `drivers` and `hotspots` are two declarations of the same events, and placing
        # every hotspot on the trunk made the tables contradict the design, which puts PIK3CA H1047R on
        # clone A in dataset 01.
        driver_clone = {}
        for clone, entries in (self.dcfg.get("drivers") or {}).items():
            for entry in entries:
                if len(entry) >= 2:
                    driver_clone[(entry[0], entry[1])] = clone
        for gene, change in self.cfg.get("hotspots", []):
            c = self.hotspot(gene, change)
            if not c:
                log(f"  hotspot {gene} {change}: not resolvable in representative transcript, skipped")
                continue
            clone = driver_clone.get((gene, change), "T")
            self.place(c, clone, "hotspot", flagpost=True, pre_cna=(clone == "T"))
            if clone != "T":
                log(f"  hotspot {gene} {change}: placed on clone {clone} per the driver list")
        # 2. missense pool, scored
        ps = float(self.cfg.get("pool_scale", 1.0))
        P = lambda n: max(20, int(n * ps))
        log(f"  sampling missense pool (pool_scale={ps})")
        pool = [c for c in self.sample_sites(P(6000), 2, ("snv",)) if c["consequence"] == "missense"]
        # extra sampling inside LOH and amplified regions so those clonality tiers can be filled
        cm = self.env.clones
        loh = cm.regions_with(lambda a, b: (a == 0) != (b == 0))
        amp = cm.regions_with(lambda a, b: max(a, b) >= 4)
        def in_regions(regs):
            return lambda chrom, pos: any(c == chrom and s < pos <= e for c, s, e, _ in regs)
        pool += [c for c in self.sample_sites(P(1500), 3, ("snv",), region_filter=in_regions(loh)) if c["consequence"] == "missense"]
        # amplified regions hold only a few dozen genes, so sample many sites per gene there
        pool += [c for c in self.sample_sites(P(400), 40, ("snv",), region_filter=in_regions(amp)) if c["consequence"] == "missense"]
        log(f"  missense candidates: {len(pool)}; scoring binding")
        self.score(pool)
        used = set()
        def take(pred, n, prefer16=True, budget=None):
            picks = []
            avail = [c for c in pool if id(c) not in used and pred(c)]
            self.rng.shuffle(avail)
            # A candidate inside a capped window whose quota for this tier is spent goes to the BACK of
            # the queue, never out of it. A quota must not be able to leave a grid cell empty when the
            # capped window is the only place the tier exists -- that would trade a confounded tier for
            # an absent one.
            def spent(c):
                return (1 if budget is not None
                        and budget.get(self.capped_window(c["chrom"], c["pos"]), 1) <= 0 else 0)
            if prefer16:
                avail.sort(key=lambda c: (spent(c), 0 if c["chrom"] in CHR1TO6 else 1))
                half = [c for c in avail if c["chrom"] in CHR1TO6][: (n + 1) // 2]
                rest = [c for c in avail if id(c) not in {id(x) for x in half}][: n - len(half)]
                picks = half + rest
            else:
                avail.sort(key=spent)
                picks = avail[:n]
            for c in picks:
                used.add(id(c))
                if budget is not None:
                    w = self.capped_window(c["chrom"], c["pos"])
                    if w in budget:
                        budget[w] -= 1
            return picks
        # 3. core grid: clonality x expression x binding, clean context
        reps = cfg["snv_missense_grid_replicates"]
        # One budget per CLONALITY tier, spent across that tier's expression x binding cells. The cap is
        # meaningless per cell -- four picks cannot be 25 % of anything -- and the confounding it exists
        # to stop is a property of the tier as a whole.
        n_tier = reps * len(tiers["expression"]) * len(tiers["binding"])
        for ct in tiers["clonality"]:
            budget = self.window_budget(n_tier)
            for et in tiers["expression"]:
                for bt in tiers["binding"]:
                    def pred(c, et=et, bt=bt, ct=ct):
                        if c["context"] != "clean" or c["expression_tier"] != et or c["binding_tier"] != bt:
                            return False
                        # The grid's clonality axis is defined on a DIPLOID locus. A male's non-PAR chrX
                        # and chrY are hemizygous in the germline, so a site there would otherwise read
                        # as T_LOH -- one haplotype at zero copies -- when nothing was lost, or fill a
                        # T_het cell with a site whose expected VAF is the purity itself. Those belong
                        # to `T_hem`; see `CloneModel.clonality_tier`.
                        if cm.germline_cn(c["chrom"], c["pos"]) != (1, 1):
                            return False
                        need = {"T_LOH": lambda a, b: (a == 0) != (b == 0), "T_amp": lambda a, b: max(a, b) >= 4}.get(ct)
                        a, b, _ = cm.cn("T", c["chrom"], c["pos"])
                        if need:
                            return need(a, b)
                        return (a >= 1 and b >= 1) and max(a, b) < 4
                    picks = take(pred, reps, budget=budget)
                    clone = "T" if ct.startswith("T_") else ct
                    for c in picks:
                        hap = None
                        if ct == "T_LOH":
                            a, b, _ = cm.cn("T", c["chrom"], c["pos"]); hap = 0 if a >= 1 else 1
                        if ct == "T_amp":
                            a, b, _ = cm.cn("T", c["chrom"], c["pos"]); hap = 0 if a > b else 1
                        ase = self.rng.choice(["balanced", "balanced", "silenced", "dominant"]) if et != "T0" else "balanced"
                        self.place(c, clone, "grid_missense", hap=hap, pre_cna=True if ct.startswith("T_") else None, ase=ase)
                    if len(picks) < reps:
                        log(f"  grid cell {ct}/{et}/{bt}: only {len(picks)}/{reps} filled")
        # 4. context strata (missense, any expression, any binding)
        for stratum, n in cfg["snv_missense_context"].items():
            if stratum == "phased_pair":
                continue
            if stratum == "deep_intronic":
                picks = self.deep_intronic(n)
                for c in picks:
                    self.place(c, self.rng.choice(clones), "context_deep_intronic")
                continue
            picks = take(lambda c, s=stratum: c["context"] == s, n)
            if len(picks) < n and stratum in ("homopolymer", "segdup", "near_germline_het", "exon_edge"):
                extra = [c for c in self.sample_sites(P(3000), 3, ("snv",)) if c["consequence"] == "missense" and c["context"] == stratum]
                self.score(extra); pool.extend(extra); picks += take(lambda c, s=stratum: c["context"] == s, n - len(picks))
            for c in picks:
                self.place(c, self.rng.choice(clones), f"context_{stratum}")
            log(f"  context {stratum}: {len(picks)}/{n}")
        # 5. phased pairs: second SNV within 150 bp on the same haplotype, same clone
        n_pairs = cfg["snv_missense_context"].get("phased_pair", 0)
        made = 0
        for c in take(lambda c: c["context"] == "clean", n_pairs * 2):
            if made >= n_pairs:
                break
            partner = self.partner(c)
            if partner:
                clone = self.rng.choice(clones)
                e1 = self.place(c, clone, "phased_pair")
                self.place(partner, clone, "phased_pair", hap=e1["haplotype"], pre_cna=e1["timing"] == "pre_cna", pair_with=e1["event_id"])
                e1["paired_event"] = self.events[-1]["event_id"]
                made += 1
        log(f"  phased pairs: {made}/{n_pairs}")
        # 5b. events whose only binder sits on an allele the designed HLA LOH removes. The grid is
        # filled on the all-allele tier because that is how LENS ranks, so without a declared set of
        # these the dataset's escape events are whatever the draw happened to produce -- and a scorer
        # counting them as missed calls is measuring the copy-number design. See `presentation_class`.
        n_escape = cfg.get("hla_loss_escape", 0)
        if n_escape and self.env.hla_lost:
            picks = take(lambda c: c.get("binding_tier") == "strong"
                         and self.presentation_class(c) == "lost_to_hla_loh", n_escape)
            for c in picks:
                self.place(c, "T", "hla_loss_escape", pre_cna=True)
            log(f"  hla-loss escape: {len(picks)}/{n_escape}")
        elif n_escape:
            log(f"  hla-loss escape: 0/{n_escape} (no allele is lost in this dataset)")
        # 5c. a phased germline het inside the designed epitope, both arms
        gie = cfg.get("germline_in_epitope") or {}
        for phase in ("cis", "trans"):
            want = gie.get(phase, 0)
            if not want:
                continue
            got = self.germline_in_epitope(pool, want, phase, clones, used=used)
            log(f"  germline in epitope ({phase}): {len(got)}/{want}")
        # 5d. true multi-nucleotide variants
        n_mnv = cfg.get("mnv_same_codon", 0)
        if n_mnv:
            mnvs = self.mnv_candidates(n_mnv)
            self.score(mnvs)
            placed = 0
            for c in mnvs:
                if self.place(c, self.rng.choice(clones), "mnv_same_codon"):
                    placed += 1
            log(f"  same-codon MNVs: {placed}/{n_mnv}")
        # 5e. events the two predictors disagree about across the binder boundary. Without a declared
        # set, whether the dataset contains any is an accident of the draw, and a pipeline running the
        # other predictor finds the disagreement for itself with nothing to check it against.
        n_disc = cfg.get("predictor_discordant", 0)
        if n_disc and getattr(self.env, "mhcflurry", None) is not None:
            picks = take(lambda c: c.get("predictor_concordance") in
                         ("netmhcpan_only", "mhcflurry_only"), n_disc)
            for c in picks:
                self.place(c, self.rng.choice(clones), "predictor_discordant")
            log(f"  predictor-discordant: {len(picks)}/{n_disc}")
        elif n_disc:
            log(f"  predictor-discordant: 0/{n_disc} (no second predictor configured)")
        # 6. other SNV consequences
        other = self.sample_sites(P(6000), 2, ("snv",))
        for cons, key in (("nonsense", "snv_nonsense"), ("synonymous", "snv_synonymous")):
            cs = [c for c in other if c["consequence"] == cons]
            self.rng.shuffle(cs)
            for c in cs[:cfg[key]]:
                self.place(c, self.rng.choice(clones), cons)
        ssl = [c for c in other if c["consequence"] in ("start_loss", "stop_loss")]
        self.score([c for c in ssl if c["consequence"] == "stop_loss"])
        for c in ssl[:cfg["snv_start_stop_loss"]]:
            self.place(c, self.rng.choice(clones), c["consequence"])
        # 7. indels
        ind = self.sample_sites(P(8000), 2, ("indel",))
        fs_del = [c for c in ind if c["consequence"] == "frameshift" and len(c["ref"]) > len(c["alt"])]
        fs_ins = [c for c in ind if c["consequence"] == "frameshift" and len(c["ref"]) < len(c["alt"])]
        if_del = [c for c in ind if c["consequence"] == "inframe_deletion"]
        if_ins = [c for c in ind if c["consequence"] == "inframe_insertion"]
        for lst, key in ((fs_del, "indel_frameshift_del"), (fs_ins, "indel_frameshift_ins"), (if_del, "indel_inframe_del"), (if_ins, "indel_inframe_ins")):
            self.rng.shuffle(lst)
            sel = lst[:cfg[key]]
            self.score(sel)
            for c in sel:
                self.place(c, self.rng.choice(clones), key.replace("indel_", ""))
            log(f"  {key}: {len(sel)}/{cfg[key]}")
        hp = [c for c in ind if c["context"] == "homopolymer"]
        if len(hp) < cfg["indel_homopolymer"]:
            hp += [c for c in self.sample_sites(P(6000), 3, ("indel",)) if c["context"] == "homopolymer"]
        self.rng.shuffle(hp)
        sel = hp[:cfg["indel_homopolymer"]]
        self.score(sel)
        for c in sel:
            self.place(c, self.rng.choice(clones), "homopolymer_indel")
        log(f"  homopolymer indels: {len(sel)}/{cfg['indel_homopolymer']}")
        # 8. the declared indel ladder, the compound classes and the indel negatives
        self.ladder = None
        if self.cfg.get("indel_ladder"):
            from .indel_ladder import IndelLadder
            self.ladder = IndelLadder(self, self.cfg["indel_ladder"], log=log)
            self.ladder.design()
            self.ladder.design_compound(self.cfg.get("indel_compound") or {})
            self.ladder.design_negatives(self.cfg.get("indel_negatives") or {})
            self.ladder.design_edge_stress(self.cfg.get("indel_edge_stress") or {})
        # 9. the expected peptide, read on the event's own haplotype background. Done last so every
        # event is present; see `expected_peptide_fields`.
        self.expected_peptides(log=log)
        return self.events

    def expected_peptides(self, log=print):
        """The peptide each event really produces, read on its own haplotype with germline in phase.

        The published `best_peptide` is computed on the REFERENCE protein. For a substitution that is
        usually the same thing, but for a frameshift it need not be: the neo-ORF runs from the break
        to the new stop through whatever germline variation the haplotype carries, and an in-phase
        germline SNV anywhere in that tail changes the peptides it contains. Nothing recorded the
        difference, so a consumer could not tell the two apart.

        `expected_protein_tail` is the novel residues themselves, capped, so the whole neo-ORF does
        not have to be reconstructed to use the row.

        Subject to D12: the tail and the peptide are read off a real individual's haplotype, so they
        are withheld for a baseline whose reconstructed sequence may not be redistributed, exactly as
        the haplotype windows are. The RANK is still published -- it discloses nothing on its own --
        so the column is informative even where the sequence is not.
        """
        n_done = n_diff = 0
        for ev in self.events:
            t = self.env.tx.get(ev.get("transcript"))
            if t is None or ev.get("consequence") in ("intronic", "synonymous", None):
                continue
            try:
                cm = self.model(t)
            except (KeyError, ValueError):
                continue
            hap = int(ev.get("haplotype", 0))
            # Germline SNVs inside this transcript's CDS that are on the event's haplotype. Indels
            # are excluded: they would move `cm.map`, which every coordinate here is expressed
            # against. That limit is recorded rather than worked around.
            bg = []
            for pos, ref, alts, gt, phased in self.env.germline.variants(
                    t.chrom, min(t.cds[0][0], ev["pos"]) - 1, max(t.cds[-1][1], ev["pos"]) + 1):
                if not phased or len(ref) != 1 or cm.cds_index(pos) is None:
                    continue
                allele = gt[hap] if len(gt) == 2 else gt[0]
                if allele > 0 and len(alts[allele - 1]) == 1:
                    bg.append((pos, ref, alts[allele - 1]))
            wt = self._hap_protein(cm, bg)
            mut = self._mutant_on_background(cm, bg, ev["pos"], ev["ref"], ev["alt"])
            if wt is None or mut is None:
                continue
            k = 0
            while k < min(len(wt), len(mut)) and wt[k] == mut[k]:
                k += 1
            if k >= len(mut):
                continue
            r, _a, pep = self._best_neopeptide(mut, wt, k)
            n_done += 1
            if pep and pep != ev.get("best_peptide"):
                n_diff += 1
            ev["expected_peptide_rank_el"] = r
            tail = mut[k:k + 120]
            if self.publish_windows:
                ev["expected_peptide"] = pep or ""
                ev["expected_protein_tail"] = tail
            else:
                ev["expected_peptide"] = "withheld" if pep else ""
                ev["expected_protein_tail"] = "withheld"
        log(f"  expected peptides: {n_done} events, {n_diff} differ from the reference-background call")

    def _mutant_on_background(self, cm, bg, pos, ref, alt):
        """The mutant protein for an arbitrary edit (including an indel) on a germline background.

        `_hap_protein` takes substitutions only, because they keep `cm.map` valid. The somatic edit
        is applied afterwards, to the already-substituted CDS, by transcript offset -- which is safe
        because the background has not changed any length.
        """
        from .annotation import translate
        cds = list(cm.cds)
        for p, r, a in bg:
            i = cm.pos_index.get(p)
            if i is None:
                return None
            rr, aa = (r, a) if cm.t.strand == "+" else (revcomp(r), revcomp(a))
            if len(rr) != 1 or len(aa) != 1 or cds[i] != rr:
                return None
            cds[i] = aa
        seq = "".join(cds)
        i = cm.pos_index.get(pos)
        if i is None:
            return None
        ref_t, alt_t = (ref, alt) if cm.t.strand == "+" else (revcomp(ref), revcomp(alt))
        if cm.t.strand == "-":
            i = i - (len(ref_t) - 1)
        if i < 0 or seq[i:i + len(ref_t)] != ref_t:
            return None
        mut = seq[:i] + alt_t + seq[i + len(ref_t):]
        prot = translate(mut + cm._downstream(3000))
        stop = prot.find("*")
        return prot[:stop] if stop >= 0 else prot

    def hotspot(self, gene, change):
        """Resolve e.g. ('TP53','R248Q') to a genomic SNV in the representative transcript."""
        wt_aa, num, mut_aa = change[0], int(change[1:-1]), change[-1]
        # legacy hotspot numbering (e.g. BRAF V600E) may refer to a non-MANE isoform: try the representative first, then every complete CDS of the gene
        rep = next((t for t in self.env.rep.values() if t.gene_name == gene), None)
        others = [t for t in self.env.tx.values() if t.gene_name == gene and t.cds and t.gene_type == "protein_coding"
                  and "cds_start_NF" not in t.tags and "cds_end_NF" not in t.tags and (rep is None or t.tid != rep.tid)]
        t = None
        for cand_t in ([rep] if rep else []) + others:
            cmx = self.model(cand_t)
            if num - 1 < len(cmx.protein) and cmx.protein[num - 1] == wt_aa:
                t = cand_t
                break
        if t is None:
            return None
        cm = self.model(t)
        for off in range(3):
            i = (num - 1) * 3 + off
            gpos = cm.map[i]
            ref = self.env.genome.seq(t.chrom, gpos - 1, gpos)
            for alt in "ACGT":
                if alt == ref:
                    continue
                mprot, k, cons = cm.mutate_protein(gpos, ref, alt)
                if mprot and k == num - 1 and cons == "missense" and mprot[k] == mut_aa:
                    c = self._annotate(t, cm, gpos, ref, alt, mprot, k, cons)
                    self.score([c])
                    return c
        return None

    def partner(self, c):
        """A second missense SNV within 150 bp downstream in the same transcript."""
        t = self.env.tx[c["transcript"]]
        cm = self.model(t)
        i = cm.cds_index(c["pos"])
        if i is None:
            return None
        for _ in range(30):
            j = i + self.rng.randrange(1, 60)
            if j >= len(cm.map) - 3:
                continue
            gpos = cm.map[j]
            if abs(gpos - c["pos"]) > 150:
                continue
            ref = self.env.genome.seq(t.chrom, gpos - 1, gpos)
            for alt in self.rng.sample("ACGT", 4):
                if alt == ref:
                    continue
                mprot, k, cons = cm.mutate_protein(gpos, ref, alt)
                if mprot and cons == "missense":
                    p = self._annotate(t, cm, gpos, ref, alt, mprot, k, cons)
                    self.score([p])
                    return p
        return None

    def mnv_candidates(self, n, per_gene=6):
        """True multi-nucleotide variants: two adjacent bases of ONE codon, both changed, as one record.

        The failure this exists to test is a caller that splits a dinucleotide variant into two SNVs.
        Applied one at a time each half yields a DIFFERENT amino acid from the one the pair really
        produces, so a consequence annotator downstream of such a caller reports two missense changes
        that the protein never contains, and a neoantigen pipeline built on it predicts epitopes that
        do not exist. The catalog could not test it: the closest designed SNV pair in either dataset is
        3 bp apart, which is far enough that no caller merges them.

        Every candidate is required to mistranslate -- the true residue must differ from BOTH single-base
        residues -- and both halves are required to look like ordinary missense on their own (neither is
        synonymous, neither introduces a stop). A split caller therefore produces two plausible wrong
        answers rather than one obviously broken one, which is the case that gets through review.

        Only pairs that are adjacent in the GENOME are taken, so a codon broken across an intron is
        skipped rather than written as a record spanning the splice site.
        """
        genes = [t for t in self.env.rep.values()
                 if t.chrom in PRIMARY and t.gene_name not in self.driver_genes]
        self.rng.shuffle(genes)
        out = []
        for t in genes:
            if len(out) >= n:
                break
            cm = self.model(t)
            if len(cm.protein) < 60 or "*" in cm.protein:
                continue
            for _ in range(per_gene):
                if len(out) >= n:
                    break
                c = self._try_mnv(t, cm)
                if c:
                    out.append(c)
        return out

    def _try_mnv(self, t, cm):
        i = self.rng.randrange(0, len(cm.map))
        c0 = (i // 3) * 3
        if c0 + 2 >= len(cm.map):
            return None
        codon = cm.cds[c0:c0 + 3]
        if len(codon) != 3 or any(b not in "ACGT" for b in codon):
            return None
        wt_aa = translate(codon)
        if wt_aa in ("*", "X"):
            return None
        codon_no = c0 // 3 + 1
        offsets = [0, 1]
        self.rng.shuffle(offsets)
        for o in offsets:
            ga, gb = cm.map[c0 + o], cm.map[c0 + o + 1]
            if abs(ga - gb) != 1:
                continue                      # the codon is split across an intron
            pairs = [(x, y) for x in "ACGT" for y in "ACGT"
                     if x != codon[o] and y != codon[o + 1]]
            self.rng.shuffle(pairs)
            for x, y in pairs:
                mut_aa = translate(codon[:o] + x + y + codon[o + 2:])
                aa_x = translate(codon[:o] + x + codon[o + 1:])
                aa_y = translate(codon[:o + 1] + y + codon[o + 2:])
                if mut_aa in ("*", "X") or mut_aa == wt_aa:
                    continue
                if any(a in ("*", "X") or a == wt_aa for a in (aa_x, aa_y)):
                    continue                  # a split half must still read as ordinary missense
                if mut_aa in (aa_x, aa_y):
                    continue                  # no mistranslation: splitting it would get the right answer
                # Genomic representation. On the minus strand the transcript's two bases are the
                # reverse complement of the reference pair, and the leftmost genomic position is the
                # SECOND of them.
                if t.strand == "+":
                    pos, ref, alt = ga, codon[o:o + 2], x + y
                    split = [(ga, aa_x), (gb, aa_y)]
                else:
                    pos, ref, alt = gb, revcomp(codon[o:o + 2]), revcomp(x + y)
                    split = [(gb, aa_y), (ga, aa_x)]
                if self.env.genome.seq(t.chrom, pos - 1, pos + 1).upper() != ref:
                    continue
                if self._excluded(t.chrom, pos):
                    continue
                if self.env.germline.overlaps_variant(t.chrom, pos, 2):
                    continue
                if any(p in self.claimed[t.chrom] for p in (pos, pos + 1)):
                    continue
                mprot, k, cons = cm.mutate_protein(pos, ref, alt)
                if mprot is None or cons != "missense" or k != codon_no - 1:
                    continue
                c = self._annotate(t, cm, pos, ref, alt, mprot, k, cons)
                c["mnv_codon"] = codon_no
                c["mnv_components"] = ",".join(
                    f"{t.chrom}:{p}:{ref[j]}>{alt[j]}" for j, (p, _aa) in enumerate(split))
                c["mnv_split_aa_changes"] = ",".join(
                    f"{wt_aa}{codon_no}{aa}" for _p, aa in split)
                c["mnv_split_mistranslates"] = True
                return c
        return None

    def coding_hets(self, t, cm, gpos, window_aa=8):
        """Phased germline het SNVs in this CDS near `gpos` but in a different codon.

        `window_aa` is 8 because a 9-mer spanning the somatic residue reaches 8 residues either side of
        it; a het further away than that cannot share a class I peptide with the somatic change.
        """
        i = cm.cds_index(gpos)
        if i is None:
            return []
        k = i // 3
        out = []
        # Scan a generous genomic window: 8 residues is 24 coding bases, but an intron can put them
        # thousands of bases apart, so the CDS index is what filters, not the genomic distance.
        for pos, ref, alts, gt, phased in self.env.germline.variants(
                t.chrom, gpos - 1 - 20_000, gpos + 20_000):
            if not phased or len(gt) != 2 or len(ref) != 1:
                continue
            # exactly one haplotype non-reference: a site carrying two different ALTs has no reference
            # haplotype, so "the somatic change is on the other one" has nothing to mean
            if sorted(gt)[0] != 0 or sorted(gt)[1] == 0:
                continue
            alt_hap = 0 if gt[0] > 0 else 1
            alt = alts[gt[alt_hap] - 1]
            if len(alt) != 1:
                continue
            j = cm.cds_index(pos)
            if j is None or j // 3 == k or abs(j // 3 - k) > window_aa:
                continue
            # The het has to CHANGE A RESIDUE, or the whole case is vacuous: a synonymous germline
            # het leaves all three backgrounds with the same peptide, there is no phantom, and the
            # row teaches nothing while claiming to test phasing. Measured on the first pass, 3 of 6
            # otherwise-eligible candidates were synonymous. A nonsense het is excluded too -- it
            # truncates the protein and destroys the epitope rather than altering it.
            _mp, _mk, cons = cm.mutate_protein(pos, ref, alt)
            if cons != "missense":
                continue
            out.append({"pos": pos, "ref": ref, "alt": alt, "alt_hap": alt_hap, "aa_index": j // 3})
        return out

    def germline_in_epitope(self, pool, n, phase, clones, used=None):
        """Somatic missense whose designed epitope also contains a phased germline het.

        Which peptide is real depends on PHASE, and the two naive pipelines fail on opposite arms:

          cis    the het is on the somatic haplotype, so the true peptide carries both changes. A tool
                 that predicts from the reference proteome emits a peptide the patient cannot make.
          trans  the het is on the other haplotype, so the true peptide carries only the somatic change.
                 A tool that personalises the proteome but ignores phase adds the germline residue and
                 emits a peptide that exists on neither haplotype.

        Both arms are designed so the comparison is a measurement rather than an anecdote: the ALPL and
        ITM2C cases in earlier releases were accidents of sampling, found after the fact, and nothing
        declared how many there were or which way they were phased. Every row carries the peptide on all
        three backgrounds, so a scorer can say which of the two mistakes a pipeline made.
        """
        made = []
        for orig in list(pool):
            if len(made) >= n:
                break
            c = orig
            if used is not None and id(orig) in used:
                continue
            if c.get("consequence") != "missense" or len(c["ref"]) != 1 or len(c["alt"]) != 1:
                continue
            t = self.env.tx.get(c["transcript"])
            if t is None:
                continue
            cm = self.model(t)
            hets = self.coding_hets(t, cm, c["pos"])
            if not hets:
                continue
            # Nearest in RESIDUE space first. Being inside the 8-residue window only means the het
            # could share a peptide with the somatic change; whether it shares the BEST one is
            # another matter, and the closer it is the likelier that is. Measured on real candidates,
            # a het 3 residues away sat outside the best peptide and the row would have been vacuous.
            k_som = cm.cds_index(c["pos"]) // 3
            hets.sort(key=lambda h: abs(h["aa_index"] - k_som))
            h = hets[0]
            hap = h["alt_hap"] if phase == "cis" else 1 - h["alt_hap"]
            clone = self.rng.choice(clones)
            # The event must sit on a haplotype the clone still has, or it is designed to zero copies.
            if hap not in self.env.clones.retained_haplotypes(clone, c["chrom"], c["pos"]):
                continue
            # EVERY het in the window matters, not just the one the row is named for. The true peptide
            # is read on the somatic haplotype's own background, so it carries whichever of them are
            # on that haplotype; a phase-blind pipeline applies all of them regardless. Modelling only
            # the named het would publish a true peptide the haplotype does not actually produce
            # whenever a second het sits in the same window.
            bg = [(x["pos"], x["ref"], x["alt"]) for x in hets]
            true_bg = [(x["pos"], x["ref"], x["alt"]) for x in hets if x["alt_hap"] == hap]
            tr, _ta, tp = self._epitope_on_background(cm, true_bg, c["pos"], c["ref"], c["alt"])
            rr, _ra, rp = self._epitope_on_background(cm, [], c["pos"], c["ref"], c["alt"])
            pr, _pa, pp = self._epitope_on_background(cm, bg, c["pos"], c["ref"], c["alt"])
            # The arm must actually be wrong for the pipeline it targets, or the row is a phasing test
            # that nothing can fail. In cis the reference-background peptide has to differ from the
            # true one; in trans the phase-blind peptide does.
            phantom = rp if phase == "cis" else pp
            if not tp or not phantom or phantom == tp:
                continue
            c = dict(c)
            c["epitope_phase"] = phase
            c["epitope_germline_variant"] = f"{c['chrom']}:{h['pos']}:{h['ref']}>{h['alt']}"
            c["epitope_germline_hap"] = h["alt_hap"]
            c["epitope_germline_aa"] = h["aa_index"] + 1
            # More than one het in the window means the peptides are not explained by the named
            # variant alone, which a reader comparing the row to the VCF would otherwise have to
            # work out for themselves.
            c["epitope_germline_n_in_window"] = len(hets)
            c["epitope_true_peptide"], c["epitope_true_rank_el"] = tp, tr
            c["epitope_refbg_peptide"], c["epitope_refbg_rank_el"] = rp, rr
            c["epitope_phaseblind_peptide"], c["epitope_phaseblind_rank_el"] = pp, pr
            # The peptide the pipeline that gets THIS arm wrong would emit, named outright so a scorer
            # can count it as a false positive instead of rediscovering it.
            c["epitope_phantom_peptide"] = phantom
            ev = self.place(c, clone, f"germline_in_epitope_{phase}", hap=hap)
            if ev:
                made.append(ev)
                if used is not None:
                    used.add(id(orig))
        return made

    def deep_intronic(self, n):
        """Non-coding SNVs > 50 bp inside introns of expressed genes and outside the capture BED (WGS-only sites)."""
        out = []
        genes = [t for t in self.env.rep.values() if t.chrom in PRIMARY and t.n_exons() > 2]
        self.rng.shuffle(genes)
        for t in genes:
            if len(out) >= n:
                break
            introns = [(t.exons[i][1] + 1, t.exons[i + 1][0] - 1) for i in range(len(t.exons) - 1) if t.exons[i + 1][0] - t.exons[i][1] > 400]
            if not introns:
                continue
            s, e = self.rng.choice(introns)
            gpos = self.rng.randrange(s + 150, e - 150)
            if self._excluded(t.chrom, gpos):
                continue
            f = self.env.ctx.features(t.chrom, gpos)
            if f["on_target"]:
                continue
            ref = self.env.genome.seq(t.chrom, gpos - 1, gpos)
            alt = self.rng.choice([b for b in "ACGT" if b != ref])
            tpm = self.env.expr.gene(t.gene_id)
            c = Candidate(chrom=t.chrom, pos=gpos, ref=ref, alt=alt, gene=t.gene_name, gene_id=t.gene_id, transcript=t.tid,
                          consequence="intronic", aa_index=None, wt_protein=None, mut_protein=None, aa_change="", neo_window="",
                          gene_tpm=round(tpm, 3), expression_tier=Expression.tier(tpm),
                          isoform_tpm=self.env.expr.isoform_inclusive(t.gene_id, gpos, len(ref)),
                          context_features=f, context="deep_intronic", nmd="na")
            out.append(c)
        return out
