"""The designed indel ladder: size and VAF as declared axes, not as whatever the draw produced.

The catalog's indels were sampled with a length drawn from a fixed list and a VAF that fell out of
whichever clone the event landed in. Two consequences, both measured on release 20261102:

* Nine deletions of 21 bp or more existed across both datasets, and all nine were lost. That is not
  a measurement of long-deletion sensitivity; it is nine anecdotes, and a caller could have been
  perfect or useless on the class without the number changing.
* VAF was a long tail running down into the undetectable, so sensitivity could not be read as a
  curve -- the low end was dominated by events no depth could have shown.

This module makes both axes explicit. Every cell of (size bin x insertion/deletion x frame class) is
filled to a declared count, and each event is given a VAF TARGET from a fixed ladder, placed on the
(clone, haplotype, timing) combination that comes closest to it at that locus. Target and achieved
value are both recorded, so the ladder states its own accuracy instead of implying one.

Cells that cannot exist are declared rather than silently missed: there is no in-frame indel of 1 or
2 bp, because an in-frame indel is a multiple of three. The summary names them so a reader does not
read a structural impossibility as a shortfall.

Every event also carries `designed_test`, a short slug naming what it is there to test, so the fate
table scores itself rather than requiring the reader to reconstruct the intent from the columns.
"""
from collections import Counter

PRIMARY = [f"chr{i}" for i in range(1, 23)] + ["chrX"]

# Where the mutant protein's novel tail is read from, for `transcript_position_class`.
_UTR_SLOP = 3


def bins_from_cfg(cfg):
    out = []
    for b in (cfg.get("size_bins") or []):
        try:
            out.append((str(b["label"]), int(b["min"]), int(b["max"])))
        except (KeyError, TypeError, ValueError):
            continue
    return out


def lengths_in(lo, hi, frame, cap=24):
    """Lengths in [lo, hi] belonging to a frame class, thinned so a wide bin is not enumerated whole."""
    want_fs = frame == "frameshift"
    ls = [L for L in range(lo, hi + 1) if ((L % 3 != 0) == want_fs)]
    if len(ls) <= cap:
        return ls
    step = max(1, len(ls) // cap)
    return ls[::step][:cap]


class IndelLadder:
    """Fills the size x VAF ladder, the compound classes and the indel negative controls."""

    def __init__(self, des, cfg, log=print):
        self.des = des                      # SnvIndelDesigner
        self.env = des.env
        self.rng = des.rng
        self.cfg = cfg                      # the `indel_ladder` block of design.yaml
        self.log = log
        self.report = {"cells": {}, "structurally_empty": [], "vaf": {}}
        self._proteome = None
        self._rungs = {}            # rung -> how many events it already holds

    # ------------------------------------------------------------------ helpers
    def genes(self):
        g = [t for t in self.env.rep.values()
             if t.chrom in PRIMARY and t.gene_name not in self.des.driver_genes]
        self.rng.shuffle(g)
        return g

    def proteome(self):
        """Every representative protein concatenated, for 'does this peptide exist elsewhere'.

        One string rather than a set of k-mers: 20k proteins is roughly 11 Mb of sequence, where a
        substring search is microseconds, while the equivalent 8-11mer set would be tens of millions
        of entries held in memory for a question asked a few hundred times.
        """
        if self._proteome is None:
            parts = []
            for t in self.env.rep.values():
                try:
                    p = self.des.model(t).protein
                except (KeyError, ValueError):
                    continue
                if p:
                    parts.append(p)
            self._proteome = "|".join(parts)
        return self._proteome

    def achievable(self, chrom, pos):
        """Every (clone, hap, pre_cna) option at a locus with the VAF it would produce."""
        cm = self.env.clones
        out = []
        for clone in cm.clones:
            for hap in cm.retained_haplotypes(clone, chrom, pos):
                for pre in ((True, False) if clone == "T" else (False,)):
                    v, _m, _t = cm.vaf(chrom, pos, hap, clone, pre_cna=pre)
                    if v > 0:
                        out.append((v, clone, hap, pre))
        return out

    @staticmethod
    def tolerance(target):
        """How far from a target VAF still counts as that rung of the ladder.

        Relative, with an absolute floor so the low rungs are not held to an impossible precision.
        A step that cannot be reached within this is REFUSED rather than filled with the nearest
        achievable value -- otherwise two rungs quietly collapse onto one number and the ladder
        reports five steps while measuring four.

        The constant is 0.30 because the rungs must not OVERLAP: at 0.35 the 5 % window reached
        0.0675 and the 10 % window began at 0.065, so a VAF of 0.066 belonged to both and the rung
        an event was filed under depended on which was tried first. `vaf_steps` and this constant
        are therefore coupled, and `test_vaf_tolerance_separates_the_rungs` fails if a change to
        either reintroduces an overlap.
        """
        return max(0.01, 0.30 * target)

    def place_at_vaf(self, c, target, subclass, designed_test, extra=None):
        """Place a candidate on whichever (clone, hap, timing) lands nearest a target VAF.

        Refuses when nothing at this locus comes within `tolerance`. Measured on IGI-SYN-SEQ-01, the
        floor is 0.042 -- subclone A1 at CCF 0.12 behind purity 0.70 on a diploid locus -- so the
        0.02 rung is unreachable in that dataset and filling it would have labelled 0.042 events as
        the 2 % step. IGI-SYN-SEQ-02 reaches it (purity 0.45, A1 at 0.10, WGD denominator), so the
        rung is real for the pair and is reported per dataset rather than removed from the design.
        """
        opts = self.achievable(c["chrom"], c["pos"])
        if not opts:
            return None
        v, clone, hap, pre = min(opts, key=lambda o: abs(o[0] - target))
        if abs(v - target) > self.tolerance(target):
            miss = self.report.setdefault("unreachable", {}).setdefault(str(target), [])
            miss.append(round(v, 4))
            return None
        c = dict(c)
        c["vaf_target"] = target
        c["designed_test"] = designed_test
        if extra:
            c.update(extra)
        ev = self.des.place(c, clone, subclass, hap=hap, pre_cna=pre)
        if ev:
            ev["vaf_target"] = target
            ev["vaf_abs_error"] = round(abs(float(ev["expected_vaf_tumor"]) - target), 4)
            self.report["vaf"].setdefault(str(target), []).append(ev["expected_vaf_tumor"])
        return ev

    # ------------------------------------------------------------------ labels
    def transcript_position_class(self, c):
        """Where in the transcript the indel sits and how its consequence resolves.

        These are the positions a frameshift annotator gets wrong in different ways, and they were
        previously only implicit in the coordinates. Returned as a sorted comma-joined slug list so
        one event can carry several.
        """
        out = set()
        t = self.env.tx.get(c["transcript"])
        if t is None:
            return ""
        cm = self.des.model(t)
        pos, ref = c["pos"], c["ref"]
        span = range(pos, pos + len(ref))
        idx = [cm.cds_index(p) for p in span]
        inside = [i for i in idx if i is not None]

        if any(i is None for i in idx) and inside:
            out.add("spans_splice_site")       # part of the reference span is not coding
        if inside and min(inside) // 3 == 0:
            out.add("first_codon")
        edge = c.get("context_features", {}).get("cds_edge_bp")
        if edge is not None and edge <= 2:
            out.add("exon_boundary")
        if c.get("nmd") == "escape":
            out.add("nmd_escape")
        elif c.get("nmd") == "sensitive":
            out.add("nmd_target")

        wt, mut, k = c.get("wt_protein"), c.get("mut_protein"), c.get("aa_index")
        if c["consequence"] == "frameshift" and mut is not None and k is not None:
            # A neo-ORF longer than the coding sequence left downstream of the break ran past the
            # annotated stop and is being read out of the 3'UTR.
            if inside:
                remaining = (len(cm.cds) - min(inside)) // 3
                if len(mut) - k > remaining + _UTR_SLOP:
                    out.add("tail_into_3utr")
            # The tail crosses an exon junction when the residues after the break are coded by bases
            # from more than one exon.
            if inside:
                lo = min(inside)
                tail_positions = cm.map[lo:lo + 3 * max(1, len(mut) - k)]
                exons = {cm.exon_number(p) for p in tail_positions[:300]}
                exons.discard(None)
                if len(exons) > 1:
                    out.add("tail_crosses_exon_junction")
        if c["consequence"] in ("inframe_insertion", "inframe_deletion") and wt and mut:
            if "*" in mut[:len(mut)] and "*" not in wt:
                out.add("inframe_creates_stop")
            if len(mut) > len(wt) + 2:
                out.add("inframe_removes_stop")
        return ",".join(sorted(out))

    def novel_peptide_check(self, c):
        """Whether the mutant protein's novel residues yield any 9-mer not already in the proteome.

        Two designed negatives come out of this: an in-frame deletion of a whole repeat unit whose
        junction peptide is unremarkable, and an indel whose neo-peptides exist elsewhere in the
        human proteome. Both look like neoantigens to a pipeline that does not check, and neither is.
        """
        mut, k = c.get("mut_protein"), c.get("aa_index")
        if not mut or k is None or k >= len(mut):
            return None, None
        n_changed = max(1, len(mut) - k) if c["consequence"] == "frameshift" else 1
        last = min(len(mut) - 1, k + n_changed - 1)
        prot = self.proteome()
        novel = 0
        total = 0
        for start in range(max(0, k - 8), min(last + 1, len(mut) - 9 + 1)):
            pep = mut[start:start + 9]
            if len(pep) != 9 or "*" in pep or "X" in pep:
                continue
            total += 1
            if pep not in prot:
                novel += 1
        if not total:
            return None, None
        return novel, total

    # ------------------------------------------------------------------ the ladder
    def reachable_steps(self, steps, probes=240):
        """Which rungs this dataset's clone structure can actually produce.

        A rung is reachable when some coding locus has a (clone, haplotype, timing) combination
        within `tolerance` of it. This is asked once, up front, rather than discovered rung by rung:
        an unreachable target would otherwise consume a cell's whole try budget and then be filled
        by the fallback with events belonging to a different rung.
        """
        seen = []
        genes = self.genes()[:probes]
        for t in genes:
            try:
                cm = self.des.model(t)
            except (KeyError, ValueError):
                continue
            if not cm.map:
                continue
            pos = cm.map[len(cm.map) // 2]
            seen += [v for v, _c, _h, _p in self.achievable(t.chrom, pos)]
        if not seen:
            return list(steps), []
        ok, bad = [], []
        for s in steps:
            if any(abs(v - s) <= self.tolerance(s) for v in seen):
                ok.append(s)
            else:
                bad.append((s, round(min(seen, key=lambda v: abs(v - s)), 4)))
        return ok, bad

    def design(self):
        bins = bins_from_cfg(self.cfg)
        per_cell = int(self.cfg.get("per_cell", 10))
        steps = [float(v) for v in (self.cfg.get("vaf_steps") or [])] or [0.1]
        if not bins:
            return []
        steps, unreachable = self.reachable_steps(steps)
        self.report["unreachable_steps"] = [{"target": s, "nearest_achievable": n}
                                            for s, n in unreachable]
        for s, n in unreachable:
            self.log(f"  indel ladder: VAF rung {s} is UNREACHABLE in this dataset "
                     f"(nearest achievable {n}); it is dropped rather than filled with {n} events")
        if not steps:
            self.log("  indel ladder: no VAF rung is reachable; ladder skipped")
            return []
        self._rungs = {s: 0 for s in steps}
        made = []
        for label, lo, hi in bins:
            for kind in ("del", "ins"):
                for frame in ("frameshift", "inframe"):
                    lengths = lengths_in(lo, hi, frame)
                    cell = f"{label}/{kind}/{frame}"
                    if not lengths:
                        # No in-frame indel of 1 or 2 bp exists. Say so, rather than report 0/10.
                        self.report["structurally_empty"].append(cell)
                        continue
                    got = self.fill_cell(lengths, kind, per_cell, steps, label)
                    made += got
                    self.report["cells"][cell] = len(got)
                    self.log(f"  indel ladder {cell}: {len(got)}/{per_cell}")
        return made

    def fill_cell(self, lengths, kind, want, steps, size_bin):
        made = []
        genes = self.genes()
        gi = 0
        tries = 0
        max_tries = want * 400
        while len(made) < want and gi < len(genes) and tries < max_tries:
            t = genes[gi]
            gi += 1
            try:
                cm = self.des.model(t)
            except (KeyError, ValueError):
                continue
            if len(cm.protein) < 60 or "*" in cm.protein:
                continue
            for _ in range(6):
                if len(made) >= want:
                    break
                tries += 1
                L = self.rng.choice(lengths)
                i = self.rng.randrange(0, len(cm.map))
                c = self.des.indel_candidate(t, cm, cm.map[i], L, kind)
                if not c:
                    continue
                self.des.score([c])
                novel, total = self.novel_peptide_check(c)
                extra = {"indel_length": L if kind == "ins" else -L, "size_bin": size_bin,
                         "transcript_position_class": self.transcript_position_class(c),
                         "novel_9mers": novel, "novel_9mers_total": total}
                # Least-filled rung first, among those THIS locus can reach. The reachable VAF set
                # is a property of the locus's copy number, not of the indel: the low rungs need an
                # amplified locus, because a bigger copy-number denominator is the only way a
                # subclone gets below about 4 % at this purity. A fixed rotation therefore fills the
                # middle rungs and starves the ends; ordering by how empty each rung is spends every
                # amplified candidate where it is scarce.
                for target in sorted(steps, key=lambda s: (self._rungs.setdefault(s, 0), s)):
                    ev = self.place_at_vaf(
                        c, target, f"ladder_{kind}_{size_bin}",
                        f"size_{size_bin}_{kind}_{c['consequence']}", extra=extra)
                    if ev:
                        self._rungs[target] += 1
                        made.append(ev)
                        break
        return made

    # ------------------------------------------------------------------ compound events
    def design_compound(self, counts):
        """Events that are one biological change but several records, or several changes in one place.

        Each is a representation problem rather than a detection problem: the reads contain exactly
        what the design says, and what varies is whether a caller writes it down as one thing or two,
        and whether the annotator then translates it correctly.
        """
        made = []
        made += self.delins(counts.get("delins", 0))
        made += self.indel_plus_snv(counts.get("indel_with_adjacent_snv", 0))
        for phase in ("cis", "trans"):
            made += self.frame_restoring_pair(counts.get(f"frame_restoring_{phase}", 0), phase)
        return made

    def delins(self, n):
        """A deletion and an insertion at one position, written as one record with both alleles > 1 bp."""
        made = []
        genes = self.genes()
        gi = 0
        while len(made) < n and gi < len(genes):
            t = genes[gi]
            gi += 1
            try:
                cm = self.des.model(t)
            except (KeyError, ValueError):
                continue
            if len(cm.protein) < 60 or "*" in cm.protein:
                continue
            for _ in range(8):
                if len(made) >= n:
                    break
                dl = self.rng.choice([2, 3, 4, 5, 6, 8, 11])
                il = self.rng.choice([2, 3, 4, 5, 7, 9, 13])
                if dl == il:
                    il += 1                      # equal lengths would be an MNV, not a delins
                i = self.rng.randrange(0, len(cm.map))
                gpos = cm.map[i]
                g = self.env.genome
                ref = g.seq(t.chrom, gpos - 1, gpos + dl).upper()
                if len(ref) != dl + 1 or any(b not in "ACGT" for b in ref):
                    continue
                alt = ref[0] + "".join(self.rng.choice("ACGT") for _ in range(il))
                if self.des._excluded(t.chrom, gpos) or \
                        self.env.germline.overlaps_variant(t.chrom, gpos, len(ref)):
                    continue
                if any(p in self.des.claimed[t.chrom] for p in range(gpos, gpos + len(ref))):
                    continue
                mprot, k, cons = cm.mutate_protein(gpos, ref, alt)
                if mprot is None or cons in ("ref_mismatch", "non_coding", "frame_unresolved"):
                    continue
                c = self.des._annotate(t, cm, gpos, ref, alt, mprot, k, cons)
                self.des.score([c])
                ev = self.place_at_vaf(
                    c, self.rng.choice([0.1, 0.2, 0.4]), "compound_delins", "delins",
                    extra={"indel_length": il - dl,
                           "transcript_position_class": self.transcript_position_class(c),
                           "delins_deleted": dl, "delins_inserted": il})
                if ev:
                    made.append(ev)
        self.log(f"  compound delins: {len(made)}/{n}")
        return made

    def indel_plus_snv(self, n):
        """An indel with an SNV close enough to share a read, on the SAME haplotype.

        A caller that left-aligns the indel and a caller that realigns around it can disagree about
        the SNV's position, and a haplotype-naive annotator applies the two independently.
        """
        made = []
        genes = self.genes()
        gi = 0
        while len(made) < n and gi < len(genes):
            t = genes[gi]
            gi += 1
            try:
                cm = self.des.model(t)
            except (KeyError, ValueError):
                continue
            if len(cm.protein) < 60 or "*" in cm.protein:
                continue
            for _ in range(8):
                if len(made) >= n:
                    break
                i = self.rng.randrange(0, len(cm.map) - 40)
                L = self.rng.choice([1, 2, 3, 4, 6])
                kind = self.rng.choice(["del", "ins"])
                c = self.des.indel_candidate(t, cm, cm.map[i], L, kind)
                if not c:
                    continue
                partner = self.des.partner(c)
                if not partner or abs(partner["pos"] - c["pos"]) > 60:
                    continue
                self.des.score([c])
                ev = self.place_at_vaf(
                    c, self.rng.choice([0.1, 0.2, 0.4]), "compound_indel_snv",
                    "indel_with_adjacent_snv_cis",
                    extra={"indel_length": L,
                           "transcript_position_class": self.transcript_position_class(c)})
                if not ev:
                    continue
                partner["designed_test"] = "indel_with_adjacent_snv_cis"
                p_ev = self.des.place(partner, ev["clone"], "compound_indel_snv",
                                      hap=ev["haplotype"], pre_cna=ev["timing"] == "pre_cna",
                                      pair_with=ev["event_id"])
                if p_ev:
                    ev["paired_event"] = p_ev["event_id"]
                    made += [ev, p_ev]
        self.log(f"  compound indel+SNV (cis): {len(made) // 2}/{n}")
        return made

    def frame_restoring_pair(self, n, phase):
        """Two frameshifts whose net length is a multiple of three.

        In CIS they restore the reading frame and the protein between them is a local scramble with
        an intact tail; in TRANS they are two independent frameshifts on opposite haplotypes and the
        frame is never restored. The records are identical in both arms -- only the haplotype differs
        -- so a caller that ignores phase reports the same thing for two different proteins.
        """
        made = []
        genes = self.genes()
        gi = 0
        while len(made) < n and gi < len(genes):
            t = genes[gi]
            gi += 1
            try:
                cm = self.des.model(t)
            except (KeyError, ValueError):
                continue
            if len(cm.protein) < 120 or "*" in cm.protein:
                continue
            for _ in range(8):
                if len(made) >= n:
                    break
                i = self.rng.randrange(0, max(1, len(cm.map) - 200))
                # +1 and +2 net to +3: in cis the frame closes again
                a = self.des.indel_candidate(t, cm, cm.map[i], 1, "ins")
                if not a:
                    continue
                j = i + self.rng.randrange(12, 90)
                if j >= len(cm.map):
                    continue
                b = self.des.indel_candidate(t, cm, cm.map[j], 2, "ins")
                if not b:
                    continue
                self.des.score([a, b])
                target = self.rng.choice([0.2, 0.4])
                ev_a = self.place_at_vaf(
                    a, target, f"compound_frame_restoring_{phase}", f"frame_restoring_{phase}",
                    extra={"indel_length": 1,
                           "transcript_position_class": self.transcript_position_class(a)})
                if not ev_a:
                    continue
                hap_b = ev_a["haplotype"] if phase == "cis" else 1 - ev_a["haplotype"]
                if hap_b not in self.env.clones.retained_haplotypes(
                        ev_a["clone"], b["chrom"], b["pos"]):
                    continue
                b = dict(b)
                b["designed_test"] = f"frame_restoring_{phase}"
                b["indel_length"] = 2
                b["transcript_position_class"] = self.transcript_position_class(b)
                ev_b = self.des.place(b, ev_a["clone"], f"compound_frame_restoring_{phase}",
                                      hap=hap_b, pre_cna=ev_a["timing"] == "pre_cna",
                                      pair_with=ev_a["event_id"])
                if ev_b:
                    ev_a["paired_event"] = ev_b["event_id"]
                    made += [ev_a, ev_b]
        self.log(f"  compound frame-restoring ({phase}): {len(made) // 2}/{n}")
        return made

    # ------------------------------------------------------------------ negatives
    def design_negatives(self, counts):
        """Indels that look like neoantigen sources and are not."""
        made = []
        want = counts.get("no_novel_peptide", 0)
        if not want:
            return made
        genes = self.genes()
        gi = 0
        while len(made) < want and gi < len(genes):
            t = genes[gi]
            gi += 1
            try:
                cm = self.des.model(t)
            except (KeyError, ValueError):
                continue
            if len(cm.protein) < 60 or "*" in cm.protein:
                continue
            for _ in range(6):
                if len(made) >= want:
                    break
                i = self.rng.randrange(0, len(cm.map))
                c = self.des.indel_candidate(t, cm, cm.map[i], self.rng.choice([3, 6, 9]), "del")
                if not c:
                    continue
                novel, total = self.novel_peptide_check(c)
                # the designed negative: every 9-mer across the junction already exists elsewhere in
                # the proteome, so there is no novel epitope however it is scored
                if not total or novel:
                    continue
                self.des.score([c])
                ev = self.place_at_vaf(
                    c, self.rng.choice([0.2, 0.4]), "negative_no_novel_peptide",
                    "inframe_del_no_novel_peptide",
                    extra={"indel_length": -3, "novel_9mers": novel, "novel_9mers_total": total,
                           "transcript_position_class": self.transcript_position_class(c)})
                if ev:
                    made.append(ev)
        self.log(f"  negative (no novel peptide): {len(made)}/{want}")
        return made

    def design_edge_stress(self, counts):
        """Insertions placed DELIBERATELY in the last or first bases of a CDS segment.

        This class used to exist by accident and in bulk. `_make_candidate` offered the deletion
        first and the insertion only as a fallback, and what makes a deletion fail is running off the
        end of a CDS segment -- so 59 % (ds-01) and 74 % (ds-02) of all designed insertions landed
        within 5 bp of a CDS edge, against 3-6 % for deletions and substitutions. The insertion lane's
        headline number was therefore mostly a measure of exon-edge alignment: STAR places an
        insertion that close to a junction by shifting the junction into the intron and carrying the
        inserted bases as mismatches, with no I in the CIGAR, so a caller that looks for an insertion
        event sees nothing. Measured on IGI-SYN-SEQ-01-IND-0136 (CYFIP2, 1 bp from the edge), all 16
        primary reads carrying the inserted bases aligned that way.

        The placement bias is fixed in `_make_candidate`. The stress class is worth keeping, so it is
        declared here instead: a known, counted, labelled set that a scorer can hold out, rather than
        an unmarked majority of the insertion lane.
        """
        made = []
        want = int(counts.get("insertion_at_cds_edge", 0) or 0)
        if not want:
            return made
        genes = self.genes()
        gi = 0
        while len(made) < want and gi < len(genes):
            t = genes[gi]
            gi += 1
            try:
                cm = self.des.model(t)
            except (KeyError, ValueError):
                continue
            if len(cm.protein) < 60 or "*" in cm.protein:
                continue
            # the CDS positions that ARE within 2 bp of a segment boundary, rather than sampling at
            # random and hoping to land on one
            edge_pos = [p for s, e in cm.t.cds for p in (s, s + 1, e - 1, e) if s <= p <= e]
            self.rng.shuffle(edge_pos)
            for gpos in edge_pos[:12]:
                if len(made) >= want:
                    break
                c = self.des.indel_candidate(t, cm, gpos, self.rng.choice([1, 2, 4]), "ins")
                if not c:
                    continue
                f = c["context_features"]
                if f.get("cds_edge_bp") is None or f["cds_edge_bp"] > 2:
                    continue          # left-alignment moved it; this is no longer the designed class
                self.des.score([c])
                ev = self.place_at_vaf(
                    c, self.rng.choice([0.2, 0.4]), "insertion_at_cds_edge",
                    "insertion_at_cds_edge",
                    extra={"indel_length": len(c["alt"]) - len(c["ref"]),
                           "transcript_position_class": self.transcript_position_class(c)})
                if ev:
                    made.append(ev)
        self.log(f"  edge stress (insertion within 2 bp of a CDS edge): {len(made)}/{want}")
        return made

    def summary(self):
        vaf = {}
        for k, vals in self.report["vaf"].items():
            if vals:
                vaf[k] = {"n": len(vals), "mean_achieved": round(sum(vals) / len(vals), 4),
                          "min": min(vals), "max": max(vals)}
        return {"cells": self.report["cells"],
                "structurally_empty": self.report["structurally_empty"],
                "unreachable_steps": self.report.get("unreachable_steps", []),
                "vaf_ladder": vaf}
