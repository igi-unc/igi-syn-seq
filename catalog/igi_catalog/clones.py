"""Clone tree, per-haplotype copy-number state, and expected-VAF arithmetic for one dataset."""
from .intervals import IntervalIndex

# GRCh38 pseudoautosomal regions, 1-based inclusive.
#
# chrY's two PARs are hard-masked to N in the analysis-set reference this project builds against
# (measured on Homo_sapiens.assembly38.fa: N fraction 1.0000 across both, against 0.0000 for chrY
# outside them), so every PAR read a real male produces comes back on chrX. The model follows the
# reference rather than the biology: chrX's PARs carry the two copies a male has and chrY's carry none.
# Giving chrY's PARs a copy as well would put three copies of PAR sequence into a library whose
# reference can only represent two.
PAR_GRCH38 = {
    "chrX": [(10001, 2781479), (155701383, 156030895)],
    "chrY": [(10001, 2781479), (56887903, 57217415)],
}


def detection_class(vaf, cfg):
    """How much evidence the deepest DNA library can give an event, as a scorer-facing label.

    A benchmark that lists an event a caller cannot possibly see, without saying so, scores a correct
    caller as having missed it. IGI-SYN-SEQ-02's A1 subclone is the case: CCF 0.10 behind purity 0.45 on
    a four-copy background is an expected VAF of about 0.015, which is 1.5 ALT reads in the 100x tumour
    WGS -- and its measured recall was 0.05-0.12 on every assay, which is the arithmetic working rather
    than any caller failing. 190 of that dataset's 874 designed events are in it.

    Keeping those events is deliberate; a benchmark wants a below-detection negative control. This is
    the label that lets a scorer treat them as one. Thresholds come from the design's `detection` block
    so the bar is declared in one place rather than assumed by each consumer.
    """
    d = (cfg or {}).get("detection") or {}
    try:
        depth = float(d.get("reference_depth") or 0)
        v = float(vaf)
    except (TypeError, ValueError):
        return "", None
    if depth <= 0:
        return "", None
    alt = v * depth
    if alt <= float(d.get("below_detection_alt_reads", 3.0)):
        return "below_detection", round(alt, 2)
    if alt <= float(d.get("marginal_alt_reads", 8.0)):
        return "marginal", round(alt, 2)
    return "detectable", round(alt, 2)


class CloneModel:
    def __init__(self, ds_cfg, arms_bed):
        self.purity = float(ds_cfg["purity"])
        self.wgd = bool(ds_cfg.get("wgd", False))
        self.clones = ds_cfg["clones"]
        # The AUTOSOMAL baseline. `base_at` is what a locus actually starts from, because the sex
        # chromosomes of a male are not diploid and nothing here used to know that; see `base_at`.
        self.base = (2, 2) if self.wgd else (1, 1)
        self.sex = str(ds_cfg.get("sex", "male")).lower()
        self.arms = {}
        for line in open(arms_bed):
            c, s, e, arm = line.split()[:4]
            self.arms[f"{c}:{arm}"] = (c, int(s), int(e))
        children = {c: [k for k, v in self.clones.items() if v["parent"] == c] for c in self.clones}
        # exclusive fraction: tumor cells whose most-derived clone is c
        self.excl = {c: self.clones[c]["ccf"] - sum(self.clones[k]["ccf"] for k in children[c]) for c in self.clones}
        if any(v < -1e-9 for v in self.excl.values()):
            raise ValueError("child CCFs exceed their parent's CCF")
        self.seg = {}
        for c, evs in (ds_cfg.get("cna") or {}).items():
            ix = IntervalIndex()
            for ev in evs:
                chrom, s, e = self.region(ev["region"])
                ix.add(chrom, s, e, (tuple(ev["cn"]), ev.get("label", "")))
            ix.build()
            self.seg[c] = ix
        self.lineage = {c: self._lineage(c) for c in self.clones}
        self.sv_seg = {}        # clone -> IntervalIndex of designed SV copy-number deltas

    def add_sv_segments(self, sv_rows):
        """Let designed deletions and duplications change copy number.

        The arm-level and focal events in the design file are only part of the picture: a designed
        structural variant also gains or loses a copy over its span. Without this a deletion produces a
        junction with no depth drop across it, which is contradictory evidence for a caller.
        """
        by_clone = {}
        for r in sv_rows:
            t = r.get("svtype")
            if t not in ("DEL", "DUP"):
                continue
            clone = r.get("clone", "T")
            try:
                start, end = int(r["start"]), int(r["end"])
                hap = int(r.get("haplotype", 0) or 0)
            except (KeyError, TypeError, ValueError):
                continue
            if end < start:
                start, end = end, start
            delta = -1 if t == "DEL" else 1
            by_clone.setdefault(clone, []).append((r.get("chrom"), start, end, hap, delta,
                                                   r.get("event_id", "")))
        for clone, rows in by_clone.items():
            ix = IntervalIndex()
            for chrom, start, end, hap, delta, eid in rows:
                ix.add(chrom, start, end, (hap, delta, eid))
            ix.build()
            self.sv_seg[clone] = ix
        return sum(len(v) for v in by_clone.values())

    def in_par(self, chrom, pos1):
        """Whether a 1-based position is pseudoautosomal."""
        return any(s <= pos1 <= e for s, e in PAR_GRCH38.get(chrom, ()))

    def base_at(self, chrom, pos1, germline=False):
        """Per-haplotype copy number at a locus BEFORE any designed copy-number event.

        `self.base` is the autosomal baseline and was used everywhere, which made both male datasets
        diploid on chrX and chrY: the germline genotypes were correctly haploid there, but the dosage
        was not, so every DNA arm sequenced the sex chromosomes at full autosomal depth and Sequenza
        read both datasets as female. Depth follows the number of copies, so the copy number is where
        this has to be fixed, once, rather than in each of the four read paths.

        `germline=True` gives the NORMAL cell's state, which is diploid whatever the tumour's ploidy --
        whole-genome doubling is a somatic event and the normal library never has it.

        A male gets one copy of non-PAR chrX and one of chrY, on haplotype 0; the PARs keep the diploid
        baseline on chrX and have none on chrY (see `PAR_GRCH38`). A female gets a diploid chrX and no
        chrY at all. Whole-genome doubling scales what is there, so a doubled male X is (2, 0).
        """
        base = (1, 1) if germline else self.base
        if chrom not in PAR_GRCH38:
            return base
        if self.sex != "male":
            return base if chrom == "chrX" else (0, 0)
        if self.in_par(chrom, pos1):
            return base if chrom == "chrX" else (0, 0)
        return (base[0], 0)

    def germline_cn(self, chrom, pos1):
        """The normal cell's per-haplotype copy number at a locus."""
        return self.base_at(chrom, pos1, germline=True)

    def region(self, r):
        if r in self.arms:
            return self.arms[r]
        chrom, span = r.split(":")
        s, e = span.split("-")
        return chrom, int(s), int(e)

    def _lineage(self, c):
        out = []
        while c is not None:
            out.append(c)
            c = self.clones[c]["parent"]
        return out[::-1]

    def is_descendant(self, c, anc):
        return anc in self.lineage[c]

    def cn(self, clone, chrom, pos1):
        """(cnA, cnB, label) at a 1-based position in a clone; the most-derived event in the lineage wins."""
        state, label = self.base_at(chrom, pos1), "baseline"
        for c in self.lineage[clone]:
            ix = self.seg.get(c)
            if ix is None:
                continue
            for _s, _e, (cnab, lab) in ix.overlaps(chrom, pos1 - 1, pos1):
                state, label = cnab, lab
        a, b = state
        for c in self.lineage[clone]:
            ix = self.sv_seg.get(c)
            if ix is None:
                continue
            for _s, _e, (hap, delta, eid) in ix.overlaps(chrom, pos1 - 1, pos1):
                if hap == 0:
                    a = max(0, a + delta)
                else:
                    b = max(0, b + delta)
                label = f"{label}+{eid}"
        return a, b, label

    def cn_boundaries(self, chrom):
        """Every 1-based coordinate on `chrom` where copy number can change, across all clones.

        `cn` evaluates copy number at a point. Any caller that tiles a chromosome into fixed windows and
        asks about one position per window therefore sees a focal event only if that position happens to
        land inside it -- and a 0.3 Mb deletion inside a 5 Mb window almost never does. This returns the
        breakpoints so a caller can tile without ever straddling one.
        """
        cuts = set()
        # The baseline itself changes at a pseudoautosomal boundary on a male's sex chromosomes, so a
        # caller that tiles between copy-number cuts has to be told about them or it will weight a whole
        # chromosome by whichever side of the boundary its probe happened to land on.
        pars = PAR_GRCH38.get(chrom, ())
        if pars and self.base_at(chrom, pars[0][0]) != self.base_at(chrom, pars[0][1] + 1):
            for s, e in pars:
                cuts.add(int(s))
                cuts.add(int(e) + 1)
        for ix in list(self.seg.values()) + list(self.sv_seg.values()):
            if ix is None:
                continue
            for s, e, _ in ix.overlaps(chrom, 0, 1 << 62):
                cuts.add(int(s) + 1)        # the index is 0-based half-open; cn() takes 1-based
                cuts.add(int(e) + 1)
        return sorted(c for c in cuts if c > 1)


    def vaf(self, chrom, pos1, hap, clone, pre_cna=True):
        """Expected bulk-tumor VAF for an event on haplotype `hap` acquired in `clone`.
        Truncal events with pre_cna=True predate the copy-number changes (multiplicity = current copies of
        that haplotype, which also models pre-WGD timing); pre_cna=False or subclonal events have multiplicity 1
        where the haplotype is retained, 0 where it is lost.
        Returns (vaf, {clone: multiplicity}, mean tumor copy number at the locus)."""
        num = 0.0
        den_t = 0.0
        mults = {}
        for c in self.clones:
            f = self.excl[c]
            if f <= 0:
                continue
            a, b, _ = self.cn(c, chrom, pos1)
            cnh = (a, b)[hap]
            den_t += f * (a + b)
            if self.is_descendant(c, clone):
                m = cnh if (clone == "T" and pre_cna) else (1 if cnh >= 1 else 0)
                mults[c] = m
                num += f * m
        p = self.purity
        # The normal cells' contribution is their OWN copy number at this locus, which is 1 on a male's
        # non-PAR X and Y rather than 2. Using 2 there understated every sex-chromosome VAF.
        den = p * den_t + (1 - p) * sum(self.germline_cn(chrom, pos1))
        return (p * num / den if den > 0 else 0.0), mults, den_t

    def ccf(self, clone):
        return self.clones[clone]["ccf"]

    def clonality_tier(self, clone, chrom, pos1, hap):
        """The clonality tier of a truncal event, or the clone letter of a subclonal one.

        `T_hem` is constitutional hemizygosity -- a male's non-PAR chrX and chrY -- and it is NOT
        `T_LOH`. One haplotype having no copies there is how the individual was born, not something the
        tumour did, and the two have different expected VAFs: a truncal variant on a male's single X
        sits at the purity itself (0.70 in dataset 01) against 0.54 for a real truncal LOH site. Scoring
        them as one tier would mix a 0.70 population into a 0.54 one. It is deliberately not an axis of
        the evidence grid; see design section 6.1.
        """
        if clone != "T":
            return clone
        a, b, _ = self.cn("T", chrom, pos1)
        cnh = (a, b)[hap]
        base_a, base_b = self.base_at(chrom, pos1)
        hemizygous = (base_a == 0) != (base_b == 0)
        if cnh >= 4:
            return "T_amp"
        if hemizygous:
            return "T_hem"
        if (a == 0) != (b == 0):
            return "T_LOH"
        return "T_het"

    def retained_haplotypes(self, clone, chrom, pos1):
        """Haplotype indices with at least one copy in `clone` at the locus."""
        a, b, _ = self.cn(clone, chrom, pos1)
        return [h for h, c in enumerate((a, b)) if c >= 1]

    def regions_with(self, predicate, clone="T"):
        """List (chrom, start0, end0, label) of truncal-lineage CN segments satisfying predicate(cnA, cnB)."""
        out = []
        for c in self.lineage[clone]:
            ix = self.seg.get(c)
            if ix is None:
                continue
            for chrom in ix._starts:
                for s, e, (cnab, lab) in zip(ix._starts[chrom], ix._ends[chrom], ix._names[chrom]):
                    if predicate(*cnab):
                        out.append((chrom, s, e, lab))
        return out
