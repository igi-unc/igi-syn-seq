#!/usr/bin/env python3
"""Acceptance test: measure a generated library against the truth bundle.

The earlier check compared allele fractions at on-target SNVs and nothing else. It passed while the RNA
library had no expression structure, while exome depth was flat across copy-number states, while
structural variants never reached the DNA and while most frameshifts carried no peptide. Each check here
exists because something that should have been caught was not.

    python3 acceptance.py --bam tumor.bam --dataset IGI-SYN-SEQ-02 --catalog-dir output \
        --reference GRCh38.fa --chrom chr6 --report report.json
    python3 acceptance.py --rna-manifest rna_transcripts.tsv --report rna.json

Exits non-zero if any check fails, so it can gate a release.
"""
import argparse
import bisect
import csv
import gzip
import json
import math
import os
import re
import statistics
import yaml
import subprocess
import sys
from collections import Counter, defaultdict

# `T_hem` is constitutional hemizygosity on a male's non-PAR chrX and chrY, not somatic LOH; see
# `CloneModel.clonality_tier`. It is listed here so the acceptance reports and `accept_pooled.py` carry
# it as its own population -- pooling it into T_het would mix a 0.70 expected fraction into a 0.35 one.
TIER_ORDER = ["T_amp", "T_hem", "T_LOH", "T_het", "A", "B", "A1"]


def rows(path):
    if not path or not os.path.exists(path):
        return []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def pileup(bam, reference, sites_path, min_bq=15, min_mq=20, max_depth=8000, region=None):
    """{position: (depth, bases)} at the requested sites.

    `region` matters at release scale. With `-l` alone, mpileup streams the whole BAM and filters, which on
    a 6.25 GB whole-genome alignment takes over a quarter of an hour per call; on the slice BAMs it was
    free, so the cost only appeared once the release existed. Every site in the list is on one chromosome
    by construction, so passing `-r` lets mpileup seek with the index instead.
    """
    # -B disables BAQ. BAQ is the right default for *calling* variants, where it suppresses false
    # positives around indels, and the wrong one for *measuring* the allele fraction of a site already
    # known to be there: it lowers the base qualities of mismatching bases, so -Q then discards them, and
    # the alt allele is the mismatching base. Measured on 2,755 empirical germline hets in the ds-02
    # normal exome, which sit at 0.5 whatever the purity, copy number or WGD: 0.4991 with -B against
    # 0.4910 without, a 1.6 % penalty on the mean. The mean understates it, because the effect is not a
    # smooth shift -- most sites are untouched and a few are destroyed outright, 0.500 -> 0.000 with the
    # depth halving from 84 to 42 as every alt-carrying read is dropped. That is what produced the
    # 11 bp pair at chr5:168,460,728/739, which the truth map puts at 0.178 and BAQ read as 0.061.
    cmd = ["samtools", "mpileup", "-B", "-f", reference, "-l", sites_path,
           "-d", str(max_depth), "-Q", str(min_bq), "-q", str(min_mq)]
    if region:
        cmd += ["-r", region]
    cmd += [bam]
    out = subprocess.run(cmd, capture_output=True, text=True).stdout
    res = {}
    for line in out.splitlines():
        f = line.split("\t")
        if len(f) < 5:
            continue
        b = re.sub(r"\^.", "", f[4]).replace("$", "")
        # Strip exactly the declared number of inserted/deleted bases, not every base that follows one.
        # `[ACGTNacgtn]*` is greedy and does not stop at the length the record states, and the characters
        # it keeps eating are letters -- which in an mpileup column are precisely the ALT-supporting
        # reads ('.' and ',' are reference). `.,+1ACC.,` came out as `.,.,` instead of `.,CC.,`, so a
        # site next to an indel lost alt reads and only alt reads, biasing its fraction DOWN.
        b = re.sub(r"[+-](\d+)([ACGTNacgtn]*)",
                   lambda m: m.group(2)[int(m.group(1)):], b)
        res[int(f[1])] = (int(f[3]), b.upper())
    return res


def callable_runs(genome, chrom, start, end, min_run=1000):
    """Stretches of non-N reference within a region, 0-based half-open.

    This is the WGS analogue of a capture interval. chr21 is 18.6 % N, and a window straddling the
    acrocentric arm or the centromere reads at a fraction of its true depth simply because much of it
    cannot be sequenced: chr21:0-6,000,000 is only 11.5 % callable, so measured over the whole window it
    reads at 11.5 % of true depth, an apparent 8.7x deletion. Comparing such a window against a clean one
    (chr21:30-36 Mb is 100 % callable) would read as homozygous loss that is not there -- the same mistake
    as measuring exome depth over a whole window instead of over capture intervals, which once made an
    arbitrary 2 Mb window look 4.6x shallower than the MHC.

    Runs shorter than `min_run` are dropped: they are the ragged edges of assembly gaps, where mappability
    is poor for reasons that have nothing to do with copy number.
    """
    seq = genome.seq(chrom, start, end)
    runs, i, n = [], 0, len(seq)
    while i < n:
        if seq[i] == "N":
            i += 1
            continue
        j = i
        while j < n and seq[j] != "N":
            j += 1
        if j - i >= min_run:
            runs.append((start + i, start + j))
        i = j
    return runs


def captured_depth(bam, chrom, start, end, capture_bed, work, min_bases=5000, genome=None):
    """Mean depth over the region's measurable bases: captured bases, or non-N bases for WGS.

    Mean depth across a whole window is meaningless for an exome: it measures how much of the window is
    captured, not how deeply it is sequenced. An arbitrary 2 Mb window read 3.4x while the gene-dense MHC
    read 15.6x purely because far more of the MHC is on target. Restricting to capture intervals with
    `samtools bedcov` compares like with like.

    With `capture_bed=None` the assay has no capture, so the sub-intervals come from the reference's non-N
    runs instead (see `callable_runs`). `genome` is then required. Everything downstream is identical, so
    the copy-number check reads the same whichever assay it is given.

    The floor is on measurable bases, not on interval count. A focal amplicon is small by definition: the
    MYC amplicon holds 11 capture intervals but 15 kb of captured sequence, which at amplicon depth is
    several million read bases and plenty to estimate a mean from. An interval-count floor of 20 skipped
    it, so the amplified arm of the copy-number model went unmeasured while the check reported a pass.
    """
    sub = os.path.join(work, f"cap_{chrom}_{start}_{end}.bed")
    n = bases = 0
    if capture_bed is None:
        if genome is None:
            raise ValueError("captured_depth needs either a capture bed or a genome to find non-N runs")
        with open(sub, "w") as out:
            for lo, hi in callable_runs(genome, chrom, start, end):
                out.write(f"{chrom}\t{lo}\t{hi}\n")
                n += 1
                bases += hi - lo
    else:
        with open(capture_bed) as fh, open(sub, "w") as out:
            for line in fh:
                f = line.split("\t")
                if len(f) < 3 or f[0] != chrom:
                    continue
                s0, e0 = int(f[1]), int(f[2])
                if e0 <= start or s0 >= end:
                    continue
                lo, hi = max(s0, start), min(e0, end)
                out.write(f"{chrom}\t{lo}\t{hi}\n")
                n += 1
                bases += hi - lo
    if bases < min_bases:
        return None, n
    res = subprocess.run(["samtools", "bedcov", "-Q", "20", sub, bam], capture_output=True, text=True).stdout
    total_bases = total_cov = 0
    for line in res.splitlines():
        f = line.split("\t")
        if len(f) < 4:
            continue
        total_bases += int(f[2]) - int(f[1])
        total_cov += int(f[3])
    return (total_cov / total_bases if total_bases else 0.0), n


# --- the allele-fraction error model, in one place -----------------------------------------------
# Used by `check_variants` per chromosome and by accept_pooled.py across them. Two copies of this would
# drift, and a per-chromosome bound disagreeing with the pooled one is how a release gets two answers.
MIN_ALT_READS = 20
# 3.5 rather than 3.0 because this is not one test. A release runs ten chromosomes x two datasets and
# each yields several tier-measurements -- 21 counted on ds-02 -- so a nominal 3 sigma per test is a
# family-wise error around 6 % per run, and a check that cries wolf once a run is a check that gets
# argued with rather than acted on.
SIGMA_MULT = 3.5
# Variance inflation over the binomial, MEASURED rather than assumed. Across 30 tier-measurements on
# ds-02 chr1/2/5/6/8/10/13/17 the z-scores this check computes have stdev 1.398, not 1.0; a site-level
# clustered jackknife gives 1.356, so the excess is not the estimator either. The alt reads at a site
# come only from the copies carrying the variant, and those are simulated as their own low-coverage
# source -- the clone-A copy inside 5q_loss is 4.6x -- so the count is Poisson in fragments rather than
# binomial in the site's total depth. phi = 2.0 is sqrt-ed into sigma, giving 1.414 against the
# measured 1.36-1.40.
#
# This is what ds-02 chr5 tier A was, and it is worth recording because it was twice diagnosed wrongly.
# It sat at 3.47 sigma uncorrected and failed every run from 2026-10-15; corrected it is 2.45, the
# largest of 30 draws, which is where the largest of 30 draws belongs. Three independent things say the
# generator is right: the weighting path replicated against the clone model delivers all 59 chr5 sites
# within 0.2 % of design; the delivered depth ratio across the 5q boundary is 0.87 against an expected
# 0.845; and the four tiers INSIDE 5q_loss deviate in both directions (A 1.40, T_het 0.94, A1 0.57,
# B 0.66), where a clone mixture over-weighting A would have to raise A1 too, A1's cells being a subset
# of A's. Do not "fix" the generator for this.
DISPERSION = 2.0
FLOOR = 0.10


def af_bound(e, total_depth):
    """(relative sigma, bound) for an expected fraction `e` observed over `total_depth` reads.

    A flat tolerance is the wrong test. The precision of an allele-fraction estimate depends on the
    expected number of alt reads, depth x VAF, not on the number of sites: the A1 tier sits at a VAF of
    0.015 to 0.065, so a dozen sites yield only a few dozen alt reads and one sigma is already 13 to
    20 %, while T_het at 0.35 has a sigma of 2 to 4 % and a 15 % bound would miss a real bias six times
    over. The FLOOR is a tolerance for MODEL error, not sampling error: where sigma is tiny a systematic
    offset must still fail, and where it is tiny enough that sub-floor deviations are significant we are
    no longer measuring the clone model.
    """
    if e <= 0 or not total_depth:
        return float("inf"), float("inf")
    sigma = math.sqrt(DISPERSION * (1 - e) / (e * total_depth))
    return sigma, max(SIGMA_MULT * sigma, FLOOR)


class Report:
    def __init__(self):
        self.checks = []

    def add(self, name, passed, detail, numbers=None):
        self.checks.append({"check": name, "pass": bool(passed), "detail": detail,
                            "numbers": numbers or {}})
        mark = "PASS" if passed else "FAIL"
        print(f"[{mark}] {name}: {detail}", flush=True)

    def failed(self):
        return [c for c in self.checks if not c["pass"]]

    def write(self, path):
        with open(path, "w") as fh:
            json.dump({"checks": self.checks,
                       "n_pass": sum(1 for c in self.checks if c["pass"]),
                       "n_fail": len(self.failed())}, fh, indent=2)


def check_variants(rep, bam, reference, catalog, chrom, work):
    """Observed allele fraction against expected, for SNVs and indels, by clonality tier."""
    ev = [r for r in rows(catalog) if r["chrom"] == chrom and r.get("ctx_on_target") == "True"]
    if not ev:
        rep.add("variants", False, f"no on-target events on {chrom}")
        return
    sites = os.path.join(work, "sites.txt")
    with open(sites, "w") as fh:
        for r in ev:
            fh.write(f"{chrom}\t{r['pos']}\n")
    pile = pileup(bam, reference, sites, region=chrom)
    by_tier, by_class = defaultdict(list), defaultdict(list)
    seen = 0
    for r in ev:
        pos = int(r["pos"])
        if pos not in pile:
            continue
        dp, b = pile[pos]
        if dp < 30:
            continue
        obs = b.count(r["alt"]) / dp if len(r["alt"]) == 1 and len(r["ref"]) == 1 else None
        exp = float(r["expected_vaf_tumor"])
        if obs is not None:
            by_tier[r["clonality_tier"]].append((exp, obs, dp))
            by_class[r["class"]].append((exp, obs, dp))
        if b.count(r["alt"]) > 0 or len(r["ref"]) > 1:
            seen += 1
    nums = {}
    thin, failures, worst, worst_tier = [], [], 0.0, None
    # Each tier is compared against its own sampling error: see `af_bound`, which both this and the
    # pooled check across chromosomes share.
    for tier in TIER_ORDER:
        v = by_tier.get(tier)
        if not v:
            continue
        e = statistics.mean(x[0] for x in v)
        o = statistics.mean(x[1] for x in v)
        total_depth = sum(x[2] for x in v)
        alt_reads = e * total_depth
        # Test the POOLED fraction, which is the estimator `sigma` below actually describes. The mean of
        # per-site fractions was being compared against the pooled estimator's standard error, and the
        # two are not the same statistic: a mean of ratios weights a shallow site equally with a deep one
        # and has the larger variance of the two, so the bound was wrong for the number it was applied to.
        pooled = (sum(x[1] * x[2] for x in v) / total_depth) if total_depth else 0.0
        # relative standard error of the pooled observed fraction, inflated by the measured dispersion
        sigma, bound = af_bound(e, total_depth)
        dev = abs(pooled / e - 1) if e else 0.0
        counted = alt_reads >= MIN_ALT_READS
        nums[tier] = {"n": len(v), "expected": round(e, 4), "observed": round(pooled, 4),
                      "mean_of_site_fractions": round(o, 4),
                      "ratio": round(pooled / e, 3) if e else None,
                      "expected_alt_reads": round(alt_reads),
                      # accept_pooled.py adds these across chromosomes; a tier measured on one
                      # chromosome has 20-90 alt reads and a bound of 35-110 %, which cannot see a
                      # real bias. Pooled over ten it has eight times the reads and a third the bound.
                      "total_depth": total_depth,
                      "observed_alt_reads": round(pooled * total_depth),
                      "relative_sigma": round(sigma, 4),
                      "bound": round(bound, 4), "deviation": round(dev, 4),
                      "counted_towards_verdict": counted}
        if not counted:
            thin.append(f"{tier} alt~{alt_reads:.0f}")
            continue
        if dev > worst:
            worst, worst_tier = dev, tier
        if dev > bound:
            failures.append(f"{tier} {dev:.0%} > {bound:.0%} ({dev / sigma:.1f} sigma)")
    detail = (f"largest deviation {worst:.0%}"
              + (f" ({worst_tier}, {worst / max(nums[worst_tier]['relative_sigma'], 1e-9):.1f} sigma)"
                 if worst_tier else " (no tier with enough alt reads)")
              + f" across {sum(len(v) for v in by_tier.values())} sites")
    if failures:
        detail += "; beyond sampling error: " + ", ".join(failures)
    if thin:
        detail += f"; not counted: {', '.join(thin)}"
    rep.add("allele fractions by tier", not failures, detail, nums)
    rep.add("indels present", len([r for r in ev if r["class"] == "indel"]) == 0 or seen > 0,
            f"{seen} of {len(ev)} designed events have supporting reads")


def mean_gc_factor(genome, gc, chrom, start, end, capture_bed):
    """Captured-base-weighted mean GC factor over a region's capture intervals.

    Once capture efficiency varies with GC, the depth ratio between two regions is no longer copy number
    alone: it also carries the ratio of their GC compositions. Comparing a GC-rich amplicon against a
    GC-poor baseline without this would read as a copy-number error that is not there.

    The curve is CAPTURE efficiency, so without a capture there is no such correction to make: the WGS
    builders use a flat GcBias deliberately, and applying the exome curve here would invent a bias the
    assay does not have and then "correct" for it.
    """
    if capture_bed is None or not gc.enabled:
        return 1.0
    num = den = 0
    with open(capture_bed) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) < 3 or f[0] != chrom:
                continue
            s0, e0 = int(f[1]), int(f[2])
            if e0 <= start or s0 >= end:
                continue
            lo, hi = max(s0, start), min(e0, end)
            if hi - lo < 50:
                continue
            fac = gc.factor(gc.bin_of(genome.gc(chrom, lo, hi)))
            num += fac * (hi - lo)
            den += hi - lo
    return num / den if den else 1.0


def check_depth_by_cn(rep, bam, design, dataset, chrom, arms_bed, capture_bed, work, gc_curve=None):
    """Observed depth ratio between copy-number regions against the purity and copy-number formula."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import yaml
    from igi_catalog.clones import CloneModel
    from igi_catalog.genome import Genome
    from igi_catalog.pipeline import GcBias, depth_denominator, source_plan
    cfg = yaml.safe_load(open(design))["datasets"][dataset]
    cm = CloneModel(cfg, arms_bed)
    paths = yaml.safe_load(open(gc_curve)) if gc_curve and gc_curve.endswith((".yml", ".yaml")) else None
    gc = GcBias(paths.get("gc_bias_curve") if paths else gc_curve)
    genome = Genome(paths["reference_fasta"]) if paths else None
    # Without a capture bed the assay is WGS and depth is measured over non-N reference instead; that
    # needs the genome, so fail loudly rather than silently measuring over whole windows.
    unit = "captured" if capture_bed else "callable"
    if capture_bed is None and genome is None:
        rep.add("depth by copy number", False,
                "WGS depth check needs a reference genome (pass --paths) to find non-N runs")
        return
    den = depth_denominator(cm, cm.purity)
    regions = []
    for ev in (cfg.get("cna") or {}).get("T", []):
        c, s, e = cm.region(ev["region"])
        if c == chrom and e - s > 200_000:
            regions.append((ev.get("label", "cna"), s + 1, e))
    if not regions:
        rep.add("depth by copy number", True, f"no large copy-number segment on {chrom} to test")
        return
    # The baseline must be a copy-number-neutral stretch that is actually captured, and it does not have
    # to be on this chromosome. Requiring the same chromosome left the design's headline events
    # unverifiable: chr13p is acrocentric with zero capture intervals, so dataset 01's 13q LOH had no
    # usable local baseline, and chr17 has both arms altered in both datasets so it has no neutral region
    # at all. The depth model is genome-wide and GC is now corrected explicitly, so a neutral region
    # elsewhere is a valid reference; the chromosome it came from is reported either way.
    def neutral_baseline(order):
        for ch in order:
            if ch not in (genome.lengths if genome else {ch: None}):
                continue
            limit = min(genome.lengths[ch] if genome else 150_000_000, 250_000_000)
            pos = 1_000_000
            cands = []
            while pos < limit:
                a, b, _lab = cm.cn("T", ch, pos)
                on_region = ch == chrom and any(s <= pos <= e for _l, s, e in regions)
                if (a, b) == cm.base and not on_region:
                    cands.append(pos)
                pos += 2_000_000
            # try the middle first, then work outwards: the centre of a chromosome is the least likely
            # to be centromeric or telomeric and so the most likely to be captured
            for p in sorted(cands, key=lambda x: abs(x - (cands[len(cands) // 2] if cands else 0))):
                lo, hi = max(1, p - 5_000_000), p + 5_000_000
                # The whole window must be neutral, not just its midpoint. Checking only the centre put
                # dataset 01's chr13 baseline at 10-20 Mb, whose midpoint sits on the acrocentric 13p but
                # whose upper half is inside the 13q LOH; since 13p carries almost no capture, nearly every
                # captured base in that window came from the lost region, so the check compared LOH against
                # LOH and read the RB1 loss as ratio 1.04 against an expected 0.65.
                step = 500_000
                probes = list(range(lo, hi + 1, step)) + [hi]
                if any(cm.cn("T", ch, q)[:2] != cm.base for q in probes):
                    continue
                d, n_iv = captured_depth(bam, ch, lo, hi, capture_bed, work, genome=genome)
                if d:
                    return ch, lo, hi, d, n_iv
        return None, None, None, None, 0

    others = [c for c in (f"chr{i}" for i in list(range(1, 23))) if c != chrom]
    b_chrom, b_lo, b_hi, base, n_base = neutral_baseline([chrom] + others)
    if not base:
        rep.add("depth by copy number", False,
                f"no copy-number-neutral, {unit} baseline found on any chromosome")
        return
    gc_base = mean_gc_factor(genome, gc, b_chrom, b_lo, b_hi, capture_bed) if genome else 1.0
    nums, worst = {"baseline": {"depth": round(base, 2), "intervals": n_base,
                               "chrom": b_chrom, "start": b_lo, "end": b_hi,
                               "same_chromosome": b_chrom == chrom}}, 0.0
    for label, s, e in regions:
        want = sum(w for _s, _h, _k, w in source_plan(cm, cm.purity, chrom, (s + e) // 2)) / den
        # fold in the region's GC composition relative to the baseline's
        gc_reg = mean_gc_factor(genome, gc, chrom, s, e, capture_bed) if genome else 1.0
        gc_ratio = (gc_reg / gc_base) if gc_base else 1.0
        want *= gc_ratio
        got, n_iv = captured_depth(bam, chrom, s, e, capture_bed, work, genome=genome)
        if got is None:
            nums[label] = {"skipped": f"only {n_iv} {unit} interval(s), under the measurable-base floor"}
            continue
        ratio = got / base
        nums[label] = {"expected_ratio": round(want, 3), "observed_ratio": round(ratio, 3),
                       "captured_depth": round(got, 2), "baseline_depth": round(base, 2),
                       "intervals": n_iv, "gc_factor_ratio": round(gc_ratio, 4)}
        if want:
            worst = max(worst, abs(ratio / want - 1))
    rep.add("depth by copy number", worst <= 0.25,
            f"largest deviation {worst:.0%} over {len(regions)} segment(s), on {unit} bases", nums)


def check_normal_depth(rep, normal_bam, tumor_bam, design, dataset, chrom, arms_bed, capture_bed,
                       work, designed_normal, designed_tumor, gc_curve=None):
    """The normal library's absolute depth, calibrated against the tumour's through the same aligner.

    This check exists because nothing in this suite had ever looked at the normal BAM, and every depth and
    allele-fraction check here measures a RATIO -- allele fractions, depth between copy-number regions,
    truth-map fractions -- which is blind to a constant factor on one library by construction. Under that
    blind spot every IGI-SYN-SEQ-02 normal library shipped at 69 % of its designed depth, because the flat
    diploid normal plan was divided by the tumour mixture denominator (see `depth_denominator`). Normal
    WES was 69x against a designed 100x; ds-01 was exactly right by coincidence of its purity and ploidy.

    Absolute depth cannot be compared against the design directly: capture efficiency, duplicates and
    mapping loss put the delivered figure some way below the requested one, and a tolerance wide enough to
    absorb that is too wide to notice 0.69. So the TUMOUR is the ruler. Over the same copy-number-neutral
    captured bases, both libraries lose the same fraction to the same aligner, so

        observed_normal / observed_tumor  ==  designed_normal / designed_tumor

    and the recovery loss cancels. That makes the test sensitive to exactly the defect it exists for --
    a constant factor on one library -- and insensitive to the one thing a design-versus-pileup
    comparison cannot separate from it.
    """
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import yaml
    from igi_catalog.clones import CloneModel
    from igi_catalog.genome import Genome
    cfg = yaml.safe_load(open(design))["datasets"][dataset]
    cm = CloneModel(cfg, arms_bed)
    paths = yaml.safe_load(open(gc_curve)) if gc_curve and gc_curve.endswith((".yml", ".yaml")) else None
    genome = Genome(paths["reference_fasta"]) if paths else None
    if capture_bed is None and genome is None:
        rep.add("normal library depth", False,
                "WGS normal depth needs a reference genome (pass --paths) to find non-N runs")
        return
    for label, b in (("normal", normal_bam), ("tumour", tumor_bam)):
        if not (b and os.path.exists(b)):
            # Not a skip. An unaligned normal library is a normal library whose depth has never been
            # measured, and that is the condition this check exists to make visible.
            rep.add("normal library depth", False,
                    f"the {label} BAM {b} does not exist, so the normal library's depth is unverified")
            return
    if not (designed_normal and designed_tumor):
        rep.add("normal library depth", False,
                "no designed depths given, so nothing could be compared; pass "
                "--designed-normal-depth and --designed-tumor-depth")
        return

    # A window that is copy-number neutral in the tumour, so the tumour side of the ratio carries no
    # copy-number signal. Probed densely rather than at the midpoint: a window whose centre is neutral but
    # whose flank is inside an LOH segment would compare the normal against a half-depth tumour.
    def neutral_window(ch):
        limit = min(genome.lengths[ch] if genome else 150_000_000, 250_000_000)
        pos = 5_000_000
        while pos + 10_000_000 < limit:
            lo, hi = pos, pos + 10_000_000
            if all(cm.cn("T", ch, q)[:2] == cm.base for q in range(lo, hi + 1, 500_000)):
                return lo, hi
            pos += 5_000_000
        return None, None

    order = [chrom] + [c for c in (f"chr{i}" for i in range(1, 23)) if c != chrom]
    for ch in order:
        if genome and ch not in genome.lengths:
            continue
        lo, hi = neutral_window(ch)
        if lo is None:
            continue
        dn, n_n = captured_depth(normal_bam, ch, lo, hi, capture_bed, work, genome=genome)
        dt, n_t = captured_depth(tumor_bam, ch, lo, hi, capture_bed, work, genome=genome)
        if dn and dt:
            break
    else:
        rep.add("normal library depth", False,
                "no copy-number-neutral window with measurable bases in both libraries")
        return

    want = designed_normal / designed_tumor
    got = dn / dt
    dev = abs(got / want - 1)
    # 12 % absorbs the difference in duplicate rate and insert-size distribution between two independently
    # simulated libraries; it does not absorb 0.690, which is the whole point of the number.
    rep.add("normal library depth", dev <= 0.12,
            f"normal/tumour depth {got:.3f} against a designed {want:.3f} ({dev:.0%} off) "
            f"on {('captured' if capture_bed else 'callable')} bases of {ch}:{lo}-{hi}",
            {"normal_depth": round(dn, 2), "tumor_depth": round(dt, 2),
             "observed_ratio": round(got, 4), "designed_ratio": round(want, 4),
             "deviation": round(dev, 4), "designed_normal_depth": designed_normal,
             "designed_tumor_depth": designed_tumor, "chrom": ch, "start": lo, "end": hi,
             "normal_intervals": n_n, "tumor_intervals": n_t,
             "implied_normal_depth_factor": round(got / want, 4)})


def check_sex_chromosome_depth(rep, bam, design, dataset, arms_bed, work, paths_yaml, label="library"):
    """Depth on the non-PAR sex chromosomes against an autosome, which is where a sex call comes from.

    Both datasets are declared male and both shipped chrX and chrY at full autosomal depth -- measured on
    the 20261102 release, ds-01 WGS normal chr1 29.8x, chrX 29.8x, chrY 30.4x. The germline genotypes
    were correctly haploid there; only the DOSAGE was wrong, which is the one thing a genotype cannot
    show. Sequenza read both datasets as `female_flag TRUE`.

    Nothing in the suite could have caught it: every other depth check here is a RATIO taken within one
    chromosome or between copy-number states of the autosomes, and a sex chromosome at twice its proper
    depth is uniform, so it cancels out of all of them. This is the check that does not cancel.

    chrY is asserted one-sided. Its non-PAR sequence is ampliconic and repeat-rich, so a mapped depth
    well under half the autosome is ordinary and not a defect; a depth AT the autosome is the defect.
    """
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import yaml as _yaml
    from igi_catalog.clones import CloneModel
    from igi_catalog.genome import Genome
    cfg = _yaml.safe_load(open(design))["datasets"][dataset]
    cm = CloneModel(cfg, arms_bed)
    paths = _yaml.safe_load(open(paths_yaml)) if paths_yaml else None
    if not paths:
        rep.add(f"sex chromosome depth ({label})", False,
                "needs --paths for the reference, to measure over non-N bases")
        return
    genome = Genome(paths["reference_fasta"])

    def mean_depth(chrom, lo, hi):
        if chrom not in genome.lengths:
            return None, 0
        return captured_depth(bam, chrom, lo, min(hi, genome.lengths[chrom]), None, work,
                              genome=genome)

    # An autosomal window that is copy-number neutral in the tumour, so the comparison carries no
    # copy-number signal from either side.
    # TAKE THE BEST AUTOSOMAL WINDOW, NOT THE FIRST ONE WITH A NONZERO NUMBER. This loop used to stop
    # at the first window where `d` was truthy, and a float of 0.0001 is truthy. The long-read BAMs are
    # per-chromosome subsets -- on IGI-SYN-SEQ-01 only chr8, chr17 and chrX carry real depth (265k,
    # 161k and 146k reads) while every other chromosome holds a few hundred stray alignments -- so the
    # scan stopped on chr21 or chr4 at 0.00x and divided by it. That produced "chrX 193455.575 against
    # 0.500" and failed long-read acceptance on every build since 20261119, identically, to three
    # decimals: the check had never once measured a difference between releases. The reads were always
    # right; measured directly on release-20261119 ds-01, chrX runs 13.81x against chr8 28.95x in the
    # HiFi normal and 15.61x against 29.72x in the short-read WGS normal -- correct male haploid X.
    best = None
    for ch in (f"chr{i}" for i in list(range(1, 23))):
        if ch not in genome.lengths:
            continue
        lo, hi = 30_000_000, 40_000_000
        if hi >= genome.lengths[ch]:
            continue
        if any(cm.cn("T", ch, q)[:2] != cm.base for q in range(lo, hi + 1, 500_000)):
            continue
        d, n = mean_depth(ch, lo, hi)
        if d and (best is None or d > best[3]):
            best = (ch, lo, hi, d, n)
    # A denominator this thin cannot support a ratio. Below the floor the right answer is that the
    # library carries no autosomal comparator -- a subset BAM by construction -- not that its sex
    # chromosomes are wrong, so the check does not run rather than failing the release for it.
    MIN_AUTOSOMAL_DEPTH = 5.0
    if best is None or best[3] < MIN_AUTOSOMAL_DEPTH:
        got = f"{best[3]:.2f}x on {best[0]}" if best else "none"
        rep.add(f"sex chromosome depth ({label})", True,
                f"not applicable: no autosomal window reaches {MIN_AUTOSOMAL_DEPTH:.0f}x in this "
                f"library (best {got}), so there is nothing to compare the sex chromosomes against. "
                f"This is a per-chromosome subset, not a depth defect",
                {"skipped": True, "best_autosomal_depth": round(best[3], 3) if best else 0.0})
        return
    auto = best
    a_chrom, a_lo, a_hi, a_depth, _a_n = auto

    nums = {"autosome": {"chrom": a_chrom, "start": a_lo, "end": a_hi, "depth": round(a_depth, 3)}}
    worst, failures = 0.0, []
    # Non-PAR windows, well clear of both pseudoautosomal regions.
    for chrom, lo, hi in (("chrX", 40_000_000, 50_000_000), ("chrY", 6_000_000, 10_000_000)):
        if chrom not in genome.lengths:
            continue
        want = sum(cm.base_at(chrom, (lo + hi) // 2)) / max(1, sum(cm.base))
        got, n_iv = mean_depth(chrom, lo, hi)
        if not got:
            nums[chrom] = {"skipped": "no measurable non-N bases in the window"}
            continue
        ratio = got / a_depth
        row = {"depth": round(got, 3), "observed_ratio": round(ratio, 3),
               "expected_ratio": round(want, 3), "intervals": n_iv,
               "start": lo, "end": hi}
        if chrom == "chrY":
            # one-sided: poor mappability may put it well under, nothing may put it AT the autosome
            bound = (want + 1.0) / 2
            ok = ratio <= bound
            row["bound"] = round(bound, 3)
            row["test"] = f"ratio <= {bound:.3f} (one-sided; repeat-rich, so low is not a defect)"
        else:
            dev = abs(ratio / want - 1) if want else ratio
            ok = dev <= 0.15
            worst = max(worst, dev)
            row["deviation"] = round(dev, 4)
            row["test"] = "within 15 % of the expected ratio"
        row["pass"] = bool(ok)
        if not ok:
            failures.append(f"{chrom} {ratio:.3f} against {want:.3f}")
        nums[chrom] = row
    rep.add(f"sex chromosome depth ({label})", not failures,
            (f"{cfg.get('sex', 'male')} sample against {a_chrom}:{a_lo:,}-{a_hi:,} at "
             f"{a_depth:.2f}x" + (f"; OFF: {', '.join(failures)}" if failures else "")),
            nums)


def check_read_names(rep, r1):
    """Names must be unique, Illumina-shaped, and free of anything identifying the source."""
    names, dup, leaky = set(), 0, 0
    n = 0
    with gzip.open(r1, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4:
                continue
            nm = line.split()[0][1:]
            n += 1
            if nm in names:
                dup += 1
            names.add(nm)
            if re.search(r"chr|hap|NORMAL|_T_|_A1?_|_B_", nm):
                leaky += 1
            if n >= 400000:
                break
    rep.add("read names unique", dup == 0, f"{dup} duplicates in {n:,} sampled")
    rep.add("read names carry no truth", leaky == 0, f"{leaky} names contain source information")


def check_read_map(rep, read_map, record_map):
    """Every read must trace back to a source record, and the interval sets must all be represented.

    The read map is what owner decision D2 promised: a way back from a read to the clone, haplotype and
    interval it came from. A name that resolves to nothing is not a cosmetic defect, it is a hole in the
    truth, and it is exactly the failure that a parse bug in the naming step produced for a tenth of the
    library without anything noticing.
    """
    records, sets = {}, Counter()
    with gzip.open(record_map, "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        iset = head.index("interval_set") if "interval_set" in head else None
        for line in fh:
            f = line.rstrip("\n").split("\t")
            records[f[0]] = f[iset] if iset is not None else "on_target"
    unresolved, n = 0, 0
    with gzip.open(read_map, "rt") as fh:
        fh.readline()
        for line in fh:
            _name, src = line.rstrip("\n").split("\t")
            n += 1
            if src in records:
                sets[records[src]] += 1
            else:
                unresolved += 1
    rep.add("every read traces to a source record", unresolved == 0,
            f"{unresolved:,} of {n:,} reads have no source record",
            {"reads": n, "unresolved": unresolved, "by_interval_set": dict(sets),
             "on_target_fraction": round(sets.get("on_target", 0) / max(1, n), 4)})
    if len(sets) > 1:
        frac = sets.get("on_target", 0) / max(1, n)
        rep.add("off-target reads present and in range", 0.35 <= frac <= 0.85,
                f"{100 * frac:.1f}% of reads are on target",
                {"by_interval_set": dict(sets)})


def check_classes_present(rep, catalog_dir, dataset, junctions_tsv, chrom=None, capture_bed=None,
                          genome_lengths=None, seed=1, clones=None):
    """Junctions placed against the number this chromosome could place.

    The catalog-wide count is the wrong yardstick. A rearrangement reaches an exome only if a breakpoint
    falls inside a capture interval, and whether any do on one chromosome is a draw: dataset 02 has a
    single chr8 SV breakpoint, at 1.45 Mb and off target, and no chr8 fusion at all, so nothing being
    placed is the right answer rather than a failure. Comparing against the whole catalog reported that
    correct behaviour as a defect.
    """
    present = {}
    tables = {}
    for name, path in (("sv", f"{dataset}.svs.tsv"), ("fusion", f"{dataset}.fusions.tsv"),
                       ("virus", f"{dataset}.viruses.tsv")):
        tables[name] = rows(os.path.join(catalog_dir, path))
        present[name] = len(tables[name])
    placed_all = rows(junctions_tsv) if junctions_tsv else []
    # Restrict to this chromosome. The junctions file of a merged library spans every chromosome, so
    # comparing its whole event count against a per-chromosome `expected` is not a comparison at all:
    # on dataset 01 chr13 it put 87 events from 24 chromosomes against 3 expected on chr13, passed on
    # `>=`, and in doing so hid a genuine seed mismatch between the builder and this check. If the file
    # has no chrom column it is a per-chromosome file already and needs no filtering.
    placed = [r for r in placed_all if not r.get("chrom") or not chrom or r["chrom"] == chrom]
    ids = {r["event_id"].split(":")[0] for r in placed}

    expected, detail_extra, evs = None, "", set()
    cols = {"sv": [("chrom", "start"), ("end_chrom", "end")],
            "fusion": [("chrom_5p", "breakpoint_5p"), ("chrom_3p", "breakpoint_3p")],
            "virus": [("chrom", "integration_pos")]}

    def retained_here(r, pos):
        """Whether the clone still holds the haplotype this breakpoint sits on.

        The builder only emits a junction on a copy the clone has: a breakpoint on a lost haplotype
        cannot appear, so counting it would fail the check for behaviour that is correct.
        """
        if clones is None:
            return True
        clone, hap = r.get("clone") or "T", str(r.get("haplotype") or "")
        retained = clones.retained_haplotypes(clone, chrom, pos) or []
        return not (hap.isdigit() and int(hap) not in retained)

    if chrom and capture_bed is None:
        # WGS: there is no capture, so every designed breakpoint on this chromosome is placeable. That is
        # a strictly stronger expectation than the exome's, and skipping the check here instead -- which
        # is what happens if `capture_bed` is simply absent -- would leave the assay with the weakest
        # junction check of the three rather than the strongest.
        evs = set()
        for name, rws in tables.items():
            for r in rws:
                for cc, pc in cols[name]:
                    if r.get(cc) != chrom or not str(r.get(pc) or "").strip():
                        continue
                    if retained_here(r, int(r[pc])):
                        evs.add(r["event_id"])
        expected = len(evs)
        missed = sorted(evs - {r["event_id"].split(":")[0] for r in placed})
        detail_extra = f" of {expected} designed on {chrom} (WGS: all are placeable)"
        if missed:
            detail_extra += f"; not placed: {', '.join(missed[:4])}"
    elif chrom and capture_bed:
        # the same padded, gap-merged intervals the builder places junctions into. Re-deriving them
        # from the raw BED without merging under-counted what is placeable: a breakpoint inside a
        # merged gap is placed by the builder but was not counted here, and the check only passed
        # because it compares with >=.
        # Every interval set the builder generates reads from, not just the bait set. Since off-target
        # bands were added a junction can be placed in one of them -- the one placed on chr8 sits in a
        # 5 kb distal window -- so counting only capture intervals made "placeable" smaller than what
        # was actually placed. The check passed anyway because it compares with >=, which is how the
        # inconsistency stayed invisible.
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import random as _random
        from igi_catalog.pipeline import merged_capture, off_target_bands
        cap_by_chrom = merged_capture(capture_bed, {chrom})
        spans = list(cap_by_chrom.get(chrom, []))
        if genome_lengths and chrom in genome_lengths:
            rng = _random.Random(f"{seed}:{dataset}:{chrom}:offtarget")
            for _name, _rel, band in off_target_bands(cap_by_chrom, chrom, genome_lengths[chrom], rng):
                spans += band
        spans.sort()

        def inside(pos):
            i = bisect.bisect_right(spans, (pos, float("inf")))
            return any(s <= pos <= e for s, e in spans[max(0, i - 2):i + 1])
        evs = set()
        for name, rws in tables.items():
            for r in rws:
                for cc, pc in cols[name]:
                    if r.get(cc) != chrom or not str(r.get(pc) or "").strip():
                        continue
                    pos = int(r[pc])
                    if not inside(pos) or not retained_here(r, pos):
                        continue
                    evs.add(r["event_id"])
        expected = len(evs)
        placed_ids = {r["event_id"].split(":")[0] for r in placed}
        missed = sorted(evs - placed_ids)
        detail_extra = f" of {expected} placeable on {chrom}"
        if missed:
            detail_extra += f"; not placed: {', '.join(missed[:4])}"

    # Equality, not `>=`. Placing more events than are placeable is as much a defect as placing fewer:
    # it means the two sides disagree about which windows the library was built from. `>=` is what let a
    # seed mismatch sit undetected.
    ok = len(ids) == expected if expected is not None else (bool(placed) or present["sv"] == 0)
    extra = sorted(ids - evs) if expected is not None else []
    if extra:
        detail_extra += f"; placed but not expected: {', '.join(extra[:4])}"
    rep.add("junction classes reach the library", ok,
            f"{len(placed)} junctions placed covering {len(ids)} events{detail_extra}",
            {"catalog": present, "placed": len(placed), "placeable_on_chrom": expected,
             "events_on_chrom": len(ids), "unexpected": len(extra)})


def check_rna(rep, manifest, expected_sources=None):
    """RNA depth must track abundance, cover both haplotypes and include the designed classes."""
    recs = [r for r in rows(manifest) if float(r.get("observed_pairs") or 0) > 0]
    if not recs:
        rep.add("rna", False, "no transcript produced reads")
        return
    import math
    # TPM is already length-normalised, so the quantity that should track abundance is per-base coverage,
    # not the raw pair count: a short abundant transcript and a long rare one can yield the same number of
    # pairs. Comparing pairs directly confounds length with abundance and understates the agreement.
    live = [r for r in recs if float(r["abundance"]) > 0 and int(r["length"]) > 0]
    a = [math.log10(float(r["abundance"])) for r in live]
    o = [math.log10(float(r["observed_pairs"]) * 2 * 150 / int(r["length"])) for r in live]
    ma, mo = statistics.mean(a), statistics.mean(o)
    num = sum((x - ma) * (y - mo) for x, y in zip(a, o))
    den = math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mo) ** 2 for y in o))
    r = num / den if den else 0
    rep.add("rna depth tracks abundance", r >= 0.95,
            f"correlation of log abundance with log observed coverage = {r:.3f} over {len(live):,} records")
    haps = Counter(x["hap"] for x in recs)
    rep.add("rna covers both haplotypes", len(haps) > 1 and min(haps.values()) > 0.2 * max(haps.values()),
            f"records per haplotype {dict(haps)}")
    srcs = Counter(x["source"] for x in recs)
    # "at least three of six" counted `reference` and `virus` towards the total, and an episomal virus is
    # not tied to a chromosome, so a slice with no ERV, splice isoform or CTA whatsoever satisfied it. The
    # chr6 slice has exactly none of those three and passed. Expect the classes the catalog actually
    # places on this chromosome, and say which are missing.
    expect = set(expected_sources or ()) or {"reference"}
    missing = sorted(expect - set(srcs))
    rep.add("rna carries the designed classes", not missing,
            f"sources present {dict(srcs)}"
            + (f"; expected but absent: {', '.join(missing)}" if missing else ""),
            {"expected": sorted(expect), "present": dict(srcs)})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam")
    ap.add_argument("--r1")
    ap.add_argument("--reference")
    ap.add_argument("--dataset")
    ap.add_argument("--catalog-dir", default="output")
    ap.add_argument("--chrom")
    ap.add_argument("--design", default="design.yaml")
    ap.add_argument("--arms-bed")
    ap.add_argument("--capture-bed",
                    help="capture intervals, for a WES library. Omit it with --assay wgs; depth is then "
                         "measured over non-N reference instead")
    ap.add_argument("--assay", default="wes", choices=["wes", "wgs"],
                    help="wgs drops the capture bed from the depth and placeability checks. The GC curve "
                         "is capture efficiency and is not applied; every designed site is placeable")
    ap.add_argument("--junctions")
    ap.add_argument("--rna-manifest")
    ap.add_argument("--read-map")
    ap.add_argument("--record-map")
    ap.add_argument("--work", default="/tmp")
    ap.add_argument("--seed", type=int, default=1,
                    help="the seed the library was built with; the off-target windows depend on it. "
                         "Prefer --build-meta, which reads it from the builder's own output")
    ap.add_argument("--build-meta",
                    help="the builder's per-chromosome JSON (<dataset>_<chrom>_<library>.json). The seed "
                         "is taken from it, so the checker cannot be told a seed the library was not "
                         "built with. Overrides --seed and warns if the two disagree")
    ap.add_argument("--paths", default=None,
                    help="site paths yaml; supplies the GC bias curve and reference for the depth check")
    ap.add_argument("--normal-bam",
                    help="the normal library. Given with --bam, the normal's absolute depth is checked "
                         "against the tumour's over copy-number-neutral bases, which is the only check "
                         "here that is not a ratio within one library")
    ap.add_argument("--designed-normal-depth", type=float, default=None)
    ap.add_argument("--designed-tumor-depth", type=float, default=None)
    ap.add_argument("--report", required=True)
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    if a.build_meta:
        _m = json.load(open(a.build_meta))
        if "seed" not in _m:
            raise SystemExit(f"{a.build_meta} records no seed; it predates seed recording, so pass "
                             f"--seed explicitly and make sure it matches how the library was built")
        for k in ("dataset", "chrom", "library"):
            if a.__dict__.get(k) and _m.get(k) and k != "library" and str(_m[k]) != str(a.__dict__[k]):
                raise SystemExit(f"--build-meta is for {k}={_m[k]} but --{k} says {a.__dict__[k]}")
        if a.seed != 1 and a.seed != _m["seed"]:
            print(f"[acceptance] --seed {a.seed} disagrees with the build's {_m['seed']}; "
                  f"using {_m['seed']}", file=sys.stderr)
        a.seed = _m["seed"]
    rep = Report()
    if a.bam and a.reference and a.dataset and a.chrom:
        cat = os.path.join(a.catalog_dir, f"{a.dataset}.snv_indel.tsv")
        check_variants(rep, a.bam, a.reference, cat, a.chrom, a.work)
        cap = None if a.assay == "wgs" else a.capture_bed
        if a.assay == "wgs" and a.capture_bed:
            print("[acceptance] --assay wgs: ignoring --capture-bed", file=sys.stderr)
        if a.arms_bed and (cap or a.assay == "wgs"):
            check_depth_by_cn(rep, a.bam, a.design, a.dataset, a.chrom, a.arms_bed,
                              cap, a.work, gc_curve=a.paths)
        lengths = None
        if a.paths:
            import pysam as _pysam
            _p = yaml.safe_load(open(a.paths))
            _fa = _pysam.FastaFile(_p['reference_fasta'])
            lengths = dict(zip(_fa.references, _fa.lengths))
        cmodel = None
        if a.arms_bed:
            sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
            from igi_catalog.clones import CloneModel
            cmodel = CloneModel(yaml.safe_load(open(a.design))["datasets"][a.dataset], a.arms_bed)
        check_classes_present(rep, a.catalog_dir, a.dataset, a.junctions, a.chrom,
                              cap, lengths, a.seed, cmodel)
    if a.normal_bam and a.bam and a.dataset and a.chrom and a.arms_bed:
        check_normal_depth(rep, a.normal_bam, a.bam, a.design, a.dataset, a.chrom, a.arms_bed,
                           None if a.assay == "wgs" else a.capture_bed, a.work,
                           a.designed_normal_depth, a.designed_tumor_depth, gc_curve=a.paths)
    # Only on a whole-genome library: an exome has essentially no chrY baits and its chrX capture is
    # too sparse to carry a depth ratio, so running this there would measure the bait set.
    # Gated on chrX so it runs ONCE per dataset rather than once per chromosome of the acceptance
    # loop: it is a genome-wide property and ten identical copies of it in ten reports would be noise.
    # chrX is in `22_accept_wgs`'s ACCEPT_CHROMS, so exactly one invocation reaches this.
    if (a.bam and a.dataset and a.arms_bed and a.assay == "wgs" and a.paths
            and a.chrom == "chrX"):
        check_sex_chromosome_depth(rep, a.bam, a.design, a.dataset, a.arms_bed, a.work, a.paths,
                                   label="tumour")
        if a.normal_bam and os.path.exists(a.normal_bam):
            check_sex_chromosome_depth(rep, a.normal_bam, a.design, a.dataset, a.arms_bed, a.work,
                                       a.paths, label="normal")
    if a.r1:
        check_read_names(rep, a.r1)
    if a.read_map and a.record_map:
        check_read_map(rep, a.read_map, a.record_map)
    if a.rna_manifest:
        # which designed classes this slice could contain, from the catalog restricted to its chromosomes
        exp = {"reference"}
        if a.chrom:
            chroms = set(a.chrom.split(","))
            for cls, src in (("erv", "erv"), ("splice", "splice_isoform"), ("cta", "cta")):
                for r in rows(os.path.join(a.catalog_dir, f"{a.dataset}.expressed.tsv")):
                    if r.get("class") == cls and r.get("chrom") in chroms:
                        exp.add(src)
                        break
            for r in rows(os.path.join(a.catalog_dir, f"{a.dataset}.fusions.tsv")):
                if r.get("chrom_5p") in chroms:
                    exp.add("fusion")
                    break
        check_rna(rep, a.rna_manifest, exp)
    rep.write(a.report)
    if rep.failed():
        print(f"\n{len(rep.failed())} check(s) failed", flush=True)
        sys.exit(1)
    if not rep.checks:
        # A run that checked nothing must not report success. Every input is optional so that one invocation
        # can do the DNA checks and another the RNA ones, which means a typo in a path, or a --chrom with no
        # designed events, yields zero checks -- and "all 0 checks passed" in a log that a human skims is
        # indistinguishable from a real pass. This is the same failure mode as the eleven defects in
        # catalog-design-notes.md section 14: a check that cannot fail counted as evidence.
        print("\nno checks ran: nothing to test from the inputs given", flush=True)
        sys.exit(2)
    print(f"\nall {len(rep.checks)} checks passed", flush=True)


if __name__ == "__main__":
    main()
