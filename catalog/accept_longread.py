#!/usr/bin/env python3
"""Acceptance for the long-read WGS arms: does the NORMAL library carry somatic variants, and does the
TUMOUR library carry them at the designed fraction.

    python3 accept_longread.py --dataset IGI-SYN-SEQ-01 --catalog-dir output \
        --tumor-bam t.bam --normal-bam n.bam --reference GRCh38.fa \
        --chroms chr1,chr8,chr17 --design design.yaml --arms-bed arms.bed --paths paths.yaml \
        --work DIR --report report.json

WHY THIS EXISTS. `22_accept_wgs` reads the two short-read WGS libraries and nothing read the four
long-read ones, so for the whole life of the project the only statement anyone could make about PacBio
HiFi and ONT was that the files existed and aligned. The 2026-11-18 audit opened the BAMs and found
that every long-read NORMAL carried every truncal somatic SNV and indel in the catalog -- pooled alt
fraction 0.50 at 33 truncal sites per dataset, in all four normals, where the design says 0 -- because
`derived.py` handed a NORMAL source the full event set (see the `use_events` guard there). ClairS
recalled 0 of about 2,000 truncal events on HiFi and ONT in both datasets as a direct result, and the
tumour libraries were wrong too: their normal-cell fraction carried the variants, which pushed the
truncal VAF to 0.50 against a designed 0.336.

The defect was three weeks old in the delivered data and more than six weeks old in the generator. It
survived because every long-read check in the suite measured length, accuracy, names or alignability --
properties of reads as reads -- and none measured what the reads SAY. This one does.

TWO CHECKS, AND WHY BOTH. The normal check alone would pass a library that contained no somatic variant
because it contained nothing; the tumour check alone cannot tell a correct mixture from one whose normal
fraction is contaminated, since both put alt reads at the site. Together they pin the mixture from both
ends, which is exactly the shape of the defect they exist to catch.
"""
import argparse
import json
import os
import statistics
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from acceptance import (MIN_ALT_READS, Report, TIER_ORDER, af_bound,  # noqa: E402
                        check_sex_chromosome_depth, pileup, rows)

# Pooled alt fraction a NORMAL library may show at a designed somatic site before it is called
# contaminated. ONT R10.4.1 runs about 1.8 % error per base, so a specific substitution draws roughly
# 0.6 % of reads by chance and HiFi far less; 0.03 leaves five-fold headroom over the noisier platform
# while sitting nowhere near the 0.50 the defect produced. This is a contamination test, not an
# error-rate test -- `jobs/measure` owns the error rate.
NORMAL_ALT_CEILING = 0.03
MIN_SITE_DEPTH = 10          # long-read libraries are ~30x; 30 would discard most sites


def substitution_sites(catalog_dir, dataset, chroms):
    """Designed single-base substitutions on the requested chromosomes, by chromosome.

    Substitutions only: an indel's representation in a pileup column depends on the aligner's placement,
    and a long-read aligner's indel placement in a homopolymer is exactly the thing this check must not
    be sensitive to.
    """
    out = defaultdict(list)
    for name in (f"{dataset}.snv_indel.tsv", f"{dataset}.splice_causal.tsv"):
        path = os.path.join(catalog_dir, name)
        if not os.path.exists(path):
            continue
        for r in rows(path):
            if r.get("chrom") not in chroms:
                continue
            if len(r.get("ref") or "") != 1 or len(r.get("alt") or "") != 1:
                continue
            out[r["chrom"]].append(r)
    return out


def pooled(pile, evs, alt_key="alt"):
    """(total_depth, total_alt, n_sites) over sites with usable depth."""
    dp_tot = alt_tot = n = 0
    for r in evs:
        pos = int(r["pos"])
        if pos not in pile:
            continue
        dp, b = pile[pos]
        if dp < MIN_SITE_DEPTH:
            continue
        dp_tot += dp
        alt_tot += b.count(r[alt_key])
        n += 1
    return dp_tot, alt_tot, n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--catalog-dir", default="output")
    ap.add_argument("--tumor-bam", required=True)
    ap.add_argument("--normal-bam", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--chroms", required=True, help="comma separated")
    ap.add_argument("--design", default="design.yaml")
    ap.add_argument("--arms-bed")
    ap.add_argument("--paths")
    ap.add_argument("--platform", default="longread", help="hifi or ont, for the report")
    ap.add_argument("--work", default="/tmp")
    ap.add_argument("--report", required=True)
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    chroms = [c for c in a.chroms.split(",") if c]
    rep = Report()

    for label, bam in (("tumour", a.tumor_bam), ("normal", a.normal_bam)):
        if not (bam and os.path.exists(bam)):
            # Not a skip. An unread long-read library is one whose contents have never been checked,
            # which is the condition this stage exists to end.
            rep.add(f"{a.platform} {label} library present", False,
                    f"{bam} does not exist, so the {label} library is unverified")
            rep.write(a.report)
            sys.exit(1)

    by_chrom = substitution_sites(a.catalog_dir, a.dataset, set(chroms))
    if not by_chrom:
        rep.add(f"{a.platform} designed sites", False,
                f"no designed substitutions on {','.join(chroms)} in {a.catalog_dir}")
        rep.write(a.report)
        sys.exit(2)

    # ---------------------------------------------------------------- the normal must be clean
    n_dp = n_alt = n_sites = 0
    per_chrom = {}
    for chrom in chroms:
        evs = by_chrom.get(chrom) or []
        if not evs:
            continue
        sites = os.path.join(a.work, f"sites_{chrom}.txt")
        with open(sites, "w") as fh:
            for r in evs:
                fh.write(f"{chrom}\t{r['pos']}\n")
        pile = pileup(a.normal_bam, a.reference, sites, region=chrom)
        dp, alt, n = pooled(pile, evs)
        per_chrom[chrom] = {"sites_read": n, "depth": dp, "alt_reads": alt,
                            "alt_fraction": round(alt / dp, 5) if dp else None}
        n_dp += dp
        n_alt += alt
        n_sites += n
    frac = (n_alt / n_dp) if n_dp else 0.0
    rep.add(f"{a.platform} normal carries no somatic variant", n_dp > 0 and frac <= NORMAL_ALT_CEILING,
            (f"pooled alt fraction {frac:.4f} at {n_sites} designed somatic site(s), "
             f"ceiling {NORMAL_ALT_CEILING}" if n_dp else "no site reached the depth floor"),
            {"pooled_alt_fraction": round(frac, 5), "ceiling": NORMAL_ALT_CEILING,
             "sites_read": n_sites, "total_depth": n_dp, "alt_reads": n_alt,
             "by_chrom": per_chrom,
             "note": ("a normal library carries the germline only; anything above the ceiling is "
                      "somatic sequence that reached it")})

    # ---------------------------------------------------------------- the tumour must match the design
    by_tier = defaultdict(list)
    for chrom in chroms:
        evs = by_chrom.get(chrom) or []
        if not evs:
            continue
        sites = os.path.join(a.work, f"sites_{chrom}.txt")
        pile = pileup(a.tumor_bam, a.reference, sites, region=chrom)
        for r in evs:
            pos = int(r["pos"])
            if pos not in pile:
                continue
            dp, b = pile[pos]
            if dp < MIN_SITE_DEPTH:
                continue
            try:
                exp = float(r["expected_vaf_tumor"])
            except (KeyError, TypeError, ValueError):
                continue
            by_tier[r.get("clonality_tier") or "?"].append((exp, b.count(r["alt"]), dp))

    nums, failures, thin, worst, worst_tier = {}, [], [], 0.0, None
    for tier in TIER_ORDER + sorted(set(by_tier) - set(TIER_ORDER)):
        v = by_tier.get(tier)
        if not v:
            continue
        e = statistics.mean(x[0] for x in v)
        dp_tot = sum(x[2] for x in v)
        alt_tot = sum(x[1] for x in v)
        obs = alt_tot / dp_tot if dp_tot else 0.0
        sigma, bound = af_bound(e, dp_tot)
        dev = abs(obs / e - 1) if e else 0.0
        counted = e * dp_tot >= MIN_ALT_READS
        nums[tier] = {"n": len(v), "expected": round(e, 4), "observed": round(obs, 4),
                      "total_depth": dp_tot, "observed_alt_reads": alt_tot,
                      "expected_alt_reads": round(e * dp_tot),
                      "relative_sigma": round(sigma, 4), "bound": round(bound, 4),
                      "deviation": round(dev, 4), "counted_towards_verdict": counted}
        if not counted:
            thin.append(f"{tier} alt~{e * dp_tot:.0f}")
            continue
        if dev > worst:
            worst, worst_tier = dev, tier
        if dev > bound:
            failures.append(f"{tier} {dev:.0%} > {bound:.0%}")
    detail = f"largest deviation {worst:.0%}" + (f" ({worst_tier})" if worst_tier else "")
    if failures:
        detail += "; beyond sampling error: " + ", ".join(failures)
    if thin:
        detail += f"; not counted: {', '.join(thin)}"
    rep.add(f"{a.platform} tumour allele fractions by tier", not failures, detail, nums)

    # ---------------------------------------------------------------- dosage of the sex chromosomes
    if a.arms_bed and a.paths:
        check_sex_chromosome_depth(rep, a.normal_bam, a.design, a.dataset, a.arms_bed, a.work,
                                   a.paths, label=f"{a.platform} normal")

    rep.write(a.report)
    if rep.failed():
        print(f"\n{len(rep.failed())} check(s) failed", flush=True)
        sys.exit(1)
    if not rep.checks:
        print("\nno checks ran: nothing to test from the inputs given", flush=True)
        sys.exit(2)
    print(f"\nall {len(rep.checks)} checks passed", flush=True)


if __name__ == "__main__":
    main()
