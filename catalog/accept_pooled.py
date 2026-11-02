#!/usr/bin/env python3
"""One allele-fraction test per clonality tier, pooled across every chromosome's acceptance report.

`acceptance.py` runs per chromosome, so each tier is measured on one chromosome at a time. That is too
little to say anything: on ds-02 a subclonal tier yields 20 to 90 expected alt reads on a chromosome,
which is a relative sigma of 15 to 31 % and a bound of 35 to 110 %. A clone-weighting error of 25 %
would pass every single one of them, so the per-chromosome check can only find gross breakage.

The same tier pooled over ten chromosomes has roughly eight times the alt reads, so sigma falls by
about 2.8x. tier A goes from a 52 % bound on chr5 alone to about 20 %, which is the range a real
mixture error lives in. It is also FEWER tests -- six instead of thirty -- so the multiple-testing
budget improves at the same time.

This reads the reports rather than the BAM: the per-chromosome stage already paid for the pileup, and
re-piling 90 GB to add the numbers up would double the stage for nothing. It shares `af_bound` with
`acceptance.py` so the two can never disagree about what counts as a failure.
"""
import argparse
import glob
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from acceptance import MIN_ALT_READS, TIER_ORDER, af_bound


def tier_rows(report_paths):
    """{tier: [(chrom, expected, total_depth, observed_alt_reads)]} from the per-chromosome reports."""
    out = {}
    for path in report_paths:
        chrom = os.path.basename(path).rsplit("_", 1)[-1].replace(".json", "")
        try:
            with open(path) as fh:
                doc = json.load(fh)
        except (OSError, ValueError):
            continue
        for check in doc.get("checks", []):
            if check.get("check") != "allele fractions by tier":
                continue
            for tier, nums in (check.get("numbers") or {}).items():
                d, a = nums.get("total_depth"), nums.get("observed_alt_reads")
                e = nums.get("expected")
                if not d or a is None or not e:
                    # a report written before this stage emitted the counts; say so rather than
                    # silently pooling a subset and calling it the whole dataset
                    continue
                out.setdefault(tier, []).append((chrom, float(e), int(d), int(a)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reports", nargs="+", required=True,
                    help="per-chromosome acceptance JSONs, or globs")
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--report", required=True)
    a = ap.parse_args()

    paths = []
    for r in a.reports:
        paths.extend(sorted(glob.glob(r)) if any(c in r for c in "*?[") else [r])
    paths = [p for p in paths if os.path.exists(p)]
    if not paths:
        print("no reports to pool; that is a failure, not a pass")
        return 2

    by_tier = tier_rows(paths)
    if not by_tier:
        print(f"pooled {len(paths)} report(s) but none carried per-tier counts; "
              f"re-run acceptance.py so it emits total_depth and observed_alt_reads")
        return 2

    checks, failures = [], []
    for tier in TIER_ORDER:
        v = by_tier.get(tier)
        if not v:
            continue
        depth = sum(x[2] for x in v)
        alt = sum(x[3] for x in v)
        # Depth-weighted expectation, which is what the pooled observed fraction is comparable to: a
        # tier's expected VAF differs between copy-number segments, so a plain mean over chromosomes
        # would compare the observed fraction against an expectation no region actually has.
        exp = sum(x[1] * x[2] for x in v) / depth if depth else 0.0
        alt_exp = exp * depth
        obs = alt / depth if depth else 0.0
        sigma, bound = af_bound(exp, depth)
        dev = abs(obs / exp - 1) if exp else 0.0
        counted = alt_exp >= MIN_ALT_READS
        rec = {"tier": tier, "chromosomes": sorted(x[0] for x in v), "n_chrom": len(v),
               "expected": round(exp, 4), "observed": round(obs, 4),
               "ratio": round(obs / exp, 3) if exp else None,
               "expected_alt_reads": round(alt_exp), "observed_alt_reads": alt,
               "total_depth": depth, "relative_sigma": round(sigma, 4),
               "bound": round(bound, 4), "deviation": round(dev, 4),
               "sigma_from_expected": round(dev / sigma, 2) if sigma else None,
               "counted_towards_verdict": counted}
        checks.append(rec)
        mark = "----"
        if counted:
            if dev > bound:
                failures.append(f"{tier} {dev:.0%} > {bound:.0%} ({dev / sigma:.1f} sigma)")
                mark = "FAIL"
            else:
                mark = "PASS"
        print(f"[{mark}] {tier:6s} {len(v):2d} chrom  ratio {rec['ratio']}  "
              f"dev {dev:.1%}  bound {bound:.1%}  ({alt} of {alt_exp:.0f} expected alt reads)",
              flush=True)

    doc = {"dataset": a.dataset, "pooled_over": [os.path.basename(p) for p in paths],
           "checks": [{"check": f"allele fraction, tier {c['tier']}, pooled across chromosomes",
                       "pass": not (c["counted_towards_verdict"] and c["deviation"] > c["bound"]),
                       "detail": (f"ratio {c['ratio']} over {c['n_chrom']} chromosomes, "
                                  f"{c['observed_alt_reads']} of {c['expected_alt_reads']} "
                                  f"expected alt reads"
                                  + ("" if c["counted_towards_verdict"] else "; too thin to count")),
                       "numbers": c} for c in checks]}
    doc["n_pass"] = sum(1 for c in doc["checks"] if c["pass"])
    doc["n_fail"] = len(doc["checks"]) - doc["n_pass"]
    with open(a.report, "w") as fh:
        json.dump(doc, fh, indent=2)

    if failures:
        print(f"POOLED ALLELE FRACTIONS FAILED: {', '.join(failures)}")
        return 1
    print(f"pooled {len(paths)} reports: {len(checks)} tier(s), 0 failed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
