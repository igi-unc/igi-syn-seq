#!/usr/bin/env python3
"""Check that a staged germline VCF is the one the build actually used.

Why this exists: on 2026-10-30 the 20261028 staging copied dataset 02's germline VCF from the
UN-VERSIONED workspace path, because the stage plan was made by substituting the version into the
DESTINATION only and the source was left pointing where the previous release's source pointed. That file
predates the class I allele graft, so the release went out with reads carrying the declared HLA alleles
and a truth VCF saying GRCh38 at all three class I loci -- 0, 2 and 1 records in the three spans against
39, 95 and 112. It was caught by eye, from a file size and an mtime, which is not a way to catch things.

Two checks, because they fail independently:

  provenance -- the staged file is byte-identical to `germline_vcf[dataset]` in the site paths file,
                which is the file the read builders opened. Catches a stage plan pointing anywhere else.
  content    -- the staged file carries exactly the records the graft truth table says it wrote, in the
                spans it names. Catches the case where the paths file is ALSO wrong, which provenance
                alone would happily confirm.

Exit 0 if every check passes, 1 if any fails, 2 if it could not run.
"""
import argparse
import csv
import filecmp
import os
import shutil
import subprocess
import sys

import yaml


def count_in_span(vcf, chrom, start, end):
    """Records in a 1-based inclusive span, via bcftools so this runs anywhere bcftools does."""
    out = subprocess.run(["bcftools", "view", "-H", "-r", f"{chrom}:{start}-{end}", vcf],
                         capture_output=True, text=True)
    if out.returncode != 0:
        raise RuntimeError(f"bcftools failed on {vcf}: {out.stderr.strip()[:200]}")
    return sum(1 for line in out.stdout.splitlines() if line.strip())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--vcf", required=True, help="the STAGED germline VCF to check")
    ap.add_argument("--catalog-dir", default="output")
    ap.add_argument("--paths", default=None, help="site paths file; enables the provenance check")
    a = ap.parse_args()

    if not shutil.which("bcftools"):
        print("FATAL: bcftools is not on PATH; cannot read the VCF", file=sys.stderr)
        return 2
    if not os.path.exists(a.vcf):
        print(f"FATAL: staged VCF does not exist: {a.vcf}", file=sys.stderr)
        return 2

    failures = []

    if a.paths:
        paths = yaml.safe_load(open(a.paths))
        want = (paths.get("germline_vcf") or {}).get(a.dataset)
        if not want:
            print(f"  provenance: no germline_vcf entry for {a.dataset}; not checked")
        elif not os.path.exists(want):
            failures.append(f"germline_vcf for {a.dataset} points at a file that does not exist: {want}")
        elif not filecmp.cmp(a.vcf, want, shallow=False):
            failures.append(
                f"staged VCF is NOT the file the build used.\n"
                f"      staged: {a.vcf} ({os.path.getsize(a.vcf):,} B)\n"
                f"      built:  {want} ({os.path.getsize(want):,} B)")
        else:
            print(f"  provenance: staged VCF is byte-identical to germline_vcf[{a.dataset}]")

    graft = os.path.join(a.catalog_dir, f"{a.dataset}.hla_graft.tsv")
    if not os.path.exists(graft):
        print(f"  content: {a.dataset} has no class I graft; nothing to check")
    else:
        with open(graft) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                chrom, start, end = r["chrom"], int(r["start"]), int(r["end"])
                want = int(r["records"])
                got = count_in_span(a.vcf, chrom, start, end)
                mark = "ok" if got == want else "FAIL"
                print(f"  content: {r['locus']:6s} {chrom}:{start:,}-{end:,}  "
                      f"{got} records, expected {want}  {mark}")
                if got != want:
                    failures.append(
                        f"{r['locus']} at {chrom}:{start:,}-{end:,} has {got} records, not {want}. "
                        f"A staged VCF without the graft means the reads carry the declared alleles and "
                        f"the truth says GRCh38.")

    if failures:
        print(f"\nFAILED: {len(failures)} check(s) on {a.dataset}", file=sys.stderr)
        for f in failures:
            print(f"  - {f}", file=sys.stderr)
        return 1
    print(f"OK {a.dataset}: staged germline VCF matches the build")
    return 0


if __name__ == "__main__":
    sys.exit(main())
