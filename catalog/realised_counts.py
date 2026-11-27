#!/usr/bin/env python3
"""Realised alt reads per designed variant per library, so a miss can be told from an absence.

    python3 realised_counts.py --dataset IGI-SYN-SEQ-01 --catalog-dir output --design design.yaml \
        --library wes_tumor:merged/DS_tumor_records.tsv.gz:merged/DS_tumor_readmap.tsv.gz \
        --library wgs_tumor:wgs_merged/DS_tumor_wgs_records.tsv.gz:wgs_merged/DS_tumor_wgs_readmap.tsv.gz \
        --rna-transcripts rna/DS_full_rna_transcripts.tsv \
        --out output/DS.realised_counts.tsv

`detection_class` says what the design EXPECTS a library to show, computed from purity, copy number
and a reference depth. It is an arithmetic prediction, and a prediction is not a measurement: when a
variant is not called, the fate table cannot presently say whether the caller missed reads that were
there or whether no alt read was ever written. Those are different failures and only one of them is
the caller's.

This measures what the generator actually put in each library, with no aligner in the path -- the
same method `truth_af.py` uses for its tier check, which exists because a pileup of a bwa alignment
reported IGI-SYN-SEQ-02's tumour het tier 13-15 % low when the delivered reads were within 0.2 % of
the design. The deficit was in the alignment, not the release. Measuring here keeps that distinction.

What is exact here and what is not, stated so the columns are not over-read:

* The ALLELE FRACTION is exact. It is reads from copies carrying the variant over reads from every
  copy of the same interval, and both numerator and denominator are the generator's own counts.
* The READ COUNTS are per RECORD, not per base. A record is a simulated interval copy -- a capture
  tile is hundreds of bases -- and every read of that copy is counted for every variant inside it,
  so two variants in one tile report the same depth and that depth exceeds a pileup at either
  position. They are named `_alt_record_reads` / `_record_reads` for that reason. Use them to ask
  whether alt reads exist and in what proportion, not as a substitute for a pileup.

The zero case is the one that matters and is unambiguous either way: no reads from an alt-carrying
copy means no read in the library can show the variant.

RNA is transcript-level and says so. The record for an RNA library is a transcript copy, not a
genomic interval, so what can be computed exactly is the ALLELE FRACTION over the transcripts
carrying the variant -- which is the quantity that decides whether the variant is visible at all --
while the read depth AT the position depends on where in the transcript it falls. The columns are
named `rna_alt_pairs` / `rna_total_pairs` rather than `reads` so they are not mistaken for a pileup.
"""
import argparse
import csv
import os
import sys
from bisect import bisect_left
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import yaml                                                              # noqa: E402

from truth_af import (cached_record_counts, carries, descendants,        # noqa: E402
                      rows, stream)


def site_counts(records, readmap, sites, counts_cache=None):
    """(alt_reads, total_reads) per 'chrom:pos', from the generator's own account of the library."""
    by_chrom = defaultdict(list)
    for v in sites:
        by_chrom[v["chrom"]].append((int(v["pos"]), v))
    for c in by_chrom:
        by_chrom[c].sort(key=lambda t: t[0])
    at = {c: [p for p, _ in lst] for c, lst in by_chrom.items()}

    want = defaultdict(list)
    for rec in stream(records):
        lst = by_chrom.get(rec["chrom"])
        if not lst:
            continue
        s, e = int(rec["start"]), int(rec["end"])
        lo = bisect_left(at[rec["chrom"]], s)
        hi = bisect_left(at[rec["chrom"]], e)
        if lo == hi:
            continue
        for _, v in lst[lo:hi]:
            want[rec["record"]].append((f"{v['chrom']}:{v['pos']}", carries(rec, v, DESC)))

    counts = cached_record_counts(readmap, want, counts_cache or "")
    per = defaultdict(lambda: [0, 0])
    for rec, lst in want.items():
        n = counts.get(rec, 0)
        for key, is_alt in lst:
            per[key][1] += n
            if is_alt:
                per[key][0] += n
    return per


def rna_counts(transcripts, sites):
    """(alt_pairs, total_pairs) per 'chrom:pos', matched through the variant's transcript.

    A transcript copy carries the variant when its clone is a descendant of the variant's clone and
    its haplotype matches -- the same rule `carries` applies to a genomic interval. Copy timing does
    not enter: an RNA record is one transcript of one clone on one haplotype, with no pre/post-CNA
    duplication to disambiguate.

    THE PAIR COUNTS ARE A FLOOR, THE RATIO IS NOT. Matching is through the variant's DECLARED
    transcript alone, but the read builder emits every isoform of the gene and any whose exons
    contain the position also carries the variant. So alt/total is right for this isoform while the
    absolute counts understate the gene. Widening it would need the exon model, which this script
    deliberately does not load; the declared counterpart is `isoform_exonic_tpm` in the truth table,
    which says how much of the gene's expression could have contributed (see Expression.
    isoform_inclusive and design doc 6.8).
    """
    per_tx = defaultdict(list)
    for r in rows(transcripts):
        tid = (r.get("id") or "").split("|")[0]
        if not tid:
            continue
        try:
            pairs = float(r.get("observed_pairs") or 0)
        except ValueError:
            pairs = 0.0
        per_tx[tid].append((r.get("clone") or "", r.get("hap") or "", pairs))

    out = defaultdict(lambda: [0.0, 0.0])
    for v in sites:
        tid = (v.get("transcript") or "").split("|")[0]
        key = f"{v['chrom']}:{v['pos']}"
        for clone, hap, pairs in per_tx.get(tid, ()):
            out[key][1] += pairs
            if clone in DESC.get(v["clone"], set()) and str(hap) == str(v["haplotype"]):
                out[key][0] += pairs
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--catalog-dir", default="output")
    ap.add_argument("--design", default="design.yaml")
    ap.add_argument("--library", action="append", default=[],
                    help="label:records.tsv.gz:readmap.tsv.gz, repeatable (WES and WGS)")
    ap.add_argument("--rna-transcripts", default="",
                    help="an RNA arm's *_transcripts.tsv; counted at transcript level")
    ap.add_argument("--rna-label", default="rna")
    ap.add_argument("--counts-cache-dir", default="",
                    help="directory for per-library read-count caches, reused across invocations")
    ap.add_argument("--chrom", default="", help="comma separated; default every chromosome")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    design = yaml.safe_load(open(a.design))
    global DESC
    DESC = descendants(design["datasets"][a.dataset]["clones"])
    chroms = set(a.chrom.split(",")) if a.chrom else None

    sites = []
    for r in rows(os.path.join(a.catalog_dir, f"{a.dataset}.snv_indel.tsv")):
        if chroms and r["chrom"] not in chroms:
            continue
        if r.get("chrom") and r.get("pos"):
            sites.append(r)
    if not sites:
        print(f"no designed variants for {a.dataset}", flush=True)
        return 2
    print(f"{len(sites)} designed variants", flush=True)

    per_lib = {}
    for spec in a.library:
        try:
            label, records, readmap = spec.split(":", 2)
        except ValueError:
            print(f"  --library needs label:records:readmap, got {spec!r}", flush=True)
            return 2
        if not (os.path.exists(records) and os.path.exists(readmap)):
            print(f"  {label}: missing maps, skipped", flush=True)
            continue
        cache = ""
        if a.counts_cache_dir:
            os.makedirs(a.counts_cache_dir, exist_ok=True)
            cache = os.path.join(a.counts_cache_dir, f"{label}.counts.tsv")
        print(f"  {label}: scanning", flush=True)
        per_lib[label] = site_counts(records, readmap, sites, cache)
        print(f"  {label}: {len(per_lib[label])} sites covered", flush=True)

    rna = {}
    if a.rna_transcripts and os.path.exists(a.rna_transcripts):
        rna = rna_counts(a.rna_transcripts, sites)
        print(f"  {a.rna_label}: {len(rna)} sites matched by transcript", flush=True)

    cols = ["event_id", "chrom", "pos", "ref", "alt", "class", "subclass", "designed_test",
            "clone", "clonality_tier", "haplotype", "timing", "expected_vaf_tumor",
            "detection_class", "expected_alt_reads_at_reference_depth"]
    for label in per_lib:
        cols += [f"{label}_alt_record_reads", f"{label}_record_reads", f"{label}_vaf"]
    if rna:
        cols += [f"{a.rna_label}_alt_pairs", f"{a.rna_label}_total_pairs", f"{a.rna_label}_vaf"]
    cols += ["realised_status"]

    status_counts = defaultdict(int)
    tmp = a.out + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for v in sites:
            key = f"{v['chrom']}:{v['pos']}"
            row = {c: v.get(c, "") for c in cols if c in v}
            total_alt = 0.0
            covered = 0
            for label, per in per_lib.items():
                alt, tot = per.get(key, (0, 0))
                row[f"{label}_alt_record_reads"] = alt
                row[f"{label}_record_reads"] = tot
                row[f"{label}_vaf"] = round(alt / tot, 5) if tot else ""
                total_alt += alt
                covered += 1 if tot else 0
            if rna:
                alt, tot = rna.get(key, (0.0, 0.0))
                row[f"{a.rna_label}_alt_pairs"] = round(alt, 2)
                row[f"{a.rna_label}_total_pairs"] = round(tot, 2)
                row[f"{a.rna_label}_vaf"] = round(alt / tot, 5) if tot else ""
                total_alt += alt
                covered += 1 if tot else 0
            # The distinction the fate table needs, and it is three-valued, not two. "No alt reads"
            # and "no reads at all" are different statements: the first says the variant is absent
            # from a library that looked, the second says this measurement did not look there -- an
            # exome-only run says nothing about an intronic site.
            if total_alt > 0:
                status = "present"
            elif covered:
                status = "absent_though_covered"
            else:
                status = "uncovered"
            row["realised_status"] = status
            status_counts[status] += 1
            w.writerow(row)
    os.replace(tmp, a.out)
    print(f"  wrote {a.out}: {len(sites)} variants, "
          + ", ".join(f"{n} {s}" for s, n in sorted(status_counts.items())), flush=True)
    print("  absent_though_covered is the designed-absence case: a caller that does not report one "
          "has missed nothing.", flush=True)
    return 0


DESC = {}

if __name__ == "__main__":
    sys.exit(main())
