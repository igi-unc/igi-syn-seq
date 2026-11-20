#!/usr/bin/env python3
"""Self-consistency checks on a generated catalog.

    python3 validate_catalog.py --table output/IGI-SYN-SEQ-02.snv_indel.tsv --reference /path/GRCh38.fa
    python3 validate_catalog.py --table output/IGI-SYN-SEQ-02.snv_indel.tsv   # skips reference checks

Exits non-zero if any check fails, so it can be used as a regression gate.
"""
import argparse
import csv
import statistics
import sys

# `T_hem` sits between T_amp and T_LOH, and the position is arithmetic rather than convention. A
# truncal variant on a male's single chrX has multiplicity 1 against a locus whose total copy number is
# 1 in BOTH the tumour and the normal, so its expected VAF is the purity itself -- 0.70 in -01 and 0.62
# in -02 after doubling -- against 0.54 and 0.45 for a real truncal LOH site, where the normal cells
# still contribute two copies to the denominator. Listing it here means the monotonicity check below
# actually tests it; a tier absent from this list is silently skipped.
TIER_ORDER = ["T_amp", "T_hem", "T_LOH", "T_het", "A", "B", "A1"]

# What the designer writes in place of a reconstructed haplotype window it may not publish; see owner
# decision D12 and `publish_haplotype_windows` in design.yaml.
WITHHELD = "withheld"


def check(rows, fa):
    fails = []

    def fail(msg):
        fails.append(msg)

    # 1. REF alleles agree with the reference genome
    if fa is not None:
        bad = [r for r in rows
               if fa.fetch(r["chrom"], int(r["pos"]) - 1, int(r["pos"]) - 1 + len(r["ref"])).upper() != r["ref"]]
        if bad:
            fail(f"{len(bad)} rows whose REF allele disagrees with the reference, e.g. "
                 f"{bad[0]['chrom']}:{bad[0]['pos']} {bad[0]['ref']}")

    # 2. the mutant haplotype window carries the ALT allele where the card marks it
    #
    # WITHHELD is not a sequence. Owner decision D12 keeps reconstructed haplotype windows out of the
    # published tables for any baseline that is not consented reference material, and the designer
    # writes the literal string `withheld` in their place -- so every IGI-SYN-SEQ-02 row carries it.
    # Read as sequence it fails both of these checks, all 874 rows of them, which made this validator
    # unusable on the one dataset whose baseline most needs checking: a wall of failures that are
    # correct behaviour hides any failure that is not. The count of skipped rows is REPORTED rather
    # than passed over in silence, because "0 failures" over 0 rows checked is the shape of every
    # vacuous pass this project has had to learn about.
    # The offset comes from the ROW, not from a constant. The window is the patient's haplotype, so a
    # germline indel upstream of the variant shifts it: IGI-SYN-SEQ-01-IND-0155 sits at 19 rather than
    # the flank width of 20, and this check called that one correct row a defect while asserting
    # nothing about where the other 872 really were. `window_variant_offset` is now written by the
    # designer, which computes it and verifies it against the window it produced.
    checked = off_bad = withheld = no_offset = 0
    for r in rows:
        w = r.get("mut_hap_window") or ""
        if not w:
            continue
        if w == WITHHELD:
            withheld += 1
            continue
        raw = (r.get("window_variant_offset") or "").strip()
        if not raw:
            no_offset += 1
            continue
        checked += 1
        off = int(raw)
        if w[off:off + len(r["alt"])] != r["alt"]:
            off_bad += 1
    if off_bad:
        fail(f"{off_bad}/{checked} mutant windows do not carry ALT at the offset the row records")
    if no_offset:
        fail(f"{no_offset} rows carry a haplotype window but no window_variant_offset; the table "
             f"predates the offset being recorded and the window cannot be checked")

    # 3. window lengths track the indel size
    bad_len = [r for r in rows
               if r.get("mut_hap_window") and r.get("wt_hap_window")
               and WITHHELD not in (r["mut_hap_window"], r["wt_hap_window"])
               and len(r["mut_hap_window"]) != len(r["wt_hap_window"]) + len(r["alt"]) - len(r["ref"])]
    if bad_len:
        fail(f"{len(bad_len)} rows whose mutant window length is inconsistent with the indel")

    # 4. expected VAF is a probability
    bad_vaf = [r for r in rows if not 0.0 <= float(r["expected_vaf_tumor"]) <= 1.0]
    if bad_vaf:
        fail(f"{len(bad_vaf)} rows with an expected VAF outside [0, 1]")

    # 5. VAF decreases down the clonality ladder
    med = {}
    for r in rows:
        med.setdefault(r["clonality_tier"], []).append(float(r["expected_vaf_tumor"]))
    present = [t for t in TIER_ORDER if t in med]
    medians = [statistics.median(med[t]) for t in present]
    if medians != sorted(medians, reverse=True):
        fail("median expected VAF is not monotonically decreasing across "
             + " > ".join(present) + f" (got {[round(m, 3) for m in medians]})")

    # 6. a binding tier implies a peptide, and no tier implies none
    for r in rows:
        if r["binding_tier"] in ("strong", "weak", "non") and not r["best_peptide"]:
            fail(f"{r['event_id']}: binding tier {r['binding_tier']} without a peptide")
            break
        if r["binding_tier"] == "na" and r["best_peptide"]:
            fail(f"{r['event_id']}: tier 'na' but a peptide is recorded")
            break

    # 7. the recorded tier matches the recorded rank
    for r in rows:
        if not r["best_rank_el"]:
            continue
        rank = float(r["best_rank_el"])
        want = "strong" if rank <= 0.5 else "weak" if rank <= 2.0 else "non"
        if r["binding_tier"] != want:
            fail(f"{r['event_id']}: rank {rank} labelled {r['binding_tier']}, expected {want}")
            break

    # 8. consequences that produce a neo-ORF must carry a peptide; a large gap means the peptide window
    #    is collapsing rather than the biology being uninformative
    for cons, floor in (("frameshift", 0.75), ("stop_loss", 0.5), ("inframe_insertion", 0.75)):
        sub = [r for r in rows if r["consequence"] == cons]
        if len(sub) >= 10:
            frac = sum(1 for r in sub if r["best_peptide"]) / len(sub)
            if frac < floor:
                fail(f"only {frac:.0%} of {cons} events carry a peptide (expected at least {floor:.0%}); "
                     f"the peptide window may not be overlapping the changed residues")

    # 9. a wild-type counterpart must differ from the mutant peptide and be the same length
    for r in rows:
        wt, mut = r.get("wt_peptide"), r.get("best_peptide")
        if wt and mut and (wt == mut or len(wt) != len(mut)):
            fail(f"{r['event_id']}: wild-type counterpart {wt} is not a same-length variant of {mut}")
            break

    return fails, present, medians, {"windows_checked": checked, "windows_withheld": withheld}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True)
    ap.add_argument("--reference", help="GRCh38 FASTA; reference-allele checks are skipped without it")
    a = ap.parse_args()
    rows = list(csv.DictReader(open(a.table), delimiter="\t"))
    fa = None
    if a.reference:
        import pysam
        fa = pysam.FastaFile(a.reference)
    fails, tiers, medians, counts = check(rows, fa)
    print(f"{a.table}: {len(rows)} rows")
    for t, m in zip(tiers, medians):
        print(f"  median expected VAF {t:6s} {m:.3f}")
    print(f"  haplotype windows: {counts['windows_checked']} checked, "
          f"{counts['windows_withheld']} withheld (owner decision D12)")
    if counts["windows_checked"] == 0 and counts["windows_withheld"]:
        # Not a pass. Every window in the table is withheld, so checks 2 and 3 asserted nothing at
        # all, and a run that checked nothing must not look like a run that found nothing wrong.
        print("  NOTE: every haplotype window is withheld, so the window checks asserted nothing; "
              "run this against a table built with publish_haplotype_windows enabled to exercise them")
    if fails:
        print("\nFAILED:")
        for f in fails:
            print(f"  - {f}")
        sys.exit(1)
    print("\nall checks passed")


if __name__ == "__main__":
    main()
