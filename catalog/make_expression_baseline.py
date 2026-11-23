#!/usr/bin/env python3
"""Build the tumour and matched-normal transcript expression baselines from one source.

WHY THIS EXISTS. Until 2026-11-20 there was ONE expression baseline -- a bulk TCGA-BRCA basal
cohort -- and `RnaBuilder` handed it to every clone, NORMAL included. The NORMAL records are the
(1 - purity) fraction of the RNA libraries and every non-tumour cell of the single-cell arms, so the
tumour microenvironment was being described by a tumour cohort's profile. A cancer-testis antigen
reached a fibroblast at a tumour cell's level: measured on the matched normals this script now
builds, MAGEA3 runs 477x higher in tumour than normal and CTAG1B 125x, and the CTA set as a whole
312 TPM against 62.

So the normal cohort is built HERE, beside the tumour one, by one function from one matrix with one
transform -- because a normal baseline quantified differently from the tumour baseline would put a
pipeline artefact inside every tumour-versus-normal difference this dataset exists to be ground
truth for.

The shipped `resources/tcga_brca_basal.transcript_tpm.tsv.gz` reproduces from this script EXACTLY:
over all 197,044 transcripts, with its own 191-sample list, median_tpm, mean_tpm, q90_tpm and
frac_expressed_gt1 all match to the published precision. Its provenance was recorded only as "UCSC
Xena Toil recompute" with the job left in scratch (build-reference section 20); that gap is now
closed by a command rather than by a note.

The transform is log2(TPM + 0.001) -> TPM, reconstructed that way each of the 304 sample columns
sums to 1,000,000 TPM (min 999,995, max 1,000,022). Note what that check CANNOT catch: every column
of a TPM matrix sums to a million, so it is satisfied just as well by the wrong columns. An
off-by-one in the column arithmetic passed it, produced a "normal" cohort of neighbouring samples
showing MKI67 at 1.04x tumour, and cost most of a day. `_subset` therefore reads back the header it
actually cut and compares it to the samples asked for, which is the only check that distinguishes
the right columns from plausible ones.

Sample selection is by the TCGA barcode's sample-type field -- 01 primary tumour, 11 solid tissue
normal -- NOT by `Subtype_mRNA`. The PAM50 call "Normal" means normal-LIKE and those are tumours;
of the 113 adjacent normals here, 101 carry it and 12 read LumA.

    python3 catalog/make_expression_baseline.py \\
        --xena $DATASETS/ucsc_xena/tcga_Kallisto_tpm \\
        --subtypes $DATASETS/TCGA/tcga_subtypes_syn8402849/tcga_subtypes_syn8402849.csv \\
        --out catalog/resources
"""
import argparse
import csv
import gzip
import os
import shutil
import statistics
import subprocess
import sys
import tempfile

LOG_OFFSET = 0.001          # Xena stores log2(TPM + 0.001)
COHORT = "BRCA"


def barcode_type(sample_id):
    """The TCGA sample-type code: field 4 of the barcode, '01' tumour, '11' solid tissue normal."""
    f = sample_id.split("-")
    return f[3][:2] if len(f) > 3 else ""


def short_id(sample_id):
    """The 4-field form the Xena column headers use, e.g. TCGA-E2-A158-11."""
    return "-".join(sample_id.split("-")[:4])[:15]


def select_samples(subtypes_csv, cohort=COHORT, tumor_subtype="Basal"):
    """-> (tumour ids, normal ids), both sorted and deduplicated."""
    tumor, normal = set(), set()
    with open(subtypes_csv) as fh:
        for r in csv.DictReader(fh):
            if (r.get("cancer.type") or "").upper() != cohort:
                continue
            sid = r.get("pan.samplesID") or ""
            code = barcode_type(sid)
            # PRIMARY tumours only. The shipped 191-sample list had taken every basal-like BRCA
            # sample whatever its type, which swept in one metastasis (TCGA-BH-A18V-06). A met is
            # not what these datasets model, and one sample in 191 changes nothing measurable, but
            # a cohort whose definition is "01" is one that can be stated in a sentence.
            if code == "01" and (r.get("Subtype_mRNA") or "") == tumor_subtype:
                tumor.add(short_id(sid))
            elif code == "11":
                normal.add(short_id(sid))
    return sorted(tumor), sorted(normal)


def _subset(xena, columns, expect, dest):
    """Cut the wanted columns out of the 16 GB matrix, and prove the right ones came out.

    `cut` is used rather than splitting in Python: the matrix is ~197,000 rows of 10,535 fields, and
    str.split on every one of them is two billion operations for 304 wanted values.

    `expect` is the sample id that must appear at each output position. Every column of a TPM matrix
    sums to 1,000,000, so an off-by-one in the column arithmetic produces a cohort of neighbouring
    samples that passes every total-based sanity check there is. Only the header can tell.
    """
    spec = ",".join(str(c) for c in columns)
    with open(dest, "wb") as out:
        subprocess.run(["cut", "-f", spec, xena], stdout=out, check=True)
    with open(dest) as fh:
        got = fh.readline().rstrip("\n").split("\t")
    if got != expect:
        bad = [(i, e, g) for i, (e, g) in enumerate(zip(expect, got)) if e != g]
        raise SystemExit(
            f"cut returned the wrong columns: {len(bad)} of {len(expect)} mismatch, "
            f"first at position {bad[0][0]} (wanted {bad[0][1]}, got {bad[0][2]})")


def summarise(values):
    """The five published statistics for one transcript."""
    n = len(values)
    q90 = sorted(values)[min(n - 1, int(0.9 * n))]
    return (statistics.median(values), sum(values) / n, q90,
            sum(1 for v in values if v > 1.0) / n)


def build(xena, subtypes, outdir, log=print):
    tumor_ids, normal_ids = select_samples(subtypes)
    log(f"{COHORT}: {len(tumor_ids)} basal-like primary tumours, {len(normal_ids)} solid-tissue normals")

    header = subprocess.run(["head", "-1", xena], capture_output=True, text=True, check=True)
    cols = header.stdout.rstrip("\n").split("\t")
    # +2, NOT +1. cols[0] is the transcript id, so the sample at cols[1] is FILE COLUMN 2, and `cut`
    # counts from 1. Using +1 here selects the column one to the LEFT of every sample -- a whole
    # cohort of arbitrary neighbours, which still sums to 1,000,000 per column and still looks like
    # real data. It cost most of 2026-11-20: a "normal" baseline that showed MKI67 at 1.04x tumour,
    # and a false conclusion that the shipped tumour baseline could not be reproduced from this
    # matrix. _subset below now verifies the header it actually cut, which is the check that turns
    # this class of mistake into an immediate error instead of a plausible number.
    index = {s: i + 2 for i, s in enumerate(cols[1:])}
    if len(index) != len(cols) - 1:
        raise SystemExit("the matrix has duplicate sample columns; refusing to guess which to use")

    groups = {}
    for name, ids in (("tumor", tumor_ids), ("normal", normal_ids)):
        have = [s for s in ids if s in index]
        missing = [s for s in ids if s not in index]
        if missing:
            log(f"  {name}: {len(missing)} of {len(ids)} not in the matrix "
                f"(e.g. {', '.join(missing[:3])})")
        if not have:
            raise SystemExit(f"no {name} samples found in the matrix")
        groups[name] = have
        log(f"  {name}: {len(have)} samples used")

    wanted = sorted({1} | {index[s] for g in groups.values() for s in g})
    at = {c: i for i, c in enumerate(wanted)}
    pos = {name: [at[index[s]] for s in ids] for name, ids in groups.items()}

    tmp = tempfile.mkdtemp(prefix="igi_expr_")
    try:
        sub = os.path.join(tmp, "subset.tsv")
        log(f"  extracting {len(wanted)} columns from {xena}")
        _subset(xena, wanted, [cols[c - 1] for c in wanted], sub)

        out = {name: [] for name in groups}
        totals = {name: 0.0 for name in groups}
        n_tx = 0
        with open(sub) as fh:
            fh.readline()
            for line in fh:
                f = line.rstrip("\n").split("\t")
                tid = f[0]
                # One conversion per row, shared by both cohorts.
                tpm = [max(0.0, 2.0 ** float(v) - LOG_OFFSET) for v in f[1:]]
                for name, idxs in pos.items():
                    vals = [tpm[i - 1] for i in idxs]        # -1: tpm excludes the id column
                    med, mean, q90, frac = summarise(vals)
                    totals[name] += mean
                    out[name].append((tid, len(vals), med, mean, q90, frac))
                n_tx += 1
        log(f"  {n_tx} transcripts")

        for name, rows in out.items():
            stem = f"tcga_brca_{'basal' if name == 'tumor' else 'normal'}"
            tsv = os.path.join(outdir, f"{stem}.transcript_tpm.tsv.gz")
            tmp_tsv = tsv + ".tmp"
            with gzip.open(tmp_tsv, "wt") as fh:
                w = csv.writer(fh, delimiter="\t", lineterminator="\n")
                w.writerow(["transcript_id", "n_samples", "median_tpm", "mean_tpm",
                            "q90_tpm", "frac_expressed_gt1"])
                for tid, n, med, mean, q90, frac in rows:
                    w.writerow([tid, n, f"{med:.4f}", f"{mean:.4f}",
                                f"{q90:.4f}", f"{frac:.3f}"])
            os.replace(tmp_tsv, tsv)
            with open(os.path.join(outdir, f"{stem}.samples.txt"), "w") as fh:
                fh.write("\n".join(groups[name]) + "\n")
            # A TPM profile sums to 1,000,000 and the mean is the only summary that preserves it
            # across samples. If this total is not a million, the transform or the source is wrong
            # and every expression tier built on it would be wrong with it.
            log(f"  wrote {tsv}: {len(rows)} transcripts, mean column sums to {totals[name]:,.0f}")
            if abs(totals[name] - 1e6) > 2000:
                raise SystemExit(f"{stem}: mean column sums to {totals[name]:,.0f}, not 1,000,000; "
                                 f"the transform or the source is wrong")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--xena", required=True, help="UCSC Xena Toil tcga_Kallisto_tpm matrix")
    ap.add_argument("--subtypes", required=True, help="PanCanAtlas subtypes CSV (syn8402849)")
    ap.add_argument("--out", required=True, help="directory for the baselines and sample lists")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    build(a.xena, a.subtypes, a.out)


if __name__ == "__main__":
    sys.exit(main())
