#!/usr/bin/env python3
"""Score (peptide, allele) pairs with MHCflurry. Runs INSIDE the MHCflurry container.

Reads a TSV of `peptide<TAB>allele` and writes `peptide<TAB>allele<TAB>affinity_nM`.

Why a second predictor at all: the catalog's binding tiers come from netMHCpan alone, so a pipeline
that uses a different predictor is scored against truth that its predictor never agreed with. Where
the two disagree the dataset could not say so, and the disagreement was discovered by whoever ran it
rather than measured. `predictor_concordance` in the designed tables now records it per event.

Why the models are named explicitly: MHCflurry 2.1.1 looks for its downloads under release `2.2.0`,
and the bundle on this filesystem is `2.0.0`, which has no `models_class1_pan` directory at all --
that is the "older layout the image does not load" recorded as a known limitation until 2026-11-26.
The bundle is loadable; it just carries one more directory level (`.../models_class1_presentation/
models`) than `Class1AffinityPredictor.load()` assumes, and naming that path directly is the whole
fix. Nothing is downloaded and the container is unchanged.
"""
import argparse
import csv
import os
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", required=True,
                    help="MHCflurry presentation-model directory (the one holding affinity_predictor/)")
    ap.add_argument("--input", required=True, help="TSV: peptide<TAB>allele, no header")
    ap.add_argument("--output", required=True, help="TSV: peptide<TAB>allele<TAB>affinity_nM")
    a = ap.parse_args()

    pairs = []
    with open(a.input) as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) >= 2 and row[0] and row[1]:
                pairs.append((row[0].strip(), row[1].strip()))
    if not pairs:
        open(a.output, "w").close()
        return 0

    sub = os.path.join(a.models, "affinity_predictor")
    models = sub if os.path.isdir(sub) else a.models
    from mhcflurry import Class1AffinityPredictor
    predictor = Class1AffinityPredictor.load(models)

    peptides = [p for p, _ in pairs]
    alleles = [al for _, al in pairs]
    # Parallel lists: one affinity per (peptide, allele) pair, which is what a per-allele comparison
    # against netMHCpan's -BA affinity needs. `predict` over an allele LIST would instead return one
    # best-allele value per peptide and silently collapse the comparison.
    values = predictor.predict(peptides=peptides, alleles=alleles)

    tmp = a.output + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        for (pep, allele), v in zip(pairs, values):
            w.writerow([pep, allele, f"{float(v):.4f}"])
    os.replace(tmp, a.output)
    return 0


if __name__ == "__main__":
    sys.exit(main())
