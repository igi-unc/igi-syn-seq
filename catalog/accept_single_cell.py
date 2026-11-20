#!/usr/bin/env python3
"""Acceptance for the single-cell arms: does a truth cell type actually express its own markers.

    python3 accept_single_cell.py --dataset IGI-SYN-SEQ-01 \
        --cells <ds>_full_cells.tsv --molecules <ds>_full_gex_molecules.tsv.gz \
        --transcripts <ds>_full_gex_transcripts.tsv --report report.json

WHY THIS EXISTS. Every single-cell assay drew from ONE abundance table -- the bulk tumour profile --
scaled only by clone copy number and per-cell UMI yield, so all eleven truth cell types had the same
expression. Measured on the delivered 20261102 10x GEX, a CD8 T cell carried EPCAM at 4.5 and KRT8 at
5.8 per 10k UMI, the same as a tumour cell, with CD3E at 0.2; SingleR gave every truth type the same
Epithelial/Tissue_stem/Fibroblast mix. Design section 9 claimed immune and stromal profiles that did
not exist, and nothing compared the two for eight weeks.

It went unseen because tumour and normal DO separate in that data -- by copy number, which is a
different axis -- so every check that asked whether the single-cell libraries carried clone structure
passed. This asks the question those could not: does a barcode's cell TYPE mean anything in the reads.

INDEPENDENT MARKERS. The panel below is written here rather than read from
`resources/cell_type_profiles.json`, deliberately. A check that reads its subject's own configuration
tests that a file was loaded, not that the right thing is in it; these are the canonical markers a
human would name, so an error in the resource fails this check instead of propagating through it.
"""
import argparse
import csv
import gzip
import json
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from acceptance import Report  # noqa: E402

# Markers a type must show, and the types it is NOT required to beat because they share the lineage.
# A CD8 T cell is not expected to out-express CD3E against a CD4 T cell; it is expected to out-express
# it against a fibroblast.
CANONICAL = {
    "tumor":       (["EPCAM", "KRT8", "KRT18"], set()),
    "CD8_T":       (["CD3E", "CD8A"], {"CD4_T", "Treg", "NK"}),
    "CD4_T":       (["CD3E", "IL7R"], {"CD8_T", "Treg", "NK"}),
    "Treg":        (["FOXP3", "IL2RA"], {"CD4_T", "CD8_T"}),
    "B":           (["MS4A1", "CD79A"], {"plasma"}),
    "plasma":      (["MZB1", "JCHAIN"], {"B"}),
    "macrophage":  (["CD68", "C1QA"], {"DC"}),
    "DC":          (["CD1C", "FCER1A"], {"macrophage"}),
    "CAF":         (["COL1A1", "DCN"], {"endothelial"}),
    "endothelial": (["PECAM1", "VWF"], {"CAF"}),
    "NK":          (["NKG7", "KLRF1"], {"CD8_T", "CD4_T", "Treg"}),
}
MIN_ENRICHMENT = 3.0        # fold, against the strongest type outside the marker's own lineage
MIN_CELLS = 20              # a type with fewer cells than this is reported, not asserted


def load_cells(path):
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["barcode"]] = r.get("cell_type", "")
    return out


def load_genes(path):
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("rec"):
                out[r["rec"]] = r.get("gene", "")
    return out


def count_umis(molecules, barcode_type, rec_gene):
    """UMI counts per (cell_type, gene), deduplicating reads to molecules.

    Deduplication compares against the PREVIOUS row only, not a set of every key seen. The builder
    writes all reads of one molecule consecutively -- `run_tenx_gex.py` loops
    `for bc, u, rec in mols: for _ in range(reads_for_molecule(...))` and ART preserves record order
    within a chunk -- so consecutive comparison is exact here and costs no memory. A full-depth library
    is about 35 million molecules over 140 million reads, and holding every key would cost several
    gigabytes to answer a question that is a ratio either way: a molecule counted twice would inflate
    both sides of every enrichment equally.
    """
    per_type = defaultdict(Counter)
    cells_seen = defaultdict(set)
    prev = None
    op = gzip.open if molecules.endswith(".gz") else open
    with op(molecules, "rt") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            bc, umi, rec = r.get("barcode"), r.get("umi"), r.get("record")
            if not bc or rec is None:
                continue
            key = (bc, umi, rec)
            if key == prev:
                continue            # a PCR duplicate: the UMIs exist exactly so this is one molecule
            prev = key
            ct = barcode_type.get(bc)
            if not ct:
                continue
            gene = rec_gene.get(rec)
            if not gene:
                continue
            per_type[ct][gene] += 1
            cells_seen[ct].add(bc)
    return per_type, {k: len(v) for k, v in cells_seen.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--cells", required=True)
    ap.add_argument("--molecules", required=True)
    ap.add_argument("--transcripts", required=True)
    ap.add_argument("--report", required=True)
    a = ap.parse_args()
    rep = Report()

    for label, p in (("cells", a.cells), ("molecules", a.molecules), ("transcripts", a.transcripts)):
        if not os.path.exists(p):
            rep.add(f"single-cell {label} table", False, f"{p} does not exist")
            rep.write(a.report)
            sys.exit(1)

    barcode_type = load_cells(a.cells)
    rec_gene = load_genes(a.transcripts)
    per_type, n_cells = count_umis(a.molecules, barcode_type, rec_gene)
    if not per_type:
        rep.add("single-cell expression by cell type", False,
                "no molecule resolved to both a cell type and a gene")
        rep.write(a.report)
        sys.exit(2)

    totals = {ct: sum(c.values()) for ct, c in per_type.items()}
    per10k = {ct: {g: 1e4 * v / totals[ct] for g, v in c.items()}
              for ct, c in per_type.items() if totals[ct]}

    # A marker that is zero in EVERY cell type is not a failed enrichment: the gene is not in this
    # library's chromosome set. The chr1to6 subset is the case -- CD3E, MS4A1, COL1A1 and PECAM1 are
    # all on chr11 or chr17 -- and failing it there would make the check unusable on half the release.
    absent = {g for g in {m for ms, _k in CANONICAL.values() for m in ms}
              if not any(per10k[ct].get(g, 0.0) > 0 for ct in per10k)}

    nums, failures, thin = {}, [], []
    for ct, (markers, kin) in sorted(CANONICAL.items()):
        if ct not in per10k:
            thin.append(f"{ct} absent from the roster")
            continue
        others = [o for o in per10k if o != ct and o not in kin]
        row = {"cells": n_cells.get(ct, 0), "umis": totals.get(ct, 0), "markers": {}}
        for g in markers:
            if g in absent:
                row["markers"][g] = {"not_in_library": True,
                                     "note": "zero in every cell type: the gene is outside this "
                                             "library's chromosome set, so there is nothing to test"}
                continue
            mine = per10k[ct].get(g, 0.0)
            rival, rival_ct = 0.0, ""
            for o in others:
                v = per10k[o].get(g, 0.0)
                if v > rival:
                    rival, rival_ct = v, o
            fold = (mine / rival) if rival > 0 else (float("inf") if mine > 0 else 0.0)
            ok = mine > 0 and fold >= MIN_ENRICHMENT
            row["markers"][g] = {
                "per_10k": round(mine, 3),
                "strongest_unrelated": round(rival, 3), "strongest_unrelated_type": rival_ct,
                "fold": (None if fold == float("inf") else round(fold, 2)),
                "pass": bool(ok)}
            if n_cells.get(ct, 0) < MIN_CELLS:
                continue
            if not ok:
                failures.append(f"{ct}/{g} {mine:.2f} vs {rival:.2f} in {rival_ct or 'none'}")
        nums[ct] = row
    if thin:
        nums["_not_asserted"] = thin
    if absent:
        nums["_absent_from_this_library"] = sorted(absent)
    # Every marker being absent means the join failed, not that the library is clean.
    measurable = [g for ms, _k in CANONICAL.values() for g in ms if g not in absent]
    if not measurable:
        rep.add("single-cell marker genes resolve", False,
                "no canonical marker resolved to a gene in any cell type; the molecule map and the "
                "transcript manifest are probably from different builds")

    rep.add("cell-type markers are enriched in their own type", not failures,
            (f"{len(CANONICAL)} cell type(s) over {sum(totals.values()):,} molecules, "
             f"minimum {MIN_ENRICHMENT}x against the strongest unrelated type"
             + (f"; FAILED: {', '.join(failures)}" if failures else "")), nums)

    # The epithelial program must be OFF in non-epithelial cells, which is the specific thing the
    # delivered libraries got wrong: immune cells carried EPCAM and KRT8 at tumour level.
    bad = []
    tumour_epcam = per10k.get("tumor", {}).get("EPCAM", 0.0)
    for ct in (per10k if tumour_epcam else ()):
        if ct == "tumor":
            continue
        v = per10k[ct].get("EPCAM", 0.0)
        if tumour_epcam and v > 0.1 * tumour_epcam:
            bad.append(f"{ct} EPCAM {v:.2f} against tumour {tumour_epcam:.2f}")
    rep.add("the epithelial program is off outside tumour cells", not bad,
            ("EPCAM is absent from this library's chromosome set; nothing to test"
             if not tumour_epcam else
             (f"tumour EPCAM {tumour_epcam:.2f} per 10k; every other type under a tenth of it"
              if not bad else "; ".join(bad))),
            {"tumor_EPCAM_per_10k": round(tumour_epcam, 3),
             "other_types": {ct: round(per10k[ct].get("EPCAM", 0.0), 3)
                             for ct in sorted(per10k) if ct != "tumor"}})

    rep.write(a.report)
    if rep.failed():
        print(f"\n{len(rep.failed())} check(s) failed", flush=True)
        sys.exit(1)
    print(f"\nall {len(rep.checks)} checks passed", flush=True)


if __name__ == "__main__":
    main()
