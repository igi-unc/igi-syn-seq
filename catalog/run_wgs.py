#!/usr/bin/env python3
"""Illumina short-read whole-genome library for one dataset, one library, one chromosome.

    python3 run_wgs.py --design design.yaml --paths paths.yaml --dataset IGI-SYN-SEQ-01 \
        --chrom chr8 --library tumor --depth 30 --out DIR --work DIR

This is the exome path without the capture step. `WesBuilder` already rebuilds each interval on every
clone and haplotype that retains it, applies germline and somatic edits in reference coordinates, weights
depth by absolute copy number, replaces an interval with a junction contig where a rearrangement sits, and
names reads uniquely across chromosomes. None of that is capture-specific, so WGS reuses it and differs in
three ways:

  * intervals are fixed windows tiling the whole chromosome rather than bait regions, so there is no
    on-target or off-target distinction and no flanking bands;
  * the GC model is flat. The measured curve is *capture efficiency*, fitted from how much sequence the
    baits pulled down at each GC, and applying it to WGS would impose a bias that has no cause here. Real
    WGS does carry a milder PCR-driven GC bias, which this does not model; that is recorded as a known
    limitation rather than approximated with the wrong curve;
  * depth is uniform across the genome, so the copy-number signal is the only thing modulating it.

Windows are 5 Mb so a chromosome is never held in memory twice; the builder fetches and edits per window.
"""
import argparse, json, os, subprocess, sys, time

import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from igi_catalog.designer import build_env
from igi_catalog.genome_build import read_events
from igi_catalog.junctions import (VIRAL_PAYLOAD_CHROM, fusion_junctions, sv_junctions,
                                   viral_junctions, viral_payloads)
from igi_catalog.pipeline import GcBias, WesBuilder, quality_model, write_record_map
from igi_catalog.readnames import NAME_SPACE_STRIDE, shuffle_and_rename

WINDOW = 5_000_000
ORDINAL = {f"chr{i}": i for i in range(1, 23)}
ORDINAL.update({"chrX": 23, "chrY": 24, "chrM": 25})


def whole_chromosome(chrom, length, window=WINDOW, clones=None):
    """Windows tiling a chromosome, 1-based inclusive, never straddling a copy-number boundary.

    The windows exist so one `source_plan` call can stand for a few megabases of reads. That is only
    sound if copy number is constant across the window, and with plain 5 Mb tiles it was not: the plan was
    evaluated at `(start + end) // 2`, so a focal event was represented only when the midpoint happened to
    fall inside it. It almost never did. Measured on the delivered libraries, PTEN_homdel (0.40 Mb) and
    RB1_homdel (0.30 Mb) were entirely absent -- acceptance saw a depth ratio of 1.0 and 1.03 against an
    expected 0.30 and 0.379 -- and MYC_amp (2.00 Mb) was invisible for the same reason. A 0.3 Mb event has
    a 6 % chance of containing the midpoint of the window it lands in, so this was not bad luck.

    Splitting at the boundaries makes every window copy-number-uniform, which is the property the midpoint
    shortcut assumed all along. It costs more windows only near events: a chromosome with four CNAs gains
    at most eight.
    """
    cuts = sorted({1, length + 1} | {c for c in (clones.cn_boundaries(chrom) if clones else ())
                                     if 1 < c <= length})
    out = []
    for i in range(len(cuts) - 1):
        seg_start, seg_end = cuts[i], cuts[i + 1] - 1
        pos = seg_start
        while pos <= seg_end:
            out.append((pos, min(seg_end, pos + window - 1)))
            pos += window
    return {chrom: out}


def rows(path):
    import csv
    if not os.path.exists(path):
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", required=True)
    ap.add_argument("--paths", required=True)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--library", choices=["tumor", "normal"], required=True)
    ap.add_argument("--depth", type=float, required=True)
    ap.add_argument("--catalog", required=True)
    ap.add_argument("--background", default=None)
    ap.add_argument("--extra-events", nargs="*", default=[])
    ap.add_argument("--out", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--max-intervals", type=int, default=None)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()

    design = yaml.safe_load(open(a.design))
    paths = yaml.safe_load(open(a.paths))
    env = build_env(paths, design, a.dataset)
    purity = design["datasets"][a.dataset]["purity"]
    tables = [t for t in ([a.catalog, a.background] + list(a.extra_events)) if t and os.path.exists(t)]
    events = read_events(*tables)
    print(f"  somatic tables applied: {', '.join(os.path.basename(t) for t in tables)}", flush=True)

    length = env.genome.lengths[a.chrom]
    windows = whole_chromosome(a.chrom, length, clones=env.clones)
    work = os.path.join(a.work, f"{a.dataset}_{a.chrom}_{a.library}_wgs")
    os.makedirs(work, exist_ok=True)
    os.makedirs(a.out, exist_ok=True)

    t0 = time.time()
    # a flat GC model: the measured curve is capture efficiency and does not apply without baits
    wb = WesBuilder(env, events, purity, work, gc_bias=GcBias(None))
    wb.record_prefix = f"{ORDINAL.get(a.chrom, 0):02d}"
    cat_dir = os.path.dirname(a.catalog)
    if a.library == "tumor":
        jn = (sv_junctions(env.genome, rows(os.path.join(cat_dir, f"{a.dataset}.svs.tsv")))
              + fusion_junctions(env.genome, rows(os.path.join(cat_dir, f"{a.dataset}.fusions.tsv")))
              + viral_junctions(env.genome, paths.get("viral_fasta"),
                                rows(os.path.join(cat_dir, f"{a.dataset}.viruses.tsv"))))
        jn = [j for j in jn if j.get("chrom") == a.chrom or j.get("end_chrom") == a.chrom]
        wb.index_junctions(jn)
        print(f"  {len(jn)} junction contigs on {a.chrom}", flush=True)

    sources, n_iv = wb.write_source_fastas(windows, tumor=(a.library == "tumor"),
                                           max_intervals=a.max_intervals)
    # The viral genomes themselves. Pinned to one chromosome task: a virus has no human coordinate, so
    # nothing else would select it exactly once and all 24 tasks would each emit a full copy. This is the
    # WGS path only -- an integration site is off-capture by design in the exome (class_presence.py, D8).
    # It runs for the normal library too, which carries `normal_trace_copies` rather than nothing.
    if a.chrom == VIRAL_PAYLOAD_CHROM:
        vp = viral_payloads(paths.get("viral_fasta"),
                            rows(os.path.join(cat_dir, f"{a.dataset}.viruses.tsv")),
                            tumor=(a.library == "tumor"))
        sources.update(wb.write_viral_sources(vp))
        for pl in vp:
            print(f"  viral payload: {pl['desc']}, {len(pl['sequence']):,} bp", flush=True)
        if not vp:
            print("  no viral payload for this library", flush=True)
    print(f"[{a.dataset} {a.chrom} {a.library} WGS] {n_iv} windows of {WINDOW // 10**6} Mb, "
          f"{len(sources)} sources, {time.time() - t0:.0f}s", flush=True)

    qual = quality_model(paths)
    print(f"  quality model: {qual}", flush=True)
    pieces = wb.simulate(sources, paths["art_cmd"], a.depth,
                         f"{a.dataset}_{a.chrom}_{a.library}_wgs", seed=a.seed, qual=qual)
    print(f"  ART done in {time.time() - t0:.0f}s", flush=True)

    r1 = os.path.join(a.out, f"{a.dataset}_{a.chrom}_{a.library}_wgs_R1.fastq.gz")
    r2 = os.path.join(a.out, f"{a.dataset}_{a.chrom}_{a.library}_wgs_R2.fastq.gz")
    rmap = os.path.join(a.out, f"{a.dataset}_{a.chrom}_{a.library}_wgs_readmap.tsv.gz")
    recmap = os.path.join(a.out, f"{a.dataset}_{a.chrom}_{a.library}_wgs_records.tsv.gz")
    cat1, cat2 = os.path.join(work, "all_1.fq"), os.path.join(work, "all_2.fq")
    for idx, out in ((0, cat1), (1, cat2)):
        with open(out, "w") as fh:
            subprocess.run(["cat"] + [p[idx] for p in pieces if os.path.exists(p[idx])],
                           stdout=fh, check=True)
    # the WGS name space must not collide with the exome's: the exome uses ordinal x stride, so WGS is
    # offset by a further half-stride, which keeps both inside the flowcell's coordinate range
    offset = ORDINAL.get(a.chrom, 0) * NAME_SPACE_STRIDE + NAME_SPACE_STRIDE // 2
    n_reads = shuffle_and_rename(cat1, cat2, r1, r2, rmap, work, seed=a.seed, index_offset=offset)
    write_record_map(wb.record_map, recmap)
    # The junction truth file was missing from this builder while run_wes.py wrote one, so the WGS junction
    # check -- which is the STRONGER of the two, requiring every designed breakpoint on the chromosome to be
    # placed -- had nothing to read and could not run at all.
    # Written unconditionally-or-removed, never "only when there is something to write". A chromosome
    # whose junction set becomes EMPTY after a design change leaves the previous run's file sitting in
    # the output directory, and nothing downstream can tell it apart from a current one. The delivered
    # release-20261012 ds-02 exome carries two such files, {chr11,chr16}_tumor_junctions.tsv, dated
    # 2026-10-09 among 244 files from 2026-10-13: they name SV-0032 on chr11 when that event is on
    # chr15 in the catalog the rest of the arm was built from. The merged junctions table -- which
    # acceptance's check_classes_present reads as the record of what was PLACED -- therefore mixes two
    # catalog generations. Removing is used rather than writing a header-only file so that a fresh
    # build's output set is unchanged.
    if wb.junctions_used:
        jpath = os.path.join(a.out, f"{a.dataset}_{a.chrom}_{a.library}_wgs_junctions.tsv")
        with open(jpath, "w") as fh:
            fh.write("event_id\tchrom\tinterval_start\tinterval_end\tclone\thaplotype\n")
            for row in wb.junctions_used:
                fh.write("\t".join(str(x) for x in row) + "\n")
        print(f"  {len(wb.junctions_used)} junctions placed -> {os.path.basename(jpath)}", flush=True)
    else:
        jpath = os.path.join(a.out, f"{a.dataset}_{a.chrom}_{a.library}_wgs_junctions.tsv")
        if os.path.exists(jpath):
            os.remove(jpath)
            print(f"  no junctions on this chromosome; removed stale {os.path.basename(jpath)}", flush=True)
    for f in (cat1, cat2):
        if os.path.exists(f):
            os.remove(f)
    # The seed is recorded so a checker cannot be told a different one; see the note in run_wes.py.
    meta = {"dataset": a.dataset, "chrom": a.chrom, "library": a.library, "assay": "WGS",
            "seed": a.seed,
            "depth": a.depth, "window_bp": WINDOW, "windows": n_iv,
            "gc_bias": "flat (the measured curve is capture efficiency)",
            "quality_model": qual, "pairs_written": n_reads,
            "r1": r1, "r2": r2, "read_map": rmap, "record_map": recmap,
            "runtime_s": round(time.time() - t0)}
    with open(os.path.join(a.out, f"{a.dataset}_{a.chrom}_{a.library}_wgs.json"), "w") as fh:
        json.dump(meta, fh, indent=2)
    for p in pieces:
        for f in p[:2]:
            if os.path.exists(f):
                os.remove(f)
    print(f"  {n_reads:,} pairs -> {r1} ({os.path.getsize(r1) / 1e6:.0f} MB)", flush=True)


if __name__ == "__main__":
    main()
