"""Assemble the per-clone, per-haplotype transcript records that every RNA assay is built from.

This was inline in `run_rna.py`. Kinnex bulk, Kinnex single cell and the ONT RNA assays need exactly the
same record set -- the same reference transcripts, the same designed fusions, ERVs, splice isoforms,
cancer-testis antigens and expressed viruses, reconciled the same way -- so it lives here and each driver
calls it rather than keeping its own copy that would drift.

What a record is: one transcript, on one clone, on one haplotype, with that clone's and haplotype's germline
and somatic edits applied, plus an `abundance`. Everything downstream differs only in how abundance is
turned into reads: short-read RNA spends it as coverage, and the long-read assays spend it as a molecule
count.
"""
import csv
import os

from .genome import normalize_bases
from .rna import NMD_RETAINED_FRACTION, RnaBuilder
from .transcriptome import TranscriptomeBuilder
from . import fusion_core


def load_rows(path):
    if not os.path.exists(path):
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _viral_cds(gff_path, accession):
    """(gene, start1, end1, strand) for every annotated CDS of one viral accession."""
    import re
    out = []
    if not gff_path or not os.path.exists(gff_path):
        return out
    acc = accession.split(".")[0]
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS" or acc not in f[0]:
                continue
            attrs = f[8]
            m = re.search(r"Parent=([^;.]+)", attrs) or re.search(r"product=([^;]+)", attrs)
            gene = (m.group(1) if m else "CDS").replace("%20", "_")
            try:
                out.append((gene, int(f[3]), int(f[4]), f[6] or "+"))
            except ValueError:
                continue
    return out


def _host_chimera(env, v, genome, cds, tpm_share):
    """The host-virus chimeric transcript for one integrated virus, or None.

    Host sequence immediately 5' of the integration site joined to the viral early region, which is the
    chimera this integration geometry supports and the one design section 6.2 names. See
    `junctions.CHIMERA_HOST_FLANK` for why the junction is on that side.

    Emitted as its own record rather than folded into the per-CDS ones, because a chimeric-read caller
    looks for reads that cross the join and nothing else in the RNA libraries provided one.
    """
    from .junctions import CHIMERA_HOST_FLANK, chimeric_viral_end
    chrom, pos = v.get("chrom"), v.get("integration_pos")
    if not chrom or not pos or chrom not in env.genome.lengths:
        return None
    try:
        pos = int(pos)
    except (TypeError, ValueError):
        return None
    start = max(1, pos - CHIMERA_HOST_FLANK + 1)
    host = env.genome.seq(chrom, start - 1, pos)
    end = chimeric_viral_end(cds, len(genome))
    seq = normalize_bases((host + genome[:end]).upper())
    if len(seq) < 300:
        return None
    return {"id": f"{v['event_id']}|{v['virus']}|host_chimera@{chrom}:{pos}",
            "source": "virus_host_chimera", "gene": f"{v['virus']}_HOST_CHIMERA",
            "sequence": seq, "tpm": tpm_share,
            "clone": v.get("clone", "T"), "hap": int(v.get("haplotype") or 0),
            "chrom": chrom, "pos": pos,
            # A locus of its own: the chimera is extra transcript, not a share of a host gene's budget.
            "reconcile": "add",
            # Confined to the haplotype the integration sits on, exactly as the DNA insertion is.
            "in_normal": False, "normal_tpm": 0.0,
            "host_flank_bp": len(host), "viral_bp": end}


def viral_records(paths, viruses, env):
    """Expressed viral TRANSCRIPTS, one per annotated CDS, taken from the viral reference.

    This used to emit the whole viral genome as a single "transcript" -- HPV16 7,905 bp, EBV 171,823 bp.
    Bulk and single-cell draw from the same record set, but the single-cell size-selection curve is built
    around ~1 kb 10x cDNA and returns 0 above its range, so every viral molecule was discarded before it
    became a read: ds-01's single-cell long-read libraries carried no HPV16 or EBV at all while the ONT
    bulk library from the same design held 1,572 HPV16 reads. The single-cell lane was right -- it was
    rejecting an object that was never shaped like a transcript.

    Widening the size curve would have been the wrong fix, because it would admit a 171 kb molecule into
    a 10x library, which no real run produces. Emitting the annotated CDS features instead gives both
    lanes viral content at realistic lengths: HPV16 E6 is 477 bp and E7 297 bp, well inside the window.

    The designed TPM is split across a virus's CDS features rather than inflated, so total viral
    expression is unchanged and only its shape differs. That split is uniform, which is a simplification:
    in a real integrated HPV the early genes dominate and the late ones are largely silent.
    """
    out = []
    fa = paths.get("viral_fasta")
    gff = paths.get("viral_cds_gff")
    if not fa or not os.path.exists(fa):
        return out
    import pysam
    from .genome import revcomp
    ref = pysam.FastaFile(fa)
    for v in viruses:
        if str(v.get("expressed", "")).lower() in ("", "false", "none"):
            continue
        acc = v.get("accession", "")
        key = next((r for r in ref.references if acc.split(".")[0] in r), None)
        if key is None:
            continue
        genome = normalize_bases(ref.fetch(key).upper())
        tpm = 80.0 if v.get("expressed") == "True" else 8.0
        trace = float(v.get("normal_trace_copies") or 0)
        cds = _viral_cds(gff, acc)
        # An integrated virus spends part of its budget on the host-virus chimera rather than adding to
        # it, so total viral expression is unchanged and only its shape differs.
        chimera = None
        if v.get("subclass") == "integrated" and v.get("integration_pos"):
            from .junctions import CHIMERA_TPM_FRACTION
            chimera = _host_chimera(env, v, genome, cds, tpm * CHIMERA_TPM_FRACTION)
            if chimera is not None:
                out.append(chimera)
                tpm *= (1.0 - CHIMERA_TPM_FRACTION)
                print(f"  [viral] {v['virus']} host chimera at {v['chrom']}:{v['integration_pos']}: "
                      f"{chimera['host_flank_bp']} bp host + {chimera['viral_bp']} bp virus "
                      f"at {chimera['tpm']:.1f} TPM", flush=True)
        if not cds:
            # No annotation for this accession: fall back to the genome rather than emitting nothing,
            # and say so, because a silent empty result here is how the original defect read.
            print(f"  [viral] no CDS annotation for {acc}; falling back to the whole genome "
                  f"({len(genome):,} bp) -- single-cell size selection will drop it", flush=True)
            cds = [(v.get("virus", "genome"), 1, len(genome), "+")]
        share = tpm / len(cds)
        for gene, start1, end1, strand in cds:
            seq = genome[start1 - 1:end1]
            if strand == "-":
                seq = revcomp(seq)
            if len(seq) < 100:
                continue
            # EBV's internal repeat carries BWRF1 eight times, and a couple of genes are annotated as
            # two CDS blocks, so the gene name alone is not unique. The start coordinate makes the record
            # id unique without hiding that these are genuinely separate copies.
            out.append({"id": f"{v['event_id']}|{v['virus']}|{gene}@{start1}", "source": "virus",
                        "gene": f"{v['virus']}_{gene}", "sequence": seq, "tpm": share,
                        "clone": v.get("clone", "T"), "hap": 0,
                        "in_normal": bool(trace > 0),
                        "normal_tpm": (0.5 / len(cds)) if trace > 0 else 0.0})
    return out



def cta_records(expressed, env):
    """Cancer-testis antigen transcripts at their designed expression tier."""
    tier_tpm = {"T0": 0.0, "T1": 1.5, "T10": 15.0, "T100": 120.0, "T1000": 600.0}
    out = []
    for e in expressed:
        if e.get("class") != "cta":
            continue
        t = env.tx.get(e.get("transcript", ""))
        if t is None:
            continue
        tpm = tier_tpm.get(e.get("target_expression_tier", "T10"), 15.0)
        if tpm <= 0:
            continue
        # the transcript is passed through rather than a fixed sequence, so the builder can apply this
        # clone and haplotype's germline and somatic edits: a CTA built from bare reference exons would
        # carry none of the variants designed into it
        out.append({"id": f"{e['event_id']}|{e['gene']}", "source": "cta", "gene": e["gene"],
                    "transcript": t, "tpm": tpm,
                    "clone": e.get("clone", "T"), "hap": int(e.get("haplotype", 0) or 0),
                    # de-repression is epigenetic and acts on both alleles, so a CTA is expressed from
                    # both haplotypes; emitting it from one made every germline het inside it homozygous
                    "haplotypes": [0, 1], "chrom": t.chrom, "pos": (t.start + t.end) // 2,
                    "reconcile": "replace",
                    "normal_gene_tpm": float(e.get("normal_tissue_tpm_p95") or 0)})
    return out


def assemble(env, ds_cfg, paths, catalog_dir, dataset, chroms, weights, events,
             min_tpm=0.01, max_genes=None, log=print, design_doc=None):
    """Build the RnaBuilder for one dataset and return it with all records in place.

    `events` is the parsed somatic event table (from `genome_build.read_events`); `weights` the clone
    weights from `simulate.clone_weights`. Both are passed in rather than derived here so a caller that
    already has them does not build them twice.
    """
    snv_rows = load_rows(os.path.join(catalog_dir, f"{dataset}.snv_indel.tsv"))
    fusions = load_rows(os.path.join(catalog_dir, f"{dataset}.fusions.tsv"))
    expressed = load_rows(os.path.join(catalog_dir, f"{dataset}.expressed.tsv"))
    viruses = load_rows(os.path.join(catalog_dir, f"{dataset}.viruses.tsv"))
    # THE SV TABLE, which this function did not load until 2026-11-30. A DEL that removes three exons
    # of an expressed gene changed the DNA and left the gene's transcript untouched, so none of the
    # ~100 designed coding SVs per dataset had any RNA consequence at all and the structural-variant
    # RNA lane had nothing to find. Reported by the LENS structural-variant reviewer as the one item
    # blocking their whole lane.
    svs = load_rows(os.path.join(catalog_dir, f"{dataset}.svs.tsv"))

    # Every gene the single-cell cell-type profiles name is kept regardless of the bulk floor, in the
    # bulk libraries too: one record set feeds every assay, so a gene dropped here is dropped for all of
    # them, and a marker's defining property is that it is near zero in a bulk tumour.
    try:
        from .molecules import CellTypeProfiles
        marker_genes = set()
        for folds in CellTypeProfiles().folds.values():
            marker_genes.update(folds)
    except (OSError, ValueError) as exc:
        log(f"  [cell types] no marker panel available ({exc}); bulk floor applies to every gene")
        marker_genes = set()

    # The cancer-testis list and the pan-normal 95th percentile, for the NORMAL-fraction cap in
    # RnaBuilder. Both already exist as inputs -- the designer uses the same two files to pick the 15
    # designed CTAs and to record their normal-tissue level -- so this adds no new resource, and the
    # cap cannot disagree with `reconcile: replace` because it is the same number.
    cta_genes, pan_normal = set(), {}
    try:
        from .expressed_classes import load_gene_list, load_pan_normal
        if paths.get("cta_gene_list"):
            cta_genes = set(load_gene_list(paths["cta_gene_list"]))
        if paths.get("pan_normal_quant"):
            pan_normal = load_pan_normal(paths["pan_normal_quant"])
    except (OSError, ValueError) as exc:
        log(f"  [cta] no cancer-testis cap available ({exc}); CTAs will run at the bulk tumour "
            f"baseline in NORMAL cells, which overstates them")
        cta_genes, pan_normal = set(), {}
    if cta_genes and not pan_normal:
        # A cap of zero everywhere is not a safe default: it would delete the low normal expression
        # PRAME and HORMAD1 genuinely have. Better to leave the records alone and say so.
        log("  [cta] cancer-testis list loaded but no pan-normal quant; cap NOT applied")
        cta_genes = set()

    expr_normal = getattr(env, "expr_normal", None)
    if expr_normal is None:
        log("  [expression] NO matched-normal baseline configured; the normal fraction and every "
            "non-tumour cell will carry the TUMOUR cohort's expression profile")
    else:
        log(f"  [expression] matched-normal baseline: {len(expr_normal.tx_tpm):,} transcripts, "
            f"{expr_normal.total_tpm:,.0f} TPM total")
    # Nonsense-mediated decay, read from the design so the number is declared in one place. The
    # designer has labelled every truncating variant `nmd: sensitive`/`escape` since the catalog
    # existed; until 2026-11-26 nothing consumed the label and a frameshift's mutant RNA came out at
    # the abundance of a wild-type transcript. See rna.NMD_RETAINED_FRACTION.
    nmd_retained = float(((design_doc or {}).get("rna") or {}).get(
        "nmd_retained_fraction", NMD_RETAINED_FRACTION))
    log(f"  [nmd] NMD-sensitive truncations retain {nmd_retained:.2f} of their transcripts")
    rb = RnaBuilder(env, ds_cfg, weights, min_tpm=min_tpm, keep_genes=marker_genes,
                    cta_genes=cta_genes, pan_normal=pan_normal, expr_normal=expr_normal,
                    nmd_retained=nmd_retained)
    rb.index_events(snv_rows)

    # every transcript of an expressed gene, not just one per gene
    # Every gene type the annotation was built with, rather than a second list that can drift from it.
    # It used to name protein_coding and lncRNA here as well, so widening the annotation alone would
    # have changed nothing.
    tx = [t for t in env.tx.values() if t.chrom in chroms and t.exons]
    if max_genes:
        tx = tx[:max_genes]
    rb.add_transcripts(tx, events)
    log(f"[{dataset}] {len(tx)} transcripts considered -> {len(rb.records)} records")
    if cta_genes:
        log(f"  [cta] {rb.cta_capped} cancer-testis transcripts capped to the pan-normal 95th "
            f"percentile in the NORMAL fraction ({len(cta_genes)} genes on the list)")

    tb = TranscriptomeBuilder(env, dataset, env.clones, env.expr)
    for f in fusions:
        if f.get("chrom_5p") in chroms:
            tb.add_fusion_transcript(f, fusion_core)
    n_sv = 0
    for s_ev in svs:
        if s_ev.get("chrom") in chroms and (s_ev.get("transcript") or ""):
            n_sv += tb.add_sv_transcript(s_ev) is not None
    log(f"  [sv] {n_sv} rearranged transcripts from {len(svs)} designed structural variants")
    for e in expressed:
        if e.get("chrom") not in chroms:
            continue
        if e["class"] == "erv":
            tb.add_erv_transcript(e)
        elif e["class"] == "splice":
            tb.add_splice_isoform(e)
    designed = [dict(r) for r in tb.records]
    designed += cta_records(expressed, env)
    designed += viral_records(paths, viruses, env)
    rb.add_designed(designed, events)
    rb.reconcile_designed(log=log)
    log(f"  designed classes: {len(designed)} source transcripts -> {len(rb.records)} total records")
    return rb
