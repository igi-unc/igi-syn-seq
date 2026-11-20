"""Per-clone, per-haplotype derived chromosomes: the input every long-read WGS assay simulates from.

Lifted out of run_pacbio_wgs.py so the ONT WGS arm uses the same construction rather than a second
implementation of it. The logic is unchanged, including the parts that are load-bearing:

- A copy is built per (source, haplotype, copy kind) from `source_plan`, and weighted by that source's
  share of sequenced molecules, so allele fractions follow the clone model by construction.
- `plan_chromosome` returns applied AND dropped SVs. The dropped list is truth, not noise: an SV that
  could not be placed -- overlapping another, or too close to a chromosome end -- is genuinely absent from
  the reads, and a truth table that still claimed it would be wrong.
- `pre_cna` copies are realised with only pre-CNA events, which is what makes a variant that predates an
  amplification appear on every copy and one that postdates it appear on one.

run_pacbio_wgs.py still carries its own copy of this loop. It has already produced a validated 96-chromosome
release, so it was left untouched rather than refactored mid-flight; unifying the two is worth doing with an
equivalence test, the way rna_assembly was.
"""
import csv
import os

from . import mei, rearrange
from .clones import PAR_GRCH38
from .pipeline import depth_denominator, source_plan


def sv_rows(catalog_dir, dataset, chrom):
    """Designed structural variants on this chromosome, as rearrange.plan_chromosome expects them."""
    path = os.path.join(catalog_dir, f"{dataset}.svs.tsv")
    if not os.path.exists(path):
        return []
    out = []
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("chrom") != chrom or r.get("svtype") == "TRA":
                continue        # translocations need both partners; handled separately
            try:
                # `chrom` travels with the row because `mei.insertion` needs it to cut the target-site
                # duplication out of the host. Without it `host_chrom in genome.lengths` is False and the
                # TSD is silently padded with poly-A -- the element still measures its designed length, so
                # nothing downstream complains, but the duplication an MEI caller confirms the insertion
                # by is not the host sequence it is supposed to duplicate.
                out.append({"event_id": r["event_id"], "svtype": r["svtype"], "chrom": r["chrom"],
                            "start": int(r["start"]), "end": int(r["end"]),
                            "clone": r.get("clone") or "T",
                            "haplotype": int(r.get("haplotype") or 0),
                            "inserted_sequence": r.get("inserted_sequence") or ""})
            except (ValueError, KeyError):
                continue
    return out


def tra_rows(catalog_dir, dataset):
    """Every designed translocation, with both endpoints. Not filtered by chromosome.

    `sv_rows` skips TRA because `plan_chromosome` lays out one chromosome and a translocation spans two.
    They were then skipped by everything: `plan_translocation` had no caller anywhere in the repository,
    so the derived chromosomes -- and therefore both long-read libraries -- contained no trace of any
    designed translocation, while the short-read path carried them as junction contigs the whole time.

    Both endpoints are returned because both derivatives must be built, and because whether a given copy
    can carry a translocation at all depends on what else that copy carries. See
    `rearrange.plan_derivatives`.
    """
    path = os.path.join(catalog_dir, f"{dataset}.svs.tsv")
    if not os.path.exists(path):
        return []
    out = []
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("svtype") != "TRA":
                continue
            try:
                a, b = r.get("chrom"), r.get("end_chrom") or ""
                if not a or not b or a == b:
                    continue
                out.append({"event_id": r["event_id"], "chrom": a, "start": int(r["start"]),
                            "end_chrom": b, "end": int(r["end"]),
                            "clone": r.get("clone") or "T",
                            "haplotype": int(r.get("haplotype") or 0)})
            except (ValueError, KeyError):
                continue
    out.sort(key=lambda t: (t["chrom"], t["start"]))
    return out


def fusion_rows(catalog_dir, dataset, chrom):
    """Designed gene fusions as rearrangements, shaped like the SV rows the planners already take.

    `build_derived` read svs.tsv and never fusions.tsv, so every designed fusion was invisible to the
    long-read libraries: the short-read path carried them as junction contigs the whole time, the derived
    chromosomes did not, and a caller run on PacBio or ONT could not find an event the truth table
    listed. A fusion IS a rearrangement -- the catalogue says which one in `mechanism` -- so it is
    realised through the same two planners rather than down a path of its own, and the same overlap and
    chain rules apply to it as to any other rearrangement.

    Returns (intra, tras): intra-chromosomal rows on `chrom` for `plan_chromosome`, and translocation
    rows for `plan_derivatives`. A `mechanism` of "none" is a cis read-through transcript: it has no DNA
    lesion and no breakpoints in the catalogue, and is correctly absent from both. Its fusion transcript
    still reaches the RNA libraries, which is the only place a read-through is visible at all.
    """
    path = os.path.join(catalog_dir, f"{dataset}.fusions.tsv")
    if not os.path.exists(path):
        return [], []
    intra, tras = [], []
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            mech = (r.get("mechanism") or "").upper()
            if mech not in ("INV", "DUP", "DEL", "TRA"):
                continue                       # "none": a read-through, with nothing to rearrange
            try:
                c5, c3 = r["chrom_5p"], r["chrom_3p"]
                b5, b3 = int(r["breakpoint_5p"]), int(r["breakpoint_3p"])
                hap = int(r.get("haplotype") or 0)
            except (KeyError, TypeError, ValueError):
                continue
            eid, clone = r.get("event_id", ""), r.get("clone") or "T"
            if mech == "TRA":
                # A fusion translocation is reciprocal like any other, and the catalogue names the 5'
                # partner first; that is exactly the orientation tra_rows produces.
                if c5 == c3:
                    continue
                tras.append({"event_id": eid, "chrom": c5, "start": b5,
                             "end_chrom": c3, "end": b3, "clone": clone, "haplotype": hap})
                continue
            if c5 != c3 or c5 != chrom:
                continue
            start, end = (b5, b3) if b5 <= b3 else (b3, b5)
            intra.append({"event_id": eid, "svtype": mech, "chrom": c5, "start": start, "end": end,
                          "clone": clone, "haplotype": hap, "inserted_sequence": ""})
    return intra, tras


def viral_insert_rows(catalog_dir, dataset, chrom, viral_fasta):
    """Integrated viral genomes as insertion rows, so a long read can cross the host-virus boundary.

    `viral_pieces` gave the integrated virus its designed dosage, but as a contig of its own: the virus
    was present and the host was present and nothing joined them, so PacBio and ONT carried no read that
    started in human sequence and ended in viral sequence. That is the one piece of evidence an
    integration-site caller is built to find, and it was short-read only -- 2*FLANK of junction contig,
    which no long-read assay ever sees.

    An integration IS an insertion: the viral genome lands after a host base and the host resumes on the
    other side. Shaped as an INS row it goes through `plan_chromosome` and `realise` exactly as an MEI
    does, so there is one insertion mechanism rather than a second one for viruses, and `cn_slices`
    already gives a span-less insert the copy number of the segment it sits in.

    The bases are the whole viral genome in forward orientation starting at viral position 1, which is
    what `viral_junctions` already splices on the short-read side (`host[..pos] + virus[:FLANK]` and
    `virus[-FLANK:] + host[pos+1..]`). Keeping them identical is the point: the two assays must not
    disagree about where the junction is or which viral base is at it.

    Returns (rows, sequences): INS rows shaped like any other designed insertion, and
    event_id -> viral bases for `insert_sequence_factory`.
    """
    rows, seqs = [], {}
    path = os.path.join(catalog_dir, f"{dataset}.viruses.tsv")
    if not viral_fasta or not os.path.exists(viral_fasta) or not os.path.exists(path):
        return rows, seqs
    import pysam

    from .genome import normalize_bases
    ref = pysam.FastaFile(viral_fasta)
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("subclass") != "integrated" or r.get("chrom") != chrom:
                continue                      # an episome has no host coordinate: it stays a payload
            if not r.get("integration_pos"):
                continue
            acc = (r.get("accession") or "").split(".")[0]
            contig = next((c for c in ref.references if acc and acc in c), None)
            if contig is None:
                continue
            vseq = normalize_bases(ref.fetch(contig).upper())
            if not vseq:
                continue
            try:
                pos = int(r["integration_pos"])
                hap = int(r.get("haplotype") or 0)
            except (TypeError, ValueError):
                continue
            eid = r["event_id"]
            # The token carries the length `plan_chromosome` will size the segment by, and it is measured
            # from the FASTA that `insert_sequence_factory` will return, so the coordinate map and the
            # realised sequence cannot disagree about how long the virus is.
            rows.append({"event_id": eid, "svtype": "INS", "chrom": r["chrom"],
                         "start": pos, "end": pos,
                         "clone": r.get("clone") or "T", "haplotype": hap,
                         "inserted_sequence": f"<{r.get('virus') or contig}:{len(vseq)}>"})
            seqs[eid] = vseq
    return rows, seqs


def insert_sequence_factory(genome, svs, dataset, viral_seqs=None):
    """Bases for every insertion a plan can carry: mobile elements and integrated viral genomes.

    One factory rather than two, because `realise` has exactly one hook for a span-less segment and an
    event id must not be able to resolve to two different sequences depending on which builder asked.

    `svs` is every row whose insertion this plan may carry -- this chromosome's AND any partner
    chromosome's. That distinction is load-bearing: a derivative continues into its partner, so a
    partner's MEI can land inside a segment this task emits, and a factory built from one chromosome's
    rows returns "" for it while the coordinate map still reserves the element's full length. The
    sequence would then be shorter than the map says and every derived coordinate after it would be
    wrong, silently.
    """
    mei_make = mei_sequence_factory(genome, svs, dataset)
    viral = dict(viral_seqs or {})

    def make(event):
        if event in viral:
            return viral[event]
        return mei_make(event)

    return make


def mei_sequence_factory(genome, svs, dataset):
    """Bases for each designed insertion, looked up by the event id the plan carries.

    `realise` hands this an event id, not a row, so the rows are indexed here.

    Each event draws from its OWN seeded stream. That is not tidiness: a truncal insertion is carried by
    every descendant copy, and with one shared stream each copy drew a different sequence for the same
    event -- so the clones disagreed about what the truth table called a single insertion, and the reads
    supporting it never stacked. Seeding per event makes a shared site produce identical bases on every
    copy that carries it, whatever else that copy carries.
    """
    import random
    by_id = {s["event_id"]: s for s in svs if s.get("event_id")}

    def make(event):
        row = by_id.get(event)
        if not row:
            return ""
        erng = random.Random(f"{dataset}:{event}:mei")
        try:
            pos = int(row.get("start") or 0)
        except (TypeError, ValueError):
            return ""
        return mei.insertion(genome, row.get("inserted_sequence", ""), row.get("chrom", ""), pos, erng)

    return make



MIN_SLICE_BP = 20_000
# Half-width of the window that straddles a translocation junction. It has to comfortably exceed the
# longest simulated read, or the reads drawn from it still will not cross the join: ONT WGS is
# 19,117 +/- 15,530 bp, so mean + 6 sd is ~112 kb, and HiFi at 16,689 +/- 4,593 is far shorter.
JUNCTION_HALF_WINDOW = 150_000


def cn_slices(cmap, cuts_for, min_bp=MIN_SLICE_BP):
    """Cut a derived chromosome into pieces of uniform reference copy number.

    `cmap` is `rearrange.coordinate_map(segs)`: (derived_start, derived_end, chrom, ref_start, ref_end,
    strand, kind, event), 1-based inclusive. `cuts_for(chrom)` returns the 1-based reference coordinates
    where copy number can change on that chromosome, from `Clones.cn_boundaries`.

    Returns [(derived_start, derived_end, ref_chrom, ref_probe)], where `ref_probe` is a reference
    position inside the piece that `source_plan` can be asked about on `ref_chrom`.

    The chromosome travels with the slice because a derived chromosome is no longer guaranteed to be made
    of one chromosome's segments: a translocation continues into its partner, and that tail must be
    weighted by the partner's copy number at the partner's coordinates. Asking this chromosome's clone
    model about a position on another chromosome returns a plausible, wrong answer.

    Why this exists: the long-read builders evaluated `source_plan` ONCE per chromosome, at
    `chrom_len // 2`, and simulated the whole derived chromosome at that single coverage. So a copy-number
    event was represented only if it happened to span the chromosome midpoint, and none of the designed
    focal events do. PTEN_homdel, RB1_homdel and MYC_amp were absent from PacBio and ONT WGS entirely --
    not under-represented, absent -- because every base of the chromosome was given the midpoint's copy
    number. That is a stronger version of the 5 Mb window defect on the Illumina side.

    Pieces shorter than `min_bp` are folded into the previous one rather than emitted: badread needs a
    reference comfortably longer than a read, and a 2 kb slice at 30x is a rounding error against a 0.3 Mb
    event. Inserted sequence with no reference span (an MEI, a viral integration) inherits the copy number
    of the segment it sits in, which is what it would have in a real genome.
    """
    cache = {}

    def cuts(chrom):
        if chrom not in cache:
            cache[chrom] = sorted(set(cuts_for(chrom)))
        return cache[chrom]

    out = []
    for d_start, d_end, chrom, r_start, r_end, strand, _kind, _event in cmap:
        n = d_end - d_start + 1
        if _kind == "insert" or r_start is None or r_end is None or r_end < r_start:
            # no reference span: inherit the preceding piece, or probe the following segment
            if out:
                out[-1] = (out[-1][0], d_end, out[-1][2], out[-1][3])
            else:
                out.append((d_start, d_end, chrom, r_start or 1))
            continue
        lo, hi = min(r_start, r_end), max(r_start, r_end)
        inner = [c for c in cuts(chrom) if lo < c <= hi]
        marks = [lo] + inner + [hi + 1]
        for i in range(len(marks) - 1):
            a, b = marks[i], marks[i + 1] - 1
            # map the reference sub-span back onto derived coordinates, honouring strand
            off_a, off_b = a - lo, b - lo
            if strand == "-":
                off_a, off_b = hi - b, hi - a
            ds, de = d_start + off_a, d_start + off_b
            ds, de = max(d_start, ds), min(d_end, de)
            if de < ds:
                continue
            probe = (a + b) // 2
            # a short piece folds into the previous one only when that piece is on the same chromosome;
            # folding across a translocation breakpoint would hand the partner's bases this side's weight
            if out and de - ds + 1 < min_bp and out[-1][2] == chrom:
                out[-1] = (out[-1][0], de, out[-1][2], out[-1][3])
            else:
                out.append((ds, de, chrom, probe))
        assert n >= 0

    # Coalesce neighbours that would be simulated identically. `source_plan` depends only on the
    # chromosome and which inter-cut band the position falls in, so two adjacent pieces in the same band
    # of the same chromosome get the same weight and the same coverage; emitting them separately costs a
    # FASTA and a simulator invocation each and changes nothing. Without this, every segment boundary --
    # and chr5's chromothripsis region alone has 60 -- became its own slice on a chromosome that has no
    # copy-number change at all, where the builder used to emit exactly one.
    import bisect

    def band(chrom, probe):
        return bisect.bisect_right(cuts(chrom), probe)

    merged = []
    for ds, de, chrom, probe in out:
        if merged and merged[-1][2] == chrom and band(chrom, merged[-1][3]) == band(chrom, probe) \
                and merged[-1][1] + 1 == ds:
            merged[-1] = (merged[-1][0], de, chrom, merged[-1][3])
        else:
            merged.append((ds, de, chrom, probe))
    return merged


def slice_weight(env, purity, chrom, probe, tumor, src, hap, kind):
    """The weight `source_plan` gives this one (source, haplotype, copy kind) at a reference position.

    Zero -- the key absent from the plan -- means this copy does not exist there, which is what a deletion
    IS. The slice then gets no reads, and that is the signal a caller is meant to see.
    """
    for s, h, k, w in source_plan(env.clones, purity, chrom, probe, tumor=tumor):
        if (s, h, k) == (src, hap, kind):
            return w
    return 0.0


def viral_pieces(viral_fasta, catalog_dir, dataset, chrom, library, env, purity, depth, work,
                 log=print):
    """Viral genomes as extra simulation pieces for a long-read library.

    The long-read path builds from derived chromosomes and never read `viruses.tsv` at all, so PacBio
    HiFi and ONT WGS carried no viral sequence of any kind. Pinned to one chromosome task for the same
    reason the short-read path pins it: a virus has no human coordinate, so nothing else emits it once.

    This gives the EPISOMAL viral genomes their designed dosage. An integrated virus is no longer
    emitted here for a tumour library: `viral_insert_rows` puts it inside the derived chromosome as an
    insertion, so a long read crosses the host-virus boundary and the virus is sequenced at the copy
    number of the host locus that carries it. Emitting it on both paths would deliver it twice.

    A NORMAL library is different and still gets it here. It carries no somatic event, so there is no
    integration in its derived chromosome; `normal_trace_copies` is contamination-style carry-over and
    belongs on the payload path.
    """
    from .junctions import VIRAL_PAYLOAD_CHROM, viral_payloads
    if chrom != VIRAL_PAYLOAD_CHROM:
        return []
    path = os.path.join(catalog_dir, f"{dataset}.viruses.tsv")
    if not os.path.exists(path):
        return []
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    tumor = library == "tumor"
    if tumor:
        rows = [r for r in rows
                if not (r.get("subclass") == "integrated" and r.get("integration_pos")
                        and r.get("chrom"))]
    denom = depth_denominator(env.clones, purity, tumor=tumor)
    out = []
    for pl in viral_payloads(viral_fasta, rows, tumor=tumor):
        w = (purity * pl["ccf"] * pl["copies"]) if pl["tumor_weighted"] else pl["copies"]
        if w <= 0:
            continue
        tag = f"virus_{pl['slug']}"
        fa = rearrange.write_derived(os.path.join(work, f"{tag}.fa"), tag, pl["sequence"])
        cov = max(0.01, depth * w / denom)
        out.append((tag, fa, cov))
        log(f"    viral payload: {pl['desc']}, {len(pl['sequence']):,} bp at {cov:.2f}x")
    return out


def straddle_junctions(weighted, half=JUNCTION_HALF_WINDOW):
    """Insert a window that spans each translocation junction, trimming its two neighbours to pay for it.

    `build_derived` emits one FASTA per slice and simulates each independently, so no read ever crosses a
    slice boundary. `cn_slices` coalesces neighbours only when they are on the SAME chromosome, so an
    intra-chromosomal junction -- a deletion, a duplication, an inversion -- merges into one slice and is
    spanned, while a translocation junction changes chromosome and can never merge. Every translocation
    was therefore realised in the derived sequence and then covered by reads that stop dead at the join:
    the derivative was right and the library still showed a long-read caller nothing to call.

    The window takes `half` bases from each side and the neighbours give up exactly that much, so no base
    is covered twice and the depth either side is unchanged. Its weight is the LOWER of the two sides':
    the window is half one chromosome and half the other, and taking the higher would paint a spike of
    the amplified side's coverage across the partner's flank.

    `weighted` is [(derived_start, derived_end, ref_chrom, ref_probe, weight, is_junction)], in order.
    """
    out, i = [], 0
    while i < len(weighted):
        cur = weighted[i]
        nxt = weighted[i + 1] if i + 1 < len(weighted) else None
        if nxt is None or nxt[2] == cur[2]:
            out.append(cur)
            i += 1
            continue
        ds, de, c, p, w, _j = cur
        nds, nde, nc, np_, nw, _nj = nxt
        # Never consume a whole neighbour: each must keep at least one base, or the slice it stands for
        # disappears and with it the copy number that applies beyond the window. And each side has to
        # contribute a real flank -- a window that is 150 kb of one chromosome and 1 bp of the other is
        # not a junction any read can usefully cross, so leave the boundary alone and say nothing was
        # gained, rather than emit a window that only looks like a fix.
        floor = min(half, MIN_SLICE_BP)
        lw = min(half, (de - ds + 1) - 1)
        rw = min(half, (nde - nds + 1) - 1)
        if lw < floor or rw < floor:
            out.append(cur)
            i += 1
            continue
        out.append((ds, de - lw, c, p, w, False))
        out.append((de - lw + 1, nds + rw - 1, c, p, min(w, nw), True))
        # carry the trimmed neighbour forward so a chain of junctions keeps straddling
        weighted[i + 1] = (nds + rw, nde, nc, np_, nw, _nj)
        i += 1
    return out


def copies_present(clones, purity, chrom, lengths, tras=(), tumor=True):
    """Every (source, haplotype, copy kind) that exists ANYWHERE a derivative of `chrom` reaches.

    This was enumerated once, at `chrom_len // 2`, "only to discover WHICH copies exist on this
    chromosome". That assumes a copy existing somewhere on the chromosome also exists at its midpoint,
    and a copy-number change breaks the assumption -- which is the whole point of the chromosomes this
    runs on.

    It is the other half of the defect `cn_slices` was written for. That one made the WEIGHTS per slice
    instead of per chromosome; this one is that the copy LIST was still taken at the midpoint, so a copy
    that exists only inside a focal event was never built at all and its slice weight had nothing to
    apply to. Measured on the designed catalogs:

        ds-01 chr8:126,500,001-128,500,000  MYC_amp      2.000 of 9.000 delivered  (VAF x4.500)
        ds-01 chr7:55,000,001-55,300,000    EGFR_amp     2.000 of 3.680             (VAF x1.840)
        ds-01 chr5:1-48,800,000             5q p-arm     1.300 of 2.000             (VAF x1.538)
        ds-01 chr13:1-17,700,000, chr16:1-36,800,000                                (VAF x1.538)
        ds-02 chr10:1-39,800,000            10q p-arm    2.000 of 2.900             (VAF x1.450)
        ds-02 chr5:1-48,800,000             5q p-arm     2.450 of 2.900             (VAF x1.184)

    So ds-01's MYC amplification reached PacBio and ONT at 2/9 of its designed depth -- an amplification
    delivered at baseline coverage is not an amplification -- and every p-arm site on those chromosomes
    had its allele fractions inflated by the copy its denominator was missing.

    Enumerating over every copy-number band costs one `source_plan` call per band. A copy that exists in
    one band and not another still gets zero weight where it does not exist, because `slice_weight` asks
    `source_plan` per slice: that is the mechanism that makes a deletion a deletion, and it is unchanged.

    Partner chromosomes are included because a derivative continues into them, so a copy may exist only
    in a partner's tail and still have to be built here.
    """
    reach = [chrom] + sorted({x for t in tras for x in (t.get("chrom"), t.get("end_chrom"))}
                             - {chrom, None})
    seen, out = set(), []
    for c in reach:
        if c not in lengths:
            continue
        cuts = ([b for b in clones.cn_boundaries(c) if 1 < b <= lengths[c]] if tumor else [])
        marks = [1] + sorted(cuts) + [lengths[c] + 1]
        for i in range(len(marks) - 1):
            probe = (marks[i] + marks[i + 1] - 1) // 2
            for src, hap, kind, _w in source_plan(clones, purity, c, probe, tumor=tumor):
                if (src, hap, kind) not in seen:
                    seen.add((src, hap, kind))
                    out.append((src, hap, kind))
    return out


def build_derived(env, dcfg, dataset, chrom, library, catalog_dir, events, depth, rng, work,
                  log=print, viral_fasta=None):
    """Write one FASTA per derived chromosome copy. Returns [(tag, fasta_path, coverage)] and plan rows."""
    purity = dcfg["purity"]
    chrom_len = env.genome.lengths[chrom]
    tumor = library == "tumor"
    # tumor first: the denominator depends on it. A normal library is diploid and is normalised by 2.0
    # whatever the tumour's ploidy -- see depth_denominator. This is the ONT WGS and HiFi path.
    denom = depth_denominator(env.clones, purity, tumor=tumor)
    svs = sv_rows(catalog_dir, dataset, chrom) if tumor else []
    tras = tra_rows(catalog_dir, dataset) if tumor else []
    # Fusions are rearrangements too, and were reaching neither planner. They join the same
    # pools so that one overlap rule and one chain rule decide the whole copy: a fusion that
    # collides with an SV is dropped by `_usable` exactly as two SVs would be, rather than
    # both being laid out and the sequence contradicting the truth table.
    fus_intra, fus_tras = fusion_rows(catalog_dir, dataset, chrom) if tumor else ([], [])
    svs = svs + fus_intra
    tras = tras + fus_tras
    # An integrated virus is an insertion on its host chromosome, so it joins the same pool and is laid
    # out by the same planner. A NORMAL library carries no somatic event and therefore no integration;
    # its trace copies stay on the payload path in `viral_pieces`.
    vir_ins, vir_seqs = (viral_insert_rows(catalog_dir, dataset, chrom, viral_fasta)
                         if tumor else ([], {}))
    svs = svs + vir_ins
    pieces, plan_rows = [], []
    # Every row whose insertion any plan built here may carry, this chromosome's and its partners'.
    # See `insert_sequence_factory` for why a partner's rows have to be in it.
    ins_rows = list(svs)

    def cuts_for(c):
        """Coordinates on `c` where this library's copy number can change.

        A normal library is flat with respect to the TUMOUR's copy number, which is why this used to
        return nothing for it. It is NOT flat with respect to the individual's own: a male's chrX goes
        from two copies inside a pseudoautosomal region to one outside it. Without those cuts the whole
        chromosome takes the weight of a single probe at its midpoint, so the normal long-read chrX
        would be at half depth across its PARs -- while the short-read normal, which asks `source_plan`
        per window, has them right. Two arms of one dataset disagreeing about the same bases is the
        thing this repository keeps paying for.
        """
        if not tumor:
            pars = PAR_GRCH38.get(c, ())
            if not pars or env.clones.base_at(c, pars[0][0], germline=True) == \
                    env.clones.base_at(c, pars[0][1] + 1, germline=True):
                return []
            edges = [b for s, e in pars for b in (int(s), int(e) + 1)]
            return [b for b in edges if 1 < b <= env.genome.lengths[c]]
        return [b for b in env.clones.cn_boundaries(c) if 1 < b <= env.genome.lengths[c]]

    for src, hap, kind in copies_present(
            env.clones, purity, chrom, env.genome.lengths, tras, tumor=tumor):
        clone = "T" if (src == "NORMAL" or kind == "pre_cna") else src
        pre_only = kind == "pre_cna"
        # A NORMAL copy carries NO somatic event. `clone` above is "T" for it -- the normal cell has no
        # clone of its own and the germline is the same on every copy -- and handing that clone the full
        # event set gave every normal long-read library every truncal SNV and indel in the catalog. The
        # measured cost: pooled alt fraction 0.50 at truncal sites in all four long-read normals, where
        # the design says 0, and tumour VAFs inflated to 0.50 against a designed 0.336 because the
        # normal-cell fraction of the tumour library carried them too. ClairS recalled 0 of ~2,000
        # truncal events on HiFi and ONT in both datasets as a result.
        #
        # The structural events in this same loop were already guarded (`if src != "NORMAL" else []`),
        # which is why Severus still found 47 of 50 truncal SVs and only the small variants were wrong.
        # The short-read path has had `use = [] if src == "NORMAL" else evs` since it was written
        # (pipeline.py), and rna.py guards too; this was the one path that did not.
        use_events = {} if src == "NORMAL" else events
        mine = ([s for s in svs
                 if s["haplotype"] == hap and env.clones.is_descendant(clone, s["clone"])]
                if src != "NORMAL" else [])
        segs, applied, dropped = rearrange.plan_chromosome(chrom, chrom_len, mine)
        if dropped:
            log(f"    {src} hap{hap} {kind}: {len(dropped)} SV(s) not placeable")
        # A translocation belongs to the copy that carries it, and only to the copy that carries
        # everything -- a pre-CNA copy predates it, exactly as it does for a junction contig on the
        # short-read path, where `kind != "all"` is excluded.
        my_tras = [t for t in tras
                   if t["haplotype"] == hap and env.clones.is_descendant(clone, t["clone"])] \
            if (not pre_only and src != "NORMAL") else []
        skipped = []
        if my_tras:
            # Every chromosome this copy's translocations reach, each planned with its OWN
            # intra-chromosomal rearrangements. The superseded single-translocation path appended the
            # partner's tail as bare reference, so a deletion or inversion living in that tail vanished
            # from this derivative while the partner's own task still emitted it -- the two tasks
            # disagreed about the same bases. Planning the partner here costs one pass over its SV rows.
            plans = {chrom: segs}
            for c in sorted({x for t in my_tras for x in (t["chrom"], t["end_chrom"])} - {chrom}):
                if c not in env.genome.lengths:
                    continue
                # The partner's pool must be the SAME pool its own task would build. It was
                # `sv_rows` alone, so a fusion or an integration living on the partner vanished from
                # whichever derivative carried that piece while the partner's own task still emitted
                # it -- the two tasks disagreed about the same bases. ds-02 lost FUS-0005 (chr9) and
                # FUS-0014 (chr6) exactly this way.
                c_fus, _c_tras = fusion_rows(catalog_dir, dataset, c)
                c_vir, c_vseqs = viral_insert_rows(catalog_dir, dataset, c, viral_fasta)
                vir_seqs.update(c_vseqs)
                c_all = sv_rows(catalog_dir, dataset, c) + c_fus + c_vir
                ins_rows.extend(c_all)
                c_svs = [v for v in c_all
                         if v["haplotype"] == hap and env.clones.is_descendant(clone, v["clone"])]
                plans[c], _ca, _cd = rearrange.plan_chromosome(c, env.genome.lengths[c], c_svs)
            ders, skipped = rearrange.plan_derivatives(plans, my_tras, env.genome.lengths)
            # Exactly one derivative begins on each involved chromosome, so this task emits one and only
            # one, and between all the tasks every base of every involved chromosome appears once.
            if chrom in ders:
                segs, tra_events = ders[chrom]
                applied.extend(tra_events)
                shown = " -> ".join(f"{x.chrom}:{x.start:,}-{x.end:,}" for x in segs[:6])
                log(f"    {src} hap{hap} {kind}: der({chrom}) = {shown}"
                    f"{' ...' if len(segs) > 6 else ''} "
                    f"({len(tra_events)} junction(s): {', '.join(tra_events) or 'none'})")
        for eid in skipped:
            log(f"    {src} hap{hap} {kind}: {eid} is not representable on this copy and is not "
                f"placed in the derived chromosome")
        seq = rearrange.realise(env.genome, env.germline, use_events, env.clones, clone, hap, segs,
                                mei_sequence=insert_sequence_factory(env.genome, ins_rows,
                                                                     dataset, vir_seqs),
                                only_pre_cna=pre_only)
        if len(seq) < 10_000:
            continue
        tag = f"{src}_hap{hap}_{kind}"
        cmap = rearrange.coordinate_map(segs)
        cmap_path = rearrange.write_coordinate_map(
            os.path.join(work, f"{tag}.coordmap.tsv"),
            [(r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7]) for r in cmap])
        # Sliced for BOTH libraries now: see `cuts_for` for why a normal is not flat on a male's chrX.
        # On every other chromosome `cuts_for` returns nothing for a normal, `cn_slices` coalesces the
        # whole thing back into one slice, and the result is what it always was.
        slices = cn_slices(cmap, cuts_for)
        # The coordinate map is built from the PLAN, so its coordinates span reference lengths, while
        # `seq` is the realised sequence and carries this haplotype's germline indels -- tens of
        # kilobases of net difference over a chromosome. Without this the last slice stops where the
        # plan said the chromosome ended and the realised tail beyond it is never simulated. The normal
        # path used to pass `len(seq)` directly and so was exact; now that it is sliced like the tumour,
        # it has to stay exact.
        if slices:
            last = slices[-1]
            if last[1] < len(seq):
                slices[-1] = (last[0], len(seq)) + tuple(last[2:])
        # Weight first, then straddle: a junction window is half one chromosome and half the other, and
        # only `slice_weight` can say what each side is worth.
        weighted = [(ds, de, c, p, slice_weight(env, purity, c, p, tumor, src, hap, kind), False)
                    for ds, de, c, p in slices]
        slices = straddle_junctions(weighted)
        sub_rows, n_emitted, n_empty = [], 0, 0
        for si, (ds, de, s_chrom, probe, w, is_jx) in enumerate(slices):
            if w <= 0:
                # this copy is absent here: a deletion, and the absence of reads is the point
                n_empty += 1
                sub_rows.append({"slice": si, "derived_start": ds, "derived_end": de,
                                 "ref_chrom": s_chrom, "ref_probe": probe,
                                 "weight": 0.0, "coverage": 0.0, "junction": is_jx})
                continue
            piece_seq = seq[ds - 1:de]
            if len(piece_seq) < 10_000:
                continue
            stag = tag if len(slices) == 1 else f"{tag}_s{si:03d}"
            fa = rearrange.write_derived(os.path.join(work, f"{stag}.fa"),
                                         f"{chrom}_{stag}", piece_seq)
            cov = max(0.01, depth * w / denom)
            pieces.append((stag, fa, cov))
            n_emitted += 1
            sub_rows.append({"slice": si, "derived_start": ds, "derived_end": de,
                             "ref_chrom": s_chrom, "ref_probe": probe, "junction": is_jx,
                             "weight": round(w, 5), "coverage": round(cov, 4),
                             "length": len(piece_seq), "fasta": fa})
        plan_rows.append({"source": src, "haplotype": hap, "copy_kind": kind,
                          "derived_length": len(seq), "reference_length": chrom_len,
                          "segments": len(segs), "svs_applied": applied,
                          "svs_offered": [s["event_id"] for s in mine],
                          "translocations_offered": [t["event_id"] for t in my_tras],
                          "translocations_skipped": list(skipped),
                          "svs_dropped": [(d[-1].get("event_id") if isinstance(d, tuple) else str(d))
                                          for d in dropped],
                          "coordinate_map": cmap_path, "cn_slices": sub_rows})
        covs = [r["coverage"] for r in sub_rows if r["coverage"]]
        log(f"    {tag}: {len(segs)} segments, derived {len(seq):,} bp "
            f"(reference {chrom_len:,}), {len(applied)}/{len(mine)} SVs applied; "
            f"{len(slices)} cn slice(s), {n_emitted} simulated, {n_empty} with no copies, "
            f"coverage {min(covs) if covs else 0:.3f}-{max(covs) if covs else 0:.3f}x")
    return pieces, plan_rows
