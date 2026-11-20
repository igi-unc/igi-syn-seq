"""Regression tests for truth classes that were described but not present in the reads.

Each of these exists because the catalog promised something the libraries did not contain, and nothing
in the suite asked. They are cheap, need no cluster and no data, and run either as
`python3 catalog/tests/test_absent_classes.py` or under pytest.

  * translocations  -- had no caller anywhere in the repository, and `sv_rows` skips
                       TRA, so 8 designed translocations per dataset reached the short-read libraries as
                       junction contigs and the long-read libraries not at all.
  * episomes        -- a viral episome has no human coordinate, so `viral_junctions` put the viral contig
                       in `chrom`; both the per-task junction filter and `junctions_in`, which is keyed by
                       (human chromosome, clone, haplotype), then looked for it under a chromosome that is
                       never queried. EBV at 5 copies/cell measured 0.07 % breadth in delivered ds-02.
  * integrated body -- an integration emitted only its two host junctions, so 1.2 kb of a 7.9 kb HPV16
                       genome reached the reads and E6/E7 had no coverage at any depth.
"""
import os
import sys
import tempfile

try:
    import pytest
except ImportError:
    pytest = None

CATALOG = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CATALOG)

from igi_catalog import rearrange                                      # noqa: E402
from igi_catalog.derived import (cn_slices, fusion_rows, insert_sequence_factory,  # noqa: E402
                                 straddle_junctions, sv_rows, viral_insert_rows)
from igi_catalog.rearrange import plan_chromosome  # noqa: E402
from igi_catalog.junctions import viral_payloads, FLANK                # noqa: E402

Segment = rearrange.Segment


# --- translocations -------------------------------------------------------------------------------

def _covers_each_base_once(ders, lengths, involved):
    """Every base of every involved chromosome appears in exactly one derivative, exactly once.

    This is the invariant that lets each chromosome's task emit the derivative beginning on it without
    any task knowing what the others emitted. Break it and bases are either built twice (over-covered in
    the library) or lost (silently absent from a release that still lists the event in its truth table).

    Checked by tiling intervals, not by walking bases: these are real chromosome lengths.
    """
    spans = {c: [] for c in involved}
    for _start, (segs, _ev) in ders.items():
        for sg in segs:
            if sg.kind in ("dup", "insert"):
                continue          # a duplicate is meant to appear twice; an insert spans no reference
            if sg.chrom in spans:
                spans[sg.chrom].append((sg.start, sg.end))
    bad = []
    for c in involved:
        cursor = 1
        for lo, hi in sorted(spans[c]):
            if lo != cursor:
                bad.append((c, cursor, lo))       # a gap (lo > cursor) or an overlap (lo < cursor)
                break
            cursor = hi + 1
        else:
            if cursor != lengths[c] + 1:
                bad.append((c, cursor, lengths[c] + 1))
    return bad


def test_both_partners_claim_the_same_translocation():
    """Each chromosome builds the derivative that starts with itself, so both get built.

    Returning only the events whose catalogued `chrom` matched built der(A) and never der(B): B's task
    still produced an intact B, so B's tail was emitted twice and A's was lost.
    """
    lengths = {"chr1": 1000, "chr18": 800}
    tra = [{"event_id": "EV1", "chrom": "chr1", "start": 400,
            "end_chrom": "chr18", "end": 300, "clone": "T", "haplotype": 0}]
    ders, skipped = rearrange.plan_derivatives({}, tra, lengths)
    assert skipped == []
    assert [(x.chrom, x.start, x.end) for x in ders["chr1"][0]] == [("chr1", 1, 400), ("chr18", 301, 800)]
    assert [(x.chrom, x.start, x.end) for x in ders["chr18"][0]] == [("chr18", 1, 300), ("chr1", 401, 1000)]
    assert _covers_each_base_once(ders, lengths, ["chr1", "chr18"]) == []


def test_chained_translocations_are_built_not_skipped():
    """Two translocations meeting on one chromosome of one copy make a chain, and a chain is buildable.

    `placeable_tra` refused this: it placed a translocation only when BOTH its chromosomes carried
    exactly one on the copy, so ds-02's three-way chain on chr17 hap0 produced no derivative at all.
    Refusing was right while the planner could not represent a chain, but it also made the set of placed
    translocations depend on what ELSE the copy carried -- so adding any new translocation (a gene
    fusion, say) silently un-placed the ones it now collided with. The chain is now laid out properly.
    """
    lengths = {"chr17": 50_000_000, "chr8": 140_000_000, "chr7": 10_000_000}
    tras = [{"event_id": "EV1", "chrom": "chr17", "start": 2_416_216,
             "end_chrom": "chr8", "end": 133_969_364, "clone": "T", "haplotype": 0},
            {"event_id": "EV2", "chrom": "chr17", "start": 41_895_180,
             "end_chrom": "chr7", "end": 7_496_665, "clone": "T", "haplotype": 0}]
    ders, skipped = rearrange.plan_derivatives({}, tras, lengths)
    assert skipped == []
    assert sorted(ders) == ["chr17", "chr7", "chr8"], "one derivative begins on each involved chromosome"
    # chr17 is cut twice, so its middle piece belongs to neither end's derivative but to chr8's
    assert [(x.chrom, x.start, x.end) for x in ders["chr8"][0]] == [
        ("chr8", 1, 133_969_364), ("chr17", 2_416_217, 41_895_180), ("chr7", 7_496_666, 10_000_000)]
    assert _covers_each_base_once(ders, lengths, ["chr17", "chr8", "chr7"]) == []


def test_an_unrelated_translocation_on_the_same_copy_still_places():
    lengths = {"chr17": 50_000_000, "chr8": 140_000_000,
               "chr7": 10_000_000, "chr1": 250_000_000, "chr2": 240_000_000}
    tras = [{"event_id": "EV1", "chrom": "chr17", "start": 100_000,
             "end_chrom": "chr8", "end": 200_000, "clone": "T", "haplotype": 0},
            {"event_id": "EV2", "chrom": "chr17", "start": 300_000,
             "end_chrom": "chr7", "end": 400_000, "clone": "T", "haplotype": 0},
            {"event_id": "EV3", "chrom": "chr1", "start": 500_000,
             "end_chrom": "chr2", "end": 600_000, "clone": "T", "haplotype": 0}]
    ders, skipped = rearrange.plan_derivatives({}, tras, lengths)
    assert skipped == []
    assert ders["chr1"][1] == ["EV3"] and ders["chr2"][1] == ["EV3"]
    assert _covers_each_base_once(ders, lengths, list(lengths)) == []


def test_two_junctions_at_one_position_are_refused():
    """One base cannot be the last of two different pieces, so the second junction is not representable."""
    lengths = {"chr1": 1_000_000, "chr2": 900_000, "chr8": 800_000}
    tras = [{"event_id": "EVa", "chrom": "chr1", "start": 400_000,
             "end_chrom": "chr2", "end": 300_000, "clone": "T", "haplotype": 0},
            {"event_id": "EVb", "chrom": "chr1", "start": 400_000,
             "end_chrom": "chr8", "end": 100_000, "clone": "T", "haplotype": 0}]
    ders, skipped = rearrange.plan_derivatives({}, tras, lengths)
    assert skipped == ["EVb"]
    assert _covers_each_base_once(ders, lengths, ["chr1", "chr2"]) == []


def test_a_breakpoint_inside_a_rearranged_segment_is_refused():
    """Cutting a duplicate, an inversion or an inserted element would contradict the event that made it."""
    lengths = {"chr1": 100_000, "chr2": 80_000}
    segs, _a, _d = rearrange.plan_chromosome("chr1", 100_000, [
        {"event_id": "INV1", "svtype": "INV", "start": 30_000, "end": 60_000,
         "clone": "T", "haplotype": 0, "inserted_sequence": ""}])
    inside = [{"event_id": "EVc", "chrom": "chr1", "start": 45_000,
               "end_chrom": "chr2", "end": 30_000, "clone": "T", "haplotype": 0}]
    ders, skipped = rearrange.plan_derivatives({"chr1": segs}, inside, lengths)
    assert skipped == ["EVc"] and ders == {}
    # outside it, the translocation places AND the inversion survives into the derivative
    outside = [{"event_id": "EVd", "chrom": "chr1", "start": 75_000,
                "end_chrom": "chr2", "end": 30_000, "clone": "T", "haplotype": 0}]
    ders, skipped = rearrange.plan_derivatives({"chr1": segs}, outside, lengths)
    assert skipped == []
    assert any(x.kind == "inv" for x in ders["chr1"][0])


def test_the_partner_tail_carries_the_partners_own_rearrangements():
    """A deletion living in the partner's tail must be absent from this derivative too.

    `plan_with_translocation` appended the partner tail as bare reference, so an SV there vanished from
    der(A) while the partner's own task still emitted it in der(B): the two tasks disagreed about the
    same bases.
    """
    lengths = {"chr1": 100_000, "chr2": 80_000}
    p1, _a, _d = rearrange.plan_chromosome("chr1", 100_000, [])
    p2, _a, _d = rearrange.plan_chromosome("chr2", 80_000, [
        {"event_id": "DEL2", "svtype": "DEL", "start": 50_000, "end": 55_000,
         "clone": "T", "haplotype": 0, "inserted_sequence": ""}])
    tras = [{"event_id": "EVd", "chrom": "chr1", "start": 75_000,
             "end_chrom": "chr2", "end": 30_000, "clone": "T", "haplotype": 0}]
    ders, _s = rearrange.plan_derivatives({"chr1": p1, "chr2": p2}, tras, lengths)
    tail = [(x.start, x.end) for x in ders["chr1"][0] if x.chrom == "chr2"]
    assert tail == [(30_001, 49_999), (55_001, 80_000)], "the deleted span must not reappear here"


# --- reads that cross a translocation junction ----------------------------------------------------

def test_a_translocation_junction_gets_a_window_that_spans_it():
    """Without this, no simulated read crosses the join and the translocation is uncallable.

    `build_derived` emits one FASTA per slice and simulates each on its own, and `cn_slices` never
    coalesces across a chromosome change, so a translocation junction was always a slice boundary: the
    derivative was correct and every read stopped dead at the join.
    """
    weighted = [(1, 1_000_000, "chr22", 500_000, 0.9, False),
                (1_000_001, 2_000_000, "chr9", 1_500_000, 0.4, False)]
    out = straddle_junctions(list(weighted), half=150_000)
    assert len(out) == 3, "a window is inserted between the two slices"
    left, mid, right = out
    assert (left[0], left[1]) == (1, 850_000)
    assert (mid[0], mid[1]) == (850_001, 1_150_000), "150 kb from each side"
    assert (right[0], right[1]) == (1_150_001, 2_000_000)
    assert mid[5] is True and left[5] is False and right[5] is False
    # the window straddles the join, so it is half of each chromosome
    assert mid[1] - mid[0] + 1 == 300_000


def test_the_junction_window_takes_the_lower_of_the_two_weights():
    """Half the window is the partner's sequence; the amplified side's depth must not bleed across it."""
    amp = [(1, 1_000_000, "chr8", 500_000, 11.0, False),
           (1_000_001, 2_000_000, "chr9", 1_500_000, 1.0, False)]
    out = straddle_junctions(list(amp), half=150_000)
    assert out[1][4] == 1.0, "a 150 kb spike of 11x across the partner's flank is the bug being avoided"
    # and the other way round, so it is not just "take the right-hand side"
    rev = [(1, 1_000_000, "chr9", 500_000, 1.0, False),
           (1_000_001, 2_000_000, "chr8", 1_500_000, 11.0, False)]
    assert straddle_junctions(list(rev), half=150_000)[1][4] == 1.0


def test_no_base_is_covered_twice_or_lost_by_the_window():
    """The neighbours pay for the window exactly, so depth either side is unchanged."""
    weighted = [(1, 500_000, "chr1", 250_000, 1.0, False),
                (500_001, 900_000, "chr2", 100_000, 1.0, False),
                (900_001, 1_400_000, "chr3", 100_000, 1.0, False)]
    out = straddle_junctions(list(weighted), half=100_000)
    cursor = 1
    for ds, de, _c, _p, _w, _j in out:
        assert ds == cursor, f"gap or overlap at {ds}, expected {cursor}"
        cursor = de + 1
    assert cursor == 1_400_001, "the derived sequence must still be covered end to end"
    assert sum(1 for x in out if x[5]) == 2, "both junctions in the chain get a window"


def test_a_neighbour_too_short_to_pay_keeps_its_boundary():
    """Consuming a whole slice would delete the copy number that applies beyond the window."""
    weighted = [(1, 1_000_000, "chr1", 500_000, 1.0, False),
                (1_000_001, 1_000_002, "chr2", 10, 1.0, False)]
    out = straddle_junctions(list(weighted), half=150_000)
    assert len(out) == 2 and all(x[5] is False for x in out), "no window rather than a vanished slice"


def test_an_intra_chromosomal_boundary_gets_no_window():
    """A copy-number step on one chromosome is contiguous sequence; reads need not cross it."""
    weighted = [(1, 500_000, "chr1", 100_000, 1.0, False),
                (500_001, 900_000, "chr1", 700_000, 2.0, False)]
    out = straddle_junctions(list(weighted), half=100_000)
    assert len(out) == 2 and not any(x[5] for x in out)


# --- gene fusions in the DNA libraries ------------------------------------------------------------

FUSION_HEADER = ("event_id\tdataset\tgene_5p\tgene_3p\tchrom_5p\tchrom_3p\tbreakpoint_5p\t"
                 "breakpoint_3p\tmechanism\thaplotype\tclone\n")


def _fusion_file(tmp, dataset, rows):
    path = os.path.join(tmp, f"{dataset}.fusions.tsv")
    with open(path, "w") as fh:
        fh.write(FUSION_HEADER)
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    return path


def test_fusions_reach_the_rearrangement_planners():
    """Every designed fusion with a DNA lesion becomes a row one of the two planners accepts.

    `build_derived` read svs.tsv and never fusions.tsv, so the designed fusions were absent from both
    long-read libraries while the short-read path carried them as junction contigs: a caller run on
    PacBio or ONT could not find an event the truth table listed.
    """
    with tempfile.TemporaryDirectory() as tmp:
        _fusion_file(tmp, "DS", [
            ("FUS-1", "DS", "EML4", "ALK",   "chr2",  "chr2",  42295282, 29229109, "INV", 1, "T"),
            ("FUS-2", "DS", "FGFR3", "TACC3", "chr4", "chr4",  1000000,  1069289,  "DUP", 1, "T"),
            ("FUS-3", "DS", "TMPRSS2", "ERG", "chr21", "chr21", 41000000, 38000000, "DEL", 1, "B"),
            ("FUS-4", "DS", "BCR", "ABL1",   "chr22", "chr9",  23290000, 130000000, "TRA", 0, "A"),
        ])
        intra, tras = fusion_rows(tmp, "DS", "chr2")
        assert [r["event_id"] for r in intra] == ["FUS-1"], "only this chromosome's intra events"
        assert intra[0]["svtype"] == "INV"
        # the catalogue records the 5' breakpoint first; a span must be ordered for the planner
        assert intra[0]["start"] < intra[0]["end"]
        assert [r["event_id"] for r in tras] == ["FUS-4"], "translocations are not chromosome-filtered"
        assert tras[0]["chrom"] == "chr22" and tras[0]["end_chrom"] == "chr9"
        # a DEL whose 3' breakpoint precedes its 5' one is still a forward span
        intra21, _t = fusion_rows(tmp, "DS", "chr21")
        assert (intra21[0]["start"], intra21[0]["end"]) == (38000000, 41000000)


def test_a_read_through_fusion_has_no_dna_lesion_and_is_not_placed():
    """`mechanism: none` is a cis read-through transcript: there is nothing to rearrange.

    Giving it a span anyway would put a rearrangement in the DNA that the design never called for, and
    the truth table would describe a lesion no caller should find.
    """
    with tempfile.TemporaryDirectory() as tmp:
        _fusion_file(tmp, "DS", [
            ("FUS-5", "DS", "SLC45A3", "ELK4", "chr1", "chr1", "", "", "none", 0, "T"),
        ])
        intra, tras = fusion_rows(tmp, "DS", "chr1")
        assert intra == [] and tras == []


def test_fusion_clone_and_haplotype_survive_into_the_row():
    """A fusion belongs to one copy, exactly as an SV does, or it is realised on copies that lack it."""
    with tempfile.TemporaryDirectory() as tmp:
        _fusion_file(tmp, "DS", [
            ("FUS-6", "DS", "KIF5B", "RET", "chr10", "chr10", 32000000, 43078945, "INV", 1, "A1"),
        ])
        intra, _t = fusion_rows(tmp, "DS", "chr10")
        assert intra[0]["haplotype"] == 1 and intra[0]["clone"] == "A1"
        assert isinstance(intra[0]["haplotype"], int), "the planners compare haplotype as an int"


def test_a_fusion_translocation_chains_with_an_sv_translocation():
    """A fusion and an SV meeting on one chromosome must BOTH place, not knock each other out.

    Under the superseded one-translocation-per-copy rule this pair placed neither, so adding fusions to
    the pool would have un-placed SV translocations that previously worked -- a net loss of 5 placements
    on ds-01. The general planner lays the chain out instead.
    """
    lengths = {"chr22": 50_000_000, "chr9": 138_000_000, "chr12": 133_000_000}
    pool = [{"event_id": "SV-1", "chrom": "chr9", "start": 20_000_000,
             "end_chrom": "chr12", "end": 40_000_000, "clone": "T", "haplotype": 0},
            {"event_id": "FUS-4", "chrom": "chr22", "start": 23_290_000,
             "end_chrom": "chr9", "end": 130_000_000, "clone": "T", "haplotype": 0}]
    ders, skipped = rearrange.plan_derivatives({}, pool, lengths)
    assert skipped == []
    placed = {e for _s, (_segs, ev) in ders.items() for e in ev}
    assert placed == {"SV-1", "FUS-4"}, "both must be realised on the copy that carries both"
    assert _covers_each_base_once(ders, lengths, list(lengths)) == []


# --- copy number across a translocation -----------------------------------------------------------

def test_cn_slices_carry_their_own_chromosome():
    """A partner tail must be weighted at the partner's coordinates, not this chromosome's.

    cn_slices used to return (start, end, probe) and the caller asked `source_plan` about `chrom`, so a
    translocated tail would have been given the copy number of a position on the wrong chromosome.
    """
    cmap = [(1, 400, "chr1", 1, 400, "+", "ref", "EV1"),
            (401, 900, "chr18", 301, 800, "+", "ref", "EV1")]
    cuts = {"chr1": [200], "chr18": []}
    out = cn_slices(cmap, lambda c: cuts.get(c, []), min_bp=1)
    chroms = {s[2] for s in out}
    assert chroms == {"chr1", "chr18"}
    for ds, de, chrom, probe in out:
        lo, hi = (1, 400) if chrom == "chr1" else (301, 800)
        assert lo <= probe <= hi, f"{chrom} probe {probe} is outside that chromosome's segment"


def test_cn_slices_split_on_the_right_chromosomes_boundaries():
    cmap = [(1, 400, "chr1", 1, 400, "+", "ref", "EV1"),
            (401, 900, "chr18", 301, 800, "+", "ref", "EV1")]
    out = cn_slices(cmap, lambda c: [200] if c == "chr1" else [], min_bp=1)
    assert len([s for s in out if s[2] == "chr1"]) == 2, "chr1's boundary must cut chr1"
    assert len([s for s in out if s[2] == "chr18"]) == 1, "chr1's boundary must not cut chr18"


def test_a_chromosome_with_no_copy_number_change_is_one_slice():
    """Segment boundaries are not copy-number boundaries, and must not become simulator invocations.

    The builder used to emit exactly one slice for a chromosome with no CNA. Keying slices off the
    coordinate map without coalescing would have given chr5's chromothripsis region 60-odd slices, each
    with its own FASTA and its own simulator run, all at identical coverage.
    """
    cmap = [(1, 1000, "chr1", 1, 1000, "+", "ref", ""),
            (1001, 1500, "chr1", 2000, 2499, "+", "dup", "SV1"),
            (1501, 2000, "chr1", 2500, 2999, "-", "inv", "SV2")]
    out = cn_slices(cmap, lambda c: [], min_bp=1)
    assert len(out) == 1, f"expected one slice with no cuts, got {len(out)}"
    assert out[0][0] == 1 and out[0][1] == 2000


def test_coalescing_never_merges_across_a_translocation():
    cmap = [(1, 400, "chr1", 1, 400, "+", "ref", "EV1"),
            (401, 900, "chr18", 301, 800, "+", "ref", "EV1")]
    out = cn_slices(cmap, lambda c: [], min_bp=1)
    assert len(out) == 2
    assert [s[2] for s in out] == ["chr1", "chr18"]


# --- viral payloads -------------------------------------------------------------------------------

def _viral_fasta(tmp, seqs):
    import pysam
    path = os.path.join(tmp, "viral.fa")
    with open(path, "w") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
    pysam.faidx(path)
    return path


EBV = "ACGT" * 5000          # 20 kb stand-in
HPV = "ACGT" * 2000          # 8 kb stand-in

ROWS = [
    {"event_id": "VIR-1", "subclass": "integrated", "virus": "HPV16", "accession": "NC_000001.1",
     "copies_per_cell": "3", "normal_trace_copies": "0", "ccf": "1.0", "clone": "T",
     "chrom": "chr8", "integration_pos": "127400000", "haplotype": "0"},
    {"event_id": "VIR-2", "subclass": "episomal", "virus": "EBV", "accession": "NC_000002.1",
     "copies_per_cell": "5", "normal_trace_copies": "0.05", "ccf": "1.0", "clone": "T",
     "chrom": "", "integration_pos": "", "haplotype": "0"},
]


def test_every_designed_virus_produces_a_payload():
    with tempfile.TemporaryDirectory() as tmp:
        fa = _viral_fasta(tmp, {"NC_000001.1": HPV, "NC_000002.1": EBV})
        out = viral_payloads(fa, ROWS, tumor=True)
        assert {p["id"] for p in out} == {"VIR-1:genome", "VIR-2:genome"}, \
            "an episome has no human locus and was dropped by the junction path entirely"


def test_payload_is_the_whole_genome_not_two_flanks():
    with tempfile.TemporaryDirectory() as tmp:
        fa = _viral_fasta(tmp, {"NC_000001.1": HPV, "NC_000002.1": EBV})
        by_id = {p["id"]: p for p in viral_payloads(fa, ROWS, tumor=True)}
        assert len(by_id["VIR-1:genome"]["sequence"]) == len(HPV)
        assert len(by_id["VIR-1:genome"]["sequence"]) > 2 * FLANK, \
            "the integrated virus reached the reads as its two 600 bp ends and nothing between"
        assert len(by_id["VIR-2:genome"]["sequence"]) == len(EBV)


def test_payload_name_is_safe_on_a_command_line():
    """The viral reference uses NCBI headers; the name reaches a path the simulator is run with.

    `gi|310698439|ref|NC_001526.2|` became a FASTA filename and a chunk tag that were interpolated into
    badread's command line, where a pipe is a shell pipe. All three viruses produced nothing -- the
    171 kb EBV included, so it was never about the reference being shorter than a read.
    """
    import re as _re
    with tempfile.TemporaryDirectory() as tmp:
        fa = _viral_fasta(tmp, {"gi|1|ref|NC_000001.1|": HPV, "gi|2|ref|NC_000002.1|": EBV})
        rows = [dict(r) for r in ROWS]
        out = viral_payloads(fa, rows, tumor=True)
        assert out, "the NCBI-style contig must still be matched by accession"
        for pl in out:
            assert "slug" in pl, "a payload must carry a name safe to put in a path"
            assert _re.fullmatch(r"[A-Za-z0-9._-]+", pl["slug"]), f"unsafe slug: {pl['slug']!r}"
            for bad in "|;&$ ><*?()":
                assert bad not in pl["slug"]


def test_payload_weight_follows_purity_ccf_and_copy_number():
    """Weight is in `source_plan` units, where one haplotype copy of a clone is purity * frac."""
    with tempfile.TemporaryDirectory() as tmp:
        fa = _viral_fasta(tmp, {"NC_000001.1": HPV, "NC_000002.1": EBV})
        by_id = {p["id"]: p for p in viral_payloads(fa, ROWS, tumor=True)}
        purity = 0.45
        w = purity * by_id["VIR-2:genome"]["ccf"] * by_id["VIR-2:genome"]["copies"]
        assert abs(w - 0.45 * 1.0 * 5) < 1e-9
        assert by_id["VIR-2:genome"]["tumor_weighted"] is True


def test_normal_library_gets_only_the_trace_carry_over():
    with tempfile.TemporaryDirectory() as tmp:
        fa = _viral_fasta(tmp, {"NC_000001.1": HPV, "NC_000002.1": EBV})
        out = viral_payloads(fa, ROWS, tumor=False)
        assert {p["id"] for p in out} == {"VIR-2:genome"}, \
            "only the virus with normal_trace_copies > 0 belongs in a normal library"
        assert out[0]["copies"] == 0.05
        assert out[0]["tumor_weighted"] is False


def test_missing_viral_reference_is_not_a_silent_empty_library():
    """A missing reference still returns nothing -- but the caller logs it, so record the contract."""
    assert viral_payloads(None, ROWS, tumor=True) == []
    assert viral_payloads("/nonexistent/viral.fa", ROWS, tumor=True) == []




# --- mobile element insertions --------------------------------------------------------------------

class _FakeGenome:
    """A genome whose donor loci hold recognisable elements, so tests need no reference FASTA."""
    def __init__(self):
        from igi_catalog import mei
        self.lengths = {}
        self._seqs = {}
        for fam, (chrom, start1, end1) in mei.DONORS.items():
            body = {"L1HS": "GACT", "AluY": "GGCC", "SVA_E": "CCCT"}[fam] * 4000
            self.lengths[chrom] = end1 + 100_000
            self._seqs[chrom] = ("T" * (start1 - 1)) + body[:end1 - start1 + 1] + ("A" * 30) + ("G" * 100_000)
        self.lengths["chr9"] = 500_000
        self._seqs["chr9"] = "CATG" * 125_000

    def seq(self, chrom, start, end):
        return self._seqs.get(chrom, "")[start:end]


def test_insertion_is_exactly_the_catalogued_length():
    """The plan sizes the insert from the token without calling the builder; they must agree exactly."""
    from igi_catalog import mei
    import random
    g = _FakeGenome()
    for token in ("<L1HS:6033>", "<AluY:352>", "<SVA_E:2013>", "<AluY:300>"):
        _fam, total = mei.family_of(token)
        got = mei.insertion(g, token, "chr9", 200_000, random.Random(1))
        assert len(got) == total, f"{token}: realised {len(got)}, catalogued {total}"


def test_insertion_carries_element_sequence_not_reference():
    from igi_catalog import mei
    import random
    g = _FakeGenome()
    host = g.seq("chr9", 199_000, 201_000)
    got = mei.insertion(g, "<L1HS:6033>", "chr9", 200_000, random.Random(7))
    assert got not in host and host[:200] not in got, "the insertion must not be host reference"
    assert "GACT" in got or "AGTC" in got, "the L1HS donor body should be present on one strand or the other"


def test_insertion_ends_in_a_target_site_duplication():
    from igi_catalog import mei
    import random
    g = _FakeGenome()
    pos = 200_000
    got = mei.insertion(g, "<AluY:352>", "chr9", pos, random.Random(3))
    host_before = g.seq("chr9", pos - 40, pos)
    assert any(got.endswith(host_before[-n:]) for n in range(mei.TSD_RANGE[0], mei.TSD_RANGE[1] + 1)), \
        "the element must be followed by a copy of the host bases it landed on"


def test_the_same_event_gives_the_same_element_on_every_copy():
    """A truncal insertion is carried by every descendant clone and must be identical on each.

    With one shared RNG each copy drew a different sequence for the same event, so the reads supporting
    a single catalogued insertion never stacked.
    """
    from igi_catalog.derived import mei_sequence_factory
    g = _FakeGenome()
    svs = [{"event_id": "EV1", "chrom": "chr9", "start": 200_000,
            "inserted_sequence": "<L1HS:6033>", "svtype": "INS"}]
    a = mei_sequence_factory(g, svs, "DS")("EV1")
    b = mei_sequence_factory(g, svs, "DS")("EV1")
    assert a == b and len(a) == 6033


def test_short_and_long_read_paths_agree_on_the_element():
    """The exome/WGS contig and the derived chromosome must carry the SAME insertion."""
    from igi_catalog.derived import mei_sequence_factory
    from igi_catalog.junctions import sv_junctions, FLANK
    g = _FakeGenome()
    row = {"event_id": "EV1", "dataset": "DS", "svtype": "INS", "chrom": "chr9",
           "start": 200_000, "end": 200_400, "inserted_sequence": "<L1HS:6033>",
           "clone": "T", "haplotype": "0"}
    long_read = mei_sequence_factory(g, [row], "DS")("EV1")
    jns = {j["id"]: j for j in sv_junctions(g, [row], flank=FLANK)}
    assert set(jns) == {"EV1:5p", "EV1:3p"}, "an insertion has two boundaries, not one"
    assert jns["EV1:5p"]["sequence"].endswith(long_read[:FLANK])
    assert jns["EV1:3p"]["sequence"].startswith(long_read[-FLANK:])


def test_insertion_junction_is_not_plain_reference():
    """The regression that made all 16 planted MEIs invisible."""
    from igi_catalog.junctions import sv_junctions, FLANK
    g = _FakeGenome()
    row = {"event_id": "EV1", "dataset": "DS", "svtype": "INS", "chrom": "chr9",
           "start": 200_000, "end": 200_400, "inserted_sequence": "<AluY:352>",
           "clone": "T", "haplotype": "0"}
    ref = g.seq("chr9", 200_000 - FLANK, 200_000 + FLANK)
    for j in sv_junctions(g, [row], flank=FLANK):
        assert j["sequence"] not in ref, f"{j['id']} is reference sequence; a caller sees nothing"


def test_insert_segment_knows_its_own_derived_length():
    """`Segment.length()` sized an insertion at 1 base while `realise` appended the whole element."""
    segs, applied, _dropped = rearrange.plan_chromosome(
        "chr9", 500_000,
        [{"event_id": "EV1", "svtype": "INS", "start": 200_000, "end": 200_400,
          "inserted_sequence": "<L1HS:6033>", "clone": "T", "haplotype": 0}])
    ins = [s for s in segs if s.kind == "insert"]
    assert len(ins) == 1 and ins[0].length() == 6033
    cmap = rearrange.coordinate_map(segs)
    ins_rows = [r for r in cmap if r[6] == "insert"]
    assert ins_rows[0][1] - ins_rows[0][0] + 1 == 6033


def test_inserted_bases_are_not_dropped_from_the_slices():
    """cn_slices must cover every derived base; an insert has start == end and no reference span."""
    segs, _a, _d = rearrange.plan_chromosome(
        "chr9", 500_000,
        [{"event_id": "EV1", "svtype": "INS", "start": 200_000, "end": 200_400,
          "inserted_sequence": "<L1HS:6033>", "clone": "T", "haplotype": 0}])
    cmap = rearrange.coordinate_map(segs)
    total = sum(s.length() for s in segs)
    out = cn_slices(cmap, lambda c: [], min_bp=1)
    covered = sum(de - ds + 1 for ds, de, _c, _p in out)
    assert covered == total, f"slices cover {covered} of {total} derived bases"


def _main():
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    failed = 0
    for fn in fns:
        try:
            fn()
            print(f"  PASS  {fn.__name__}")
        except Exception as exc:                       # noqa: BLE001
            failed += 1
            print(f"  FAIL  {fn.__name__}: {exc}")
    print(f"{len(fns) - failed}/{len(fns)} passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(_main())


# --- integrated virus inside the derived chromosome ------------------------------------------------

VIRUS_HEADER = ("event_id\tdataset\tclass\tsubclass\tvirus\taccession\tclone\tccf\tcopies_per_cell\t"
                "expressed\tnormal_trace_copies\tchrom\tintegration_pos\thaplotype\n")


def _virus_file(tmp, dataset, rows):
    path = os.path.join(tmp, f"{dataset}.viruses.tsv")
    with open(path, "w") as fh:
        fh.write(VIRUS_HEADER)
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    return path


def _virus_rows(tmp, dataset="DS"):
    _virus_file(tmp, dataset, [
        ("VIR-1", dataset, "virus", "integrated", "HPV16", "NC_000001.1", "T", 1.0, 3,
         "True", 0, "chr8", 127400000, 1),
        ("VIR-2", dataset, "virus", "episomal", "EBV", "NC_000002.1", "T", 1.0, 5,
         "low", 0.05, "", "", 0),
    ])
    return _viral_fasta(tmp, {"NC_000001.1": HPV, "NC_000002.1": EBV})


def test_an_integrated_virus_becomes_an_insertion_on_its_host_chromosome():
    """The long-read path had the virus and the host as separate contigs and nothing joining them.

    `viral_pieces` gave the integrated genome its dosage as a contig of its own, so PacBio and ONT
    carried no read that started in human sequence and ended in viral sequence -- the one piece of
    evidence an integration-site caller exists to find. Shaped as an INS row it goes through the same
    planner an MEI does and lands inside the derived chromosome.
    """
    with tempfile.TemporaryDirectory() as tmp:
        fa = _virus_rows(tmp)
        rows, seqs = viral_insert_rows(tmp, "DS", "chr8", fa)
        assert [r["event_id"] for r in rows] == ["VIR-1"], "an episome has no host coordinate"
        r = rows[0]
        assert r["svtype"] == "INS"
        assert r["start"] == r["end"] == 127400000, "an insertion occupies no reference span"
        assert r["haplotype"] == 1 and r["clone"] == "T"
        assert seqs["VIR-1"] == HPV, "the whole genome, not two flanks"
        # nothing on another chromosome, and nothing without the viral reference
        assert viral_insert_rows(tmp, "DS", "chr7", fa) == ([], {})
        assert viral_insert_rows(tmp, "DS", "chr8", None) == ([], {})


def test_the_insert_token_is_sized_from_the_viral_fasta():
    """`plan_chromosome` sizes the segment from the token and `realise` fills it from the factory.

    If those two disagree the derived sequence is a different length from the coordinate map that
    describes it, and every derived position after the virus is wrong without anything complaining.
    """
    with tempfile.TemporaryDirectory() as tmp:
        fa = _virus_rows(tmp)
        rows, seqs = viral_insert_rows(tmp, "DS", "chr8", fa)
        from igi_catalog.mei import family_of
        fam, n = family_of(rows[0]["inserted_sequence"])
        assert fam == "HPV16"
        assert n == len(seqs["VIR-1"]) == len(HPV)
        segs, applied, _dropped = plan_chromosome("chr8", 145_138_636, rows)
        ins = [s for s in segs if s.kind == "insert"]
        assert len(ins) == 1 and ins[0].event == "VIR-1"
        assert ins[0].length() == len(HPV), "the map reserves exactly what the factory will return"
        assert applied == ["VIR-1"]


def test_the_host_resumes_after_the_integration_base():
    """The virus lands after `integration_pos`, which is where the short-read junction puts it too.

    `viral_junctions` emits `host[..pos] + virus[:FLANK]` and `virus[-FLANK:] + host[pos+1..]`. If the
    derived chromosome put the virus anywhere else, the two assays would disagree about where the
    junction is and a caller would be scored against a breakpoint that is right in only one of them.
    """
    with tempfile.TemporaryDirectory() as tmp:
        fa = _virus_rows(tmp)
        rows, _seqs = viral_insert_rows(tmp, "DS", "chr8", fa)
        segs, _a, _d = plan_chromosome("chr8", 145_138_636, rows)
        kinds = [(s.kind, s.start, s.end) for s in segs]
        i = next(k for k, s in enumerate(segs) if s.kind == "insert")
        assert segs[i - 1].end == 127400000, f"host runs up to the integration base: {kinds}"
        assert segs[i + 1].start == 127400001, f"and resumes on the far side: {kinds}"


def test_one_factory_serves_mobile_elements_and_viruses():
    """`realise` has one hook for a span-less segment, so an event id must resolve to one sequence."""
    with tempfile.TemporaryDirectory() as tmp:
        fa = _virus_rows(tmp)
        rows, seqs = viral_insert_rows(tmp, "DS", "chr8", fa)
        make = insert_sequence_factory(None, rows, "DS", seqs)
        assert make("VIR-1") == HPV
        assert make("NO-SUCH-EVENT") == "", "an unknown id contributes nothing, not a crash"


def test_an_integrated_virus_is_not_also_emitted_as_a_payload():
    """It is in the derived chromosome now; emitting it here as well would deliver it twice."""
    with tempfile.TemporaryDirectory() as tmp:
        fa = _virus_rows(tmp)
        rows = [
            {"event_id": "VIR-1", "subclass": "integrated", "virus": "HPV16",
             "accession": "NC_000001.1", "copies_per_cell": "3", "normal_trace_copies": "0",
             "ccf": "1.0", "clone": "T", "chrom": "chr8", "integration_pos": "127400000",
             "haplotype": "1"},
            {"event_id": "VIR-2", "subclass": "episomal", "virus": "EBV", "accession": "NC_000002.1",
             "copies_per_cell": "5", "normal_trace_copies": "0.05", "ccf": "1.0", "clone": "T",
             "chrom": "", "integration_pos": "", "haplotype": "0"},
        ]
        tumour = [r for r in rows
                  if not (r.get("subclass") == "integrated" and r.get("integration_pos")
                          and r.get("chrom"))]
        assert {p["id"] for p in viral_payloads(fa, tumour, tumor=True)} == {"VIR-2:genome"}
        # a NORMAL library has no somatic event and so no integration: its trace copies stay here
        assert {p["id"] for p in viral_payloads(fa, rows, tumor=False)} == {"VIR-2:genome"}


def test_an_insertion_carries_its_host_chromosome_for_the_target_site_duplication():
    """`mei.insertion` cuts the TSD out of the host, and needs to be told which host.

    `sv_rows` did not carry `chrom`, so `host_chrom in genome.lengths` was always False and the TSD was
    padded with poly-A instead. The element still measured its designed length, so nothing downstream
    noticed -- but the duplication an MEI caller confirms the insertion by was not host sequence.
    """
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "DS.svs.tsv")
        with open(path, "w") as fh:
            fh.write("event_id\tsvtype\tchrom\tstart\tend\tclone\thaplotype\tinserted_sequence\n")
            fh.write("SV-1\tINS\tchr5\t152076869\t152076869\tT\t0\t<L1HS:6033>\n")
        rows = sv_rows(tmp, "DS", "chr5")
        assert rows[0]["chrom"] == "chr5"


class _StubGenome:
    """Just enough genome for `realise`: a deterministic base per position, and lengths."""
    def __init__(self, lengths):
        self.lengths = lengths

    def seq(self, chrom, start0, end1):
        # period 5, so the host can never accidentally contain the period-4 viral stand-in
        return "".join("ACGTT"[i % 5] for i in range(start0, end1))


class _StubGermline:
    def variants(self, chrom, start0, end1):
        return []


class _StubClones:
    def is_descendant(self, clone, of):
        return True


def test_the_derived_sequence_carries_the_virus_and_matches_its_coordinate_map():
    """End to end: plan, realise, and check the bases and the length the map promised.

    The length identity is the one that fails silently. `plan_chromosome` sizes the insert from the
    token and `realise` fills it from the factory; if those disagree the sequence is shorter or longer
    than the coordinate map describing it and every derived position past the virus is wrong, with
    nothing raising.
    """
    from igi_catalog.rearrange import derived_length, realise
    with tempfile.TemporaryDirectory() as tmp:
        fa = _virus_rows(tmp)
        rows, seqs = viral_insert_rows(tmp, "DS", "chr8", fa)
        chrom_len = 400_000
        rows[0]["start"] = rows[0]["end"] = 200_000          # keep the stub chromosome small
        segs, _a, dropped = plan_chromosome("chr8", chrom_len, rows)
        assert not dropped
        genome = _StubGenome({"chr8": chrom_len})
        seq = realise(genome, _StubGermline(), {}, _StubClones(), "T", 1, segs,
                      mei_sequence=insert_sequence_factory(genome, rows, "DS", seqs))
        assert len(seq) == derived_length(segs) == chrom_len + len(HPV), \
            "the realised sequence and the coordinate map must agree on the virus's length"
        assert seq.count(HPV) == 1, "the whole viral genome is present, once"
        # and it sits exactly where the short-read junction says: after the integration base
        host_before = genome.seq("chr8", 200_000 - 50, 200_000)
        assert seq[200_000 - 50:200_000 + len(HPV)] == host_before + HPV
        assert seq[200_000 + len(HPV):200_000 + len(HPV) + 50] == genome.seq("chr8", 200_000, 200_050)


def test_a_partner_chromosomes_insertion_is_not_realised_as_empty():
    """A factory built from one chromosome's rows returns "" for a partner's element.

    A derivative continues into its partner, so a partner's MEI or integration can land inside a
    segment this task emits. The coordinate map still reserves the element's full length, so the
    sequence comes out short and every derived coordinate after it is wrong.
    """
    with tempfile.TemporaryDirectory() as tmp:
        fa = _virus_rows(tmp)
        rows, seqs = viral_insert_rows(tmp, "DS", "chr8", fa)
        this_chromosome_only = insert_sequence_factory(None, [], "DS", {})
        assert this_chromosome_only("VIR-1") == "", "the defect: silently nothing"
        both = insert_sequence_factory(None, rows, "DS", seqs)
        assert both("VIR-1") == HPV


# --- which copies get built at all ------------------------------------------------------------------

class _AmpClones:
    """One trunk clone, diploid everywhere except a focal amplification on one haplotype."""
    def __init__(self, chrom="chr8", lo=126_500_001, hi=128_500_000, amp=11):
        self.excl = {"T": 1.0}
        self.base = (1, 1)
        self._c, self._lo, self._hi, self._amp = chrom, lo, hi, amp

    def base_at(self, chrom, pos1, germline=False):
        """What the locus starts from, before any designed event. These are autosomes, so two copies.

        `source_plan` asks for this because a male's non-PAR chrX and chrY start from ONE, and the flat
        two-haplotype plan it used to assume is what sequenced both male datasets at full autosomal
        depth on the sex chromosomes.
        """
        return (1, 1)

    def cn_boundaries(self, chrom):
        return [self._lo, self._hi + 1] if chrom == self._c else []

    def cn(self, _clone, chrom, pos):
        if chrom == self._c and self._lo <= pos <= self._hi:
            return (1, self._amp, "amp")
        return (1, 1, "baseline")

    def is_descendant(self, a, b):
        return True


def test_a_copy_that_exists_only_inside_a_focal_event_is_still_built():
    """The copy LIST was taken at the chromosome midpoint, so a focal event's extra copies never existed.

    This is the other half of what `cn_slices` was written for. That fix made the WEIGHTS per slice
    rather than per chromosome; the list of copies to build was still enumerated once, at
    `chrom_len // 2`. A copy that exists only inside a focal amplification was therefore never created,
    and the per-slice weight had nothing to apply to. On the real designs ds-01's MYC amplification
    reached PacBio and ONT at 2/9 of its designed depth -- an amplification delivered at baseline
    coverage is not an amplification.
    """
    from igi_catalog.derived import copies_present
    from igi_catalog.pipeline import source_plan
    cl = _AmpClones()
    lengths = {"chr8": 145_138_636}
    midpoint_only = {(s, h, k) for s, h, k, _w
                     in source_plan(cl, 0.7, "chr8", 145_138_636 // 2, tumor=True)}
    every_band = set(copies_present(cl, 0.7, "chr8", lengths, tumor=True))
    assert ("T", 1, "pre_cna") not in midpoint_only, "the defect: the amp's extra copies are not here"
    assert ("T", 1, "pre_cna") in every_band, "and this is the fix"
    assert midpoint_only < every_band, "enumerating over bands only ever adds copies"


def test_the_amplifications_delivered_weight_is_restored():
    """The number that matters: how much material the amplified region actually gets."""
    from igi_catalog.derived import copies_present
    from igi_catalog.pipeline import source_plan
    cl, purity = _AmpClones(), 0.7
    lengths = {"chr8": 145_138_636}
    inside = {(s, h, k): w for s, h, k, w in source_plan(cl, purity, "chr8", 127_500_000, tumor=True)}
    old = {(s, h, k) for s, h, k, _w in source_plan(cl, purity, "chr8", lengths["chr8"] // 2, tumor=True)}
    new = set(copies_present(cl, purity, "chr8", lengths, tumor=True))
    w_old = sum(w for k, w in inside.items() if k in old)
    w_new = sum(w for k, w in inside.items() if k in new)
    assert abs(w_new - sum(inside.values())) < 1e-9, "every copy present inside the amp is now built"
    assert w_new / w_old > 4.0, f"the amp was delivered at {w_old / w_new:.0%} of its design"


def test_a_copy_absent_from_a_region_still_gets_no_reads_there():
    """Enumerating more copies must not resurrect a deletion: absence is per slice, not per chromosome."""
    from igi_catalog.derived import copies_present
    from igi_catalog.pipeline import source_plan
    cl = _AmpClones(amp=0)            # hap1 is LOST in the focal region, not amplified
    lengths = {"chr8": 145_138_636}
    assert ("T", 1, "all") in set(copies_present(cl, 0.7, "chr8", lengths, tumor=True)), \
        "it exists outside the region, so it is built"
    inside = {(s, h, k) for s, h, k, _w in source_plan(cl, 0.7, "chr8", 127_500_000, tumor=True)}
    assert ("T", 1, "all") not in inside, \
        "and source_plan still gives it no weight inside: slice_weight returns 0 and no reads are emitted"


def test_partner_chromosomes_contribute_their_copies_too():
    """A derivative continues into its partner, so a copy may exist only in the partner's tail."""
    from igi_catalog.derived import copies_present
    cl = _AmpClones(chrom="chr17", lo=40_000_000, hi=42_000_000)  # inside chr17, which is 83 Mb
    lengths = {"chr8": 145_138_636, "chr17": 83_257_441}
    tras = [{"chrom": "chr8", "end_chrom": "chr17"}]
    without = set(copies_present(cl, 0.7, "chr8", lengths, tumor=True))
    with_ = set(copies_present(cl, 0.7, "chr8", lengths, tras, tumor=True))
    assert ("T", 1, "pre_cna") not in without, "chr8 is diploid throughout in this design"
    assert ("T", 1, "pre_cna") in with_, "chr17's amplified tail needs the copy built here"


def test_a_normal_library_is_flat_whatever_the_tumours_copy_number():
    from igi_catalog.derived import copies_present
    cl = _AmpClones()
    out = copies_present(cl, 0.45, "chr8", {"chr8": 145_138_636}, tumor=False)
    assert out == [("NORMAL", 0, "all"), ("NORMAL", 1, "all")]
