"""Tests for the four designed cases added 2026-11-26, plus the VCF fields that went with them.

Each one pins down a case the catalog could not previously test, or a representation bug found while
adding it. They need no cluster, no reference and no netMHCpan.

  a  a true multi-nucleotide variant, and the consequence branch that used to mislabel one
  b  a phased germline het inside the designed epitope, both cis and trans
  c  an event whose only binder sits on an allele the designed HLA LOH removes
  d  netMHCpan and MHCflurry on opposite sides of the binder boundary
  e  the retained-allele binding fields reaching somatic.vcf.gz

Run as `python3 catalog/tests/test_design_20261126.py` or under pytest.
"""
import os
import sys

try:
    import pytest
except ImportError:
    pytest = None

HERE = os.path.dirname(os.path.abspath(__file__))
CATALOG = os.path.dirname(HERE)
sys.path.insert(0, CATALOG)

from igi_catalog.annotation import CodingModel, Transcript, translate          # noqa: E402
from igi_catalog.mhcflurry_pred import concordance                            # noqa: E402
from igi_catalog.snv_indel import DECLARED_FIELDS, SnvIndelDesigner           # noqa: E402
from igi_catalog.genome import left_align, revcomp                            # noqa: E402

import make_truth_bundle                                                      # noqa: E402


# --------------------------------------------------------------------------- fakes
class FakeGenome:
    """A single chromosome of literal sequence, addressed the way Genome is."""

    def __init__(self, seq, chrom="chr1"):
        self._seq = seq
        self.chrom = chrom
        self.lengths = {chrom: len(seq)}

    def seq(self, chrom, start0, end0):
        return self._seq[max(0, start0):max(0, end0)]


def build_model(cds_seq, strand="+", chrom="chr1"):
    """A CodingModel over one exon of literal sequence, with a stop codon after the CDS."""
    pad = "AAA"
    if strand == "+":
        genome_seq = pad + cds_seq + "TAG" + "AAA" * 50
        start = len(pad) + 1
        end = start + len(cds_seq) - 1
    else:
        # the transcript reads the reverse complement, so lay the revcomp down on the + strand
        body = revcomp(cds_seq)
        genome_seq = "AAA" * 50 + revcomp("TAG") + body + pad
        start = len("AAA" * 50) + 3 + 1
        end = start + len(cds_seq) - 1
    g = FakeGenome(genome_seq, chrom)
    t = Transcript(tid="T1", gene_id="G1", gene_name="GENE1", gene_type="protein_coding",
                   chrom=chrom, strand=strand, start=1, end=len(genome_seq),
                   exons=[(1, len(genome_seq))], cds=[(start, end)], tags=[])
    return g, t, CodingModel(t, g)


# --------------------------------------------------------------------------- (a) MNV
def test_mnv_is_not_called_an_inframe_deletion():
    """A same-length two-base substitution deletes nothing, and used to be called inframe_deletion.

    `d % 3 == 0` is true for d == 0, and `"inframe_insertion" if d > 0 else "inframe_deletion"` then
    chose the deletion branch, so every MNV came back as a deletion of zero bases.
    """
    # ATG GCC GAA ... -> change both bases of codon 2 (GCC, Ala)
    cds = "ATGGCCGAATTTAAACCCGGGTTTAAACCC"
    _g, _t, cm = build_model(cds)
    assert cm.protein.startswith("MAEFKPGFKP")
    gpos_of = {i: p for i, p in enumerate(cm.map)}
    pos = gpos_of[3]                      # first base of codon 2
    mprot, k, cons = cm.mutate_protein(pos, "GC", "TT")
    assert cons == "missense", cons       # TTC = Phe, not a deletion of anything
    assert k == 1
    assert mprot[1] == "F"


def test_mnv_consequence_still_detects_a_stop():
    """An MNV that creates a stop codon is nonsense, not missense."""
    cds = "ATGGCCGAATTTAAACCCGGGTTTAAACCC"
    _g, _t, cm = build_model(cds)
    pos = cm.map[6]                       # codon 3 is GAA (Glu); GAA -> TAA is a stop
    mprot, _k, cons = cm.mutate_protein(pos, "GA", "TA")
    assert cons == "nonsense", cons
    assert len(mprot) < len(cm.protein)


def test_an_mnv_never_left_aligns():
    """Both bases differ by construction, so normalisation cannot shift or trim the record.

    If either base matched the reference, `left_align` would trim the allele down to a plain SNV and
    the designed MNV would silently become one.
    """
    g = FakeGenome("AAACGTTTT")
    assert left_align(g, "chr1", 4, "CG", "TA") == (4, "CG", "TA")
    # and the degenerate case it protects against: a shared base IS trimmed away
    assert left_align(g, "chr1", 4, "CG", "CA") == (5, "G", "A")


def test_mnv_components_mistranslate_when_split():
    """The designed case: neither single-base change gives the amino acid the pair really produces."""
    codon = "GCC"                          # Ala
    assert translate(codon) == "A"
    x, y = "T", "T"                        # GCC -> TTC
    assert translate("TTC") == "F"         # the real residue
    assert translate("TCC") == "S"         # first base alone
    assert translate("GTC") == "V"         # second base alone
    assert translate("TTC") not in (translate("TCC"), translate("GTC"))


def test_place_classifies_a_same_length_multibase_allele_as_mnv():
    """An MNV takes the `mnv` class and an MNV- id, not `indel`/IND-."""
    klass = lambda ref, alt: (("snv", "SNV") if len(ref) == len(alt) == 1 else
                              ("mnv", "MNV") if len(ref) == len(alt) else ("indel", "IND"))
    assert klass("A", "G") == ("snv", "SNV")
    assert klass("GC", "TT") == ("mnv", "MNV")
    assert klass("GCA", "TTG") == ("mnv", "MNV")
    assert klass("GC", "G") == ("indel", "IND")
    assert klass("G", "GC") == ("indel", "IND")


# --------------------------------------------------------------------------- (b) germline in epitope
def test_hap_protein_applies_a_germline_snv():
    """The haplotype-aware protein differs from the reference one at exactly the het's residue."""
    cds = "ATGGCCGAATTTAAACCCGGGTTTAAACCC"
    _g, _t, cm = build_model(cds)
    des = SnvIndelDesigner.__new__(SnvIndelDesigner)
    ref_prot = des._hap_protein(cm, [])
    assert ref_prot == cm.protein
    pos = cm.map[3]                       # codon 2, first base: GCC(A) -> ACC(T)
    hap = des._hap_protein(cm, [(pos, "G", "A")])
    assert hap[1] == "T" and ref_prot[1] == "A"
    assert hap[:1] == ref_prot[:1] and hap[2:] == ref_prot[2:]


def test_hap_protein_refuses_an_edit_that_does_not_match():
    """A mismatching edit returns None rather than a protein the reads do not contain."""
    cds = "ATGGCCGAATTTAAACCCGGGTTTAAACCC"
    _g, _t, cm = build_model(cds)
    des = SnvIndelDesigner.__new__(SnvIndelDesigner)
    pos = cm.map[3]
    assert des._hap_protein(cm, [(pos, "T", "A")]) is None      # reference base there is G
    assert des._hap_protein(cm, [(pos, "G", "AC")]) is None     # not a substitution
    assert des._hap_protein(cm, [(10 ** 8, "G", "A")]) is None  # outside the CDS


def test_hap_protein_handles_the_minus_strand():
    """On the minus strand the edit is complemented before it is applied to the CDS."""
    cds = "ATGGCCGAATTTAAACCCGGGTTTAAACCC"
    _g, _t, cm = build_model(cds, strand="-")
    des = SnvIndelDesigner.__new__(SnvIndelDesigner)
    assert des._hap_protein(cm, []) == cm.protein
    pos = cm.map[3]
    # the CDS base is G, so the + strand reference base is C
    assert des._hap_protein(cm, [(pos, "C", "T")])[1] == "T"
    assert des._hap_protein(cm, [(pos, "G", "A")]) is None


def test_the_two_phase_arms_declare_opposite_phantoms():
    """cis and trans fail opposite pipelines, which is why both arms are designed.

    In cis the true peptide carries the germline residue and a reference-background prediction is the
    phantom; in trans the true peptide does not and the phase-blind prediction is.
    """
    true_cis, refbg, phaseblind = "ATPFKPGFK", "AAPFKPGFK", "ATPFKPGFK"
    assert true_cis == phaseblind and true_cis != refbg
    true_trans = refbg
    assert true_trans != phaseblind


# --------------------------------------------------------------------------- (c) HLA loss escape
def test_presentation_class():
    pc = SnvIndelDesigner.presentation_class
    assert pc({"binding_tier": "strong", "binding_tier_retained": "strong"}) == "presented"
    assert pc({"binding_tier": "strong", "binding_tier_retained": "weak"}) == "presented"
    # the designed case: a binder over all six alleles, none over the retained ones
    assert pc({"binding_tier": "strong", "binding_tier_retained": "non"}) == "lost_to_hla_loh"
    assert pc({"binding_tier": "weak", "binding_tier_retained": "na"}) == "lost_to_hla_loh"
    # nothing was lost because there was nothing there
    assert pc({"binding_tier": "non", "binding_tier_retained": "non"}) == "not_presented"
    assert pc({}) == "not_presented"


def test_a_lost_to_hla_loh_event_is_a_designed_absence_not_a_miss():
    """The point of the label: it belongs outside a presentation-recall denominator, like
    below_detection does outside a variant-recall one."""
    rows = [{"binding_tier": "strong", "binding_tier_retained": "strong"},
            {"binding_tier": "strong", "binding_tier_retained": "non"},
            {"binding_tier": "non", "binding_tier_retained": "non"}]
    cls = [SnvIndelDesigner.presentation_class(r) for r in rows]
    recoverable = [c for c in cls if c == "presented"]
    assert len(recoverable) == 1
    assert cls.count("lost_to_hla_loh") == 1


# --------------------------------------------------------------------------- (d) predictor agreement
def test_concordance_across_the_binder_boundary():
    assert concordance(50.0, 100.0) == "agree_binder"
    assert concordance(5000.0, 9000.0) == "agree_nonbinder"
    assert concordance(100.0, 5000.0) == "netmhcpan_only"
    assert concordance(5000.0, 100.0) == "mhcflurry_only"
    assert concordance(None, 100.0) == "unscored"
    assert concordance(100.0, None) == "unscored"


def test_concordance_boundary_is_exclusive_and_configurable():
    assert concordance(500.0, 100.0) == "mhcflurry_only"     # 500 is not < 500
    assert concordance(499.9, 100.0) == "agree_binder"
    assert concordance(100.0, 300.0, binder_nM=200.0) == "netmhcpan_only"


# --------------------------------------------------------------------------- (e) the VCF fields
def _info(row):
    return dict(b.split("=", 1) if "=" in b else (b, True)
                for b in make_truth_bundle.vcf_info(row).split(";"))


def test_vcf_carries_the_retained_allele_fields():
    """Without these the VCF's BINDTIER is pre-LOH and overstates what a pipeline could recover."""
    row = {"event_id": "E1", "class": "snv", "gene": "G", "binding_tier": "strong",
           "best_rank_el": "0.12", "best_allele": "HLA-A*01:01", "best_peptide": "CTELKLSDY",
           "binding_tier_retained": "non", "best_rank_el_retained": "6.5",
           "best_allele_retained": "HLA-B*08:01", "best_peptide_retained": "CTELKLSDY",
           "presentation_class": "lost_to_hla_loh", "best_allele_is_lost": "True"}
    info = _info(row)
    assert info["BINDTIER"] == "strong"
    assert info["BINDTIER_RET"] == "non"
    assert info["RANKEL_RET"] == "6.5"
    assert info["ALLELE_RET"] == "HLA-B*08:01"
    assert info["PRESENT"] == "lost_to_hla_loh"
    assert info.get("ALLELE_LOST") is True


def test_vcf_omits_declared_fields_on_rows_that_do_not_have_them():
    """An ordinary row must not gain empty keys; `vcf_info` drops anything ending in '='."""
    row = {"event_id": "E2", "class": "snv", "gene": "G", "binding_tier": "non"}
    info = _info(row)
    for k in ("BINDTIER_RET", "MNVCODON", "EPIPHASE", "MHCFLURRY", "PRESENT"):
        assert k not in info
    assert "ALLELE_LOST" not in info
    assert info["BINDTIER"] == "non"


def test_vcf_declares_every_info_key_it_emits():
    """A key emitted without a header line is undefined INFO to a strict reader."""
    declared = {k for k, _n, _t, _d in make_truth_bundle.VCF_HEADER_LINES}
    declared |= {"FLAGPOST", "CHR1TO6", "SPLICE_CAUSAL"}
    row = {"event_id": "E3", "class": "mnv", "subclass": "mnv_same_codon", "gene": "G",
           "mnv_codon": "248", "mnv_components": "chr1:100:G>T,chr1:101:C>T",
           "mnv_split_aa_changes": "A248S,A248V", "mnv_split_mistranslates": "True",
           "epitope_phase": "trans", "epitope_germline_variant": "chr1:90:A>G",
           "epitope_germline_hap": "1", "epitope_true_peptide": "CTELKLSDY",
           "epitope_phantom_peptide": "CTELKLSDF", "mhcflurry_aff_nM": "812.4",
           "predictor_concordance": "netmhcpan_only", "presentation_class": "presented",
           "binding_tier_retained": "weak", "flagpost": "True", "chr1to6": "True"}
    emitted = {k for k in _info(row)}
    assert emitted <= declared, f"undeclared INFO keys: {sorted(emitted - declared)}"
    assert "MNV_SPLIT_MISTRANSLATES" in emitted


def test_declared_fields_are_all_reachable_from_place():
    """Every field a specialised designer sets must be in DECLARED_FIELDS or it never leaves the
    candidate and the truth table silently lacks it."""
    for k in ("mnv_codon", "mnv_components", "mnv_split_mistranslates", "epitope_phase",
              "epitope_true_peptide", "epitope_phantom_peptide", "mhcflurry_aff_nM",
              "predictor_concordance"):
        assert k in DECLARED_FIELDS


def _run():
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    bad = 0
    for fn in fns:
        try:
            fn()
            print(f"  ok   {fn.__name__}")
        except AssertionError as exc:
            bad += 1
            print(f"  FAIL {fn.__name__}: {exc}")
    print(f"\n{len(fns) - bad}/{len(fns)} passed")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(_run())


# --------------------------------------------------------------------------- the indel ladder
from igi_catalog.indel_ladder import IndelLadder, bins_from_cfg, lengths_in   # noqa: E402
from igi_catalog.release_id import (SCHEMA_VERSION, catalog_digest,           # noqa: E402
                                    catalog_id, stamp)


def test_inframe_indels_of_1_and_2_bp_cannot_exist():
    """The ladder must report these cells as structurally empty, not as a shortfall of 0/10."""
    assert lengths_in(1, 1, "inframe") == []
    assert lengths_in(2, 2, "inframe") == []
    assert lengths_in(3, 3, "inframe") == [3]
    # and the mirror: no frameshift is a multiple of three
    assert lengths_in(3, 3, "frameshift") == []
    assert lengths_in(1, 1, "frameshift") == [1]


def test_every_ladder_length_belongs_to_its_frame_class():
    for lo, hi in ((4, 10), (11, 20), (21, 50), (51, 120)):
        for L in lengths_in(lo, hi, "frameshift"):
            assert lo <= L <= hi and L % 3 != 0, L
        for L in lengths_in(lo, hi, "inframe"):
            assert lo <= L <= hi and L % 3 == 0, L


def test_wide_bins_are_thinned_not_enumerated_whole():
    """A bin spanning 70 lengths must not demand 70 distinct designs."""
    assert len(lengths_in(51, 120, "frameshift")) <= 24
    assert len(lengths_in(51, 120, "inframe")) <= 24


def test_vaf_tolerance_separates_the_rungs():
    """Adjacent rungs must not overlap, or two rungs silently become one."""
    steps = [0.02, 0.05, 0.10, 0.20, 0.40]
    windows = [(s - IndelLadder.tolerance(s), s + IndelLadder.tolerance(s)) for s in steps]
    for (lo1, hi1), (lo2, hi2) in zip(windows, windows[1:]):
        assert hi1 <= lo2 + 1e-9, f"rungs overlap: {hi1} > {lo2}"


def test_the_measured_ds01_floor_is_refused_for_the_2_percent_rung():
    """0.042 is subclone A1 at a diploid locus in IGI-SYN-SEQ-01. Accepting it as the 2 % rung is
    the collapse the tolerance exists to prevent; it is a fine 5 % rung."""
    assert abs(0.042 - 0.02) > IndelLadder.tolerance(0.02)
    assert abs(0.042 - 0.05) <= IndelLadder.tolerance(0.05)


def test_bins_from_cfg_skips_malformed_entries():
    cfg = {"size_bins": [{"label": "1", "min": 1, "max": 1}, {"label": "bad"}, {"nope": 1}]}
    assert bins_from_cfg(cfg) == [("1", 1, 1)]


def test_design_yaml_ladder_is_self_consistent():
    """Every bin in the shipped design must be non-empty for at least one frame class."""
    import yaml
    doc = yaml.safe_load(open(os.path.join(CATALOG, "design.yaml")))
    bins = bins_from_cfg(doc["indel_ladder"])
    assert bins, "no size bins configured"
    for label, lo, hi in bins:
        reachable = lengths_in(lo, hi, "frameshift") or lengths_in(lo, hi, "inframe")
        assert reachable, f"bin {label} admits no indel at all"
    steps = doc["indel_ladder"]["vaf_steps"]
    assert steps == sorted(steps) and len(set(steps)) == len(steps)


# --------------------------------------------------------------------------- catalog identity
def test_catalog_id_is_stable_and_moves_with_the_design():
    design = {"version": 1, "counts": {"a": 1}}
    paths = {}
    a = catalog_id(design, paths, dataset="DS1")
    assert a == catalog_id(design, paths, dataset="DS1")
    assert a != catalog_id(design, paths, dataset="DS2")
    assert a != catalog_id({"version": 1, "counts": {"a": 2}}, paths, dataset="DS1")


def test_catalog_id_covers_shared_design_blocks_not_just_one_dataset():
    """A change to a shared block changes every dataset's catalog, so it must change every id."""
    base = {"counts": {"snv_nonsense": 60}, "datasets": {"DS1": {}, "DS2": {}}}
    moved = {"counts": {"snv_nonsense": 61}, "datasets": {"DS1": {}, "DS2": {}}}
    assert catalog_id(base, {}, dataset="DS1") != catalog_id(moved, {}, dataset="DS1")


def test_stamp_round_trips_the_fields_a_scorer_reads():
    s = stamp("IGI-SYN-SEQ-01", "abc123", "def456")
    fields = dict(kv.split("=", 1) for kv in s.split())
    assert fields["dataset"] == "IGI-SYN-SEQ-01"
    assert fields["catalog_id"] == "abc123"
    assert fields["catalog_digest"] == "def456"
    assert int(fields["schema"]) == SCHEMA_VERSION


def test_catalog_digest_changes_with_content_and_ignores_order():
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        p1, p2 = os.path.join(d, "a.tsv"), os.path.join(d, "b.tsv")
        open(p1, "w").write("x")
        open(p2, "w").write("y")
        assert catalog_digest([p1, p2]) == catalog_digest([p2, p1])
        open(p2, "w").write("z")
        assert catalog_digest([p1, p2]) != catalog_digest([p1])


# --------------------------------------------------------------------------- realised counts
import realised_counts                                                        # noqa: E402


def test_realised_status_is_three_valued():
    """"No alt reads" and "no reads at all" are different statements.

    An exome-only measurement says nothing about an intronic variant, and folding that into the same
    flag as a genuine designed absence would turn "we did not look" into "it is not there".
    """
    def status(total_alt, covered):
        if total_alt > 0:
            return "present"
        return "absent_though_covered" if covered else "uncovered"
    assert status(5, 1) == "present"
    assert status(0, 1) == "absent_though_covered"
    assert status(0, 0) == "uncovered"


def test_rna_counts_match_clone_descendants_and_haplotype():
    """A transcript copy carries the variant only when its clone descends from the variant's and its
    haplotype matches -- the same rule a genomic interval obeys."""
    import tempfile
    realised_counts.DESC = {"A": {"A", "A1"}, "T": {"T", "A", "A1", "B"}}
    with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as fh:
        fh.write("rec\tid\tsource\tgene\tclone\thap\tobserved_pairs\n")
        fh.write("r1\tENST1.1|A|hap0\tref\tG\tA\t0\t100\n")    # carries: clone A, hap 0
        fh.write("r2\tENST1.1|A|hap1\tref\tG\tA\t1\t100\n")    # wrong haplotype
        fh.write("r3\tENST1.1|T|hap0\tref\tG\tT\t0\t200\n")    # T is not a descendant of A
        fh.write("r4\tENST1.1|A1|hap0\tref\tG\tA1\t0\t50\n")   # A1 descends from A
        path = fh.name
    sites = [{"chrom": "chr1", "pos": "100", "transcript": "ENST1.1", "clone": "A", "haplotype": "0"}]
    out = realised_counts.rna_counts(path, sites)
    os.unlink(path)
    alt, total = out["chr1:100"]
    assert total == 450.0
    assert alt == 150.0          # r1 + r4 only


def test_rna_counts_tolerate_a_missing_transcript():
    import tempfile
    realised_counts.DESC = {"T": {"T"}}
    with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as fh:
        fh.write("rec\tid\tsource\tgene\tclone\thap\tobserved_pairs\n")
        fh.write("r1\tENSTOTHER.1|T|hap0\tref\tG\tT\t0\t10\n")
        path = fh.name
    sites = [{"chrom": "chr1", "pos": "1", "transcript": "ENSTMISSING.1", "clone": "T",
              "haplotype": "0"}]
    out = realised_counts.rna_counts(path, sites)
    os.unlink(path)
    assert out.get("chr1:1", [0.0, 0.0])[1] == 0.0


# --------------------------------------------------------------------------- NMD in the RNA reads
from igi_catalog.rna import (NMD_RETAINED_FRACTION, _apply_ase,                # noqa: E402
                             _apply_nmd, haplotype_split)


def test_nmd_degrades_the_mutant_haplotype_without_renormalising():
    """Decay destroys transcripts; it does not hand them to the other allele.

    If the split were renormalised the gene's total output would be unchanged and an NMD target
    would be indistinguishable from an NMD escape in the reads -- which is the state this fixes.
    """
    frac = _apply_nmd((0.5, 0.5), 0, 0.25)
    assert frac == (0.125, 0.5)
    assert sum(frac) < 1.0, "renormalising would hide the decay"
    assert _apply_nmd((0.5, 0.5), 1, 0.25) == (0.5, 0.125)


def test_nmd_is_a_no_op_without_a_sensitive_haplotype():
    for hap in (None, "", 2, -1):
        assert _apply_nmd((0.5, 0.5), hap, 0.25) == (0.5, 0.5)


def test_nmd_cannot_resurrect_a_lost_haplotype():
    """A haplotype with no copies stays at zero rather than becoming a small positive number."""
    assert _apply_nmd((0.0, 1.0), 0, 0.25) == (0.0, 1.0)


def test_nmd_retained_fraction_is_a_fraction():
    assert 0.0 < NMD_RETAINED_FRACTION < 1.0
    # clamped, so a mis-set design value cannot invert the effect
    assert _apply_nmd((0.5, 0.5), 0, 5.0) == (0.5, 0.5)
    assert _apply_nmd((0.5, 0.5), 0, -1.0) == (0.0, 0.5)


def test_ase_and_nmd_compose_in_that_order():
    """ASE is a declared design override; NMD is a biological consequence applied to the result."""
    after_ase = _apply_ase((0.5, 0.5), "dominant", 0)
    assert abs(after_ase[0] - 0.9) < 1e-9 and abs(after_ase[1] - 0.1) < 1e-9
    after_nmd = _apply_nmd(after_ase, 0, 0.25)
    assert abs(after_nmd[0] - 0.225) < 1e-9 and abs(after_nmd[1] - 0.1) < 1e-9


def test_design_yaml_declares_the_nmd_fraction():
    import yaml
    doc = yaml.safe_load(open(os.path.join(CATALOG, "design.yaml")))
    assert 0.0 < float(doc["rna"]["nmd_retained_fraction"]) < 1.0


# --------------------------------------------------------------------------- isoform-inclusive TPM
#
# `gene_tpm` sums every annotated isoform. The RNA reads come only from the isoforms whose exons
# contain the variant, each at its own cohort TPM. Measured over 400 sampled coding bases of the real
# GENCODE v37 annotation against the TCGA-BRCA basal baseline, the ratio has median 0.93 but p10 0.53
# and a minimum of 0.015 -- CTNND1 declares 87.3 TPM at a position only 6.1 TPM of isoform can carry.
def _expression(tmp_path, tx, rows):
    import gzip
    p = os.path.join(str(tmp_path), "tpm.tsv.gz")
    with gzip.open(p, "wt") as fh:
        fh.write("transcript\tmean_tpm\n")
        for tid, v in rows:
            fh.write(f"{tid}\t{v}\n")
    from igi_catalog.expression import Expression
    return Expression(p, tx)


def _two_isoform_gene():
    """One gene, two isoforms: the long one has a cassette exon the short one splices out."""
    long_t = Transcript(tid="ENST_LONG.1", gene_id="G1", gene_name="GX", gene_type="protein_coding",
                        chrom="chr1", strand="+", start=100, end=900,
                        exons=[(100, 200), (400, 500), (800, 900)],
                        cds=[(150, 200), (400, 500), (800, 850)], tags=["basic"], level=1)
    short_t = Transcript(tid="ENST_SHORT.1", gene_id="G1", gene_name="GX", gene_type="protein_coding",
                         chrom="chr1", strand="+", start=100, end=900,
                         exons=[(100, 200), (800, 900)],
                         cds=[(150, 200), (800, 850)], tags=["basic"], level=1)
    return {t.tid: t for t in (long_t, short_t)}


def test_isoform_inclusive_tpm_excludes_isoforms_that_splice_the_position_out(tmp_path):
    tx = _two_isoform_gene()
    expr = _expression(tmp_path, tx, [("ENST_LONG", 10.0), ("ENST_SHORT", 90.0)])
    assert expr.gene("G1") == 100.0

    # chr1:450 is inside the cassette exon, which only the long isoform has
    iso = expr.isoform_inclusive("G1", 450)
    assert iso["exonic_tpm"] == 10.0, "the short isoform carries no read for this base"
    assert iso["coding_tpm"] == 10.0
    assert iso["n_isoforms_exonic"] == 1 and iso["n_isoforms"] == 2
    assert iso["fraction"] == 0.1, "gene_tpm overstates this variant tenfold"

    # chr1:450 vs chr1:180, a constitutive base: both isoforms carry it
    shared = expr.isoform_inclusive("G1", 180)
    assert shared["exonic_tpm"] == 100.0 and shared["fraction"] == 1.0


def test_isoform_inclusive_separates_exonic_from_coding(tmp_path):
    """A base in a UTR is transcribed and sequenced but cannot change a peptide."""
    tx = _two_isoform_gene()
    expr = _expression(tmp_path, tx, [("ENST_LONG", 10.0), ("ENST_SHORT", 90.0)])
    utr = expr.isoform_inclusive("G1", 120)      # exon 1 starts at 100, CDS at 150
    assert utr["exonic_tpm"] == 100.0
    assert utr["coding_tpm"] == 0.0 and utr["n_isoforms_coding"] == 0


def test_isoform_inclusive_spans_an_indel(tmp_path):
    """An allele that reaches into the cassette exon is carried by the long isoform."""
    tx = _two_isoform_gene()
    expr = _expression(tmp_path, tx, [("ENST_LONG", 10.0), ("ENST_SHORT", 90.0)])
    # 20 bases ending at 399 touch no exon; extend one more and the cassette exon is reached
    assert expr.isoform_inclusive("G1", 380, span=20)["n_isoforms_exonic"] == 0
    assert expr.isoform_inclusive("G1", 380, span=21)["n_isoforms_exonic"] == 1


def test_isoform_inclusive_uses_the_same_fallback_as_the_read_builder(tmp_path):
    """An isoform absent from the TPM table inherits the gene mean, exactly as rna.py's
    `expr.transcript(t.tid, t.gene_id)` does. Modelling it any other way would make this column
    disagree with the reads it exists to describe."""
    tx = _two_isoform_gene()
    expr = _expression(tmp_path, tx, [("ENST_SHORT", 90.0)])      # the long isoform is unquantified
    assert expr.transcript("ENST_LONG.1", "G1") == 90.0
    assert expr.isoform_inclusive("G1", 450)["exonic_tpm"] == 90.0


def test_isoform_tpm_is_declared_in_the_vcf_header():
    declared = {k for k, _n, _t, _d in make_truth_bundle.VCF_HEADER_LINES}
    for key in ("ISOTPM", "ISOCODTPM", "ISOFRAC", "NISOCARRY", "NISO"):
        assert key in declared, f"{key} is emitted but never declared"


def test_isoform_tpm_reaches_the_vcf_info():
    info = make_truth_bundle.vcf_info({
        "event_id": "SNV-1", "gene_tpm": "87.3", "isoform_exonic_tpm": "6.1",
        "isoform_coding_tpm": "6.1", "isoform_tpm_fraction": "0.0699",
        "n_isoforms_carrying": "12", "n_isoforms": "41"})
    assert "TPM=87.3" in info and "ISOTPM=6.1" in info
    assert "ISOFRAC=0.0699" in info and "NISOCARRY=12" in info and "NISO=41" in info


# --------------------------------------------------------------------------- CDS-edge placement
#
# Found 2026-11-26 by the LENS indel reviewer: six designed insertions whose alt allele no caller
# could see, all 1-2 bp from a CDS edge. `_make_candidate` offered the deletion first and the
# insertion only when the deletion failed -- and a deletion fails when it runs off the end of a CDS
# segment. Measured over 14,355 sampled coding positions, a deletion resolves at 99.3% of sites more
# than 20 bp from an edge and 60.5% within 2 bp, while an insertion resolves at 100% everywhere, so
# try-order converted "the deletion did not fit" into "emit an insertion". In the shipped catalogs
# 59% (ds-01) and 74% (ds-02) of insertions sat within 5 bp of an edge, against 3-6% of deletions and
# substitutions. The class matters because STAR aligns such an insertion as a shifted splice junction
# with the inserted bases as mismatches and no I in the CIGAR.
from igi_catalog.context import ContextAnnotator                              # noqa: E402


def test_cds_edge_class_splits_the_aligner_hostile_band():
    f = ContextAnnotator.cds_edge_class
    assert f({"cds_edge_bp": 0}) == "cds_edge_0_2"
    assert f({"cds_edge_bp": 2}) == "cds_edge_0_2"
    assert f({"cds_edge_bp": 3}) == "cds_edge_3_5"
    assert f({"cds_edge_bp": 10}) == "cds_edge_6_10"
    assert f({"cds_edge_bp": 11}) == "cds_interior"
    assert f({"cds_edge_bp": None}) == "non_coding"
    assert f({}) == "non_coding"


def test_cds_edge_class_is_independent_of_the_exclusive_stratum():
    """A site can be a homopolymer AND an exon edge; `context` reports only the first. That is why
    this is a separate column rather than another `stratum` value."""
    f = {"on_target": True, "segdup": False, "homopolymer_run": 8,
         "germline_hets_within_30bp": 0, "cds_edge_bp": 1, "repeat": None}
    assert ContextAnnotator.stratum(f) == "homopolymer"
    assert ContextAnnotator.cds_edge_class(f) == "cds_edge_0_2"


def test_cds_edge_is_declared_in_the_vcf_header():
    declared = {k for k, _n, _t, _d in make_truth_bundle.VCF_HEADER_LINES}
    assert "CDSEDGE" in declared
    info = make_truth_bundle.vcf_info({"event_id": "IND-1", "cds_edge_class": "cds_edge_0_2"})
    assert "CDSEDGE=cds_edge_0_2" in info


def test_insertion_is_not_a_fallback_for_a_failed_deletion():
    """The regression itself: the indel branch must commit to ONE class before the position is
    tested. If both are appended, a position where only the insertion resolves emits an insertion,
    which is what concentrated insertions at CDS edges."""
    import inspect
    src = inspect.getsource(SnvIndelDesigner._make_candidate)
    body = src[src.index('if "indel" in kinds'):]
    # exactly one of the two alleles is appended per call, under a coin flip
    assert "self.rng.random() < 0.5" in body
    assert body.count("tries.append") == 2, "both branches still appended unconditionally"
    assert "else:" in body, "the insertion must be the alternative, not the fallback"


def test_edge_stress_class_is_declared():
    """The stress class is kept, but as a counted and labelled set rather than an unmarked majority
    of the insertion lane."""
    import yaml
    from igi_catalog.indel_ladder import IndelLadder
    doc = yaml.safe_load(open(os.path.join(CATALOG, "design.yaml")))
    assert int(doc["indel_edge_stress"]["insertion_at_cds_edge"]) > 0
    assert hasattr(IndelLadder, "design_edge_stress")


# --------------------------------------------------------------------------- the per-variant tier
def test_stop_codon_counts_as_coding():
    """GENCODE's CDS excludes the stop codon, so a stop-loss variant sits outside `t.cds` and every
    isoform looked non-coding there. Before this fix all 10 of the worst tier drops in both shipped
    catalogs were stop-loss: VTCN1 scored 0.00 against a gene TPM of 106.6, carrying a designed
    strong binder. CodingModel already appends these three bases; the two have to agree on what
    coding means."""
    from igi_catalog.expression import Expression
    plus = Transcript(tid="P.1", gene_id="G", gene_name="GP", gene_type="protein_coding",
                      chrom="chr1", strand="+", start=1, end=900,
                      exons=[(100, 900)], cds=[(150, 500)], tags=[], level=1)
    segs = Expression._cds_with_stop(plus)
    assert (501, 503) in segs, "the three bases after the CDS are the stop codon"
    minus = Transcript(tid="M.1", gene_id="G", gene_name="GM", gene_type="protein_coding",
                       chrom="chr1", strand="-", start=1, end=900,
                       exons=[(100, 900)], cds=[(150, 500)], tags=[], level=1)
    assert (147, 149) in Expression._cds_with_stop(minus), "on the minus strand the stop is upstream"


def test_stop_loss_variant_is_coding_in_isoform_inclusive(tmp_path):
    tx = _two_isoform_gene()      # CDS ends at 850 on both isoforms, exons run to 900
    expr = _expression(tmp_path, tx, [("ENST_LONG", 10.0), ("ENST_SHORT", 90.0)])
    at_stop = expr.isoform_inclusive("G1", 851)          # first base of the stop codon
    assert at_stop["coding_tpm"] == 100.0 and at_stop["n_isoforms_coding"] == 2
    past_stop = expr.isoform_inclusive("G1", 860)        # 3' UTR: exonic but not coding
    assert past_stop["exonic_tpm"] == 100.0 and past_stop["coding_tpm"] == 0.0


def test_per_variant_tier_comes_from_the_coding_isoforms(tmp_path):
    """The point of the column: a variant's tier is a property of the variant, not of the gene it was
    assigned to at design time. Measured on the shipped catalogs, 14.6% (ds-01) and 14.2% (ds-02) of
    coding variants drop at least one tier, and 15 per dataset carry a designed binder that falls to
    T0 -- SEM1 worst at gene 340.0 TPM against 0.02 TPM of coding isoform."""
    from igi_catalog.expression import Expression
    tx = _two_isoform_gene()
    expr = _expression(tmp_path, tx, [("ENST_LONG", 10.0), ("ENST_SHORT", 90.0)])
    assert Expression.tier(expr.gene("G1")) == "T100"
    # the cassette exon is coding only in the 10 TPM isoform
    iso = expr.isoform_inclusive("G1", 450)
    assert Expression.tier(iso["coding_tpm"]) == "T10", "the gene is T100, this variant is not"


def test_per_variant_tier_is_declared_in_the_vcf():
    declared = {k for k, _n, _t, _d in make_truth_bundle.VCF_HEADER_LINES}
    assert "EXPTIER_ISO" in declared
    info = make_truth_bundle.vcf_info({"event_id": "SNV-1", "expression_tier": "T100",
                                       "expression_tier_isoform": "T0"})
    assert "EXPTIER=T100" in info and "EXPTIER_ISO=T0" in info


# --------------------------------------------------------------------------- claim vs normalisation
class _RepeatGenome:
    """chr1 is a run of A from 1 to 1000, so every insertion of A left-aligns to position 1."""
    def seq(self, chrom, start0, end1):
        return "A" * (end1 - start0)


class _ClaimOnly(SnvIndelDesigner):
    """Just enough of a designer to reach the claim. `env` is absent on purpose: if `place` gets past
    the claim it raises AttributeError, which is how the test tells 'claimed' from 'refused'."""
    def __init__(self):
        import collections
        self.claimed = collections.defaultdict(set)
        self.env = type("E", (), {"genome": _RepeatGenome()})()


def test_two_indels_that_left_align_together_cannot_both_be_placed():
    """The bug that emptied chr8 of IGI-SYN-SEQ-01 and chr13 of IGI-SYN-SEQ-02 in release-20261126.

    Inside a homopolymer two insertions anchored at different bases normalise to the SAME leftmost
    position. Claiming the designer's anchor let both through; the genome builder then refused the
    second as `overlapping_edit` and the whole shard died, taking three acceptance stages with it.
    """
    d = _ClaimOnly()
    first = {"chrom": "chr1", "pos": 40, "ref": "A", "alt": "AA"}
    second = {"chrom": "chr1", "pos": 44, "ref": "A", "alt": "AAAA"}
    assert left_align(_RepeatGenome(), "chr1", 40, "A", "AA")[0] == 1
    assert left_align(_RepeatGenome(), "chr1", 44, "A", "AAAA")[0] == 1
    try:
        d.place(first, "T", "x")
    except AttributeError:
        pass                      # claimed, then fell over on the stubbed env -- that is a placement
    else:
        raise AssertionError("the first event should have been claimed")
    assert d.place(second, "T", "x") is None, "it normalises onto the first; it must be refused"


def test_the_claim_still_covers_the_designer_anchor():
    """Normalising before claiming must not shrink the reservation to the leftmost span alone: the
    consequence was computed at the designer's anchor and a later event may not sit on it."""
    d = _ClaimOnly()
    try:
        d.place({"chrom": "chr1", "pos": 40, "ref": "A", "alt": "AA"}, "T", "x")
    except AttributeError:
        pass
    assert 40 in d.claimed["chr1"] and 1 in d.claimed["chr1"], "both ends of the shift are reserved"


# --------------------------------------------------------------------------- fusion frame
class _FlatGenome:
    """A chromosome whose base at 1-based position p is "ACGT"[p % 4] -- enough for frame arithmetic,
    and non-repeating so a translation is not all one residue."""
    def seq(self, chrom, start0, end1):
        return "".join("ACGT"[(p + 1) % 4] for p in range(start0, end1))


def _fusion_partners(tag, five_len, three_first_len):
    """A 5' partner whose first CDS segment is `five_len` bases, and a 3' partner whose FIRST segment
    is `three_first_len` -- so the retained second segment begins at phase (three_first_len % 3)."""
    from igi_catalog.fusion_core import prefix_cache_clear
    prefix_cache_clear()
    t5 = Transcript(tid=f"F5.{tag}", gene_id="G5", gene_name="FIVE", gene_type="protein_coding",
                    chrom="chr1", strand="+", start=1000, end=9000,
                    exons=[(1000, 1000 + five_len - 1), (3000, 3600)],
                    cds=[(1000, 1000 + five_len - 1), (3000, 3600)], tags=[], level=1)
    t3 = Transcript(tid=f"F3.{tag}", gene_id="G3", gene_name="THREE", gene_type="protein_coding",
                    chrom="chr2", strand="+", start=1000, end=9000,
                    exons=[(1000, 1000 + three_first_len - 1), (5000, 5600)],
                    cds=[(1000, 1000 + three_first_len - 1), (5000, 5600)], tags=[], level=1)
    return t5, t3


def test_in_frame_means_the_three_prime_partner_reads_in_its_own_frame():
    """The LENS fusion reviewer's finding. `len(left) % 3 == 0` only says the join is codon-aligned on
    the 5' side; the retained 3' segment starts wherever its exon does, which is usually not a codon
    boundary of its own transcript. Measured on the shipped catalogs the old test was wrong on 12 of 20
    events in ds-01 and 10 of 20 in ds-02, in both directions."""
    from igi_catalog.fusion_core import build_fusion
    g = _FlatGenome()
    # 3' partner's first segment is 10 bases, so the retained second segment begins at phase 1
    t5, t3 = _fusion_partners("a", five_len=9, three_first_len=10)
    f = build_fusion(g, t5, 1, t3, 1)
    assert f["cds_5p_len"] % 3 == 0, "the join IS codon-aligned on the 5' side"
    assert f["three_prime_phase"] == 1
    assert f["in_frame"] is False, "but the 3' partner is read one base out of its native frame"
    # shift the 5' partner by one base and the same junction becomes genuinely in frame
    t5b, t3b = _fusion_partners("b", five_len=10, three_first_len=10)
    f2 = build_fusion(g, t5b, 1, t3b, 1)
    assert f2["cds_5p_len"] % 3 == 1 and f2["three_prime_phase"] == 1
    assert f2["in_frame"] is True, "5' offset now matches the 3' partner's phase"


def test_a_codon_aligned_three_prime_partner_is_unaffected():
    """When the retained 3' segment happens to start on a codon boundary the two definitions agree,
    which is why the defect was invisible on the events that did line up."""
    from igi_catalog.fusion_core import build_fusion
    g = _FlatGenome()
    t5, t3 = _fusion_partners("c", five_len=9, three_first_len=9)
    f = build_fusion(g, t5, 1, t3, 1)
    assert f["three_prime_phase"] == 0 and f["in_frame"] is True


def test_the_fused_tail_is_the_partners_own_protein_when_in_frame():
    """The property the label is supposed to stand for: an in-frame fusion's tail is wild-type 3'
    partner sequence, so its peptides are self. That is the test the reviewer applied against the
    GENCODE proteome, run here against the partner's own translation."""
    from igi_catalog.fusion_core import build_fusion, three_prime_cds
    g = _FlatGenome()
    t5, t3 = _fusion_partners("d", five_len=10, three_first_len=10)
    f = build_fusion(g, t5, 1, t3, 1)
    assert f["in_frame"] is True
    parent = translate(three_prime_cds(g, t3, 0)).split("*")[0]      # the 3' partner's own protein
    tail = f["protein"][f["junction_codon"] + 1:]                    # past the chimeric junction codon
    assert tail and tail[:8] in parent, "the tail is wild-type partner protein"


# --------------------------------------------------------------------------- SV insertion rows
class _StubClones:
    wgd = False
    def retained_haplotypes(self, *a): return [0]
    def vaf(self, *a, **k): return (0.5, {"T": 1}, 2.0)
    def ccf(self, clone): return 1.0
    def clonality_tier(self, *a): return "clonal"


def _insertion_row():
    """One non-coding INS straight out of `make_sv`, with only the collaborators it touches."""
    import random
    from igi_catalog.structural import StructuralDesigner
    d = object.__new__(StructuralDesigner)
    d.rng = random.Random(7)
    d.ds = "DS"; d.cfg = {}; d.events = []
    d.next_id = lambda prefix: f"DS-{prefix}-0001"
    d.genes = [Transcript(tid="T.1", gene_id="G", gene_name="GENE", gene_type="protein_coding",
                          chrom="chr1", strand="+", start=1, end=9000, exons=[(1, 9000)],
                          cds=[(100, 900)], tags=[], level=1)]
    d.env = type("E", (), {"genome": type("G", (), {"lengths": {"chr1": 50_000_000}})(),
                           "clones": _StubClones(), "expr": None})()
    d._captured = lambda chrom, pos: False
    return d.make_sv("INS", "T", coding=False)


def test_an_insertion_row_has_no_reference_span():
    """Reported by the LENS structural-variant reviewer: mobile-element rows published a start/end
    pair spanning kilobases to megabases and a `size` that was that span, not the element -- a 382 bp
    AluY shipped as size=1009517, an L1HS of 6033 as size=25380. `realise` was never fooled (it keeps
    start..end as reference and inserts at `start`, so the reads are right) but the truth row was
    unusable. END=POS and SVLEN=inserted length is the VCF convention, and `derived.py` already shapes
    its viral insertions that way."""
    import re as _re
    ev = _insertion_row()
    assert ev is not None
    m = _re.match(r"<([^:]+):(\d+)>", ev["inserted_sequence"])
    assert m, ev["inserted_sequence"]
    assert ev["end"] == ev["start"], "an insertion does not span reference"
    assert ev["end_chrom"] == ev["chrom"]
    assert ev["size"] == int(m.group(2)), f'size {ev["size"]} is not the {m.group(1)} length'


def test_other_sv_types_still_report_their_reference_span():
    """The INS fix must not touch DEL/DUP/INV, whose `size` IS the span they cover."""
    import random
    from igi_catalog.structural import StructuralDesigner
    d = object.__new__(StructuralDesigner)
    d.rng = random.Random(11)
    d.ds = "DS"; d.cfg = {}; d.events = []; d.next_id = lambda p: f"DS-{p}-0002"
    d.genes = [Transcript(tid="T.1", gene_id="G", gene_name="GENE", gene_type="protein_coding",
                          chrom="chr1", strand="+", start=1, end=9000, exons=[(1, 9000)],
                          cds=[(100, 900)], tags=[], level=1)]
    d.env = type("E", (), {"genome": type("G", (), {"lengths": {"chr1": 50_000_000}})(),
                           "clones": _StubClones(), "expr": None})()
    d._captured = lambda chrom, pos: False
    ev = d.make_sv("DEL", "T", coding=False)
    assert ev["size"] == ev["end"] - ev["start"] > 0


# --------------------------------------------------------------------------- splice truth bundle
def test_the_bundle_ships_every_splice_event_not_half_of_them(tmp_path):
    """The bundle copied `splice_causal.tsv` to `splice_events.tsv`. That file is the 15 causal SNVs;
    the 15 tumour-associated isoform switches have no causal variant and lived only inside
    `expression.tumor_bulk.tsv`. A scorer reading the bundle scored splice recall against half the
    design, got a plausible number, and had no way to learn the other half was in the reads.
    Reported by the LENS splice reviewer."""
    import csv, os
    cat = tmp_path / "cat"
    cat.mkdir()
    with open(cat / "DS.expressed.tsv", "w") as fh:
        fh.write("event_id\tdataset\tclass\tsubclass\tgene\ttranscript\tnormal_tissue_tpm_p95\n")
        fh.write("DS-SPL-0001\tDS\tsplice\ttumor_specific\tGA\tT1.1\t0.4\n")
        fh.write("DS-SPL-0016\tDS\tsplice\ttumor_associated\tGB\tT2.1\t1.2\n")
        fh.write("DS-CTA-0001\tDS\tcta\ttumor_wide\tGC\tT3.1\t0.0\n")
    with open(cat / "DS.splice_causal.tsv", "w") as fh:
        fh.write("event_id\tgene\ttranscript\tchrom\tpos\n")
        fh.write("DS-SPLC-0001\tGA\tT1.1\tchr1\t5000\n")
    notes = []
    n = make_truth_bundle.write_splice_events("DS", str(cat), str(tmp_path), notes)
    assert n == 2, "both subclasses, and nothing that is not a splice event"
    got = list(csv.DictReader(open(tmp_path / "splice_events.tsv"), delimiter="\t"))
    by_id = {r["event_id"]: r for r in got}
    assert set(by_id) == {"DS-SPL-0001", "DS-SPL-0016"}
    assert by_id["DS-SPL-0001"]["causal_event_id"] == "DS-SPLC-0001"
    assert by_id["DS-SPL-0001"]["causal_pos"] == "5000"
    assert by_id["DS-SPL-0016"]["causal_event_id"] == "", "an isoform switch has no causal variant"
    # the cross-cutting ask: say which columns are intent rather than measurement
    assert by_id["DS-SPL-0016"]["declared_not_measured"] == "normal_tissue_tpm_p95"


def test_the_causal_table_keeps_its_own_name():
    """Both files ship: they answer different questions."""
    assert make_truth_bundle.copy_tables.__doc__
    import inspect
    src = inspect.getsource(make_truth_bundle.copy_tables)
    assert '"splice_causal.tsv": "splice_causal.tsv"' in src
    assert '"splice_causal.tsv": "splice_events.tsv"' not in src


def test_the_vcf_declares_whether_the_best_allele_was_lost():
    """The LENS HLA reviewer's first ask. The retained-allele counterparts reached the VCF earlier;
    `best_allele_is_lost` did not, and it is the flag 30 (ds-01) and 25 (ds-02) antigens turn on.
    It is weaker than PRESENT=lost_to_hla_loh: an event can lose its BEST allele and still keep a
    weaker binder on a retained one, which is `presented`."""
    declared = {k for k, _n, _t, _d in make_truth_bundle.VCF_HEADER_LINES}
    assert {"BINDTIER_RET", "RANKEL_RET", "ALLELE_RET", "PEPTIDE_RET", "ALLELELOST"} <= declared
    info = make_truth_bundle.vcf_info({"event_id": "SNV-1", "best_allele": "HLA-A*01:01",
                                       "best_allele_is_lost": "True",
                                       "best_allele_retained": "HLA-B*38:01",
                                       "presentation_class": "presented"})
    assert "ALLELELOST=True" in info
    assert "PRESENT=presented" in info, "losing the best allele is not the same as being unpresented"


# --------------------------------------------------------------------------- ERV ORF
def test_the_erv_orf_is_the_one_geve_declares_not_the_longest():
    """gEVE gives two lengths per locus: AA_length over the whole locus and Met_AA_length from its
    first methionine -- the interval a consumer translating gEVE reads. They disagree on 98% of the
    33,969 loci (171 -> 35, 128 -> 7). The catalog took the longest M-started ORF across three frames,
    a third answer again, and declared a 169 aa protein against the 10 aa its consumer read. Reported
    by the LENS ERV reviewer."""
    from igi_catalog.expressed_classes import ExpressedClassDesigner
    # frame 0 carries a long ORF; frame 1 carries a short one. Asking for the short length must get it.
    long_orf = "ATG" + "GCT" * 40 + "TAA"
    seq = "G" + long_orf + "TAG" + "ATGGCTGCTGCTTAA"
    got, src = ExpressedClassDesigner.geve_orf(seq, met_aa_length=4)
    assert len(got) == 4 and src == "geve_met_orf", f"{got!r} {src}"
    # with no declared length it falls back to the longest, which is the old behaviour
    got2, src2 = ExpressedClassDesigner.geve_orf(seq, met_aa_length=None)
    assert len(got2) == 41 and src2 == "derived_longest_orf"
    # a declared length nothing matches falls back rather than inventing one
    got3, src3 = ExpressedClassDesigner.geve_orf(seq, met_aa_length=999)
    assert src3 == "derived_longest_orf" and len(got3) == 41


def test_a_locus_shorter_than_a_fragment_is_its_own_subclass():
    """All three ERV recall misses across both shipped datasets had ORF intervals of 30, 99 and 105 bp
    against declared tumour TPMs of 90.7, 54.9 and 115.2. A 30 bp transcript cannot receive a
    2x100 bp fragment, so they were unscoreable by construction. They stay in the design as a declared
    class a recall denominator can exclude."""
    import inspect
    from igi_catalog.expressed_classes import ExpressedClassDesigner
    src = inspect.getsource(ExpressedClassDesigner.design_ervs)
    assert "below_quantification_limit" in src
    assert "orf_bp < 200" in src
    # and the threshold is applied BEFORE a tier slot is spent, or the tier counts come out short
    assert src.index("orf_bp < 200") < src.index('status = "tumor_specific"')


# --------------------------------------------------------------------------- splice junctions
def _splice_stub(strand="+"):
    """A designer with only what the junction helpers touch."""
    from igi_catalog.expressed_classes import ExpressedClassDesigner
    d = object.__new__(ExpressedClassDesigner)
    exons = [(1000, 1099), (2000, 2099), (3000, 3099)]
    t = Transcript(tid="S.1", gene_id="GS", gene_name="SPL", gene_type="protein_coding",
                   chrom="chr1", strand=strand, start=1000, end=3099, exons=exons,
                   cds=[(1000, 1099), (2000, 2099), (3000, 3099)], tags=[], level=1)
    d.env = type("E", (), {"genome": _FlatGenome(), "tx": {"S.1": t},
                           "clones": type("C", (), {"purity": 0.7,
                                                    "ccf": staticmethod(lambda c: 1.0)})()})()
    return d, t


def test_the_junction_convention_is_declared_and_consistent():
    """The reviewer asked for the convention to be stated because the two in circulation differ by one
    and were already causing off-by-ones downstream. Donor is the LAST base of the upstream exon,
    acceptor the FIRST base of the downstream exon, both 1-based forward-strand."""
    d, t = _splice_stub("+")
    # skipping the middle exon joins exon 1 to exon 3
    mut = [(1000, 1099), (3000, 3099)]
    f = d._splice_junction_fields(t, "exon_skip", mut, 2000, 2099, None, 0.4, 1.0)
    assert f["junction_donor_pos"] == 1099, "last base of the upstream exon"
    assert f["junction_acceptor_pos"] == 3000, "first base of the downstream exon"
    assert f["junction_strand"] == "+" and f["n_novel_junctions"] == 1
    assert f["junction_coord_convention"] == "flanking_exon_bases_1based_forward_strand"


def test_a_minus_strand_junction_runs_the_other_way():
    d, t = _splice_stub("-")
    mut = [(1000, 1099), (3000, 3099)]
    f = d._splice_junction_fields(t, "exon_skip", mut, 2000, 2099, None, 0.4, 1.0)
    assert f["junction_donor_pos"] == 3000 and f["junction_acceptor_pos"] == 1099, \
        "on the minus strand the donor is the higher coordinate"


def test_intron_retention_declares_boundaries_and_an_interval_not_a_junction():
    """The reviewer's B2: retention has no junction. It presents as two exon<->intron boundaries, which
    AltAnalyze names as paired E-I/I-E tokens whose coordinates are the boundary, not an intron."""
    d, t = _splice_stub("+")
    mut = [(1000, 1099), (2000, 2999), (3000, 3099)]
    f = d._splice_junction_fields(t, "intron_retention", mut, 2000, 2099, None, 0.4, 1.0)
    assert f["junction_donor_pos"] == "" and f["junction_acceptor_pos"] == ""
    assert f["retained_intron_start"] == 2100 and f["retained_intron_end"] == 2999
    assert f["boundary_exon_intron"] == 2099 and f["boundary_intron_exon"] == 3000
    assert f["scored_as"] == "intron_retention_not_a_junction", "and say how to score it"


def test_the_expected_junction_read_fraction_accounts_for_the_library():
    """B3. The share within a carrying cell is not the share a PSI-like measurement sees: the library
    also holds the clone's non-carriers and the normal fraction."""
    d, t = _splice_stub("+")
    f = d._splice_junction_fields(t, "exon_skip", [(1000, 1099), (3000, 3099)],
                                  2000, 2099, None, 0.40, 0.50)
    assert f["expected_junction_fraction_in_carrier"] == 0.40
    assert f["expected_junction_read_fraction"] == round(0.40 * 0.50 * 0.7, 4)


def test_a_junction_an_isoform_already_uses_is_declared_annotated():
    """An exon skip joins two real annotated exons, so its junction can legitimately exist in normal
    tissue. Five of six exon-skip events per dataset are filtered out on exactly that basis, and the
    reviewer could only call that correct behaviour by looking the junctions up by hand."""
    d, t = _splice_stub("+")
    short = Transcript(tid="S.2", gene_id="GS", gene_name="SPL", gene_type="protein_coding",
                       chrom="chr1", strand="+", start=1000, end=3099,
                       exons=[(1000, 1099), (3000, 3099)], cds=[], tags=[], level=1)
    d.env.tx["S.2"] = short                      # the gene already annotates the skipped form
    f = d._splice_junction_fields(t, "exon_skip", [(1000, 1099), (3000, 3099)],
                                  2000, 2099, None, 0.4, 1.0)
    assert f["junction_annotated_in_gencode"] is True
    assert f["junction_reading_frame"] == 100 % 3, "the phase the junction is actually read in"


# --------------------------------------------------------------------------- SVs reach the RNA
def _sv_gene():
    return Transcript(tid="V.1", gene_id="GV", gene_name="VGENE", gene_type="protein_coding",
                      chrom="chr1", strand="+", start=1000, end=5099,
                      exons=[(1000, 1099), (2000, 2099), (3000, 3099), (4000, 4099)],
                      cds=[(1000, 1099), (2000, 2099), (3000, 3099), (4000, 4099)],
                      tags=[], level=1)


def test_a_deletion_removes_the_exons_it_covers():
    """The LENS structural-variant reviewer's item 1, the one they said blocks their whole lane:
    `rna_assembly.assemble` never loaded svs.tsv, so a DEL that removes three exons of an expressed
    gene changed the DNA and left the gene's transcript untouched."""
    from igi_catalog.transcriptome import sv_exons
    t = _sv_gene()
    out = sv_exons(t, "DEL", 1900, 3200)
    assert out == [(1000, 1099), (4000, 4099)], "both covered exons gone, the others intact"


def test_a_deletion_clipping_an_exon_keeps_the_remnant():
    from igi_catalog.transcriptome import sv_exons
    t = _sv_gene()
    out = sv_exons(t, "DEL", 2050, 3050)
    assert (2000, 2049) in out and (3051, 3099) in out, "partial exons are truncated, not dropped"


def test_a_duplication_repeats_the_covered_exons():
    from igi_catalog.transcriptome import sv_exons
    t = _sv_gene()
    out = sv_exons(t, "DUP", 1900, 2200)
    assert out.count((2000, 2099)) == 2 and len(out) == 5


def test_an_sv_outside_the_exons_has_no_rna_consequence():
    """Distinguishing 'no RNA consequence' from 'not computed' is the point of returning None."""
    from igi_catalog.transcriptome import sv_exons
    assert sv_exons(_sv_gene(), "DEL", 4500, 4800) is None


def test_the_rna_builder_now_loads_the_sv_table():
    import inspect
    from igi_catalog import rna_assembly
    src = inspect.getsource(rna_assembly.assemble)
    assert ".svs.tsv" in src, "the SV table is loaded"
    assert "add_sv_transcript" in src, "and turned into records"


# --------------------------------------------------------------------------- sex-depth check
def test_the_sex_depth_check_takes_the_best_autosome_not_the_first():
    """It stopped at the first window where the depth was truthy, and 0.0001 is truthy. The long-read
    BAMs are per-chromosome subsets -- on ds-01 only chr8, chr17 and chrX carry real depth -- so it
    landed on chr21 or chr4 at 0.00x and divided by it, producing 'chrX 193455.575 against 0.500' and
    failing long-read acceptance on every build since 20261119, identically to three decimals.
    The reads were always right: chrX measures 13.81x against chr8 28.95x in that HiFi normal."""
    import inspect
    from catalog_acceptance_shim import check_src
    src = check_src()
    assert "MIN_AUTOSOMAL_DEPTH" in src, "a thin denominator cannot support a ratio"
    assert "d > best[3]" in src, "scan every autosome and keep the deepest window"
    assert src.index("d > best[3]") < src.index("MIN_AUTOSOMAL_DEPTH = "), \
        "pick the best window before testing it against the floor"
    # below the floor it must not fail the release: there is nothing to compare against
    i = src.index("MIN_AUTOSOMAL_DEPTH = ")
    tail = src[i:]
    assert "not applicable" in tail and 'rep.add(f"sex chromosome depth ({label})", True' in tail
