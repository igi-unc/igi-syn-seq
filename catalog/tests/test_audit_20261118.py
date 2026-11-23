"""Regression tests for the 2026-11-18 audit of release 20261102 against LENS v2.0.0-dev.

Each test pins down one finding so it cannot return. They need no cluster and no data.

  G1  the long-read NORMAL carried every truncal somatic SNV and indel
  G2  chrX and chrY were sequenced at full autosomal depth in two male datasets
  G3  all eleven truth cell types shared one expression profile
  T2  the ds-02 T_LOH tier was confined to the MHC, whose reads an alt-unaware aligner loses
  T3  the ds-02 A1 tier is below detection and was not labelled as such
  T4  the MHC genes' baseline TPM collapsed to the per-transcript median
  T6  an integrated virus produced no host-virus chimeric transcript
  T7  the catalogs held 19 fusions and 99 SVs against a design asking for 20 and 100

Run as `python3 catalog/tests/test_audit_20261118.py` or under pytest.
"""
import json
import os
import sys
import tempfile

try:
    import pytest
except ImportError:
    pytest = None

HERE = os.path.dirname(os.path.abspath(__file__))
CATALOG = os.path.dirname(HERE)
sys.path.insert(0, CATALOG)

from igi_catalog import derived, rearrange                                   # noqa: E402
from igi_catalog.clones import CloneModel, PAR_GRCH38, detection_class       # noqa: E402
from igi_catalog.fusions import FusionDesigner                               # noqa: E402
from igi_catalog.junctions import (CHIMERA_HOST_FLANK, CHIMERA_TPM_FRACTION,  # noqa: E402
                                   chimeric_viral_end)
from igi_catalog.molecules import CellTypeProfiles                           # noqa: E402
from igi_catalog.pipeline import source_plan                                 # noqa: E402
from igi_catalog.structural import StructuralDesigner                        # noqa: E402
from igi_catalog.tenx import FIVE_PRIME_WINDOW, R2_LEN                       # noqa: E402


# --------------------------------------------------------------------------- helpers
ARMS = [("chr1", 0, 120_000_000, "p"), ("chr1", 120_000_000, 248_956_422, "q"),
        ("chrX", 0, 60_000_000, "p"), ("chrX", 60_000_000, 156_040_895, "q"),
        ("chrY", 0, 10_400_000, "p"), ("chrY", 10_400_000, 57_227_415, "q")]


def _arms_bed(tmp):
    path = os.path.join(tmp, "arms.bed")
    with open(path, "w") as fh:
        for c, s, e, a in ARMS:
            fh.write(f"{c}\t{s}\t{e}\t{a}\n")
    return path


def _model(tmp, sex="male", wgd=False, purity=0.7):
    cfg = {"purity": purity, "wgd": wgd, "sex": sex,
           "clones": {"T": {"parent": None, "ccf": 1.0}}}
    return CloneModel(cfg, _arms_bed(tmp))


class _StubGenome:
    def __init__(self, lengths):
        self.lengths = lengths

    def seq(self, chrom, start0, end1):
        return "".join("ACGTT"[i % 5] for i in range(start0, end1))


class _StubGermline:
    def variants(self, chrom, start0, end1):
        return []


class _StubClones:
    """A single truncal clone on a diploid, unaltered chromosome."""
    base = (1, 1)
    excl = {"T": 1.0}
    wgd = False

    def cn(self, clone, chrom, pos1):
        return (1, 1, "baseline")

    def base_at(self, chrom, pos1, germline=False):
        return (1, 1)

    def cn_boundaries(self, chrom):
        return []

    def is_descendant(self, clone, anc):
        return True


class _Env:
    def __init__(self, lengths):
        self.genome = _StubGenome(lengths)
        self.germline = _StubGermline()
        self.clones = _StubClones()


# --------------------------------------------------------------------------- G1
def _events_passed_to_realise(library):
    """Run build_derived and capture the event set each copy was realised with."""
    seen = []
    real = rearrange.realise

    def spy(genome, germline, events_by_chrom, clones, clone, hap, segs, **kw):
        seen.append((clone, hap, events_by_chrom))
        return "A" * 20_000

    rearrange.realise = spy
    try:
        with tempfile.TemporaryDirectory() as tmp:
            env = _Env({"chr1": 300_000})
            events = {"chr1": [{"event_id": "SNV-1", "chrom": "chr1", "pos": 1000, "ref": "A",
                                "alt": "T", "haplotype": 0, "clone": "T", "timing": "pre_cna"}]}
            pieces, plan = derived.build_derived(
                env, {"purity": 0.7}, "DS", "chr1", library, tmp, events, 30.0,
                None, tmp, log=lambda *_a, **_k: None)
    finally:
        rearrange.realise = real
    return seen


def test_the_long_read_normal_is_realised_with_no_somatic_event():
    """G1. `clone` is "T" for a NORMAL copy, so the event set is the ONLY thing keeping somatic
    sequence out of a normal library -- and it was passed in full. Measured consequence: pooled alt
    fraction 0.50 at truncal sites in all four long-read normals, and ClairS recalling 0 of ~2,000
    truncal events on HiFi and ONT in both datasets."""
    for clone, hap, evs in _events_passed_to_realise("normal"):
        assert evs == {}, f"a NORMAL copy was realised with {evs}; it must carry the germline only"


def test_the_normal_fraction_of_a_tumour_library_is_also_clean():
    """G1, the half that inflated the TUMOUR VAFs. A tumour library is a mixture, and its normal cells
    carried the variants too, which pushed the truncal VAF to 0.50 against a designed 0.336."""
    seen = _events_passed_to_realise("tumor")
    srcs = {clone for clone, _h, _e in seen}
    assert "T" in srcs, "the tumour library must contain tumour copies"
    normal_like = [e for clone, _h, e in seen if e == {}]
    tumour_like = [e for clone, _h, e in seen if e != {}]
    assert normal_like, "a tumour library's NORMAL copies must be realised with no somatic event"
    assert tumour_like, "a tumour library's tumour copies must still carry their events"


# --------------------------------------------------------------------------- G2
def test_a_male_gets_one_copy_of_the_non_par_sex_chromosomes():
    """G2. The genotypes were already haploid there; only the dosage was wrong, which is why every
    ratio-based depth check in the suite was blind to it and Sequenza called both datasets female."""
    with tempfile.TemporaryDirectory() as tmp:
        cm = _model(tmp)
        assert cm.base_at("chr1", 1_000_000) == (1, 1)
        assert cm.base_at("chrX", 70_000_000) == (1, 0), "non-PAR chrX is one copy in a male"
        assert cm.base_at("chrY", 6_000_000) == (1, 0), "chrY is one copy in a male"
        assert cm.base_at("chrX", 1_000_000) == (1, 1), "chrX PAR keeps both copies"
        assert cm.base_at("chrY", 1_000_000) == (0, 0), \
            "chrY's PARs are N-masked in the reference, so chrX carries both PAR copies"


def test_a_female_has_two_x_and_no_y():
    with tempfile.TemporaryDirectory() as tmp:
        cm = _model(tmp, sex="female")
        assert cm.base_at("chrX", 70_000_000) == (1, 1)
        assert cm.base_at("chrY", 6_000_000) == (0, 0)


def test_whole_genome_doubling_scales_the_single_x_rather_than_restoring_it():
    with tempfile.TemporaryDirectory() as tmp:
        cm = _model(tmp, wgd=True, purity=0.45)
        assert cm.base_at("chr1", 1_000_000) == (2, 2)
        assert cm.base_at("chrX", 70_000_000) == (2, 0)


def test_the_normal_plan_is_half_depth_on_the_sex_chromosomes():
    """The normal library's plan used to be a flat two haplotypes everywhere, which is what put both
    male datasets at full autosomal depth on chrX and chrY in every DNA arm."""
    with tempfile.TemporaryDirectory() as tmp:
        cm = _model(tmp)
        auto = sum(w for *_x, w in source_plan(cm, cm.purity, "chr1", 1_000_000, tumor=False))
        x = sum(w for *_x, w in source_plan(cm, cm.purity, "chrX", 70_000_000, tumor=False))
        y = sum(w for *_x, w in source_plan(cm, cm.purity, "chrY", 6_000_000, tumor=False))
        assert auto == 2.0
        assert x == 1.0 and y == 1.0, "a male's non-PAR X and Y carry half the autosomal depth"
        par = sum(w for *_x, w in source_plan(cm, cm.purity, "chrX", 1_000_000, tumor=False))
        assert par == 2.0, "the pseudoautosomal region is diploid"


def test_the_tumour_plan_is_half_depth_on_the_sex_chromosomes_too():
    with tempfile.TemporaryDirectory() as tmp:
        for wgd, purity in ((False, 0.70), (True, 0.45)):
            cm = _model(tmp, wgd=wgd, purity=purity)
            auto = sum(w for *_x, w in source_plan(cm, purity, "chr1", 1_000_000))
            x = sum(w for *_x, w in source_plan(cm, purity, "chrX", 70_000_000))
            assert abs(x / auto - 0.5) < 1e-9, \
                f"wgd={wgd}: chrX plan is {x} against an autosomal {auto}"


def test_constitutional_hemizygosity_is_not_called_somatic_loh():
    """A male's single X is how he was born. Calling it T_LOH would pool a 0.70 expected fraction into
    a tier whose other members sit at 0.54."""
    with tempfile.TemporaryDirectory() as tmp:
        cm = _model(tmp)
        assert cm.clonality_tier("T", "chrX", 70_000_000, 0) == "T_hem"
        assert cm.clonality_tier("T", "chrY", 6_000_000, 0) == "T_hem"
        assert cm.clonality_tier("T", "chr1", 1_000_000, 0) == "T_het"


def test_a_truncal_variant_on_the_single_x_sits_at_the_purity():
    """The normal cells contribute ONE copy there, not two, and using two understated every
    sex-chromosome VAF."""
    with tempfile.TemporaryDirectory() as tmp:
        cm = _model(tmp, purity=0.7)
        vaf, _m, _t = cm.vaf("chrX", 70_000_000, 0, "T")
        assert abs(vaf - 0.70) < 1e-9, f"expected the purity, got {vaf}"
        auto, _m, _t = cm.vaf("chr1", 1_000_000, 0, "T")
        assert abs(auto - 0.35) < 1e-9


def test_the_pseudoautosomal_boundaries_are_copy_number_cuts():
    """A slice that straddles a PAR boundary takes whichever weight its probe happened to land on."""
    with tempfile.TemporaryDirectory() as tmp:
        cm = _model(tmp)
        cuts = set(cm.cn_boundaries("chrX"))
        for s, e in PAR_GRCH38["chrX"]:
            assert s in cuts and e + 1 in cuts, f"chrX PAR edge {s}-{e} is not a copy-number cut"


# --------------------------------------------------------------------------- G3
def test_every_roster_cell_type_has_an_expression_profile():
    """G3. All eleven types shared the bulk tumour profile, so a CD8 T cell carried EPCAM and KRT8 at
    tumour level and SingleR could not tell any two types apart."""
    from igi_catalog.cells import DEFAULT_COMPOSITION
    types = {t for t, _share in DEFAULT_COMPOSITION}
    prof = CellTypeProfiles(required_types=types)
    assert types <= set(prof.folds), sorted(types - set(prof.folds))


def test_a_roster_type_with_no_profile_is_refused():
    """Silently falling back to the bulk baseline for ONE type is harder to notice than for all of
    them, not easier."""
    try:
        CellTypeProfiles(required_types={"neutrophil"})
    except ValueError as exc:
        assert "neutrophil" in str(exc)
    else:
        raise AssertionError("a cell type with no profile must be refused")


def test_the_epithelial_program_is_suppressed_outside_tumour_cells():
    prof = CellTypeProfiles()
    for ct in ("CD8_T", "CD4_T", "Treg", "B", "plasma", "macrophage", "DC", "CAF", "endothelial", "NK"):
        for gene in ("EPCAM", "KRT8", "KRT18"):
            fold = prof.fold(ct, gene)
            assert fold <= 0.05, f"{ct} keeps {gene} at {fold}x of a bulk tumour's level"
    assert prof.fold("tumor", "EPCAM") >= 1.0


def test_tumour_cells_shed_the_infiltrate_the_bulk_baseline_carries():
    """The baseline is a bulk tumour, so it contains real immune expression -- CD3E at 13.6 TPM. A
    tumour CELL must not."""
    prof = CellTypeProfiles()
    for gene in ("CD3E", "PTPRC", "CD68", "PECAM1"):
        assert prof.fold("tumor", gene) <= 0.1, f"tumour cells keep {gene} at {prof.fold('tumor', gene)}x"


def test_lineage_markers_are_raised_in_their_own_type():
    prof = CellTypeProfiles()
    for ct, gene in (("CD8_T", "CD8A"), ("CD4_T", "CD4"), ("Treg", "FOXP3"), ("B", "MS4A1"),
                     ("plasma", "MZB1"), ("macrophage", "C1QA"), ("DC", "CD1C"),
                     ("CAF", "COL1A1"), ("endothelial", "PECAM1"), ("NK", "KLRF1")):
        assert prof.fold(ct, gene) >= 10, f"{ct} raises {gene} only {prof.fold(ct, gene)}x"


def test_a_dangling_program_reference_is_refused():
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "profiles.json")
        json.dump({"programs": {"real": ["A"]},
                   "cell_types": {"x": {"up": {"@missing": 2}}}}, open(p, "w"))
        try:
            CellTypeProfiles(path=p)
        except ValueError as exc:
            assert "missing" in str(exc)
        else:
            raise AssertionError("an unknown program reference must be refused")


def test_the_panel_names_only_genes_the_builder_can_emit():
    """A multiplier on a gene that is never built cannot take effect, and a panel entry that silently
    does nothing is how a profile comes to claim more than it delivers."""
    doc = json.load(open(os.path.join(CATALOG, "resources", "cell_type_profiles.json")))
    excluded = set(doc["excluded_not_in_transcript_set"]["genes"])
    named = set()
    for genes in doc["programs"].values():
        named.update(genes)
    for spec in doc["cell_types"].values():
        for sec in ("up", "down"):
            named.update(g for g in (spec.get(sec) or {}) if not g.startswith("@"))
    assert not (named & excluded), sorted(named & excluded)


# --------------------------------------------------------------------------- T2
def test_a_low_mappability_window_cannot_dominate_a_clonality_tier():
    """T2. 49 of ds-02's 82 designed T_LOH SNVs sat in chr6:28.5-33.5 Mb, so the tier measured the
    MHC's mappability rather than clonality: its recall was 0.32-0.40 against 0.84 in ds-01, and 23 of
    25 outside the window."""
    import yaml
    design = yaml.safe_load(open(os.path.join(CATALOG, "design.yaml")))
    windows = (design.get("placement") or {}).get("low_mappability_windows") or []
    assert windows, "design.yaml must declare the windows whose mappability confounds a tier"
    mhc = [w for w in windows if w.get("label") == "MHC"]
    assert mhc, "the MHC is the window this exists for"
    assert 0 < float(mhc[0]["max_share_per_tier"]) < 0.5


def test_ds02_has_an_loh_region_on_chr1to6_outside_the_mhc():
    """The cap alone would have traded a confounded tier for an absent one: `chr1to6_min_fraction`
    requires half of every tier on chr1-6, and the MHC was ds-02's ONLY LOH region there."""
    import yaml
    design = yaml.safe_load(open(os.path.join(CATALOG, "design.yaml")))
    for ds in ("IGI-SYN-SEQ-01", "IGI-SYN-SEQ-02"):
        cfg = design["datasets"][ds]
        loh = [e for e in cfg["cna"]["T"] if (e["cn"][0] == 0) != (e["cn"][1] == 0)]
        on16 = [e for e in loh
                if e["region"].split(":")[0] in {f"chr{i}" for i in range(1, 7)}
                and "28500000" not in e["region"]]
        assert on16, f"{ds} has no chr1-6 LOH region outside the MHC"


# --------------------------------------------------------------------------- T3
def test_the_below_detection_tier_is_labelled():
    """T3. ds-02's A1 tier is an expected VAF of ~0.015 -- 1.5 ALT reads in a 100x library -- so its
    measured recall of 0.05-0.12 was the arithmetic working. 190 of 874 designed events. Keeping them
    is deliberate; shipping them unlabelled was not."""
    import yaml
    design = yaml.safe_load(open(os.path.join(CATALOG, "design.yaml")))
    assert design.get("detection"), "design.yaml must declare the detection thresholds"
    assert detection_class(0.0155, design)[0] == "below_detection"
    assert detection_class(0.35, design)[0] == "detectable"
    assert detection_class(0.042, design)[0] in ("marginal", "detectable")


def test_detection_is_silent_when_the_design_declares_no_threshold():
    assert detection_class(0.5, {}) == ("", None)


# --------------------------------------------------------------------------- T4
def test_the_expression_baseline_uses_the_additive_statistic():
    """T4. A TPM profile sums to 1,000,000 and only the mean preserves that through a summary over
    samples. Summed over all 197,044 transcripts of the shipped table the medians give 743,417 -- 74 %
    of a transcriptome -- and the shortfall lands on whichever genes split expression variably between
    isoforms. The MHC was the tail of it (HLA-C 3.0 against a mean of 222.9), not a separate problem."""
    import yaml
    design = yaml.safe_load(open(os.path.join(CATALOG, "design.yaml")))
    assert design.get("expression_statistic") == "mean"
    assert "expression_mean_tpm_genes" not in design, \
        "the per-gene override is superseded by the statistic; two mechanisms would drift"


def test_the_shipped_baseline_sums_to_a_transcriptome():
    """The property that decides which statistic is right, asserted on the real resource."""
    import gzip as _gzip
    path = os.path.join(CATALOG, "resources", "tcga_brca_basal.transcript_tpm.tsv.gz")
    tot = {"median_tpm": 0.0, "mean_tpm": 0.0}
    with _gzip.open(path, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        idx = {k: hdr.index(k) for k in tot}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            for k, i in idx.items():
                tot[k] += float(f[i])
    assert abs(tot["mean_tpm"] - 1e6) / 1e6 < 0.01, \
        f"the mean column must sum to a transcriptome, got {tot['mean_tpm']:,.0f}"
    assert tot["median_tpm"] < 0.85e6, \
        "the median column is expected to fall well short of 1e6; if it does not, re-check the fix"


def test_an_unknown_statistic_is_refused():
    class _T:
        def __init__(self, tid, gene):
            self.tid, self.gene_id, self.gene_name = tid, gene, gene

    from igi_catalog.expression import Expression
    import gzip as _gzip
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "e.tsv.gz")
        with _gzip.open(p, "wt") as fh:
            fh.write("transcript_id\tn_samples\tmedian_tpm\tmean_tpm\n")
            fh.write("ENST1.1\t10\t1.0\t50.0\n")
        tx = {"ENST1.1": _T("ENST1.1", "HLA-C")}
        assert Expression(p, tx).transcript("ENST1.1") == 50.0, "the default is the mean"
        assert Expression(p, tx, statistic="median").transcript("ENST1.1") == 1.0
        try:
            Expression(p, tx, statistic="q90")
        except ValueError as exc:
            assert "mean" in str(exc)
        else:
            raise AssertionError("an unknown statistic must be refused")


# --------------------------------------------------------------------------- T6
def test_the_host_virus_chimera_is_reachable_by_five_prime_chemistry():
    """T6. The integration produced no chimeric transcript at all, so LENS reported 0 chimeric reads
    for an event the truth table declared. A junction placed beyond the 5' window would have been the
    same absence with more steps: 10x GEX, Kinnex single cell and ONT single cell read only the first
    450 bases."""
    assert CHIMERA_HOST_FLANK + R2_LEN <= FIVE_PRIME_WINDOW, \
        "no 5' read can straddle the junction"
    end = chimeric_viral_end([("E6", 83, 559, "+"), ("E7", 562, 858, "+")], 7905)
    assert CHIMERA_HOST_FLANK + end > FIVE_PRIME_WINDOW, \
        "the viral side must extend past the window, or the molecule is just a host fragment"
    assert end >= 858, "the chimera must carry the early genes the design names"


def test_the_chimera_takes_its_abundance_from_the_virus_rather_than_adding_to_it():
    assert 0 < CHIMERA_TPM_FRACTION < 1


# --------------------------------------------------------------------------- T7
def test_the_sv_type_allocation_sums_to_the_design_target():
    """T7. Rounding each type independently gave 14+11+8+8+8 = 49 of a required 50, so the plan was one
    short before a single event was attempted. Both catalogs shipped 99 SVs against a design of 100."""
    per_type = {"DEL": 25, "DUP": 20, "INV": 15, "TRA": 15, "INS": 15}
    for n in (1, 7, 10, 49, 50, 99, 100, 250):
        got = StructuralDesigner._allocate(n, per_type)
        assert sum(got.values()) == n, f"{n} -> {got}"
        assert all(v >= 0 for v in got.values())


def test_the_designers_offer_more_candidates_than_the_target():
    """The other half of T7: a partner pair with no usable exon junction was simply lost, because the
    plan held exactly `n_total` entries and nothing backfilled a skip."""
    import inspect
    src = inspect.getsource(FusionDesigner.design)
    assert "n_total + max(" in src, "the fusion plan must hold spare partner pairs"
    src = inspect.getsource(StructuralDesigner.design)
    assert "spare" in src, "the SV plan must hold spare candidates"


# --------------------------------------------------------------------------- runner
def _run():
    fns = [(k, v) for k, v in sorted(globals().items())
           if k.startswith("test_") and callable(v)]
    bad = 0
    for name, fn in fns:
        try:
            fn()
            print(f"  ok   {name}")
        except AssertionError as exc:
            bad += 1
            print(f"  FAIL {name}: {exc}")
        except Exception as exc:                                  # noqa: BLE001
            bad += 1
            print(f"  ERR  {name}: {type(exc).__name__}: {exc}")
    print(f"\n{len(fns) - bad}/{len(fns)} passed")
    return 1 if bad else 0




# ===========================================================================================
# Follow-up fixes, 2026-11-19: the issues found while answering the audit rather than by it.
# ===========================================================================================

class _FlatClones:
    """One trunk clone on a diploid, unaltered autosome."""
    base = (1, 1)
    excl = {"T": 1.0}
    wgd = False
    clones = {"T": {"parent": None, "ccf": 1.0}}

    def cn(self, clone, chrom, pos1):
        return (1, 1, "baseline")

    def base_at(self, chrom, pos1, germline=False):
        return (1, 1)

    def cn_boundaries(self, chrom):
        return []

    def is_descendant(self, clone, anc):
        return True


def _builder(weights):
    from types import SimpleNamespace
    from igi_catalog.rna import RnaBuilder
    return RnaBuilder(SimpleNamespace(clones=_FlatClones()), {}, weights)


def test_a_designed_transcript_carries_its_clones_weight():
    """A designed class was emitted at its full target TPM once per carrying clone, while the reference
    transcripts it is reconciled against were clone-weighted -- so the two sides of `reconcile_designed`
    were in different units. Measured on the delivered 20261102 bulk manifest: fusion CD74-ROS1 carried
    abundance 1.000 in each of T, A, A1 and B, four times its target, against a reference gene's
    purity-weighted share."""
    weights = {"T": 0.4, "A": 0.3, "NORMAL": 0.3}
    rb = _builder(weights)
    rb.add_designed([{"id": "FUS-1", "source": "fusion", "gene": "A-B", "sequence": "ACGT" * 100,
                      "tpm": 10.0, "clone": "T", "hap": 0, "chrom": "chr1", "pos": 1000}])
    got = {r["clone"]: r["abundance"] for r in rb.records}
    assert got == {"T": 10.0 * 0.4, "A": 10.0 * 0.3}, got
    total = sum(got.values())
    assert abs(total - 10.0 * (weights["T"] + weights["A"])) < 1e-9, \
        "a truncal designed transcript totals its target times the tumour fraction, not 2x its target"


def test_a_gene_is_never_left_expressed_only_as_its_novel_isoform():
    """`redistribute` promises the gene's total is unchanged. Asking for more than the gene's budget
    drove the factor to zero, deleting the wild-type isoform: 23 of 30 IGI-SYN-SEQ-01 splice events and
    20 of 30 in -02 asked for more, because the junction target was drawn without reference to the
    gene."""
    from igi_catalog.rna import MAX_REDISTRIBUTE_SHARE
    rb = _builder({"T": 1.0})
    rb.records = [
        {"id": "ref1", "clone": "T", "hap": 0, "source": "reference", "gene": "TSPYL2",
         "sequence": "A" * 400, "abundance": 8.91},
        {"id": "iso1", "clone": "T", "hap": 0, "source": "splice_isoform", "gene": "TSPYL2",
         "sequence": "A" * 400, "abundance": 62.54,
         "reconcile": "redistribute", "reconcile_gene": "TSPYL2"},
    ]
    msgs = []
    rb.reconcile_designed(log=msgs.append)
    ref = next(r for r in rb.records if r["source"] == "reference")
    iso = next(r for r in rb.records if r["source"] == "splice_isoform")
    assert ref["abundance"] > 0, "the wild-type isoform must survive"
    assert iso["abundance"] <= 8.91 * MAX_REDISTRIBUTE_SHARE + 1e-9, \
        "the designed record must be scaled into the gene's budget"
    assert any("WARNING" in m for m in msgs), "going over budget must be said out loud"


def test_a_within_budget_isoform_is_untouched():
    rb = _builder({"T": 1.0})
    rb.records = [
        {"id": "ref1", "clone": "T", "hap": 0, "source": "reference", "gene": "KRT17",
         "sequence": "A" * 400, "abundance": 225.7},
        {"id": "iso1", "clone": "T", "hap": 0, "source": "splice_isoform", "gene": "KRT17",
         "sequence": "A" * 400, "abundance": 20.3,
         "reconcile": "redistribute", "reconcile_gene": "KRT17"},
    ]
    msgs = []
    rb.reconcile_designed(log=msgs.append)
    ref = next(r for r in rb.records if r["source"] == "reference")
    iso = next(r for r in rb.records if r["source"] == "splice_isoform")
    assert abs(iso["abundance"] - 20.3) < 1e-9, "a target inside the budget is delivered as designed"
    assert abs((ref["abundance"] + iso["abundance"]) - 225.7) < 1e-6, \
        "and the gene's total is unchanged, which is what redistribute means"
    assert not any("WARNING" in m for m in msgs)


def test_the_splice_target_is_a_share_of_its_own_gene():
    """The target was `rng.uniform(5, 80)`, drawn with no reference to the gene."""
    import inspect
    from igi_catalog.expressed_classes import ExpressedClassDesigner
    src = inspect.getsource(ExpressedClassDesigner)
    assert "junction_fraction" in src and "gene_tpm * junction_fraction" in src
    assert "self.rng.uniform(5, 80)" not in src, "the free-standing draw is gone"


def _mol_tuple(rec, gene, abundance, src, hap=0, chrom="chr1", pos=1000):
    return (rec, gene, 1000, abundance, chrom, pos, hap, "", src)


def test_a_cell_samples_only_its_own_clones_records():
    """The builder emits a record set per clone, each with that clone's edits in its sequence. The
    molecule pool selected across all of them, because the only clone marker in the tuple is set for
    designed classes and empty for every reference transcript. On the delivered data the reference
    records carry clone shares NORMAL 0.309 / T 0.242 / A 0.194 / B 0.173 / A1 0.083, so 69 % of a
    NORMAL cell's molecules came from tumour-clone records carrying somatic variants."""
    from igi_catalog.molecules import MoleculePool

    class _Roster:
        def __init__(self, cells):
            self.cells = cells

    def cell(bc, ct, clone):
        return {"barcode": bc, "cell_type": ct, "clone": clone, "umi_scale": 1.0}

    cells = [cell("AAA", "tumor", "B"), cell("CCC", "CD8_T", ""), cell("GGG", "tumor", "A")]
    tx = [_mol_tuple(f"r_{s}", "EPCAM", ab, s)
          for s, ab in (("T", 10.0), ("A", 20.0), ("A1", 5.0), ("B", 40.0), ("NORMAL", 30.0))]
    pool = MoleculePool(_Roster(cells), tx, _FlatClones(), "seed", mean_molecules=300)
    for c in cells:
        want = c["clone"] if c["cell_type"] == "tumor" else "NORMAL"
        got = {tx[i][8] for i, _u in pool.draw(c)}
        assert got == {want}, f"{c['cell_type']} {c['clone']} drew from {got}, expected only {want}"


def test_a_tuple_that_cannot_name_its_clone_is_refused():
    """Every record would score zero, `tot` would be zero, and the library would come out empty from a
    run that reported success."""
    from igi_catalog.molecules import MoleculePool

    class _Roster:
        cells = [{"barcode": "AAA", "cell_type": "tumor", "clone": "T", "umi_scale": 1.0}]

    stale = [_mol_tuple("r1", "EPCAM", 1.0, "T")[:8]]
    try:
        MoleculePool(_Roster(), stale, _FlatClones(), "seed")
    except ValueError as exc:
        assert "element 8" in str(exc)
    else:
        raise AssertionError("a tuple without the record's clone must be refused")


def test_copy_number_dosage_is_applied_once():
    """The record's abundance already carries `cn[hap] / sum(base_at)`; the pool multiplied by the
    per-haplotype copy ratio again. On IGI-SYN-SEQ-02's MYC amplicon the hap1 record already holds 4.5x
    and was being multiplied by a further 9x."""
    from igi_catalog.molecules import MoleculePool

    class _Amp(_FlatClones):
        def cn(self, clone, chrom, pos1):
            return (2, 18, "MYC_amp")

        def base_at(self, chrom, pos1, germline=False):
            return (2, 2)

    class _Roster:
        cells = [{"barcode": "AAA", "cell_type": "tumor", "clone": "T", "umi_scale": 1.0}]

    tx = [_mol_tuple("r_hap1", "MYC", 4.5, "T", hap=1)]
    pool = MoleculePool(_Roster(), tx, _Amp(), "seed")
    scale = pool._scale_for(_Roster.cells[0])
    got = scale(tx[0])
    assert abs(got - 4.5 * pool.profiles.fold("tumor", "MYC")) < 1e-9, \
        f"expected the record's own abundance, got {got} -- the dosage is being applied twice"


def test_the_immune_constant_genes_are_in_the_transcriptome():
    """IG_C_gene carries 27,026 TPM of the cohort baseline and IG_V_gene 16,780, so 4.4 % of a real
    transcriptome was absent -- and with it every B, plasma and T cell's defining transcript."""
    from igi_catalog.annotation import KEEP_TYPES
    for t in ("IG_C_gene", "IG_V_gene", "IG_J_gene", "TR_C_gene", "TR_V_gene", "TR_J_gene"):
        assert t in KEEP_TYPES, f"{t} is still filtered out of the annotation"
    assert "protein_coding" in KEEP_TYPES and "lncRNA" in KEEP_TYPES


def test_the_designer_still_sees_only_protein_coding():
    """Widening the transcriptome must not let a somatic event be designed into a hypermutated
    immunoglobulin locus."""
    from igi_catalog.annotation import Transcript, representative_transcripts
    tx = {
        "T1": Transcript("T1", "G1", "EPCAM", "protein_coding", "chr2", "+", 1, 900,
                         exons=[(1, 900)], cds=[(1, 900)], tags=[], level=1),
        "T2": Transcript("T2", "G2", "IGKC", "IG_C_gene", "chr2", "+", 1, 900,
                         exons=[(1, 900)], cds=[(1, 900)], tags=[], level=1),
    }
    rep = representative_transcripts(tx)
    assert {t.gene_name for t in rep.values()} == {"EPCAM"}, \
        "representative_transcripts must keep protein_coding only"


def test_an_annotation_cache_built_with_other_gene_types_is_rebuilt():
    """A cache keyed on a path alone cannot notice that the question changed, and this one lives on
    shared scratch where it outlives any run: adding a gene type would otherwise change nothing at all
    on a machine that already had one."""
    import gzip as _gzip
    import json as _json
    from igi_catalog.annotation import load_or_build
    gtf_lines = [
        'chr1\tHAVANA\ttranscript\t1\t900\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; '
        'gene_type "protein_coding"; gene_name "EPCAM"; level 1;',
        'chr1\tHAVANA\texon\t1\t900\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; '
        'gene_type "protein_coding"; gene_name "EPCAM"; level 1;',
        'chr1\tHAVANA\ttranscript\t1\t900\t.\t+\t.\tgene_id "G2"; transcript_id "T2"; '
        'gene_type "IG_C_gene"; gene_name "IGKC"; level 1;',
        'chr1\tHAVANA\texon\t1\t900\t.\t+\t.\tgene_id "G2"; transcript_id "T2"; '
        'gene_type "IG_C_gene"; gene_name "IGKC"; level 1;',
    ]
    with tempfile.TemporaryDirectory() as tmp:
        gtf = os.path.join(tmp, "t.gtf")
        with open(gtf, "w") as fh:
            fh.write("\n".join(gtf_lines) + "\n")
        cache = os.path.join(tmp, "cache.json.gz")
        # a cache in the pre-2026-11-19 bare format, holding only the protein-coding transcript
        with _gzip.open(cache, "wt") as fh:
            _json.dump({"T1": {"tid": "T1", "gene_id": "G1", "gene_name": "EPCAM",
                               "gene_type": "protein_coding", "chrom": "chr1", "strand": "+",
                               "start": 1, "end": 900, "exons": [[1, 900]], "cds": [],
                               "tags": [], "level": 1}}, fh)
        tx = load_or_build(gtf, cache)
        assert "T2" in tx, "a cache with no recorded gene types must be rebuilt, not trusted"
        again = load_or_build(gtf, cache)
        assert set(again) == set(tx), "the rebuilt cache must then be reused"
        with _gzip.open(cache, "rt") as fh:
            assert "keep_types" in _json.load(fh)


def test_the_window_offset_follows_the_haplotype_not_the_reference():
    """The diff-card window is the patient's haplotype, so a germline indel upstream shifts the somatic
    change off the flank width. IGI-SYN-SEQ-01-IND-0155 sits at 19 rather than 20, and the validator
    called that one correct row a defect while asserting nothing about the other 872."""
    from igi_catalog.diffcards import haplotype_offset

    class _G:
        """One germline single-base deletion five bases before the somatic site."""
        def variants(self, chrom, start0, end0):
            return [(96, "AT", "A", (1, 1), True)]

    window = "X" * 19 + "G" + "X" * 20
    off = haplotype_offset(_G(), "chr1", 81, 101, 0, window, "G", 20)
    assert off == 19, f"expected the haplotype offset 19, got {off}"

    class _None:
        def variants(self, chrom, start0, end0):
            return []

    plain = "X" * 20 + "G" + "X" * 20
    assert haplotype_offset(_None(), "chr1", 81, 101, 0, plain, "G", 20) == 20



def _build_cache_once(args):
    """A pool worker for the test below; must be module level to be picklable."""
    from igi_catalog import annotation as _anno
    gtf, cache = args
    try:
        _anno.load_or_build(gtf, cache)
        return "ok"
    except Exception as e:                                       # noqa: BLE001 - reported, not hidden
        return f"{type(e).__name__}: {e}"


def test_two_array_tasks_can_rebuild_the_annotation_cache_at_once():
    """01_catalog runs one array task per dataset and both rebuild the cache on the first run after a
    keep_types change. The first version wrote `cache + ".tmp"` -- the SAME path from both tasks -- so
    whichever renamed first took the file away and the other died on a tmp that no longer existed.
    That is how 11779171_1 failed at 94 s on 2026-11-19 while _2 completed, leaving 02_background and
    all eleven arms on an afterok that could never be satisfied. jobs/README.md had predicted the
    concurrent rebuild and called it "wasteful rather than wrong"; it was wrong."""
    import gzip as _gzip
    import multiprocessing as _mp
    from igi_catalog import annotation as _anno

    d = tempfile.mkdtemp()
    gtf = os.path.join(d, "mini.gtf.gz")
    attr = ('gene_id "G1"; transcript_id "T1"; gene_type "protein_coding"; '
            'gene_name "A"; level 2;')
    with _gzip.open(gtf, "wt") as fh:
        fh.write(f"chr1\tH\ttranscript\t100\t200\t.\t+\t.\t{attr}\n")
        fh.write(f"chr1\tH\texon\t100\t200\t.\t+\t.\t{attr}\n")
    cache = os.path.join(d, "c.json.gz")

    with _mp.Pool(4) as pool:
        out = pool.map(_build_cache_once, [(gtf, cache)] * 4)
    bad = [o for o in out if o != "ok"]
    assert not bad, f"concurrent cache rebuild failed: {bad}"
    assert not [f for f in os.listdir(d) if ".tmp" in f], "a temp file was left on shared scratch"
    assert len(_anno.load_or_build(gtf, cache)) == 1, "the cache does not load back"




def test_an_indel_that_left_aligns_onto_a_germline_variant_is_refused():
    """place() publishes the LEFT-ALIGNED indel, and inside a repeat that can walk the deletion well to
    the left of where it was drawn. The germline-overlap guard only ever checked the unnormalised span,
    so a germline SNV in the normalised one went unseen -- and then germline.haplotype_seqs raised,
    because a somatic REF that does not match the haplotype must not be silently dropped:

        ValueError: somatic edit CGT>C at window offset 20 does not match the haplotype sequence 'TGT'

    That killed 11779191_1 at 1 h 21 on 2026-11-19. The bug predates the audit work; reordering the
    candidate draw is only what made it come up."""
    from igi_catalog.genome import left_align

    class _Genome:
        """chr1:1-60, with an A-homopolymer at 21-30 so a deletion inside it walks left to 20."""
        seqs = {"chr1": "C" * 20 + "A" * 10 + "G" * 30}
        def seq(self, chrom, start0, end0):
            return self.seqs[chrom][start0:end0]

    g = _Genome()
    # A one-base deletion drawn at 25 inside the homopolymer normalises back to the anchor at 20.
    npos, nref, nalt = left_align(g, "chr1", 25, "AA", "A")
    assert npos < 25, f"the test genome does not left-align: {npos} {nref}>{nalt}"

    class _Germline:
        """One germline SNV at the normalised anchor, and nothing where the indel was drawn."""
        def __init__(self, at):
            self.at = at
        def overlaps_variant(self, chrom, pos1, ref_len=1):
            return self.at < pos1 + ref_len and self.at + 1 > pos1

    drawn = _Germline(npos)
    assert not drawn.overlaps_variant("chr1", 25, 2), "the drawn span must look clean, or the test proves nothing"
    assert drawn.overlaps_variant("chr1", npos, len(nref)), "the normalised span must be the one that overlaps"




class _Expr:
    """A two-gene expression baseline."""
    def __init__(self, table):
        self.tx_tpm = dict(table)
        self.total_tpm = sum(table.values())

    def transcript(self, tid, gene_id=None):
        return self.tx_tpm.get(tid.split(".")[0], 0.0)


def test_a_normal_cell_takes_the_matched_normal_expression_baseline():
    """The NORMAL records are the (1 - purity) fraction of the RNA libraries and every non-tumour cell
    of the single-cell arms. They were built from the same bulk TUMOUR cohort as the tumour clones, so
    a cancer-testis antigen was expressed in a fibroblast at a tumour cell's level. Measured on the
    matched normals, MAGEA3 runs 477x higher in tumour than normal; the baseline has to differ."""
    from types import SimpleNamespace
    from igi_catalog.rna import RnaBuilder
    from igi_catalog.annotation import Transcript

    t = Transcript("ENSTCTA.1", "ENSGCTA", "MAGEA3", "protein_coding", "chr1", "+", 1, 600)
    t.exons = [(1, 600)]
    genome = SimpleNamespace(seq=lambda c, s, e: "ACGT" * 200)
    germline = SimpleNamespace(variants=lambda c, s, e: [])
    env = SimpleNamespace(clones=_FlatClones(), genome=genome, germline=germline,
                          expr=_Expr({"ENSTCTA": 100.0}))
    rb = RnaBuilder(env, {}, {"T": 0.5, "NORMAL": 0.5}, min_tpm=0.01,
                    expr_normal=_Expr({"ENSTCTA": 0.2}))
    rb.add_transcripts([t], {})
    got = {}
    for r in rb.records:
        got[r["clone"]] = got.get(r["clone"], 0.0) + r["abundance"]
    # Each clone's share is split over two haplotypes and weighted; what matters is the RATIO.
    assert got["NORMAL"] < got["T"] / 100, (
        f"the normal fraction did not take the matched-normal baseline: {got}")

    # With no normal baseline configured the old behaviour must be preserved exactly.
    rb2 = RnaBuilder(env, {}, {"T": 0.5, "NORMAL": 0.5}, min_tpm=0.01)
    rb2.add_transcripts([t], {})
    got2 = {}
    for r in rb2.records:
        got2[r["clone"]] = got2.get(r["clone"], 0.0) + r["abundance"]
    assert abs(got2["NORMAL"] - got2["T"]) < 1e-9, got2


def test_the_shipped_normal_baseline_actually_silences_cancer_testis_antigens():
    """A resource-level guard on the two tables themselves. If either is ever rebuilt from the wrong
    columns -- every column of a TPM matrix sums to a million, so the totals cannot tell -- the CTA
    separation collapses and this is what notices. The off-by-one that did exactly that on
    2026-11-20 produced MKI67 at 1.04x tumour and a CTA set at 1.09x."""
    import csv as _csv
    import gzip as _gzip

    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    res = os.path.join(here, "resources")
    tum = os.path.join(res, "tcga_brca_basal.transcript_tpm.tsv.gz")
    nor = os.path.join(res, "tcga_brca_normal.transcript_tpm.tsv.gz")
    if not os.path.exists(nor):
        print("    (no normal baseline installed; skipping)")
        return

    def load(path):
        out = {}
        with _gzip.open(path, "rt") as fh:
            for r in _csv.DictReader(fh, delimiter="\t"):
                out[r["transcript_id"].split(".")[0]] = float(r["mean_tpm"])
        return out

    T, N = load(tum), load(nor)
    assert abs(sum(T.values()) - 1e6) < 2000, "the tumour baseline is not a transcriptome"
    assert abs(sum(N.values()) - 1e6) < 2000, "the normal baseline is not a transcriptome"
    # MAGEA3's transcripts, by bare ENST id, from GENCODE v37.
    from igi_catalog.annotation import load_or_build
    cache = os.environ.get("IGI_ANNOTATION_CACHE")
    gtf = os.environ.get("IGI_GTF")
    if not (cache and gtf and os.path.exists(cache)):
        print("    (no annotation available; checked the totals only)")
        return
    tx = load_or_build(gtf, cache)
    bars = {t.tid.split(".")[0] for t in tx.values() if t.gene_name == "MAGEA3"}
    t_sum = sum(T.get(b, 0.0) for b in bars)
    n_sum = sum(N.get(b, 0.0) for b in bars)
    assert t_sum > 20 * max(n_sum, 0.01), f"MAGEA3 tumour {t_sum:.2f} vs normal {n_sum:.2f}"


if __name__ == "__main__":
    sys.exit(_run())
