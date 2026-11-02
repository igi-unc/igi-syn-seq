"""The allele-fraction error model, and the pileup parsing it rests on.

ds-02 chr5 tier A failed `22_accept_wgs` every run from 2026-10-15 and was twice diagnosed wrongly --
once as a check artefact, once as a real clone-weighting defect. It is the first: the check's sigma was
a pure binomial over pooled reads when the measured dispersion is 1.40x that, and it was comparing a
mean of per-site fractions against the pooled estimator's standard error. These tests pin both, and the
sensitivity the fix must not cost.
"""
import json
import os
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from acceptance import DISPERSION, FLOOR, SIGMA_MULT, af_bound  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
POOLED = os.path.join(HERE, "..", "accept_pooled.py")


def _strip(b):
    """The indel strip from `acceptance.pileup`, kept in step with it by the test below."""
    b = re.sub(r"\^.", "", b).replace("$", "")
    return re.sub(r"[+-](\d+)([ACGTNacgtn]*)", lambda m: m.group(2)[int(m.group(1)):], b)


def test_the_indel_strip_removes_only_the_declared_bases():
    """`[ACGTNacgtn]*` is greedy and does not stop at the length the record states.

    The characters it kept eating are letters, and in an mpileup column a letter is an ALT-supporting
    read while '.' and ',' are reference. So a site next to an indel lost alt reads and only alt reads,
    biasing its fraction DOWN -- silently, since the depth column is unaffected.
    """
    assert _strip(".,+1ACC.,") == ".,CC.,"
    assert _strip(".,-2ACGG.,") == ".,GG.,"
    assert _strip(".,+10ACGTACGTACTT.,") == ".,TT.,", "the length can be more than one digit"
    assert _strip(".,+1acc.,") == ".,cc.,", "reverse-strand reads are lowercase"
    assert _strip("..+1A..") == "....", "nothing follows the inserted base"
    assert _strip("^].,$") == ".,", "read start and end markers still go"
    assert _strip(".,.,") == ".,.,", "a column with no indel is untouched"
    old = re.sub(r"[+-]\d+[ACGTNacgtn]*", "", ".,+1ACC.,")
    assert old == ".,.," and old != _strip(".,+1ACC.,"), "this is the behaviour being replaced"


def test_the_source_still_uses_this_regex():
    """A copy of the pattern in a test is worth nothing if the source drifts away from it."""
    src = open(os.path.join(HERE, "..", "acceptance.py")).read()
    assert r'b = re.sub(r"[+-](\d+)([ACGTNacgtn]*)",' in src
    assert r'b = re.sub(r"[+-]\d+[ACGTNacgtn]*", "", b)' not in src, "the greedy strip is back"


def test_sigma_carries_the_measured_dispersion():
    """Measured, not assumed: the z-scores this check computes have stdev 1.40 across 30 measurements."""
    e, depth = 0.0643, 1166          # ds-02 chr5 tier A as delivered
    sigma, bound = af_bound(e, depth)
    plain = (DISPERSION ** -0.5) * sigma
    assert abs(sigma / plain - DISPERSION ** 0.5) < 1e-9
    assert abs(sigma - 0.158) < 0.002, "the chr5 tier-A relative sigma"
    assert abs(bound - SIGMA_MULT * sigma) < 1e-9, "well above the floor here"


def test_chr5_tier_a_no_longer_fails_but_a_real_defect_still_does():
    """The one number this whole exercise turns on, and the one it must not cost.

    chr5 tier A as delivered: 105 alt reads where 75 were expected. That is 3.47 sigma on the old
    binomial and the reason the stage went red; against the measured dispersion it is 2.45, the largest
    of 30 draws. A clone-weighting error twice that size must still fail.
    """
    e, depth = 0.0643, 1166
    _sigma, bound = af_bound(e, depth)
    assert abs(105 / depth / e - 1) < bound, "chr5 tier A is sampling noise and must pass"
    assert abs(105 * 2.0 / depth / e - 1) > bound, "a doubled clone weight must still fail"


def test_the_floor_governs_where_sigma_is_tiny():
    """ds-02 chr8 T_amp has 6,621 expected alt reads: 3.5 sigma is 2.8 %, which is model error, not data."""
    sigma, bound = af_bound(0.80, 8277)
    assert SIGMA_MULT * sigma < FLOOR and bound == FLOOR


def _report(path, tier_nums):
    with open(path, "w") as fh:
        json.dump({"checks": [{"check": "allele fractions by tier", "pass": True,
                               "detail": "", "numbers": tier_nums}]}, fh)


def _run_pooled(tmp, reports):
    out = os.path.join(tmp, "pooled.json")
    r = subprocess.run([sys.executable, POOLED, "--dataset", "DS",
                        "--reports", os.path.join(tmp, "*.json"), "--report", out],
                       capture_output=True, text=True)
    return r.returncode, (json.load(open(out)) if os.path.exists(out) else None), r.stdout


def test_pooling_across_chromosomes_buys_the_sensitivity_back():
    """One chromosome cannot see a real clone-mixture error; ten can.

    A subclonal tier yields 20-90 expected alt reads on one chromosome, a bound of 35-110 %. A 25 %
    weighting error passes every one of them. Pooled, the same tier has eight times the reads.
    """
    with tempfile.TemporaryDirectory() as tmp:
        one = {"A": {"expected": 0.0643, "total_depth": 1166, "observed_alt_reads": 75}}
        _report(os.path.join(tmp, "DS_chr5.json"), one)
        _rc, doc, _o = _run_pooled(tmp, None)
        single = doc["checks"][0]["numbers"]["bound"]
        for c in ("chr1", "chr2", "chr6", "chr8", "chr10", "chr13", "chr17"):
            _report(os.path.join(tmp, f"DS_{c}.json"), one)
        _rc, doc, _o = _run_pooled(tmp, None)
        pooled = doc["checks"][0]["numbers"]["bound"]
        assert pooled < single / 2, f"pooling must tighten the bound: {single:.3f} -> {pooled:.3f}"
        assert single > 0.25 and pooled < 0.25, "a 25 % error: invisible on one chromosome, visible pooled"


def test_one_chromosomes_noise_does_not_carry_the_pooled_verdict():
    """chr5 tier A at 1.40 against six clean chromosomes pools to 1.02, which is the point."""
    with tempfile.TemporaryDirectory() as tmp:
        _report(os.path.join(tmp, "DS_chr5.json"),
                {"A": {"expected": 0.0643, "total_depth": 1166, "observed_alt_reads": 105}})
        for c in ("chr1", "chr2", "chr6", "chr10", "chr13", "chr17"):
            _report(os.path.join(tmp, f"DS_{c}.json"),
                    {"A": {"expected": 0.0643, "total_depth": 1166, "observed_alt_reads": 75}})
        rc, doc, _o = _run_pooled(tmp, None)
        assert rc == 0
        assert abs(doc["checks"][0]["numbers"]["ratio"] - 1.06) < 0.02
        assert doc["n_fail"] == 0


def test_a_real_bias_across_every_chromosome_fails_pooled():
    """The case the pooled check exists for: a weighting error is everywhere, not on one chromosome."""
    with tempfile.TemporaryDirectory() as tmp:
        for c in ("chr1", "chr2", "chr5", "chr6", "chr10", "chr13", "chr17"):
            _report(os.path.join(tmp, f"DS_{c}.json"),
                    {"A": {"expected": 0.0643, "total_depth": 1166, "observed_alt_reads": 100}})
        rc, doc, out = _run_pooled(tmp, None)
        assert rc == 1, out
        assert doc["n_fail"] == 1


def test_reports_without_counts_are_refused_not_quietly_pooled():
    """A report written before this stage emitted the counts must not pool as a subset of the dataset."""
    with tempfile.TemporaryDirectory() as tmp:
        _report(os.path.join(tmp, "DS_chr1.json"), {"A": {"expected": 0.0643, "n": 12}})
        rc, _doc, out = _run_pooled(tmp, None)
        assert rc == 2, out
