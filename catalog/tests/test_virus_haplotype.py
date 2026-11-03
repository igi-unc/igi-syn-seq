"""The integrated virus's haplotype is a designed property, not a draw.

An integrated virus is ONE insertion on ONE haplotype and carries whatever copy number that haplotype
has where it landed, so the haplotype IS the dosage. ds-02's chr8 MYC_amp is cn [2, 18]: hap1 is an
18-copy integration at VAF 0.8020 and hap0 a 2-copy one at 0.0891, a nine-fold difference.

Until 2026-11-03 `make_viruses` chose it with `rng.choice(retained_haplotypes(...))`. Regenerating ds-02
against its newly grafted germline consumed a different number of random values upstream, the draw landed
on hap0, and the only amplified integration in either dataset disappeared -- from a change to a VCF path,
with no line of design.yaml edited and nothing in the suite asking. `haplotype:` pins it.

Runs as `python3 catalog/tests/test_virus_haplotype.py` or under pytest. No cluster, no data.
"""
import os
import sys

try:
    import pytest
except ImportError:
    pytest = None

CATALOG = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CATALOG)

from igi_catalog.structural import StructuralDesigner                  # noqa: E402

SITE = "chr8:127400000"


class _Clones:
    """Just enough clone model: chr8 127.4 Mb sits in a focal amp with `cn` copies per haplotype."""

    def __init__(self, cn=(2, 18), purity=0.45):
        self._cn = cn
        self.purity = purity

    def ccf(self, _clone):
        return 1.0

    def cn(self, _clone, _chrom, _pos1):
        return (self._cn[0], self._cn[1], "MYC_amp")

    def retained_haplotypes(self, clone, chrom, pos1):
        a, b, _ = self.cn(clone, chrom, pos1)
        return [h for h, c in enumerate((a, b)) if c >= 1]

    def vaf(self, _chrom, _pos1, hap, clone, pre_cna=False):
        """VAF = purity * copies_on_hap / (purity * total_tumour_cn + 2 * (1 - purity))."""
        mult = self._cn[hap]
        tcn = float(sum(self._cn))
        v = (self.purity * mult) / (self.purity * tcn + 2 * (1 - self.purity))
        return v, {clone: mult}, tcn


class _Exome:
    def any(self, *_a, **_k):
        return False


class _Ctx:
    exome = _Exome()


class _Env:
    rep = {}
    ctx = _Ctx()

    def __init__(self, clones):
        self.clones = clones


class _Rng:
    """Records every draw, so a test can prove the stream is consumed whether or not the pin is used."""

    def __init__(self, pick=0):
        self.pick = pick
        self.draws = 0

    def choice(self, seq):
        self.draws += 1
        return seq[self.pick]


def _build(spec, cn=(2, 18), pick=0):
    clones = _Clones(cn=cn)
    rng = _Rng(pick=pick)
    n = [0]

    def next_id(kind):
        n[0] += 1
        return f"DS-{kind}-{n[0]:04d}"

    d = StructuralDesigner(_Env(clones), "DS", {"viruses": [spec]}, {}, rng, next_id)
    return d.make_viruses(None)[0], rng


def _integrated(**extra):
    spec = {"name": "HPV16", "accession": "NC_001526.2", "mode": "integrated",
            "site": SITE, "clone": "T", "expressed": True}
    spec.update(extra)
    return spec


# --- the pin --------------------------------------------------------------------------------------

def test_pinned_haplotype_is_used_not_the_draw():
    """`haplotype: 1` wins over an rng that would have returned hap0, and the dosage follows it."""
    ev, _ = _build(_integrated(haplotype=1), pick=0)
    assert ev["haplotype"] == 1
    assert ev["copies_per_cell"] == 18
    assert round(ev["expected_vaf_dna"], 4) == 0.8020


def test_unpinned_still_follows_the_draw():
    """Without the key nothing changes: this is the behaviour every earlier catalog was built with."""
    ev, _ = _build(_integrated(), pick=0)
    assert ev["haplotype"] == 0
    assert ev["copies_per_cell"] == 2
    assert round(ev["expected_vaf_dna"], 4) == 0.0891


def test_pin_does_not_shift_the_random_stream():
    """The draw is still MADE when pinned.

    This is the whole reason the pin is applied after `rng.choice` rather than instead of it. Skipping
    the call would consume one random value fewer, which moves every event designed after the viruses --
    so pinning ds-02's virus would silently relocate ds-01-style passengers elsewhere in the catalog and
    the diff would be unreadable.
    """
    _, rng_unpinned = _build(_integrated(), pick=0)
    _, rng_pinned = _build(_integrated(haplotype=1), pick=0)
    assert rng_pinned.draws == rng_unpinned.draws == 1


def test_pinned_haplotype_accepts_a_string():
    """YAML quoting is not a dosage change."""
    ev, _ = _build(_integrated(haplotype="1"))
    assert ev["haplotype"] == 1
    assert ev["copies_per_cell"] == 18


def test_haplotype_zero_is_a_pin_and_not_a_missing_key():
    """`haplotype: 0` is falsy. Tested against `is not None`, it must still pin."""
    ev, _ = _build(_integrated(haplotype=0), pick=1)   # the draw would have returned hap1
    assert ev["haplotype"] == 0
    assert ev["copies_per_cell"] == 2


# --- the refusal ----------------------------------------------------------------------------------

def test_pinning_a_deleted_haplotype_raises():
    """A haplotype at copy number 0 cannot carry an insertion, and must not be quietly moved.

    Falling back to the retained one would restore exactly the invisible dosage change the key exists to
    prevent -- the truth table would name a haplotype the reads do not use.
    """
    try:
        _build(_integrated(haplotype=1), cn=(2, 0))
    except ValueError as e:
        assert "haplotype 1" in str(e) and "retains [0]" in str(e)
    else:
        raise AssertionError("pinning an absent haplotype was accepted")


def test_episomes_ignore_the_key():
    """An episome has no host haplotype at all; the key is meaningless and must not crash or appear."""
    ev, _ = _build({"name": "EBV", "accession": "NC_007605.1", "mode": "episomal",
                    "clone": "T", "expressed": "low", "copies": 5, "haplotype": 1})
    assert ev["haplotype"] == ""
    assert ev["copies_per_cell"] == 5


# --- what the shipped design asks for -------------------------------------------------------------

def test_design_pins_both_datasets_and_keeps_one_of_each():
    """design.yaml must carry both ends of the dosage range, because callers fail at both.

    ds-01's chr8 amp is cn [1, 11] and ds-02's is cn [2, 18]. Pinning ds-01 to hap0 and ds-02 to hap1
    gives a single-copy integration and an amplified one. If a later edit points them at the same end,
    the release silently loses a class it is supposed to provide.
    """
    import yaml
    with open(os.path.join(CATALOG, "design.yaml")) as fh:
        design = yaml.safe_load(fh)
    pinned = {}
    for ds, cfg in design["datasets"].items():
        for v in cfg.get("viruses", []):
            if v.get("mode") == "integrated":
                assert "haplotype" in v, f"{ds} {v['name']}: integration haplotype is unpinned"
                pinned[ds] = int(v["haplotype"])
    assert len(pinned) == 2, pinned
    assert len(set(pinned.values())) == 2, (
        f"both datasets pin the same haplotype ({pinned}); the release then has no contrast between "
        f"a single-copy integration and an amplified one")


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    bad = 0
    for fn in fns:
        try:
            fn()
            print(f"  ok   {fn.__name__}")
        except Exception as e:                                          # noqa: BLE001
            bad += 1
            print(f"  FAIL {fn.__name__}: {type(e).__name__}: {e}")
    print(f"\n{len(fns) - bad}/{len(fns)} passed")
    sys.exit(1 if bad else 0)
