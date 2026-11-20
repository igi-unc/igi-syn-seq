"""Stages 2-5 driver: clone genomes -> reads -> a packaged release.

WES is built capture interval by capture interval. Each interval is rebuilt on every clone and haplotype
that retains it, which keeps all edits in reference coordinates and avoids having to map positions through
indels. Reads are drawn from each interval in proportion to the clone's share of sequenced molecules and
the haplotype's copy number there, so the realised allele fractions follow the truth table by construction.
"""
import json
import os
import subprocess
from collections import defaultdict

from .genome_build import haplotype_sequence, read_events
from .simulate import clone_weights


class GcBias:
    """Capture efficiency as a function of interval GC, measured from a real exome.

    Giving every capture interval the same depth is not a small simplification. Measured on 161,618
    intervals of the IPISRC044 WES normal, coverage runs from 0.40 of baseline at 30-35 % GC to 1.25 at
    60-65 %, and 28 % of captured bases sit in the 30-40 % band where real coverage is well under
    baseline. A flat-depth exome hands a caller substantially more evidence than it would really have at
    a quarter of its targets, which is exactly the thing a sensitivity benchmark measures.

    The factors are normalised so their captured-base-weighted mean is 1, so the curve redistributes
    depth across GC without changing a library's total.
    """

    def __init__(self, path=None):
        self.width = 5
        self.factors = {}
        if path and os.path.exists(path):
            d = json.load(open(path))
            self.width = int(d.get("bin_width_pct", 5))
            for k, v in d["factor_by_gc_bin"].items():
                self.factors[int(k.split("-")[0]) // self.width] = float(v)
        self.enabled = bool(self.factors)

    def bin_of(self, gc_fraction):
        return min(int(100 / self.width) - 1, int(gc_fraction * 100) // self.width)

    def factor(self, gc_bin):
        # bins with no measurement are the extreme tails, where real coverage is near zero; falling back
        # to 1.0 there would invent depth the capture does not produce
        return self.factors.get(gc_bin, 0.0) if self.enabled else 1.0

    def label(self, gc_bin):
        return f"{gc_bin * self.width}-{(gc_bin + 1) * self.width}"


def quality_model(paths):
    """The ART quality-model arguments: a fitted profile where one is configured, else stock HS25.

    HS25 is HiSeq 2500 chemistry with continuous quality scores. Current instruments bin qualities into
    a handful of levels, so stock HS25 produces quality strings unlike anything a caller sees today.
    `art_profile_r1`/`art_profile_r2` in the site configuration point at a profile fitted from real
    reads with `art_profiler_illumina`.
    """
    r1, r2 = (paths or {}).get("art_profile_r1"), (paths or {}).get("art_profile_r2")
    if r1 and r2:
        return f"-1 {r1} -2 {r2}"
    return "-ss HS25"


def merged_capture(bed_path, chroms, pad=100, gap=200):
    """Capture intervals for the requested chromosomes, padded and merged."""
    by_chrom = defaultdict(list)
    with open(bed_path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split("\t")
            if f[0] not in chroms:
                continue
            by_chrom[f[0]].append((max(1, int(f[1]) + 1 - pad), int(f[2]) + pad))
    out = {}
    for c, ivs in by_chrom.items():
        ivs.sort()
        merged = [list(ivs[0])]
        for s, e in ivs[1:]:
            if s - merged[-1][1] <= gap:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        out[c] = [tuple(m) for m in merged]
    return out


# Off-target coverage bands, as (name, distance-from-bait window in bp, depth relative to on-target).
# A hybrid-capture library is not confined to its bait set: probes pull down flanking sequence, so
# coverage falls away from the bait edge over a kilobase or two rather than stopping at it, and a thin
# background covers the rest of the genome. Building only on-target reads leaves everything else at
# exactly zero depth, which no real exome shows and which makes off-target copy-number signal, mapping
# artefacts and off-target germline calls impossible to exercise.
# Depths are the mean over each band, not the peak at the bait edge: real flank coverage falls off
# within a couple of hundred bases, so averaging over 0-500 bp is well below what the edge itself shows.
# With these values a chr6 library comes out around 60-65 % on target, which is the real range.
OFF_TARGET_BANDS = [("proximal", (1, 500), 0.15), ("mid", (501, 2000), 0.02)]
# The distal set samples the genome-wide background rather than tiling it: a couple of thousand windows
# per chromosome, at the depth such regions really carry. Any window it covers looks like real off-target
# sequence; the library's overall off-target read count is lower than a real one because the untiled
# remainder contributes nothing. Local depth realism is worth more here than the headline read count,
# since a caller reading one of these windows has to see what a real off-target region looks like.
DISTAL_DEPTH = 0.012          # relative to on-target, for random windows away from any bait


def off_target_bands(capture, chrom, chrom_length, rng, bands=OFF_TARGET_BANDS,
                     n_distal=2000, distal_width=5000, min_len=150):
    """Interval sets for each off-target band, plus distal windows.

    Returns [(name, relative_depth, [(start1, end1), ...]), ...]. Bands are measured outward from each
    capture interval edge and clipped so they never enter a neighbouring capture region or another band.
    """
    ivs = sorted(capture.get(chrom, []))
    if not ivs:
        return []
    out = []
    for name, (d_lo, d_hi), rel in bands:
        spans = []
        for i, (s, e) in enumerate(ivs):
            left_stop = ivs[i - 1][1] if i else 0
            right_start = ivs[i + 1][0] if i + 1 < len(ivs) else chrom_length
            lo, hi = max(left_stop + 1, s - d_hi), s - d_lo
            if hi - lo + 1 >= min_len:
                spans.append((lo, hi))
            lo, hi = e + d_lo, min(right_start - 1, e + d_hi)
            if hi - lo + 1 >= min_len:
                spans.append((lo, hi))
        if spans:
            out.append((name, rel, sorted(spans)))
    # distal: random windows clear of every bait and every band
    import bisect
    reach = max(hi for _n, (_lo, hi), _r in bands)
    blocked = [(max(1, s - reach), e + reach) for s, e in ivs]
    starts = [b[0] for b in blocked]
    distal, tries = [], 0
    while len(distal) < n_distal and tries < n_distal * 50:
        tries += 1
        pos = rng.randrange(1, max(2, chrom_length - distal_width))
        j = bisect.bisect_right(starts, pos + distal_width)
        if any(bs <= pos + distal_width and be >= pos for bs, be in blocked[max(0, j - 3):j + 1]):
            continue
        distal.append((pos, pos + distal_width - 1))
    if distal:
        out.append(("distal", DISTAL_DEPTH, sorted(distal)))
    return out


def depth_denominator(clones, purity, tumor=True):
    """Copy-weighted material at a baseline-ploidy locus, used to normalise depth.

    Depth is proportional to the number of DNA copies in the sequenced material. Dividing every locus by
    this baseline makes an unaltered region come out at the requested depth, a loss come out lower and an
    amplification higher, in the same proportion the clone model's expected VAF assumes.

    `tumor=False` returns 2.0, because a normal library is diploid and its depth has nothing to do with
    the tumour's ploidy. The flag exists because omitting it was a real defect: `source_plan(tumor=False)`
    returns two haplotypes at weight 1.0 each, and dividing that flat plan by the TUMOUR mixture
    denominator put every IGI-SYN-SEQ-02 normal library at 69 % of its designed depth -- with WGD and
    purity 0.45 the denominator is 0.45*1*4 + 0.55*2 = 2.9, and 2/2.9 = 0.690, so 100x normal WES was
    delivered at 69x and 30x normal WGS, HiFi and ONT at 20.7x.

    It went unnoticed for two reasons worth recording. IGI-SYN-SEQ-01 cannot show it: no WGD and purity
    0.70 give 0.70*1*2 + 0.30*2 = 2.0 exactly, the right answer by coincidence. And every depth and
    allele-fraction check in the acceptance suite measures a RATIO -- allele fractions, depth between
    copy-number regions, truth-map fractions -- and a ratio is blind to a constant factor on one library
    by construction. Nothing asked the normal library its absolute depth; nothing looked at the normal
    library at all. This flag and `tumor=False` must therefore stay the SAME argument that selects the
    flat plan, so the plan and its normaliser cannot disagree again.
    """
    if not tumor:
        return 2.0
    base_total = sum(clones.base)
    return purity * sum(clones.excl.values()) * base_total + (1.0 - purity) * 2.0


def source_plan(clones, purity, chrom, pos, tumor=True):
    """(source, haplotype, copy kind, weight) tuples for one locus.

    Weights are absolute copy-weighted contributions, not normalised to 1, so their sum varies with local
    copy number and carries the depth signal. Divide by `depth_denominator` to convert to coverage.

    Read depth follows the number of copies present, not the number of cells: a clone contributes in
    proportion to its exclusive cell fraction times the absolute copy number of that haplotype at this
    locus. An amplified haplotype therefore contributes proportionally more reads and a lost one none,
    and the resulting allele fractions match the expected VAF computed by the clone model, which divides
    by the same mean local copy number.
    """
    germ = clones.base_at(chrom, pos, germline=True)
    if not tumor:
        # The normal library does not vary with the TUMOUR's copy number -- but it does vary with the
        # individual's own. A male has one non-PAR chrX and one chrY, so this returns one haplotype
        # there and two on an autosome, and the library comes out at half depth on the sex chromosomes
        # exactly as a real male's does. It used to return a flat two copies everywhere, which is why
        # both male datasets sequenced chrX and chrY at full autosomal depth.
        return [("NORMAL", h, "all", float(c)) for h, c in enumerate(germ) if c > 0]
    raw = []
    for src, frac in clones.excl.items():
        if frac <= 0:
            continue
        a, b, _ = clones.cn(src, chrom, pos)
        for hap, cn in enumerate((a, b)):
            if not cn:
                continue
            # One copy of the haplotype carries everything this clone has: truncal variants from before
            # and after the copy-number changes, plus the clone's own. The remaining copies existed
            # before those later events, so they carry only the pre-CNA truncal variants. This is what
            # keeps multiplicity right under whole-genome doubling, where a haplotype has several copies.
            raw.append((src, hap, "all", purity * frac * 1))
            if cn > 1:
                raw.append((src, hap, "pre_cna", purity * frac * (cn - 1)))
    # The normal cells inside a tumour library carry the same germline ploidy, so they contribute one
    # haplotype on a male's sex chromosomes rather than two.
    raw += [("NORMAL", h, "all", (1.0 - purity) * c) for h, c in enumerate(germ) if c > 0]
    return raw


def cn_profile(clones, chrom, pos):
    """A hashable copy-number state at a locus, used to group intervals that share a coverage plan."""
    return tuple(sorted((c, clones.cn(c, chrom, pos)[0], clones.cn(c, chrom, pos)[1]) for c in clones.clones))


def splice_junctions(seq, start1, jns):
    """Replace each junction's own window inside an interval, returning (reduced_seq, [contigs]).

    The interval keeps its length: for every junction, a window the size of its contig is excised from
    the wild-type sequence and the contig is returned to be written as its own record alongside. So the
    copy contributes the same number of bases whether or not it carries a rearrangement, which is what
    keeps coverage and allele fractions right, while the junction is still present at this copy's depth.

    The builder used to replace the ENTIRE interval with one contig. A WGS interval is 5 Mb and a contig
    is 1.2 kb, so a copy carrying a junction lost ~99.98 % of its sequence over that interval. See
    `junctions_in` for what that cost.

    Excision is clamped, because `seq` is the EDITED haplotype and germline indels mean its length is not
    exactly `end1 - start1 + 1`; an offset derived from reference coordinates can land past either end.
    """
    extra = []
    for pos, jn in jns:
        contig = jn["sequence"]
        off = max(0, min(len(seq), pos - start1))
        half = len(contig) // 2
        lo, hi = max(0, off - half), min(len(seq), off + half)
        seq = seq[:lo] + seq[hi:]
        extra.append(contig)
    return seq, extra


class WesBuilder:
    """Write per-source interval FASTAs for an exome library, then simulate reads from them."""

    def index_junctions(self, junctions):
        """Index junction contigs by the interval-bearing breakpoints they replace.

        A junction sits on one copy of one haplotype in one clone. That copy therefore carries the
        rearrangement instead of the wild-type sequence, which is why the junction is emitted in place of
        the "all" copy rather than alongside it: otherwise the junction reads would be added on top of an
        unchanged background and the allele fraction would be too high.
        """
        self.junctions = junctions
        self.jn_by_site = {}
        for j in junctions:
            for chrom, pos in ((j["chrom"], j["pos"]), (j.get("end_chrom"), j.get("end"))):
                if not chrom or pos in (None, ""):
                    continue
                self.jn_by_site.setdefault((chrom, j["clone"], j["hap"]), []).append((int(pos), j))

    def junctions_in(self, chrom, start1, end1, clone, hap):
        """EVERY junction whose breakpoint falls in this interval for this clone and haplotype.

        This returned a single junction until 2026-10-09, and that silently lost designed events. WGS
        intervals are 5 Mb, so two designed breakpoints on the same clone and haplotype within 5 Mb
        collided and only the first was ever realised. It cost five events across the two datasets --
        ds-01 SV-0040 behind SV-0036 on chr13, SV-0044 behind SV-0016 on chr17, SV-0047 behind SV-0025
        on chr8, ds-02 SV-0094 behind SV-0063 on chr1 and SV-0058 behind SV-0016 on chr17 -- each
        absent from the library while the truth table claimed it. The acceptance check that counts
        designed breakpoints against placed ones was right; the builder was wrong.

        A junction is still handed out ONCE overall. The off-target bands overlap the capture flanks, so
        without that the same rearrangement would be placed in more than one pass and its reads counted
        twice.
        """
        out = []
        for pos, j in self.jn_by_site.get((chrom, clone, hap), []):
            if start1 <= pos <= end1 and j["id"] not in self._jn_placed:
                self._jn_placed.add(j["id"])
                out.append((pos, j))
        return out

    def __init__(self, env, events_by_chrom, purity, workdir, gc_bias=None):
        self.env = env
        self.events = events_by_chrom
        self.purity = purity
        self.workdir = workdir
        # Record ids share the read names' problem: a counter starting at 1 in every per-chromosome run
        # collides on merge, and the read-name-to-record map then points at up to 24 different sources for
        # one id. Namespaced per chromosome so the merged map stays unambiguous.
        self._n_rec = 0
        self.record_prefix = ""
        self.record_map = []       # (record id, chrom, start, end, source, hap, copy kind, interval set)
        self.rejected = []         # designed somatic edits that could not be applied
        self.germline_rejected = 0
        # Set here for a tumour library and recomputed in write_source_fastas once the library is known;
        # `tumor` is not an argument to __init__, so this cannot be final. See depth_denominator.
        self.tumor = None
        self.denom = depth_denominator(env.clones, purity) if purity is not None else 2.0
        self.junctions = []
        self.jn_by_site = {}
        self.junctions_used = []
        self._jn_placed = set()
        self.gc = gc_bias or GcBias()
        os.makedirs(workdir, exist_ok=True)

    def write_source_fastas(self, capture, tumor=True, max_intervals=None, tag=""):
        """One FASTA per (source, haplotype); each record is one capture interval on that haplotype.

        Returns {(source, hap): (path, weight)} with weights averaged over intervals.
        """
        # The denominator belongs to the library, not to the dataset: a normal library is diploid and is
        # normalised by 2.0 whatever the tumour's ploidy. Derived from the same `tumor` flag that selects
        # the plan, so the two cannot drift.
        self.tumor = tumor
        self.denom = depth_denominator(self.env.clones, self.purity, tumor=tumor)
        handles = {}
        weights = {}
        n = 0
        for chrom, ivs in sorted(capture.items()):
            evs = self.events.get(chrom, [])
            for start1, end1 in ivs:
                mid = (start1 + end1) // 2
                prof = cn_profile(self.env.clones, chrom, mid) if tumor else ("normal",)
                pid = self._profile_id(prof)
                # With no GC model there is nothing to separate, so every interval shares one bin. Keying
                # by GC regardless fragmented a WGS chromosome into 126 sources instead of 18, which is
                # seven times the ART invocations and seven times the files for no difference in output.
                gcb = self.gc.bin_of(self.env.genome.gc(chrom, start1 - 1, end1)) if self.gc.enabled else 0
                if self.gc.enabled and self.gc.factor(gcb) <= 0:
                    continue          # the capture produces essentially nothing at this GC
                for src, hap, kind, w in source_plan(self.env.clones, self.purity, chrom, mid, tumor=tumor):
                    key = (src, hap, kind, pid, gcb)
                    if key not in handles:
                        path = os.path.join(
                            self.workdir,
                            f"{'tumor' if tumor else 'normal'}{tag}_{src}_hap{hap}_{kind}_cn{pid}"
                            f"_gc{gcb:02d}.fa")
                        handles[key] = (path, open(path, "w"))
                        weights[key] = w
                    use = [] if src == "NORMAL" else evs
                    # a pre-CNA copy carries only truncal events that predate the copy-number changes
                    clone = "T" if (src == "NORMAL" or kind == "pre_cna") else src
                    pre_only = (kind == "pre_cna")
                    jns = [] if (src == "NORMAL" or kind != "all") else \
                        self.junctions_in(chrom, start1, end1, src, hap)
                    seq, stats = haplotype_sequence(self.env.genome, self.env.germline, use,
                                                    self.env.clones, chrom, hap, clone, start1, end1,
                                                    strict=False, only_pre_cna=pre_only)
                    # The junction contigs are spliced INTO this copy's interval, each in place of the
                    # 2*FLANK window its own breakpoint sits in, rather than replacing the whole
                    # interval with one contig.
                    #
                    # Replacing the interval is what the builder used to do, and it cost far more than
                    # the lost events above: a WGS interval is 5 Mb and a junction contig is 1.2 kb, so
                    # a copy carrying a junction contributed 1/4,000th of its sequence over that
                    # interval and its reads all but disappeared. That is measurable in the delivered
                    # data -- every one of the 10 chr6 T_LOH sites in ds-01 sits inside a
                    # junction-replaced T hap0 interval, and T_LOH is the one tier whose allele
                    # fraction failed acceptance, at 24 % deviation against a 12 % bound. No other tier
                    # had a single site in those intervals and no other tier failed.
                    #
                    # Splicing conserves the interval's length, so coverage and allele fractions are
                    # unchanged, the junction is present at the copy's own local depth, and any number
                    # of junctions in one interval are each represented.
                    seq, extra_records = splice_junctions(seq, start1, jns)
                    for _pos, jn in jns:
                        self.junctions_used.append((jn["id"], chrom, start1, end1, src, hap))
                    # a designed somatic edit that fails to apply means the reads will not contain a
                    # change the truth table claims, so it is collected and raised rather than dropped
                    if stats.get("somatic_rejected"):
                        self.rejected.extend(stats["somatic_rejected"])
                    self.germline_rejected += stats.get("germline_rejected", 0)
                    # The junction contigs ride along as their own records in the same file, so they
                    # are sequenced at this copy's coverage. `extra_records` is empty unless a
                    # breakpoint fell in this interval.
                    to_write = ([seq] if len(seq) >= 100 else []) + extra_records
                    if not to_write:
                        continue
                    fh = handles[key][1]
                    for rec_seq in to_write:
                        # A stable id, unique across every source file. The previous name omitted `kind`
                        # and the copy-number profile, so the "all" and "pre_cna" files produced
                        # identical ART read ids and 860k of 2.0M names collided.
                        self._n_rec += 1
                        rid = f"e{self.record_prefix}{self._n_rec:09d}"
                        fh.write(f">{rid}\n")
                        self.record_map.append((rid, chrom, start1, end1, src, hap,
                                                kind, tag.lstrip("_") or "on_target"))
                        for i in range(0, len(rec_seq), 60):
                            fh.write(rec_seq[i:i + 60] + "\n")
                n += 1
                if max_intervals and n >= max_intervals:
                    break
            if max_intervals and n >= max_intervals:
                break
        out = {}
        for key, (path, fh) in handles.items():
            fh.close()
            out[key] = (path, weights[key])      # per-interval weight for this copy-number profile
        if self.rejected:
            uniq = sorted(set(self.rejected))
            raise RuntimeError(
                f"{len(uniq)} designed somatic edits could not be applied, so the reads would not "
                f"contain changes the truth table describes: {uniq[:8]}")
        return out, n

    def write_viral_sources(self, payloads, tag=""):
        """One source FASTA per viral genome, at the dosage the catalog designs.

        Deliberately separate from `write_source_fastas`. That function's invariant is that a copy
        contributes the same number of bases over an interval whether or not it carries a rearrangement
        -- `splice_junctions` excises a window exactly the size of the contig it returns -- and that is
        what keeps host coverage and allele fractions right. Viral material is additional by definition,
        so splicing it in place of host sequence would be wrong in both directions: the host would lose
        depth it should keep, and a 171 kb episome would displace 171 kb of chromosome.

        The key matches the 5-tuple `simulate` unpacks, so a viral source is sequenced by exactly the
        same path, at `depth * weight / denom`, as any other copy.
        """
        out = {}
        for pl in payloads:
            w = (self.purity * pl["ccf"] * pl["copies"]) if pl.get("tumor_weighted") else pl["copies"]
            if w <= 0:
                continue
            seq = pl["sequence"]
            # '-' not ':' -- the source name reaches a shell command line through `simulate`
            key = (f"VIRUS-{pl['slug']}", 0, "payload", 0, 0)
            path = os.path.join(
                self.workdir,
                f"{'tumor' if self.tumor else 'normal'}{tag}_virus_{pl['slug']}.fa")
            self._n_rec += 1
            rid = f"e{self.record_prefix}{self._n_rec:09d}"
            with open(path, "w") as fh:
                fh.write(f">{rid}\n")
                for i in range(0, len(seq), 60):
                    fh.write(seq[i:i + 60] + "\n")
            self.record_map.append((rid, pl["contig"], 1, len(seq), pl["clone"], 0,
                                    "payload", tag.lstrip("_") or "viral"))
            out[key] = (path, w)
        return out

    def _profile_id(self, prof):
        if not hasattr(self, "_profiles"):
            self._profiles = {}
        if prof not in self._profiles:
            self._profiles[prof] = len(self._profiles)
        return self._profiles[prof]

    def simulate(self, sources, art_cmd, depth, out_prefix, read_len=150, seed=1, qual="-ss HS25"):
        """Run ART per source at coverage proportional to its weight; returns the FASTQ pieces."""
        pieces = []
        for i, (key, (path, weight)) in enumerate(sorted(sources.items())):
            src, hap, kind, pid, gcb = key
            # weight is an absolute copy-weighted contribution, so dividing by the baseline makes total
            # depth track local copy number: a deleted region is shallower and an amplicon deeper, rather
            # than every locus receiving the same depth with only the allele mixture changing.
            # ART accepts fractional fold-coverage; rounding to an integer distorts the smallest clones
            # most, turning a 2.33x target into 2x.
            # capture efficiency at this GC, normalised so the curve redistributes depth rather
            # than rescaling the library
            cov = max(0.001, depth * weight / self.denom * self.gc.factor(gcb))
            pre = os.path.join(self.workdir,
                               f"{os.path.basename(out_prefix)}_{src}_h{hap}_{kind}_cn{pid}_gc{gcb:02d}_")
            cmd = art_cmd.format(args=(f"{qual} -i {path} -p -l {read_len} -f {cov:.5f} -m 350 -s 60 "
                                       f"-rs {seed + i} -na -o {pre}"))
            subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True)
            pieces.append((f"{pre}1.fq", f"{pre}2.fq", src, hap, round(cov, 5)))
        return pieces


def write_record_map(record_map, path):
    """The map from each source record to where it came from, for the truth bundle."""
    import gzip
    with gzip.open(path, "wt") as fh:
        fh.write("record\tchrom\tstart\tend\tsource\thaplotype\tcopy_kind\tinterval_set\n")
        for row in record_map:
            fh.write("\t".join(str(x) for x in row) + "\n")
    return path


def concat_fastqs(pieces, out_r1, out_r2, gzip_output=True):
    """Concatenate per-source FASTQs into one library, optionally bgzip-compressed."""
    for idx, out in ((0, out_r1), (1, out_r2)):
        parts = [p[idx] for p in pieces if os.path.exists(p[idx])]
        if not parts:
            continue
        if gzip_output:
            with open(out, "wb") as fh:
                cat = subprocess.Popen(["cat"] + parts, stdout=subprocess.PIPE)
                gz = subprocess.Popen(["gzip", "-c"], stdin=cat.stdout, stdout=fh)
                cat.stdout.close()
                if gz.wait() or cat.wait():
                    raise RuntimeError(f"failed to write {out}")
        else:
            with open(out, "w") as fh:
                subprocess.run(["cat"] + parts, stdout=fh, check=True)
    return out_r1, out_r2
