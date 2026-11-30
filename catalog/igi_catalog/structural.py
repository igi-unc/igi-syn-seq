"""Structural variant and viral-integration designer.

Structural variants are specified in reference coordinates with a type, a size, the haplotype and clone
that carry them, and their effect on any gene they touch. A subset is placed deliberately inside coding
sequence, so the exon-level consequence is part of the truth rather than an accident of position.

Viral events are either integrations, which add a junction in the tumour genome and a host-virus fusion
transcript, or episomes, which add copies of the viral genome without a host junction.
"""
import random

from .clones import detection_class
from .junctions import CHIMERA_HOST_FLANK, CHIMERA_TPM_FRACTION

CHR1TO6 = {f"chr{i}" for i in range(1, 7)}
SV_TYPES = ["DEL", "DUP", "INV", "TRA", "INS"]
MEI_FAMILIES = ["L1HS", "AluY", "SVA_E"]

# log-spaced size classes, in bp, for the non-fusion SV set
SIZE_CLASSES = [(50, 500), (500, 5_000), (5_000, 50_000), (50_000, 500_000), (500_000, 5_000_000)]


class StructuralDesigner:
    def __init__(self, env, ds_name, ds_cfg, cfg, rng, next_id):
        self.env = env
        self.ds = ds_name
        self.dcfg = ds_cfg
        self.cfg = cfg
        self.rng = rng
        self.next_id = next_id
        self.events = []
        self.viral = []
        self.cards = []
        self.genes = [t for t in env.rep.values()
                      if t.chrom in {f"chr{i}" for i in list(range(1, 23))} | {"chrX"} and len(t.cds) >= 3]

    # ------------------------------------------------------------------ helpers
    def _pick_gene(self, expressed=True):
        for _ in range(200):
            t = self.rng.choice(self.genes)
            tpm = self.env.expr.gene(t.gene_id)
            if (tpm > 5) == expressed:
                return t, tpm
        return None, 0.0

    def _exon_span(self, t, n_exons):
        """Genomic span covering n_exons consecutive coding exons, and the exons chosen."""
        segs = t.cds if t.strand == "+" else t.cds[::-1]
        if len(segs) <= n_exons:
            return None
        i = self.rng.randrange(0, len(segs) - n_exons)
        chosen = segs[i:i + n_exons]
        lo = min(s for s, _ in chosen)
        hi = max(e for _, e in chosen)
        return lo, hi, i + 1, i + n_exons

    def _coding_effect(self, t, start1, end1, svtype):
        """Effect of removing or duplicating [start1, end1] within a transcript's CDS."""
        removed = sum(max(0, min(e, end1) - max(s, start1) + 1) for s, e in t.cds)
        if removed == 0:
            return "intronic_or_utr", 0
        total = sum(e - s + 1 for s, e in t.cds)
        if svtype == "DEL" and removed >= total * 0.95:
            return "whole_gene_loss", removed
        frame = "in_frame" if removed % 3 == 0 else "out_of_frame"
        kind = {"DEL": "exon_loss", "DUP": "exon_duplication", "INV": "exon_inversion"}.get(svtype, "exon_disruption")
        return f"{kind}_{frame}", removed

    # ------------------------------------------------------------------ SVs
    def _rna_consequence(self, t, svtype, start1, end1, vaf):
        """The transcript the SV leaves behind: its novel junction, frame and protein.

        Paired with `TranscriptomeBuilder.add_sv_transcript`, which builds the same exon list into a
        record, so the truth and the reads are derived from one function rather than two.
        """
        blank = {"rna_novel_junction": "", "rna_frame": "", "rna_junction_peptide": "",
                 "rna_transcript_len": "", "expected_transcript_fraction": "",
                 "rna_exons_lost": "", "rna_exons_gained": ""}
        if t is None or svtype not in ("DEL", "DUP", "INV") or not t.exons:
            return blank
        from .transcriptome import sv_exons, exon_sequence
        from .annotation import translate
        mut = sv_exons(t, svtype, start1, end1)
        if not mut:
            return blank
        def junctions(exons):
            o = sorted(exons) if t.strand == "+" else sorted(exons, reverse=True)
            return [((a[1], b[0]) if t.strand == "+" else (a[0], b[1]))
                    for a, b in zip(o, o[1:])]
        novel = [j for j in junctions(mut) if j not in set(junctions(t.exons))]
        stub = type(t)(tid=t.tid + ".sv", gene_id=t.gene_id, gene_name=t.gene_name,
                       gene_type=t.gene_type, chrom=t.chrom, strand=t.strand,
                       start=min(s for s, _ in mut), end=max(e for _, e in mut),
                       exons=mut, cds=[], tags=[], level=t.level)
        seq = exon_sequence(self.env.genome, stub)
        pep = ""
        if novel:
            d, _a = novel[0]
            upstream = 0
            for s, e in (sorted(mut) if t.strand == "+" else sorted(mut, reverse=True)):
                if (t.strand == "+" and e > d) or (t.strand == "-" and s < d):
                    break
                upstream += e - s + 1
            lo = max(0, (upstream // 3 - 10) * 3)
            pep = translate(seq[lo:lo + 63]).split("*")[0]
        ref_n, mut_n = len(t.exons), len(mut)
        return {
            "rna_novel_junction": ";".join(f"{a}-{b}" for a, b in novel),
            "rna_frame": ("in_frame" if (len(seq) - len(exon_sequence(self.env.genome, t))) % 3 == 0
                          else "out_of_frame"),
            "rna_junction_peptide": pep,
            "rna_transcript_len": len(seq),
            # share of the gene's transcripts carrying the rearrangement in the library
            "expected_transcript_fraction": round(vaf, 4),
            "rna_exons_lost": max(0, ref_n - mut_n),
            "rna_exons_gained": max(0, mut_n - ref_n),
        }

    def make_sv(self, svtype, clone, coding=False, size_class=None):
        cm = self.env.clones
        gene = None
        if coding:
            gene, _tpm = self._pick_gene(expressed=True)
            if gene is None:
                return None
            span = self._exon_span(gene, self.rng.choice([1, 1, 2, 3]))
            if span is None:
                return None
            start1, end1, ex_from, ex_to = span
            # widen into the flanking introns so the breakpoints are not exactly at exon boundaries
            start1 = max(1, start1 - self.rng.randrange(30, 400))
            end1 = end1 + self.rng.randrange(30, 400)
            chrom = gene.chrom
        else:
            lo, hi = size_class or self.rng.choice(SIZE_CLASSES)
            size = self.rng.randrange(lo, hi)
            chrom = self.rng.choice(sorted({t.chrom for t in self.genes}))
            limit = self.env.genome.lengths[chrom] - size - 1_000_000
            if limit <= 1_000_000:
                return None
            start1 = self.rng.randrange(1_000_000, limit)
            end1 = start1 + size
        if svtype == "TRA":
            other = self.rng.choice([c for c in sorted({t.chrom for t in self.genes}) if c != chrom])
            end_chrom, end_pos = other, self.rng.randrange(1_000_000, self.env.genome.lengths[other] - 1_000_000)
        else:
            end_chrom, end_pos = chrom, end1
        hap = self.rng.choice(cm.retained_haplotypes(clone, chrom, start1) or [0])
        vaf, _m, tcn = cm.vaf(chrom, start1, hap, clone, pre_cna=(clone == "T"))
        effect, removed = ("na", 0)
        if gene is not None and svtype != "TRA":
            effect, removed = self._coding_effect(gene, start1, end1, svtype)
        ins_seq = ""
        ins_len = None
        if svtype == "INS":
            fam = self.rng.choice(MEI_FAMILIES)
            ins_len = {"L1HS": 6000, "AluY": 300, "SVA_E": 2000}[fam] + self.rng.randrange(-100, 100)
            effect = f"mobile_element_{fam}"
            ins_seq = f"<{fam}:{ins_len}>"
            # AN INSERTION HAS NO REFERENCE SPAN. `start1`/`end1` were sampled as a span by the generic
            # path above, and leaving `end` and `size` at those values described an event that does not
            # exist: a 382 bp AluY was published as `size=1009517`, an L1HS of 6033 as `size=25380`, and
            # the start/end pair spanned kilobases to megabases of reference the event never touches.
            # `realise` was never fooled -- it keeps start..end as reference and inserts at `start`, so
            # the READS are right -- but the truth row was unusable, and `_usable` also treated the
            # phantom span as occupied and excluded other SVs from it. END=POS and SVLEN=inserted
            # length is the VCF convention, and `derived.py` already shapes its viral insertions that
            # way; this makes the two agree. Reported by the LENS structural-variant reviewer.
            end_pos = end1 = start1
        ev = {
            "event_id": self.next_id("SV"),
            "dataset": self.ds, "class": "sv", "subclass": ("coding" if coding else "non_coding"),
            "svtype": svtype, "chrom": chrom, "start": start1,
            "end_chrom": end_chrom, "end": end_pos,
            # INS: the number of bases gained, which is the element's length. Everything else: the
            # reference span. TRA has neither.
            "size": (ins_len if svtype == "INS" else
                     "" if svtype == "TRA" else end_pos - start1),
            "gene": gene.gene_name if gene else "", "transcript": gene.tid if gene else "",
            "exons_affected": (f"{ex_from}-{ex_to}" if coding and gene else ""),
            "coding_effect": effect, "cds_bp_affected": removed,
            # WHAT THIS SV DOES TO THE RNA, declared rather than left to be re-derived. The reviewer
            # asked for the novel junction, the frame and the junction protein so sequence can be
            # scored and not just existence; `rna_novel_junction` is empty when the rearrangement
            # leaves the transcript's exons untouched, which distinguishes "no RNA consequence" from
            # "not computed".
            **self._rna_consequence(gene, svtype, start1, end1, vaf),
            "inserted_sequence": ins_seq,
            "haplotype": hap, "clone": clone, "ccf": cm.ccf(clone),
            "clonality_tier": cm.clonality_tier(clone, chrom, start1, hap),
            "expected_vaf_dna": round(vaf, 4), "tumor_cn_at_locus": round(tcn, 2),
            "gene_tpm": round(self.env.expr.gene(gene.gene_id), 3) if gene else "",
            "wes_visible": self._captured(chrom, start1) or self._captured(end_chrom, end_pos),
            "chr1to6": chrom in CHR1TO6 and end_chrom in CHR1TO6,
        }
        ev["detection_class"], ev["expected_alt_reads_at_reference_depth"] = \
            detection_class(vaf, self.cfg)
        self.events.append(ev)
        return ev

    # must match the padding used when the exome intervals are built for generation
    # (pipeline.merged_capture pad=100); gap-merging there can admit a few more breakpoints, so this
    # flag is a conservative predictor and the junctions table written by the run is authoritative
    CAPTURE_PAD = 100

    def _captured(self, chrom, pos, flank=CAPTURE_PAD):
        return self.env.ctx.exome.any(chrom, max(0, pos - 1 - flank), pos + flank)

    # ------------------------------------------------------------------ viruses
    def make_viruses(self, clones):
        cm = self.env.clones
        for spec in self.dcfg.get("viruses", []):
            mode = spec["mode"]
            clone = spec.get("clone", "T")
            ev = {
                "event_id": self.next_id("VIR"),
                "dataset": self.ds, "class": "virus", "subclass": mode,
                "virus": spec["name"], "accession": spec["accession"],
                "clone": clone, "ccf": cm.ccf(clone),
                "copies_per_cell": spec.get("copies", 1),
                "expressed": spec.get("expressed", False),
                "normal_trace_copies": spec.get("normal_trace_copies", 0),
            }
            if mode == "integrated":
                chrom, pos = spec["site"].split(":")
                pos = int(pos)
                # The haplotype decides the dosage, because the virus is carried at whatever copy
                # number its host haplotype has: ds-02's chr8 MYC_amp is cn [2, 18], so hap1 is a
                # nine-fold difference from hap0. Left to the draw it is not a property of the design
                # at all -- it moves whenever anything upstream consumes a different number of random
                # numbers. Regenerating ds-02 against its grafted germline on 2026-11-03 moved this
                # one hap1 -> hap0 and took the only amplified integration in either dataset with it.
                # `haplotype:` in design.yaml pins it. The draw is still made either way, so pinning a
                # virus does not shift the stream for anything designed after it.
                retained = cm.retained_haplotypes(clone, chrom, pos) or [0]
                hap = self.rng.choice(retained)
                want = spec.get("haplotype")
                if want is not None:
                    want = int(want)
                    if want not in retained:
                        # Not a fallback: a haplotype at copy number 0 in this clone cannot carry an
                        # insertion, and silently moving it would restore exactly the invisible
                        # dosage change this key exists to prevent.
                        raise ValueError(
                            f"{self.ds} {spec['name']}: design pins the integration to haplotype "
                            f"{want} at {chrom}:{pos}, but clone {clone} retains {retained} there "
                            f"(copy number {cm.cn(clone, chrom, pos)[:2]})")
                    hap = want
                vaf, mults, tcn = cm.vaf(chrom, pos, hap, clone, pre_cna=(clone == "T"))
                ev.update({
                    # An integrated virus has no dosage of its own to set. It is ONE insertion on ONE
                    # haplotype, carried at whatever copy number that haplotype has where it landed, and
                    # `expected_vaf_dna` directly above has always been computed that way. The design's
                    # `copies` knob was being written here unreconciled, so the truth table claimed 3
                    # copies per cell while the VAF beside it assumed 18 (ds-02, hap1 inside MYC_amp)
                    # or 1 (ds-01, hap0 outside it). Deriving it closes that by construction.
                    "copies_per_cell": mults.get(clone, 1),
                    "chrom": chrom, "integration_pos": pos, "haplotype": hap,
                    "expected_vaf_dna": round(vaf, 4), "tumor_cn_at_locus": round(tcn, 2),
                    "host_junction": f"{chrom}:{pos}|{spec['accession']}:1",
                    # The host-virus chimeric TRANSCRIPT this integration produces, named here so the
                    # truth bundle describes it and a consumer can look for it by id. Its geometry is
                    # `junctions.CHIMERA_*`, shared with the RNA builder that emits it, so the table and
                    # the reads cannot disagree about which molecule is meant.
                    "chimeric_transcript": (
                        f"{ev['event_id']}|{spec['name']}|host_chimera@{chrom}:{pos}"
                        if spec.get("expressed") else ""),
                    "chimeric_host_flank_bp": CHIMERA_HOST_FLANK if spec.get("expressed") else "",
                    "chimeric_tpm_fraction": CHIMERA_TPM_FRACTION if spec.get("expressed") else "",
                    "wes_visible": self._captured(chrom, pos),
                    "chr1to6": chrom in CHR1TO6,
                })
            else:
                # An episome has no host junction and therefore no chimeric transcript.
                ev.update({"chrom": "", "integration_pos": "", "haplotype": "", "expected_vaf_dna": "",
                           "tumor_cn_at_locus": "", "host_junction": "",
                           "chimeric_transcript": "", "chimeric_host_flank_bp": "",
                           "chimeric_tpm_fraction": "",
                           "wes_visible": False, "chr1to6": True})
            self.viral.append(ev)
        return self.viral

    # ------------------------------------------------------------------ top level
    @staticmethod
    def _allocate(n, shares):
        """Integer counts summing to EXACTLY `n`, the remainder going to the largest fractions.

        Rounding each type independently does not sum to the total: with 100 SVs the non-coding half is
        50, and `round(25*5/9) + round(20*5/9) + 3*round(15*5/9)` is 14 + 11 + 24 = 49. The plan was
        therefore one entry short of the design before a single event was attempted, which is one of the
        two reasons the delivered catalogs held 99 SVs against a design.yaml that asks for 100.
        """
        total = sum(shares.values())
        raw = {k: n * v / total for k, v in shares.items()}
        out = {k: int(v) for k, v in raw.items()}
        rem = n - sum(out.values())
        for k in sorted(raw, key=lambda k: (-(raw[k] - int(raw[k])), k))[:max(0, rem)]:
            out[k] += 1
        return out

    def design(self, n_total, clones, log=print):
        plan = []
        n_coding = max(1, n_total // 2)
        for i in range(n_coding):
            plan.append((self.rng.choice(["DEL", "DEL", "DUP", "INV"]), True, None))
        per_type = {"DEL": 25, "DUP": 20, "INV": 15, "TRA": 15, "INS": 15}
        for t, n in self._allocate(n_total - n_coding, per_type).items():
            for _ in range(n):
                plan.append((t, False, self.rng.choice(SIZE_CLASSES)))
        self.rng.shuffle(plan)
        # Spare candidates, so a site that cannot be placed is REPLACED rather than silently lost. The
        # loop below stops at `n_total` either way, so these are only drawn on when something failed.
        spare = [(self.rng.choice(["DEL", "DUP", "INV"]), False, self.rng.choice(SIZE_CLASSES))
                 for _ in range(max(8, n_total // 5))]
        made = 0
        for svtype, coding, size_class in plan + spare:
            if made >= n_total:
                break
            clone = "T" if made < n_total // 2 else self.rng.choice(clones)
            if self.make_sv(svtype, clone, coding=coding, size_class=size_class):
                made += 1
        log(f"  structural variants: {made}/{n_total}")
        if made < n_total:
            log(f"  WARNING: {n_total - made} structural variant(s) short of the design target")
        v = self.make_viruses(clones)
        log(f"  viral events: {len(v)}")
        return self.events
