"""Cancer-testis antigen, ERV, and splice-variant designers.

These three classes are defined by expression rather than by a change in the genome, so each event says
what the transcriptome builder must produce and what a caller should therefore be able to see.

Tumour-specific versus tumour-associated is the distinction that matters for ERVs and splice variants:
  tumour-specific  - the locus or junction is absent from the normal reference panel, and for splice
                     variants is caused by a designed somatic variant at the splice site;
  tumour-associated - present in normals at low level, raised in the tumour, with no somatic cause.
"""
import csv
import gzip

from .annotation import translate
from .binding import NetMHCpan, spanning_peptides
from .expression import Expression
from .genome import revcomp

CHR1TO6 = {f"chr{i}" for i in range(1, 7)}
SPLICE_MECHANISMS = ["exon_skip", "intron_retention", "cryptic_5p", "cryptic_3p", "novel_exon"]


def load_gene_list(path):
    with open(path) as fh:
        return [l.strip() for l in fh if l.strip() and not l.startswith("#")]


def load_pan_normal(quant_sf):
    """Name -> normal-tissue 95th-percentile TPM from the LENS pan-normal reference.

    The table carries transcripts and ERV loci alike (31,292 `Hsap38.*` entries), so one lookup serves
    cancer-testis antigens and ERVs both.
    """
    out = {}
    op = gzip.open if str(quant_sf).endswith(".gz") else open
    with op(quant_sf, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        try:
            i_name, i_tpm = hdr.index("Name"), hdr.index("TPM")
        except ValueError:
            return out
        for line in fh:
            f = line.rstrip("\n").split("\t")
            name = f[i_name].split("|")[0]
            tpm = float(f[i_tpm])
            out[name] = tpm
            # transcripts carry a version suffix that callers strip; ERV locus ids are dotted throughout
            # and must not be truncated, so only ENST/ENSG-style names get an alias
            if name.startswith(("ENST", "ENSG")) and "." in name:
                out.setdefault(name.split(".")[0], tpm)
    return out


class ExpressedClassDesigner:
    def __init__(self, env, ds_name, ds_cfg, cfg, rng, next_id, paths):
        self.env = env
        self.ds = ds_name
        self.dcfg = ds_cfg
        self.cfg = cfg
        self.rng = rng
        self.next_id = next_id
        self.paths = paths
        self.events = []
        self.by_name = {}
        for t in env.rep.values():
            self.by_name.setdefault(t.gene_name, t)
        self.pan_normal = load_pan_normal(paths["pan_normal_quant"]) if paths.get("pan_normal_quant") else {}

    # ------------------------------------------------------------------ shared
    @staticmethod
    def _no_retained():
        return {"binding_tier_retained": "na", "best_rank_el_retained": None,
                "best_allele_retained": None, "best_peptide_retained": None,
                "best_allele_is_lost": False}

    def _retained(self):
        """The retained-allele fields for the event just scored, cleared so a stale set cannot be reused.

        `_score_window` is not called for every candidate (an isoform that does not change the protein
        never reaches it), and silently carrying the previous event's binding into this row would be a
        wrong truth value rather than a missing one.
        """
        out = getattr(self, "_last_retained", None) or self._no_retained()
        self._last_retained = self._no_retained()
        return out

    def _score_window(self, protein, first_changed, n_changed):
        """(rank, allele, peptide, tier, n_rank_lt2) over all alleles, and `self._last_retained` holding
        the same over the retained alleles only, per owner decision D4."""
        self._last_retained = self._no_retained()
        peps = spanning_peptides(protein, first_changed, n_changed, (8, 9, 10, 11))
        if not peps:
            return None, None, None, "na", 0
        res = self.env.netmhc.predict(sorted(peps), self.env.hla)
        best = None
        n_lt2 = 0
        for pep, al in res.items():
            r, allele, aff = NetMHCpan.best(al)
            if r <= 2.0:
                n_lt2 += 1
            if best is None or r < best[0]:
                best = (r, allele, aff, pep)
        if not best:
            return None, None, None, "na", 0
        rr, ral, _ra, rpep = NetMHCpan.best_over(res, sorted(peps), among=self.env.hla_retained)
        self._last_retained = {"binding_tier_retained": NetMHCpan.tier(rr),
                               "best_rank_el_retained": round(rr, 3) if rr is not None else None,
                               "best_allele_retained": ral, "best_peptide_retained": rpep,
                               "best_allele_is_lost": best[1] in self.env.hla_lost}
        return round(best[0], 3), best[1], best[3], NetMHCpan.tier(best[0]), n_lt2

    @staticmethod
    def longest_orf(seq, min_aa=8):
        """Longest methionine-started ORF over the three forward frames of `seq`."""
        best = ""
        for frame in range(3):
            prot = translate(seq[frame:])
            for piece in prot.split("*"):
                i = piece.find("M")
                if i >= 0 and len(piece) - i > len(best):
                    best = piece[i:]
        return best if len(best) >= min_aa else ""

    @staticmethod
    def geve_orf(seq, met_aa_length=None, min_aa=8):
        """The ORF gEVE declares for a locus, not merely the longest one in its span.

        gEVE gives each locus two lengths: `AA_length`, the ORF over the whole locus interval, and
        `Met_AA_length`, the interval from its first methionine -- column 9/10, the one a consumer
        translating gEVE actually reads. They disagree on 98% of the 33,969 loci, often enormously
        (171 -> 35, 128 -> 7). `longest_orf` returned the longest M-started ORF across three frames,
        which is a third thing again, so the catalog declared a peptide nobody else would derive: one
        shipped ERV carried a 169 aa declared protein against the 10 aa its consumer read, and
        peptide-level ERV recall was not a meaningful number as a result.

        So when gEVE declares a post-Met length, pick the ORF that MATCHES it and fall back to the
        longest only when none does. Reported by the LENS ERV reviewer, who verified the consumer side
        independently (16/16 of its translations matched gEVE's own AA_length).
        """
        cands = []
        for frame in range(3):
            for piece in translate(seq[frame:]).split("*"):
                i = piece.find("M")
                if i >= 0:
                    cands.append(piece[i:])
        if not cands:
            return "", "none"
        if met_aa_length:
            exact = [c for c in cands if len(c) == met_aa_length]
            if exact:
                return max(exact, key=len), "geve_met_orf"
            near = min(cands, key=lambda c: abs(len(c) - met_aa_length))
            if abs(len(near) - met_aa_length) <= 2:
                return near, "geve_met_orf_approx"
        best = max(cands, key=len)
        return (best, "derived_longest_orf") if len(best) >= min_aa else ("", "none")

    # ------------------------------------------------------------------ splice junction declaration
    #
    # COORDINATE CONVENTION, stated once because the two in circulation differ by one and the
    # ambiguity was already producing off-by-ones downstream:
    #
    #   junction_donor_pos     the LAST base of the upstream exon   (flanking exon base, not intron)
    #   junction_acceptor_pos  the FIRST base of the downstream exon (flanking exon base, not intron)
    #
    # Both are 1-based and on the forward genomic strand, so donor < acceptor on a plus-strand gene and
    # donor > acceptor on a minus-strand one; `junction_strand` says which. The intron is therefore
    # (donor+1 .. acceptor-1) on the plus strand. Motifs are reported in TRANSCRIPT orientation, so a
    # minus-strand gene's donor motif reads GT like any other.

    @staticmethod
    def _junctions(exons, strand):
        """Adjacent-exon junctions as (donor_pos, acceptor_pos) in transcript order."""
        ordered = sorted(exons) if strand == "+" else sorted(exons, reverse=True)
        out = []
        for (s1, e1), (s2, e2) in zip(ordered, ordered[1:]):
            out.append((e1, s2) if strand == "+" else (s1, e2))
        return out

    def _junction_motifs(self, chrom, donor, acceptor, strand):
        """The two intronic dinucleotides of a junction, in transcript orientation (GT..AG normally)."""
        if strand == "+":
            d = self.env.genome.seq(chrom, donor, donor + 2)
            a = self.env.genome.seq(chrom, acceptor - 3, acceptor - 1)
        else:
            d = revcomp(self.env.genome.seq(chrom, donor - 3, donor - 1))
            a = revcomp(self.env.genome.seq(chrom, acceptor, acceptor + 2))
        return f"{d}..{a}".upper()

    def _annotated_junctions(self, gene_id):
        """Every junction any annotated isoform of this gene already uses.

        Scoped to the gene on purpose. An exon skip joins two real annotated exons, so the junction it
        creates can legitimately exist in normal tissue -- the LENS splice reviewer measured GTEx means
        of 9.4, 1.8 and 0.59 for three of them, and five of six exon-skip events per dataset are
        correctly filtered out as a result. Whether a junction is novel to the GENE is the question
        that decides that, and it is answerable here; GTEx prevalence is not.
        """
        if not hasattr(self, "_annot_junc"):
            self._annot_junc = {}
        hit = self._annot_junc.get(gene_id)
        if hit is None:
            hit = set()
            for x in self._tx_by_gene_all().get(gene_id, ()):
                if x.exons:
                    hit.update(self._junctions(x.exons, x.strand))
            self._annot_junc[gene_id] = hit
        return hit

    def _tx_by_gene_all(self):
        if not hasattr(self, "_tbg"):
            self._tbg = {}
            for x in self.env.tx.values():
                self._tbg.setdefault(x.gene_id, []).append(x)
        return self._tbg

    def _splice_junction_fields(self, t, mech, exons_mut, exon_s, exon_e, causal,
                                junction_fraction, ccf):
        """Everything the splice truth owes a junction-based caller, per the reviewer's B1-B3.

        Without these a consumer has to re-implement skip_exon/retain_intron/cryptic_site/novel_exon
        against GENCODE and rebuild each isoform to find out what junction the design meant -- a second
        copy of this code living in their tree, which will drift.
        """
        ref = set(self._junctions(t.exons, t.strand))
        novel = [j for j in self._junctions(exons_mut, t.strand) if j not in ref]
        annotated = self._annotated_junctions(t.gene_id)
        out = {
            "junction_chrom": t.chrom, "junction_strand": t.strand,
            "junction_coord_convention": "flanking_exon_bases_1based_forward_strand",
            "n_novel_junctions": len(novel),
            # B3: the share of this GENE's reads in the LIBRARY that should cross the novel junction.
            # `junction_fraction` is the share within a carrying cell; a library also contains the
            # clone's non-carriers and the normal fraction, so the two differ and only the second is
            # what a PSI-like measurement sees.
            "expected_junction_fraction_in_carrier": round(junction_fraction, 4),
            "expected_junction_read_fraction": round(
                junction_fraction * ccf * self.env.clones.purity, 4),
        }
        if mech == "intron_retention":
            # B2: THERE IS NO JUNCTION. Retention presents as two exon<->intron boundaries, which
            # AltAnalyze names as paired E-I/I-E tokens whose coordinates are the boundary rather than
            # the intron. Declare the boundaries AND the interval so either convention can be matched.
            lo, hi = (exon_e + 1, None) if t.strand == "+" else (None, exon_s - 1)
            nxt = [x for x in sorted(t.exons) if x[0] > exon_e] if t.strand == "+" else \
                  [x for x in sorted(t.exons, reverse=True) if x[1] < exon_s]
            if nxt:
                if t.strand == "+":
                    lo, hi = exon_e + 1, nxt[0][0] - 1
                else:
                    lo, hi = nxt[0][1] + 1, exon_s - 1
            out.update({"retained_intron_start": lo, "retained_intron_end": hi,
                        "boundary_exon_intron": exon_e if t.strand == "+" else exon_s,
                        "boundary_intron_exon": (hi + 1) if hi else "",
                        "junction_donor_pos": "", "junction_acceptor_pos": "",
                        "junction_motif_reference": "", "junction_motif_mutant": "",
                        "junction_annotated_in_gencode": "", "junction_reading_frame": "",
                        # the reviewer's question, answered rather than left to them
                        "scored_as": "intron_retention_not_a_junction"})
            return out
        if not novel:
            out.update({"junction_donor_pos": "", "junction_acceptor_pos": "",
                        "junction_motif_reference": "", "junction_motif_mutant": "",
                        "junction_annotated_in_gencode": "", "junction_reading_frame": "",
                        "scored_as": mech})
            return out
        d, a = novel[0]
        mut_motif = self._junction_motifs(t.chrom, d, a, t.strand)
        # the reference motif of the site the causal variant destroyed, before it destroyed it
        ref_motif = mut_motif
        if causal:
            ref_motif = self._junction_motifs(t.chrom, exon_e, a, t.strand) if t.strand == "+" \
                else self._junction_motifs(t.chrom, exon_s, a, t.strand)
        # B1/C5: the phase the junction is actually read in. mSNAF enumerates all three and emits
        # peptides from each; 41% of what it produced on these junctions was not in the true ORF.
        upstream = 0
        ordered = sorted(exons_mut) if t.strand == "+" else sorted(exons_mut, reverse=True)
        for s, e in ordered:
            if (t.strand == "+" and e > d) or (t.strand == "-" and s < d):
                break
            upstream += e - s + 1
        out.update({
            "junction_donor_pos": d, "junction_acceptor_pos": a,
            "junction_motif_reference": ref_motif, "junction_motif_mutant": mut_motif,
            "junction_annotated_in_gencode": (d, a) in annotated,
            "junction_reading_frame": upstream % 3,
            "all_novel_junctions": ";".join(f"{x}-{y}" for x, y in novel),
            "scored_as": mech,
        })
        return out

    def _erv_host(self, chrom, start, end):
        """The protein-coding gene an ERV locus sits inside, and that gene's normal-tissue level.

        Built lazily into a per-chromosome list the first time it is asked for; the ERV design touches
        a few tens of loci, so a linear scan per locus is cheaper than an interval tree.
        """
        if not hasattr(self, "_host_idx"):
            self._host_idx, self._tx_by_gene = {}, {}
            for t in self.env.tx.values():
                self._tx_by_gene.setdefault(t.gene_id, []).append(t)
                if t.gene_type != "protein_coding" or not t.exons:
                    continue
                self._host_idx.setdefault(t.chrom, []).append(
                    (min(s for s, _ in t.exons), max(e for _, e in t.exons), t))
        best = None
        for s, e, t in self._host_idx.get(chrom, ()):
            if s <= start and end <= e:
                tpm = self.env.expr.gene(t.gene_id)
                if best is None or tpm > best[1]:
                    best = (t, tpm)
        if best is None:
            return {"host_gene": "", "host_gene_tumor_tpm": "", "host_gene_normal_tpm": "",
                    "nesting": "intergenic"}
        t, tpm = best
        # the host's NORMAL level, from the same pan-normal table the ERV tier is read from but keyed
        # on the gene's transcripts rather than on the ERV locus id -- a different measurement of a
        # different feature, which is the whole point of carrying it
        normal = sum(self.pan_normal.get(x.tid.split(".")[0], 0.0)
                     for x in self._tx_by_gene.get(t.gene_id, ()))
        return {"host_gene": t.gene_name, "host_gene_tumor_tpm": round(tpm, 3),
                "host_gene_normal_tpm": round(normal, 3),
                "nesting": "nested_in_protein_coding"}

    def _clone_fields(self, clone, chrom, pos):
        cm = self.env.clones
        hap = self.rng.choice(cm.retained_haplotypes(clone, chrom, pos) or [0])
        return {"clone": clone, "ccf": cm.ccf(clone), "haplotype": hap,
                "clonality_tier": cm.clonality_tier(clone, chrom, pos, hap)}

    # ------------------------------------------------------------------ CTAs
    def design_ctas(self, n, clones, log=print):
        names = load_gene_list(self.paths["cta_gene_list"])
        self.rng.shuffle(names)
        tiers = ["T0", "T1", "T10", "T100", "T1000"]
        made = 0
        for name in names:
            if made >= n:
                break
            t = self.by_name.get(name)
            if t is None or not t.cds:
                continue
            from .annotation import CodingModel
            cm = CodingModel(t, self.env.genome)
            if len(cm.protein) < 50 or "*" in cm.protein:
                continue
            target = tiers[made % len(tiers)]
            clone = "T" if made % 3 else self.rng.choice(clones)
            mid = len(cm.protein) // 2
            rank, allele, pep, tier, n_lt2 = self._score_window(cm.protein, mid, 1)
            ev = {
                "event_id": self.next_id("CTA"), "dataset": self.ds, "class": "cta",
                "subclass": "clone_restricted" if clone != "T" else "tumor_wide",
                "gene": name, "transcript": t.tid, "chrom": t.chrom, "start": t.start, "end": t.end,
                "target_expression_tier": target,
                "normal_tissue_tpm_p95": round(self.pan_normal.get(t.tid.split(".")[0], 0.0), 3),
                "baseline_tumor_tpm": round(self.env.expr.gene(t.gene_id), 3),
                "best_rank_el": rank, "best_allele": allele, "best_peptide": pep,
                "binding_tier": tier, "n_peptides_rank_lt2": n_lt2, **self._retained(),
                "chr1to6": t.chrom in CHR1TO6,
            }
            ev.update(self._clone_fields(clone, t.chrom, t.start))
            self.events.append(ev)
            made += 1
        log(f"  CTAs: {made}/{n}")
        return made

    # ------------------------------------------------------------------ ERVs
    def design_ervs(self, n, clones, log=print):
        loci = []
        with open(self.paths["erv_loci"]) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("chr") and row.get("start"):
                    loci.append(row)
        extra = self.paths.get("erv_all_loci")
        if extra and len(loci) < n * 4:
            with open(extra) as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    if row.get("chr") and row.get("start"):
                        loci.append(row)
        self.rng.shuffle(loci)
        n_spec = n // 3
        n_assoc = n // 3
        n_short = max(2, n // 10)          # the unquantifiable class: declared, capped, excludable
        n_spec_made = n_assoc_made = n_short_made = 0
        made = 0
        for row in loci:
            if made >= n:
                break
            chrom = row["chr"] if row["chr"].startswith("chr") else f"chr{row['chr']}"
            if chrom not in self.env.genome.lengths:
                continue
            start, end = int(row["start"]), int(row["end"])
            prot = row.get("protein") or ""
            # status follows the measured pan-normal level of this locus, not the loop index
            normal_tpm = self.pan_normal.get(row.get("ID", ""))
            if normal_tpm is None:
                continue                      # no measurement: cannot classify it honestly
            normal_tpm = round(normal_tpm, 3)
            met_aa = int(row["Met_AA_length"]) if (row.get("Met_AA_length") or "").isdigit() else None
            # A LOCUS SHORTER THAN A FRAGMENT CANNOT BE QUANTIFIED, so decide this BEFORE spending a
            # tier slot on it. All three ERV recall misses across both shipped datasets had gEVE ORF
            # intervals of 30, 99 and 105 bp, salmon effective lengths of 30.0, 24.6 and 36.7, and zero
            # reads at declared tumour TPMs of 90.7, 54.9 and 115.2: a 30 bp transcript cannot receive
            # a 2x100 bp fragment, so they were unscoreable by construction and spent three designed
            # loci per release on an impossible ask. 20.8% of gEVE's post-Met ORFs are under 200 bp.
            # They stay in the design -- a benchmark wants the unquantifiable case -- but as their own
            # subclass, which a recall denominator excludes, and not at the cost of a scoreable tier.
            orf_bp = (met_aa * 3) if met_aa else (end - start + 1)
            if orf_bp < 200:
                if n_short_made >= n_short:
                    continue
                status = "below_quantification_limit"
                n_short_made += 1
            elif normal_tpm <= 0.05:
                status = "tumor_specific" if n_spec_made < n_spec else "unexpressed_negative"
                if status == "tumor_specific":
                    n_spec_made += 1
            elif normal_tpm <= 5.0:
                if n_assoc_made >= n_assoc:
                    continue
                status = "tumor_associated"
                n_assoc_made += 1
            else:
                continue                      # too highly expressed in normals to serve any tier
            rank = allele = pep = None
            tier, n_lt2 = "na", 0
            orf_source = "annotated"
            if prot and met_aa and len(prot) != met_aa:
                prot = ""        # the stored protein is not the ORF gEVE declares; re-derive it
            if not prot or len(prot) < 9:
                seq = self.env.genome.seq(chrom, start - 1, end)
                if row.get("strand") == "-":
                    seq = revcomp(seq)
                prot, orf_source = self.geve_orf(seq, met_aa)
            if prot and len(prot) >= 9:
                rank, allele, pep, tier, n_lt2 = self._score_window(prot, len(prot) // 2, 1)
            clone = "T" if made % 4 else self.rng.choice(clones)
            ev = {
                "event_id": self.next_id("ERV"), "dataset": self.ds, "class": "erv",
                "subclass": status, "locus_id": row.get("ID", ""), "chrom": chrom,
                "start": start, "end": end, "strand": row.get("strand", "+"),
                "repeat_family": row.get("Repbase", ""),
                # LOCUS AND ORF ARE DIFFERENT INTERVALS AND NOW HAVE DIFFERENT NAMES. `locus_aa_length`
                # is gEVE's AA_length over the whole locus; `orf_aa_length` is Met_AA_length, the
                # post-Met ORF a consumer translating gEVE actually reads. They disagree on 98% of
                # loci. `orf_aa` is what this catalog derived, and it should equal `orf_aa_length`.
                "locus_aa_length": row.get("AA_length", ""),
                "orf_aa_length": row.get("Met_AA_length", ""),
                "orf_nt_length": orf_bp,
                "has_annotated_orf": orf_source == "annotated", "orf_source": orf_source,
                "orf_aa": len(prot) if prot else 0,
                "normal_panel_tpm": normal_tpm, "normal_panel_source": "pan_normal_95th_percentile",
                # THE TUMOUR-SPECIFICITY LABEL AND ITS SCREEN SHARE A SOURCE, so a locus the pan-normal
                # panel never measured reads as 0 on both sides and the agreement proves nothing. The
                # host gene is an INDEPENDENT measurement of the same question: an ERV nested inside a
                # gene transcribed in every normal tissue is expressed in normal tissue whatever the
                # panel says about the ERV's own identifier. One shipped locus is declared
                # tumor_specific with normal_panel_tpm 0.0 while sitting inside ADIPOR2 at 31.6 TPM.
                # Declaring the host makes that checkable instead of invisible, and makes
                # nested-in-housekeeping available as a designed negative.
                **self._erv_host(chrom, start, end),
                "target_tumor_tpm": (0.0 if status in ("unexpressed_negative",)
                                     else round(self.rng.uniform(5, 120), 2)),
                "best_rank_el": rank, "best_allele": allele, "best_peptide": pep,
                "binding_tier": tier, "n_peptides_rank_lt2": n_lt2, **self._retained(),
                "chr1to6": chrom in CHR1TO6,
            }
            ev.update(self._clone_fields(clone, chrom, start))
            self.events.append(ev)
            made += 1
        log(f"  ERVs: {made}/{n}")
        return made

    # ------------------------------------------------------------------ splice
    def _splice_peptides(self, t, exons):
        """Protein of a novel isoform and the residue where it first differs from the reference.

        The isoform is translated from its longest ORF, which is what a caller working from assembled
        RNA would see; the comparison point is the first residue that differs from the reference protein.
        """
        from .annotation import CodingModel
        from .transcriptome import exon_sequence
        stub = type(t)(tid=t.tid + ".iso", gene_id=t.gene_id, gene_name=t.gene_name, gene_type=t.gene_type,
                       chrom=t.chrom, strand=t.strand, start=min(s for s, _ in exons),
                       end=max(e for _, e in exons), exons=exons, cds=[], tags=[], level=t.level)
        iso = self.longest_orf(exon_sequence(self.env.genome, stub))
        if not iso:
            return None, None
        ref = CodingModel(t, self.env.genome).protein
        k = 0
        while k < min(len(iso), len(ref)) and iso[k] == ref[k]:
            k += 1
        if k >= len(iso):
            return iso, None
        return iso, k

    def design_splice(self, n, clones, snv_designer, log=print):
        """Half the events are caused by a designed somatic splice-site variant (tumour-specific);
        half are isoform switches with no genomic cause (tumour-associated)."""
        n_specific = n // 2
        made = 0
        genes = [t for t in self.env.rep.values() if len(t.cds) >= 4 and self.env.expr.gene(t.gene_id) > 5]
        self.rng.shuffle(genes)
        for t in genes:
            if made >= n:
                break
            specific = made < n_specific
            mech = SPLICE_MECHANISMS[made % len(SPLICE_MECHANISMS)]
            from .transcriptome import skip_exon, retain_intron, cryptic_site, novel_exon
            feasible = {"exon_skip": lambda i: skip_exon(t, i), "intron_retention": lambda i: retain_intron(t, i),
                        "cryptic_5p": lambda i: cryptic_site(t, i, "5p"), "cryptic_3p": lambda i: cryptic_site(t, i, "3p"),
                        "novel_exon": lambda i: novel_exon(t, i)}[mech]
            # index in EXON space, not CDS space: the two differ whenever a transcript has untranslated
            # exons, and modifying a non-coding exon leaves the protein unchanged
            exons = t.exons if t.strand == "+" else t.exons[::-1]
            cds_lo = min(a for a, _b in t.cds)
            cds_hi = max(b for _a, b in t.cds)
            cand = [j for j in range(2, len(exons))
                    if exons[j - 1][1] >= cds_lo and exons[j - 1][0] <= cds_hi and feasible(j)]
            if not cand:
                continue
            i = self.rng.choice(cand) - 1
            exon_s, exon_e = exons[i]
            clone = "T" if made % 3 else self.rng.choice(clones)
            causal = None
            if specific:
                # a somatic base change at the canonical donor or acceptor dinucleotide of this exon
                donor = t.strand == "+"
                site = (exon_e + 1) if donor else (exon_s - 2)
                ref = self.env.genome.seq(t.chrom, site - 1, site + 1)
                if len(ref) < 2 or self.env.germline.overlaps_variant(t.chrom, site, 2):
                    continue
                # pick a base that leaves a dinucleotide no spliceosome recognises. "A" at a GT donor
                # would give AT, which is the U12 donor, so the change would not unambiguously break
                # the site. Donors on a minus-strand gene read as their reverse complement here.
                recognised = {"GT", "GC", "AT", "AC", "AG", "CT"}
                alt = next((b for b in "CATG" if b != ref[0] and (b + ref[1]) not in recognised), None)
                if alt is None:
                    continue
                causal = {"chrom": t.chrom, "pos": site, "ref": ref[0], "alt": alt}
            # Drawn before the peptide scoring, so a candidate rejected there consumes the same draw
            # as one that survives and the stream does not depend on the scoring outcome.
            junction_fraction = self.rng.uniform(0.20, 0.70)
            gene_tpm = self.env.expr.gene(t.gene_id)
            iso_prot, first_diff = self._splice_peptides(t, feasible(i + 1) or [])
            if iso_prot is None or first_diff is None:
                continue          # the isoform does not change the protein: not a usable antigen source
            rank = allele = pep = None
            tier, n_lt2 = "na", 0
            if iso_prot and first_diff is not None:
                n_new = max(1, len(iso_prot) - first_diff)
                rank, allele, pep, tier, n_lt2 = self._score_window(iso_prot, first_diff, min(n_new, 25))
            ev = {
                "event_id": self.next_id("SPL"), "dataset": self.ds, "class": "splice",
                "subclass": "tumor_specific" if specific else "tumor_associated",
                "mechanism": mech, "gene": t.gene_name, "transcript": t.tid, "chrom": t.chrom,
                "exon_index": i + 1, "exon_start": exon_s, "exon_end": exon_e,
                "causal_variant": (f"{causal['chrom']}:{causal['pos']}{causal['ref']}>{causal['alt']}" if causal else ""),
                # A junction created by a somatic splice-site change cannot be present in normals. An
                # isoform switch is an existing minor isoform, so its normal level is a small share of the
                # gene's own normal expression rather than an invented number.
                "normal_panel_junction_tpm": 0.0 if specific else round(
                    0.08 * self.pan_normal.get(t.tid.split(".")[0], 0.0), 3),
                "normal_panel_source": "none_by_construction" if specific else "0.08x gene pan-normal TPM",
                # A SHARE OF THE GENE, not a free-standing number. This was `rng.uniform(5, 80)`,
                # drawn with no reference to the gene it belongs to, so it exceeded the gene's own
                # expression in 23 of 30 IGI-SYN-SEQ-01 events and 20 of 30 in -02 -- TSPYL2 at 8.91
                # TPM carried a junction target of 62.54, seven times the gene. The isoform is
                # reconciled as `redistribute`, which promises the gene's total is unchanged, so a
                # target above the budget drove the redistribution factor to zero: the wild-type
                # isoform vanished and the gene came out expressed entirely as its novel form, at a
                # level it never had. An isoform switch moves expression WITHIN a gene, so the truth
                # for it has to be stated that way.
                "target_tumor_junction_tpm": round(gene_tpm * junction_fraction, 3),
                "junction_fraction_of_gene": round(junction_fraction, 3),
                "gene_tpm": round(gene_tpm, 3),
                "expression_tier": Expression.tier(self.env.expr.gene(t.gene_id)),
                "isoform_orf_aa": len(iso_prot) if iso_prot else 0,
                "first_changed_aa": (first_diff + 1) if first_diff is not None else "",
                **self._splice_junction_fields(t, mech, feasible(i + 1) or [], exon_s, exon_e,
                                               causal, junction_fraction,
                                               self.env.clones.ccf(clone)),
                # Which columns on this row are design intent rather than anything measured in the
                # reads. `normal_panel_junction_tpm` is declared from a pan-normal table; there is no
                # normal RNA library in either dataset that could have measured it.
                "declared_not_measured": "normal_panel_junction_tpm",
                "best_rank_el": rank, "best_allele": allele, "best_peptide": pep,
                "binding_tier": tier, "n_peptides_rank_lt2": n_lt2, **self._retained(),
                "chr1to6": t.chrom in CHR1TO6,
            }
            ev.update(self._clone_fields(clone, t.chrom, exon_s))
            self.events.append(ev)
            made += 1
        log(f"  splice variants: {made}/{n} ({n_specific} tumour-specific)")
        return made
