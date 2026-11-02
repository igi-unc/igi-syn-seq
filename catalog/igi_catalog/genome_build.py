"""Stage 2: build per-clone, per-haplotype genome sequences.

A clone's genome is the reference with, in order:
  1. the individual's phased germline variants for that haplotype,
  2. the designed somatic small variants assigned to that haplotype and to a clone in this lineage,
  3. copy-number state, expressed as how many times each haplotype's sequence is emitted per region.

Edits are applied in one left-to-right pass over reference coordinates, and every applied edit is
checked against the sequence it replaces, so a silent mismatch cannot pass.
"""
import csv
from collections import defaultdict


class EditSet:
    """Reference-coordinate substitutions for one chromosome."""

    # Sequence alleles only. A VCF ALT column is not restricted to sequence -- it also carries symbolic
    # alleles (`*`, `<DEL>`, `<NON_REF>`, breakend notation) -- and appending one of those to the
    # sequence writes a character that is not a base. That is exactly what happened: 2.65 % of the HG002
    # Q100 records carry a spanning-deletion `*` ALT, the genotype selects it on one haplotype, and
    # literal `*` characters reached the delivered ds-01 reads of every arm built from the genome. The
    # aligners tolerated them and Cell Ranger did not, which is how it surfaced rather than by any check
    # of ours. This guard is at the chokepoint every edit passes through, so no source can do it again.
    ALLOWED = set("ACGTNacgtn")

    def __init__(self, chrom):
        self.chrom = chrom
        self.edits = []          # (pos1, ref, alt, label)
        self.spanning_deletion_alleles = 0

    def extend(self, other):
        """Take another set's edits, re-validating them. Splicing `.edits` in directly would walk past
        the allele check in `add`, which is the only thing standing between a symbolic VCF allele and the
        delivered sequence."""
        for pos1, ref, alt, label in other.edits:
            self.add(pos1, ref, alt, label)
        self.spanning_deletion_alleles += other.spanning_deletion_alleles
        return self

    def add(self, pos1, ref, alt, label):
        for which, allele in (("ref", ref), ("alt", alt)):
            bad = set(allele) - self.ALLOWED
            if bad or not allele:
                raise ValueError(
                    f"{self.chrom}:{pos1} {label}: {which} allele {allele!r} is not a sequence "
                    f"({''.join(sorted(bad)) or 'empty'}). Symbolic VCF alleles must be resolved by the "
                    f"caller, not appended to the sequence.")
        self.edits.append((int(pos1), ref, alt, label))

    def apply(self, seq, offset1=1, strict=True):
        """Apply to `seq`, whose first base is reference position `offset1`.

        Single left-to-right pass: reference stretches and alternate alleles are appended to a list and
        joined once, so cost is linear in sequence length rather than quadratic in the number of edits.
        Returns (sequence, n_applied, [rejected labels]).
        """
        pieces = []
        cursor = 0
        applied = 0
        rejected = []
        last_end = -1
        for pos1, ref, alt, label in sorted(self.edits, key=lambda e: (e[0], len(e[1]))):
            off = pos1 - offset1
            if off < 0 or off + len(ref) > len(seq):
                rejected.append(f"{label}:out_of_range")
                continue
            if off < last_end:
                rejected.append(f"{label}:overlapping_edit")
                continue
            if seq[off:off + len(ref)].upper() != ref.upper():
                rejected.append(f"{label}:ref_mismatch")
                if strict:
                    raise ValueError(
                        f"{self.chrom}:{pos1} {label}: expected {ref!r}, found "
                        f"{seq[off:off + len(ref)].upper()!r}")
                continue
            pieces.append(seq[cursor:off])
            pieces.append(alt)
            cursor = off + len(ref)
            last_end = cursor
            applied += 1
        pieces.append(seq[cursor:])
        return "".join(pieces), applied, rejected


def germline_edits(germline, chrom, hap, start1, end1):
    """Phased germline edits for one haplotype over a region.

    `*` ALT alleles are a NO-OP, not an edit. In VCF, `*` means this allele is deleted by a spanning
    deletion recorded at another position, so the bases are removed by that deletion's own edit and
    there is nothing to apply here; the record exists only so the site is representable. 2.65 % of the
    HG002 Q100 germline records carry one (157,310 of 5,945,526), always as the second ALT of a
    multiallelic site with the genotype selecting it on one haplotype -- so keeping multiallelic records,
    which was right and is what put 178,123 HG002 genotypes back into the sequence, is also what let
    these through. IPISRC044 has none; its VCF went through SHAPEIT5 normalisation.
    """
    es = EditSet(chrom)
    es.spanning_deletion_alleles = 0
    for pos, ref, alts, gt, _phased in germline.variants(chrom, start1 - 1, end1):
        allele = gt[hap] if len(gt) == 2 else gt[0]
        # the genotype indexes into the record's ALT tuple: at a multiallelic site the two haplotypes
        # carry different non-reference alleles, and testing `allele == 1` applied neither
        if allele > 0:
            alt = alts[allele - 1]
            if alt == "*":
                es.spanning_deletion_alleles += 1
                continue
            es.add(pos, ref, alt, "germline")
    return es


def somatic_edits(events, clones, chrom, hap, clone, start1=None, end1=None, only_pre_cna=False):
    """Designed somatic small-variant edits visible in `clone` on haplotype `hap`.

    An event is present in a clone when that clone is a descendant of the clone the event arose in.
    """
    es = EditSet(chrom)
    for e in events:
        if e["chrom"] != chrom or int(e["haplotype"]) != hap:
            continue
        if not clones.is_descendant(clone, e["clone"]):
            continue
        if start1 is not None and (e["pos"] < start1 or e["pos"] + len(e["ref"]) - 1 > end1):
            continue          # outside the region being built, not a failure
        if only_pre_cna and e.get("timing") != "pre_cna":
            continue          # this copy predates the event, so it does not carry it
        es.add(e["pos"], e["ref"], e["alt"], e["event_id"])
    return es


def read_events(*tsvs):
    """Designed and background SNV/indel events from one or more catalog tables, keyed by chromosome.

    Several tables are accepted so the passenger background can be kept in its own file while still
    reaching the sequence: the builder needs every somatic small variant, whatever table it came from.
    """
    by_chrom = defaultdict(list)
    rows = []
    for tsv in tsvs:
        with open(tsv) as fh:
            rows.extend((r, tsv) for r in csv.DictReader(fh, delimiter="\t"))
    seen = set()
    for row, tsv in rows:
        if row.get("class") not in ("snv", "indel"):
            continue
        key = (row["chrom"], int(row["pos"]), row["ref"], row["alt"], int(row["haplotype"]))
        if key in seen:
            raise ValueError(f"duplicate somatic edit across tables: {key} ({row['event_id']})")
        seen.add(key)
        # `timing` is NOT defaulted. It used to fall back to "pre_cna", and that default is the one
        # value that silently changes the data: `somatic_edits(only_pre_cna=True)` keeps every
        # pre_cna event, so a table missing or blanking the column would place every SUBCLONAL
        # variant on the pre-CNA copies as well -- multiplicity 2 instead of 1 wherever the
        # haplotype has more than one copy, while `clones.vaf` independently gives it 1. The reads
        # and the truth table would then disagree about the same site with nothing raising. Both
        # current tables carry the column, so this costs nothing today and refuses the one future
        # table that would not.
        timing = (row.get("timing") or "").strip()
        if timing not in ("pre_cna", "post_cna"):
            raise ValueError(
                f"{row.get('event_id', '?')} in {tsv}: timing is {row.get('timing')!r}, expected "
                f"'pre_cna' or 'post_cna'. It decides which copies carry the variant and must not "
                f"be guessed.")
        by_chrom[row["chrom"]].append({
            "event_id": row["event_id"], "chrom": row["chrom"], "pos": int(row["pos"]),
            "ref": row["ref"], "alt": row["alt"], "haplotype": int(row["haplotype"]),
            "clone": row["clone"], "timing": timing,
        })
    return by_chrom


def haplotype_sequence(genome, germline, events, clones, chrom, hap, clone, start1=1, end1=None, strict=True,
                       only_pre_cna=False):
    """Reference sequence for one chromosome region with germline and somatic edits applied.

    Returns (sequence, stats dict).
    """
    end1 = end1 or genome.lengths[chrom]
    seq = genome.seq(chrom, start1 - 1, end1)
    g = germline_edits(germline, chrom, hap, start1, end1)
    s = somatic_edits(events, clones, chrom, hap, clone, start1, end1, only_pre_cna)
    # germline and somatic edits are both in reference coordinates, so they must be applied in a single
    # pass; applying one set first would shift the coordinates the other set refers to
    merged = EditSet(chrom)
    merged.edits = s.edits + g.edits
    somatic_ids = {e[3] for e in s.edits}
    seq, n_applied, rejected = merged.apply(seq, start1, strict=False)
    rej_som = [r for r in rejected if r.split(":")[0] in somatic_ids]
    if rej_som and strict:
        raise ValueError(f"{chrom}: designed somatic edits could not be applied: {rej_som[:5]}")
    n_som = len(somatic_ids) - len(rej_som)
    return seq, {
        "chrom": chrom, "hap": hap, "clone": clone, "length": len(seq),
        "somatic_applied": n_som, "somatic_rejected": rej_som,
        "germline_applied": n_applied - n_som,
        "germline_rejected": len(rejected) - len(rej_som),
        "reject_reasons": _reasons(rejected),
    }


def _reasons(rejected):
    out = {}
    for r in rejected:
        out[r.rsplit(":", 1)[-1]] = out.get(r.rsplit(":", 1)[-1], 0) + 1
    return out
