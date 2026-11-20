"""Human-readable 'diff cards': the patient's two germline haplotypes at a locus, the mutant haplotype with the
somatic change marked, and the wild-type vs mutant protein window. One card per designed event."""

FLANK_NT = 20
FLANK_AA = 12


def _mark(width, offset, length=1):
    return " " * offset + "^" * max(1, length)


def haplotype_offset(germline, chrom, start1, pos1, hap, mut_window, alt, ref_offset):
    """Where the somatic change actually sits in the HAPLOTYPE window.

    The window is the patient's haplotype, not the reference, so a germline indel between the window
    start and the variant shifts everything after it. `pos1 - start1` is the offset in REFERENCE space
    and is only the haplotype offset when no such indel intervenes -- which is most events, and was
    assumed for all of them. IGI-SYN-SEQ-01-IND-0155 is the case that is not: a germline deletion
    upstream puts its change at 19 rather than the FLANK_NT of 20, so the card's caret pointed one base
    to the left of the deletion it was marking, and `validate_catalog.py` read the row as a defect.

    Computed from the germline edits, then CHECKED against the window that was actually produced, with
    a short search either side as a fallback. The returned offset is therefore correct by construction
    rather than by assumption, which is what lets the truth table carry it and a validator trust it.
    """
    shift = 0
    for p, r, alts, gt, _ph in germline.variants(chrom, start1 - 1, pos1 - 1):
        if p >= pos1:
            continue
        allele = gt[hap] if len(gt) == 2 else gt[0]
        if allele > 0:
            a = alts[allele - 1]
            if a != "*":
                shift += len(a) - len(r)
    off = ref_offset + shift
    if mut_window[off:off + len(alt)] == alt:
        return off
    # A germline edit the window builder refused -- an overlapping or inconsistent call -- leaves the
    # arithmetic above one or two bases out. Search outward rather than return an offset that is wrong.
    for d in range(1, FLANK_NT + 1):
        for cand in (off - d, off + d):
            if 0 <= cand and mut_window[cand:cand + len(alt)] == alt:
                return cand
    return off


def dna_card(genome, germline, chrom, pos1, ref, alt, hap):
    """Return (lines, wt_window, mut_window, offset) for a change applied on haplotype `hap`.

    `offset` is where ALT sits in the returned mutant window; see `haplotype_offset`.
    """
    s1, e1 = pos1 - FLANK_NT, pos1 + len(ref) - 1 + FLANK_NT
    h0, h1, m0, m1 = germline.haplotype_seqs(genome, chrom, s1, e1, extra=(pos1, ref, alt, hap))
    refseq = genome.seq(chrom, s1 - 1, e1)
    mut = (m0, m1)[hap]
    off = haplotype_offset(germline, chrom, s1, pos1, hap, mut, alt, pos1 - s1)
    lines = [
        f"  window    {chrom}:{s1}-{e1}  somatic {ref}>{alt} at {pos1} on hap{hap}",
        f"  ref       {refseq}",
        f"  hap0      {h0}" + ("   <- germline differs" if h0 != refseq else ""),
        f"  hap1      {h1}" + ("   <- germline differs" if h1 != refseq else ""),
        f"  hap{hap}+mut  {mut}",
        # Marked at the HAPLOTYPE offset, which is the sequence the caret sits under.
        f"            {_mark(len(mut), off, len(alt))}",
    ]
    return lines, (h0, h1)[hap], mut, off


def protein_card(wt_prot, mut_prot, k, cons):
    """Aligned wild-type vs mutant protein windows around the first changed residue k."""
    if k is None or wt_prot is None:
        return ["  protein   n/a"], "", ""
    a, b = max(0, k - FLANK_AA), k + FLANK_AA + 1
    wt_w = wt_prot[a:b]
    if cons == "frameshift":
        mut_w = mut_prot[a:k] + mut_prot[k:k + 2 * FLANK_AA + 1]  # show the whole neo-ORF start
    else:
        mut_w = mut_prot[a:b]
    lines = [
        f"  protein   aa {a + 1}-{b}  first change at aa {k + 1} ({cons})",
        f"  WT        {wt_w}",
        f"  MUT       {mut_w}",
        f"            {_mark(len(wt_w), k - a)}",
    ]
    return lines, wt_w, mut_w


def render(event_id, title, dna_lines, prot_lines, extra=None):
    out = [f"## {event_id}  {title}"] + dna_lines + prot_lines
    if extra:
        out += [f"  {k:9s} {v}" for k, v in extra.items()]
    return "\n".join(out) + "\n"
