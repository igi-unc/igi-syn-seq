"""Derived chromosome sequences for a clone and haplotype.

Junction contigs are enough for short reads, which only ever see one breakpoint at a time. A long read
crosses a whole rearrangement, so PacBio libraries need the derived sequence itself: a deletion actually
missing, a duplication actually repeated, an inversion actually reverse-complemented, and a translocation
actually continuing into its partner chromosome.

A derived chromosome is planned as an ordered list of reference segments with orientation, then realised
by fetching each segment with the clone's germline and somatic edits already applied. The plan doubles as
the coordinate map from derived position back to reference position, which is what lets the truth bundle
say where a simulated read really came from.
"""
from dataclasses import dataclass

from .mei import family_of


@dataclass
class Segment:
    """One piece of a derived chromosome, in reference coordinates."""
    chrom: str
    start: int          # 1-based inclusive
    end: int            # 1-based inclusive
    strand: str = "+"   # '-' means the piece is reverse complemented
    kind: str = "ref"   # ref, dup, inv, insert
    event: str = ""     # the designed event that produced it
    ins_len: int = 0    # realised length of an 'insert' piece, which has no reference span

    def length(self):
        # An insertion occupies NO reference span -- start == end marks where it lands -- so its derived
        # length has to be carried explicitly. Without this an insert measured 1 base while `realise`
        # appended the whole element, and every segment after it was mapped that much out of true.
        if self.kind == "insert":
            return max(0, self.ins_len)
        return max(0, self.end - self.start + 1)


def _usable(svs, chrom_len, margin=1000):
    """Designed SVs on one chromosome, sorted and stripped of overlaps.

    Two rearrangements whose spans overlap cannot both be laid out on one derived chromosome, so the
    later one is dropped rather than producing a sequence that silently contradicts the truth table.
    """
    rows = []
    for s in svs:
        try:
            start, end = int(s["start"]), int(s["end"])
        except (KeyError, TypeError, ValueError):
            continue
        if end < start:
            start, end = end, start
        if start < margin or end > chrom_len - margin:
            continue
        rows.append((start, end, s))
    rows.sort()
    kept, last_end = [], 0
    dropped = []
    for start, end, s in rows:
        if start <= last_end:
            dropped.append(s.get("event_id", ""))
            continue
        kept.append((start, end, s))
        last_end = end
    return kept, dropped


def plan_chromosome(chrom, chrom_len, svs):
    """Ordered segments composing the derived chromosome, plus the events applied and dropped.

    Intra-chromosomal events only. Translocations are handled by `plan_derivatives`, since they produce
    derivative chromosomes rather than modifying one in place.
    """
    kept, dropped = _usable([s for s in svs if s.get("svtype") in ("DEL", "DUP", "INV", "INS")], chrom_len)
    segs = []
    applied = []
    cursor = 1
    for start, end, s in kept:
        t = s["svtype"]
        if start > cursor:
            segs.append(Segment(chrom, cursor, start - 1))
        if t == "DEL":
            pass                                   # the span is simply absent
        elif t == "DUP":
            segs.append(Segment(chrom, start, end, "+", "ref", s.get("event_id", "")))
            segs.append(Segment(chrom, start, end, "+", "dup", s.get("event_id", "")))
        elif t == "INV":
            segs.append(Segment(chrom, start, end, "-", "inv", s.get("event_id", "")))
        elif t == "INS":
            # The realised length comes from the catalogued token, NOT from the sequence builder, so the
            # coordinate map and the derived sequence are sized by the same number and cannot disagree.
            _fam, ins_len = family_of(s.get("inserted_sequence", ""))
            segs.append(Segment(chrom, start, end, "+", "ref", s.get("event_id", "")))
            segs.append(Segment(chrom, start, start, "+", "insert", s.get("event_id", ""),
                                ins_len=ins_len))
        applied.append(s.get("event_id", ""))
        cursor = end + 1
    if cursor <= chrom_len:
        segs.append(Segment(chrom, cursor, chrom_len))
    return segs, applied, dropped


def slice_plan(segs, chrom, lo, hi):
    """The portion of a one-chromosome plan covering reference positions `lo`..`hi` inclusive.

    Returns (pieces, ok). `ok` is False when `lo` or `hi` falls strictly inside a segment that is not
    plain forward reference -- a duplicate, an inversion, an inserted element -- because cutting one of
    those would silently contradict the event that produced it. A chain of translocations needs that
    rule at BOTH ends of a middle piece, not just at one breakpoint.
    """
    out = []
    for s in segs:
        if s.chrom != chrom:
            return [], False          # a plan handed here describes one chromosome
        if s.end < lo or s.start > hi:
            continue
        if s.start >= lo and s.end <= hi:
            out.append(s)
            continue
        if s.kind != "ref" or s.strand != "+":
            return [], False
        out.append(Segment(s.chrom, max(s.start, lo), min(s.end, hi), s.strand, s.kind, s.event))
    return out, True


def plan_derivatives(plans, tras, lengths):
    """Every derivative chromosome produced by a set of translocations carried by ONE copy.

    `plan_with_translocation` can place a single translocation: it cuts one chromosome once and continues
    into one partner. A copy that carries several -- ds-02 has three meeting on chr17 hap0 of clone T --
    makes derivatives that are not that shape, and `placeable_tra` therefore refused to place any of
    them. Refusing was right while the planner could not represent a chain, but it also means the
    translocations that DO get placed are only the ones whose two chromosomes are otherwise untouched,
    so adding any new translocation to a copy silently un-places the ones it now collides with.

    This builds the whole set at once instead. Every breakpoint cuts its chromosome; the pieces are
    rejoined by the junctions; each maximal path through those junctions is one derivative. A chromosome
    with k cuts yields k+1 pieces, n involved chromosomes yield n derivatives, and every base of every
    involved chromosome appears in exactly one of them -- which is the invariant that lets each
    chromosome's own task emit the derivative beginning on it and no base be built twice or lost.

    `plans` maps chromosome -> that chromosome's intra-chromosomal plan from `plan_chromosome`; a
    chromosome absent from it contributes plain reference. Returns
    (derivatives, skipped), where `derivatives` maps the chromosome a derivative STARTS on to
    (segments, applied_event_ids).
    """
    cuts = {}
    keep, skipped = [], []
    # Deterministic order: the same copy must be planned identically by every chromosome's task, or two
    # tasks disagree about which derivative they own and bases are duplicated or dropped between them.
    for t in sorted(tras, key=lambda t: str(t.get("event_id", ""))):
        eid = t.get("event_id", "")
        try:
            a, pa = t["chrom"], int(t["start"])
            b, pb = t["end_chrom"], int(t["end"])
        except (KeyError, TypeError, ValueError):
            skipped.append(eid)
            continue
        if a == b or a not in lengths or b not in lengths:
            skipped.append(eid)
            continue
        if not (1 <= pa < lengths[a]) or not (1 <= pb < lengths[b]):
            skipped.append(eid)
            continue
        # Two junctions at one position would need the same base to be both the last of one piece and
        # the last of another; there is no derivative set that satisfies both.
        if pa in cuts.get(a, set()) or pb in cuts.get(b, set()):
            skipped.append(eid)
            continue
        cuts.setdefault(a, set()).add(pa)
        cuts.setdefault(b, set()).add(pb)
        keep.append((a, pa, b, pb, eid))

    if not keep:
        return {}, skipped

    # chromosome -> ordered pieces, as {start: end}
    pieces = {}
    for c, ps in cuts.items():
        prev = 1
        table = {}
        for p in sorted(ps):
            table[prev] = p
            prev = p + 1
        table[prev] = lengths[c]
        pieces[c] = table

    # the piece ending at a breakpoint continues into the partner's piece beyond its own breakpoint
    succ = {}
    for a, pa, b, pb, eid in keep:
        succ[(a, pa)] = (b, pb + 1, eid)
        succ[(b, pb)] = (a, pa + 1, eid)

    out = {}
    for c in sorted(pieces):
        path, events, seen = [], [], set()
        cur = (c, 1)
        while cur not in seen:
            seen.add(cur)
            end = pieces[cur[0]][cur[1]]
            path.append((cur[0], cur[1], end))
            nxt = succ.get((cur[0], end))
            if not nxt:
                break
            events.append(nxt[2])
            cur = (nxt[0], nxt[1])
        segs, ok = [], True
        for pc, lo, hi in path:
            plan = plans.get(pc)
            if plan is None:
                segs.append(Segment(pc, lo, hi, "+", "ref", ""))
                continue
            part, good = slice_plan(plan, pc, lo, hi)
            if not good:
                ok = False
                break
            segs.extend(part)
        if ok and segs:
            out[c] = (segs, events)
        else:
            # This derivative cannot be represented, so neither can its junctions; say so rather than
            # emitting a sequence that contradicts the truth table.
            skipped.extend(e for e in events if e not in skipped)
    return out, skipped


def coordinate_map(segs):
    """(derived_start, derived_end, chrom, ref_start, ref_end, strand, kind, event) per segment.

    Derived coordinates are 1-based inclusive and run over the concatenated sequence.
    """
    out = []
    pos = 1
    for s in segs:
        n = s.length()
        if n <= 0:
            continue
        out.append((pos, pos + n - 1, s.chrom, s.start, s.end, s.strand, s.kind, s.event))
        pos += n
    return out


def derived_length(segs):
    return sum(s.length() for s in segs)


def realise(genome, germline, events_by_chrom, clones, clone, hap, segs,
            mei_sequence=None, only_pre_cna=False, chunk=2_000_000):
    """Build the derived sequence for a plan, with germline and somatic edits applied.

    Segments are fetched in chunks so a whole chromosome never has to be held twice, and an inverted
    segment is reverse complemented after its edits are applied, not before, so edit coordinates stay in
    reference space throughout.
    """
    from .genome_build import haplotype_sequence
    from .genome import revcomp

    pieces = []
    for s in segs:
        if s.kind == "insert":
            pieces.append(mei_sequence(s.event) if mei_sequence else "")
            continue
        parts = []
        pos = s.start
        while pos <= s.end:
            hi = min(s.end, pos + chunk - 1)
            seq, _stats = haplotype_sequence(genome, germline, events_by_chrom.get(s.chrom, []),
                                             clones, s.chrom, hap, clone, pos, hi,
                                             strict=False, only_pre_cna=only_pre_cna)
            parts.append(seq)
            pos = hi + 1
        piece = "".join(parts)
        pieces.append(revcomp(piece) if s.strand == "-" else piece)
    return "".join(pieces)


def write_derived(path, name, sequence, line=60):
    with open(path, "w") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(sequence), line):
            fh.write(sequence[i:i + line] + "\n")
    return path


def write_coordinate_map(path, rows, header=True):
    with open(path, "w") as fh:
        if header:
            fh.write("derived_start\tderived_end\tchrom\tref_start\tref_end\tstrand\tkind\tevent\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    return path
