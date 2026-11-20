"""Per-cell molecule sampling, shared by every single-cell assay.

The four single-cell libraries -- 10x 5' gene expression, 10x TCR, Kinnex single cell and ONT single cell
-- are different reads of the same suspension. They must agree cell by cell, and they must agree about
which *molecules* each cell contained: a UMI seen in gene expression for a given barcode and gene should
be the same molecule Kinnex sees, not an independently invented one. That only holds if the molecule pool
is drawn once and each assay samples from it, which is what this module provides.

A molecule is a (cell, transcript, UMI) triple. Expression per cell comes from the cell's type and, for a
tumour cell, its clone: a clone's copy number at a locus scales the transcript's abundance, so per-cell
genotypes and dosage reproduce the CCFs the clone model declares. Which allele a molecule came from is
recorded, because allele-specific expression is observable in long reads and is part of the truth.
"""
import bisect
import csv
import gzip
import json
import os
import random

UMI_LEN = 10
DEFAULT_PROFILES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                "resources", "cell_type_profiles.json")


class CellTypeProfiles:
    """Per-cell-type expression multipliers over the bulk tumour baseline.

    WHY THIS EXISTS. Every single-cell assay drew molecules from ONE abundance table -- the bulk tumour
    profile -- scaled only by the cell's clone copy number and its UMI yield. So every truth cell type
    had the same expression profile: measured on the delivered 10x GEX, CD8 T cells carried EPCAM at 4.5
    and KRT8 at 5.8 per 10k UMI, the same as a tumour cell, with CD3E at 0.2. SingleR gave all eleven
    types the same Epithelial/Tissue_stem/Fibroblast mix, and the only thing separating tumour from
    normal was copy number. Design section 9 claimed immune and stromal profiles that did not exist.

    WHAT THIS IS, AND IS NOT. Curated marker panels, not a profile fitted from a measured single-cell
    reference. Section 9 named the IPISRC044 UCSF SCG1 data as the source; that data is on disk only as
    raw FASTQ, deriving per-type profiles from it would mean a Cell Ranger and clustering run that is
    not in this repository, and the result would be one patient's TME expression, which the release
    model (owner decision D9) cannot redistribute and a stranger could not reproduce. A committed panel
    is reproducible by anyone who clones the repo, which is the bar this project is held to. It buys
    marker-level separation and cell-type annotation; it does not claim to reproduce the covariance
    structure of a real TME, and section 9 says so.

    The baseline is a bulk TUMOUR profile, so a non-epithelial type must SUPPRESS the epithelial program
    rather than merely not raise it, and the tumour type must suppress the infiltrate the bulk carries.
    """

    def __init__(self, path=None, required_types=()):
        self.path = path or DEFAULT_PROFILES
        with open(self.path) as fh:
            doc = json.load(fh)
        programs = doc.get("programs") or {}
        self.version = doc.get("version")
        self.folds = {}          # cell_type -> {gene or gene-prefix*: fold}
        self._memo = {}          # (cell_type, gene) -> fold, so a prefix is matched once per gene
        for ct, spec in (doc.get("cell_types") or {}).items():
            folds = {}
            # `down` is applied after `up`, so a type that raises a program and lowers one of its genes
            # ends on the lower value; that is the only order in which a per-gene exception can work.
            for section in ("up", "down"):
                for key, fold in (spec.get(section) or {}).items():
                    if key.startswith("@"):
                        name = key[1:]
                        if name not in programs:
                            raise ValueError(f"{self.path}: {ct}.{section} references unknown "
                                             f"program {name!r}")
                        for g in programs[name]:
                            folds[g] = float(fold)
                    else:
                        folds[key] = float(fold)
            self.folds[ct] = folds
        missing = sorted(set(required_types) - set(self.folds))
        if missing:
            # A roster type with no profile would silently fall back to the bulk tumour baseline, which
            # is exactly the defect this class exists to remove, and it would do it for one cell type
            # rather than all of them -- harder to notice, not easier.
            raise ValueError(f"{self.path}: no expression profile for cell type(s) {missing}; "
                             f"every type in the roster must have one")

    def fold(self, cell_type, gene):
        """The multiplier for one gene in one cell type; 1.0 when the panel says nothing about it.

        A key ending in `*` matches by PREFIX, which is how the immunoglobulin and T-cell-receptor
        families are addressed: `IGKV*` is 40-odd genes and `IGHV*` over a hundred, and a panel that
        had to name each one would be unmaintainable and would still miss whichever the annotation
        adds next. Prefixes are resolved once per gene and cached -- this is called once per transcript
        per cell type, about 13 million times for a full record set, so a scan per call would cost more
        than the whole molecule draw.
        """
        key = (cell_type, gene)
        hit = self._memo.get(key)
        if hit is None:
            table = self.folds.get(cell_type, {})
            hit = table.get(gene)
            if hit is None:
                # longest prefix wins, so `IGHG*` can override a broader `IGH*`
                best = ""
                for k, v in table.items():
                    if k.endswith("*") and gene.startswith(k[:-1]) and len(k) > len(best):
                        best, hit = k, v
            if hit is None:
                hit = 1.0
            self._memo[key] = hit
        return hit

    def summary(self):
        return {"path": self.path, "version": self.version,
                "cell_types": sorted(self.folds),
                "genes_per_type": {k: len(v) for k, v in sorted(self.folds.items())}}
# 10x 5' v2: the cell barcode and UMI sit on read 1 with the TSO; cDNA is on read 2.
R1_STRUCTURE = "16bp barcode + 10bp UMI + TSO"


def umi(rng):
    return "".join(rng.choice("ACGT") for _ in range(UMI_LEN))


class MoleculePool:
    """Molecules per cell, drawn once so every single-cell assay samples the same pool."""

    def __init__(self, roster, transcripts, clones, seed, mean_molecules=8000, dispersion=0.35,
                 profiles=None):
        """`transcripts` is [(id, gene, length, abundance, chrom, pos, hap, designed_clone, source)].

        `source` -- element 8 -- is the clone the RECORD was built for, "NORMAL" included, and it is
        what makes a cell sample its own genome. Element 7 marks a DESIGNED-class record and is empty
        for every reference transcript, so without element 8 a cell had no way to tell one clone's
        reference transcripts from another's and drew from all of them at once.

        `mean_molecules` is molecules captured per cell, not transcripts present: 10x captures a small
        and variable fraction, so the count is drawn per cell around the mean with the given dispersion
        and scaled by the cell type's yield.
        """
        # kept for anything that needs pool-wide randomness; per-cell draws use their own stream
        self.rng = random.Random(f"{seed}:molecules")
        self.seed = seed
        self.roster = roster
        self.clones = clones
        self.mean_molecules = mean_molecules
        self.dispersion = dispersion
        # one sampling table per cell type is wrong: a tumour cell's abundances depend on its clone's copy
        # number, so the table is built per clone and shared by cells of that clone
        # Refuse a tuple that cannot name its clone. Without element 8 every record would score zero
        # for every cell, `tot` would be zero and `draw` would return no molecules at all -- an empty
        # library from a run that reported success, which is the failure shape this repository keeps
        # paying for. Better to stop at construction and say which caller is stale.
        bad = next((t for t in transcripts if len(t) < 9), None)
        if bad is not None:
            raise ValueError(
                f"transcript tuples must carry the record's clone as element 8; got {len(bad)} "
                f"elements for {bad[0]!r}. The caller predates per-clone molecule sampling.")
        self.tx = transcripts
        # One profile object shared by every assay, so a barcode's cell type means the same expression
        # in 10x GEX, Kinnex single cell and ONT single cell. `required_types` makes a roster type with
        # no profile a startup error rather than a silent fallback to the bulk baseline.
        self.profiles = profiles if profiles is not None else CellTypeProfiles(
            required_types={c["cell_type"] for c in roster.cells})
        print(f"  [cell types] expression profiles v{self.profiles.version} for "
              f"{len(self.profiles.folds)} cell type(s) from "
              f"{os.path.basename(self.profiles.path)}", flush=True)
        self._tables = {}

    def _table(self, key, scale_fn):
        """Cumulative abundance table for one cell class, built once and reused."""
        if key not in self._tables:
            w, cum, tot = [], [], 0.0
            for t in self.tx:
                a = max(0.0, scale_fn(t))
                tot += a
                cum.append(tot)
            self._tables[key] = (cum, tot)
        return self._tables[key]

    def _scale_for(self, cell):
        """Per-record weight for one cell: its OWN clone's records, times the cell type's profile.

        A CELL SAMPLES ONE GENOME. The builder emits a separate record set per clone -- each carrying
        that clone's germline and somatic edits in its sequence, and that clone's copy number in its
        abundance -- and this used to select across all of them at once, because the only clone marker
        in the tuple (element 7) is set for DESIGNED-class records and empty for every reference
        transcript. Measured on the delivered 20261102 bulk manifest, the reference records carry
        clone shares NORMAL 0.309 / T 0.242 / A 0.194 / B 0.173 / A1 0.083, so 69 % of the molecules a
        NORMAL cell drew came from tumour-clone records and carried somatic variants, and a clone-B
        cell drew clone A's sequences. Per-cell CLONE FRACTIONS were right throughout -- they come
        from copy-number dosage, which is why this was invisible -- but per-cell variant content was
        not what the truth table says.

        The copy-number scaling that used to be applied here is GONE, and that is the second half of
        the same defect: the record's abundance is `base_tpm * cn[hap]/sum(base_at) * w`, so the
        dosage is already in it, and multiplying again squared it. On IGI-SYN-SEQ-02's MYC amplicon
        the hap1 record already carries 4.5x and was being multiplied by a further 9x. `w` is constant
        within one clone's record set and cancels in the per-cell normalisation, which is what lets
        the abundance be used as it stands.
        """
        ct, clone = cell["cell_type"], cell["clone"]
        fold = self.profiles.fold
        want = clone if ct == "tumor" else "NORMAL"

        def f(t):
            # Element 8 is guaranteed present: the constructor refuses a tuple without it.
            if t[8] != want:
                return 0.0
            return t[3] * fold(ct, t[1])
        return f

    def draw(self, cell):
        """Molecules for one cell: [(transcript_index, umi)]. A pure function of the cell.

        The randomness is seeded from the barcode, not taken from one pool-wide stream, because the whole
        point of this module is that four assays sample the SAME molecules. With a shared stream the result
        depended on how many cells had been drawn before, so gene expression and Kinnex asking for the same
        cell got different molecules and a barcode-UMI pair meant two different things -- the opposite of
        what the module exists to provide. Drawing the same cell twice from one pool did not even agree with
        itself.

        Keyed on the barcode rather than on an index so that a run which builds a subset of cells, or builds
        them in another order, still gets each cell's own molecules.
        """
        rng = random.Random(f"{self.seed}:mol:{cell['barcode']}")
        n = max(50, int(rng.gauss(self.mean_molecules * cell["umi_scale"],
                                  self.mean_molecules * cell["umi_scale"] * self.dispersion)))
        # Keyed by cell TYPE as well as clone: each type now has its own abundance table, where every
        # non-tumour type used to share one.
        key = (cell["cell_type"], cell["clone"])
        cum, tot = self._table(key, self._scale_for(cell))
        if tot <= 0:
            return []
        out = []
        for _ in range(n):
            i = bisect.bisect_left(cum, rng.random() * tot)
            if i < len(self.tx):
                out.append((i, umi(rng)))
        return out

    def write(self, path, cells=None, limit_per_cell=None):
        """The molecule truth table: which cell held which transcript under which UMI.

        This is what makes a single-cell truth set checkable. Without it a caller's barcode-UMI-gene
        matrix cannot be compared against anything, only inspected.
        """
        cells = cells if cells is not None else self.roster.cells
        n = 0
        with gzip.open(path, "wt") as fh:
            fh.write("barcode\tcell_type\tclone\ttranscript\tgene\tumi\thaplotype\n")
            for c in cells:
                mols = self.draw(c)
                if limit_per_cell:
                    mols = mols[:limit_per_cell]
                for i, u in mols:
                    t = self.tx[i]
                    fh.write(f"{c['barcode']}\t{c['cell_type']}\t{c['clone']}\t{t[0]}\t{t[1]}\t{u}\t{t[6]}\n")
                    n += 1
        return n
