"""A catalog identity, so a truth table and a set of reads can be told apart or matched up.

The problem this exists for, stated plainly: the catalog regenerated on 2026-11-23 under the audit
fixes does NOT describe the reads delivered as release 20261102, because every designed event id
moved when the designer's RNG stream was consumed differently. Nothing in either artefact said so.
A truth table and a BAM look equally valid side by side, and scoring the wrong pair produces a
number rather than an error -- the worst possible failure for a benchmark, because it is silent and
it is plausible.

Two different identities are needed and they answer different questions.

`catalog_id` is a hash of the RECIPE: the design document, the baselines it names, the annotation,
and the designer's own source. Two runs with the same catalog_id are asking for the same catalog.
It can be computed before the catalog exists, which is what lets a read builder stamp it.

`catalog_digest` is a hash of the OUTPUT tables -- what `jobs/freeze_catalog.sh` already checksums,
reduced to one value. Two runs with the same catalog_id should produce the same catalog_digest; if
they do not, something outside the recipe changed, which is exactly the condition the freeze file
exists to catch.

A read set carries the catalog_id of the catalog it was built from. Scoring compares the two and
refuses rather than guesses.
"""
import hashlib
import os

# Bumped when the MEANING of a field changes in a way that makes an older catalog unscoreable against
# a newer scorer, not merely when the designer is edited -- the source hash already covers that.
SCHEMA_VERSION = 2

# The designer sources that decide what the catalog contains. A change to any of them can move every
# event id, which is the failure this module exists to make visible.
_SOURCE_FILES = (
    "annotation.py", "background.py", "binding.py", "clones.py", "context.py", "designer.py",
    "expressed_classes.py", "expression.py", "fusion_core.py", "fusions.py", "germline.py",
    "hla_loss.py", "indel_ladder.py", "mhcflurry_pred.py", "release_id.py", "snv_indel.py",
    "structural.py",
)


def _hash_file(h, path, max_bytes=None):
    """Fold a file's bytes into `h`; falls back to its size and mtime when it cannot be read."""
    try:
        with open(path, "rb") as fh:
            if max_bytes is None:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    h.update(chunk)
            else:
                h.update(fh.read(max_bytes))
        return True
    except OSError:
        try:
            st = os.stat(path)
            h.update(f"stat:{st.st_size}:{int(st.st_mtime)}".encode())
        except OSError:
            h.update(b"missing")
        return False


def _hash_reference(h, path):
    """Identify a large reference without reading hundreds of gigabytes.

    Size plus the first megabyte distinguishes every reference and germline VCF in practice, and a
    whole-file hash of a 3 GB FASTA on every designer start would cost more than it is worth. The
    index file, when there is one, is small and discriminating, so it is folded in whole.
    """
    try:
        h.update(f"size:{os.stat(path).st_size}".encode())
    except OSError:
        h.update(b"missing")
        return
    _hash_file(h, path, max_bytes=1 << 20)
    for suffix in (".fai", ".tbi", ".csi"):
        if os.path.exists(path + suffix):
            _hash_file(h, path + suffix)


def catalog_id(design_doc, paths, dataset=None, extra=None, length=12):
    """Short hex identifying the RECIPE a catalog is built from.

    `design_doc` is the parsed design.yaml. Including the whole document rather than one dataset's
    entry is deliberate: shared blocks -- counts, tiers, detection thresholds -- change what every
    dataset contains, and a per-dataset hash would call two incompatible catalogs the same.
    """
    import json

    h = hashlib.sha256()
    h.update(f"schema:{SCHEMA_VERSION}\n".encode())
    h.update(json.dumps(design_doc, sort_keys=True, default=str).encode())
    if dataset:
        h.update(f"dataset:{dataset}\n".encode())

    here = os.path.dirname(os.path.abspath(__file__))
    for name in _SOURCE_FILES:
        h.update(f"src:{name}\n".encode())
        p = os.path.join(here, name)
        if os.path.exists(p):
            _hash_file(h, p)
        else:
            # An optional module that is not present is part of the identity too: a catalog built
            # without the indel ladder is not the same catalog as one built with it.
            h.update(b"absent")

    # The data the design NAMES but does not contain. A different germline VCF is a different
    # catalog even when design.yaml is byte-identical.
    for key in ("reference_fasta", "gtf"):
        if paths.get(key):
            h.update(f"ref:{key}\n".encode())
            _hash_reference(h, paths[key])
    for base, vcf in sorted((paths.get("germline_vcf") or {}).items()):
        h.update(f"germline:{base}\n".encode())
        _hash_reference(h, vcf)
    for key in ("expression_tsv", "expression_tsv_normal"):
        if paths.get(key):
            h.update(f"expr:{key}\n".encode())
            _hash_file(h, paths[key])

    if extra:
        h.update(json.dumps(extra, sort_keys=True, default=str).encode())
    return h.hexdigest()[:length]


def catalog_digest(table_paths, length=12):
    """Short hex over the catalog's OUTPUT tables, in a fixed order."""
    h = hashlib.sha256()
    for p in sorted(table_paths):
        h.update(f"file:{os.path.basename(p)}\n".encode())
        _hash_file(h, p)
    return h.hexdigest()[:length]


def stamp(dataset, cid, digest=None):
    """The one-line identity a read builder writes and a scorer reads."""
    bits = [f"dataset={dataset}", f"catalog_id={cid}", f"schema={SCHEMA_VERSION}"]
    if digest:
        bits.append(f"catalog_digest={digest}")
    return " ".join(bits)
