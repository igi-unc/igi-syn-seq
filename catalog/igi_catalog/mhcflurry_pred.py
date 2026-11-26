"""MHCflurry as a second opinion on the designed epitopes, cached like netMHCpan.

The catalog's binding tiers are netMHCpan's. That is a choice, not a fact about the peptides, and a
pipeline running a different predictor is scored against truth its own predictor never agreed with.
Recording the second call per event turns that from something a user discovers into something the
dataset declares: `predictor_concordance` says whether the two agree on the 500 nM binder boundary,
and `counts.predictor_discordant` guarantees a population where they do not.

Affinity, not %rank, is what is compared: netMHCpan runs with -BA here, so both predictors emit an
affinity in nM for the same (peptide, allele) pair and the comparison is like for like.

The predictor runs in its own container, named by `mhcflurry_cmd` in paths.yaml, because its model
bundle and TensorFlow stack have nothing to do with the designer's environment. When that key is
absent the designer runs exactly as before and every field here stays empty -- the second opinion is
additive, and a site without the container still builds the catalog.
"""
import csv
import hashlib
import json
import os
import subprocess

# The boundary both predictors are asked about. 500 nM is the conventional class I binder cut-off and
# the one a disagreement is worth declaring across; it is overridable in design.yaml.
DEFAULT_BINDER_NM = 500.0


class MhcFlurry:
    """Per-(peptide, allele) affinity in nM, with an on-disk cache keyed the same way netMHCpan's is."""

    def __init__(self, cmd_template, models_dir, workdir, cache_path=None, script=None):
        self.cmd = cmd_template
        self.models = models_dir
        self.workdir = workdir
        os.makedirs(workdir, exist_ok=True)
        self.cache_path = cache_path
        self.script = script or os.path.join(
            os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "mhcflurry_predict.py")
        self.cache = {}
        if cache_path and os.path.exists(cache_path):
            try:
                with open(cache_path) as fh:
                    self.cache = json.load(fh)
            except (ValueError, OSError):
                self.cache = {}
        self._dirty = False

    @staticmethod
    def _key(allele, peptide):
        return f"{allele}|{peptide}"

    def predict(self, pairs):
        """Score (peptide, allele) pairs. Returns {(peptide, allele): affinity_nM}.

        A pair the predictor declines to score -- an allele outside its supported set, a peptide
        length it was not trained on -- is cached as None so it is not resubmitted on every run, and
        is simply absent from the returned mapping.
        """
        pairs = sorted({(p, a) for p, a in pairs if p and a})
        todo = [(p, a) for p, a in pairs if self._key(a, p) not in self.cache]
        if todo:
            self._run(todo)
            self._dirty = True
            self.flush()
        out = {}
        for p, a in pairs:
            v = self.cache.get(self._key(a, p))
            if v is not None:
                out[(p, a)] = float(v)
        return out

    def _run(self, pairs):
        tag = hashlib.md5("".join(f"{p}{a}" for p, a in pairs).encode()).hexdigest()[:16]
        infile = os.path.join(self.workdir, f"mf_in_{tag}.tsv")
        outfile = os.path.join(self.workdir, f"mf_out_{tag}.tsv")
        with open(infile, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            for p, a in pairs:
                w.writerow([p, a])
        cmd = self.cmd.format(script=self.script, models=self.models, infile=infile, outfile=outfile)
        try:
            subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True)
            got = {}
            if os.path.exists(outfile):
                with open(outfile) as fh:
                    for row in csv.reader(fh, delimiter="\t"):
                        if len(row) >= 3:
                            try:
                                got[(row[0], row[1])] = float(row[2])
                            except ValueError:
                                continue
            for p, a in pairs:
                # None for anything the predictor did not return, so it is not resubmitted every run
                self.cache[self._key(a, p)] = got.get((p, a))
        except subprocess.CalledProcessError as exc:
            raise RuntimeError(
                f"mhcflurry failed on {len(pairs)} pair(s): {(exc.stderr or '')[-400:]}") from exc
        finally:
            for f in (infile, outfile):
                if os.path.exists(f):
                    os.remove(f)

    def flush(self):
        if self.cache_path and self._dirty:
            tmp = self.cache_path + ".tmp"
            with open(tmp, "w") as fh:
                json.dump(self.cache, fh)
            os.replace(tmp, self.cache_path)
            self._dirty = False


def concordance(netmhcpan_nM, mhcflurry_nM, binder_nM=DEFAULT_BINDER_NM):
    """How the two predictors compare on the binder boundary for one (peptide, allele) pair.

      agree_binder / agree_nonbinder     both on the same side of `binder_nM`
      netmhcpan_only / mhcflurry_only    one calls it a binder and the other does not
      unscored                           one of them has no affinity for this pair
    """
    if netmhcpan_nM is None or mhcflurry_nM is None:
        return "unscored"
    n, m = float(netmhcpan_nM) < binder_nM, float(mhcflurry_nM) < binder_nM
    if n and m:
        return "agree_binder"
    if not n and not m:
        return "agree_nonbinder"
    return "netmhcpan_only" if n else "mhcflurry_only"
