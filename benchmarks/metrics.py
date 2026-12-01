"""Benchmark-only metrics.

The accuracy primitives (SP, TC, per-column correctness, AUC) are in
``craic.evaluate`` and re-exported here; what remains in this module is the part
only the benchmark needs:

* Masking gain against a random-mask null and rule-based controls.
* Tree error: Robinson-Foulds distance between the NJ tree of an alignment and a
  reference topology.
* The masking-method comparison (CRAIC's scores vs trimAl / Gblocks / gap).
* Calibration of the match probability against a known alignment.
"""

from __future__ import annotations

from typing import Dict, List, Optional

import numpy as np

# The accuracy primitives live in the installed package, not here, so that the
# GUI's truth mode, the command line and this harness all score an alignment the
# same way. Re-exported for the benchmark scripts that import them from here.
from craic.evaluate import (  # noqa: F401
    _columns, _midranks, _pairs, auc, col_correct_fraction, sp_score, tc_score,
)


# --------------------------------------------------------------------------- #
# Reliability vs truth
# --------------------------------------------------------------------------- #

def spearman(a: np.ndarray, b: np.ndarray) -> float:
    ra, rb = np.argsort(np.argsort(a)), np.argsort(np.argsort(b))
    return float(np.corrcoef(ra, rb)[0, 1])


def masking_gain(
    rel: np.ndarray,
    correct_frac: np.ndarray,
    threshold: float = 0.5,
    controls: Optional[Dict[str, np.ndarray]] = None,
    n_null: int = 200,
    seed: int = 0,
) -> dict:
    """Does masking on ``rel`` raise mean column accuracy *more than chance*?

    The naive comparison — mean accuracy over all columns versus over the
    retained ones — is not a result. Any score correlated with column difficulty
    raises retained accuracy simply by removing hard columns, so
    ``acc_retained > acc_all`` holds for column gap fraction, for column entropy,
    and indeed for any score with a trace of signal. Reporting it as evidence
    that reliability masking works is circular.

    So the retained accuracy is compared against two controls, each removing
    *exactly the same number of columns*:

    * ``acc_retained_random`` — the mean over ``n_null`` random masks. This is
      the floor: what removing that many arbitrary columns buys.
    * ``acc_retained_<name>`` for each score in ``controls`` — e.g. gap fraction.
      This is the bar that matters: a model-based reliability score has to beat
      the trivial rule-based ones, not just beat nothing.

    ``z`` places the observed retained accuracy on the random-mask null
    distribution. It is the number to report.
    """
    rel = np.asarray(rel, dtype=float)
    correct_frac = np.asarray(correct_frac, dtype=float)
    ok = ~np.isnan(rel) & ~np.isnan(correct_frac)
    rel_o, frac_o = rel[ok], correct_frac[ok]
    n = frac_o.size
    retained = rel_o >= threshold
    n_masked = int((~retained).sum())

    out = {
        "acc_all": float(frac_o.mean()) if n else float("nan"),
        "acc_retained": float(frac_o[retained].mean()) if retained.any() else float("nan"),
        "n_masked": n_masked,
        "n_cols": int(n),
        "acc_retained_random": float("nan"),
        "acc_retained_random_sd": float("nan"),
        "z": float("nan"),
    }
    if n == 0 or n_masked == 0 or n_masked >= n:
        # Nothing was masked, or everything was: no contrast to control for.
        return out

    rng = np.random.default_rng(seed)
    null = np.empty(n_null)
    for k in range(n_null):
        keep = np.ones(n, dtype=bool)
        keep[rng.choice(n, n_masked, replace=False)] = False
        null[k] = frac_o[keep].mean()
    sd = float(null.std(ddof=1))
    out["acc_retained_random"] = float(null.mean())
    out["acc_retained_random_sd"] = sd
    out["z"] = float((out["acc_retained"] - null.mean()) / sd) if sd > 0 else float("nan")

    for name, score in (controls or {}).items():
        s = np.asarray(score, dtype=float)[ok]
        # Remove the same number of columns, taking the lowest-scoring ones.
        cut = np.argsort(np.nan_to_num(s, nan=-np.inf), kind="mergesort")[n_masked:]
        keep = np.zeros(n, dtype=bool)
        keep[cut] = True
        out[f"acc_retained_{name}"] = float(frac_o[keep].mean()) if keep.any() else float("nan")
    return out


# --------------------------------------------------------------------------- #
# Tree error (NJ + Robinson-Foulds)
# --------------------------------------------------------------------------- #

def _p_distance_matrix(names: List[str], rows: List[str], missing: str = "-"):
    from Bio.Phylo.TreeConstruction import DistanceMatrix
    n = len(rows)
    lower = []
    for i in range(n):
        row = []
        for j in range(i):
            m = [(a, b) for a, b in zip(rows[i], rows[j]) if a not in missing and b not in missing]
            d = (sum(a != b for a, b in m) / len(m)) if m else 1.0
            row.append(d)
        row.append(0.0)
        lower.append(row)
    return DistanceMatrix(names=list(names), matrix=lower)


def nj_tree_bipartitions(names: List[str], rows: List[str], missing: str = "-") -> set:
    """Bipartitions of the NJ tree on p-distances. Characters in ``missing`` are
    skipped pairwise, like gaps — pass ``"-N"`` for a residue-masked DNA alignment."""
    from Bio.Phylo.TreeConstruction import DistanceTreeConstructor
    dm = _p_distance_matrix(names, rows, missing)
    tree = DistanceTreeConstructor().nj(dm)
    all_leaves = frozenset(names)
    ref = min(all_leaves)
    bips = set()
    for clade in tree.get_nonterminals():
        side = frozenset(t.name for t in clade.get_terminals())
        if 2 <= len(side) <= len(all_leaves) - 2:
            canon = side if ref not in side else frozenset(all_leaves - side)
            bips.add(canon)
    return bips


def ml_tree_bipartitions(names: List[str], rows: List[str], missing: str = "-") -> Optional[set]:
    """Bipartitions of the maximum-likelihood tree (IQ-TREE 2, JC+G4 — the
    simulating model), or None if IQ-TREE cannot build one (a mask that left a
    sequence with no data at all). IQ-TREE treats gaps and N as missing site by
    site, which is the point of checking the neighbour-joining result with it.
    ``missing`` is accepted for symmetry with :func:`nj_tree_bipartitions`."""
    import os
    import subprocess
    import tempfile
    from Bio import Phylo

    with tempfile.TemporaryDirectory() as d:
        fa = os.path.join(d, "a.fasta")
        with open(fa, "w") as fh:
            for n, r in zip(names, rows):
                fh.write(f">{n}\n{r}\n")
        try:
            subprocess.run(["iqtree2", "-s", fa, "-m", "JC+G4", "--fast", "-T", "1",
                            "--seed", "1", "-quiet", "-redo"], check=True,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        except subprocess.CalledProcessError:
            return None
        tree = Phylo.read(fa + ".treefile", "newick")
    all_leaves = frozenset(names)
    ref = min(all_leaves)
    bips = set()
    for clade in tree.get_nonterminals():
        side = frozenset(t.name for t in clade.get_terminals())
        if 2 <= len(side) <= len(all_leaves) - 2:
            bips.add(side if ref not in side else frozenset(all_leaves - side))
    return bips


def true_tree_bipartitions(tree: dict, names: List[str]) -> set:
    all_leaves = frozenset(names)
    ref = min(all_leaves)
    bips = set()

    def descend(node) -> frozenset:
        if not node["children"]:
            return frozenset([node["name"]])
        leaves: set = set()
        for child, _ in node["children"]:
            leaves |= descend(child)
        side = frozenset(leaves)
        if 2 <= len(side) <= len(all_leaves) - 2:
            canon = side if ref not in side else frozenset(all_leaves - side)
            bips.add(canon)
        return side

    descend(tree)
    return bips


def lowest_residues(aln, cells: np.ndarray, k: int) -> dict:
    """The ``k`` scored residues with the lowest per-residue score, as a residue
    mask — the residue-level mask that removes as many residues as a given
    column mask did. Unscored (nan) residues are never picked."""
    from craic.domain import residue_index
    scored = [(cells[si, c], si, r) for si, row in enumerate(aln.rows)
              for c, r in enumerate(residue_index(row))
              if r >= 0 and cells[si, c] == cells[si, c]]
    scored.sort(key=lambda t: t[0])
    out: dict = {}
    for _score, si, r in scored[:max(0, k)]:
        out.setdefault(aln.ids[si], []).append(r)
    return out


def random_residues(aln, k: int, rng) -> dict:
    """``k`` residues drawn uniformly at random, as a residue mask (the null)."""
    every = [(si, r) for si, row in enumerate(aln.rows)
             for r in range(sum(ch != "-" for ch in row))]
    pick = rng.choice(len(every), size=min(k, len(every)), replace=False) if every else []
    out: dict = {}
    for i in pick:
        si, r = every[int(i)]
        out.setdefault(aln.ids[si], []).append(r)
    return out


def rf_distance(true_bips: set, inf_bips: set, normalized: bool = True) -> float:
    rf = len(true_bips ^ inf_bips)
    if not normalized:
        return float(rf)
    denom = len(true_bips) + len(inf_bips)
    return float(rf / denom) if denom else 0.0


def matching_split_distance(bips1: set, bips2: set, n_leaves: int) -> float:
    """Matching split distance between two trees (Lin, Rajan & Moret 2012;
    Bogdanowicz & Giaro 2012).

    Each tree is its set of non-trivial bipartitions, written as the side that
    excludes a fixed reference leaf (as :func:`true_tree_bipartitions` and the
    tree builders here write them). Two splits cost the number of leaves that
    must change sides to turn one into the other, ``min(d, n - d)`` where ``d``
    is the size of the symmetric difference of their sides. The distance is the
    cost of the cheapest one-to-one matching of the two trees' splits. Unlike
    Robinson-Foulds, a split that is wrong by one leaf costs 1, not 2. If one
    tree has fewer splits (a polytomy), each unmatched split costs the leaves on
    its smaller side.
    """
    from scipy.optimize import linear_sum_assignment

    a, b = list(bips1), list(bips2)
    if not a and not b:
        return 0.0
    k = max(len(a), len(b))
    cost = np.zeros((k, k))
    for i in range(k):
        for j in range(k):
            if i < len(a) and j < len(b):
                d = len(a[i] ^ b[j])
            else:
                side = a[i] if i < len(a) else b[j]
                d = len(side)
            cost[i, j] = min(d, n_leaves - d)
    r, c = linear_sum_assignment(cost)
    return float(cost[r, c].sum())


# --------------------------------------------------------------------------- #
# Masking-method comparison: CRAIC's scores vs trimAl / Gblocks / gap
# --------------------------------------------------------------------------- #

def _mask_stats(keep, frac, correct, a, n_null: int = 200, seed: int = 0):
    """Score one keep-mask against the truth, with a matched random baseline.

    ``acc_kept_random`` is the mean accuracy of a random mask retaining the same
    number of columns. Without it, ``acc_kept`` alone says nothing: removing any
    columns at all raises it.
    """
    scored = ~np.isnan(frac)
    ks = keep & scored
    corr = scored & correct
    n, n_keep = int(scored.sum()), int(ks.sum())
    stats = {
        "kept": float(n_keep / n) if n else float("nan"),
        "acc_all": float(np.nanmean(frac[scored])) if n else float("nan"),
        "acc_kept": float(np.nanmean(frac[ks])) if ks.any() else float("nan"),
        "precision": float(correct[ks].mean()) if ks.any() else float("nan"),   # kept cols that are correct
        "recall": float(keep[corr].mean()) if corr.any() else float("nan"),      # correct cols that are kept
        "auc": a,
        "acc_kept_random": float("nan"),
    }
    if 0 < n_keep < n:
        rng = np.random.default_rng(seed)
        frac_o = frac[scored]
        null = np.empty(n_null)
        for k in range(n_null):
            pick = rng.choice(n, n_keep, replace=False)
            null[k] = frac_o[pick].mean()
        stats["acc_kept_random"] = float(null.mean())
    return stats


def compare_masking(aln, true_rows, do_perturbation: bool = False):
    """For one inferred alignment (with known-true reference), score every masking
    method by how well it removes the truly mis-aligned columns.

    Two things this deliberately does not do. It does not apply one threshold to
    several unrelated scales — a 0.5 cut means something different for a
    posterior, a gap fraction and a BLOSUM-normalised similarity, so the
    resulting retention figures were never comparable. And it does not leave the
    rule-based methods without an AUC: a binary mask is a (coarse) classifier
    and has a perfectly well-defined AUC, so all six methods are now scored on
    the same threshold-free footing and the comparison can actually be lost.
    """
    from craic.ambiguity import reliability, trimming
    frac = col_correct_fraction(list(aln.rows), true_rows)
    correct = frac >= 0.999
    rep = reliability.analyse(aln, do_perturbation=do_perturbation)

    def scored_auc(score):
        ok = (~np.isnan(frac)) & (~np.isnan(np.asarray(score, dtype=float)))
        return auc(np.asarray(score, float)[ok], correct[ok]) if ok.sum() > 3 else float("nan")

    out = {}
    scores = [("CRAIC match probability", rep.col_consistency)]
    if do_perturbation:
        scores.append(("CRAIC stability", rep.col_perturbation))
    scores += [("gap (MSA_trimmer)", trimming.gap_score(aln)),
               ("similarity (trimAl)", trimming.similarity_score(aln))]
    for name, score in scores:
        # Each continuous score is cut at its own median, so every method here
        # retains a comparable share of columns; the AUC is threshold-free and
        # is the number to compare.
        s = np.asarray(score, dtype=float)
        thr = float(np.nanmedian(s))
        out[name] = _mask_stats(np.nan_to_num(s, nan=-np.inf) >= thr,
                                frac, correct, scored_auc(s))
    for name, keep in [("trimAl gappyout", trimming.gappyout_mask(aln)),
                       ("trimAl strict", trimming.trimal_strict_mask(aln)),
                       ("Gblocks", trimming.gblocks_mask(aln))]:
        keep = np.asarray(keep, dtype=bool)
        out[name] = _mask_stats(keep, frac, correct, scored_auc(keep.astype(float)))
    return out


# --------------------------------------------------------------------------- #
# Calibration of the match probability
# --------------------------------------------------------------------------- #

def pair_calibration(aln, true_rows: List[str], bins: int = 10,
                     max_pairs: Optional[int] = None, seed: int = 0) -> np.ndarray:
    """Is the match probability calibrated?

    For every residue pair that ``aln`` puts in one column, the pair-HMM
    posterior that the two are homologous — the quantity the match probability
    averages — against whether the true alignment also puts them in one
    column. The posteriors are computed exactly as the score computes them:
    under parameters estimated from ``aln``, over the same sample of sequence
    pairs. ``true_rows`` must list the sequences in ``aln``'s order.

    Returns a ``(bins, 3)`` array: per posterior bin on [0, 1], the number of
    pairs, the sum of their posteriors and the number truly homologous. Arrays
    from several alignments add, so they can be pooled before
    :func:`calibration_table` reads them. A calibrated score has, in every bin,
    a fraction truly homologous equal to the mean posterior.
    """
    from craic import accel, domain, progressive
    from craic.ambiguity import reliability

    model, delta, epsilon = progressive.estimate_params(aln.rows, aln.alphabet)
    n = aln.n_seqs
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    max_pairs = reliability.MAX_PAIRS if max_pairs is None else max_pairs
    if len(pairs) > max_pairs:                     # the sample consistency() draws
        rng = np.random.default_rng(seed)
        pairs = [pairs[k] for k in rng.choice(len(pairs), max_pairs, replace=False)]
    maps = [domain.residue_index_array(r) for r in aln.rows]
    true_cols = [np.flatnonzero(domain.residue_index_array(r) >= 0) for r in true_rows]
    out = np.zeros((bins, 3))
    for i, j in pairs:
        both = (maps[i] >= 0) & (maps[j] >= 0)
        if not both.any():
            continue
        P = accel.posterior_matrix(aln.rows[i], aln.rows[j], model, delta, epsilon)
        ri, rj = maps[i][both], maps[j][both]
        post = P[ri, rj]
        homologous = true_cols[i][ri] == true_cols[j][rj]
        b = np.minimum(bins - 1, (post * bins).astype(int))
        np.add.at(out[:, 0], b, 1)
        np.add.at(out[:, 1], b, post)
        np.add.at(out[:, 2], b, homologous)
    return out


def calibration_table(counts: np.ndarray) -> List[dict]:
    """Rows of a reliability diagram from :func:`pair_calibration`'s counts:
    per bin, its range, the pairs in it, their mean posterior and the fraction
    truly homologous. Empty bins are left out."""
    bins = counts.shape[0]
    rows = []
    for k in range(bins):
        n, total, hits = counts[k]
        if n:
            rows.append({"bin_lo": k / bins, "bin_hi": (k + 1) / bins, "n_pairs": int(n),
                         "mean_posterior": float(total / n),
                         "fraction_homologous": float(hits / n)})
    return rows


def expected_calibration_error(counts: np.ndarray) -> float:
    """Pair-weighted mean |mean posterior - fraction homologous| over the bins."""
    n = counts[:, 0]
    if not n.sum():
        return float("nan")
    gap = np.abs(counts[:, 1] - counts[:, 2])      # n * |mean posterior - fraction|
    return float(gap.sum() / n.sum())
