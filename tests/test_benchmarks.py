"""Tests for the benchmark layer.

This is the code that produces every number in the paper, and in v0.1 it had no
tests at all. The metrics are small pure functions over known inputs, so they are
cheap to pin down exactly — which matters more here than anywhere else in the
codebase, because a silently wrong metric does not crash, it publishes.
"""

import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                "benchmarks"))

import metrics as M          # noqa: E402
from craic import simulate as S              # noqa: E402

from craic.domain import Alphabet     # noqa: E402


# --------------------------------------------------------------------------- #
# SP / TC against hand-computed answers
# --------------------------------------------------------------------------- #

def test_sp_and_tc_are_perfect_on_an_identical_alignment():
    rows = ["ACGT", "A-GT", "ACGT"]
    assert M.sp_score(rows, rows) == (1.0, 1.0)
    assert M.tc_score(rows, rows) == 1.0


def test_sp_counts_the_right_pairs_by_hand():
    #        col0 col1
    true = ["AC", "AC"]          # pairs: (s0r0,s1r0), (s0r1,s1r1) -> 2
    inf = ["AC-", "-AC"]         # s0 residues at cols 0,1; s1 at cols 1,2
    #                              shared column 1 pairs s0r1 with s1r0 -> not true
    recall, prec = M.sp_score(true, inf)
    assert recall == 0.0
    assert prec == 0.0


def test_tc_requires_the_whole_column():
    true = ["AC", "AC", "AC"]
    # third sequence misplaced: no reference column is reproduced exactly
    inf = ["AC-", "AC-", "-AC"]
    assert M.tc_score(true, inf) == 0.0


def test_core_mask_restricts_sp_and_tc_to_core_columns():
    true = ["AC", "AD"]
    inf = ["AC", "AD"]
    core = np.array([True, False])
    # with the second column excluded there is one reference pair, still matched
    assert M.sp_score(true, inf, core)[0] == 1.0
    # and a mismatch outside the core no longer counts against the score
    inf_bad = ["AC-", "A-D"]
    assert M.sp_score(true, inf_bad, core)[0] == 1.0
    assert M.sp_score(true, inf_bad)[0] == 0.5


def test_col_correct_fraction_marks_the_wrong_column():
    true = ["AC", "AC"]
    inf = ["AC", "AC"]
    frac = M.col_correct_fraction(inf, true)
    assert list(frac) == [1.0, 1.0]
    shifted = M.col_correct_fraction(["AC-", "-AC"], true)
    assert np.isnan(shifted[0]) and np.isnan(shifted[2])   # singleton columns
    assert shifted[1] == 0.0                                # wrong pairing


# --------------------------------------------------------------------------- #
# AUC — including the tie handling that reliability scores actually exercise
# --------------------------------------------------------------------------- #

def test_auc_perfect_and_inverted():
    score = np.array([0.1, 0.2, 0.8, 0.9])
    pos = np.array([False, False, True, True])
    assert M.auc(score, pos) == 1.0
    assert M.auc(-score, pos) == 0.0


def test_auc_of_a_constant_score_is_one_half_not_order_dependent():
    """The case that matters: reliability ties heavily at 1.0 in conserved
    columns. Without midranks this returns an arbitrary number that depends on
    the order of the input."""
    score = np.ones(6)
    pos = np.array([True, True, True, False, False, False])
    assert M.auc(score, pos) == 0.5
    assert M.auc(score, pos[::-1]) == 0.5


def test_auc_with_partial_ties_matches_the_hand_computed_value():
    # scores 1,1,0 for positives and 1,0 for negatives.
    # Mann-Whitney U = sum over pairs of [pos>neg] + 0.5*[pos==neg]
    #   (1,1): 0.5   (1,0): 1     (1,1): 0.5   (1,0): 1     (0,1): 0   (0,0): 0.5
    #   total = 3.5 out of 6 pairs
    score = np.array([1.0, 1.0, 0.0, 1.0, 0.0])
    pos = np.array([True, True, True, False, False])
    assert M.auc(score, pos) == pytest.approx(3.5 / 6.0)


def test_auc_is_nan_when_one_class_is_empty():
    assert np.isnan(M.auc(np.array([1.0, 2.0]), np.array([True, True])))


# --------------------------------------------------------------------------- #
# The masking control — the point of the v0.2 rewrite
# --------------------------------------------------------------------------- #

def test_masking_gain_reports_a_random_null_at_the_same_column_count():
    rng = np.random.default_rng(0)
    frac = rng.random(200)
    rel = frac.copy()                    # a perfect predictor
    out = M.masking_gain(rel, frac, threshold=0.5, n_null=50, seed=1)
    assert out["n_masked"] > 0
    # a perfect predictor must beat the random mask that removes as many columns
    assert out["acc_retained"] > out["acc_retained_random"]
    assert out["z"] > 3


def test_a_useless_score_does_not_beat_the_random_null():
    """The regression guard for the tautology. A reliability score with no
    information still raises acc_retained above acc_all, because it removes
    columns; it must not beat the matched random mask."""
    rng = np.random.default_rng(3)
    frac = rng.random(300)
    rel = rng.random(300)                # independent of the truth
    out = M.masking_gain(rel, frac, threshold=0.5, n_null=200, seed=2)
    assert out["acc_retained"] > out["acc_all"] - 0.05   # the misleading comparison
    assert abs(out["z"]) < 3                             # the honest one


def test_masking_gain_handles_nothing_masked():
    frac = np.full(10, 0.9)
    out = M.masking_gain(np.ones(10), frac, threshold=0.5)
    assert out["n_masked"] == 0
    assert np.isnan(out["z"])


def test_masking_gain_control_uses_the_same_number_of_columns():
    frac = np.linspace(0, 1, 100)
    rel = frac.copy()
    gap = np.random.default_rng(0).random(100)
    out = M.masking_gain(rel, frac, 0.5, controls={"gap": gap}, n_null=20)
    assert "acc_retained_gap" in out
    assert not np.isnan(out["acc_retained_gap"])


# --------------------------------------------------------------------------- #
# Tree metrics
# --------------------------------------------------------------------------- #

def test_rf_distance_of_identical_bipartition_sets_is_zero():
    bips = {frozenset({"a", "b"})}
    assert M.rf_distance(bips, bips) == 0.0
    assert M.rf_distance(bips, set()) == 1.0


def test_nj_tree_recovers_an_obvious_grouping():
    names = ["a", "b", "c", "d"]
    rows = ["AAAACCCC", "AAAACCCC", "GGGGTTTT", "GGGGTTTT"]
    bips = M.nj_tree_bipartitions(names, rows)
    assert frozenset({"c", "d"}) in bips or frozenset({"a", "b"}) in bips


# --------------------------------------------------------------------------- #
# The simulator's own ground truth must be internally consistent
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("kwargs", [
    {},
    {"rate_alpha": 0.5},
    {"indel_zipf": 1.7},
    {"rate_alpha": 0.8, "indel_zipf": 2.0},
])
def test_simulated_truth_is_self_consistent(kwargs):
    d = S.simulate(taxa=6, root_len=80, seed=4, **kwargs)
    rows, seqs = d["true_rows"], d["seqs"]
    assert len({len(r) for r in rows}) == 1              # rectangular
    assert len(rows) == len(seqs) == len(d["names"])
    for (name, ungapped), row in zip(seqs, rows):
        # the stated ungapped sequence is exactly the row without gaps
        assert row.replace("-", "") == ungapped
    # every column holds at least one residue
    for c in range(len(rows[0])):
        assert any(r[c] != "-" for r in rows)


def test_simulation_is_reproducible_from_the_seed():
    a = S.simulate(taxa=5, root_len=60, seed=11)
    b = S.simulate(taxa=5, root_len=60, seed=11)
    assert a["true_rows"] == b["true_rows"]


def test_indel_lengths_start_at_one():
    """Geometric(0.5): half of all indels are a single residue, and the mean is 2.
    (Until 0.5.15 a stray ``1 +`` made the shortest indel two residues long.)"""
    rng = np.random.default_rng(0)
    lengths = np.array([S._indel_length(rng, 0.0) for _ in range(20000)])
    assert lengths.min() == 1
    assert abs((lengths == 1).mean() - 0.5) < 0.02
    assert abs(lengths.mean() - 2.0) < 0.05


def test_a_true_alignment_contains_single_residue_gaps():
    d = S.simulate(taxa=8, root_len=300, seed=1, indel_rate=2.0, bmax=0.3)
    runs = [len(run) for r in d["true_rows"]
            for run in "".join("-" if ch == "-" else " " for ch in r).split()]
    assert 1 in runs


def test_indels_arrive_in_continuous_time():
    """No time, no indels; and the expected number grows with branch length
    (about indel_rate x length/50 events per unit time)."""
    rng = np.random.default_rng(3)
    ctr = S._Ctr()
    sites = [[ctr.new(float(i)), "A"] for i in range(500)]
    assert S._evolve(sites, 0.0, rng, ctr, indel_rate=2.0) == sites
    def events(t):
        n = []
        for _ in range(200):
            out = S._evolve(sites, t, rng, ctr, indel_rate=2.0)
            n.append(abs(len(out) - len(sites)) > 0 or [i for i, _ in out] != [i for i, _ in sites])
        return np.mean(n)
    assert events(0.01) < events(0.5)


def test_rate_variation_changes_the_outcome():
    plain = S.simulate(taxa=5, root_len=120, seed=7)
    varied = S.simulate(taxa=5, root_len=120, seed=7, rate_alpha=0.3)
    assert plain["true_rows"] != varied["true_rows"]


# --------------------------------------------------------------------------- #
# End to end: the masking comparison runs and scores every method
# --------------------------------------------------------------------------- #

def test_compare_masking_scores_every_method_including_the_rule_based_ones():
    from craic.engines import BuiltinProgressive
    # A genuinely inferred alignment, so that some columns are wrong and the AUC
    # is defined. (Scoring the true alignment against itself has no negatives.)
    d = S.simulate(taxa=5, root_len=90, seed=2, indel_rate=3.0, bmax=0.4)
    aln = BuiltinProgressive().align(d["seqs"], Alphabet.DNA)
    res = M.compare_masking(aln, d["true_rows"])
    assert set(res) == {"CRAIC match probability", "gap (MSA_trimmer)",
                        "similarity (trimAl)", "trimAl gappyout", "trimAl strict", "Gblocks"}
    for name, stats in res.items():
        # every method gets an AUC now, so the comparison can be lost
        assert not np.isnan(stats["auc"]), f"{name} has no AUC"


# --------------------------------------------------------------------------- #
# Residue masks in the tree comparison
# --------------------------------------------------------------------------- #

def test_matched_and_random_residue_masks_remove_exactly_k_residues():
    from craic.domain import Alignment

    aln = Alignment(["a", "b", "c"], ["ACGT-", "AC-TT", "ACGTT"], Alphabet.DNA)
    cells = np.array([[0.9, 0.1, 0.8, 0.2, np.nan],
                      [0.9, 0.3, np.nan, 0.7, 0.6],
                      [0.9, 0.4, 0.5, 0.6, np.nan]])
    low = M.lowest_residues(aln, cells, 3)
    assert low == {"a": [1, 3], "b": [1]}                # 0.1, 0.2, 0.3; nan never picked
    rnd = M.random_residues(aln, 4, np.random.default_rng(0))
    assert sum(len(v) for v in rnd.values()) == 4


def test_nj_distance_skips_masked_residues_like_gaps():
    names = ["a", "b", "c", "d"]
    rows = ["AAAAAAAA", "AAAAAAAT", "TTTTAAAA", "TTTTAAAT"]
    masked = ["AAAAAAAA", "AAAAAAAN", "TTTTAAAA", "TTTTAAAN"]
    # masking b's and d's differing site as missing makes a~b and c~d identical
    dm = M._p_distance_matrix(names, masked, missing="-N")
    assert dm["a", "b"] == 0.0 and dm["c", "d"] == 0.0
    assert M.nj_tree_bipartitions(names, rows) == M.nj_tree_bipartitions(names, masked, "-N")


def test_resuming_an_old_results_file_rewrites_it_under_the_current_header(tmp_path, monkeypatch):
    import csv
    import run_benchmark as RB

    out = tmp_path / "old.csv"
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["mode", "condition", "item", "aligner", "sp"])
        w.writerow(["sim", "c", "rep0", "X", "0.5"])
    from craic import engines

    # main() sets these globals; let monkeypatch put them back for later tests
    for obj, name in ((RB, "_ONLY"), (RB, "_TREE"), (engines.ExternalAligner, "timeout"),
                      (engines.BuiltinProgressive, "benchmark_effort"),
                      (engines.BuiltinProgressive, "consistency_mem_gb")):
        monkeypatch.setattr(obj, name, getattr(obj, name))
    monkeypatch.setattr(sys, "argv", ["run_benchmark.py", "--sim", "--reps", "0", "--engines",
                                      "builtin", "--out", str(out)])
    RB.main()
    rows = list(csv.DictReader(open(out)))
    assert rows[0]["sp"] == "0.5" and "rf_resid_matched" in rows[0]


# --------------------------------------------------------------------------- #
# compare_scores: the five-method comparison (0.5.16)
# --------------------------------------------------------------------------- #

def test_a_random_tree_has_every_tip_once():
    import re

    import compare_scores as C
    tree = C.yule_tree(16, 0.1, np.random.default_rng(3))
    tips = re.findall(r"t\d+", tree)
    assert sorted(tips) == sorted(f"t{i}" for i in range(16))
    assert tree.endswith(";") and tree.count("(") == tree.count(")") == 15


def test_tcs_and_zorro_output_is_read_column_by_column(tmp_path, monkeypatch):
    from craic.ambiguity import external as C

    def fake_run(cmd, cwd, timeout, stdout=None, check=True, cancelled=None):
        if cmd[0] == "t_coffee":
            out = cmd[cmd.index("-outfile") + 1]
            with open(out, "w") as fh:
                fh.write("SCORE=50\nseq0000   :  60\ncons     :  55\n\n"
                         "seq0000   9-3\nseq0001   90-\ncons      903\n\n"
                         "seq0000   4\nseq0001   4\ncons      4\n")
        else:
            stdout.write("10.0\n0.0\n5.0\n2.5\n")

    monkeypatch.setattr(C, "_run", fake_run)
    aln = tmp_path / "a.fa"
    aln.write_text(">seq0000\nAC-G\n")
    assert np.allclose(C.tcs(str(aln), str(tmp_path), 4, 10), [1.0, 0.0, 1 / 3, 4 / 9])
    assert np.allclose(C.zorro(str(aln), str(tmp_path), 4, 10), [1.0, 0.0, 0.5, 0.25])
    with pytest.raises(RuntimeError):
        C.tcs("a.fa", str(tmp_path), 5, 10)           # a column short: refused


def test_guidance_scores_land_on_their_columns(tmp_path, monkeypatch):
    from craic.ambiguity import external as C

    def fake_run(cmd, cwd, timeout, stdout=None, check=True, cancelled=None):
        out = cmd[cmd.index("--outDir") + 1]
        os.makedirs(out)
        with open(os.path.join(out, "MSA.MAFFT.Guidance2_res_pair_col.scr"), "w") as fh:
            fh.write("#COL_NUMBER  #RES_PAIR_COLUMN_SCORE\n     1  0.9\n     3  0.2\n#END\n")
        with open(os.path.join(out, "UserMSA.FIXED"), "w") as fh:
            fh.write(">1\nAC-\n>2\nA-G\n")

    monkeypatch.setattr(C, "_run", fake_run)
    got = C.guidance("/x/guidance.pl", "s.fa", "a.fa", str(tmp_path), "aa", 3, 1, 100, 10)
    assert np.allclose(got, [0.9, np.nan, 0.2], equal_nan=True)   # column 2: one residue


def test_matching_split_distance_charges_leaves_moved_not_whole_splits():
    pytest.importorskip("scipy")                        # optional: pip install craic[speed]
    leaves = frozenset("abcdefgh")

    def tree(*sides):                                   # sides written without "a"
        return {frozenset(s) for s in sides}

    t = tree("bc", "bcd", "fg", "fgh", "efgh")
    assert M.matching_split_distance(t, t, 8) == 0.0
    # a split wrong by one leaf: RF counts two whole splits, the matching one leaf
    u = tree("bc", "bcde", "fg", "fgh", "efgh")
    assert M.rf_distance(t, u, normalized=False) == 2.0
    assert M.matching_split_distance(t, u, len(leaves)) == 1.0
    # a split against its near-complement: bcdefg|ah vs h|abcdefg differ by one leaf, a
    assert M.matching_split_distance(tree("bcdefg"), tree("h"), 8) == 1.0
    # TreeDist's MatchingSplitDistance gives 4 for ((a,b),(c,d),(e,f)) vs ((a,c),(b,d),(e,f))
    assert M.matching_split_distance(tree("cdef", "cd", "ef"), tree("bdef", "bd", "ef"), 6) == 4.0


# --------------------------------------------------------------------------- #
# figure2: the paper's figure 2 from bali_trees.py's output (0.5.17)
# --------------------------------------------------------------------------- #

def _tree_rows():
    import figure2 as F
    rows = []
    for i, s in enumerate(["RV11", "RV11", "RV11", "RV12", "RV12"]):
        r = {"family": f"f{i}", "set": s, "aligner": "mafft", "n_seqs": 8.0,
             "n_cols": 100.0, "cols_removed": 10.0 * (i + 1), "gappy_cols_removed": 5.0}
        r.update({f"{m}_{k}_ref": 0.1 * (i + 1) for m, _ in F.METRICS for k, *_ in F.MASKS})
        rows.append(r)
    rows[1]["msd_rcol_ref"] = np.nan                 # one mask left no tree here
    return rows


def test_figure2_keeps_families_with_every_tree_and_scales_msd_per_split():
    pytest.importorskip("scipy")
    import figure2 as F
    kept = F.with_every_tree(_tree_rows())
    assert [r["family"] for r in kept] == ["f0", "f2", "f3", "f4"]
    # 8 leaves: an unrooted binary tree has 5 splits
    assert F.distance(kept[:1], "msd", "col")[0] == pytest.approx(0.1 / 5)
    assert F.distance(kept[:1], "rf", "col")[0] == pytest.approx(0.1)
    # columns removed counts every family, with or without trees
    assert list(F.removed_pct(F.in_set(_tree_rows(), "RV11"), "cols_removed")) == [10, 20, 30]


def test_figure2_draws_the_figure(tmp_path):
    pytest.importorskip("scipy")
    pytest.importorskip("matplotlib")
    import figure2 as F
    out = tmp_path / "figure2.svg"
    F.draw(_tree_rows(), str(out))
    assert "<svg" in out.read_text()
