#!/usr/bin/env python3
"""Five column-reliability scores on the same alignments, against a known answer.

For every dataset — a BAliBASE reference, or a dataset simulated with AliSim —
the sequences are aligned once with MAFFT, and every column of that one
alignment is scored by five methods:

* CRAIC's match probability and stability;
* TCS (T-Coffee's transitive consistency score);
* ZORRO;
* GUIDANCE2, re-aligning with MAFFT over its default 100 bootstraps.

A column is *correct* when it reproduces one reference column exactly
(:func:`craic.evaluate.col_exact`). On BAliBASE a column is *eligible* when at
least one of its residues lies in a reference core block; simulated alignments
are known everywhere, so every column is eligible. The AUCs are computed over
the eligible columns that hold at least two residues and that every method
scored, so all five are judged on the same columns. Single-residue columns
assert no homology and no method scores them; how many there are, and how many
are wrong, is reported alongside.

Usage::

    compare_scores.py balibase 'bb3_release/RV1[12]/*.xml' --out scores_balibase.csv
    compare_scores.py alisim --seqtype aa --out scores_alisim_aa.csv
    compare_scores.py summary scores_balibase.csv scores_alisim_*.csv

Each run writes one row per column to ``--out`` and one row per dataset (size,
SP, TC, seconds per method) beside it as ``<out>_datasets.csv``. A run resumes:
datasets already in the files are skipped. T-Coffee, ZORRO and MAFFT are found
on the PATH, IQ-TREE 3 (for AliSim) as ``iqtree3``, and GUIDANCE2 at
``--guidance``, the path to its ``guidance.pl``.
"""

from __future__ import annotations

import argparse
import csv
import glob
import os
import sys
import time
import zlib
from typing import Dict, Iterator, List, Optional, Tuple

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import run_benchmark as RB                                          # noqa: E402

from craic import accel, evaluate                                   # noqa: E402
from craic.ambiguity import reliability                             # noqa: E402
from craic.ambiguity.external import (_run, guidance, read_fasta as _read_fasta,  # noqa: E402
                                      tcs, write_fasta as _write_fasta, zorro)
from craic.domain import Alignment, ungap                           # noqa: E402
from craic.engines import MafftEngine                               # noqa: E402

METHODS = ["match", "stability", "tcs", "zorro", "guidance"]
#: CRAIC's scores as revised after review (0.5.17), added to a finished run by
#: ``rescore`` from the saved alignments: the match probability with pair
#: weights (w), from consistency-transformed posteriors (t), scoring residues
#: opposite gaps (g), and combinations; and stability with heads-or-tails
#: replicates.
EXTRA = ["match_w", "match_t", "match_g", "match_wt", "match_wtg", "stability_hot"]
COLUMN_FIELDS = ["dataset", "source", "condition", "column", "n_res", "eligible",
                 "exact", "pair_fraction"] + METHODS
DATASET_FIELDS = ["dataset", "source", "condition", "n_seqs", "n_cols", "sp", "tc",
                  "eligible_cols", "aligner"] + [f"secs_{m}" for m in METHODS]


# --------------------------------------------------------------------------- #
# Datasets
# --------------------------------------------------------------------------- #

Dataset = Tuple[Dict[str, str], List[str], List[str], Optional[np.ndarray]]


def balibase_datasets(patterns: List[str]) -> Iterator[Dataset]:
    """BAliBASE XML references, with their core blocks."""
    for path in sorted(f for p in patterns for f in glob.glob(p)):
        ref = RB._read_reference(path)
        if not ref:
            print(f"  ! could not read {path}", flush=True)
            continue
        names, rows, core = ref
        meta = {"dataset": os.path.splitext(os.path.basename(path))[0],
                "source": "balibase",
                "condition": os.path.basename(os.path.dirname(path))}
        yield meta, names, rows, core


def yule_tree(n: int, mean_branch: float, rng) -> str:
    """A random Yule tree on ``n`` tips, branch lengths exponential with the
    given mean, as Newick."""
    nodes = [f"t{i}" for i in range(n)]
    rng.shuffle(nodes)
    while len(nodes) > 1:
        i, j = sorted(rng.choice(len(nodes), 2, replace=False))
        a, b = nodes[i], nodes[j]
        node = f"({a}:{rng.exponential(mean_branch):.5f},{b}:{rng.exponential(mean_branch):.5f})"
        nodes = [x for k, x in enumerate(nodes) if k not in (i, j)] + [node]
    return nodes[0] + ";"


#: The simulation grid: divergence (mean branch length), indel rate (relative
#: to the substitution rate) and indel-length distribution (AliSim's syntax:
#: geometric with mean 2, or a power law with exponent 1.7 truncated at 50).
DIVERGENCES = (0.05, 0.1, 0.2)
INDEL_RATES = (0.03, 0.1)
INDEL_SIZES = {"geometric": "GEO{2}", "powerlaw": "POW{1.7/50}"}
MODELS = {"aa": "LG+G4{1.0}", "nuc": "HKY{2.0}+G4{1.0}"}


def alisim_datasets(seqtype: str, taxa: int, length: int, reps: int, work: str
                    ) -> Iterator[Dataset]:
    """True alignments simulated with AliSim over the grid above.

    Replicates are the outer loop, so a run cut short still covers every cell.
    """
    os.makedirs(work, exist_ok=True)
    for rep in range(reps):
        for div in DIVERGENCES:
            for rate in INDEL_RATES:
                for dist, spec in INDEL_SIZES.items():
                    condition = f"{seqtype}_div{div}_indel{rate}_{dist}"
                    name = f"{condition}_rep{rep}"
                    # crc32, not hash(): Python salts str hashes per process
                    seed = zlib.crc32(condition.encode()) % 100_000 * 100 + rep
                    rng = np.random.default_rng(seed)
                    tree = os.path.join(work, name + ".nwk")
                    with open(tree, "w") as fh:
                        fh.write(yule_tree(taxa, div, rng))
                    prefix = os.path.join(work, name)
                    _run(["iqtree3", "--alisim", prefix, "-t", tree, "-m", MODELS[seqtype],
                          "--length", str(length), "--indel", f"{rate},{rate}",
                          "--indel-size", f"{spec},{spec}", "--seed", str(seed),
                          "-af", "fasta", "-redo"], work, 600)
                    names, rows = _read_fasta(prefix + ".fa")
                    keep = [c for c in range(len(rows[0])) if any(r[c] != "-" for r in rows)]
                    rows = ["".join(r[c] for c in keep) for r in rows]
                    if min(len(ungap(r)) for r in rows) < 10:
                        print(f"  ~ skip {name}: a sequence under 10 residues", flush=True)
                        continue
                    yield ({"dataset": name, "source": "alisim", "condition": condition},
                           names, rows, None)


# --------------------------------------------------------------------------- #
# Scoring one dataset
# --------------------------------------------------------------------------- #

def score_dataset(meta: Dict[str, str], names: List[str], true_rows: List[str],
                  core: Optional[np.ndarray], args) -> Tuple[List[dict], dict]:
    alphabet = RB.detect_alphabet(true_rows)
    seqtype = "nuc" if alphabet.is_nucleotide else "aa"
    ids = [f"seq{i:04d}" for i in range(len(names))]      # wide enough for TCS's "cons"
    work = os.path.join(args.work, meta["dataset"])
    os.makedirs(work, exist_ok=True)
    seqs_path = os.path.join(work, "seqs.fa")
    _write_fasta(seqs_path, ids, [ungap(r) for r in true_rows])

    aln = MafftEngine().align(list(zip(ids, [ungap(r) for r in true_rows])), alphabet)
    by_id = dict(zip(aln.ids, aln.rows))
    inf_rows = [by_id[i].upper() for i in ids]
    aln_path = os.path.join(work, "aln.fa")
    _write_fasta(aln_path, ids, inf_rows)
    L = len(inf_rows[0])
    aln = Alignment(ids, inf_rows, alphabet)

    grid = evaluate.true_column_grid(inf_rows, true_rows)
    exact = evaluate.col_exact(inf_rows, true_rows, grid)
    frac = evaluate.col_correct_fraction(inf_rows, true_rows)
    n_res = (grid >= 0).sum(axis=0)
    eligible = np.ones(L, dtype=bool) if core is None else evaluate.col_in_core(grid, core)

    scores: Dict[str, np.ndarray] = {}
    secs: Dict[str, float] = {}

    def timed(name, fn):
        t0 = time.perf_counter()
        try:
            scores[name] = fn()
        except Exception as exc:                  # recorded, and the column left nan
            print(f"  ! {meta['dataset']}: {name} failed: {str(exc)[:200]}", flush=True)
            scores[name] = np.full(L, np.nan)
        secs[name] = round(time.perf_counter() - t0, 2)

    # the scores as submitted; the revised ones are added by ``rescore``
    timed("match", lambda: reliability.consistency(aln, weighted=False, transform=False,
                                                   gaps=False)[0])
    timed("stability", lambda: reliability.perturbation(aln, hot=False)[0])
    timed("tcs", lambda: tcs(aln_path, work, L, args.timeout))
    timed("zorro", lambda: zorro(aln_path, work, L, args.timeout))
    if args.guidance:
        timed("guidance", lambda: guidance(args.guidance, seqs_path, aln_path, work, seqtype,
                                           L, args.threads, args.bootstraps, args.timeout))
    else:
        scores["guidance"] = np.full(L, np.nan)
        secs["guidance"] = ""

    rows = []
    for c in range(L):
        row = {**meta, "column": c + 1, "n_res": int(n_res[c]), "eligible": int(eligible[c]),
               "exact": int(exact[c]), "pair_fraction": RB._r(frac[c])}
        for m in METHODS:
            row[m] = RB._r(scores[m][c])
        rows.append(row)
    sp, _ = evaluate.sp_score(true_rows, inf_rows, core)
    tc = evaluate.tc_score(true_rows, inf_rows, core)
    info = {**meta, "n_seqs": len(ids), "n_cols": L, "sp": RB._r(sp), "tc": RB._r(tc),
            "eligible_cols": int(eligible.sum()), "aligner": "MAFFT --auto",
            **{f"secs_{m}": secs[m] for m in METHODS}}
    return rows, info


def run(datasets: Iterator[Dataset], args) -> None:
    accel.WORKERS = os.cpu_count() or 1          # a benchmark machine: use every core
    side = os.path.splitext(args.out)[0] + "_datasets.csv"
    done = set()
    if os.path.exists(side):
        with open(side) as fh:
            done = {r["dataset"] for r in csv.DictReader(fh)}
    new = not os.path.exists(args.out) or os.path.getsize(args.out) == 0
    side_new = not os.path.exists(side) or os.path.getsize(side) == 0
    with open(args.out, "a", newline="", buffering=1) as fc, \
            open(side, "a", newline="", buffering=1) as fd:
        wc = csv.DictWriter(fc, fieldnames=COLUMN_FIELDS)
        wd = csv.DictWriter(fd, fieldnames=DATASET_FIELDS)
        if new:
            wc.writeheader()
        if side_new:
            wd.writeheader()
        for meta, names, rows, core in datasets:
            if meta["dataset"] in done:
                continue
            t0 = time.perf_counter()
            col_rows, info = score_dataset(meta, names, rows, core, args)
            wc.writerows(col_rows)
            wd.writerow(info)               # last, so a dataset half-written is redone
            print(f"  [{meta['dataset']}] {info['n_seqs']} seqs x {info['n_cols']} cols, "
                  f"SP={info['sp']} TC={info['tc']} "
                  f"({time.perf_counter() - t0:.0f}s: " + ", ".join(
                      f"{m} {info['secs_' + m]}" for m in METHODS) + ")", flush=True)


def rescore(path: str, work: str, mem_gb: float) -> None:
    """Add the :data:`EXTRA` scores to a run, from the alignments it saved.

    Only CRAIC's scores are recomputed, on exactly the alignments the other
    methods scored. Writes ``<out>_extra.csv`` (one row per column) and
    ``<out>_extra_datasets.csv`` (seconds, and whether the consistency
    transformation fitted in ``mem_gb``); resumes like a run.
    """
    accel.WORKERS = os.cpu_count() or 1
    stem = os.path.splitext(path)[0]
    with open(stem + "_datasets.csv") as fh:
        datasets = [r["dataset"] for r in csv.DictReader(fh)]
    side = stem + "_extra_datasets.csv"
    done = set()
    if os.path.exists(side):
        with open(side) as fh:
            done = {r["dataset"] for r in csv.DictReader(fh)}
    new = not os.path.exists(stem + "_extra.csv") or os.path.getsize(stem + "_extra.csv") == 0
    side_new = not os.path.exists(side) or os.path.getsize(side) == 0
    with open(stem + "_extra.csv", "a", newline="", buffering=1) as fc, \
            open(side, "a", newline="", buffering=1) as fd:
        wc = csv.DictWriter(fc, fieldnames=["dataset", "column"] + EXTRA)
        wd = csv.DictWriter(fd, fieldnames=["dataset", "transformed", "secs_match_wt",
                                            "secs_stability_hot"])
        if new:
            wc.writeheader()
        if side_new:
            wd.writeheader()
        for ds in datasets:
            if ds in done:
                continue
            names, rows = _read_fasta(os.path.join(work, ds, "aln.fa"))
            aln = Alignment(names, rows, RB.detect_alphabet(rows))
            stats: Dict[str, object] = {}
            t0 = time.perf_counter()
            # every variant spelled out, so the columns mean the same whatever
            # the library's defaults
            plain = dict(weighted=False, transform=False, gaps=False)
            scores = {"match_wt": reliability.consistency(
                aln, **{**plain, "weighted": True, "transform": True}, mem_gb=mem_gb,
                stats=stats)[0]}
            t1 = time.perf_counter()
            scores["stability_hot"] = reliability.perturbation(aln, hot=True)[0]
            t2 = time.perf_counter()
            scores["match_w"] = reliability.consistency(aln, **{**plain, "weighted": True})[0]
            scores["match_t"] = reliability.consistency(
                aln, **{**plain, "transform": True}, mem_gb=mem_gb)[0]
            scores["match_g"] = reliability.consistency(aln, **{**plain, "gaps": True})[0]
            scores["match_wtg"] = reliability.consistency(
                aln, weighted=True, transform=True, gaps=True, mem_gb=mem_gb)[0]
            wc.writerows({"dataset": ds, "column": c + 1,
                          **{m: RB._r(scores[m][c]) for m in EXTRA}}
                         for c in range(aln.length))
            wd.writerow({"dataset": ds, "transformed": int(bool(stats["transformed"])),
                         "secs_match_wt": round(t1 - t0, 2),
                         "secs_stability_hot": round(t2 - t1, 2)})
            print(f"  [{ds}] rescored ({t2 - t0:.0f}s)", flush=True)


# --------------------------------------------------------------------------- #
# Summary
# --------------------------------------------------------------------------- #

def _load(paths: List[str]) -> List[dict]:
    """The per-column rows, each given a ``set``: the BAliBASE reference set,
    or the simulated sequence type (pooling the simulation grid). Scores added
    by ``rescore`` are joined on from ``<file>_extra.csv``."""
    rows = []
    for p in paths:
        with open(p) as fh:
            part = list(csv.DictReader(fh))
        extra = os.path.splitext(p)[0] + "_extra.csv"
        if os.path.exists(extra):
            with open(extra) as fh:
                more = {(r["dataset"], r["column"]): r for r in csv.DictReader(fh)}
            for r in part:
                got = more.get((r["dataset"], r["column"]), {})
                r.update({m: got.get(m, "") for m in EXTRA})
        rows.extend(part)
    for r in rows:
        r["set"] = r["condition"] if r["source"] == "balibase" else \
            "alisim_" + r["condition"].split("_")[0]
    return rows


def runtimes(paths: List[str]) -> None:
    """Mean seconds per dataset for each method, from the ``_datasets.csv`` and
    ``_extra_datasets.csv`` files."""
    print("\nMean seconds per dataset")
    for p in paths:
        for suffix, methods in (("_datasets.csv", METHODS),
                                ("_extra_datasets.csv", ["match_wt", "stability_hot"])):
            _times(os.path.splitext(p)[0] + suffix, methods)


def _times(side: str, methods: List[str]) -> None:
    if os.path.exists(side):
        with open(side) as fh:
            rs = list(csv.DictReader(fh))
        cells = []
        for m in methods:
            vals = [float(r[f"secs_{m}"]) for r in rs if r.get(f"secs_{m}") not in ("", None)]
            cells.append(f"{m} {np.mean(vals):.1f}" if vals else f"{m} -")
        print(f"  {os.path.basename(side)} ({len(rs)} datasets): " + ", ".join(cells))


def _f(x: str) -> float:
    return float(x) if x not in ("", None) else np.nan


def _bootstrap_auc(groups: Dict[str, Tuple[np.ndarray, np.ndarray]], n: int, rng
                   ) -> Tuple[float, float]:
    """95% interval of the pooled AUC, resampling datasets with replacement."""
    keys = list(groups)
    vals = []
    for _ in range(n):
        pick = rng.choice(len(keys), len(keys), replace=True)
        s = np.concatenate([groups[keys[k]][0] for k in pick])
        y = np.concatenate([groups[keys[k]][1] for k in pick])
        a = evaluate.auc(s, y)
        if a == a:
            vals.append(a)
    return (float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))) if vals \
        else (np.nan, np.nan)


def summarise(rows: List[dict], by: str, n_boot: int, out: Optional[str]) -> None:
    """AUC of each method per group, over the same columns for every method."""
    rng = np.random.default_rng(0)
    groups: Dict[str, List[dict]] = {}
    for r in rows:
        groups.setdefault(r[by], []).append(r)
    table = []
    for key in sorted(groups):
        rs = [r for r in groups[key] if r["eligible"] == "1"]
        single = [r for r in rs if int(r["n_res"]) < 2]
        multi = [r for r in rs if int(r["n_res"]) >= 2]
        have = [m for m in METHODS + EXTRA if any(r.get(m, "") != "" for r in multi)]
        usable = [r for r in multi if all(r[m] != "" for m in have)]
        y = np.array([r["exact"] == "1" for r in usable])
        line = {by: key, "datasets": len({r["dataset"] for r in usable}),
                "columns": len(usable), "correct": round(float(y.mean()), 3) if y.size else "",
                "dropped": len(multi) - len(usable), "single_residue": len(single),
                "single_wrong": sum(r["exact"] == "0" for r in single)}
        for m in METHODS + EXTRA:
            if m not in have:
                line[m] = ""
                continue
            s = np.array([_f(r[m]) for r in usable])
            per = {}
            for r, sv, yv in zip(usable, s, y):
                per.setdefault(r["dataset"], ([], []))
                per[r["dataset"]][0].append(sv)
                per[r["dataset"]][1].append(yv)
            per = {k: (np.array(a), np.array(b)) for k, (a, b) in per.items()}
            a = evaluate.auc(s, y)
            lo, hi = _bootstrap_auc(per, n_boot, rng)
            line[m] = f"{a:.3f} [{lo:.3f}, {hi:.3f}]"
        table.append(line)
    fields = [by, "datasets", "columns", "correct", "dropped", "single_residue",
              "single_wrong"] + METHODS + EXTRA
    print("\nAUC of each score predicting an exactly correct column "
          "(pooled over columns; 95% interval from resampling datasets)")
    keys = [line[by] for line in table]
    width = max([24] + [len(k) + 2 for k in keys])
    print(f"{'':16s}" + "".join(f"{k:>{width}s}" for k in keys))
    for f in fields[1:]:
        print(f"{f:16s}" + "".join(f"{str(line[f]):>{width}s}" for line in table))
    if out:
        with open(out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            w.writerows(table)
        print(f"wrote {out}")


def calibration(rows: List[dict], by: str, bins: int = 10) -> None:
    """Is a column's match probability the fraction of its residue pairs that
    are truly homologous? Columns binned by match probability, weighted by
    their number of residue pairs."""
    groups: Dict[str, List[dict]] = {}
    for r in rows:
        if r["eligible"] == "1" and int(r["n_res"]) >= 2 and r["match"] != "":
            groups.setdefault(r[by], []).append(r)
    print("\nCalibration of the match probability: per bin, the pair-weighted mean "
          "match probability against the fraction of pairs truly homologous")
    for key in sorted(groups):
        p = np.array([_f(r["match"]) for r in groups[key]])
        t = np.array([_f(r["pair_fraction"]) for r in groups[key]])
        n = np.array([int(r["n_res"]) for r in groups[key]])
        w = n * (n - 1) / 2.0
        b = np.minimum(bins - 1, (p * bins).astype(int))
        cells = []
        err = 0.0
        for k in range(bins):
            sel = b == k
            if sel.any():
                mp, mt = np.average(p[sel], weights=w[sel]), np.average(t[sel], weights=w[sel])
                err += w[sel].sum() * abs(mp - mt)
                cells.append(f"{mp:.2f}->{mt:.2f}")
        print(f"  {key}: error {err / w.sum():.3f}; " + "  ".join(cells))


# --------------------------------------------------------------------------- #

def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("balibase", "alisim"):
        p = sub.add_parser(name)
        if name == "balibase":
            p.add_argument("patterns", nargs="+", help="BAliBASE .xml files (globs)")
        else:
            p.add_argument("--seqtype", choices=list(MODELS), required=True)
            p.add_argument("--taxa", type=int, default=16)
            p.add_argument("--length", type=int, default=300, help="root sequence length")
            p.add_argument("--reps", type=int, default=10)
        p.add_argument("--out", required=True)
        p.add_argument("--work", default="compare_work", help="scratch directory")
        p.add_argument("--guidance", help="path to GUIDANCE2's guidance.pl (omit to skip it)")
        p.add_argument("--bootstraps", type=int, default=100, help="GUIDANCE2 bootstraps")
        p.add_argument("--threads", type=int, default=os.cpu_count() or 1)
        p.add_argument("--timeout", type=float, default=7200.0, help="seconds per program run")
    p = sub.add_parser("rescore", help="add the revised CRAIC scores to a run")
    p.add_argument("file", help="a run's per-column CSV")
    p.add_argument("--work", required=True, help="that run's scratch directory")
    p.add_argument("--mem-gb", type=float, default=reliability.TRANSFORM_MEM_GB,
                   help="memory for the consistency transformation (the program's default)")
    p = sub.add_parser("summary")
    p.add_argument("files", nargs="+")
    p.add_argument("--by", default="set",
                   help="group by: set (BAliBASE set, or simulated sequence type), "
                        "condition (each simulation cell), or source")
    p.add_argument("--boot", type=int, default=1000, help="bootstrap replicates")
    p.add_argument("--out", help="write the AUC table as CSV")
    args = ap.parse_args()

    if args.cmd == "rescore":
        rescore(args.file, args.work, args.mem_gb)
        return
    if args.cmd == "summary":
        rows = _load(args.files)
        summarise(rows, args.by, args.boot, args.out)
        calibration(rows, args.by)
        runtimes(args.files)
        return
    os.makedirs(args.work, exist_ok=True)
    args.work = os.path.abspath(args.work)
    if args.cmd == "balibase":
        datasets = balibase_datasets(args.patterns)
    else:
        datasets = alisim_datasets(args.seqtype, args.taxa, args.length, args.reps,
                                   os.path.join(args.work, "alisim"))
    run(datasets, args)


if __name__ == "__main__":
    main()
