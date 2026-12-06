#!/usr/bin/env python3
"""How the built-in aligner of 0.5.18 was chosen, and how it was tested.

Aligns every family of one benchmark set with one or more configurations of the
built-in engine, or with an external engine, and scores each alignment against
the set's reference. One row per family and configuration goes to a CSV; a rerun
resumes where it stopped.

    python benchmarks/tune_aligner.py SET PATH --configs 0.5.17-max max -o out.csv

SET says how PATH is read and scored:

    balibase    a BAliBASE 3 ``bb3_release`` folder: the RV11 and RV12 ``.xml``
                references, scored over core blocks by the official
                ``bali_score`` (``--bali-score``; score_balibase.py says how to
                build it). BB12037 is left out, as in the other BAliBASE tables.
    reference   a folder of reference alignments in FASTA, such as SABRE's or
                OXBench's ``ref`` folder in drive5's benchmark collection
                (https://www.drive5.com/bench/): scored over the residues
                written in upper case, as qscore scores them.
    simulated   a folder of AliSim true alignments (``*.fa``, as
                compare_scores.py writes them): scored over all columns.

The values of 0.5.18 were chosen on development sets only: SABRE, OXBench
families of up to 25 sequences (``--max-seqs 25``) and AliSim replicates 10 to 12
(``--only 'rep1[0-2]$'``). BAliBASE and AliSim replicates 0 to 9, the sets of the
five-method comparison, were run once the choice was made. The results are in
``results/aligner_tuning.csv``.
"""
from __future__ import annotations

import argparse
import csv
import glob
import os
import re
import sys
import tempfile
import time
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

#: Settings of the built-in engine, as progressive.align() arguments, or the key
#: of an external engine.
CONFIGS = {
    # the aligner of 0.5.17, reproduced exactly
    "0.5.17-min": dict(effort="min", gaps="estimate", long_gaps=False, pairwise=False),
    "0.5.17-med": dict(effort="med", gaps="estimate", long_gaps=False, pairwise=False),
    "0.5.17-max": dict(effort="max", gaps="estimate", long_gaps=False, pairwise=False),
    # the levels of 0.5.18, as shipped
    "min": dict(effort="min"),
    "med": dict(effort="med"),
    "max": dict(effort="max"),
    # tried at the max level and left out, or left as a setting that is off
    "max-no-pairwise": dict(effort="max", pairwise=False),
    "max-weights": dict(effort="max", pairwise=False, weights=True),
    "max-more-work": dict(effort="max", pairwise=False, refine_iters=100, consistency_iters=3),
    # external programs, through CRAIC's engine wrappers
    "mafft": "mafft",
    "muscle": "muscle",
    "probcons": "probcons",
    "clustalo": "clustalo",
}

SKIP = {"BB12037"}      # too large for the memory budget; left out of every BAliBASE table
FIELDS = ["set", "dataset", "config", "n_seqs", "length", "seconds", "sp", "tc"]


# --------------------------------------------------------------------------- #
def _fasta(path):
    ids, rows = [], []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            ids.append(line[1:].split()[0])
            rows.append("")
        elif ids:
            rows[-1] += line.strip()
    return ids, rows


def _drop_empty_columns(rows):
    keep = [c for c in range(len(rows[0])) if any(r[c] not in "-." for r in rows)]
    return ["".join(r[c] for c in keep) for r in rows]


def datasets(kind, path, seqtype):
    """Yield (name, seqtype, ids, unaligned sequences, truth). The truth is the
    reference .xml for BAliBASE and the reference rows otherwise."""
    if kind == "balibase":
        import run_benchmark as RB
        for xml in sorted(glob.glob(f"{path}/RV11/*.xml") + glob.glob(f"{path}/RV12/*.xml")):
            name = os.path.basename(xml)[:-4]
            if name in SKIP:
                continue
            ids, rows, _core = RB._read_balibase_xml(xml)
            yield name, "protein", ids, [r.replace("-", "") for r in rows], xml
    elif kind == "reference":
        for ref in sorted(glob.glob(f"{path}/*")):
            ids, rows = _fasta(ref)
            rows = [r.replace(".", "-") for r in rows]
            yield os.path.basename(ref), seqtype, ids, [r.replace("-", "") for r in rows], rows
    elif kind == "simulated":
        for ref in sorted(glob.glob(f"{path}/*.fa")):
            if ref.endswith(".unaligned.fa"):
                continue
            ids, rows = _fasta(ref)
            rows = _drop_empty_columns(rows)
            if min(len(r.replace("-", "")) for r in rows) < 10:
                continue            # as compare_scores.py does
            yield os.path.basename(ref)[:-3], seqtype, ids, [r.replace("-", "") for r in rows], rows


# --------------------------------------------------------------------------- #
def _columns(rows):
    """For each column, the (sequence, residue number, upper case?) it holds."""
    pos = [0] * len(rows)
    out = []
    for c in range(len(rows[0])):
        col = []
        for s, r in enumerate(rows):
            if r[c] != "-":
                col.append((s, pos[s], r[c].isupper()))
                pos[s] += 1
        out.append(col)
    return out


def _pairs(residues):
    return {a + b for k, a in enumerate(residues) for b in residues[k + 1:]}


def sp_tc(true_rows, test_rows, upper_only):
    """Sum-of-pairs over the reference's residue pairs and total-column over its
    columns. With upper_only, as qscore scores core regions, SP counts only
    residues in upper case and TC only columns entirely in upper case."""
    ref_pairs, ref_cols = set(), []
    for col in _columns(true_rows):
        ref_pairs |= _pairs([(s, i) for s, i, up in col if up or not upper_only])
        if len(col) >= 2 and (not upper_only or all(up for _, _, up in col)):
            ref_cols.append(frozenset((s, i) for s, i, _ in col))
    test_cols = [[(s, i) for s, i, _ in col] for col in _columns(test_rows)]
    test_pairs = set().union(*(_pairs(col) for col in test_cols))
    test_set = {frozenset(col) for col in test_cols}
    sp = len(ref_pairs & test_pairs) / len(ref_pairs) if ref_pairs else float("nan")
    tc = sum(c in test_set for c in ref_cols) / len(ref_cols) if ref_cols else float("nan")
    return sp, tc


def bali_score(scorer, xml, ids, rows):
    import score_balibase as SB
    with tempfile.NamedTemporaryFile("w", suffix=".fasta", delete=False) as tmp:
        for i, r in zip(ids, rows):
            tmp.write(f">{i}\n{r}\n")
    try:
        sp, tc, _err = SB.score_one(scorer, xml, tmp.name)
    finally:
        os.unlink(tmp.name)
    return sp, tc


# --------------------------------------------------------------------------- #
def run_one(job):
    set_name, kind, config, name, seqtype, ids, seqs, truth, scorer = job
    from craic import accel, engines, progressive
    from craic.domain import Alphabet
    accel.WORKERS = 1                       # the pool runs one family per process
    alphabet = Alphabet.PROTEIN if seqtype == "protein" else Alphabet.DNA
    safe = [f"s{i:04d}" for i in range(len(ids))]   # names every program keeps intact
    records = list(zip(safe, seqs))
    setting = CONFIGS[config]
    row = {"set": set_name, "dataset": name, "config": config, "n_seqs": len(ids),
           "length": max(map(len, seqs)), "seconds": "", "sp": "", "tc": ""}
    t0 = time.time()
    try:
        if isinstance(setting, str):
            aln = engines.get_engine(setting).align(records, alphabet)
        else:
            aln = progressive.align(records, alphabet, **setting)
    except Exception as exc:                # noqa: BLE001 - recorded, not fatal
        print(f"  {name} {config}: {type(exc).__name__}: {exc}", flush=True)
        return row
    row["seconds"] = f"{time.time() - t0:.2f}"
    by_name = dict(zip(aln.ids, aln.rows))
    rows = [by_name[s] for s in safe]
    if kind == "balibase":
        sp, tc = bali_score(scorer, truth, ids, rows)
    else:
        sp, tc = sp_tc(truth, rows, upper_only=(kind == "reference"))
    row["sp"] = "" if sp is None else f"{sp:.4f}"
    row["tc"] = "" if tc is None else f"{tc:.4f}"
    return row


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("kind", choices=["balibase", "reference", "simulated"])
    ap.add_argument("path", help="the folder holding the set")
    ap.add_argument("--configs", nargs="+", required=True, choices=sorted(CONFIGS))
    ap.add_argument("--set-name", help="label for the set column (default: the folder name)")
    ap.add_argument("--seqtype", choices=["protein", "dna"], default="protein",
                    help="for reference and simulated sets (default protein)")
    ap.add_argument("--only", help="regular expression the dataset name must match")
    ap.add_argument("--max-seqs", type=int, default=0, help="skip larger families")
    ap.add_argument("--bali-score", help="the official BAliBASE scorer (balibase sets)")
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("-o", "--out", default="aligner_tuning.csv")
    args = ap.parse_args(argv)
    if args.kind == "balibase" and not args.bali_score:
        ap.error("balibase sets need --bali-score")
    set_name = args.set_name or os.path.basename(os.path.normpath(args.path))

    done = set()
    if os.path.exists(args.out):
        done = {(r["set"], r["dataset"], r["config"]) for r in csv.DictReader(open(args.out))}
    jobs = []
    for name, seqtype, ids, seqs, truth in datasets(args.kind, args.path, args.seqtype):
        if (args.only and not re.search(args.only, name)) or (args.max_seqs and len(ids) > args.max_seqs):
            continue
        for config in args.configs:
            if (set_name, name, config) not in done:
                jobs.append((set_name, args.kind, config, name, seqtype, ids, seqs, truth,
                             args.bali_score))
    jobs.sort(key=lambda j: -(len(j[6]) * max(map(len, j[6]))) ** 2)   # largest first

    new = not os.path.exists(args.out)
    with open(args.out, "a", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS)
        if new:
            writer.writeheader()
        with Pool(args.procs) as pool:
            for row in pool.imap_unordered(run_one, jobs):
                writer.writerow(row)
                fh.flush()
    print(f"{set_name}: {len(jobs)} alignments -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
