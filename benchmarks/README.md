# CRAIC benchmarks

A reproducible validation suite for the two things the paper claims:

1. **Alignment accuracy** — how the built-in ProbCons-style aligner scores
   (sum-of-pairs and total-column) against a known-true alignment, alongside any
   external aligner on your `PATH`.
2. **Reliability & masking** — whether CRAIC's per-column reliability score
   actually flags the mis-aligned columns (ROC AUC), whether masking the flagged
   columns raises mean column accuracy, and whether it improves the recovered
   (neighbour-joining) tree.

Ground truth comes from two sources, scored with the same metrics:

- a **simulation** sweep (sequences evolved down random trees with substitutions
  and indels, so every residue's homology and the true topology are known), and
- **real reference alignments** you supply (BAliBASE, HOMSTRAD, PREFAB, ...).

Because reliability is a *per-column* claim, you need per-column ground truth —
which simulation gives exactly and structural reference sets give for their core
blocks. That is why both arms exist.

## Requirements

- CRAIC installed (`pip install -e .` from the repo root), **with the compiled
  Rust core** for speed: `maturin develop --release`. It runs on the NumPy
  fallback too, just far slower — the sweep below is minutes with Rust, much
  longer without.
- Biopython (already a CRAIC dependency) for reading reference formats and NJ.
- Optional: **MAFFT / MUSCLE / Clustal Omega / PRANK** on your `PATH`. The
  harness auto-detects them (via CRAIC's engine registry) and includes each in
  the comparison — no configuration needed.

## Quick smoke test

```bash
python benchmarks/run_benchmark.py --quick
```

Runs a tiny simulation preset and prints per-run and summary metrics.

## Simulation sweep

```bash
python benchmarks/run_benchmark.py --sim \
    --taxa 8 16 --length 400 --reps 20 \
    --divergence 0.15 0.25 0.40 --indel 1.0 2.0 3.0 \
    --out sim_results.csv
```

- `--divergence` are branch-length upper bounds; larger = more substitutions
  (harder). `~0.15` is high identity, `~0.40` approaches saturation.
- `--indel` is the indel load; larger = more gaps to place.
- `--reps` replicates per condition (use >=20 for stable means).
- `--perturbation` also scores stability (`stab_auc`) alongside the match
  probability (slower; the ensemble re-aligns the sequences sixteen times).
  Masking always uses the match probability.
- `--calibration` checks whether the match probability is calibrated: every
  residue pair an alignment puts in one column is binned by its posterior, and
  each bin's mean posterior is compared with the fraction of its pairs that are
  truly homologous. Pooled per aligner over the alignments made in the run,
  printed, and written to `<out>_calibration.csv`.
- `--tree ml` measures tree error with maximum-likelihood trees (IQ-TREE 2 on
  your `PATH`, JC+G4 — the simulating model) instead of neighbour-joining. Much
  slower; the paper runs it at `--divergence 0.25 0.5`.
- `--engines builtin mafft` restricts any run to the named engines — for
  example to re-run one aligner after a fix without re-running the others.

Each `(condition x replicate x aligner)` becomes one CSV row.

## Real reference benchmarks

Point `--reference` at any set of reference alignment files (any format
Biopython reads: FASTA, Clustal, **MSF**, Stockholm, PHYLIP, NEXUS). The
sequences are un-gapped, re-aligned by each available engine, and scored against
the reference.

```bash
# BAliBASE (protein). Recent releases (R9/R10) embed the reference alignment in
# each .xml (there is no .msf); the harness reads it. Older releases with .msf
# also work -- just point the glob at the .msf files instead.
python benchmarks/run_benchmark.py \
    --reference 'RV100/*.xml' --protein \
    --out balibase_results.csv
```

### Official BAliBASE scoring (bali-score)

The `sp`/`tc` in the CSV above are computed against the *full* reference
alignment. BAliBASE's official accuracy scores are computed over the annotated
**core blocks** only, by its own `bali_score` program. To get those numbers,
have the harness emit each aligner's alignment and score them with the tool.

Install the scorer once (Rust reimplementation; you already have `cargo`):

```bash
cargo install --git https://github.com/robinhundt/bali-score
```

Emit the alignments while you run the benchmark:

```bash
python benchmarks/run_benchmark.py --reference 'RV100/*.xml' --protein \
    --write-alignments aligned_out --out balibase.csv
```

That writes one FASTA per (reference, aligner) into `aligned_out/` (with the
reference sequence names, so `bali-score` matches them) plus a tab-delimited
`bali_manifest.tsv`. Score everything against its reference and save the output:

```bash
python -c "import csv,subprocess; [subprocess.run(['bali-score','-t',t,'-r',r]) for t,r,a in list(csv.reader(open('aligned_out/bali_manifest.tsv'),delimiter=chr(9)))[1:]]" | tee bali_scores.txt
```

(The one-liner is used instead of a shell loop because it handles reference
paths that contain spaces.) `bali-score -t <test.fasta> -r <reference.xml>`
prints the core-block SP and TC for each alignment.

Where to get reference sets:

- **BAliBASE** (structure-anchored protein reference alignments) —
  https://www.lbgi.fr/balibase/ . Use the `.msf` reference alignments; add
  `--protein`.
- **HOMSTRAD** — https://mizuguchilab.org/homstrad/ .
- **PREFAB**, **OXBench**, **SABmark** are also usable — anything that ships a
  reference MSA per family.

For nucleotide reference data, drop `--protein` (the default alphabet is DNA).

The `--write-alignments DIR` flag (reference mode) additionally writes each
aligner's alignment to `DIR/` for official `bali_score` scoring (see above).

## Comparing masking methods (`--masking`)

CRAIC's model-based reliability can be compared head-to-head against the
model-free trimmers it now also implements (trimAl-, Gblocks-, MSA_trimmer-style)
on data with a known-true alignment. For each family it aligns the sequences and
asks, for every method: how well does it tell the correct columns from the
mis-aligned ones?

```bash
python benchmarks/run_benchmark.py --reference 'RV100/*.xml' --protein \
    --masking --max-mem-gb 10 --out masking.csv
# or on simulated data:
python benchmarks/run_benchmark.py --sim --masking --reps 20 --out masking_sim.csv
```

Per method it reports **AUC** (how well a per-column score ranks correct columns
above wrong ones; score-based methods only), fraction of columns **kept**,
**acc_kept** (accuracy of the retained columns), and **precision/recall** of the
kept-vs-correct decision. On a BAliBASE family this looks like:

| method | AUC | kept | acc_kept | precision |
|---|---|---|---|---|
| CRAIC match probability | **0.93** | 0.88 | 0.94 | 0.90 |
| gap (MSA_trimmer) | 0.67 | 0.96 | 0.90 | 0.85 |
| similarity (trimAl) | 0.75 | 0.41 | 0.96 | 0.95 |
| trimAl gappyout | – | 0.91 | 0.92 | 0.87 |
| trimAl strict | – | 0.52 | 0.97 | 0.95 |
| Gblocks | – | 0.21 | 1.00 | 1.00 |

The model-based reliability distinguishes correct from incorrect columns best
(highest AUC); the rule-based trimmers (Gblocks, trimAl strict) are very
conservative — near-perfect precision but they discard most columns. These are
faithful reimplementations of the published *algorithms* (`craic.ambiguity.trimming`);
for authoritative numbers run the original trimAl / Gblocks.

## Trees on BAliBASE (`bali_trees.py`)

The paper's figure 2 asks whether masking changes trees on real alignments.
BAliBASE has no true tree, so `bali_trees.py` compares each tree with the tree
from the family's reference alignment. It aligns every RV11 and RV12 family
once, applies each mask to that alignment (nothing is re-aligned) and builds
IQ-TREE 2 or 3 trees (LG+G4, `iqtree2` or `iqtree3` on your `PATH`):

```bash
python benchmarks/bali_trees.py path/to/bb3_release mafft --out bali_trees_mafft.csv
python benchmarks/bali_trees.py path/to/bb3_release builtin --out bali_trees_builtin.csv
```

It resumes if stopped. The columns are described in
[results/README.md](results/README.md). `figure2.py` then draws the figure
and prints its statistics (it needs matplotlib and scipy):

```bash
python benchmarks/figure2.py bali_trees_mafft.csv --out figure2.png   # or .svg / .pdf
```

## The built-in aligner (`tune_aligner.py`)

How the built-in aligner of 0.5.18 was chosen and tested. `tune_aligner.py`
aligns every family of a set with named configurations (the aligner of 0.5.17,
the three levels of 0.5.18, three options tried at the *max* level, and the
external programs) and scores each alignment against the reference. The
results are `results/aligner_tuning.csv`; the configurations are listed at the
top of the script.

The choice was made on development sets only: SABRE and OXBench from
[drive5's benchmark collection](https://www.drive5.com/bench/) (unpacked as
`bench1.0`), and AliSim replicates 10 to 12 of the grid used by
`compare_scores.py`. BAliBASE and AliSim replicates 0 to 9, which are the
datasets of the paper's Table 1, were run only afterwards. To make the AliSim
replicates (needs `iqtree3`; replicates 0 to 9 come out identical to
those `compare_scores.py` made):

```bash
python -c "import os, sys; sys.path.insert(0, 'benchmarks'); import compare_scores as C
for t in ('aa', 'nuc'): list(C.alisim_datasets(t, 16, 300, 13, os.path.abspath('alisim_' + t)))"
```

Then, with `L="0.5.17-min 0.5.17-med 0.5.17-max min med max"` and
`X="max-no-pairwise max-weights max-more-work"`:

```bash
python benchmarks/tune_aligner.py reference bench1.0/sabre/ref --set-name sabre \
    --configs $L $X -o aligner_tuning.csv
python benchmarks/tune_aligner.py reference bench1.0/ox/ref --set-name oxbench --max-seqs 25 \
    --configs $L $X -o aligner_tuning.csv
python benchmarks/tune_aligner.py simulated alisim_aa --set-name alisim-protein-dev \
    --only 'rep1[0-2]$' --configs $L $X -o aligner_tuning.csv
python benchmarks/tune_aligner.py simulated alisim_nuc --seqtype dna --set-name alisim-dna-dev \
    --only 'rep1[0-2]$' --configs $L $X -o aligner_tuning.csv
# held out
python benchmarks/tune_aligner.py balibase bb3_release --bali-score ./bali_score \
    --set-name balibase --configs $L -o aligner_tuning.csv
python benchmarks/tune_aligner.py simulated alisim_aa --set-name alisim-protein \
    --only 'rep[0-9]$' --configs $L mafft muscle probcons clustalo -o aligner_tuning.csv
python benchmarks/tune_aligner.py simulated alisim_nuc --seqtype dna --set-name alisim-dna \
    --only 'rep[0-9]$' --configs $L mafft muscle clustalo -o aligner_tuning.csv
```

A rerun skips the rows already in the output, so an interrupted run can be
restarted with the same command.

## Five reliability scores on the same alignments (`compare_scores.py`)

The paper's Table 1 asks how CRAIC's two scores compare with the published
column-reliability methods. `compare_scores.py` aligns each dataset once with
MAFFT (`--auto`) and scores every column of that one alignment with all five:

| method | what it is | how it is run |
|---|---|---|
| match probability | CRAIC: mean pair-HMM posterior of the column's residue pairs | `reliability.consistency` |
| stability | CRAIC: share of a residue's column partners kept across 16 re-alignments | `reliability.perturbation` |
| TCS | T-Coffee's transitive consistency score (Chang et al. 2014) | `t_coffee -evaluate -output score_ascii` |
| ZORRO | pair-HMM column confidence (Wu et al. 2012) | `zorro`, all pairs, weighted |
| GUIDANCE2 | residue-pair column score over 100 MAFFT bootstraps (Sela et al. 2015) | `guidance.pl --msaFile … --msaProgram MAFFT` |

A column is correct when it reproduces one reference column exactly
(`craic.evaluate.col_exact`): every residue the reference puts there, and none
it does not. On BAliBASE only columns with at least one residue from a core
block count (BAliBASE marks them in each XML's `coreblock` column score);
simulated alignments are known everywhere. The AUCs are computed over the
eligible columns with at least two residues that every method scored, so all
five are judged on the same columns. Single-residue columns assert no homology
and no method scores them; the summary reports how many there are and how many
are wrong.

```bash
python benchmarks/compare_scores.py balibase 'bb3_release/RV11/*.xml' 'bb3_release/RV12/*.xml' \
    --out scores_balibase.csv --guidance /path/to/guidance.v2.02/www/Guidance/guidance.pl
python benchmarks/compare_scores.py alisim --seqtype aa  --out scores_alisim_aa.csv  --guidance …
python benchmarks/compare_scores.py alisim --seqtype nuc --out scores_alisim_nuc.csv --guidance …
python benchmarks/compare_scores.py summary scores_*.csv            # Table 1
python benchmarks/compare_scores.py summary scores_alisim_*.csv --by condition
```

The simulations use AliSim (IQ-TREE 3, `iqtree3` on the `PATH`): 16 sequences
on random Yule trees, root length 300, LG+G4 for protein and HKY+G4 for DNA,
over mean branch lengths 0.05, 0.1 and 0.2, indel rates 0.03 and 0.1 (relative
to substitution) and two indel-length distributions — geometric with mean 2,
and a power law with exponent 1.7 up to 50 — with ten replicates of each.

Each run writes one row per column, and one row per dataset (size, SP, TC and
seconds per method) to `<out>_datasets.csv`, and resumes where it stopped. The
summary gives, per set, the AUC of each method with a 95% interval from
resampling datasets, the calibration of the match probability (columns binned
by their match probability, against the fraction of their residue pairs truly
homologous, weighted by pairs), and the mean run time of each method.

The `match` and `stability` columns are CRAIC's scores as first submitted. The
scores as revised after review are added afterwards, from the saved alignments,
by `rescore` — only CRAIC's columns are recomputed, on exactly the alignments the
other methods scored:

```bash
python benchmarks/compare_scores.py rescore scores_balibase.csv --work compare_work
```

It writes `<out>_extra.csv`, which `summary` joins on: `match_w` (pair weights
only), `match_t` (consistency-transformed posteriors only), `match_wt` (both, the
program's default) and `stability_hot` (with heads-or-tails replicates, the
default), and `<out>_extra_datasets.csv` with their run times and whether the
transformation fitted in memory.

GUIDANCE2 v2.02 needs one fix to score a nucleotide alignment it is given: it
lower-cases a user-supplied MAFFT nucleotide alignment (line 481 of
`guidance.pl`) but upper-cases its own bootstrap MAFFT alignments, so its
`msa_set_score` step rejects every nucleotide run with "Sequence mismatch". The
results here use a copy with that one call changed to `convert_fs_to_upper_case`.
GUIDANCE2 also needs BioPerl's `Bio::Perl`, which now ships separately as
`Bio-Procedural` on CPAN.

## Output

A CSV with one row per run and a printed summary of means per aligner. Columns:

| column | meaning |
|---|---|
| `sp`, `tc` | sum-of-pairs / total-column accuracy vs the true (or reference) alignment |
| `score_scope` | `core` if the reference marked core blocks (by case) and SP/TC were restricted to them, else `all-columns` |
| `match_auc` | ROC AUC of the per-column match probability predicting which columns are actually correct (0.5 = chance). Called `rel_auc` before 0.5.16 |
| `stab_auc` | the same for stability (with `--perturbation`) |
| `pos_rate` | fraction of scorable columns that are actually correct — the AUC's positive rate |
| `acc_all`, `acc_retained` | mean per-column accuracy over all columns vs. those kept at the reliability threshold |
| `acc_retained_random` | the same, for a mask removing the same *number* of columns at random (mean of 200 draws) |
| `acc_retained_gap` | the same, for a gap-fraction mask removing the same number of columns |
| `mask_z` | (`acc_retained` − `acc_retained_random`) in units of the random-mask standard deviation |
| `n_masked`, `n_cols` | columns dropped by the mask, and total |
| `rf_full`, `rf_masked` | normalised Robinson-Foulds distance of the tree (NJ, or ML with `--tree ml`) to the true topology, before / after masking columns (simulation only) |
| `rf_resid` | the same, with every residue scoring below the threshold masked as missing data and all columns kept |
| `rf_resid_matched` | the same, masking the lowest-scoring residues — exactly as many as the column mask removed |
| `rf_resid_random` | the same, masking that many residues at random (mean of 20 draws for NJ, 5 for ML) |
| `n_res`, `n_res_colmask`, `n_res_resid` | residues in the alignment, removed by the column mask, and masked by the threshold residue mask |

**A score works** if its AUC (`match_auc`, `stab_auc`) is above 0.5.

**Masking helps** if `acc_retained > acc_retained_random` (equivalently `mask_z`
is comfortably positive) and, for the claim to be worth the compute, if
`acc_retained > acc_retained_gap`. It is **not** enough that
`acc_retained > acc_all`: that inequality holds for any score correlated with
column difficulty — including raw gap fraction, including column entropy — simply
because masking removes the hard columns. v0.1 of this script reported that
comparison as the result, which was circular; the random and gap-matched controls
exist to replace it. `rf_masked <= rf_full` remains the downstream test.

**A note on SP and TC.** Published BAliBASE SP/TC figures are computed over the
reference's **core blocks** by the official `bali_score`. The figures this script
produces are restricted to core blocks only when the reference file marks them by
case (`score_scope = core`); otherwise they are full-column scores and are *not*
comparable with any published table. For citable BAliBASE numbers use
`--write-alignments` and the `bali-score` route described above.

Expect the reliability signal to be strongest at intermediate divergence — where
there is real, recoverable error to find. On near-perfect alignments there is
little to flag; near saturation, almost everything is uncertain.

**A note on the simulator.** Its default model — JC69, uniform rates, geometric
indel lengths — is close to what CRAIC's pair-HMM assumes, so CRAIC's inference
model is nearly well-specified on this data while MAFFT and MUSCLE carry
empirical parameters tuned for real sequences. Use `--rate-alpha` (gamma
among-site rate variation) and `--indel-zipf` (heavy-tailed indel lengths) to
break that correspondence, and report both runs.

## What we saw in a small demo run (NumPy fallback, few replicates)

Indicative only — run the full sweep on your machine for paper-grade numbers:

- Aligner: mean SP ~ 0.93, TC ~ 0.77 at intermediate divergence.
- Reliability AUC ~ 0.66-0.85 (predicting mis-aligned columns).
- Masking raised mean column accuracy above a matched random mask in every
  replicate (that is the comparison that counts; see above).
- On a hard, scrambled replicate (SP ~ 0.60) masking the flagged columns took
  the NJ tree from `RF = 0.2` to `RF = 0.0` — i.e. it recovered the true
  topology the raw alignment had lost.

## Notes

- Runtime is dominated by CRAIC's all-pairs posteriors; the Rust core makes the
  sweep practical. Start with `--quick`, then scale `--reps`, `--taxa`,
  `--length`.
- Results are seeded (`seed = replicate index`), so runs are reproducible.
- The simulator is deliberately simple (JC69 + geometric indels). It is a clean
  test of the *reliability* claim, not a model of real protein evolution — which
  is what the reference-benchmark arm is for.
