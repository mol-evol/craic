# Benchmark results

The raw output behind [docs/validation.md](../../docs/validation.md), so the
tables there can be checked without re-running anything. The commands that
produced them are given at the foot of that page.

Used by `validation.md` and the paper:

| file | what it is |
|---|---|
| `scores_balibase.csv`, `scores_alisim_aa.csv`, `scores_alisim_nuc.csv` | the five-method comparison (`compare_scores.py`, 0.5.17): one row per column of one MAFFT alignment per dataset — BAliBASE RV11 and RV12, and protein and DNA simulated with AliSim — with whether the column reproduces a reference column exactly, whether it is in a core block, and the match probability and stability as submitted, TCS, ZORRO and GUIDANCE2 |
| `*_extra.csv` | the same columns' revised CRAIC scores, added by `compare_scores.py rescore` from the saved alignments: match probability with pair weights, with consistency-transformed posteriors, scoring residues opposite gaps (the 0.5.17 default), and combinations, and stability with heads-or-tails replicates |
| `*_datasets.csv`, `*_extra_datasets.csv` | one row per dataset: size, SP and TC of the MAFFT alignment, and seconds per method |
| `auc_table1.csv` | the paper's Table 1: AUC of each score per set, with 95% intervals from resampling datasets, as `compare_scores.py summary` prints it |
| `auc_alisim_conditions.csv` | the same for each simulation condition (sequence type × divergence × indel rate × indel-length distribution, ten replicates each) |
| `balibase_official.csv` | official `bali_score` SP and TC over the reference core blocks, seven aligners — the figures comparable with published BAliBASE tables. The PRANK rows are the 0.5.10 re-run with PRANK's own default gap costs (RV11 and RV12 only); the ClustalW rows were added in 0.5.10 with `--engines clustalw` |
| `balibase.csv` | the harness's own per-family output: all-column SP and TC, the per-column reliability AUC, and the masking controls (kept / matched-random / gap-fraction, with a z score). Its four PRANK rows are superseded by `prank_percol.csv`; the ClustalW rows (RV11 and RV12) were added in 0.5.10 |
| `prank_percol.csv` | the same per-family output for PRANK, from the 0.5.10 re-run |
| `simulation.csv` | the 360-dataset simulation sweep, five aligners (ClustalW added in 0.5.10): same metrics plus Robinson–Foulds distance of the neighbour-joining tree, full alignment versus masked. Made with the consistency score alone and the built-in engine at `--effort med`; the command is at the foot of `validation.md` |
| `residue_masking_nj.csv` | the 360-dataset simulation sweep for the built-in engine, with tree error (neighbour-joining) when the reliability score masks columns and when it masks residues: below the threshold, the same number as the column mask, and that many at random |
| `residue_masking_ml.csv` | the same comparison with IQ-TREE maximum-likelihood trees (JC+G4), divergence 0.25 and 0.5 — what `--tree ml` produces, with only the tree columns kept |
| `bali_trees_mafft.csv` | the paper's figure 2, from `benchmarks/bali_trees.py` (re-run for 0.5.17 with IQ-TREE 3.1.4 and the revised match probability): BAliBASE RV11 and RV12, one MAFFT alignment per family, trees (LG+G4) before and after each mask. Normalised Robinson–Foulds distance (`rf_`) and matching split distance of Lin, Rajan & Moret (2012) (`msd_`, leaves moved, not normalised) to the tree of the reference alignment (`_ref`) and to the tree of the unmasked alignment (`_full`), for reliability columns (`col`), the matched lowest-scoring residues (`resm`), residues below 0.5 (`resb`), trimAl gappyout (`gappy`), and random columns and residues (`rcol`, `rres`, mean of three draws). Blank where a mask left too little for a tree |
| `bali_trees_builtin.csv` | the same with CRAIC's built-in aligner |
| `aligner_tuning.csv` | how the built-in aligner of 0.5.18 was chosen and tested (`tune_aligner.py`): SP and TC for each family and configuration — the aligner of 0.5.17 and of 0.5.18 at each compute level, three options tried at the *max* level, and MAFFT, MUSCLE, ProbCons and Clustal Omega on the AliSim sets. Development sets: SABRE, OXBench families of up to 25 sequences, AliSim replicates 10–12. Held out: BAliBASE RV11 and RV12 (official `bali_score`, core blocks) and AliSim replicates 0–9. `seconds` is wall-clock time for one alignment on one core |

Earlier runs, kept for the record:

| file | what it is |
|---|---|
| `balibase_coreblock.csv`, `balibase_allcolumn.csv` | the 0.5.0 BAliBASE run: four aligners, 181 families |
| `prank_sim.csv` | PRANK on the simulation sweep, made by 0.5.9 with the wrong gap extension (0.5; PRANK's DNA default is 0.75). Not used anywhere |

Environment for `aligner_tuning.csv` (0.5.18): the same programs and versions as
below, drive5's bench1.0 collection, IQ-TREE 3.1.4 for AliSim.

Environment for the 0.5.17 files: MAFFT 7.505, T-Coffee 12.00.7fb08c2 (TCS),
ZORRO 2011.12.01 with FastTree, GUIDANCE2 v2.02 (with the one-line nucleotide fix
described in the benchmark README), IQ-TREE 3.1.4 (AliSim and the figure 2 trees).

Environment for the earlier files: MAFFT 7.505, MUSCLE 5.1 (the Debian 5.1.0 package, whose binary
reports itself as 5.2), Clustal Omega 1.2.4, ProbCons 1.12, PRANK v.170427,
ClustalW 2.1, IQ-TREE 2.0.7, BAliBASE 3.0, CRAIC with the compiled Rust core.

The built-in engine's rows in `balibase.csv` (RV11 and RV12), `balibase_official.csv`,
`simulation.csv` and `residue_masking_nj.csv` are the 0.5.11 re-run with the exact
consistency transformation (see the note on `validation.md`); the other aligners'
rows are unchanged. `residue_masking_ml.csv` is from 0.5.10 and has not been re-run.

Two scope notes that matter for reading these numbers:

* The `rel_auc` column is the **consistency** score alone, which 0.5.16 renamed
  the match probability (and its column `match_auc`). The runs were made
  without `--perturbation`, which is roughly an order of magnitude more
  expensive. The combined score the interface showed by default before 0.5.16
  averaged in the perturbation ensemble; it has since been removed.
* Larger BAliBASE families exceed the compute budget — the consistency analysis
  is cubic in the number of sequences — and families that any aligner failed to
  complete are excluded from **every** aligner's mean, so the comparison stays
  like for like.
