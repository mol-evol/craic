# Concepts & methods

The short version. For the complete specification — the pair-HMM's parameters,
how they are estimated, the decoding criterion, the ensemble design and the
complexity of each step — see **[Methods in full](methods.md)**.

## The pair-HMM core

Everything CRAIC knows about alignment uncertainty comes from one primitive: the **posterior
match probabilities** of a three-state pair-HMM (match / insert / delete, affine gaps),
computed by forward–backward in log space — the ProbCons idea. For two sequences it yields a
matrix `P[i, j] = P(residue i of A is homologous to residue j of B)`.

That single matrix powers:

- the **posterior explorer** (it renders `P` directly),
- the **match probability** (the average `P` over the residue pairs a column asserts,
  with a residue opposite a gap counting the probability that it has no partner there),
- the built-in **maximum-expected-accuracy** aligner (it decodes `P` for the alignment that
  maximises the expected number of correctly-aligned residue pairs).

The core is implemented in **Rust** (`src/lib.rs`, via PyO3) and is biology-agnostic: it takes
integer-encoded sequences plus an emission model and returns the matrix. A **NumPy** mirror in
`craic/accel.py` reproduces it line for line, and the test-suite cross-validates the two to
~1e-9. If the Rust core isn't compiled, CRAIC simply uses the mirror.

### Emission models

The emission model (built in Python, not Rust) supplies the joint match probabilities and
background frequencies. Protein uses **BLOSUM45** converted to a proper joint via Robinson
background frequencies; nucleotides use an identity-driven model. An unknown residue maps to a
neutral wildcard, contributing no spurious homology signal.

## Reliability: two signals

- **Match probability** (in the spirit of T-Coffee's TCS and ZORRO; called *consistency* in
  the code): for each column, the mean pair-HMM posterior probability that the residues it
  groups together are homologous. High = the unaligned-sequence evidence supports the column.
- **Stability** (a probe in the spirit of GUIDANCE, but not equivalent to it — 16 replicates
  of CRAIC's own engine, not ~100 of the aligner that built the alignment; called
  *perturbation* in the code): re-align the same sequences across an ensemble of bootstrapped
  guide trees — guide-tree uncertainty is a dominant source of alignment error — and gap
  settings around the estimated ones, and measure what fraction of each residue's asserted
  homologies survive. A residue with no asserted partners is left undefined, not scored a free 1.

Both live in `[0, 1]`, per column and per residue. They are kept apart rather than averaged: a
column can be well supported but unstable, or stable but poorly supported, and an average hides
which. The mask is just a threshold on one of them.

## Disagreement

Run several aligners, project them onto a reference's coordinates, and for each column measure
how often its homology assertions are reproduced by the other alignments. Columns every method
agrees on are trustworthy; the rest are flagged.

## The built-in progressive aligner

A dependency-free aligner that is *always* available, built entirely on the
pair-HMM posterior. It reads the divergence and gap rates off a quick pilot
alignment, computes every pairwise posterior, applies the **ProbCons consistency
transformation** (re-estimating each posterior using every third sequence),
builds its **guide tree from the posteriors themselves** (a far better signal
than k-mer overlap), and aligns progressively by **pure maximum-expected-accuracy**
decoding, so gap placement falls out of the model rather than from tuned
penalties.

The pair-HMM has two kinds of gap, short and long, as ProbCons's does: one
affine gap cost has to choose between making long gaps too expensive and short
ones too cheap. The gap probabilities were trained for accuracy on reference
alignments (SABRE and OXBench proteins, and simulated DNA) that are not used to
test the aligner. For closely related proteins the pilot alignment is reliable,
and the gap-open probability it estimates is trusted instead; for distant
families, where the pilot is mostly noise, the trained value is used. The
setting **Gap model: estimated** gives the aligner of CRAIC 0.5.17, which
estimated everything from the pilot and had one kind of gap.

A **compute level** trades speed for accuracy: *min* streams plain decoding
(scales to large alignments), *med* (default) adds the consistency
transformation and posterior guide tree, and *max* also runs iterative refinement
and gives each pair of sequences its own parameters, from its own identity and
gaps in the pilot (for protein, also its own matrix, unless you choose one). For large families, where holding every pairwise posterior in
memory would be prohibitive, it automatically **streams**, computing each
posterior on demand and discarding it so that peak memory is a single matrix,
and trades the consistency transformation for scale. On BAliBASE the *max* level
scores as ProbCons does ([Validation](validation.md#the-built-in-aligner)).

## Other reliability signals

Alongside its model-based reliability, CRAIC also implements the common model-free
column trimmers as complementary signals: gap-fraction (MSA_trimmer-style),
trimAl-style gap and similarity scores with `gappyout` automatic trimming, and
Gblocks-style conserved blocks -- plus EvalMSA / OD-seq-style per-sequence outlier
detection. These are faithful reimplementations of the published algorithms
(`craic.ambiguity.trimming`); on benchmarks the pair-HMM posterior reliability
distinguishes mis-aligned columns better than the model-free methods, but the
latter are fast, familiar, and always available.

## Codon-aware alignment

For protein-coding nucleotides, CRAIC translates → aligns the amino acids → back-translates, so
gaps land on codon boundaries and the reading frame is preserved (assumes frame 0 and intact
frames; partial-gap codons are surfaced as `X`).

## Method lineage

The ideas build on ProbCons (posterior decoding), T-Coffee/TCS and ZORRO (consistency),
GUIDANCE (perturbation via guide-tree bootstrapping), PRANK (phylogeny-aware gaps), and MACSE (codon-aware
alignment). CRAIC's contribution is to put these uncertainty signals *in front of the user,
interactively*, in one viewer.
