# Ambiguity tools

CRAIC's reason for existing: four complementary, evidence-based views of where an alignment is
trustworthy and where it is guessing.

## 1 · Reliability overlay + live masking

Every column and residue gets two scores, shown side by side rather than averaged:

- **Match probability** — the pair-HMM posterior probability that the residues a column groups
  together really are homologous. Quick to compute.
- **Stability** — how many of a residue's asserted homologies survive re-alignment under other
  guide trees and gap settings around the estimated ones. It re-aligns the sequences sixteen
  times, so it is computed only when you ask for it, with a progress window showing the time
  left; if it will take more than two minutes CRAIC asks first.

Choose either from the **Track** dropdown to see it per column, or from the **Colour** dropdown
to shade each residue by its own score. **View ▸ Colour whole columns** shades every residue by
its column's score instead. The **Mask** slider previews a column mask on the active track.
To keep the columns and drop only the unreliable residues in them, use **Mask
residues below the threshold** (Edit ▸ Edit alignment), which uses the score the residues are
coloured by — see
[residue masks](figures-and-curation.md#masking-residues-instead-of-columns).

## 2 · Multi-aligner disagreement map

Choose **Aligner agreement** from the **Track** dropdown to run several engines (or gap regimes of the built-in
aligner) and colour each column by how often the methods agree. This measures method
dependence: a low value says the column depends on which aligner made it. Where the methods
fight is where you should look.

## 3 · Local realignment sandbox

Select a hard column range, open the **Realignment sandbox**, and press **Generate
alternatives**. CRAIC re-aligns *just that block* under different engines and gap costs, scores
each, and lets you **preview** and **splice** your choice back in without disturbing the rest of
the alignment.

## 4 · Posterior explorer

Instead of one hard column assignment, see the pair-HMM posterior for a region. Because a
confident alignment is mostly a bright, boring diagonal, there are four ways to read it:

**Colour by a score** — shade residues by their match probability or stability, in place.

![Match-probability colouring: well-supported residues green, guesswork red](../assets/confidence-colouring.png){ width="100%" }

**Probe a residue** — single-click any residue to paint its *homology cloud*: each residue of
the other sequences is tinted by the posterior probability that it is homologous to the one
you clicked. A tight cloud means solid homology; a spread-out one means it could slide.

![Probing a residue lights up its candidate columns](../assets/probe.png){ width="100%" }

**Residual mode** — subtract the committed alignment so the diagonal goes dark and only the
genuine alternative-homology mass remains.

![Residual mode — the confident diagonal removed](../assets/residual.png){ width="100%" }

**Profile mode** — one sequence versus the rest, so the picture reflects the whole alignment
rather than an arbitrary pair.

![Profile mode — each row is a residue, smeared across the columns it could occupy](../assets/profile.png){ width="100%" }
