# The alignment viewer

The viewer is a virtualised canvas — it only draws the cells currently on screen, so it stays
responsive on large alignments. This page is about the desktop app. The web viewer, which
plays a recipe back in a browser, is described [with the recipe](../recipe.md#in-a-browser).

![Amino-acid view of a coding alignment](../assets/viewer-amino-acid.png){ width="100%" }

## Levels: nucleotide / codon / amino acid

CRAIC stores one canonical representation and *projects* it. Use the **View** dropdown to
switch between:

- **Nucleotide** — the aligned bases.
- **Codon** — bases grouped into triplets (requires a reading frame; tick **treat as coding**
  for a plain nucleotide alignment).
- **Amino acid** — each codon translated, with `---` shown as a gap and partial-gap codons
  flagged as `X`.

For protein-coding data, align with **align as protein** turned on: CRAIC translates, aligns
the amino acids, and back-translates, so the frame is never broken and all three levels stay
valid. A sequence that is not a whole number of codons keeps its last one or two nucleotides in
columns after the last codon; the codon and amino-acid views leave them out.

## Colouring

The **Colour** dropdown switches between:

- **Residue** — colours follow the level you're viewing: nucleotides by base, codons by the
  amino acid they encode (so synonymous codons share a colour), and amino acids by residue.
- **Match probability** — each residue shaded by the posterior probability that it is
  homologous to the others in its column (green = well supported, red = guesswork), so
  ambiguity shows up *in place*. Computed automatically if needed, and quickly.
- **Stability** — each residue shaded by how often it keeps its column partners when the
  sequences are re-aligned under other guide trees and gap settings. Re-aligns the sequences
  sixteen times, so CRAIC asks first if that will take more than two minutes.
- **Correct placement** — with a known answer loaded, each residue shaded by whether it sits
  with its true partners.

**View ▸ Colour whole columns** shades every residue by its column's score instead of its own.

Amino-acid colours use the **Scheme** dropdown — *Clustal*, *Zappo*, *Taylor*, or
*Hydrophobicity*. Toggle **consensus** for a consensus row beneath the alignment, **Sort by
similarity** to group similar sequences, **Remove gap columns** to drop all-gap columns, and
**Find** to jump to a sequence name or a motif.

## Navigation and selection

- **Scroll** to pan; **Ctrl/⌘ + scroll** to zoom the cell size.
- **Click-drag** a column range — this is the *selection* that drives the realignment sandbox
  and the posterior explorer. Drag across rows as well to select a **block**: those sequences
  in those columns, outlined in amber, for **Realign selected sequences against the rest**
  or **Mask selected residues**.
- **Single-click** a residue to *probe* it (see [Ambiguity tools](ambiguity-tools.md)).

## Tracks and masking

The band above the alignment is the **track**. Choose what it shows with the **Track**
dropdown (match probability, stability, aligner agreement, conservation, or a trimmer's score). The **Mask** slider
previews — live — which columns would be dropped at a given confidence threshold; **Export
masked…** writes the trimmed alignment to FASTA.

## Saving and exporting

**Save…** writes the alignment as FASTA, Clustal, PHYLIP, Stockholm, NEXUS, or MEGA. **Copy**
(Ctrl/⌘+C) puts the selection on the clipboard as FASTA; **Export image…** saves the current
view as a PNG.
