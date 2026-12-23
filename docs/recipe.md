# The recipe: rebuilding an alignment

An alignment is often built from pieces. One program aligns the whole thing,
other programs realign blocks, residues are moved by hand, and a trimmed copy
goes on to tree building. CRAIC records every one of those steps, with all its
settings, in a short text file called the **recipe**. `craic replay` rebuilds
the alignment from the recipe and the sequences, and checks each step against
a fingerprint of the alignment it produced.

The recipe is written for people, and for language models such as Claude or
ChatGPT, as much as for CRAIC: each file carries a key to the codes it uses, so
it can be read without this page.

## Where it lives

The recipe is a plain-text file named after its alignment, with `.craic.txt` in
place of the format's extension. It holds the steps and, at the end, every
sequence as it was given, so it rebuilds its alignment with nothing else: it is
the file to deposit with a paper. The alignment file beside it is the copy for
tree programs, and `craic replay` makes it again if it is lost.

- **Save alignment as…** suggests `coding_genes.aligned.fasta` for an alignment
  of `coding_genes.fasta`, and writes `coding_genes.aligned.craic.txt` beside it.
- **Export masked…** suggests `coding_genes.trimmed.fasta` (or `.masked` when no
  column was removed) and writes `coding_genes.trimmed.craic.txt`: the recipe of
  the working alignment plus the trimming step, with the untrimmed sequences.
- **Opening a `.craic.txt`** in CRAIC rebuilds its alignment from the results
  it stores. No aligner is run, so this is as quick as opening the alignment.
  Any command that takes an alignment (`craic trim`, `craic mask`, `craic score`)
  takes a `.craic.txt` too.
- **The [web viewer](viewer/index.html)** plays a recipe back in a browser
  ([below](#in-a-browser)).
- `craic align`, `craic trim` and `craic mask` write one beside their output,
  carrying on the input's recipe when it still describes the input.
- Sessions carry the recipe, and so does the undo history: undoing a step
  removes it from the recipe.
- **File ▾ → History…** shows the recipe in words.

When you open an alignment whose recipe is beside it, CRAIC carries the recipe
on. If the file was changed by another program since (it no longer matches the
recipe's fingerprint) but holds the same sequences, CRAIC records the change as
an `E` step, which stores the alignment as it was found. If the sequences
differ, a new recipe starts and CRAIC says so.

## Replaying

```
craic replay aln.craic.txt                 # the recipe holds its own sequences
craic replay aln.craic.txt seqs.fasta      # sequences from a file (a recipe without them)
craic replay aln.craic.txt -o rebuilt.fasta
craic replay aln.craic.txt --explain       # the steps in words, and a draft Methods paragraph
```

A recipe written by CRAIC holds its sequences. Otherwise they can come from the
original input or from any file that holds them, the final alignment included.
Each is matched by name and checked against its fingerprint in the recipe.

Each step is reported as one of these:

| Status | Meaning |
|---|---|
| `checked` | Redone, and the result matches the recorded fingerprint. |
| `differs` | An aligner was rerun and gave a different answer, usually because the installed version is not the recorded one. Replay says how many columns differ and carries on from the result stored in the recipe, so the later steps can still be checked. |
| `restored` | The aligner is not installed here. The result stored in the recipe is used, and the step is not rechecked. |
| `failed` | A step with no aligner (a hand edit, say) did not reproduce. Replay stops. |

CRAIC's own aligner is treated like any other program: its version is CRAIC's.
Every CRAIC release stays on PyPI, so `differs` on a built-in step comes with
the command that installs the version that made it (`pip install craic-msa==0.6.0`).

`craic replay` exits with 0 when every step was checked or restored and the
rebuilt alignment matches the recorded one, and with 1 otherwise.

## In a browser

The [web viewer](viewer/index.html) rebuilds an alignment from its recipe on a web page and
plays the steps one after another. It works on a phone and needs no installation. It lists
the recipes in the CRAIC community on Zenodo, and **Open a .craic.txt file** opens one of
your own. That file stays on your phone or computer: the page does all the work itself and
uploads nothing.

Tap a residue to follow it through the steps. The camera button saves a picture of the step
on screen, and the share button gives a link to it.

The viewer runs no aligner, so it marks a step in one of two ways:

| Mark | Meaning |
|---|---|
| Redone here, matches the record | A hand edit, a mask or a trim. The page did the step again, and the result has the recorded fingerprint. |
| Stored result, matches the record | A step an aligner did. The page used the result stored in the recipe, which has the recorded fingerprint. To rerun the aligner itself, use `craic replay`. |

A recipe of up to 25 MB can be opened. The browser needs to be from 2023 or later (on an
iPhone, iOS 16.4).

## Depositing a recipe

The [CRAIC community](https://zenodo.org/communities/craic) on Zenodo collects alignments
deposited as recipes. A deposit is free and gets a DOI, so a paper can cite the alignment
itself.

1. On the community's page, choose **New upload**. Zenodo asks for a free account.
2. Add the `.craic.txt` file, keeping the end of its name, and the alignment beside it for
   people who only want to run a tree.
3. Give it a title, authors and a licence, and submit it for review.

Each submission is checked before it is accepted. Once published it appears in the web
viewer's list, and has a link of its own, made from the number in its Zenodo address:

```
https://mol-evol.github.io/craic/viewer/#record=25497811
```

## The format

```
#CRAIC recipe 1
#made CRAIC 0.6.0 2026-12-17
#in protein file seqs.fasta
#seq 1 412 9f2c41ab E_coli_K12
#seq 2 409 51d6a3b0 S_enterica
#key A  aligned all the sequences: engine version settings
#key N  nudged one residue (- left, + right): sequence residue steps
#key =  the result stored for one sequence: its number, then runs of residues (r) and gaps (g)
A mafft 7.526 strategy=auto op=1.53 ep=0.0 lop=-2.0 lep=0.1 maxiterate= matrix=BLOSUM62  @3e1a90c2
= 1 8r2g402r
= 2 412r
N 2 87 -1  @0c4e2f9a
#end 0c4e2f9a…(64 characters)
```

- **Header.** `#in` gives the alphabet and where the sequences came from: a
  file name (never a folder path), `simulate` with the simulator's settings and
  seed (replay generates the sequences again), or `unknown`. Each `#seq` line
  numbers one sequence: number, length, a fingerprint of its residues, name.
- **Steps.** One line each: a code, its arguments, then `@` and the first eight
  characters of the alignment's fingerprint after the step. Sequences are
  referred to by number, and the numbers stay with the sequences when the rows
  are reordered. Columns, residues and sequences are counted from 1. Settings
  are written `key=value`; an empty value means the setting was left blank.
- **Stored results.** A line starting `=` belongs to the step above it and
  stores one sequence's result as runs of residues (`r`) and gaps (`g`): `8r2g`
  is eight residues then two gaps. Steps done by an aligner store their result
  this way, which is what lets replay restore a step whose program is missing.
  A sequence with no residues in the block is left out.
- **`#end`** is the full fingerprint (SHA-256) of the final alignment: its names
  and rows in order, upper-cased.
- `#note` lines are comments. Alignments from sessions saved before 0.6 keep
  their old free-text history there.
- **`#sequences`** starts the last block: every sequence, without gaps, in
  FASTA form, in the order of the `#seq` lines.

### Step codes

| Code | Arguments | Step |
|---|---|---|
| `I` | | Started from an alignment made outside CRAIC. Its gaps are stored. |
| `A` | engine version settings | Aligned all the sequences. `codon=N` means codon-aware with genetic code N. |
| `R` | columns engine version settings `from=` | Realigned a block (the realignment sandbox). `from=` lists every alternative that was on offer; `builtin@0.01` is the built-in aligner with gap-open probability 0.01. |
| `Q` | columns sequences craic-version | Realigned the selected sequences within a block against the rest. |
| `P` | pinned-columns engine version settings | Realigned between pinned columns. |
| `N` | sequence residue steps | Nudged one residue: `N 12 87 -1` moves residue 87 of sequence 12 one place left. Repeated nudges of one residue are merged. |
| `S` | sequences column steps `[unit=3]` | Slid the selected sequences from a column: `S 5-11 37 +3` slides sequences 5 to 11 three columns right, starting at column 37. `unit=3` moves whole codons. Repeated slides of the same sequences in the same direction are merged. |
| `G` | column | Inserted a gap column. |
| `X` | column | Deleted an empty column. |
| `Z` | `[codon=frame]` | Removed every gap-only column (whole codons when `codon=` is given). |
| `O` | method order | Reordered the sequences; the order is given as sequence numbers. |
| `K` | `+`/`-`/`0` sequence:residues `[rule=]` | Masked (`+`), unmasked (`-`) or cleared (`0`) residues, e.g. `K + 3:12-15,20`. `rule=` says what chose them. |
| `E` | file `order=` | The file was edited outside CRAIC. The whole alignment as found is stored. |
| `T` | method `[thr=]` `keep=` | Trimmed or masked a copy for export: masked residues become `N` or `X`, then the columns marked `k` in `keep=` are kept and those marked `d` dropped. |

## What it cannot do

- It records what happened in CRAIC. An alignment made elsewhere starts its
  recipe as an `I` step whose origin is unknown, and an edit made elsewhere
  appears as an `E` step: replay restores both, but cannot say how they were
  made.
- An aligner gives the same answer only at the same version, and in principle
  only on the same kind of computer. CRAIC's own aligner is checked on Linux,
  macOS and Windows for every release.
- Choosing a block's alternative is a judgment. The recipe shows what was
  chosen and what was on offer; it does not say why.
