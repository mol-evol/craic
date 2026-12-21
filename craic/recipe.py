"""The recipe: a compact, replayable record of how an alignment was made.

An alignment is often built from pieces: one program aligns everything, others
realign blocks, residues are moved by hand, and a trimmed copy goes on to tree
building. The recipe records each of those as one short line, with every
setting, so that ``craic replay`` can rebuild the alignment from its sequences
and check each step against a fingerprint of the alignment it produced.

The format is plain text meant for people and for language models as much as
for CRAIC. Each file carries a key to the step codes it uses, so it can be read
without the documentation (docs/recipe.md has the full description)::

    #CRAIC recipe 1
    #made CRAIC 0.6.0 2026-12-17
    #in protein file seqs.fasta
    #seq 1 412 9f2c41ab E_coli_K12
    #key N  nudged one residue: sequence residue steps (- left, + right)
    A mafft 7.526 strategy=auto op=1.53  @3e1a90c2
    = 1 8r2g40r
    N 12 87 -1  @0c4e2f9a
    #end <sha256 of the final alignment>
    #sequences
    >E_coli_K12
    MKVLAAGIVG...

Sequences are numbered once, in the order they started in, and steps refer to
the numbers. Columns, residues and sequences are counted from 1. A line that
starts ``=`` stores one sequence's result from the step above it as runs of
residues (r) and gaps (g), which is what lets replay restore a step whose
program is not installed. The ``#sequences`` block at the end holds every
sequence as it was given, so the file rebuilds its alignment with nothing else.

The recipe travels as text in ``Alignment.meta["recipe"]``, so the undo stack
and saved sessions carry it with no further code. Nothing here needs Qt.
"""

from __future__ import annotations

import datetime
import hashlib
import itertools
import os
import re
import shlex
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from . import __version__
from .domain import Alignment, ungap

FORMAT = 1
SUFFIX = ".craic.txt"
SHORT = 8                      # characters of the fingerprint written on each step
META_KEY = "recipe"

#: Step codes: what follows the code, and what the step did, in words.
KEY: Dict[str, Tuple[str, str]] = {
    "I": ("", "started from an alignment made outside CRAIC (its gaps are stored)"),
    "A": ("engine version settings", "aligned all the sequences"),
    "R": ("columns engine version settings from=alternatives-offered",
          "realigned a block of columns, choosing one of several alternatives"),
    "Q": ("columns sequences craic-version",
          "realigned some sequences within a block against the rest"),
    "P": ("pinned-columns engine version settings",
          "realigned between pinned columns"),
    "N": ("sequence residue steps", "nudged one residue (- left, + right)"),
    "S": ("sequences column steps [unit=3]",
          "slid sequences from a column, steps places (- left, + right)"),
    "G": ("column", "inserted a gap column"),
    "X": ("column", "deleted an empty column"),
    "Z": ("[codon]", "removed every gap-only column"),
    "O": ("method order", "reordered the sequences"),
    "K": ("+|-|0 sequence:residues... [rule=...]",
          "masked (+), unmasked (-) or cleared (0) residues"),
    "E": ("file", "edited outside CRAIC (the changed sequences are stored)"),
    "T": ("method [thr=threshold] keep=kept-columns",
          "trimmed or masked a copy for export (k kept, d dropped)"),
}


# --------------------------------------------------------------------------- #
# Fingerprints and run lengths
# --------------------------------------------------------------------------- #

def fingerprint(aln: Alignment) -> str:
    """SHA-256 of the alignment: names, order and rows. Letter case is ignored,
    because outside aligners hand residues back in upper case."""
    h = hashlib.sha256()
    for name, row in zip(aln.ids, aln.rows):
        h.update(f"{name}\t{row.upper()}\n".encode())
    return h.hexdigest()


def seq_fp(residues: str) -> str:
    """Short fingerprint of one sequence's residues (gaps, case, U/T ignored)."""
    s = ungap(residues).upper().replace("U", "T")
    return hashlib.sha256(s.encode()).hexdigest()[:SHORT]


def runs(flags: Iterable[bool], on: str, off: str) -> str:
    """Run-length text for a run of flags: ``[T, T, F] -> "2<on>1<off>"``."""
    return "".join(f"{len(list(g))}{on if k else off}"
                   for k, g in itertools.groupby(flags))


def unruns(text: str, on: str, off: str) -> List[bool]:
    out: List[bool] = []
    for n, k in re.findall(rf"(\d+)([{on}{off}])", text):
        out += [k == on] * int(n)
    return out


def gap_pattern(row: str) -> str:
    """``"AC--G" -> "2r2g1r"``: runs of residues (r) and gaps (g)."""
    return runs((c != "-" for c in row), "r", "g")


def fill_pattern(residues: str, pattern: str) -> str:
    """Lay ``residues`` out along a gap pattern. ValueError if they do not fit."""
    flags = unruns(pattern, "r", "g")
    if sum(flags) != len(residues):
        raise ValueError(f"{len(residues)} residues do not fit the pattern {pattern}")
    it = iter(residues)
    return "".join(next(it) if f else "-" for f in flags)


def ranges(numbers: Iterable[int]) -> str:
    """``[1, 2, 3, 7] -> "1-3,7"``."""
    nums = sorted(set(numbers))
    out = []
    for _, g in itertools.groupby(enumerate(nums), lambda p: p[1] - p[0]):
        g = [n for _, n in g]
        out.append(str(g[0]) if len(g) == 1 else f"{g[0]}-{g[-1]}")
    return ",".join(out)


def unranges(text: str) -> List[int]:
    out: List[int] = []
    for part in filter(None, text.split(",")):
        a, _, b = part.partition("-")
        out += list(range(int(a), int(b or a) + 1))
    return out


# --------------------------------------------------------------------------- #
# Settings
# --------------------------------------------------------------------------- #

def _enc(v) -> str:
    if v is None:
        return ""
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, float):
        return repr(v)
    return str(v)


def _dec(s: str):
    if s == "":
        return None
    if s in ("true", "false"):
        return s == "true"
    if re.fullmatch(r"-?\d+", s):
        return int(s)
    try:
        return float(s)
    except ValueError:
        return s


def encode_settings(d: Dict[str, object]) -> List[str]:
    """``{"op": 1.53, "maxiterate": None} -> ["op=1.53", "maxiterate="]``."""
    return [f"{k}={_enc(v)}" for k, v in d.items()]


def decode_settings(tokens: Iterable[str]) -> Dict[str, object]:
    out = {}
    for t in tokens:
        k, _, v = t.partition("=")
        out[k] = _dec(v)
    return out


# --------------------------------------------------------------------------- #
# The record
# --------------------------------------------------------------------------- #

@dataclass
class Step:
    code: str
    args: List[str]
    fp: str = ""
    stored: Dict[int, str] = field(default_factory=dict)

    def line(self) -> str:
        return shlex.join([self.code, *self.args]) + (f"  @{self.fp}" if self.fp else "")


@dataclass
class Recipe:
    alphabet: str
    source: List[str]                       # ["file", name] | ["simulate", k=v...] | ["unknown"]
    seqs: List[Tuple[str, int, str]]        # (name, length, residue fingerprint), numbered from 1
    steps: List[Step] = field(default_factory=list)
    made: str = ""
    notes: List[str] = field(default_factory=list)
    end: str = ""
    sequences: List[Tuple[str, str]] = field(default_factory=list)   # from #sequences
    _index: Optional[Dict[str, int]] = field(default=None, compare=False, repr=False)

    def number(self, name: str) -> int:
        if self._index is None or len(self._index) != len(self.seqs):
            self._index = {n: i + 1 for i, (n, _, _) in enumerate(self.seqs)}
        return self._index[name]

    def name(self, number: int) -> str:
        return self.seqs[number - 1][0]

    # -- text --------------------------------------------------------------- #
    def to_text(self, aln: Optional[Alignment] = None,
                sequences_from: Optional[Alignment] = None) -> str:
        """The recipe as text. ``aln`` adds the ``#end`` fingerprint;
        ``sequences_from`` adds the ``#sequences`` block, taking each
        sequence's residues from that alignment."""
        if self.source and self.source[0] == "simulate":
            src = "simulate " + shlex.join(self.source[1:])
        else:
            src = " ".join(self.source)
        lines = [f"#CRAIC recipe {FORMAT}", f"#made {self.made}",
                 f"#in {self.alphabet} {src}"]
        lines += [f"#seq {i} {length} {fp} {name}"
                  for i, (name, length, fp) in enumerate(self.seqs, 1)]
        used = {s.code for s in self.steps}
        for code, (args, words) in KEY.items():
            if code in used:
                lines.append(f"#key {code}  {words}" + (f": {args}" if args else ""))
        if any(s.stored for s in self.steps):
            lines.append("#key =  the result stored for one sequence: its number, then "
                         "runs of residues (r) and gaps (g)")
        lines += [f"#note {n}" for n in self.notes]
        for s in self.steps:
            lines.append(s.line())
            lines += [f"= {n} {p}" for n, p in sorted(s.stored.items())]
        if aln is not None:
            lines.append(f"#end {fingerprint(aln)}")
        if sequences_from is not None:
            have = {n: ungap(r) for n, r in zip(sequences_from.ids, sequences_from.rows)}
            lines.append("#sequences")
            for name, _, _ in self.seqs:
                res = have[name]
                lines.append(f">{name}")
                lines += [res[i:i + 60] for i in range(0, len(res), 60)] or [""]
        return "\n".join(lines) + "\n"

    @classmethod
    def from_text(cls, text: str) -> "Recipe":
        r = cls("", [], [])
        lines = text.splitlines()
        if not lines or not lines[0].startswith("#CRAIC recipe"):
            raise ValueError("not a CRAIC recipe")
        version = int(lines[0].split()[2])
        if version > FORMAT:
            raise ValueError(f"recipe format {version} is newer than this CRAIC reads "
                             f"({FORMAT}); update CRAIC")
        in_seqs = False
        for line in lines[1:]:
            if not line.strip():
                continue
            if in_seqs:
                if line.startswith(">"):
                    r.sequences.append((line[1:].strip(), ""))
                elif r.sequences:
                    name, res = r.sequences[-1]
                    r.sequences[-1] = (name, res + line.strip())
                continue
            if line.startswith("#sequences"):
                in_seqs = True
            elif line.startswith("#made "):
                r.made = line[6:]
            elif line.startswith("#in "):
                alphabet, _, rest = line[4:].partition(" ")
                kind, _, rest = rest.partition(" ")
                r.alphabet = alphabet
                r.source = (["simulate", *shlex.split(rest)] if kind == "simulate"
                            else [kind, rest] if rest else [kind])
            elif line.startswith("#seq "):
                _, _, length, fp, name = line.split(" ", 4)
                r.seqs.append((name, int(length), fp))
            elif line.startswith("#note "):
                r.notes.append(line[6:])
            elif line.startswith("#end "):
                r.end = line[5:].strip()
            elif line.startswith("#"):
                continue                                   # #key lines and comments
            elif line.startswith("= "):
                _, n, pattern = line.split()
                r.steps[-1].stored[int(n)] = pattern
            else:
                tokens = shlex.split(line)
                fp = ""
                if tokens and tokens[-1].startswith("@") and len(tokens[-1]) == SHORT + 1:
                    fp = tokens.pop()[1:]
                r.steps.append(Step(tokens[0], tokens[1:], fp))
        return r


def start(aln: Alignment, source: Sequence[str]) -> Recipe:
    """A new recipe for ``aln``. An aligned starting point is recorded as an
    ``I`` step with its gaps stored, because nothing says how it was made."""
    names = list(aln.ids)
    if len(set(names)) != len(names):
        raise ValueError("two sequences share a name, so steps could not say which is which")
    r = Recipe(aln.alphabet.value, list(source),
               [(n, len(ungap(row)), seq_fp(row)) for n, row in zip(names, aln.rows)],
               made=f"CRAIC {__version__} {datetime.date.today().isoformat()}")
    if not aln.meta.get("unaligned") and aln.n_seqs:
        _add(r, aln, "I", [], (0, aln.length))
    return r


def of(aln: Optional[Alignment]) -> Optional[Recipe]:
    """The recipe an alignment carries, or None."""
    text = (aln.meta or {}).get(META_KEY) if aln is not None else None
    return Recipe.from_text(text) if text else None


def _add(r: Recipe, after: Alignment, code: str, args: Sequence[str],
         stored: Optional[Tuple[int, int]] = None) -> None:
    fp = fingerprint(after)[:SHORT]
    args = [str(a) for a in args]
    last = r.steps[-1] if r.steps else None
    if code == "N" and last is not None and last.code == "N" and last.args[:2] == args[:2]:
        total = int(last.args[2]) + int(args[2])
        if total == 0:
            r.steps.pop()
        else:
            last.args[2], last.fp = f"{total:+d}", fp
        return
    if code == "S" and last is not None and _continues_slide(last, args):
        last.args[2] = f"{int(last.args[2]) + int(args[2]):+d}"
        last.fp = fp
        return
    step = Step(code, args, fp)
    if stored is not None:
        c0, c1 = stored
        for name, row in zip(after.ids, after.rows):
            seg = row[c0:c1]
            if seg.strip("-"):
                step.stored[r.number(name)] = gap_pattern(seg)
    r.steps.append(step)


def _continues_slide(last: Step, args: List[str]) -> bool:
    """Is a slide the next one of ``last``: the same sequences, the same way,
    from the column the last one left the cursor at?"""
    if last.code != "S" or last.args[0] != args[0] or last.args[3:] != args[3:]:
        return False
    k, d = int(last.args[2]), int(args[2])
    unit = 3 if "unit=3" in args[3:] else 1
    return (k > 0) == (d > 0) and int(args[1]) == int(last.args[1]) + k * unit


def record(before: Optional[Alignment], after: Alignment, code: str, args: Sequence[str],
           stored: Optional[Tuple[int, int]] = None) -> None:
    """Append one step to ``before``'s recipe and attach the result to ``after``.

    ``stored=(c0, c1)`` keeps the gap pattern of every sequence's columns
    ``[c0, c1)`` in ``after``: the steps an aligner did, which replay may not be
    able to rerun. An alignment with no recipe yet gets one, starting from it.
    """
    try:
        r = of(before) if before is not None else None
        if r is None:
            r = start(before if before is not None else after, ["unknown"])
        _add(r, after, code, args, stored)
    except (ValueError, KeyError):
        after.meta.pop(META_KEY, None)    # duplicate names, or an unreadable recipe
        return
    after.meta[META_KEY] = r.to_text()


def adopt_legacy(aln: Optional[Alignment], where: str) -> None:
    """Give an alignment from before 0.6 a recipe. Its free-text history is kept
    as notes; the recipe starts from the alignment as it stands."""
    if aln is None or (aln.meta or {}).get(META_KEY):
        return
    history = list(aln.meta.pop("history", []) or [])
    try:
        r = start(aln, ["unknown"])
    except ValueError:
        return
    r.notes += [f"before CRAIC 0.6 ({where}): {h}" for h in history]
    aln.meta[META_KEY] = r.to_text()


def numbers(aln: Alignment, names: Iterable[str]) -> List[int]:
    """The recipe's numbers for some of ``aln``'s sequences (their order in
    the recipe, or in ``aln`` when it has none yet)."""
    r = of(aln)
    return [r.number(n) if r is not None else list(aln.ids).index(n) + 1 for n in names]


def mask_args(aln: Alignment, sign: str, mask: Dict[str, List[int]],
              rule: str = "") -> List[str]:
    """Arguments of a ``K`` step: ``["+", "3:12-15,20", "rule=..."]``.
    ``mask`` maps sequence names to residue indices counted from 0."""
    nums = dict(zip(mask, numbers(aln, mask)))
    out = [sign] + [f"{nums[n]}:{ranges(i + 1 for i in idx)}"
                    for n, idx in sorted(mask.items(), key=lambda kv: nums[kv[0]]) if idx]
    return out + ([f"rule={rule}"] if rule else [])


def engine_args(engine, params: Dict[str, object], alphabet=None) -> List[str]:
    """``[key, version, k=v...]`` for a step an aligner did: exactly the
    settings it was given that mean something for the data, so that replay
    gives it the same. The app and ``craic align`` pass every setting, defaults
    included. ``alphabet`` is what the engine is handed (protein when
    codon-aware)."""
    from . import engines

    inner = getattr(engine, "inner", engine)
    declared = {p.key: p for p in inner.parameters()}
    settings = {k: v for k, v in params.items()
                if k not in ("progress", "cancelled")
                and (k not in declared or declared[k].applies_to(alphabet))}
    if isinstance(engine, engines.CodonAware):
        settings["codon"] = engine.table
    return [inner.key, engines.engine_version(engine), *encode_settings(settings)]


def unaligned(records: Sequence[Tuple[str, str]], alphabet) -> Alignment:
    """Sequences padded to one width, as CRAIC shows them before aligning."""
    width = max((len(ungap(s)) for _, s in records), default=0)
    aln = Alignment([n for n, _ in records], [ungap(s).ljust(width, "-") for _, s in records],
                    alphabet)
    aln.meta["unaligned"] = True
    return aln


def sidecar_path(path: str) -> str:
    """The recipe for an alignment file: its name with ``.craic.txt`` in place of
    the format's extension, beside it (``x.trimmed.fasta -> x.trimmed.craic.txt``)."""
    return os.path.splitext(path)[0] + SUFFIX


def write(path: str, final: Alignment, sequences_from: Optional[Alignment] = None) -> str:
    """Write the recipe of ``final`` beside the alignment file ``path``, with the
    sequences (from ``sequences_from``, else ``final``) so the recipe rebuilds the
    alignment on its own. Returns the recipe's path, or "" when there is none."""
    r = of(final)
    if r is None:
        return ""
    side = sidecar_path(path)
    with open(side, "w", encoding="utf-8") as fh:
        fh.write(r.to_text(final, sequences_from if sequences_from is not None else final))
    return side


def is_recipe_file(path: str) -> bool:
    try:
        with open(path, encoding="utf-8") as fh:
            return fh.readline().startswith("#CRAIC recipe")
    except (OSError, UnicodeDecodeError):
        return False


def load(path: str) -> Alignment:
    """The alignment a ``.craic.txt`` file makes, rebuilt from its stored results
    and its own sequences (nothing is realigned; ``craic replay`` does that),
    carrying its recipe on. ValueError when it cannot be rebuilt."""
    with open(path, encoding="utf-8") as fh:
        r = Recipe.from_text(fh.read())
    if not r.sequences:
        raise ValueError("this recipe holds no sequences; open its alignment instead, "
                         "or replay it with: craic replay RECIPE SEQUENCES")
    aln, results = replay(r, matched_sequences(r, r.sequences), rerun=False)
    bad = [x for x in results if x.status == "failed"]
    if bad:
        raise ValueError(f"step {bad[0].n} could not be rebuilt: {bad[0].detail}")
    if r.end and fingerprint(aln) != r.end:
        raise ValueError("the rebuilt alignment does not match the one recorded")
    aln.meta.pop("unaligned", None)
    aln.meta[META_KEY] = r.to_text()
    return aln


# --------------------------------------------------------------------------- #
# In words
# --------------------------------------------------------------------------- #

def _engine_name(key: str) -> str:
    from . import engines

    e = engines.get_engine(key)
    return e.label if e is not None else key


def _split_engine(args: List[str]) -> Tuple[str, str, Dict[str, object]]:
    """``[engine, version, k=v...] -> (engine, version, settings)``."""
    return args[0], args[1], decode_settings(args[2:])


def _settings_words(settings: Dict[str, object]) -> str:
    shown = {k: v for k, v in settings.items() if k not in ("codon", "from") and v is not None}
    return ", ".join(f"{k}={_enc(v)}" for k, v in shown.items())


def _engine_words(args: List[str]) -> str:
    key, version, settings = _split_engine(args)
    words = f"{_engine_name(key)} {version}"
    if settings.get("codon"):
        words += f", codon-aware (genetic code {settings['codon']})"
    s = _settings_words(settings)
    return words + (f" ({s})" if s else "")


def _names(r: Recipe, numbers: str) -> str:
    names = [r.name(n) for n in unranges(numbers)]
    return names[0] if len(names) == 1 else f"{len(names)} sequences ({', '.join(names)})"


def sentence(step: Step, r: Recipe) -> str:
    """One step, in plain words."""
    a, c = step.args, step.code
    if c == "I":
        return "Started from an alignment made outside CRAIC; how it was made is not known"
    if c == "A":
        return f"Aligned all {len(r.seqs)} sequences with {_engine_words(a)}"
    if c == "R":
        offered = decode_settings(a[3:]).get("from")
        words = f"Realigned columns {a[0]} with {_engine_words(a[1:])}"
        return words + (f", chosen from {str(offered).replace(',', ', ')}" if offered else "")
    if c == "Q":
        return (f"Realigned {_names(r, a[1])} in columns {a[0]} against the other "
                f"sequences (CRAIC {a[2]})")
    if c == "P":
        return f"Realigned between pinned columns {a[0]} with {_engine_words(a[1:])}"
    if c == "N":
        k = int(a[2])
        return (f"Moved residue {a[1]} of {r.name(int(a[0]))} {abs(k)} place"
                f"{'s' if abs(k) != 1 else ''} {'left' if k < 0 else 'right'}")
    if c == "S":
        k = int(a[2])
        what = "codon" if "unit=3" in a[3:] else "column"
        return (f"Slid {_names(r, a[0])} {abs(k)} {what}{'s' if abs(k) != 1 else ''} "
                f"{'left' if k < 0 else 'right'}, from column {a[1]}")
    if c == "G":
        return f"Inserted a gap column at column {a[0]}"
    if c == "X":
        return f"Deleted the empty column {a[0]}"
    if c == "Z":
        return "Removed every gap-only column" + (" (whole codons)" if a else "")
    if c == "O":
        return f"Reordered the sequences by {a[0]}"
    if c == "K":
        if a[0] == "0":
            return "Cleared every residue mask"
        n = sum(len(unranges(t.split(":", 1)[1])) for t in a[1:] if ":" in t)
        rule = next((t[5:] for t in a[1:] if t.startswith("rule=")), "")
        verb = "Masked" if a[0] == "+" else "Unmasked"
        return f"{verb} {n} residue{'s' if n != 1 else ''}" + (f" ({rule})" if rule else "")
    if c == "E":
        return (f"Edited outside CRAIC ({a[0] if a else 'unknown file'}); "
                f"{len(step.stored)} sequence(s) changed")
    if c == "T":
        s = decode_settings(t for t in a[1:])
        keep = unruns(str(s.get("keep", "")), "k", "d")
        thr = f" at {s['thr']}" if s.get("thr") is not None else ""
        return f"Exported a copy trimmed by {a[0]}{thr}, keeping {sum(keep)} of {len(keep)} columns"
    return f"{c} {' '.join(a)}"


def explain(r: Recipe) -> List[str]:
    """Every step in words, numbered, after a line on where it started."""
    if r.source[:1] == ["file"]:
        head = f"Started from {len(r.seqs)} sequences in {r.source[1]}"
    elif r.source[:1] == ["simulate"]:
        head = (f"Started from {len(r.seqs)} sequences simulated by CRAIC "
                f"({', '.join(r.source[1:])})")
    else:
        head = f"Started from {len(r.seqs)} sequences of unrecorded origin"
    out = [head + "."]
    out += [f"Note: {n}" for n in r.notes]
    out += [f"{i}. {sentence(s, r)}." for i, s in enumerate(r.steps, 1)]
    return out


def methods(r: Recipe, recipe_name: str = "the recipe file") -> str:
    """A draft Methods paragraph. Cite each program it names."""
    aligners = []
    for s in r.steps:
        if s.code in ("A", "R", "P"):
            a = s.args if s.code == "A" else s.args[1:]
            words = f"{_engine_name(a[0])} {a[1]}"
            if words not in aligners:
                aligners.append(words)
    hand = [s for s in r.steps if s.code in ("N", "S", "G", "X")]
    blocks = [s for s in r.steps if s.code in ("R", "Q")]
    parts = [f"{len(r.seqs)} sequences were aligned in CRAIC ({r.made.split(' ')[1]})"
             + (f" using {', '.join(aligners)}" if aligners else "") + "."]
    if blocks:
        parts.append("1 block was then realigned, choosing among alternative "
                     "alignments of it." if len(blocks) == 1 else
                     f"{len(blocks)} blocks were then realigned, each choosing among "
                     "alternative alignments of that block.")
    if hand:
        parts.append(f"The alignment was then adjusted by hand in {len(hand)} step"
                     f"{'s' if len(hand) != 1 else ''}.")
    for s in r.steps:
        if s.code == "T":
            parts.append(sentence(s, r).replace("Exported a copy trimmed",
                                                "For phylogenetic analysis the "
                                                "alignment was trimmed") + ".")
    parts.append(f"Every step, with its settings, is recorded in {recipe_name}, which "
                 "rebuilds and checks the alignment with `craic replay`.")
    return " ".join(parts)


# --------------------------------------------------------------------------- #
# Opening a file: carry on its recipe, or start one
# --------------------------------------------------------------------------- #

def attach(aln: Alignment, path: str) -> str:
    """Give an alignment just read from ``path`` its recipe.

    The recipe saved beside the file is carried on when it still describes the
    file. When the file has been changed outside CRAIC but holds the same
    sequences, the change is recorded as an ``E`` step that stores the whole
    alignment. When the sequences differ, a new recipe starts. Returns a
    sentence for the user when something needs saying, else "".
    """
    name = os.path.basename(path)
    old = None
    side = sidecar_path(path)
    if os.path.exists(side):
        try:
            with open(side, encoding="utf-8") as fh:
                old = Recipe.from_text(fh.read())
        except (OSError, ValueError, IndexError):
            old = None
    try:
        if old is not None and old.end == fingerprint(aln):
            aln.meta[META_KEY] = old.to_text()
            return ""
        same = old is not None and sorted(old.seqs) == sorted(
            (n, len(ungap(r)), seq_fp(r)) for n, r in zip(aln.ids, aln.rows))
        if same:
            order = ",".join(str(old.number(n)) for n in aln.ids)
            _add(old, aln, "E", [name, f"order={order}"], (0, aln.length))
            aln.meta[META_KEY] = old.to_text()
            return (f"{name} was changed outside CRAIC after its recipe was saved; "
                    "the change is recorded in the recipe.")
        new = start(aln, ["file", name])
        if old is not None:
            new.notes.append(f"the recipe saved beside {name} was for different "
                             "sequences, so this one starts again")
        aln.meta[META_KEY] = new.to_text()
        return (f"The recipe beside {name} is for different sequences, so a new "
                "recipe starts here." if old is not None else "")
    except ValueError as exc:
        aln.meta.pop(META_KEY, None)
        return f"No recipe can be kept for this alignment: {exc}."


# --------------------------------------------------------------------------- #
# Replay
# --------------------------------------------------------------------------- #

@dataclass
class StepResult:
    n: int
    code: str
    sentence: str
    status: str            # checked | differs | restored | failed
    detail: str = ""


def matched_sequences(r: Recipe, records: Sequence[Tuple[str, str]]) -> List[Tuple[str, str]]:
    """The recipe's sequences, in its order, taken from ``records`` by name and
    checked against their fingerprints. ValueError names what is missing."""
    have = {name: ungap(seq) for name, seq in records}
    out, missing, wrong = [], [], []
    for name, _, fp in r.seqs:
        if name not in have:
            missing.append(name)
        elif seq_fp(have[name]) != fp:
            wrong.append(name)
        else:
            out.append((name, have[name]))
    if missing or wrong:
        bits = []
        if missing:
            bits.append(f"{len(missing)} sequence(s) missing ({', '.join(missing[:3])})")
        if wrong:
            bits.append(f"{len(wrong)} with different residues ({', '.join(wrong[:3])})")
        raise ValueError("these sequences do not match the recipe: " + "; ".join(bits))
    return out


def simulated_sequences(r: Recipe) -> List[Tuple[str, str]]:
    from . import simulate

    return list(simulate.simulate(**decode_settings(r.source[1:]))["seqs"])


def _rows_from(stored: Dict[int, str], r: Recipe, residues: Dict[str, str],
               ids: Sequence[str], width: int) -> List[str]:
    return [fill_pattern(residues[i], stored[r.number(i)]) if r.number(i) in stored
            else "-" * width for i in ids]


def _width(stored: Dict[int, str]) -> int:
    return len(unruns(next(iter(stored.values())), "r", "g")) if stored else 0


def initial(r: Recipe, seqs: Sequence[Tuple[str, str]]) -> Alignment:
    """The alignment the recipe starts from."""
    from .domain import Alphabet

    alphabet = Alphabet(r.alphabet)
    if r.steps and r.steps[0].code == "I":
        st = r.steps[0].stored
        res = dict(seqs)
        return Alignment([n for n, _ in seqs],
                         _rows_from(st, r, res, [n for n, _ in seqs], _width(st)), alphabet)
    return unaligned(seqs, alphabet)


def _block_residues(aln: Alignment, c0: int, c1: int) -> Dict[str, str]:
    return {i: ungap(row[c0:c1]) for i, row in zip(aln.ids, aln.rows)}


def _restore(step: Step, r: Recipe, aln: Alignment, c0: int, c1: int) -> Alignment:
    """``aln`` with columns [c0, c1) replaced by the result stored in ``step``."""
    w = _width(step.stored)
    block = _rows_from(step.stored, r, _block_residues(aln, c0, c1), aln.ids, w)
    rows = [row[:c0] + b + row[c1:] for row, b in zip(aln.rows, block)]
    return Alignment(list(aln.ids), rows, aln.alphabet, meta=dict(aln.meta))


def column_difference(a: Sequence[str], b: Sequence[str]) -> Tuple[int, int]:
    """(columns of ``a`` not found in ``b``, columns of ``a``), a column being
    the set of residues it lines up."""
    from .evaluate import _columns

    ca, cb = _columns(a), _columns(b)
    return len(ca - cb), len(ca)


def _engine(key: str, codon):
    from . import engines

    eng = engines.get_engine(key)
    if eng is not None and codon:
        eng = engines.CodonAware(eng, table=int(codon))
    return eng


def _engine_step(step: Step, r: Recipe, aln: Alignment,
                 rerun: bool = True) -> Tuple[Alignment, str, str]:
    from . import editing, engines
    from .ambiguity import sandbox

    a = step.args
    lead = a[:1] if step.code in ("R", "P") else []
    key, recorded, settings = _split_engine(a[len(lead):])
    codon = settings.pop("codon", None)
    settings.pop("from", None)
    if step.code == "A":
        c0, c1 = 0, aln.length
    elif step.code == "R":
        c0, c1 = [int(x) for x in a[0].split("-")]
        c0 -= 1
    else:                                                      # P
        c0, c1 = 0, aln.length
    stored = _restore(step, r, aln, c0, c1) if step.stored else None
    if not rerun and stored is not None:
        stored.meta.pop("unaligned", None)
        return stored, "restored", "the recorded result"
    eng = _engine(key, codon)
    name = eng.label if eng is not None else key
    if eng is None or not eng.available():
        if stored is None:
            return aln, "failed", f"{name} is not installed and the recipe holds no result"
        return stored, "restored", (f"{name} is not installed here; the recorded result "
                                    "was used, so this step is not rechecked")
    here = engines.engine_version(eng)
    if step.code == "A":
        rerun = eng.align([(i, ungap(row)) for i, row in zip(aln.ids, aln.rows)],
                          aln.alphabet, **settings)
    elif step.code == "R":
        block = eng.align(sandbox.extract_block(aln, c0, c1), aln.alphabet, **settings)
        rerun = sandbox.splice(aln, c0, c1, block)
    else:
        pins = [p - 1 for p in unranges(a[0])]
        rerun = editing.anchored_realign(aln, pins, eng, **settings)
    rerun.meta = dict(aln.meta)
    rerun.meta.pop("unaligned", None)
    if stored is not None:
        stored.meta.pop("unaligned", None)
    if fingerprint(rerun)[:SHORT] == step.fp or stored is None:
        return rerun, "checked", ""
    diff, total = column_difference(stored.rows, rerun.rows)
    detail = (f"{name} {here} here, {recorded} recorded" if here != recorded
              else f"{name} {here}, the recorded version")
    detail += f": {diff:,} of {total:,} columns differ; carrying on from the recorded result"
    if key == "builtin" and here != recorded:
        detail += f" (to recheck exactly: pip install craic-msa=={recorded})"
    return stored, "differs", detail


def _realign_rows_step(step: Step, r: Recipe, aln: Alignment,
                       rerun: bool = True) -> Tuple[Alignment, str, str]:
    from . import editing

    c0, c1 = [int(x) for x in step.args[0].split("-")]
    rows = [aln.ids.index(r.name(n)) for n in unranges(step.args[1])]
    stored = _restore(step, r, aln, c0 - 1, c1) if step.stored else None
    if not rerun and stored is not None:
        return stored, "restored", "the recorded result"
    again = editing.realign_rows(aln, rows, c0 - 1, c1)
    if again is not None:
        again.meta = dict(aln.meta)
    if again is not None and fingerprint(again)[:SHORT] == step.fp:
        return again, "checked", ""
    if stored is None:
        return aln, "failed", "the realignment could not be repeated"
    recorded = step.args[2] if len(step.args) > 2 else "?"
    hint = (f" (to recheck exactly: pip install craic-msa=={recorded})"
            if recorded != __version__ else "")
    if again is None:
        return stored, "differs", "nothing to realign here; carrying on from the recorded result"
    diff, total = column_difference(stored.rows, again.rows)
    return stored, "differs", (f"CRAIC {__version__} here, {recorded} recorded: {diff:,} "
                               f"of {total:,} columns differ; carrying on from the "
                               f"recorded result{hint}")


def _hand_step(step: Step, r: Recipe, aln: Alignment) -> Optional[Alignment]:
    """Re-apply a step that involves no aligner. None if it cannot be applied."""
    from . import editing
    from .ambiguity import reliability as rel
    from .domain import CodingSpec

    a, c = step.args, step.code

    def row_of(n):
        return aln.ids.index(r.name(int(n)))

    if c == "N":
        row, k = row_of(a[0]), int(a[2])
        col = editing.residue_column(aln.rows[row], int(a[1]))
        out, d = aln, (1 if k > 0 else -1)
        for _ in range(abs(k)):
            out = editing.move_residue(out, row, col, d)
            if out is None:
                return None
            col += d
        return out
    if c == "S":
        unit = int(decode_settings(a[3:]).get("unit") or 1)
        rows = [row_of(n) for n in unranges(a[0])]
        k, col, out = int(a[2]), int(a[1]) - 1, aln
        d = 1 if k > 0 else -1
        for _ in range(abs(k)):                   # one slide at a time, as recorded
            out = editing.shift_rows(out, rows, col, d, unit=unit, keep_coding=unit > 1)
            if out is None:
                return None
            col += d * unit
        return out
    if c == "G":
        return editing.insert_gap_column(aln, int(a[0]) - 1)
    if c == "X":
        return editing.delete_column(aln, int(a[0]) - 1)
    if c == "Z":
        frame = decode_settings(a).get("codon")
        if frame is None:
            return editing.remove_gap_columns(aln, codon=False)
        coded = Alignment(list(aln.ids), list(aln.rows), aln.alphabet,
                          coding=CodingSpec(int(frame), 1), meta=dict(aln.meta))
        return editing.remove_gap_columns(coded, codon=True)
    if c == "O":
        order = [row_of(n) for n in a[1].split(",")]
        return Alignment([aln.ids[i] for i in order], [aln.rows[i] for i in order],
                         aln.alphabet, coding=aln.coding, meta=dict(aln.meta))
    if c == "K":
        if a[0] == "0":
            return rel.with_residue_mask(aln, {})
        picked = {}
        for t in a[1:]:
            if ":" in t and not t.startswith("rule="):
                n, _, rs = t.partition(":")
                picked[r.name(int(n))] = [x - 1 for x in unranges(rs)]
        current = rel.residue_mask(aln)
        new = rel.merge_masks(current, picked) if a[0] == "+" else rel.subtract_masks(current, picked)
        return rel.with_residue_mask(aln, new)
    if c in ("E", "I"):
        order = decode_settings(a[1:]).get("order") if c == "E" else None
        ids = [r.name(int(n)) for n in str(order).split(",")] if order else list(aln.ids)
        res = {i: ungap(row) for i, row in zip(aln.ids, aln.rows)}
        return Alignment(ids, _rows_from(step.stored, r, res, ids, _width(step.stored)),
                         aln.alphabet, meta=dict(aln.meta))
    if c == "T":
        import numpy as np

        keep = np.asarray(unruns(str(decode_settings(a[1:]).get("keep", "")), "k", "d"), bool)
        if len(keep) != aln.length:
            return None
        return rel.apply_mask(rel.apply_residue_mask(aln), keep)
    return None


def replay(r: Recipe, seqs: Sequence[Tuple[str, str]],
           rerun: bool = True) -> Tuple[Alignment, List[StepResult]]:
    """Rebuild the alignment step by step, checking each against the record.

    ``seqs`` are the recipe's sequences (``matched_sequences``). A step an
    aligner did is rerun when the program is here; if the rerun differs, the
    size of the difference is reported and the recorded result is used, so the
    steps after it can still be checked. A step with no aligner is reapplied,
    and replay stops at the first one that does not reproduce its fingerprint.
    With ``rerun=False`` no aligner is run: every aligner's step is restored
    from the record, which is how a ``.craic.txt`` file is opened.
    """
    aln = initial(r, seqs)
    results: List[StepResult] = []
    steps = r.steps[1:] if r.steps and r.steps[0].code == "I" else r.steps
    offset = len(r.steps) - len(steps)
    for n, step in enumerate(steps, 1 + offset):
        words = sentence(step, r)
        try:
            if step.code in ("A", "R", "P"):
                aln, status, detail = _engine_step(step, r, aln, rerun)
            elif step.code == "Q":
                aln, status, detail = _realign_rows_step(step, r, aln, rerun)
            else:
                new = _hand_step(step, r, aln)
                if new is None:
                    status, detail = "failed", "this step could not be applied"
                else:
                    if step.code != "K":            # edits drop meta; masks travel on
                        new.meta = dict(aln.meta)
                    aln = new
                    ok = fingerprint(aln)[:SHORT] == step.fp
                    status, detail = ("checked", "") if ok else (
                        "failed", "the result does not match the recorded fingerprint")
        except Exception as exc:                          # an aligner that fails, etc.
            status, detail = "failed", f"{type(exc).__name__}: {exc}"
        results.append(StepResult(n, step.code, words, status, detail))
        if status == "failed":
            break
    return aln, results
