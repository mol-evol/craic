"""Column scores from other programs: TCS, ZORRO and GUIDANCE2.

CRAIC runs these, when they are installed, on the alignment on screen, just as it
runs external aligners, so their scores can be explored, masked on and compared
with CRAIC's own in the same view. Each returns one score per column in
[0, 1], nan where the program gives none:

* **TCS** (Chang et al. 2014): T-Coffee's transitive consistency score, from
  ``t_coffee -evaluate``; T-Coffee's 0–9 column score divided by 9.
* **ZORRO** (Wu et al. 2012): column confidence from pair-HMM posteriors,
  weighted by a guide tree (FastTree must be on the PATH too); its 0–10 score
  divided by 10.
* **GUIDANCE2** (Sela et al. 2015): the residue-pair column score of the
  alignment against 100 MAFFT re-alignments under bootstrapped guide trees,
  perturbed gap penalties and heads-or-tails. GUIDANCE2 is a Perl script that
  must be run from its own directory; CRAIC finds it as ``guidance.pl`` on the
  PATH or at the path in the ``CRAIC_GUIDANCE`` environment variable, and it
  needs MAFFT and BioPerl.

The alignment is written with neutral sequence names, so no program can mangle
the real ones, and the scores are checked to cover every column.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
import time
from dataclasses import dataclass
from typing import Callable, List, Optional

import numpy as np

from .. import accel
from ..domain import Alignment, ungap


def _run(cmd: List[str], cwd: str, timeout: Optional[float], stdout=None,
         check: bool = True, cancelled: Optional[Callable[[], bool]] = None) -> None:
    """Run ``cmd``; kill it and raise :class:`accel.Cancelled` if ``cancelled()``."""
    proc = subprocess.Popen(cmd, cwd=cwd, text=True, stdout=stdout or subprocess.PIPE,
                            stderr=subprocess.PIPE)
    t0 = time.monotonic()
    while True:
        try:
            out, err = proc.communicate(timeout=0.5)
            break
        except subprocess.TimeoutExpired:
            if (cancelled is not None and cancelled()) or \
                    (timeout is not None and time.monotonic() - t0 > timeout):
                proc.kill()
                proc.communicate()
                if cancelled is not None and cancelled():
                    raise accel.Cancelled()
                raise RuntimeError(f"{os.path.basename(cmd[0])} took longer than {timeout:.0f} s")
    if check and proc.returncode != 0:
        raise RuntimeError(f"{os.path.basename(cmd[0])} failed ({proc.returncode}): "
                           f"{(err or '')[-400:]}")


def read_fasta(path: str):
    """``(names, rows)`` from a FASTA file, rows upper-cased."""
    names, rows = [], []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                names.append(line[1:].split()[0])
                rows.append("")
            elif line:
                rows[-1] += line.upper()
    return names, rows


def write_fasta(path: str, ids: List[str], rows: List[str]) -> None:
    with open(path, "w") as fh:
        for i, r in zip(ids, rows):
            fh.write(f">{i}\n{r}\n")


def tcs(aln_path: str, work: str, length: int, timeout: Optional[float] = None,
        cancelled=None) -> np.ndarray:
    """TCS column scores from T-Coffee's score_ascii output.

    The consensus row is labelled "cons" only if the sequence names are at
    least four characters wide; T-Coffee truncates the label to their width.
    """
    out = os.path.join(work, "tcs.score_ascii")
    _run(["t_coffee", "-infile", aln_path, "-evaluate", "-output", "score_ascii",
          "-outfile", out, "-quiet"], work, timeout, cancelled=cancelled)
    digits = ""
    with open(out) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) == 2 and parts[0] == "cons" and ":" not in line:
                digits += parts[1]
    if len(digits) != length:
        raise RuntimeError(f"TCS scored {len(digits)} columns of {length}")
    return np.array([int(d) / 9.0 if d.isdigit() else np.nan for d in digits])


def zorro(aln_path: str, work: str, length: int, timeout: Optional[float] = None,
          cancelled=None) -> np.ndarray:
    """ZORRO column scores.

    ZORRO exits with status 1 even when it succeeds, so its output is checked
    instead: one score per column. It also aborts ("buffer overflow") on a
    long file path, so it is run on a copy in a short temporary directory.
    """
    out = os.path.join(work, "zorro.txt")
    with tempfile.TemporaryDirectory(prefix="z") as short, open(out, "w") as fh:
        shutil.copy(aln_path, os.path.join(short, "a.fa"))
        _run(["zorro", "a.fa"], short, timeout, stdout=fh, check=False, cancelled=cancelled)
    with open(out) as fh:
        vals = [float(x) for x in fh.read().split()]
    if len(vals) != length:
        raise RuntimeError(f"ZORRO scored {len(vals)} columns of {length}")
    return np.clip(np.array(vals) / 10.0, 0.0, 1.0)


def guidance_script() -> Optional[str]:
    """Where GUIDANCE2's ``guidance.pl`` is, or None."""
    path = os.environ.get("CRAIC_GUIDANCE") or shutil.which("guidance.pl")
    return path if path and os.path.exists(path) else None


def guidance(guidance_pl: str, seqs_path: str, aln_path: str, work: str, seqtype: str,
             length: int, threads: int = 1, bootstraps: int = 100,
             timeout: Optional[float] = None, cancelled=None) -> np.ndarray:
    """GUIDANCE2 residue-pair column scores for the given alignment.

    The alignment is passed as ``--msaFile`` and GUIDANCE2 re-aligns with MAFFT,
    so it should be a MAFFT alignment for the scores to mean what GUIDANCE2
    intends. Columns it does not score (a single residue) are nan.
    """
    out = os.path.join(work, "guidance")
    _run(["perl", guidance_pl, "--seqFile", seqs_path, "--msaFile", aln_path,
          "--msaProgram", "MAFFT", "--seqType", seqtype, "--outDir", out,
          "--proc_num", str(threads), "--bootstraps", str(bootstraps)],
         os.path.dirname(guidance_pl), timeout, cancelled=cancelled)
    path = os.path.join(out, "MSA.MAFFT.Guidance2_res_pair_col.scr")
    if not os.path.exists(path):
        std = os.path.join(out, "MSA.MAFFT.msa_set_score.std")
        if seqtype == "nuc" and os.path.exists(std) and "mismatch" in open(std).read():
            raise RuntimeError(
                "GUIDANCE2 v2.02 cannot score a nucleotide alignment it is given: it "
                "lower-cases the alignment but upper-cases its own re-alignments, "
                "then finds they differ. Changing convert_fs_to_lower_case to "
                "convert_fs_to_upper_case on line 481 of guidance.pl fixes it.")
        raise RuntimeError("GUIDANCE2 wrote no column scores")
    _, scored = read_fasta(os.path.join(out, "UserMSA.FIXED"))
    if len(scored[0]) != length:
        raise RuntimeError(f"GUIDANCE2 scored an alignment of {len(scored[0])} columns, "
                           f"not the {length} it was given")
    scores = np.full(length, np.nan)
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) == 2 and parts[0].isdigit():
                scores[int(parts[0]) - 1] = float(parts[1])
    return scores


@dataclass(frozen=True)
class Scorer:
    """One external column-scoring program, as the window offers it."""

    key: str
    label: str

    def missing(self) -> Optional[str]:
        """Why it cannot run here, or None if it can."""
        if self.key == "tcs" and not shutil.which("t_coffee"):
            return "TCS needs T-Coffee (t_coffee) on the PATH."
        if self.key == "zorro" and not (shutil.which("zorro") and
                                        (shutil.which("FastTree") or shutil.which("fasttree"))):
            return "ZORRO needs zorro and FastTree on the PATH."
        if self.key == "guidance":
            if not guidance_script():
                return ("GUIDANCE2 needs its guidance.pl on the PATH, or its path in the "
                        "CRAIC_GUIDANCE environment variable.")
            if not shutil.which("mafft"):
                return "GUIDANCE2 needs MAFFT on the PATH."
        return None

    def score(self, aln: Alignment, threads: Optional[int] = None,
              timeout: Optional[float] = None, cancelled=None) -> np.ndarray:
        """Column scores for ``aln``, in [0, 1], nan where there is none."""
        why = self.missing()
        if why:
            raise RuntimeError(why)
        ids = [f"seq{i:04d}" for i in range(aln.n_seqs)]   # wide enough for TCS's "cons"
        with tempfile.TemporaryDirectory(prefix="craic-") as work:
            aln_path = os.path.join(work, "aln.fa")
            write_fasta(aln_path, ids, [r.upper() for r in aln.rows])
            if self.key == "tcs":
                return tcs(aln_path, work, aln.length, timeout, cancelled)
            if self.key == "zorro":
                return zorro(aln_path, work, aln.length, timeout, cancelled)
            seqs_path = os.path.join(work, "seqs.fa")
            write_fasta(seqs_path, ids, [ungap(r).upper() for r in aln.rows])
            return guidance(guidance_script(), seqs_path, aln_path, work,
                            "nuc" if aln.alphabet.is_nucleotide else "aa", aln.length,
                            threads or accel.WORKERS, timeout=timeout, cancelled=cancelled)


SCORERS = {s.key: s for s in (
    Scorer("tcs", "TCS (T-Coffee)"),
    Scorer("zorro", "ZORRO"),
    Scorer("guidance", "GUIDANCE2"),
)}
