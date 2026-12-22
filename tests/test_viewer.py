"""The web viewer (docs/viewer) rebuilds recipes in JavaScript. Here it is run on
the same recipes as :func:`craic.recipe.replay`, and must give the same alignment
after every step. Skipped where Node is not installed."""

import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from craic import CITATION, recipe
from craic.domain import Alignment, Alphabet
from test_recipe import SEQS, _curate

VIEWER = Path(__file__).parent.parent / "docs" / "viewer" / "recipe.js"
NODE = shutil.which("node")
pytestmark = pytest.mark.skipif(NODE is None, reason="Node is not installed")

SCRIPT = """
const R = require(process.argv[1]);
let text = ''; process.stdin.on('data', d => text += d).on('end', async () => {
  try {
    const out = await R.replay(R.parse(text));
    console.log(JSON.stringify({ matches: out.matches, frames: out.frames.map(f => ({
      code: f.step && f.step.code, status: f.status, match: f.match, detail: f.detail,
      ids: f.state.ids, rows: f.state.rows, origin: f.state.origin.map(o => o && [...o]) })) }));
  } catch (e) { console.log(JSON.stringify({ error: e.message })); }
});
"""


def in_browser(text):
    out = subprocess.run([NODE, "-e", SCRIPT, str(VIEWER)], input=text, capture_output=True,
                         text=True, encoding="utf-8", check=True)
    return json.loads(out.stdout)


def full_text(final, sequences=None):
    """The recipe as the file holds it, with its sequences."""
    source = recipe.unaligned(sequences, final.alphabet) if sequences else final
    return recipe.of(final).to_text(final, source)


def same_at_every_step(text):
    """The codes of the steps, once each has given the same alignment in both."""
    got = in_browser(text)
    assert "error" not in got, got
    r = recipe.Recipe.from_text(text)
    seqs = recipe.matched_sequences(r, r.sequences)
    steps = list(r.steps)
    starts_aligned = bool(steps) and steps[0].code == "I"
    frames = got["frames"]
    assert len(frames) == len(steps) + (0 if starts_aligned else 1)
    for n, frame in enumerate(frames, 1 if starts_aligned else 0):
        r.steps = steps[:n]
        aln, results = recipe.replay(r, seqs, rerun=False)
        assert frame["ids"] == aln.ids and frame["rows"] == aln.rows, (n, frame["code"])
        if results:
            assert frame["status"] == results[-1].status, (n, frame)
        if n:
            assert frame["match"] is True, (n, frame)
    assert got["matches"] is True
    return [s.code for s in steps]


def test_a_curated_alignment_is_rebuilt_the_same_way():
    codes = same_at_every_step(full_text(_curate(), SEQS))
    assert {"A", "Q", "N", "S", "G", "Z", "O", "K", "T"} <= set(codes)


def test_codon_steps_pins_and_left_slides():
    from craic import editing, engines

    coding = [("a", "ATGAAACCCGGGTTTTAA"), ("b", "ATGAAAGGGTTTTAA"),
              ("c", "ATGAAACCCAAAGGGTTTTAA"), ("d", "ATGCCCGGGTTTTA")]
    a = recipe.unaligned(coding, Alphabet.DNA)
    a.meta["recipe"] = recipe.start(a, ["file", "coding.fasta"]).to_text()
    eng = engines.CodonAware(engines.BuiltinProgressive(), table=11)
    b = eng.align(coding, Alphabet.DNA, effort="min")
    recipe.record(a, b, "A", recipe.engine_args(eng, {"effort": "min"}, Alphabet.PROTEIN),
                  stored=(0, b.length))
    c = editing.shift_rows(b, [1], 3, 1, unit=3, keep_coding=True)
    recipe.record(b, c, "S", ["2", "4", "+1", "unit=3"])
    c2 = editing.shift_rows(c, [1], 6, 1, unit=3, keep_coding=True)
    recipe.record(c, c2, "S", ["2", "7", "+1", "unit=3"])          # one step of two slides
    c = c2
    for col in (9, 6):                                             # and two back again
        d = editing.shift_rows(c, [1], col, -1, unit=3, keep_coding=True)
        recipe.record(c, d, "S", ["2", str(col + 1), "-1", "unit=3"])
        c = d
    e = editing.remove_gap_columns(d, codon=True)
    recipe.record(d, e, "Z", [f"codon={d.coding.frame}"])
    p = editing.anchored_realign(e, [0, 1, 2], engines.BuiltinProgressive(), effort="min")
    recipe.record(e, p, "P", ["1-3", *recipe.engine_args(
        engines.BuiltinProgressive(), {"effort": "min"}, Alphabet.DNA)], stored=(0, p.length))
    codes = same_at_every_step(full_text(p))
    assert codes == ["A", "S", "S", "Z", "P"]


def test_an_alignment_made_elsewhere_with_awkward_names_masks_and_edits():
    from craic import editing
    from craic.ambiguity import reliability as rel

    a = Alignment(["E. coli 'K12'", 'say "hi"', "Ünï"], ["MK--LV-", "MKA-LVW", "M--ALV-"],
                  Alphabet.PROTEIN)
    recipe.adopt_legacy(a, "test")
    b = editing.insert_gap_column(a, 2)
    recipe.record(a, b, "G", ["3"])
    c = editing.delete_column(b, 2)
    recipe.record(b, c, "X", ["3"])
    d = editing.move_residue(editing.move_residue(c, 0, 4, -1), 0, 3, -1)
    recipe.record(c, d, "N", ["1", "3", "-2"])
    e = Alignment([d.ids[2], d.ids[0], d.ids[1]], ["MALV---", "MKLV---", "MKALVW-"], d.alphabet,
                  meta=dict(d.meta))
    recipe.record(d, e, "E", ["out side.fasta", "order=3,1,2"], stored=(0, 7))
    f = rel.with_residue_mask(e, {e.ids[1]: [0, 1, 3], e.ids[2]: [2]})
    recipe.record(e, f, "K", ["+", "1:1-2,4", "2:3", "rule=Match probability < 0.5"])
    g = rel.with_residue_mask(f, {e.ids[1]: [0, 3], e.ids[2]: [2]})
    recipe.record(f, g, "K", ["-", "1:2"])
    t = rel.apply_residue_mask(g)
    recipe.record(g, t, "T", ["residue-mask", "keep=7k"])
    assert "X" in t.rows[1]
    codes = same_at_every_step(full_text(t, [(i, row.replace("-", "")) for i, row in
                                             zip(a.ids, a.rows)]))
    assert codes == ["I", "G", "X", "N", "E", "K", "K", "T"]


def test_trimming_remembers_which_residues_were_kept():
    a = Alignment(["x", "y"], ["ACG-T", "A-GGT"], Alphabet.DNA)
    recipe.adopt_legacy(a, "test")
    from craic.ambiguity import reliability as rel
    import numpy as np
    b = rel.apply_mask(a, np.array([True, False, True, False, True]))
    recipe.record(a, b, "T", ["gappyout", "keep=1k1d1k1d1k"])
    c = Alignment(["y", "x"], b.rows[::-1], b.alphabet, meta=dict(b.meta))
    recipe.record(b, c, "O", ["name", "2,1"])
    frames = in_browser(full_text(c, [("x", "ACGT"), ("y", "AGGT")]))["frames"]
    assert frames[1]["origin"] == [[0, 2, 3], [0, 1, 3]]
    assert frames[2]["origin"] == [[0, 1, 3], [0, 2, 3]]


def test_a_changed_step_or_sequence_is_reported():
    text = full_text(_curate(mafft=False), SEQS)
    lines = text.splitlines()
    at = next(i for i, line in enumerate(lines) if line.startswith("G "))
    tampered = "\n".join(lines[:at] + ["G 1" + lines[at][lines[at].index("  @"):]]
                         + lines[at + 1:]) + "\n"
    got = in_browser(tampered)
    assert got["frames"][-1]["status"] == "failed" and got["matches"] is False
    head, _, tail = text.partition("#sequences")
    assert "alpha" in in_browser(head + "#sequences" + tail.replace("ATGAAACCCGGGTTTAAACCCGGG",
                                                                    "TTGAAACCCGGGTTTAAACCCGGG", 1))["error"]
    assert "no sequences" in in_browser(head)["error"]
    assert "not a CRAIC recipe" in in_browser(">a\nACGT\n")["error"]


def test_the_viewer_gives_the_current_citation():
    page = (VIEWER.parent / "index.html").read_text(encoding="utf-8")
    shown = re.search(r'<p class="citation">(.*?)</p>', page, re.S).group(1)
    assert " ".join(re.sub(r"<[^>]+>", "", shown).split()) in " ".join(CITATION.replace("doi: ", "").split())
