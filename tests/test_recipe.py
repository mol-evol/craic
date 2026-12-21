"""The recipe: a compact record of how an alignment was made, and its replay."""

import pytest

from craic import recipe
from craic.domain import Alignment, Alphabet


def _aln(rows, ids=None, alphabet=Alphabet.DNA, **meta):
    ids = ids or [f"s{i + 1}" for i in range(len(rows))]
    a = Alignment(list(ids), list(rows), alphabet)
    a.meta.update(meta)
    return a


# --------------------------------------------------------------------------- #
# Format
# --------------------------------------------------------------------------- #

def test_gap_patterns_round_trip():
    assert recipe.gap_pattern("AC--G") == "2r2g1r"
    assert recipe.gap_pattern("----") == "4g"
    assert recipe.fill_pattern("ACG", "2r2g1r") == "AC--G"
    with pytest.raises(ValueError):
        recipe.fill_pattern("ACGT", "2r2g1r")


def test_fingerprint_ignores_case_but_not_order_or_gaps():
    a = _aln(["AC-G", "ACTG"])
    assert recipe.fingerprint(a) == recipe.fingerprint(_aln(["ac-g", "actg"]))
    assert recipe.fingerprint(a) != recipe.fingerprint(_aln(["ACG-", "ACTG"]))
    assert recipe.fingerprint(a) != recipe.fingerprint(_aln(["ACTG", "AC-G"], ids=["s2", "s1"]))
    assert len(recipe.fingerprint(a)) == 64


def test_settings_round_trip():
    d = {"strategy": "L-INS-i (accurate, local)", "op": 1.53, "ep": 0.0,
         "maxiterate": None, "full": False, "F": True, "iterate": 5, "perm": "none"}
    assert recipe.decode_settings(recipe.encode_settings(d)) == d


def test_text_round_trip_keeps_names_with_spaces():
    a = _aln(["AC-G", "ACTG"], ids=["E coli K-12", "S. enterica"])
    r = recipe.start(a, ["file", "my seqs.fasta"])
    text = r.to_text(a)
    back = recipe.Recipe.from_text(text)
    assert back.seqs == r.seqs
    assert [name for name, _, _ in back.seqs] == ["E coli K-12", "S. enterica"]
    assert back.source == ["file", "my seqs.fasta"]
    assert back.steps == r.steps
    assert back.end == recipe.fingerprint(a)
    assert text.startswith("#CRAIC recipe 1\n")


def test_an_alignment_made_elsewhere_starts_with_its_gaps_stored():
    a = _aln(["AC-G", "ACTG"])
    r = recipe.start(a, ["file", "x.fasta"])
    assert [s.code for s in r.steps] == ["I"]
    assert r.steps[0].stored == {1: "2r1g1r", 2: "4r"}


def test_unaligned_input_starts_with_no_steps():
    a = _aln(["ACG-", "ACTG"], unaligned=True)
    assert recipe.start(a, ["file", "x.fasta"]).steps == []


def test_duplicate_names_cannot_be_recorded():
    with pytest.raises(ValueError):
        recipe.start(_aln(["ACG", "ACG"], ids=["a", "a"]), ["file", "x"])


# --------------------------------------------------------------------------- #
# Recording
# --------------------------------------------------------------------------- #

def _started(rows, **meta):
    a = _aln(rows, **meta)
    a.meta["recipe"] = recipe.start(a, ["file", "x.fasta"]).to_text()
    return a


def test_record_appends_a_step_with_the_fingerprint_after_it():
    a = _started(["AC-G", "ACTG"])
    b = _aln(["A-CG", "ACTG"])
    recipe.record(a, b, "N", ["1", "2", "+1"])
    r = recipe.of(b)
    assert r.steps[-1].code == "N" and r.steps[-1].args == ["1", "2", "+1"]
    assert r.steps[-1].fp == recipe.fingerprint(b)[:8]
    assert "recipe" not in a.meta or recipe.of(a).steps[-1].code == "I"


def test_repeated_nudges_of_one_residue_merge_and_vanish_at_zero():
    a = _started(["A--CG", "AGTCG"])
    b = _aln(["-A-CG", "AGTCG"])
    recipe.record(a, b, "N", ["1", "1", "-1"])
    c = _aln(["A--CG", "AGTCG"])
    recipe.record(b, c, "N", ["1", "1", "+1"])
    assert [s.code for s in recipe.of(c).steps] == ["I"]
    d = _aln(["-A-CG", "AGTCG"])
    recipe.record(c, d, "N", ["1", "1", "-1"])
    e = _aln(["A--CG", "AGTCG"])      # pretend a second step left is legal
    recipe.record(d, e, "N", ["1", "1", "-1"])
    assert recipe.of(e).steps[-1].args == ["1", "1", "-2"]


def _slides(rows, seqs, col, d, times, unit=1):
    """Slide rows ``seqs`` (0-based) ``times`` times, the cursor following, as
    the app does; return the alignment and its recipe."""
    from craic import editing

    a = _started(rows)
    for _ in range(times):
        b = editing.shift_rows(a, seqs, col, d, unit=unit)
        recipe.record(a, b, "S", [recipe.ranges(n + 1 for n in seqs), col + 1, f"{d:+d}"]
                      + (["unit=3"] if unit > 1 else []))
        a, col = b, col + d * unit
    return a, recipe.of(a)


def test_repeated_slides_of_the_same_sequences_merge_into_one_step():
    a, r = _slides(["ACGTACGT", "AC--GT--", "ACGTAC--"], [1], 2, +1, 3)
    assert [(s.code, s.args) for s in r.steps[1:]] == [("S", ["2", "3", "+3"])]
    assert "3 columns right" in recipe.explain(r)[-1]
    rebuilt, results = recipe.replay(r, recipe.matched_sequences(
        r, [(n, x.replace("-", "")) for n, x in zip(a.ids, a.rows)]))
    assert [x.status for x in results] == ["checked"]
    assert rebuilt.rows == a.rows


def test_repeated_left_slides_merge_too_and_other_slides_do_not():
    a, r = _slides(["A---CGT", "ACG-T--"], [0], 4, -1, 3)
    assert [s.args for s in r.steps[1:]] == [["1", "5", "-3"]]
    from craic import editing
    b = editing.shift_rows(a, [1], 2, 1)           # other sequences: a new step
    recipe.record(a, b, "S", ["2", "3", "+1"])
    assert len(recipe.of(b).steps) == 3


def test_stored_block_keeps_only_rows_with_residues():
    a = _started(["ACGT", "A---"])
    b = _aln(["A-CGT", "A----"])
    recipe.record(a, b, "R", ["2-4", "mafft", "7.5"], stored=(1, 5))
    assert recipe.of(b).steps[-1].stored == {1: "1g3r"}


def test_record_starts_a_recipe_when_there_is_none():
    a = _aln(["AC-G", "ACTG"])
    b = _aln(["ACG-", "ACTG"])
    recipe.record(a, b, "G", ["3"])
    assert [s.code for s in recipe.of(b).steps] == ["I", "G"]
    assert recipe.of(b).source == ["unknown"]


def test_explain_says_each_step_in_words():
    a = _started(["A--CG", "AGTCG"])
    b = _aln(["-A-CG", "AGTCG"])
    recipe.record(a, b, "N", ["1", "1", "-1"])
    lines = recipe.explain(recipe.of(b))
    assert "residue 1 of s1" in lines[-1] and "left" in lines[-1]


def test_a_recipe_with_its_sequences_rebuilds_its_alignment_alone(tmp_path):
    final = _curate(mafft=False)
    r = recipe.of(final)
    w = recipe.Recipe.from_text(r.to_text())
    w.steps = [s for s in w.steps if s.code != "T"]                 # before the trim
    rebuilt_working = recipe.replay(w, recipe.matched_sequences(w, SEQS))[0]
    path = tmp_path / "x.trimmed.fasta"
    side = recipe.write(str(path), final, rebuilt_working)
    assert side.endswith("x.trimmed.craic.txt")
    text = open(side).read()
    assert "\n#sequences\n>alpha\n" in text
    back = recipe.Recipe.from_text(text)
    assert back.sequences == [(n, s) for n, s in SEQS]
    assert recipe.load(side).rows == final.rows


def test_sidecar_path():
    assert recipe.sidecar_path("/a/b/aln.fasta") == "/a/b/aln.craic.txt"


# --------------------------------------------------------------------------- #
# What the record needs from the rest of CRAIC
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("key", ["mafft", "muscle", "clustalo", "probcons", "prank"])
def test_outside_aligners_report_a_version(key):
    from craic import engines
    eng = engines.get_engine(key)
    if not eng.available():
        pytest.skip(f"{key} not installed")
    v = engines.engine_version(eng)
    assert v != "unknown" and v[0].isdigit()


def test_the_built_in_aligner_reports_crais_version():
    from craic import __version__, engines
    assert engines.engine_version(engines.BuiltinProgressive()) == __version__
    assert engines.engine_version(engines.CodonAware(engines.BuiltinProgressive())) == __version__


def test_alternatives_say_how_they_were_made():
    from craic.ambiguity import sandbox
    from craic.engines import BuiltinProgressive
    a = _aln(["ATGAAACCCGGG", "ATGAAA---GGG", "ATG---CCCGGG"])
    alts = sandbox.alternatives(a, 0, 12, [BuiltinProgressive()],
                                params_by_key={"builtin": {"effort": "min"}})
    assert alts[0].key == "builtin" and alts[0].params == {"effort": "min"}
    assert alts[0].short == "builtin"
    grid = [x for x in alts if "gap prob" in x.label]
    assert grid and grid[0].params["delta"] in (0.01, 0.05)
    assert grid[0].short.startswith("builtin@")


def test_removing_gap_columns_keeps_residues_outside_the_codons():
    from craic import editing
    from craic.domain import CodingSpec
    # frame 1: column 0 is outside every codon, and so are the tail columns
    rows = ["AATGAAA---GA", "C---AAACCC--", "GATG---CCC-T"]
    a = Alignment(["x", "y", "z"], rows, Alphabet.DNA, coding=CodingSpec(1, 1))
    assert a.is_codon_aware()
    b = editing.remove_gap_columns(a, codon=True)
    assert [r.replace("-", "") for r in b.rows] == [r.replace("-", "") for r in rows]
    plain = editing.remove_gap_columns(_aln(["A-C", "G-T"]))
    assert plain.rows == ["AC", "GT"]


def test_residue_numbers_and_columns():
    from craic import editing
    assert editing.residue_number("A--CG", 3) == 2
    assert editing.residue_column("A--CG", 2) == 3


# --------------------------------------------------------------------------- #
# Replay
# --------------------------------------------------------------------------- #

SEQS = [("alpha", "ATGAAACCCGGGTTTAAACCCGGG"), ("beta", "ATGAAACCGGGTTTAAACCCGGG"),
        ("gamma", "ATGAAACCCGGGTTAAACCCGGGAAA"), ("delta", "ATGCCCGGGTTTAAACCCGGG")]


def _unaligned():
    width = max(len(s) for _, s in SEQS)
    a = Alignment([n for n, _ in SEQS], [s.ljust(width, "-") for _, s in SEQS], Alphabet.DNA)
    a.meta["unaligned"] = True
    a.meta["recipe"] = recipe.start(a, ["file", "seqs.fasta"]).to_text()
    return a


def _curate(mafft=True):
    """Do a little of everything the app records, recording each step as the app does."""
    import numpy as np
    from craic import editing, engines
    from craic.ambiguity import reliability as rel, sandbox

    a = _unaligned()
    eng = engines.BuiltinProgressive()
    settings = {"effort": "min"}
    b = eng.align(list(SEQS), Alphabet.DNA, **settings)
    recipe.record(a, b, "A", ["builtin", engines.engine_version(eng),
                              *recipe.encode_settings(settings)], stored=(0, b.length))
    a = b
    if mafft and engines.MafftEngine().available():
        alts = sandbox.alternatives(a, 2, 12, [engines.MafftEngine()])
        alt = next(x for x in alts if x.key == "mafft")
        b = sandbox.splice(a, 2, 12, alt.block)
        width = alt.block.length
        recipe.record(a, b, "R", ["3-12", "mafft", engines.engine_version(engines.MafftEngine()),
                                  *recipe.encode_settings(alt.params),
                                  "from=" + ",".join(x.short for x in alts)],
                      stored=(2, 2 + width))
        a = b
    b = editing.realign_rows(a, [1], 0, 10)
    if b is not None:
        width = b.length - (a.length - 10)
        recipe.record(a, b, "Q", ["1-10", "2", "0"], stored=(0, width))
        a = b
    b = editing.insert_gap_column(a, 5)
    recipe.record(a, b, "G", ["6"]); a = b
    row = a.rows[0]
    col = next(c for c in range(1, len(row)) if row[c] != "-" and row[c - 1] == "-")
    b = editing.move_residue(a, 0, col, -1)
    recipe.record(a, b, "N", ["1", str(editing.residue_number(row, col)), "-1"]); a = b
    b = editing.shift_rows(a, [2, 3], 4, 1)
    recipe.record(a, b, "S", ["3-4", "5", "+1"]); a = b
    empty = next((c for c in range(a.length) if all(r[c] == "-" for r in a.rows)), None)
    if empty is not None:
        b = editing.delete_column(a, empty)
        recipe.record(a, b, "X", [str(empty + 1)]); a = b
    b = editing.insert_gap_column(a, 0)
    recipe.record(a, b, "G", ["1"]); a = b
    b = editing.remove_gap_columns(a)
    recipe.record(a, b, "Z", []); a = b
    order = [3, 1, 0, 2]
    b = Alignment([a.ids[i] for i in order], [a.rows[i] for i in order], a.alphabet,
                  meta=dict(a.meta))
    recipe.record(a, b, "O", ["similarity", ",".join(str(i + 1) for i in order)]); a = b
    b = rel.with_residue_mask(a, {"alpha": [0, 1, 2]})
    recipe.record(a, b, "K", ["+", "1:1-3"]); a = b
    keep = np.array([c % 5 != 0 for c in range(a.length)])
    b = rel.apply_mask(rel.apply_residue_mask(a), keep)
    recipe.record(a, b, "T", ["gappyout", "keep=" + recipe.runs(keep, "k", "d")])
    return b


def test_a_curated_alignment_replays_exactly():
    final = _curate()
    r = recipe.of(final)
    rebuilt, results = recipe.replay(r, recipe.matched_sequences(r, SEQS))
    assert [x.status for x in results] == ["checked"] * len(results), results
    assert recipe.fingerprint(rebuilt) == recipe.fingerprint(final)
    assert {"A", "Q", "N", "S", "G", "Z", "O", "K", "T"} <= {x.code for x in results}


def test_replay_works_from_the_final_alignment_s_residues():
    final = _curate(mafft=False)
    r = recipe.of(final)
    # The export masked residues as N, so take the residues from before masking:
    # here, the sequences as given, in another order and in lower case.
    seqs = [(n, s.lower()) for n, s in reversed(SEQS)]
    rebuilt, results = recipe.replay(r, recipe.matched_sequences(r, seqs))
    assert all(x.status == "checked" for x in results)


def test_wrong_or_missing_sequences_are_named():
    r = recipe.of(_curate(mafft=False))
    with pytest.raises(ValueError, match="missing"):
        recipe.matched_sequences(r, SEQS[:3])
    with pytest.raises(ValueError, match="different residues"):
        recipe.matched_sequences(r, [(n, s + "A") if n == "beta" else (n, s) for n, s in SEQS])


def test_an_aligner_that_is_not_here_is_restored_and_later_steps_still_check():
    final = _curate(mafft=False)
    text = recipe.of(final).to_text().replace("A builtin ", "A notaprogram ", 1)
    r = recipe.Recipe.from_text(text)
    _, results = recipe.replay(r, recipe.matched_sequences(r, SEQS))
    assert results[0].status == "restored" and "not installed" in results[0].detail
    assert all(x.status == "checked" for x in results[1:])


def test_a_different_version_reports_the_difference_and_carries_on():
    final = _curate(mafft=False)
    r = recipe.of(final)
    r.steps[0].args[1] = "0.0.1"            # pretend an old CRAIC made it
    r.steps[0].args[2] = "effort=max"       # with settings that give another answer
    _, results = recipe.replay(r, recipe.matched_sequences(r, SEQS))
    assert results[0].status in ("checked", "differs")
    if results[0].status == "differs":
        assert "columns differ" in results[0].detail and "pip install craic-msa==0.0.1" in results[0].detail
    assert all(x.status == "checked" for x in results[1:])


def test_a_tampered_hand_step_fails_and_replay_stops():
    final = _curate(mafft=False)
    r = recipe.of(final)
    g = next(s for s in r.steps if s.code == "G")
    g.args[0] = "2" if g.args[0] != "2" else "3"
    _, results = recipe.replay(r, recipe.matched_sequences(r, SEQS))
    assert results[-1].status == "failed" and results[-1].code == "G"


def test_an_edit_outside_craic_is_recorded_on_open(tmp_path):
    from craic import io
    final = _curate(mafft=False)
    r = recipe.of(final)
    work = recipe.replay(r, recipe.matched_sequences(r, SEQS))[0]
    path = tmp_path / "aln.fasta"
    # the recipe up to before the export, saved beside the working alignment
    r.steps = [s for s in r.steps if s.code != "T"]
    working, _ = recipe.replay(r, recipe.matched_sequences(r, SEQS))
    io.save_alignment(str(path), working)
    (tmp_path / "aln.craic.txt").write_text(r.to_text(working))
    same = io.load_alignment(str(path))
    assert recipe.attach(same, str(path)) == ""
    # now someone tidies it in another program
    rows = list(working.rows)
    rows[0] = rows[0].replace("-", "", 1) + "-"
    io.save_alignment(str(path), Alignment(list(working.ids), rows, working.alphabet))
    edited = io.load_alignment(str(path))
    msg = recipe.attach(edited, str(path))
    assert "changed outside CRAIC" in msg
    r2 = recipe.of(edited)
    assert r2.steps[-1].code == "E"
    rebuilt, results = recipe.replay(r2, recipe.matched_sequences(r2, SEQS))
    assert all(x.status == "checked" for x in results)
    assert recipe.fingerprint(rebuilt) == recipe.fingerprint(edited)
    assert work is not None


def test_simulated_sequences_come_back_from_their_settings():
    from craic import simulate
    d = simulate.simulate(taxa=5, root_len=60, seed=29)
    width = max(len(s) for _, s in d["seqs"])
    a = Alignment([n for n, _ in d["seqs"]], [s.ljust(width, "-") for _, s in d["seqs"]],
                  Alphabet.DNA)
    a.meta["unaligned"] = True
    r = recipe.start(a, ["simulate", *recipe.encode_settings({"taxa": 5, "root_len": 60, "seed": 29})])
    back = recipe.Recipe.from_text(r.to_text())
    assert recipe.matched_sequences(back, recipe.simulated_sequences(back))


# --------------------------------------------------------------------------- #
# The command line
# --------------------------------------------------------------------------- #

def _cli(*argv):
    from craic import cli
    try:
        cli.main(list(argv))
    except SystemExit as exc:
        return exc.code
    return 0


def test_align_then_trim_then_replay_on_the_command_line(tmp_path, capsys):
    from craic import io
    seqs = tmp_path / "seqs.fasta"
    io.write_fasta(str(seqs), [n for n, _ in SEQS], [s for _, s in SEQS])
    aln = tmp_path / "aln.fasta"
    assert _cli("align", str(seqs), "-o", str(aln), "--effort", "min") == 0
    assert (tmp_path / "aln.craic.txt").exists()
    trimmed = tmp_path / "trimmed.fasta"
    assert _cli("trim", str(aln), "-o", str(trimmed)) == 0
    text = (tmp_path / "trimmed.craic.txt").read_text()
    assert "\nA builtin " in text and "\nT gappyout keep=" in text
    capsys.readouterr()
    assert _cli("replay", str(tmp_path / "trimmed.craic.txt")) == 0
    out = capsys.readouterr().out
    assert "matches the recorded one exactly" in out
    # from the final alignment instead of the input
    assert _cli("replay", str(tmp_path / "trimmed.craic.txt"), str(aln)) == 0
    assert _cli("replay", str(tmp_path / "trimmed.craic.txt"), "--explain") == 0
    assert "were aligned in CRAIC" in capsys.readouterr().out
    # the recipe holds the sequences, so it replays with the input gone
    seqs.unlink()
    assert _cli("replay", str(tmp_path / "trimmed.craic.txt"), "-o", str(tmp_path / "again.fasta")) == 0
    assert (io.load_alignment(str(tmp_path / "again.fasta")).rows
            == io.load_alignment(str(trimmed)).rows)
    # and a .craic.txt can be the input to another command
    assert _cli("trim", str(tmp_path / "aln.craic.txt"), "--method", "strict",
                "-o", str(tmp_path / "strict.fasta")) == 0
    assert "\nT strict keep=" in (tmp_path / "strict.craic.txt").read_text()


def test_replay_exits_1_when_a_step_does_not_reproduce(tmp_path, capsys):
    from craic import io
    seqs = tmp_path / "seqs.fasta"
    io.write_fasta(str(seqs), [n for n, _ in SEQS], [s for _, s in SEQS])
    aln = tmp_path / "aln.fasta"
    _cli("align", str(seqs), "-o", str(aln), "--effort", "min")
    side = tmp_path / "aln.craic.txt"
    side.write_text(side.read_text().replace("effort=min", "effort=max"))
    capsys.readouterr()
    code = _cli("replay", str(side))
    out = capsys.readouterr().out
    assert ("differs" in out and code == 1) or ("checked" in out and code == 0)


# --------------------------------------------------------------------------- #
# The app
# --------------------------------------------------------------------------- #

def test_a_curation_in_the_app_is_saved_beside_the_alignment_and_replays(tmp_path, monkeypatch):
    import os
    pytest.importorskip("PySide6")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication, QFileDialog, QMessageBox
    from craic import io
    from craic.ambiguity import sandbox, trimming
    from craic.engines import BuiltinProgressive
    from craic.gui.app import CraicWindow

    QApplication.instance() or QApplication([])
    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: None)
    seqs = tmp_path / "seqs.fasta"
    io.write_fasta(str(seqs), [n for n, _ in SEQS], [s for _, s in SEQS])
    win = CraicWindow()
    win.open_path(str(seqs))

    # Align, as the Align button does but without the worker thread.
    eng = BuiltinProgressive()
    params = {**win._params_for(eng), "effort": "min"}
    win._align_args = recipe.engine_args(eng, params, Alphabet.DNA)
    win._on_aligned(eng.align(win._source_records(), Alphabet.DNA, **params))
    # Nudge a residue that has a gap to its left.
    row = win.aln.rows[1]
    col = next(c for c in range(1, len(row)) if row[c] != "-" and row[c - 1] == "-")
    win._last_probe = (1, sum(ch != "-" for ch in row[:col]))
    win._edit_nudge(-1)
    win.canvas.select_nt_range(3, 4)
    win._edit_insert_gap_col()
    win.canvas.set_selected_rows({1})
    win.canvas.select_nt_range(0, 10)
    win._realign_selected_rows()
    win.sandbox.set_region(2, 12)
    win.sandbox._on_alts(sandbox.alternatives(win.aln, 2, 12, [eng],
                                              params_by_key={"builtin": params}))
    win.sandbox.alt_list.setCurrentRow(0)
    win.sandbox._apply()
    win._sort_by_similarity()
    win.canvas.set_selected_rows({0})
    win.canvas.select_nt_range(0, 3)
    win._mask_selected_residues(True)

    out = tmp_path / "curated.fasta"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(out), ""))
    win._save()
    side = tmp_path / "curated.craic.txt"
    r = recipe.Recipe.from_text(side.read_text())
    codes = [s.code for s in r.steps]
    assert codes[0] == "A" and {"N", "G", "R", "O", "K"} <= set(codes), codes
    assert r.end == recipe.fingerprint(io.load_alignment(str(out)))
    _, results = recipe.replay(r, recipe.matched_sequences(r, io.read_records(str(seqs))))
    assert all(x.status == "checked" for x in results), results

    # The trimmed export gets its own recipe, ending in the trim.
    win._apply_binary_trim(trimming.gappyout_mask, "gappyout")
    masked = tmp_path / "masked.fasta"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(masked), ""))
    win._export_masked()
    assert win._default_name("trimmed", ".fasta") == str(tmp_path / "curated.trimmed.fasta")
    rm = recipe.Recipe.from_text((tmp_path / "masked.craic.txt").read_text())
    assert [n for n, _ in rm.sequences] == [n for n, _ in SEQS]    # every residue, untrimmed
    assert rm.steps[-1].code == "T" and rm.steps[-1].args[0] == "gappyout"
    rebuilt, results = recipe.replay(rm, recipe.matched_sequences(rm, io.read_records(str(seqs))))
    assert all(x.status == "checked" for x in results)
    assert recipe.fingerprint(rebuilt) == rm.end

    # Opening the saved alignment carries its recipe on.
    win2 = CraicWindow()
    win2.open_path(str(out))
    assert recipe.of(win2.aln).steps == r.steps
    # …and so does the recipe on its own, rebuilt with nothing realigned
    win3 = CraicWindow()
    win3.open_path(str(side))
    assert win3.aln.rows == win2.aln.rows and recipe.of(win3.aln).steps == r.steps


def test_codon_aware_steps_and_pins_replay():
    from craic import editing, engines

    coding = [("a", "ATGAAACCCGGGTTTTAA"), ("b", "ATGAAAGGGTTTTAA"),
              ("c", "ATGAAACCCAAAGGGTTTTAA"), ("d", "ATGCCCGGGTTTTA")]   # d: incomplete codon
    a = recipe.unaligned(coding, Alphabet.DNA)
    a.meta["recipe"] = recipe.start(a, ["file", "coding.fasta"]).to_text()
    eng = engines.CodonAware(engines.BuiltinProgressive(), table=11)
    params = {"effort": "min"}
    b = eng.align(coding, Alphabet.DNA, **params)
    recipe.record(a, b, "A", recipe.engine_args(eng, params, Alphabet.PROTEIN),
                  stored=(0, b.length))
    c = editing.shift_rows(b, [1], 3, 1, unit=3, keep_coding=True)
    recipe.record(b, c, "S", ["2", "4", "+1", "unit=3"])
    d = editing.remove_gap_columns(c, codon=True)
    recipe.record(c, d, "Z", [f"codon={c.coding.frame}"])
    pins = [0, 1, 2]
    p = editing.anchored_realign(d, pins, engines.BuiltinProgressive(), **params)
    recipe.record(d, p, "P", [recipe.ranges(x + 1 for x in pins),
                              *recipe.engine_args(engines.BuiltinProgressive(), params, Alphabet.DNA)],
                  stored=(0, p.length))
    r = recipe.of(p)
    assert "codon=11" in r.steps[0].args
    rebuilt, results = recipe.replay(r, recipe.matched_sequences(r, coding))
    assert [x.status for x in results] == ["checked"] * 4, results
    assert recipe.fingerprint(rebuilt) == recipe.fingerprint(p)
    assert [ungap(x) for x in rebuilt.rows] == [s for _, s in coding]


def ungap(row):
    return row.replace("-", "")


# --------------------------------------------------------------------------- #
# The same answer on every computer
# --------------------------------------------------------------------------- #

#: Fingerprints of the built-in aligner's output on the bundled examples, made on
#: Linux. The tests run on Linux, macOS and Windows, with the Rust core and with
#: the NumPy fallback; if one of them gives a different alignment, a recipe made
#: there would not replay exactly here, and this test says so.
SAME_EVERYWHERE = {
    ("rrna_loops.fasta", False, "min"): "8d26e67d2a4479db",
    ("rrna_loops.fasta", False, "med"): "2114a2312788effc",
    ("rrna_loops.fasta", False, "max"): "3afac42ec1c40d80",
    ("coding_genes.fasta", False, "med"): "61663be921d429cc",
    ("coding_genes.fasta", True, "med"): "ac69812120ce119a",     # protein, via codons
    ("coding_genes.fasta", True, "max"): "71ffe23b8e5af0ba",
}


@pytest.mark.parametrize("name,codon,effort", list(SAME_EVERYWHERE))
def test_the_built_in_aligner_gives_the_same_alignment_on_every_computer(name, codon, effort):
    import os
    from craic import accel, engines, io
    from craic.domain import detect_alphabet

    path = os.path.join(os.path.dirname(__file__), "..", "examples", name)
    recs = [(n, s.replace("-", "")) for n, s in io.read_records(path)]
    eng = engines.BuiltinProgressive()
    if codon:
        eng = engines.CodonAware(eng)
    aln = eng.align(recs, detect_alphabet([s for _, s in recs]), effort=effort)
    got = recipe.fingerprint(aln)[:16]
    assert got == SAME_EVERYWHERE[(name, codon, effort)], (
        f"the built-in aligner ({accel.backend()} core) gives a different alignment "
        f"of {name} here than on Linux, so recipes would not replay exactly across "
        "computers")
