/* Reads a CRAIC recipe (.craic.txt) and rebuilds its alignment, one step at a time.
 *
 * The same steps as craic/recipe.py with rerun=False: an aligner's step is taken
 * from the result stored in the file, and a hand step is redone. After every step
 * the alignment's fingerprint is compared with the one recorded.
 * tests/test_viewer.py runs this file and recipe.py on the same recipes.
 */
"use strict";

const CraicRecipe = (() => {
  const FORMAT = 1;
  const SHORT = 8;                       // characters of the fingerprint on each step

  // ------------------------------------------------------------------ text --

  /** Split a line as Python's shlex does: spaces separate, quotes hold together. */
  function words(line) {
    const out = [];
    let word = null, quote = "";
    for (let i = 0; i < line.length; i++) {
      const c = line[i];
      if (quote) {
        if (c === quote) quote = "";
        else if (c === "\\" && quote === '"' && '"\\'.includes(line[i + 1])) word += line[++i];
        else word += c;
      } else if (c === "'" || c === '"') { quote = c; word ??= ""; }
      else if (c === "\\") word = (word ?? "") + (line[++i] ?? "");
      else if (/\s/.test(c)) { if (word !== null) out.push(word); word = null; }
      else word = (word ?? "") + c;
    }
    if (word !== null) out.push(word);
    return out;
  }

  /** The first n - 1 words of a line, then all the rest of it. */
  function fields(line, n) {
    const out = [];
    for (; n > 1; n--) {
      const at = line.indexOf(" ");
      out.push(line.slice(0, at));
      line = line.slice(at + 1);
    }
    return [...out, line];
  }

  function parse(text) {
    const lines = text.replace(/^\ufeff/, "").split(/\r\n|\r|\n/);
    if (!lines[0].startsWith("#CRAIC recipe")) throw new Error("This is not a CRAIC recipe.");
    const version = Number(lines[0].split(/\s+/)[2]);
    if (version > FORMAT) {
      throw new Error(`This recipe uses format ${version}. This page reads format ${FORMAT}.`);
    }
    const r = { alphabet: "", source: "", made: "", seqs: [], steps: [], key: {}, notes: [],
                end: "", sequences: [] };
    let inSequences = false;
    for (const line of lines.slice(1)) {
      if (!line.trim()) continue;
      if (inSequences) {
        if (line[0] === ">") r.sequences.push([line.slice(1).trim(), ""]);
        else if (r.sequences.length) r.sequences.at(-1)[1] += line.trim();
      } else if (line.startsWith("#sequences")) inSequences = true;
      else if (line.startsWith("#made ")) r.made = line.slice(6);
      else if (line.startsWith("#in ")) [r.alphabet, r.source] = fields(line.slice(4), 2);
      else if (line.startsWith("#seq ")) {
        const [, , length, fp, name] = fields(line, 5);
        r.seqs.push({ name, length: Number(length), fp });
      } else if (line.startsWith("#key ")) r.key[line[5]] = line.slice(6).trim();
      else if (line.startsWith("#note ")) r.notes.push(line.slice(6));
      else if (line.startsWith("#end ")) r.end = line.slice(5).trim();
      else if (line[0] === "#") continue;
      else if (line.startsWith("= ")) {
        const [, n, pattern] = line.split(/\s+/);
        r.steps.at(-1).stored.set(Number(n), pattern);
      } else {
        const args = words(line);
        const fp = /^@.{8}$/.test(args.at(-1)) ? args.pop().slice(1) : "";
        r.steps.push({ code: args[0], args: args.slice(1), fp, stored: new Map(), line });
      }
    }
    return r;
  }

  /** "1-3,7" -> [1, 2, 3, 7] */
  function unranges(text) {
    return text.split(",").filter(Boolean).flatMap(part => {
      const [a, b = a] = part.split("-").map(Number);
      return Array.from({ length: b - a + 1 }, (_, i) => a + i);
    });
  }

  /** "2r1g" -> [true, true, false] */
  function unruns(text, on) {
    const out = [];
    for (const [, n, k] of text.matchAll(/(\d+)([a-z])/g)) {
      for (let i = 0; i < n; i++) out.push(k === on);
    }
    return out;
  }

  /** The value of `name=value` among a step's arguments, or "". */
  function setting(args, name) {
    const found = args.find(a => a.startsWith(name + "="));
    return found ? found.slice(name.length + 1) : "";
  }

  // ---------------------------------------------------------- fingerprints --

  async function sha256(text) {
    const hash = await crypto.subtle.digest("SHA-256", new TextEncoder().encode(text));
    return [...new Uint8Array(hash)].map(b => b.toString(16).padStart(2, "0")).join("");
  }

  const fingerprint = s =>
    sha256(s.ids.map((id, i) => `${id}\t${s.rows[i].toUpperCase()}\n`).join(""));

  // ----------------------------------------------------------------- steps --
  // A state is one alignment: ids, rows, the masked residues of each sequence, and
  // `origin`, which says for a trimmed row which residues of the sequence are left
  // (null while they all are).

  const ungap = row => row.replace(/[-.?]/g, "");
  const gaps = n => "-".repeat(Math.max(0, n));

  function fill(residues, pattern) {
    const flags = unruns(pattern, "r");
    if (flags.filter(Boolean).length !== residues.length) {
      throw new Error("the stored result does not fit the sequences");
    }
    let i = 0;
    return flags.map(f => (f ? residues[i++] : "-")).join("");
  }

  /** The rows a step stored, for sequences `ids` with these residues. */
  function storedRows(step, r, ids, residues) {
    const width = unruns(step.stored.values().next().value, "r").length;
    return ids.map((id, i) => {
      const pattern = step.stored.get(r.number.get(id));
      return pattern ? fill(residues[i], pattern) : gaps(width);
    });
  }

  function dropTrailingGaps(rows, limit) {
    for (; limit > 0 && rows.every(s => s.length > 1 && s.endsWith("-")); limit--) {
      rows = rows.map(s => s.slice(0, -1));
    }
    return rows;
  }

  const emptyColumn = (rows, c) => rows.every(s => s[c] === "-");
  const pick = (row, columns) => columns.map(c => row[c]).join("");

  /** Columns [c0, c1) replaced by the result an aligner gave. */
  function restore(state, step, r, c0, c1) {
    if (!step.stored.size) throw new Error("the recipe holds no result for this step");
    const block = storedRows(step, r, state.ids, state.rows.map(s => ungap(s.slice(c0, c1))));
    return state.rows.map((s, i) => s.slice(0, c0) + block[i] + s.slice(c1));
  }

  /** The rows after one slide of the rows in `chosen` at column `col`. */
  function slide(rows, chosen, col, direction, unit) {
    const pad = gaps(unit);
    if (direction > 0) {
      return dropTrailingGaps(rows.map((s, i) =>
        (chosen.has(i) ? s.slice(0, col) + pad + s.slice(col) : s + pad)), unit);
    }
    const from = col - unit;
    if (from < 0 || [...chosen].some(i => rows[i].slice(from, col) !== pad)) {
      throw new Error("there is no gap to slide into");
    }
    return rows.map((s, i) => (chosen.has(i) ? s.slice(0, from) + s.slice(col) + pad : s));
  }

  /** What each step code does to a state: returns the parts that change. */
  const APPLY = {
    A: (s, step, r) => ({ rows: restore(s, step, r, 0, s.rows[0].length) }),
    P: (s, step, r) => ({ rows: restore(s, step, r, 0, s.rows[0].length) }),
    R(s, step, r) {
      const [a, b] = step.args[0].split("-").map(Number);
      return { rows: restore(s, step, r, a - 1, b) };
    },
    Q: (s, step, r) => APPLY.R(s, step, r),

    N(s, step, r, rowOf) {
      const row = rowOf(step.args[0]), number = Number(step.args[1]), k = Number(step.args[2]);
      const chars = [...s.rows[row]], d = Math.sign(k);
      let col = -1;
      for (let seen = 0; seen < number;) if (chars[++col] !== "-") seen++;
      for (let i = 0; i < Math.abs(k); i++, col += d) {
        if (chars[col + d] !== "-") throw new Error("there is no gap to move into");
        [chars[col], chars[col + d]] = [chars[col + d], chars[col]];
      }
      return { rows: s.rows.map((x, i) => (i === row ? chars.join("") : x)) };
    },
    S(s, step, r, rowOf) {
      const chosen = new Set(unranges(step.args[0]).map(rowOf));
      const unit = Number(setting(step.args, "unit")) || 1;
      const k = Number(step.args[2]), d = Math.sign(k);
      let rows = s.rows, col = Number(step.args[1]) - 1;
      for (let i = 0; i < Math.abs(k); i++, col += d * unit) rows = slide(rows, chosen, col, d, unit);
      return { rows };
    },

    G(s, step) {
      const c = Number(step.args[0]) - 1;
      return { rows: s.rows.map(x => x.slice(0, c) + "-" + x.slice(c)) };
    },
    X(s, step) {
      const c = Number(step.args[0]) - 1;
      if (!emptyColumn(s.rows, c)) throw new Error("the column is not empty");
      return { rows: s.rows.map(x => x.slice(0, c) + x.slice(c + 1)) };
    },
    Z(s, step) {
      const frame = setting(step.args, "codon"), length = s.rows[0].length;
      const start = frame === "" ? length : Number(frame);       // the codons lie in [start, end)
      const end = start + 3 * Math.floor(Math.max(0, length - start) / 3);
      const keep = [];
      for (let c = 0; c < length;) {
        const width = c >= start && c < end ? 3 : 1;
        const columns = Array.from({ length: width }, (_, i) => c + i);
        if (!columns.every(x => emptyColumn(s.rows, x))) keep.push(...columns);
        c += width;
      }
      return { rows: s.rows.map(x => pick(x, keep)) };
    },

    O(s, step, r, rowOf) {
      const order = step.args[1].split(",").map(rowOf);
      return { ids: order.map(i => s.ids[i]), rows: order.map(i => s.rows[i]),
               origin: order.map(i => s.origin[i]) };
    },
    K(s, step, r) {
      if (step.args[0] === "0") return { mask: new Map() };
      const mask = new Map([...s.mask].map(([id, set]) => [id, new Set(set)]));
      for (const token of step.args.slice(1)) {
        const [, n, residues] = /^(\d+):([\d,-]+)$/.exec(token) ?? [];
        if (!n) continue;
        const id = r.seqs[n - 1].name;
        if (!mask.has(id)) mask.set(id, new Set());
        for (const x of unranges(residues)) {
          if (step.args[0] === "+") mask.get(id).add(x - 1);
          else mask.get(id).delete(x - 1);
        }
      }
      return { mask };
    },
    E(s, step, r) {
      const order = setting(step.args.slice(1), "order");
      const ids = order ? order.split(",").map(n => r.seqs[n - 1].name) : s.ids;
      const from = ids.map(id => s.ids.indexOf(id));
      return { ids, rows: storedRows(step, r, ids, from.map(i => ungap(s.rows[i]))),
               origin: from.map(i => s.origin[i]) };
    },
    T(s, step, r) {
      const keep = unruns(setting(step.args.slice(1), "keep"), "k");
      if (keep.length !== s.rows[0].length) throw new Error("the kept columns do not fit");
      const missing = r.alphabet === "protein" ? "X" : "N";
      const rows = [], origin = [];
      s.rows.forEach((row, i) => {
        const masked = s.mask.get(s.ids[i]), left = [];
        let out = "", n = 0;
        for (let c = 0; c < row.length; c++) {
          const residue = row[c] !== "-";
          if (keep[c]) {
            out += residue && masked?.has(n) ? missing : row[c];
            if (residue) left.push(s.origin[i] ? s.origin[i][n] : n);
          }
          if (residue) n++;
        }
        rows.push(out);
        origin.push(left);
      });
      return { rows, origin, mask: new Map() };
    },
  };

  /** The alignment the recipe starts from. */
  function initial(r) {
    const ids = r.sequences.map(([name]) => name), residues = r.sequences.map(([, s]) => ungap(s));
    const width = Math.max(0, ...residues.map(s => s.length));
    const first = r.steps[0];
    const rows = first?.code === "I" ? storedRows(first, r, ids, residues)
      : residues.map(s => s + gaps(width - s.length));
    return { ids, rows, mask: new Map(), origin: ids.map(() => null) };
  }

  /** The recipe's sequences in its order, each checked against its fingerprint. */
  async function matchSequences(r) {
    if (!r.sequences.length) {
      throw new Error("This recipe holds no sequences, so its alignment cannot be rebuilt here.");
    }
    const have = new Map(r.sequences), wrong = [];
    r.number = new Map(r.seqs.map((s, i) => [s.name, i + 1]));
    for (const { name, fp } of r.seqs) {
      const residues = ungap(have.get(name) ?? "").toUpperCase().replaceAll("U", "T");
      if (!have.has(name) || (await sha256(residues)).slice(0, SHORT) !== fp) wrong.push(name);
    }
    if (wrong.length) {
      throw new Error("These sequences do not match the recipe: "
                      + wrong.slice(0, 3).join(", ") + (wrong.length > 3 ? " and others." : "."));
    }
    return { ...r, sequences: r.seqs.map(s => [s.name, have.get(s.name)]) };
  }

  /** Rebuild the alignment. `frames` holds the starting point, then one frame for
   * each step: { step, state, status, match, detail }. The status is "restored" (an
   * aligner's stored result), "checked" (redone here) or "failed", where it stops.
   * `matches` says whether the last alignment is the one the recipe recorded. */
  async function replay(parsed) {
    const r = await matchSequences(parsed);
    let state = initial(r);
    const frames = [], steps = [...r.steps];
    const matches = async step => (await fingerprint(state)).slice(0, SHORT) === step.fp;
    if (steps[0]?.code === "I") {
      const step = steps.shift();
      frames.push({ step, state, status: "restored", match: await matches(step), detail: "" });
    } else frames.push({ step: null, state, status: "", match: true, detail: "" });
    for (const step of steps) {
      const stored = "ARPQ".includes(step.code);
      let detail = "", match = false;
      try {
        const rowOf = n => state.ids.indexOf(r.seqs[n - 1].name);
        state = { ...state, ...APPLY[step.code](state, step, r, rowOf) };
        match = await matches(step);
        if (!match) detail = "The result does not match the recorded fingerprint.";
      } catch (e) {
        detail = `This step could not be redone: ${e.message}.`;
      }
      const status = match ? (stored ? "restored" : "checked") : "failed";
      frames.push({ step, state, status, match, detail });
      if (!match) break;
    }
    const last = frames.at(-1);
    return { frames, matches: last.match && (!r.end || await fingerprint(last.state) === r.end) };
  }

  // -------------------------------------------------------------- in words --

  const ENGINES = { builtin: "CRAIC's own aligner", mafft: "MAFFT", muscle: "MUSCLE",
                    clustalo: "Clustal Omega", clustalw: "ClustalW", prank: "PRANK" };

  /** "mafft" -> "MAFFT"; "builtin@0.01" -> "CRAIC's own aligner (0.01)" */
  function engineName(short) {
    const [key, variant] = short.split("@");
    return (ENGINES[key] ?? key) + (variant ? ` (${variant})` : "");
  }

  const count = (n, noun) => `${n} ${noun}${n === 1 ? "" : "s"}`;

  /** What a step is called: the file's own words for its code, without the notes
   * they carry on the arguments. Two codes cover more than one thing, so the
   * arguments say which it was. */
  function title(step, r) {
    if (step.code === "K") return { "+": "Masked residues", "-": "Unmasked residues" }[step.args[0]]
      ?? "Cleared every mask";
    if (step.code === "T") return /d/.test(setting(step.args, "keep")) ? "Trimmed a copy" : "Masked a copy";
    const text = (r.key[step.code] ?? `step ${step.code}`).split(": ")[0]
      .replace(/ \([^)]*\)/g, "").split(",")[0];
    return text[0].toUpperCase() + text.slice(1);
  }

  /** What it was done to, and with what. */
  function detail(step, r) {
    const a = step.args, name = n => r.seqs[n - 1].name;
    const names = text => {
      const all = unranges(text).map(name);
      return all.length === 1 ? all[0] : `${all.length} sequences`;
    };
    const side = k => (k < 0 ? "left" : "right");
    switch (step.code) {
      case "A": return `${engineName(a[0])} ${a[1]}`;
      case "R": return `Columns ${a[0]}, with ${engineName(a[1])} ${a[2]}`;
      case "Q": return `${names(a[1])}, columns ${a[0]}`;
      case "P": return `Pinned at ${a[0]}, with ${engineName(a[1])} ${a[2]}`;
      case "N": return `${name(a[0])}, residue ${a[1]}, ${count(Math.abs(a[2]), "place")} ${side(a[2])}`;
      case "S": return `${names(a[0])}, ${count(Math.abs(a[2]), setting(a, "unit") === "3" ? "codon" : "column")}`
        + ` ${side(a[2])} from column ${a[1]}`;
      case "G": case "X": return `Column ${a[0]}`;
      case "Z": return a.length ? "Whole codons only" : "";
      case "O": return `By ${a[0]}`;
      case "K": {
        const n = a.slice(1).reduce((sum, t) => sum + (/^\d+:/.test(t)
          ? unranges(t.split(":")[1]).length : 0), 0);
        const rule = setting(a, "rule");
        return n ? count(n, "residue") + (rule ? `, chosen by ${rule}` : "") : "";
      }
      case "E": return `${a[0] ?? ""}, ${count(step.stored.size, "sequence")} changed`;
      case "T": {
        const keep = unruns(setting(a, "keep"), "k"), thr = setting(a, "thr");
        return `${a[0]}${thr ? ` at ${thr}` : ""}, ${keep.filter(Boolean).length} of ${keep.length} columns kept`;
      }
      default: return "";
    }
  }

  /** The alternatives a realigned block was chosen from: [{ name, chosen }]. */
  function alternatives(step) {
    if (step.code !== "R") return [];
    const offered = setting(step.args, "from").split(",").filter(Boolean);
    const delta = setting(step.args, "delta");        // the built-in aligner at another setting
    const exact = offered.indexOf(step.args[1] + (delta ? `@${delta}` : ""));
    return offered.map((short, i) => ({ name: engineName(short), chosen: i === exact }));
  }

  const fasta = s => s.ids.map((id, i) => `>${id}\n${s.rows[i].replace(/.{60}(?=.)/g, "$&\n")}\n`).join("");

  return { parse, replay, title, detail, alternatives, fasta, unruns };
})();

if (typeof module !== "undefined") module.exports = CraicRecipe;
