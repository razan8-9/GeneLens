"use strict";
/* GeneLens web demo: a JS mirror of the Python core (genelens/).
   Same rules: DNA over ACGTN, GC% excludes N, one ORF per stop codon
   (earliest start), palindromic restriction sites scanned forward.
   Primer checks and sequence comparison stay in the CLI for now. */

const SAMPLE =
  "GAATTCATGGCTAAATTTGGCCATGAATTCGGTACCTAAGGATCCAAGCTT" +
  "GCGGCCGCCTCGAGCTGCAGGTCGACGGTACCGAGCTCCCCGGG";

const CODON_TABLE = (() => {
  const order = "TCAG";
  const aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
  const table = {};
  let i = 0;
  for (const a of order) for (const b of order) for (const c of order) {
    table[a + b + c] = aas[i++];
  }
  return table;
})();

const ENZYMES = [
  ["EcoRI", "GAATTC", 1], ["BamHI", "GGATCC", 1], ["HindIII", "AAGCTT", 1],
  ["NotI", "GCGGCCGC", 2], ["XhoI", "CTCGAG", 1], ["PstI", "CTGCAG", 5],
  ["SalI", "GTCGAC", 1], ["KpnI", "GGTACC", 5], ["SacI", "GAGCTC", 5],
  ["SmaI", "CCCGGG", 3],
];

function parseInput(text) {
  // Accept FASTA (first record) or a raw sequence.
  const lines = text.split(/\r?\n/).map((l) => l.trim()).filter(Boolean);
  let name = "pasted sequence";
  const seqLines = [];
  for (const line of lines) {
    if (line.startsWith(">")) {
      if (seqLines.length) break; // first record only in the demo
      name = line.slice(1).trim() || name;
    } else {
      seqLines.push(line);
    }
  }
  // Strip whitespace and GenBank-style position numbers ("1 ATGGCT 60")
  // so sequences copied from papers/databases paste cleanly on a phone.
  const seq = seqLines.join("").replace(/[\s\d]+/g, "").toUpperCase();
  if (!seq) throw new Error("Paste a sequence first (or load the sample).");
  for (let i = 0; i < seq.length; i++) {
    if (!"ACGTN".includes(seq[i])) {
      const hint = seq[i] === "U" ? " (U is RNA; this tool takes DNA)" : "";
      throw new Error(`Invalid base '${seq[i]}' at position ${i + 1}${hint}`);
    }
  }
  return { name, seq };
}

function gcPercent(seq) {
  const acgt = [...seq].filter((b) => b !== "N").length;
  if (!acgt) return 0;
  return (100 * [...seq].filter((b) => b === "G" || b === "C").length) / acgt;
}

function composition(seq) {
  const counts = {};
  for (const b of "ACGTN") counts[b] = [...seq].filter((x) => x === b).length;
  return counts;
}

function reverseComplement(seq) {
  const comp = { A: "T", C: "G", G: "C", T: "A", N: "N" };
  return [...seq].reverse().map((b) => comp[b]).join("");
}

function translate(seq, frame = 0) {
  let protein = "";
  for (let i = frame; i + 2 < seq.length; i += 3) {
    protein += CODON_TABLE[seq.slice(i, i + 3)] || "X";
  }
  return protein;
}

function findOrfs(seq, minLengthNt = 30) {
  const stops = new Set(["TAA", "TAG", "TGA"]);
  const n = seq.length;
  const orfs = [];
  for (const [strand, s] of [["+", seq], ["-", reverseComplement(seq)]]) {
    for (let frame = 0; frame < 3; frame++) {
      let firstStart = -1;
      for (let i = frame; i + 2 < n; i += 3) {
        const codon = s.slice(i, i + 3);
        if (codon === "ATG" && firstStart === -1) firstStart = i;
        else if (stops.has(codon)) {
          if (firstStart !== -1 && i + 3 - firstStart >= minLengthNt) {
            orfs.push({
              strand, frame,
              start: strand === "+" ? firstStart + 1 : n - (i + 3) + 1,
              end: strand === "+" ? i + 3 : n - firstStart,
              lengthNt: i + 3 - firstStart,
              protein: translate(s.slice(firstStart, i)),
              stop: codon,
            });
          }
          firstStart = -1;
        }
      }
    }
  }
  return orfs.sort((a, b) => a.start - b.start || a.strand.localeCompare(b.strand));
}

function findSites(seq) {
  const sites = [];
  for (const [name, recognition, cutOffset] of ENZYMES) {
    let idx = seq.indexOf(recognition);
    while (idx !== -1) {
      sites.push({ enzyme: name, recognition, position: idx + 1, cutAfter: idx + cutOffset });
      idx = seq.indexOf(recognition, idx + 1);
    }
  }
  return sites.sort((a, b) => a.position - b.position);
}

function analyze(text) {
  const { name, seq } = parseInput(text);
  return {
    name, seq, length: seq.length, gc: gcPercent(seq), counts: composition(seq),
    reverseComplement: reverseComplement(seq),
    rna: seq.replace(/T/g, "U"),
    protein: translate(seq),
    orfs: findOrfs(seq),
    sites: findSites(seq),
  };
}

/* ---- page wiring (skipped under Node, where the functions are tested) ---- */
if (typeof document !== "undefined") {
  const $ = (id) => document.getElementById(id);
  const esc = (s) => s.replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));

  function render(result) {
    const comp = "ACGTN".split("").map((b) =>
      `<span class="base base-${b}">${b} ${result.counts[b]}</span>`).join(" ");
    const orfs = result.orfs.length
      ? result.orfs.map((o) =>
          `<li>${o.strand} frame ${o.frame}, ${o.start}–${o.end} (${o.lengthNt} nt, stop ${o.stop})<br><code>${esc(o.protein)}</code></li>`).join("")
      : "<li>No ORF of 30 nt or more in any frame.</li>";
    const sites = result.sites.length
      ? result.sites.map((s) =>
          `<tr><td>${s.enzyme}</td><td><code>${s.recognition}</code></td><td>${s.position}</td><td>after ${s.cutAfter}</td></tr>`).join("")
      : '<tr><td colspan="4">No sites for the 10 enzymes in the table.</td></tr>';
    $("results").innerHTML = `
      <h2>${esc(result.name)}</h2>
      <p><strong>${result.length} bp</strong> · GC <strong>${result.gc.toFixed(1)}%</strong> (N excluded)</p>
      <p>${comp}</p>
      <div class="gcbar" role="img" aria-label="GC content ${result.gc.toFixed(1)} percent">
        <div style="width:${result.gc.toFixed(1)}%"></div></div>
      <h3>Reverse complement</h3><pre>${esc(result.reverseComplement)}</pre>
      <h3>RNA (transcribed)</h3><pre>${esc(result.rna)}</pre>
      <h3>Protein (frame 0)</h3><pre>${esc(result.protein)}</pre>
      <h3>Open reading frames (≥30 nt, all 6 frames)</h3><ul>${orfs}</ul>
      <h3>Restriction sites</h3>
      <div class="table-wrap"><table><thead><tr><th>Enzyme</th><th>Site</th><th>Position</th><th>Cut</th></tr></thead>
      <tbody>${sites}</tbody></table></div>`;
  }

  function run(scrollToResults) {
    try {
      $("error").textContent = "";
      render(analyze($("sequence").value));
      // On a phone the results render below the fold; without scrolling,
      // tapping Analyze looks like nothing happened.
      if (scrollToResults && $("results").scrollIntoView) {
        $("results").scrollIntoView({ block: "start" });
      }
      return true;
    } catch (err) {
      $("error").textContent = err.message;
      $("results").innerHTML =
        '<p class="hint">Fix the sequence above, then tap Analyze again.</p>';
      if (scrollToResults && $("error").scrollIntoView) {
        $("error").scrollIntoView({ block: "center" });
      }
      return false;
    }
  }

  let initialized = false;
  function init() {
    if (initialized) return;
    initialized = true;
    try {
      if (!$("sequence").value.trim()) {
        $("sequence").value = ">sample_teaching_sequence\n" + SAMPLE;
      }
      $("analyze").addEventListener("click", () => run(true));
      $("sample").addEventListener("click", () => {
        $("sequence").value = ">sample_teaching_sequence\n" + SAMPLE;
        run(true);
      });
      // Re-analyze as the user types/pastes when the input is valid, so
      // the page visibly responds; errors wait for an explicit Analyze.
      $("sequence").addEventListener("input", () => {
        try {
          $("error").textContent = "";
          render(analyze($("sequence").value));
        } catch (err) { /* mid-typing: keep last good results */ }
      });
      run(false);
    } catch (err) {
      const box = $("error");
      if (box) box.textContent = "Could not start the demo: " + err.message;
    }
  }

  // Do NOT rely solely on DOMContentLoaded: if this script executes after
  // that event already fired (in-app webviews, cached/deferred injection),
  // the listener would never run and both buttons would stay dead.
  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
}

if (typeof module !== "undefined" && module.exports) {
  module.exports = { SAMPLE, analyze, findOrfs, findSites, gcPercent, parseInput, reverseComplement, translate };
}
