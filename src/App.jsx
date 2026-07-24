import React, { useState, useMemo, useRef, useEffect, useCallback } from "react";

/* ============================================================
   THERMODYNAMICS ENGINE
   - Tm: nearest-neighbor (SantaLucia 1998 unified parameters)
   - Salt/Mg correction: Owczarzy 2004 (monovalent) + 2008 (divalent)
   - Dimers: antiparallel complementarity search scored by stacking dG
   ============================================================ */

// SantaLucia 1998 unified NN parameters. dH kcal/mol, dS cal/(mol*K).
const NN = {
  AA: { h: -7.9, s: -22.2 }, AC: { h: -8.4, s: -22.4 }, AG: { h: -7.8, s: -21.0 }, AT: { h: -7.2, s: -20.4 },
  CA: { h: -8.5, s: -22.7 }, CC: { h: -8.0, s: -19.9 }, CG: { h: -10.6, s: -27.2 }, CT: { h: -7.8, s: -21.0 },
  GA: { h: -8.2, s: -22.2 }, GC: { h: -9.8, s: -24.4 }, GG: { h: -8.0, s: -19.9 }, GT: { h: -8.4, s: -22.4 },
  TA: { h: -7.2, s: -21.3 }, TC: { h: -8.2, s: -22.2 }, TG: { h: -8.5, s: -22.7 }, TT: { h: -7.9, s: -22.2 },
};
const R_GAS = 1.987204; // cal/(mol*K)
const COMP = { A: "T", T: "A", G: "C", C: "G" };

function cleanSeq(raw) {
  return (raw || "").toUpperCase().replace(/U/g, "T").replace(/[^ACGT]/g, "");
}
function revComp(seq) {
  let out = "";
  for (let i = seq.length - 1; i >= 0; i--) out += COMP[seq[i]];
  return out;
}
function gcFraction(seq) {
  if (!seq.length) return 0;
  let gc = 0;
  for (const b of seq) if (b === "G" || b === "C") gc++;
  return gc / seq.length;
}

// Duplex enthalpy/entropy for a perfectly complementary oligo.
function nnThermo(seq) {
  let h = 0, s = 0;
  for (let i = 0; i < seq.length - 1; i++) {
    const p = NN[seq[i] + seq[i + 1]];
    h += p.h; s += p.s;
  }
  for (const b of [seq[0], seq[seq.length - 1]]) {
    if (b === "G" || b === "C") { h += 0.1; s += -2.8; }
    else { h += 2.3; s += 4.1; }
  }
  if (seq === revComp(seq)) s += -1.4; // symmetry correction
  return { h, s };
}

// Owczarzy salt/Mg correction. Tm1M in Kelvin -> corrected Kelvin.
function saltCorrect(Tm1M_K, fGC, N, Mon, Mg, dNTP) {
  const freeMg = Math.max(0, Mg - dNTP);
  if (Mon <= 0 && freeMg <= 0) return Tm1M_K;
  if (N < 2) return Tm1M_K;
  let inv = 1 / Tm1M_K;

  const monoTerm = () => {
    const lnMon = Math.log(Mon);
    inv += (4.29 * fGC - 3.95) * 1e-5 * lnMon + 9.4e-6 * lnMon * lnMon;
  };

  if (freeMg <= 0) {
    monoTerm();
  } else {
    const ratio = Mon <= 0 ? 6.1 : Math.sqrt(freeMg) / Mon;
    if (ratio < 0.22 && Mon > 0) {
      monoTerm();
    } else {
      const lnMg = Math.log(freeMg);
      let a = 3.92e-5, b = -9.11e-6, c = 6.26e-5, d = 1.42e-5, e = -4.82e-4, f = 5.25e-4, g = 8.31e-5;
      if (ratio < 6.0 && Mon > 0) {
        const lnMon = Math.log(Mon);
        a = 3.92e-5 * (0.843 - 0.352 * Math.sqrt(Mon) * lnMon);
        d = 1.42e-5 * (1.279 - 4.03e-3 * lnMon - 8.03e-3 * lnMon * lnMon);
        g = 8.31e-5 * (0.486 - 0.258 * lnMon + 5.25e-3 * lnMon * lnMon * lnMon);
      }
      inv += a + b * lnMg + fGC * (c + d * lnMg) +
        (1 / (2 * (N - 1))) * (e + f * lnMg + g * lnMg * lnMg);
    }
  }
  return 1 / inv;
}

// Full Tm in Celsius for a primer sequence under the given conditions.
function computeTm(seq, cond) {
  const N = seq.length;
  if (N < 2) return null;
  const { h, s } = nnThermo(seq);
  const selfC = seq === revComp(seq);
  const x = selfC ? 1 : 4;
  const denom = s + R_GAS * Math.log(cond.Ct / x);
  if (denom === 0) return null;
  const Tm1M_K = (h * 1000) / denom;
  const Tm_K = saltCorrect(Tm1M_K, gcFraction(seq), N, cond.Mon, cond.Mg, cond.dNTP);
  return Tm_K - 273.15;
}

// Antiparallel dimer search. Returns most stable alignment + dG at 25 & 68 C.
function analyzeDimer(A, B) {
  const la = A.length, lb = B.length;
  if (la < 2 || lb < 2) return { none: true };
  const Bdisp = B.split("").reverse().join(""); // B read 3'->5' left-to-right

  let best = null;
  for (let off = -(lb - 1); off <= la - 1; off++) {
    const cStart = Math.max(0, off), cEnd = Math.min(la - 1, off + lb - 1);
    if (cEnd < cStart) continue;
    const matched = {};
    let anyMatch = false;
    for (let c = cStart; c <= cEnd; c++) {
      const m = A[c] === COMP[Bdisp[c - off]];
      matched[c] = m; if (m) anyMatch = true;
    }
    if (!anyMatch) continue;

    let H = 0, S = 0, totalBp = 0, maxRun = 0, c = cStart;
    while (c <= cEnd) {
      if (matched[c]) {
        const r0 = c;
        while (c + 1 <= cEnd && matched[c + 1]) c++;
        const r1 = c, runLen = r1 - r0 + 1;
        if (runLen >= 2) {
          totalBp += runLen; maxRun = Math.max(maxRun, runLen);
          for (let i = r0; i < r1; i++) { const p = NN[A[i] + A[i + 1]]; H += p.h; S += p.s; }
          for (const bb of [A[r0], A[r1]]) {
            if (bb === "G" || bb === "C") { H += 0.1; S += -2.8; }
            else { H += 2.3; S += 4.1; }
          }
        }
      }
      c++;
    }
    if (totalBp < 2) continue;

    const dG25 = H - 298.15 * S / 1000;
    const dG68 = H - 341.15 * S / 1000;
    if (best === null || dG25 < best.dG25) best = { off, matched, cStart, cEnd, H, S, dG25, dG68, totalBp, maxRun };
  }

  if (!best) return { none: true };

  const A3 = best.matched[la - 1] && best.matched[la - 2];
  const B3 = best.matched[best.off] && best.matched[best.off + 1];

  const dStart = Math.min(0, best.off), dEnd = Math.max(la - 1, best.off + lb - 1);
  let top = "", mid = "", bot = "";
  for (let cc = dStart; cc <= dEnd; cc++) {
    top += (cc >= 0 && cc < la) ? A[cc] : " ";
    bot += (cc >= best.off && cc < best.off + lb) ? Bdisp[cc - best.off] : " ";
    mid += best.matched[cc] ? "|" : " ";
  }
  return { none: false, ...best, threePrime: !!(A3 || B3), top, mid, bot };
}

function severity(dimer) {
  if (!dimer || dimer.none) return { label: "None found", tone: "ok" };
  const g = dimer.dG25;
  if (dimer.threePrime && g <= -5) return { label: "3′ dimer", tone: "alert" };
  if (g <= -9) return { label: "Strong", tone: "alert" };
  if (g <= -6) return { label: "Moderate", tone: "warn" };
  if (g <= -3) return { label: "Weak", tone: "warn" };
  return { label: "Minimal", tone: "ok" };
}

// Approximate hairpin loop dG at 37 C (kcal/mol), interpolated by loop size.
function loopDG37(L) {
  const pts = [[3, 3.5], [4, 3.5], [5, 3.3], [6, 4.0], [7, 4.2], [8, 4.3], [10, 4.6], [12, 5.0], [15, 5.2], [20, 5.7], [30, 6.3]];
  if (L <= pts[0][0]) return pts[0][1];
  for (let i = 0; i < pts.length - 1; i++) {
    const [x0, y0] = pts[i], [x1, y1] = pts[i + 1];
    if (L >= x0 && L <= x1) return y0 + (y1 - y0) * (L - x0) / (x1 - x0);
  }
  return pts[pts.length - 1][1];
}

// Fold a single strand back on itself: best (most stable) stem + loop.
function analyzeHairpin(S) {
  const n = S.length, MINLOOP = 3, MINSTEM = 3;
  if (n < 2 * MINSTEM + MINLOOP) return { none: true };
  let best = null;
  for (let p0 = 0; p0 < n; p0++) {
    for (let e = p0 + 2 * MINSTEM + MINLOOP - 1; e < n; e++) {
      let m = 0;
      while (p0 + m < e - m && S[p0 + m] === COMP[S[e - m]]) m++;
      while (m >= MINSTEM && (e - p0 - 2 * m + 1) < MINLOOP) m--;
      if (m < MINSTEM) continue;
      const L = e - p0 - 2 * m + 1;
      if (L < MINLOOP) continue;
      const arm = S.substr(p0, m);
      let H = 0, Sent = 0;
      for (let i = 0; i < m - 1; i++) { const p = NN[arm[i] + arm[i + 1]]; H += p.h; Sent += p.s; }
      for (const bb of [arm[0], arm[m - 1]]) {
        if (bb === "G" || bb === "C") { H += 0.1; Sent += -2.8; }
        else { H += 2.3; Sent += 4.1; }
      }
      const dSloop = -loopDG37(L) * 1000 / 310.15;
      const totS = Sent + dSloop;
      const dG25 = H - 298.15 * totS / 1000;
      const dG68 = H - 341.15 * totS / 1000;
      if (best === null || dG25 < best.dG25) {
        let arm3 = "";
        for (let t = 0; t < m; t++) arm3 += S[e - t];
        best = { p0, e, m, L, dG25, dG68, arm5: arm, arm3disp: arm3, loopSeq: S.slice(p0 + m, e - m + 1), threePrime: e >= n - 1 };
      }
    }
  }
  return best ? { none: false, ...best } : { none: true };
}

function hairpinSeverity(hp) {
  if (!hp || hp.none) return { label: "None found", tone: "ok" };
  const g = hp.dG25;
  if (hp.threePrime && g <= -2) return { label: "3′ hairpin", tone: "alert" };
  if (g <= -6) return { label: "Strong", tone: "alert" };
  if (g <= -3) return { label: "Moderate", tone: "warn" };
  if (g <= -1) return { label: "Weak", tone: "warn" };
  return { label: "Minimal", tone: "ok" };
}

/* ---- In-silico PCR: 3'-anchored binding site search ---- */
// Aligns primer 3' end at each template index. Requires the terminal 3 bases to
// match (a polymerase won't extend otherwise), then extends 5'-ward, taking the
// longest annealed stretch tolerating <= maxMM mismatches. Leftover 5' bases are
// treated as a tail (restriction sites, overhangs) rather than failures.
function findSites(tmpl, primer, maxMM, minAnneal) {
  const L = tmpl.length, P = primer.length, out = [];
  if (P < 4 || L < 4) return out;
  for (let e = 0; e < L; e++) {
    let ok = true;
    for (let j = 0; j < 3; j++) {
      const ti = e - j, pi = P - 1 - j;
      if (ti < 0 || pi < 0 || tmpl[ti] !== primer[pi]) { ok = false; break; }
    }
    if (!ok) continue;
    let mm = 0, bestLen = 0, bestMM = 0;
    for (let j = 0; j < P; j++) {
      const ti = e - j, pi = P - 1 - j;
      if (ti < 0) break;
      if (tmpl[ti] !== primer[pi]) { mm++; if (mm > maxMM) break; }
      else { bestLen = j + 1; bestMM = mm; }
    }
    if (bestLen < Math.min(minAnneal, P)) continue;
    out.push({ end: e, start: e - bestLen + 1, annealLen: bestLen, mismatches: bestMM, tail: P - bestLen });
  }
  return out;
}

// All binding sites for a primer on both strands, in sense-strand coordinates.
function allSites(tmpl, primer, name, maxMM, minAnneal) {
  const L = tmpl.length;
  const plus = findSites(tmpl, primer, maxMM, minAnneal).map((s) => ({
    ...s, name, strand: "+", threeEnd: s.end, fiveEnd: s.start,
  }));
  const rcT = revComp(tmpl);
  const minus = findSites(rcT, primer, maxMM, minAnneal).map((s) => ({
    ...s, name, strand: "-",
    threeEnd: L - 1 - s.end, fiveEnd: L - 1 - s.start,
    start: L - 1 - s.end, end: L - 1 - s.start,
  }));
  return [...plus, ...minus];
}

// Pair every forward-facing site with every reverse-facing site downstream.
function buildProducts(tmpl, sites, primers) {
  const prods = [];
  const fwd = sites.filter((s) => s.strand === "+");
  const rev = sites.filter((s) => s.strand === "-");
  for (const F of fwd) {
    for (const R of rev) {
      if (R.threeEnd <= F.threeEnd) continue;
      const pF = primers[F.name], pR = primers[R.name];
      const body = tmpl.slice(F.end + 1, R.end + 1);
      const rTailSeq = pR.slice(0, R.tail);
      const seqOut = pF + body + revComp(rTailSeq);
      if (seqOut.length > 20000) continue;
      prods.push({
        F, R, seq: seqOut, size: seqOut.length,
        from: F.fiveEnd, to: R.fiveEnd,
        fLen: pF.length, rLen: pR.length,
      });
    }
  }
  return prods.sort((a, b) => a.size - b.size);
}

// Design audit for a single primer.
function designChecks(seq, tm, partnerTm) {
  const c = [];
  const n = seq.length, gc = gcFraction(seq) * 100;
  c.push(n >= 18 && n <= 30
    ? { s: "ok", label: "Length", d: `${n} nt` }
    : { s: n < 15 || n > 35 ? "bad" : "warn", label: "Length", d: `${n} nt — aim for 18–30` });
  c.push(gc >= 40 && gc <= 60
    ? { s: "ok", label: "GC content", d: `${gc.toFixed(0)}%` }
    : { s: gc < 30 || gc > 70 ? "bad" : "warn", label: "GC content", d: `${gc.toFixed(0)}% — aim for 40–60%` });
  if (tm !== null) {
    c.push(tm >= 55 && tm <= 65
      ? { s: "ok", label: "Tm", d: `${tm.toFixed(1)} °C` }
      : { s: tm < 50 || tm > 72 ? "bad" : "warn", label: "Tm", d: `${tm.toFixed(1)} °C — aim for 55–65 °C` });
  }
  if (tm !== null && partnerTm !== null) {
    const d = Math.abs(tm - partnerTm);
    c.push(d <= 5
      ? { s: "ok", label: "ΔTm vs partner", d: `${d.toFixed(1)} °C` }
      : { s: d > 8 ? "bad" : "warn", label: "ΔTm vs partner", d: `${d.toFixed(1)} °C — keep within 5 °C` });
  }
  const last5 = seq.slice(-5);
  const clamp = (last5.match(/[GC]/g) || []).length;
  c.push(clamp >= 1 && clamp <= 3
    ? { s: "ok", label: "3′ GC clamp", d: `${clamp} G/C in last 5` }
    : { s: "warn", label: "3′ GC clamp", d: clamp === 0 ? "no G/C in last 5 — weak 3′ anchoring" : `${clamp} G/C in last 5 — too GC-rich, risks mispriming` });
  const run = seq.match(/(A{4,}|C{4,}|G{4,}|T{4,})/);
  c.push(run
    ? { s: run[0].length >= 5 ? "bad" : "warn", label: "Base runs", d: `${run[0].length}× ${run[0][0]} run` }
    : { s: "ok", label: "Base runs", d: "none ≥ 4" });
  return c;
}

/* ---- Translation: standard genetic code (NCBI table 1) ---- */
const CODONS = (() => {
  const b = "TCAG";
  const aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
  const m = {}; let i = 0;
  for (const x of b) for (const y of b) for (const z of b) m[x + y + z] = aa[i++];
  return m;
})();

// frameIdx 1-3 = forward frames, 4-6 = reverse frames.
// Returns amino acids keyed to forward-strand coordinates so they can be drawn
// above the DNA regardless of which strand is being read.
function translateFrame(seq, frameIdx) {
  const L = seq.length, res = [], codonStarts = new Set();
  let protein = "";
  if (frameIdx <= 3) {
    const f = frameIdx - 1;
    for (let s = f; s + 2 < L; s += 3) {
      const a = CODONS[seq.substr(s, 3)] || "X";
      protein += a;
      res.push({ mid: s + 1, aa: a });
      codonStarts.add(s);
    }
  } else {
    const f = frameIdx - 4, rc = revComp(seq);
    for (let s = f; s + 2 < L; s += 3) {
      const a = CODONS[rc.substr(s, 3)] || "X";
      protein += a;
      res.push({ mid: L - 1 - (s + 1), aa: a });
      codonStarts.add(L - 1 - (s + 2));
    }
  }
  const stops = (protein.match(/\*/g) || []).length;
  let longest = 0;
  for (const run of protein.split("*")) longest = Math.max(longest, run.length);
  return { res, protein, stops, longest, codonStarts };
}

const FRAME_LABEL = { 1: "+1", 2: "+2", 3: "+3", 4: "−1", 5: "−2", 6: "−3" };

const fmt = (n, d = 1) => (n === null || n === undefined || Number.isNaN(n) ? "—" : n.toFixed(d));
const BASE_CLASS = { A: "bA", C: "bC", G: "bG", T: "bT" };

/* ============================================================
   DEFAULTS — seed values for the shared, tab-persistent store
   ============================================================ */

const DEFAULTS = {
  pairF: "GTAAAACGACGGCCAGTGCC",
  pairR: "CAGGAAACAGCTATGACCATG",
  scanRaw: "ATGGCACGTTAGCCTGATCCGATTACGGATCCAAGCTTGGTACCGAGCTCGGATCCACTAGT",
  scanSel: { start: 0, end: 19 },
  ampTmpl: "GCTAACGGTACCATGGCACGTTAGCCTGATCCGATTACGGATCCAAGCTTGGTACCGAGCTCGGATCCACTAGTCCAGTGTGGTGGAATTCTGCAGATATCCATCACACTGGCGGCCGCTCGAGCATGCATCTAGAGGGCCCAATTCGCCCTATAGTGAGTCGTATTACAATTCACTGGCCGTCGTTTTACAACGTCGTGACTGGGAAAACCCTGGCG",
  ampF: "ATGGCACGTTAGCCTGATCC",
  ampR: "CGCCAGGGTTTTCCCAGTCA",
  ampMM: 2,
  ampMin: 15,
  ampFrame: 1,
};

/* ============================================================
   SHARED UI PIECES
   ============================================================ */

function ToneChip({ tone, children }) {
  return <span className={`chip chip-${tone}`}>{children}</span>;
}

// ΔG of a dimer at an arbitrary temperature (°C), from its stored ΔH/ΔS.
const dGat = (d, tC) => d.H - (tC + 273.15) * d.S / 1000;

function CopyButton({ text, label = "Copy", title }) {
  const [done, setDone] = useState(false);
  const alive = useRef(true);
  useEffect(() => () => { alive.current = false; }, []);
  const doCopy = async () => {
    const s = text || "";
    if (!s) return;
    let ok = false;
    try {
      if (navigator.clipboard && navigator.clipboard.writeText) {
        await navigator.clipboard.writeText(s); ok = true;
      }
    } catch (e) { ok = false; }
    if (!ok) {
      try {
        const el = document.createElement("textarea");
        el.value = s;
        el.setAttribute("readonly", "");
        el.style.position = "fixed";
        el.style.top = "-1000px";
        el.style.opacity = "0";
        document.body.appendChild(el);
        el.select();
        el.setSelectionRange(0, s.length);
        document.execCommand("copy");
        document.body.removeChild(el);
        ok = true;
      } catch (e) { ok = false; }
    }
    if (ok && alive.current) {
      setDone(true);
      setTimeout(() => { if (alive.current) setDone(false); }, 1400);
    }
  };
  return (
    <button className={`copybtn ${done ? "copied" : ""}`} onClick={doCopy} disabled={!text} title={title || label}>
      {done ? "✓ Copied" : label}
    </button>
  );
}

function Readout({ label, value, unit, tone }) {
  return (
    <div className="readout">
      <div className="ro-label">{label}</div>
      <div className={`ro-value ${tone ? "ro-" + tone : ""}`}>
        {value}<span className="ro-unit">{unit}</span>
      </div>
    </div>
  );
}

function SeqBlock({ seq, label }) {
  if (!seq) return null;
  return (
    <div className="seqline">
      <span className="tick">5′</span>
      <span className="seqbases">
        {seq.split("").map((b, i) => <span key={i} className={BASE_CLASS[b]}>{b}</span>)}
      </span>
      <span className="tick">3′</span>
      {label && <span className="seqcap">{label}</span>}
    </div>
  );
}

function DimerCard({ title, dimer, ta }) {
  const sev = severity(dimer);
  const gTa = (dimer && !dimer.none && ta !== null && ta !== undefined) ? dGat(dimer, ta) : null;
  return (
    <div className="dimercard">
      <div className="dimerhead">
        <span className="dimertitle">{title}</span>
        <ToneChip tone={sev.tone}>{sev.label}</ToneChip>
      </div>
      {(!dimer || dimer.none) ? (
        <p className="muted small">No complementary alignment of 2+ bp. This pairing looks clean.</p>
      ) : (
        <>
          <pre className="align">
{`5′-${dimer.top}-3′
   ${dimer.mid}
3′-${dimer.bot}-5′`}
          </pre>
          <div className="dimerstats">
            <Readout label="ΔG 25 °C" value={fmt(dimer.dG25)} unit=" kcal/mol" tone={dimer.dG25 <= -6 ? "alert" : undefined} />
            {gTa !== null && (
              <Readout label="ΔG at Ta" value={fmt(gTa)} unit=" kcal/mol"
                tone={gTa <= -4 ? "alert" : gTa < 0 ? "warn" : "ok"} />
            )}
            <Readout label="Paired bp" value={dimer.totalBp} unit="" />
            <Readout label="Longest run" value={dimer.maxRun} unit=" bp" />
          </div>
          {gTa !== null && (
            gTa < 0
              ? <p className="warnline">Still stable at the annealing step ({fmt(ta)} °C) — it competes with template binding.</p>
              : <p className="okline">ΔG is positive at {fmt(ta)} °C — this dimer melts out during annealing.</p>
          )}
          {dimer.threePrime && (
            <p className="warnline">3′ end is base-paired — this is the kind of dimer a polymerase extends. Redesign if you can.</p>
          )}
        </>
      )}
    </div>
  );
}

function HairpinCard({ title, hp }) {
  const sev = hairpinSeverity(hp);
  return (
    <div className="dimercard">
      <div className="dimerhead">
        <span className="dimertitle">{title}</span>
        <ToneChip tone={sev.tone}>{sev.label}</ToneChip>
      </div>
      {(!hp || hp.none) ? (
        <p className="muted small">No stem of 3+ bp closing a 3 nt loop. No stable hairpin.</p>
      ) : (
        <>
          <pre className="align">
{`5′-${hp.arm5}
   ${"|".repeat(hp.m)}   loop ${hp.L} nt · ${hp.loopSeq}
3′-${hp.arm3disp}`}
          </pre>
          <div className="dimerstats">
            <Readout label="ΔG 25 °C" value={fmt(hp.dG25)} unit=" kcal/mol" tone={hp.dG25 <= -3 ? "alert" : undefined} />
            <Readout label="Stem" value={hp.m} unit=" bp" />
            <Readout label="Loop" value={hp.L} unit=" nt" />
          </div>
          {hp.threePrime && <p className="warnline">Stem reaches the 3′ end — it can fold and self-prime. Watch this one.</p>}
        </>
      )}
    </div>
  );
}

/* ============================================================
   TAB 1 — PRIMER PAIR
   ============================================================ */

function PrimerPair({ cond, fwd, setFwd, rev, setRev }) {
  const f = cleanSeq(fwd), r = cleanSeq(rev);

  const fTm = useMemo(() => computeTm(f, cond), [f, cond]);
  const rTm = useMemo(() => computeTm(r, cond), [r, cond]);
  const fHomo = useMemo(() => analyzeDimer(f, f), [f]);
  const rHomo = useMemo(() => analyzeDimer(r, r), [r]);
  const hetero = useMemo(() => (f.length >= 2 && r.length >= 2 ? analyzeDimer(f, r) : { none: true }), [f, r]);
  const fHair = useMemo(() => analyzeHairpin(f), [f]);
  const rHair = useMemo(() => analyzeHairpin(r), [r]);

  const ta = fTm !== null && rTm !== null ? Math.min(fTm, rTm) - 5 : null;

  const primer = (name, val, setVal, seq, tm) => (
    <div className="panel">
      <div className="panel-eyebrow">{name}</div>
      <textarea
        className="seqinput"
        value={val}
        spellCheck={false}
        onChange={(e) => setVal(e.target.value)}
        placeholder="Paste sequence (5′→3′)"
      />
      <SeqBlock seq={seq} />
      <div className="metricrow">
        <Readout label="Length" value={seq.length || "—"} unit=" nt" />
        <Readout label="GC" value={seq.length ? fmt(gcFraction(seq) * 100, 0) : "—"} unit="%" />
        <Readout label="Tm" value={fmt(tm)} unit=" °C" tone="primary" />
        <Readout label="Anneal ≈" value={tm !== null ? fmt(tm - 5) : "—"} unit=" °C" />
      </div>
    </div>
  );

  return (
    <div className="tabbody">
      <div className="grid2">
        {primer("Forward primer", fwd, setFwd, f, fTm)}
        {primer("Reverse primer", rev, setRev, r, rTm)}
      </div>

      {ta !== null && (
        <div className="ta-banner">
          <span className="ta-label">Suggested annealing temperature for this pair</span>
          <span className="ta-value">{fmt(ta)} °C</span>
          <span className="ta-note">min(Tm) − 5 °C — a starting point, optimize by gradient if needed</span>
        </div>
      )}

      <div className="section-eyebrow">Dimer analysis</div>
      {ta !== null && (
        <p className="sectionnote">ΔG shown at 25 °C (setup and ramp) and at the suggested annealing temperature, {fmt(ta)} °C — a dimer that survives the anneal is the one that costs you yield.</p>
      )}
      <div className="grid3">
        <DimerCard title="Forward self-dimer" dimer={fHomo} ta={ta} />
        <DimerCard title="Reverse self-dimer" dimer={rHomo} ta={ta} />
        <DimerCard title="Cross (heterodimer)" dimer={hetero} ta={ta} />
      </div>

      <div className="section-eyebrow">Hairpins</div>
      <div className="grid2">
        <HairpinCard title="Forward hairpin" hp={fHair} />
        <HairpinCard title="Reverse hairpin" hp={rHair} />
      </div>
    </div>
  );
}

/* ============================================================
   TAB 2 — SEQUENCE SCANNER
   ============================================================ */

function Scanner({ cond, raw, setRaw, sel, setSel }) {
  const seq = cleanSeq(raw);
  const len = seq.length;

  const [dragging, setDragging] = useState(false);
  const [perRow, setPerRow] = useState(30);
  const viewerRef = useRef(null);
  const anchorRef = useRef(0);

  const CELL = 21;

  // keep selection valid when sequence changes
  useEffect(() => {
    setSel((s) => {
      if (len === 0) return { start: 0, end: 0 };
      let start = Math.min(s.start, len - 1);
      let end = Math.min(s.end, len - 1);
      if (end < start) end = start;
      return { start, end };
    });
  }, [len]);

  // how many bases fit per row, measured from the viewer width
  useEffect(() => {
    const el = viewerRef.current;
    if (!el) return;
    const measure = () => {
      const avail = el.clientWidth - 46 - 4; // gutter + gap
      setPerRow(Math.max(10, Math.floor(avail / CELL)));
    };
    measure();
    let ro;
    if (typeof ResizeObserver !== "undefined") { ro = new ResizeObserver(measure); ro.observe(el); }
    window.addEventListener("resize", measure);
    return () => { if (ro) ro.disconnect(); window.removeEventListener("resize", measure); };
  }, []);

  const idxFromPoint = useCallback((x, y) => {
    const el = document.elementFromPoint(x, y);
    const t = el && el.closest ? el.closest("[data-idx]") : null;
    if (!t) return null;
    const v = parseInt(t.getAttribute("data-idx"));
    return Number.isNaN(v) ? null : v;
  }, []);

  const onDown = (e) => {
    const idx = idxFromPoint(e.clientX, e.clientY);
    if (idx === null) return;
    e.preventDefault();
    anchorRef.current = idx;
    setSel({ start: idx, end: idx });
    setDragging(true);
  };

  useEffect(() => {
    if (!dragging) return;
    const move = (e) => {
      const idx = idxFromPoint(e.clientX, e.clientY);
      if (idx === null) return;
      const a = anchorRef.current;
      setSel({ start: Math.min(a, idx), end: Math.max(a, idx) });
    };
    const up = () => setDragging(false);
    window.addEventListener("pointermove", move);
    window.addEventListener("pointerup", up);
    return () => { window.removeEventListener("pointermove", move); window.removeEventListener("pointerup", up); };
  }, [dragging, idxFromPoint]);

  const onKey = (e) => {
    if (len === 0) return;
    const w = sel.end - sel.start;
    if (e.key === "ArrowLeft") {
      e.preventDefault();
      if (e.shiftKey) setSel((s) => ({ start: s.start, end: Math.max(s.start, s.end - 1) }));
      else setSel((s) => { const ns = Math.max(0, s.start - 1); return { start: ns, end: ns + w }; });
    } else if (e.key === "ArrowRight") {
      e.preventDefault();
      if (e.shiftKey) setSel((s) => ({ start: s.start, end: Math.min(len - 1, s.end + 1) }));
      else setSel((s) => { const ns = Math.min(len - 1 - w, s.start + 1); return { start: ns, end: ns + w }; });
    }
  };

  const setStart = (v) => {
    const w = sel.end - sel.start;
    const ns = Math.max(0, Math.min(len - 1 - w, (parseInt(v) || 1) - 1));
    setSel({ start: ns, end: ns + w });
  };
  const setWidth = (v) => {
    const w = Math.max(2, parseInt(v) || 2);
    setSel((s) => ({ start: s.start, end: Math.min(len - 1, s.start + w - 1) }));
  };

  const doRevComp = () => {
    if (len < 1) return;
    setRaw(revComp(seq));
    setSel((s) => ({ start: len - 1 - s.end, end: len - 1 - s.start }));
  };

  const sub = seq.slice(sel.start, sel.end + 1);
  const tm = useMemo(() => computeTm(sub, cond), [sub, cond]);
  const homo = useMemo(() => analyzeDimer(sub, sub), [sub]);
  const hpin = useMemo(() => analyzeHairpin(sub), [sub]);
  const width = sel.end - sel.start + 1;

  const rows = [];
  for (let i = 0; i < len; i += perRow) rows.push(i);

  return (
    <div className="tabbody">
      <div className="panel">
        <div className="panel-eyebrow">Template sequence · 50–100 bp</div>
        <textarea
          className="seqinput"
          value={raw}
          spellCheck={false}
          onChange={(e) => setRaw(e.target.value)}
          placeholder="Paste a 50–100 bp stretch of DNA"
        />
        <div className="seqtools">
          <button className="revbtn" onClick={doRevComp} disabled={len < 1}>⇄ Reverse complement</button>
          <div className="lenhint">
            {len} valid bases {len > 0 && len < 50 && <span className="muted">· a little short, but it'll scan</span>}
            {len > 100 && <span className="muted">· over 100 bp, still works</span>}
          </div>
        </div>
      </div>

      {len >= 2 && (
        <div className="panel">
          <div className="panel-eyebrow">Scan window — click and drag across the sequence, or use the sliders below</div>

          <div className="seqviewer" ref={viewerRef} tabIndex={0} onKeyDown={onKey} onPointerDown={onDown}>
            {rows.map((rowStart) => (
              <div className="seqrow" key={rowStart}>
                <span className="gutter">{rowStart + 1}</span>
                <span className="rowbases">
                  {seq.slice(rowStart, rowStart + perRow).split("").map((b, j) => {
                    const idx = rowStart + j;
                    const inSel = idx >= sel.start && idx <= sel.end;
                    return (
                      <span key={idx} data-idx={idx} style={{ width: CELL }}
                        className={`vbase ${BASE_CLASS[b]} ${inSel ? "insel" : "outsel"} ${idx === sel.start ? "selstart" : ""} ${idx === sel.end ? "selend" : ""}`}>
                        {b}
                      </span>
                    );
                  })}
                </span>
              </div>
            ))}
          </div>

          <div className="selbar">
            <span className="selinfo">Selected: <strong>{width} nt</strong> · bases {sel.start + 1}–{sel.end + 1}</span>
            <CopyButton text={sub} label="Copy selection" title="Copy the highlighted sequence" />
            <CopyButton text={revComp(sub)} label="Copy as reverse complement" />
          </div>

          <div className="sliders">
            <label className="sliderrow">
              <span>Position</span>
              <input type="range" min={1} max={Math.max(1, len - width + 1)} value={sel.start + 1}
                onChange={(e) => setStart(e.target.value)} />
              <input className="numin" type="number" min={1} max={len} value={sel.start + 1}
                onChange={(e) => setStart(e.target.value)} />
            </label>
            <label className="sliderrow">
              <span>Width</span>
              <input type="range" min={2} max={len} value={width}
                onChange={(e) => setWidth(e.target.value)} />
              <input className="numin" type="number" min={2} max={len} value={width}
                onChange={(e) => setWidth(e.target.value)} />
            </label>
          </div>
        </div>
      )}

      {len >= 2 && (
        <div className="live">
          <div className="livehead">
            <span className="section-eyebrow flat">Live readout</span>
            <span className="livepos">bases {sel.start + 1}–{sel.end + 1}</span>
          </div>
          <SeqBlock seq={sub} />
          <div className="metricrow four">
            <Readout label="Length" value={width} unit=" nt" />
            <Readout label="GC" value={fmt(gcFraction(sub) * 100, 0)} unit="%" />
            <Readout label="Tm" value={fmt(tm)} unit=" °C" tone="primary" />
            <Readout label="Anneal ≈" value={tm !== null ? fmt(tm - 5) : "—"} unit=" °C" />
          </div>

          <div className="section-eyebrow flat mt">Homodimer of this window</div>
          {homo.none ? (
            <p className="muted small">No self-complementary alignment of 2+ bp in this window.</p>
          ) : (
            <>
              <pre className="align">
{`5′-${homo.top}-3′
   ${homo.mid}
3′-${homo.bot}-5′`}
              </pre>
              <div className="metricrow">
                <Readout label="ΔG · normal (25 °C)" value={fmt(homo.dG25)} unit=" kcal/mol"
                  tone={homo.dG25 <= -6 ? "alert" : undefined} />
                <Readout label="ΔG · extension (68 °C)" value={fmt(homo.dG68)} unit=" kcal/mol"
                  tone={homo.dG68 < 0 ? "alert" : "ok"} />
                <Readout label="Paired bp" value={homo.totalBp} unit="" />
              </div>
              {homo.dG68 < 0 ? (
                <p className="warnline">ΔG is still negative at 68 °C — this window can stay dimerized through extension.</p>
              ) : (
                <p className="okline">ΔG is positive at 68 °C — any dimer melts apart before extension.</p>
              )}
            </>
          )}

          <div className="section-eyebrow flat mt">Hairpin of this window</div>
          {hpin.none ? (
            <p className="muted small">No stem of 3+ bp closing a 3 nt loop in this window.</p>
          ) : (
            <>
              <pre className="align">
{`5′-${hpin.arm5}
   ${"|".repeat(hpin.m)}   loop ${hpin.L} nt · ${hpin.loopSeq}
3′-${hpin.arm3disp}`}
              </pre>
              <div className="metricrow">
                <Readout label="ΔG · normal (25 °C)" value={fmt(hpin.dG25)} unit=" kcal/mol"
                  tone={hpin.dG25 <= -3 ? "alert" : undefined} />
                <Readout label="ΔG · extension (68 °C)" value={fmt(hpin.dG68)} unit=" kcal/mol"
                  tone={hpin.dG68 < 0 ? "alert" : "ok"} />
                <Readout label="Stem" value={hpin.m} unit=" bp" />
              </div>
              {hpin.dG68 < 0 && (
                <p className="warnline">Hairpin is still stable at 68 °C — it can persist through extension.</p>
              )}
            </>
          )}
        </div>
      )}
    </div>
  );
}

/* ============================================================
   TAB 3 — AMPLIFY (in-silico PCR)
   ============================================================ */

function CheckRow({ c }) {
  const mark = c.s === "ok" ? "✓" : c.s === "warn" ? "!" : "✕";
  return (
    <div className="checkrow">
      <span className={`checkmark cm-${c.s}`}>{mark}</span>
      <span className="checklabel">{c.label}</span>
      <span className="checkdetail">{c.d}</span>
    </div>
  );
}

function CodingView({ p, frame, setFrame }) {
  const [perRow, setPerRow] = useState(60);
  const ref = useRef(null);
  const CELL = 11;
  const MAXSHOW = 2400;

  useEffect(() => {
    const el = ref.current;
    if (!el) return;
    const measure = () => {
      const avail = el.clientWidth - 46 - 6;
      setPerRow(Math.max(15, Math.floor(avail / CELL)));
    };
    measure();
    let ro;
    if (typeof ResizeObserver !== "undefined") { ro = new ResizeObserver(measure); ro.observe(el); }
    window.addEventListener("resize", measure);
    return () => { if (ro) ro.disconnect(); window.removeEventListener("resize", measure); };
  }, []);

  const shown = p.seq.length > MAXSHOW ? p.seq.slice(0, MAXSHOW) : p.seq;
  const tr = useMemo(() => translateFrame(shown, frame), [shown, frame]);
  // Stats and copy must reflect the whole product, not just the displayed window.
  const trFull = useMemo(
    () => (p.seq.length > MAXSHOW ? translateFrame(p.seq, frame) : tr),
    [p.seq, frame, tr]
  );

  const aaAt = useMemo(() => {
    const m = {};
    for (const r of tr.res) m[r.mid] = r.aa;
    return m;
  }, [tr]);

  const rows = [];
  for (let i = 0; i < shown.length; i += perRow) rows.push(i);
  const revFrame = frame > 3;

  return (
    <div className="coding" ref={ref}>
      <div className="framebar">
        <span className="framelabel">Reading frame</span>
        <input className="frameslider" type="range" min={1} max={6} step={1} value={frame}
          onChange={(e) => setFrame(parseInt(e.target.value))} />
        <span className="framevalue">{FRAME_LABEL[frame]}</span>
        <span className="framestats">
          {trFull.protein.length} aa · {trFull.stops} stop{trFull.stops === 1 ? "" : "s"} ·
          longest open run {trFull.longest} aa
          {trFull.stops === 0 && <span className="framecleartag">open frame</span>}
        </span>
        <span className="framecopy">
          <CopyButton text={p.seq} label="Copy DNA" title="Copy the full product sequence" />
          <CopyButton text={trFull.protein} label={`Copy protein (${FRAME_LABEL[frame]})`} title="Copy the translation for this reading frame only" />
        </span>
      </div>

      <div className="cvbody">
        {rows.map((rs) => {
          const slice = shown.slice(rs, rs + perRow);
          return (
            <div className="cvrow" key={rs}>
              <div className="cvline">
                <span className="cvgutter" />
                {slice.split("").map((_, j) => {
                  const idx = rs + j;
                  const a = aaAt[idx];
                  return (
                    <span key={idx} style={{ width: CELL }}
                      className={`cvaa ${a === "*" ? "aastop" : ""} ${a === "M" ? "aamet" : ""}`}>
                      {a || ""}
                    </span>
                  );
                })}
              </div>
              <div className="cvline">
                <span className="cvgutter">{rs + 1}</span>
                {slice.split("").map((b, j) => {
                  const idx = rs + j;
                  const inF = idx < p.fLen;
                  const inR = idx >= p.size - p.rLen;
                  return (
                    <span key={idx} style={{ width: CELL }}
                      className={`cvbase ${inF ? "ampF" : ""} ${inR ? "ampR" : ""} ${tr.codonStarts.has(idx) ? "codonstart" : ""}`}>
                      {b}
                    </span>
                  );
                })}
              </div>
            </div>
          );
        })}
      </div>

      {p.seq.length > MAXSHOW && (
        <p className="muted small">Showing the first {MAXSHOW} bp of {p.seq.length} bp.</p>
      )}

      <div className="amplegend">
        <span><i className="sw ampF" /> forward primer ({p.fLen} nt)</span>
        <span><i className="sw ampR" /> reverse primer ({p.rLen} nt)</span>
        <span className="muted">GC {fmt(gcFraction(p.seq) * 100, 0)}%</span>
        {revFrame && <span className="muted">reading the bottom strand, right to left</span>}
      </div>

      <details className="protbox">
        <summary>Protein sequence · frame {FRAME_LABEL[frame]}</summary>
        <div className="protseq">{trFull.protein || "—"}</div>
      </details>
    </div>
  );
}

function ProductView({ p, idx, frame, setFrame }) {
  const [open, setOpen] = useState(idx === 0);
  const bodyLen = p.size - p.fLen - p.rLen;
  return (
    <div className="prodcard">
      <div className="prodhead" onClick={() => setOpen(!open)}>
        <span className="prodsize">{p.size} bp</span>
        <span className="prodrange">template {p.from + 1}–{p.to + 1}</span>
        <span className="prodpair">{p.F.name} → {p.R.name}</span>
        <span className="prodbody">{bodyLen} bp between primers</span>
        <span className="prodtoggle">{open ? "hide" : "show"} sequence</span>
      </div>
      {open && <CodingView p={p} frame={frame} setFrame={setFrame} />}
    </div>
  );
}

function SiteRow({ s, tmName }) {
  return (
    <div className="siterow">
      <span className={`strandtag st-${s.strand === "+" ? "p" : "m"}`}>{s.strand === "+" ? "sense →" : "← antisense"}</span>
      <span className="sitepos">{s.start + 1}–{s.end + 1}</span>
      <span className="sitemeta">{s.annealLen} nt annealed</span>
      <span className={`sitemeta ${s.mismatches ? "warntext" : ""}`}>{s.mismatches} mismatch{s.mismatches === 1 ? "" : "es"}</span>
      {s.tail > 0 && <span className="sitemeta">{s.tail} nt 5′ tail</span>}
      {tmName && <span className="sitemeta">Tm {tmName} °C</span>}
    </div>
  );
}

function Amplify({ cond, tmplRaw, setTmplRaw, fwdRaw, setFwdRaw, revRaw, setRevRaw,
                   maxMM, setMaxMM, minAnneal, setMinAnneal, frame, setFrame }) {

  const tmpl = cleanSeq(tmplRaw), F = cleanSeq(fwdRaw), R = cleanSeq(revRaw);
  const ready = tmpl.length >= 20 && F.length >= 6 && R.length >= 6;

  const fTm = useMemo(() => computeTm(F, cond), [F, cond]);
  const rTm = useMemo(() => computeTm(R, cond), [R, cond]);

  const { sites, products, fSites, rSites } = useMemo(() => {
    if (!ready) return { sites: [], products: [], fSites: [], rSites: [] };
    const fS = allSites(tmpl, F, "Fwd", maxMM, minAnneal);
    const rS = allSites(tmpl, R, "Rev", maxMM, minAnneal);
    const all = [...fS, ...rS];
    return { sites: all, products: buildProducts(tmpl, all, { Fwd: F, Rev: R }), fSites: fS, rSites: rS };
  }, [ready, tmpl, F, R, maxMM, minAnneal]);

  const fChecks = useMemo(() => (F.length ? designChecks(F, fTm, rTm) : []), [F, fTm, rTm]);
  const rChecks = useMemo(() => (R.length ? designChecks(R, rTm, fTm) : []), [R, rTm, fTm]);
  const hetero = useMemo(() => (F.length >= 2 && R.length >= 2 ? analyzeDimer(F, R) : { none: true }), [F, R]);

  const ta = fTm !== null && rTm !== null ? Math.min(fTm, rTm) - 5 : null;

  let verdict;
  if (!ready) verdict = { tone: "idle", head: "Paste a template and both primers", sub: "Needs at least 20 bp of template and 6 nt per primer." };
  else if (products.length === 0) verdict = { tone: "alert", head: "No product predicted", sub: "No forward/reverse binding pair points inward. Check orientation — the reverse primer must be the reverse complement of the bottom strand — or loosen the stringency below." };
  else if (products.length === 1) verdict = { tone: "ok", head: `Single product — ${products[0].size} bp`, sub: "One clean amplicon. Primers bind in the right orientation with nothing competing." };
  else verdict = { tone: "warn", head: `${products.length} products predicted`, sub: "More than one amplicon is possible — expect extra bands. The smallest usually dominates." };

  const nonspecific = ready && (fSites.length > 1 || rSites.length > 1);

  return (
    <div className="tabbody">
      <div className="panel">
        <div className="panel-eyebrow">Template DNA</div>
        <textarea className="seqinput tall" value={tmplRaw} spellCheck={false}
          onChange={(e) => setTmplRaw(e.target.value)} placeholder="Paste the template you want to amplify" />
        <div className="lenhint">{tmpl.length} valid bases</div>
      </div>

      <div className="grid2">
        <div className="panel">
          <div className="panel-eyebrow">Forward primer</div>
          <textarea className="seqinput" value={fwdRaw} spellCheck={false}
            onChange={(e) => setFwdRaw(e.target.value)} placeholder="5′→3′" />
          <SeqBlock seq={F} />
          <div className="metricrow">
            <Readout label="Length" value={F.length || "—"} unit=" nt" />
            <Readout label="GC" value={F.length ? fmt(gcFraction(F) * 100, 0) : "—"} unit="%" />
            <Readout label="Tm" value={fmt(fTm)} unit=" °C" tone="primary" />
            <Readout label="Sites" value={ready ? fSites.length : "—"} unit="" tone={fSites.length > 1 ? "alert" : undefined} />
          </div>
        </div>
        <div className="panel">
          <div className="panel-eyebrow">Reverse primer</div>
          <textarea className="seqinput" value={revRaw} spellCheck={false}
            onChange={(e) => setRevRaw(e.target.value)} placeholder="5′→3′ (as ordered, not the template strand)" />
          <SeqBlock seq={R} />
          <div className="metricrow">
            <Readout label="Length" value={R.length || "—"} unit=" nt" />
            <Readout label="GC" value={R.length ? fmt(gcFraction(R) * 100, 0) : "—"} unit="%" />
            <Readout label="Tm" value={fmt(rTm)} unit=" °C" tone="primary" />
            <Readout label="Sites" value={ready ? rSites.length : "—"} unit="" tone={rSites.length > 1 ? "alert" : undefined} />
          </div>
        </div>
      </div>

      <div className="stringency">
        <span className="strlabel">Stringency</span>
        <label className="strfield">
          <span>Max mismatches</span>
          <input className="numin" type="number" min={0} max={6} value={maxMM}
            onChange={(e) => setMaxMM(Math.max(0, Math.min(6, parseInt(e.target.value) || 0)))} />
        </label>
        <label className="strfield">
          <span>Min annealed length</span>
          <input className="numin" type="number" min={6} max={40} value={minAnneal}
            onChange={(e) => setMinAnneal(Math.max(6, Math.min(40, parseInt(e.target.value) || 6)))} />
        </label>
        <span className="strnote">3′-terminal 3 bases must always match — a polymerase won't extend otherwise.</span>
      </div>

      <div className={`verdict v-${verdict.tone}`}>
        <div className="verdicthead">{verdict.head}</div>
        <div className="verdictsub">{verdict.sub}</div>
        {ta !== null && products.length > 0 && (
          <div className="verdictta">Suggested annealing temperature <strong>{fmt(ta)} °C</strong></div>
        )}
      </div>

      {ready && (
        <>
          <div className="section-eyebrow">Binding sites</div>
          <div className="grid2">
            <div className="panel">
              <div className="panel-eyebrow">Forward — {fSites.length} site{fSites.length === 1 ? "" : "s"}</div>
              {fSites.length === 0
                ? <p className="muted small">No site with a matching 3′ end. This primer won't prime on this template.</p>
                : fSites.map((s, i) => <SiteRow key={i} s={s} />)}
              {fSites.length > 1 && <p className="warnline">Binds more than once — a source of extra bands.</p>}
            </div>
            <div className="panel">
              <div className="panel-eyebrow">Reverse — {rSites.length} site{rSites.length === 1 ? "" : "s"}</div>
              {rSites.length === 0
                ? <p className="muted small">No site with a matching 3′ end. This primer won't prime on this template.</p>
                : rSites.map((s, i) => <SiteRow key={i} s={s} />)}
              {rSites.length > 1 && <p className="warnline">Binds more than once — a source of extra bands.</p>}
            </div>
          </div>

          {products.length > 0 && (
            <>
              <div className="section-eyebrow">Predicted product{products.length === 1 ? "" : "s"}</div>
              {products.slice(0, 6).map((p, i) => <ProductView key={i} p={p} idx={i} frame={frame} setFrame={setFrame} />)}
              {products.length > 6 && <p className="muted small">…and {products.length - 6} more.</p>}
            </>
          )}

          <div className="section-eyebrow">Design audit</div>
          <div className="grid2">
            <div className="panel">
              <div className="panel-eyebrow">Forward primer</div>
              {fChecks.map((c, i) => <CheckRow key={i} c={c} />)}
            </div>
            <div className="panel">
              <div className="panel-eyebrow">Reverse primer</div>
              {rChecks.map((c, i) => <CheckRow key={i} c={c} />)}
            </div>
          </div>

          <DimerCard title="Cross-dimer between the pair" dimer={hetero} ta={ta} />

          {nonspecific && (
            <p className="warnline">One or both primers have multiple binding sites at this stringency. Tighten it (fewer mismatches, longer minimum anneal) to see which sites survive.</p>
          )}
        </>
      )}
    </div>
  );
}

/* ============================================================
   TAB 4 — ABOUT
   ============================================================ */

function About() {
  return (
    <div className="tabbody about">
      <div className="abouthero">
        <h2 className="abouttitle">PrimerBench</h2>
        <p className="aboutlede">
          A browser-based tool for evaluating PCR primers — melting temperatures, self- and
          cross-dimer formation, and hairpin secondary structure. Everything runs client-side,
          so no sequence data ever leaves your machine.
        </p>
        <div className="aboutlinks">
          <a className="abtn" href="https://omidalam.github.io/primerbench/" target="_blank" rel="noreferrer">Live app</a>
          <a className="abtn ghost" href="https://github.com/omidalam/primerbench" target="_blank" rel="noreferrer">Source on GitHub</a>
        </div>
      </div>

      <div className="aboutsec">
        <div className="abouth">Why this exists</div>
        <p>
          Primer tools tend to be either heavyweight desktop software or web forms that make you
          re-submit for every change. PrimerBench is built for the common bench case: you have a
          candidate pair, or a stretch of template you're designing against, and you want
          immediate feedback as you adjust — not a submit-and-wait loop.
        </p>
      </div>

      <div className="aboutsec">
        <div className="abouth">What's in it</div>
        <div className="aboutgrid">
          <div className="aboutcard">
            <div className="acnum">01</div>
            <div className="acname">Primer pair</div>
            <p>Tm, GC, and a suggested annealing temperature for each primer, plus homodimers,
            the cross-dimer between them, and hairpin detection — with ΔG reported at the
            annealing temperature, where it actually matters.</p>
          </div>
          <div className="aboutcard">
            <div className="acnum">02</div>
            <div className="acname">Sequence scanner</div>
            <p>Paste a stretch of template and drag a selection across it. Tm, self-dimer, and
            hairpin recalculate live as you move or resize the window — so you can slide along
            looking for favourable properties instead of guessing and re-submitting.</p>
            <p className="acnote"><strong>Especially useful for cloning genes.</strong> There the 5′
            end of a primer is fixed by the construct — a start codon or a junction you have to hit
            exactly — and only the 3′ end is free to move. Pin the start position, then widen the
            window to extend the 3′ end until the Tm lands where you want it.</p>
          </div>
          <div className="aboutcard">
            <div className="acnum">03</div>
            <div className="acname">Amplify</div>
            <p>In-silico PCR: finds every binding site on both strands, predicts the products,
            audits the design, and translates the amplicon in any of the six reading frames.</p>
          </div>
        </div>
      </div>

      <div className="callout">
        <div className="abouth">Why dimers are scored at two temperatures</div>
        <p>
          Many Taq-based protocols extend at 68 °C rather than 72 °C. A duplex that is safely
          melted at the higher temperature can persist at 68 °C and compete with template
          binding — so a single-temperature check misses it. Dimers here are evaluated at
          standard annealing conditions <em>and</em> at 68 °C.
        </p>
      </div>

      <div className="aboutsec">
        <div className="abouth">Methods</div>
        <ul className="aboutlist">
          <li><strong>Melting temperature</strong> — nearest-neighbor thermodynamics (SantaLucia 1998
          unified parameters) with monovalent and Mg²⁺ corrections (Owczarzy 2004/2008), computed
          from the oligo and salt concentrations you set in the top bar.</li>
          <li><strong>Dimers</strong> — antiparallel complementarity search across all registers,
          scored from stacking energies, reporting the most stable alignment and flagging 3′-end
          involvement.</li>
          <li><strong>Hairpins</strong> — single-stem fold-back search with a size-dependent loop
          penalty, applied entropically so stability scales correctly with temperature.</li>
          <li><strong>Translation</strong> — standard genetic code (NCBI table 1).</li>
        </ul>
      </div>

      <div className="callout warn">
        <div className="abouth">Caveats</div>
        <p>
          Thermodynamic predictions are a guide, not a guarantee. Calculated values depend on the
          salt and primer concentrations assumed by the model, and real annealing behaviour is
          shaped by buffer composition, polymerase, and template context. The dimer and hairpin
          routines are transparent approximations rather than full partition-function folds. Use
          the output to rank candidates and flag obvious problems, then validate empirically — a
          gradient PCR remains the final word.
        </p>
      </div>

      <div className="aboutsec">
        <div className="abouth">Running locally</div>
        <p>Requires Node.js 20 or later.</p>
        <div className="cmdrow">
          <pre className="cmd">{`git clone https://github.com/omidalam/primerbench.git
cd primerbench
npm install
npm run dev`}</pre>
          <CopyButton
            text={"git clone https://github.com/omidalam/primerbench.git\ncd primerbench\nnpm install\nnpm run dev"}
            label="Copy" />
        </div>
        <p className="muted small">Then open the URL printed in the terminal. There is nothing to
        install to use the hosted version — it's fully client-side, and sequences are never uploaded.</p>
      </div>

      <div className="aboutsec">
        <div className="abouth">A note on how this was built</div>
        <p>
          PrimerBench was designed and built primarily with Claude, Anthropic's AI assistant. The
          scientific requirements, the thermodynamic conditions being modelled, and the validation
          of the output are the author's; Claude did the bulk of the implementation.
        </p>
        <p>
          That's worth knowing when reading the code: it was written quickly and iteratively rather
          than assembled from an established primer-design library. The calculations have been
          sanity-checked against known primers — but if something looks off, please open an issue.
        </p>
      </div>

      <div className="aboutfoot">
        <span>MIT licensed</span>
        <span className="dot">·</span>
        <span>Issues and corrections welcome on GitHub</span>
      </div>
    </div>
  );
}

/* ============================================================
   CONDITIONS BAR + APP SHELL
   ============================================================ */

function CondField({ label, unit, value, onChange }) {
  return (
    <label className="condfield">
      <span className="cond-label">{label}<span className="cond-unit">{unit}</span></span>
      <input className="cond-input" type="number" value={value} onChange={(e) => onChange(e.target.value)} />
    </label>
  );
}

export default function App() {
  const [tab, setTab] = useState("pair");
  const [c, setC] = useState({ oligo: "250", mon: "50", mg: "1.5", dntp: "0.8" });

  // Sequences live here, above the tabs, so switching tabs never discards work.
  const [store, setStore] = useState(DEFAULTS);
  const set = useMemo(() => {
    const mk = (key) => (v) =>
      setStore((s) => ({ ...s, [key]: typeof v === "function" ? v(s[key]) : v }));
    const out = {};
    for (const k of Object.keys(DEFAULTS)) out[k] = mk(k);
    return out;
  }, []);

  const cond = useMemo(() => ({
    Ct: (parseFloat(c.oligo) || 0) / 1e9,
    Mon: (parseFloat(c.mon) || 0) / 1e3,
    Mg: (parseFloat(c.mg) || 0) / 1e3,
    dNTP: (parseFloat(c.dntp) || 0) / 1e3,
  }), [c]);

  return (
    <div className="app">
      <style>{CSS}</style>

      <header className="topbar">
        <div className="brand">
          <div className="mark" aria-hidden="true">
            <svg viewBox="0 0 24 24" width="22" height="22">
              <path d="M5 3c6 3 8 5 14 8M5 21c6-3 8-5 14-8" stroke="var(--primary)" strokeWidth="1.6" fill="none" strokeLinecap="round"/>
              <path d="M7 5l10 5M6 9l12 6M6 15l12-6M7 19l10-5" stroke="var(--line-strong)" strokeWidth="1" fill="none" strokeLinecap="round"/>
            </svg>
          </div>
          <div>
            <div className="title">PrimerBench</div>
            <div className="subtitle">nearest-neighbor thermodynamics for PCR</div>
          </div>
        </div>

        <div className="conditions">
          <CondField label="Oligo" unit=" nM" value={c.oligo} onChange={(v) => setC({ ...c, oligo: v })} />
          <CondField label="Na⁺/K⁺" unit=" mM" value={c.mon} onChange={(v) => setC({ ...c, mon: v })} />
          <CondField label="Mg²⁺" unit=" mM" value={c.mg} onChange={(v) => setC({ ...c, mg: v })} />
          <CondField label="dNTP" unit=" mM" value={c.dntp} onChange={(v) => setC({ ...c, dntp: v })} />
        </div>
      </header>

      <nav className="tabs">
        <button className={`tab ${tab === "pair" ? "active" : ""}`} onClick={() => setTab("pair")}>Primer pair</button>
        <button className={`tab ${tab === "scan" ? "active" : ""}`} onClick={() => setTab("scan")}>Sequence scanner</button>
        <button className={`tab ${tab === "amp" ? "active" : ""}`} onClick={() => setTab("amp")}>Amplify</button>
        <button className={`tab ${tab === "about" ? "active" : ""}`} onClick={() => setTab("about")}>About</button>
      </nav>

      <main className="content">
        {tab === "pair" && (
          <PrimerPair cond={cond}
            fwd={store.pairF} setFwd={set.pairF}
            rev={store.pairR} setRev={set.pairR} />
        )}
        {tab === "scan" && (
          <Scanner cond={cond}
            raw={store.scanRaw} setRaw={set.scanRaw}
            sel={store.scanSel} setSel={set.scanSel} />
        )}
        {tab === "amp" && (
          <Amplify cond={cond}
            tmplRaw={store.ampTmpl} setTmplRaw={set.ampTmpl}
            fwdRaw={store.ampF} setFwdRaw={set.ampF}
            revRaw={store.ampR} setRevRaw={set.ampR}
            maxMM={store.ampMM} setMaxMM={set.ampMM}
            minAnneal={store.ampMin} setMinAnneal={set.ampMin}
            frame={store.ampFrame} setFrame={set.ampFrame} />
        )}
        {tab === "about" && <About />}
      </main>

      <footer className="foot">
        Tm by SantaLucia 1998 nearest-neighbor + Owczarzy 2004/2008 salt &amp; Mg²⁺ correction. Dimer ΔG from stacking energies of matched runs — a transparent approximation, not a full thermodynamic alignment.
      </footer>
    </div>
  );
}

/* ============================================================
   STYLES
   ============================================================ */

const CSS = `
@import url('https://fonts.googleapis.com/css2?family=Space+Grotesk:wght@400;500;600;700&family=JetBrains+Mono:wght@400;500;600;700&display=swap');

:root{
  --paper:#EAEDE8; --panel:#FBFCFA; --panel-2:#F2F4F0;
  --ink:#171B1A; --muted:#5A6360; --line:#DBE0D9; --line-strong:#C3CabF;
  --primary:#0B7A6E; --primary-deep:#075048; --primary-soft:#D6ECE8;
  --amber:#9A5B00; --amber-soft:#F6E7CC; --red:#B23A3A; --red-soft:#F3D9D6; --green:#2F7D4E;
  --bA:#2E7D46; --bC:#215FA6; --bG:#3A3F45; --bT:#C0403A;
}
*{box-sizing:border-box;}
.app{
  font-family:'Space Grotesk',system-ui,sans-serif;
  color:var(--ink); background:var(--paper);
  background-image:radial-gradient(var(--line) 0.7px, transparent 0.7px);
  background-size:20px 20px;
  min-height:100vh; padding:0 0 40px;
}
.app *{scrollbar-width:thin;}

/* Topbar */
.topbar{
  display:flex; align-items:center; justify-content:space-between; gap:20px; flex-wrap:wrap;
  padding:18px 26px; background:rgba(251,252,250,0.9); backdrop-filter:blur(6px);
  border-bottom:1px solid var(--line); position:sticky; top:0; z-index:20;
}
.brand{display:flex; align-items:center; gap:12px;}
.mark{width:40px;height:40px;border:1px solid var(--line-strong);border-radius:10px;display:grid;place-items:center;background:var(--panel);}
.title{font-weight:700;font-size:19px;letter-spacing:-0.02em;}
.subtitle{font-size:11.5px;color:var(--muted);letter-spacing:0.02em;text-transform:lowercase;}
.conditions{display:flex;gap:8px;flex-wrap:wrap;}
.condfield{display:flex;flex-direction:column;gap:3px;}
.cond-label{font-size:10px;text-transform:uppercase;letter-spacing:0.08em;color:var(--muted);font-weight:600;}
.cond-unit{color:var(--line-strong);}
.cond-input{
  width:74px;font-family:'JetBrains Mono',monospace;font-size:13px;font-weight:600;
  padding:6px 8px;border:1px solid var(--line-strong);border-radius:7px;background:var(--panel);color:var(--ink);
}
.cond-input:focus-visible{outline:2px solid var(--primary);outline-offset:1px;}

/* Tabs */
.tabs{display:flex;gap:4px;padding:16px 26px 0;max-width:1120px;margin:0 auto;}
.tab{
  font-family:inherit;font-size:14px;font-weight:600;letter-spacing:-0.01em;
  padding:10px 18px;border:none;background:none;color:var(--muted);cursor:pointer;
  border-bottom:2px solid transparent;transition:color .15s,border-color .15s;
}
.tab:hover{color:var(--ink);}
.tab.active{color:var(--primary-deep);border-bottom-color:var(--primary);}
.tab:focus-visible{outline:2px solid var(--primary);outline-offset:2px;border-radius:4px;}

/* Content */
.content{max-width:1120px;margin:0 auto;padding:18px 26px;}
.tabbody{display:flex;flex-direction:column;gap:18px;}
.grid2{display:grid;grid-template-columns:1fr 1fr;gap:16px;}
.grid3{display:grid;grid-template-columns:1fr 1fr 1fr;gap:16px;}
@media(max-width:820px){.grid2,.grid3{grid-template-columns:1fr;}}

.panel{background:var(--panel);border:1px solid var(--line);border-radius:14px;padding:16px 18px;}
.panel-eyebrow{font-size:10.5px;text-transform:uppercase;letter-spacing:0.1em;font-weight:700;color:var(--primary-deep);margin-bottom:10px;}
.section-eyebrow{font-size:11px;text-transform:uppercase;letter-spacing:0.1em;font-weight:700;color:var(--muted);margin:4px 2px -2px;}
.section-eyebrow.flat{margin:0;}
.section-eyebrow.mt{margin-top:14px;}

.seqinput{
  width:100%;min-height:64px;resize:vertical;
  font-family:'JetBrains Mono',monospace;font-size:14px;line-height:1.5;letter-spacing:0.06em;
  padding:10px 12px;border:1px solid var(--line-strong);border-radius:9px;background:var(--panel-2);color:var(--ink);
}
.seqinput:focus-visible{outline:2px solid var(--primary);outline-offset:1px;background:var(--panel);}

.seqline{display:flex;align-items:center;gap:7px;flex-wrap:wrap;margin:10px 0 2px;}
.tick{font-family:'JetBrains Mono',monospace;font-size:11px;color:var(--muted);font-weight:600;}
.seqbases{font-family:'JetBrains Mono',monospace;font-size:14px;letter-spacing:0.12em;word-break:break-all;}
.seqcap{font-size:11px;color:var(--muted);margin-left:6px;}
.bA{color:var(--bA);} .bC{color:var(--bC);} .bG{color:var(--bG);} .bT{color:var(--bT);}

.metricrow{display:grid;grid-template-columns:repeat(4,1fr);gap:10px;margin-top:12px;}
.metricrow.four{grid-template-columns:repeat(4,1fr);}
@media(max-width:520px){.metricrow{grid-template-columns:repeat(2,1fr);}}
.readout{background:var(--panel-2);border:1px solid var(--line);border-radius:9px;padding:8px 10px;}
.ro-label{font-size:9.5px;text-transform:uppercase;letter-spacing:0.07em;color:var(--muted);font-weight:600;white-space:nowrap;}
.ro-value{font-family:'JetBrains Mono',monospace;font-size:20px;font-weight:600;letter-spacing:-0.01em;margin-top:2px;}
.ro-unit{font-size:11px;color:var(--muted);font-weight:400;}
.ro-primary{color:var(--primary-deep);}
.ro-alert{color:var(--red);}
.ro-ok{color:var(--green);}

/* Ta banner */
.ta-banner{
  display:flex;align-items:baseline;gap:14px;flex-wrap:wrap;
  background:var(--primary-soft);border:1px solid var(--primary);border-radius:12px;padding:12px 18px;
}
.ta-label{font-size:12px;font-weight:600;color:var(--primary-deep);}
.ta-value{font-family:'JetBrains Mono',monospace;font-size:24px;font-weight:700;color:var(--primary-deep);}
.ta-note{font-size:11px;color:var(--primary-deep);opacity:.8;}

/* Dimer cards */
.dimercard{background:var(--panel);border:1px solid var(--line);border-radius:12px;padding:14px;}
.dimerhead{display:flex;align-items:center;justify-content:space-between;gap:8px;margin-bottom:10px;}
.dimertitle{font-size:12.5px;font-weight:600;}
.align{
  font-family:'JetBrains Mono',monospace;font-size:12.5px;line-height:1.35;
  background:var(--panel-2);border:1px solid var(--line);border-radius:8px;
  padding:10px 12px;overflow-x:auto;white-space:pre;color:var(--ink);margin:0 0 10px;
}
.dimerstats{display:grid;grid-template-columns:repeat(auto-fit,minmax(84px,1fr));gap:8px;}
.dimerstats .ro-value{font-size:16px;}

/* Copy buttons + selection bar */
.copybtn{
  font-family:inherit;font-size:11.5px;font-weight:600;color:var(--primary-deep);
  background:var(--panel);border:1px solid var(--primary);border-radius:7px;
  padding:6px 11px;cursor:pointer;white-space:nowrap;transition:background .15s,color .15s;
}
.copybtn:hover{background:var(--primary-soft);}
.copybtn.copied{background:var(--primary);color:#fff;border-color:var(--primary);}
.copybtn:disabled{opacity:.4;cursor:default;border-color:var(--line-strong);color:var(--muted);}
.copybtn:focus-visible{outline:2px solid var(--primary);outline-offset:2px;}
.selbar{display:flex;align-items:center;gap:10px;flex-wrap:wrap;margin-top:12px;padding-top:12px;border-top:1px dashed var(--line);}
.selinfo{font-size:12px;color:var(--muted);margin-right:auto;}
.selinfo strong{font-family:'JetBrains Mono',monospace;color:var(--primary-deep);}
.framecopy{display:flex;gap:8px;flex-wrap:wrap;margin-left:auto;}
.sectionnote{font-size:11.5px;color:var(--muted);margin:2px 2px 0;line-height:1.5;}

/* About tab */
.about{max-width:820px;}
.about p{font-size:13.5px;line-height:1.65;margin:0 0 10px;color:var(--ink);}
.about p:last-child{margin-bottom:0;}
.abouthero{background:var(--panel);border:1px solid var(--line);border-left:3px solid var(--primary);border-radius:14px;padding:22px 24px;}
.abouttitle{font-size:26px;font-weight:700;letter-spacing:-0.03em;margin:0 0 8px;}
.aboutlede{font-size:14.5px !important;line-height:1.6 !important;color:var(--muted) !important;max-width:62ch;}
.aboutlinks{display:flex;gap:10px;flex-wrap:wrap;margin-top:14px;}
.abtn{font-size:12.5px;font-weight:600;text-decoration:none;padding:8px 15px;border-radius:8px;background:var(--primary);color:#fff;border:1px solid var(--primary);transition:opacity .15s;}
.abtn:hover{opacity:.88;}
.abtn.ghost{background:transparent;color:var(--primary-deep);}
.abtn.ghost:hover{background:var(--primary-soft);opacity:1;}
.abtn:focus-visible{outline:2px solid var(--primary);outline-offset:2px;}
.aboutsec{background:var(--panel);border:1px solid var(--line);border-radius:14px;padding:18px 22px;}
.abouth{font-size:11px;text-transform:uppercase;letter-spacing:0.1em;font-weight:700;color:var(--primary-deep);margin-bottom:9px;}
.aboutgrid{display:grid;grid-template-columns:repeat(3,1fr);gap:14px;}
@media(max-width:760px){.aboutgrid{grid-template-columns:1fr;}}
.aboutcard{background:var(--panel-2);border:1px solid var(--line);border-radius:11px;padding:14px 15px;}
.aboutcard p{font-size:12.5px !important;line-height:1.6 !important;color:var(--muted) !important;margin:0 !important;}
.acnum{font-family:'JetBrains Mono',monospace;font-size:10.5px;color:var(--line-strong);font-weight:700;letter-spacing:0.08em;}
.acnote{margin-top:10px !important;padding-top:9px;border-top:1px dashed var(--line-strong);color:var(--ink) !important;}
.acnote strong{color:var(--primary-deep);}
.acname{font-size:14px;font-weight:700;margin:2px 0 7px;letter-spacing:-0.01em;}
.callout{background:var(--primary-soft);border:1px solid var(--primary);border-radius:14px;padding:18px 22px;}
.callout.warn{background:var(--amber-soft);border-color:var(--amber);}
.callout.warn .abouth{color:var(--amber);}
.aboutlist{margin:0;padding-left:18px;}
.aboutlist li{font-size:13px;line-height:1.65;margin-bottom:9px;}
.aboutlist li:last-child{margin-bottom:0;}
.aboutlist strong{color:var(--primary-deep);}
.cmdrow{display:flex;align-items:flex-start;gap:10px;margin:4px 0 10px;}
.cmd{flex:1;font-family:'JetBrains Mono',monospace;font-size:12.5px;line-height:1.7;background:var(--panel-2);border:1px solid var(--line);border-radius:9px;padding:12px 14px;margin:0;overflow-x:auto;color:var(--ink);}
.aboutfoot{display:flex;gap:9px;flex-wrap:wrap;font-size:11.5px;color:var(--muted);padding:2px 4px;}
.dot{color:var(--line-strong);}

.chip{font-size:10.5px;font-weight:700;text-transform:uppercase;letter-spacing:0.05em;padding:3px 9px;border-radius:20px;white-space:nowrap;}
.chip-ok{background:var(--primary-soft);color:var(--primary-deep);}
.chip-warn{background:var(--amber-soft);color:var(--amber);}
.chip-alert{background:var(--red-soft);color:var(--red);}

.warnline{font-size:12px;color:var(--red);margin:8px 0 0;font-weight:500;}
.okline{font-size:12px;color:var(--green);margin:8px 0 0;font-weight:500;}
.muted{color:var(--muted);} .small{font-size:12px;}

/* Scanner */
.lenhint{font-family:'JetBrains Mono',monospace;font-size:12px;color:var(--ink);margin-top:8px;}
.seqtools{display:flex;align-items:center;gap:14px;margin-top:10px;flex-wrap:wrap;}
.seqtools .lenhint{margin-top:0;}
.revbtn{font-family:inherit;font-size:12.5px;font-weight:600;color:var(--primary-deep);background:var(--primary-soft);border:1px solid var(--primary);border-radius:8px;padding:7px 13px;cursor:pointer;transition:background .15s;}
.revbtn:hover{background:#C3E6E0;}
.revbtn:disabled{opacity:.45;cursor:default;}
.revbtn:focus-visible{outline:2px solid var(--primary);outline-offset:2px;}
.seqviewer{cursor:crosshair;user-select:none;touch-action:none;padding:6px 2px;}
.seqviewer:focus-visible{outline:2px solid var(--primary);outline-offset:3px;border-radius:6px;}
.seqrow{display:flex;align-items:center;gap:8px;margin-bottom:2px;}
.gutter{flex:0 0 auto;width:38px;text-align:right;font-family:'JetBrains Mono',monospace;font-size:11px;color:var(--muted);user-select:none;}
.rowbases{display:flex;}
.vbase{
  flex:0 0 auto;display:inline-flex;align-items:center;justify-content:center;height:26px;
  font-family:'JetBrains Mono',monospace;font-size:15px;font-weight:500;transition:opacity .1s;
}
.vbase.outsel{opacity:.3;}
.vbase.insel{opacity:1;font-weight:700;background:var(--primary-soft);border-top:1.5px solid var(--primary);border-bottom:1.5px solid var(--primary);}
.vbase.selstart{border-left:2px solid var(--primary);border-top-left-radius:6px;border-bottom-left-radius:6px;}
.vbase.selend{border-right:2px solid var(--primary);border-top-right-radius:6px;border-bottom-right-radius:6px;}

.sliders{display:flex;flex-direction:column;gap:10px;margin-top:16px;}
.sliderrow{display:flex;align-items:center;gap:12px;}
.sliderrow>span{font-size:11px;text-transform:uppercase;letter-spacing:0.06em;color:var(--muted);font-weight:600;width:64px;}
.sliderrow input[type=range]{flex:1;accent-color:var(--primary);height:4px;}
.numin{width:66px;font-family:'JetBrains Mono',monospace;font-size:13px;font-weight:600;padding:5px 7px;border:1px solid var(--line-strong);border-radius:6px;background:var(--panel-2);color:var(--ink);}
.numin:focus-visible{outline:2px solid var(--primary);outline-offset:1px;}

.live{background:var(--panel);border:1px solid var(--line);border-radius:14px;padding:16px 18px;}
.livehead{display:flex;align-items:center;justify-content:space-between;}
.livepos{font-family:'JetBrains Mono',monospace;font-size:12px;color:var(--primary-deep);font-weight:600;}

.foot{max-width:1120px;margin:20px auto 0;padding:0 26px;font-size:11px;color:var(--muted);line-height:1.6;}

/* Amplify tab */
.seqinput.tall{min-height:104px;}
.stringency{display:flex;align-items:center;gap:16px;flex-wrap:wrap;background:var(--panel);border:1px solid var(--line);border-radius:12px;padding:12px 16px;}
.strlabel{font-size:10.5px;text-transform:uppercase;letter-spacing:0.1em;font-weight:700;color:var(--primary-deep);}
.strfield{display:flex;align-items:center;gap:8px;}
.strfield>span{font-size:11.5px;color:var(--muted);font-weight:600;}
.strnote{font-size:11px;color:var(--muted);flex:1;min-width:200px;}

.verdict{border-radius:12px;padding:14px 18px;border:1px solid;}
.v-ok{background:var(--primary-soft);border-color:var(--primary);}
.v-warn{background:var(--amber-soft);border-color:var(--amber);}
.v-alert{background:var(--red-soft);border-color:var(--red);}
.v-idle{background:var(--panel-2);border-color:var(--line-strong);}
.verdicthead{font-size:17px;font-weight:700;letter-spacing:-0.01em;}
.v-ok .verdicthead{color:var(--primary-deep);} .v-warn .verdicthead{color:var(--amber);} .v-alert .verdicthead{color:var(--red);} .v-idle .verdicthead{color:var(--muted);}
.verdictsub{font-size:12.5px;margin-top:4px;line-height:1.5;color:var(--ink);opacity:.85;}
.verdictta{font-size:12.5px;margin-top:8px;color:var(--primary-deep);}
.verdictta strong{font-family:'JetBrains Mono',monospace;font-size:15px;}

.siterow{display:flex;align-items:center;gap:10px;flex-wrap:wrap;padding:7px 0;border-bottom:1px dashed var(--line);font-size:12px;}
.siterow:last-child{border-bottom:none;}
.strandtag{font-size:10px;font-weight:700;text-transform:uppercase;letter-spacing:0.05em;padding:3px 8px;border-radius:20px;white-space:nowrap;}
.st-p{background:var(--primary-soft);color:var(--primary-deep);}
.st-m{background:#E4E7F5;color:#3B4A7A;}
.sitepos{font-family:'JetBrains Mono',monospace;font-weight:600;}
.sitemeta{color:var(--muted);}
.warntext{color:var(--amber);font-weight:600;}

.prodcard{background:var(--panel);border:1px solid var(--line);border-radius:12px;padding:12px 16px;}
.prodhead{display:flex;align-items:baseline;gap:14px;flex-wrap:wrap;cursor:pointer;}
.prodsize{font-family:'JetBrains Mono',monospace;font-size:19px;font-weight:700;color:var(--primary-deep);}
.prodrange,.prodpair{font-size:12px;color:var(--muted);}
.prodtoggle{margin-left:auto;font-size:11px;color:var(--primary);font-weight:600;}
.ampseq{
  font-family:'JetBrains Mono',monospace;font-size:12.5px;line-height:1.7;word-break:break-all;
  background:var(--panel-2);border:1px solid var(--line);border-radius:8px;padding:10px 12px;margin-top:10px;
}
.ampF{background:var(--primary-soft);color:var(--primary-deep);font-weight:700;}
.ampR{background:#F3E2CE;color:var(--amber);font-weight:700;}

/* Translation viewer */
.coding{margin-top:12px;}
.framebar{display:flex;align-items:center;gap:12px;flex-wrap:wrap;background:var(--panel-2);border:1px solid var(--line);border-radius:9px;padding:9px 13px;margin-bottom:10px;}
.framelabel{font-size:10.5px;text-transform:uppercase;letter-spacing:0.09em;font-weight:700;color:var(--primary-deep);}
.frameslider{flex:0 1 190px;accent-color:var(--primary);height:4px;}
.framevalue{font-family:'JetBrains Mono',monospace;font-size:15px;font-weight:700;color:var(--primary-deep);min-width:28px;}
.framestats{font-size:11.5px;color:var(--muted);display:flex;align-items:center;gap:7px;flex-wrap:wrap;}
.framecleartag{background:var(--primary-soft);color:var(--primary-deep);font-size:10px;font-weight:700;text-transform:uppercase;letter-spacing:0.05em;padding:2px 7px;border-radius:20px;}
.cvbody{background:var(--panel-2);border:1px solid var(--line);border-radius:8px;padding:10px 8px;overflow-x:auto;}
.cvrow{margin-bottom:7px;}
.cvrow:last-child{margin-bottom:0;}
.cvline{display:flex;align-items:center;white-space:nowrap;}
.cvgutter{flex:0 0 auto;width:40px;text-align:right;padding-right:6px;font-family:'JetBrains Mono',monospace;font-size:10px;color:var(--muted);user-select:none;}
.cvaa,.cvbase{flex:0 0 auto;display:inline-flex;align-items:center;justify-content:center;font-family:'JetBrains Mono',monospace;}
.cvaa{font-size:11.5px;font-weight:700;color:var(--primary-deep);height:15px;}
.aastop{color:var(--red);}
.aamet{color:var(--green);}
.cvbase{font-size:12px;height:19px;color:var(--ink);}
.codonstart{box-shadow:inset 1px 0 0 var(--line-strong);}
.protbox{margin-top:10px;}
.protbox summary{font-size:11.5px;color:var(--primary-deep);font-weight:600;cursor:pointer;}
.protseq{font-family:'JetBrains Mono',monospace;font-size:12px;line-height:1.7;word-break:break-all;background:var(--panel-2);border:1px solid var(--line);border-radius:8px;padding:9px 11px;margin-top:7px;letter-spacing:0.06em;}
.prodbody{font-size:12px;color:var(--muted);}
.ellip{color:var(--muted);font-style:italic;}
.amplegend{display:flex;gap:16px;flex-wrap:wrap;font-size:11px;color:var(--muted);margin-top:8px;align-items:center;}
.sw{display:inline-block;width:10px;height:10px;border-radius:3px;margin-right:5px;vertical-align:-1px;}
.swmid{background:var(--line-strong);}

.checkrow{display:flex;align-items:baseline;gap:10px;padding:6px 0;border-bottom:1px dashed var(--line);font-size:12.5px;}
.checkrow:last-child{border-bottom:none;}
.checkmark{flex:0 0 auto;width:17px;height:17px;border-radius:50%;display:inline-flex;align-items:center;justify-content:center;font-size:10px;font-weight:700;}
.cm-ok{background:var(--primary-soft);color:var(--primary-deep);}
.cm-warn{background:var(--amber-soft);color:var(--amber);}
.cm-bad{background:var(--red-soft);color:var(--red);}
.checklabel{font-weight:600;min-width:118px;}
.checkdetail{color:var(--muted);font-family:'JetBrains Mono',monospace;font-size:11.5px;}

@media(prefers-reduced-motion:reduce){*{transition:none !important;}}
`;
