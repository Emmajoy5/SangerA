/* Sequence tools: FASTA and accession parsing, orientation, pairwise and multiple alignment, consensus,
   distances, Neighbor-Joining / UPGMA trees, bootstrap, Newick, SVG tree, primer trimming, NCBI fetch.
   Pure functions, no DOM. */
const SeqTools = (() => {
'use strict';

/* ---------- IUPAC ---------- */
const MASK = { A: 1, C: 2, G: 4, T: 8, R: 5, Y: 10, S: 6, W: 9, K: 12, M: 3, B: 14, D: 13, H: 11, V: 7, N: 15 };
const CODE_OF = {}; Object.keys(MASK).forEach(k => { CODE_OF[MASK[k]] = k; });
const COMP = { A: 'T', C: 'G', G: 'C', T: 'A', R: 'Y', Y: 'R', S: 'S', W: 'W', K: 'M', M: 'K', B: 'V', D: 'H', H: 'D', V: 'B', N: 'N', '-': '-' };
const popcnt = m => (m & 1) + ((m >> 1) & 1) + ((m >> 2) & 1) + ((m >> 3) & 1);
function revcomp(s) { let o = ''; for (let i = s.length - 1; i >= 0; i--) o += COMP[s[i]] || 'N'; return o; }
function codeFor(bases) { let m = 0; for (const b of bases) m |= MASK[b] || 0; return CODE_OF[m] || 'N'; }

/* ---------- parsing ---------- */
/* Accepts FASTA with any number of records, or one bare sequence. Digits and spaces (GenBank style) are ignored. */
function parseFasta(text, o = {}) {
  const keepGaps = !!o.keepGaps, out = [];
  const lines = String(text).replace(/^﻿/, '').split(/\r?\n/);
  let cur = null, n = 0;
  const start = name => { cur = { name, raw: '' }; out.push(cur); };
  for (const l of lines) {
    if (l.startsWith('>')) { start(l.slice(1).trim()); } else if (l.trim() && !l.startsWith(';')) { if (!cur) start(''); cur.raw += l; }
  }
  return out.map(r => {
    let s = r.raw.toUpperCase().replace(/[\s\d*]/g, '').replace(/U/g, 'T');
    if (!keepGaps) s = s.replace(/[-.]/g, ''); else s = s.replace(/\./g, '-');
    const bad = s.replace(keepGaps ? /[ACGTRYSWKMBDHVN-]/g : /[ACGTRYSWKMBDHVN]/g, '').length;
    const name = r.name || `sequence_${++n}`;
    const sp = name.search(/\s/);
    return { name, id: sp < 0 ? name : name.slice(0, sp), seq: s, invalid: bad, protein: bad > 0 && bad > s.length * 0.2 };
  });
}
const ACC_RE = /^(?:[A-Z]{1,2}\d{5,6}|[A-Z]{3}\d{5}|[A-Z]{4,6}\d{8,10}|[A-Z]{2}_\d{6,9}|NZ_[A-Z]{4}\d{8,10})(?:\.\d{1,3})?$/;
/* -> {ok:[unique accessions], bad:[strings that do not look like accessions]} */
function parseAccessions(text) {
  const ok = [], bad = [], seen = new Set();
  String(text).split(/[\s,;|]+/).map(t => t.trim()).filter(Boolean).forEach(t => {
    const u = t.toUpperCase().replace(/^GB\|/, '');
    if (ACC_RE.test(u)) { if (!seen.has(u)) { seen.add(u); ok.push(u); } } else bad.push(t);
  });
  return { ok, bad };
}
function seqStats(s) {
  let gc = 0, n = 0, amb = 0, acgt = 0;
  for (const c of s) { if (c === 'G' || c === 'C') gc++; if (c === 'N') n++; else if ('ACGT'.includes(c)) acgt++; else amb++; }
  return { length: s.length, gc: acgt ? Math.round(1000 * gc / acgt) / 10 : 0, n, ambiguous: amb };
}

/* ---------- orientation ---------- */
function kmers(s, k) { const set = new Set(); for (let i = 0; i + k <= s.length; i++) set.add(s.substr(i, k)); return set; }
/* Which sequences look reverse-complemented relative to the longest one? -> array of booleans */
function detectOrientation(seqs, k = 8) {
  if (seqs.length < 2) return seqs.map(() => false);
  let ref = 0; seqs.forEach((s, i) => { if (s.length > seqs[ref].length) ref = i; });
  const rk = kmers(seqs[ref], k);
  return seqs.map((s, i) => {
    if (i === ref) return false;
    let f = 0, r = 0; for (const x of kmers(s, k)) if (rk.has(x)) f++; for (const x of kmers(revcomp(s), k)) if (rk.has(x)) r++;
    return r >= 5 && r > f * 2;
  });
}

/* ---------- pairwise alignment (affine gaps, Gotoh) ---------- */
const SCORE = new Int8Array(256);
for (let a = 1; a < 16; a++) for (let b = 1; b < 16; b++) {
  SCORE[a * 16 + b] = (a === 15 || b === 15) ? 0 : (a === b && popcnt(a) === 1) ? 2 : (a & b) ? 1 : -3;
}
const GAP_OPEN = -8, GAP_EXT = -2, NEG = -1e9, MAX_CELLS = 4e7;
const toMasks = s => { const u = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) u[i] = MASK[s[i]] || 15; return u; };

/* mode 'overlap': free end gaps on both sequences (reads of different extent). mode 'global': end gaps cost.
   -> {cols:[[i|-1, j|-1]...], score, pairs, matches, identity} */
function pairAlign(a, b, o = {}) {
  const n = a.length, m = b.length, free = (o.mode || 'overlap') === 'overlap';
  if (!n || !m) throw new Error('Cannot align an empty sequence.');
  if ((n + 1) * (m + 1) > MAX_CELLS) throw new Error(`These sequences are too long to align in the browser (${n} x ${m} bases). Use a shorter region, for example the gene you are comparing.`);
  const A = toMasks(a), B = toMasks(b), W = m + 1, T = new Uint8Array((n + 1) * W);
  let pM = new Int32Array(W), pX = new Int32Array(W), pY = new Int32Array(W), cM = new Int32Array(W), cX = new Int32Array(W), cY = new Int32Array(W);
  pM[0] = 0; pX[0] = NEG; pY[0] = NEG;
  for (let j = 1; j <= m; j++) { pM[j] = NEG; pX[j] = NEG; pY[j] = free ? 0 : GAP_OPEN + GAP_EXT * (j - 1); }
  let bestV = NEG, bestI = 0, bestJ = 0, bestS = 0;
  const consider = (i, j, M, X, Y) => {
    let v = M, s = 0; if (X > v) { v = X; s = 1; } if (Y > v) { v = Y; s = 2; }
    if (v > bestV) { bestV = v; bestI = i; bestJ = j; bestS = s; }
  };
  for (let i = 1; i <= n; i++) {
    cM[0] = NEG; cY[0] = NEG; cX[0] = free ? 0 : GAP_OPEN + GAP_EXT * (i - 1);
    for (let j = 1; j <= m; j++) {
      const s = SCORE[A[i - 1] * 16 + B[j - 1]];
      let v = pM[j - 1], t = 0; if (pX[j - 1] > v) { v = pX[j - 1]; t = 1; } if (pY[j - 1] > v) { v = pY[j - 1]; t = 2; }
      cM[j] = v + s; let tr = t;
      let x = pM[j] + GAP_OPEN, tx = 0; if (pY[j] + GAP_OPEN > x) { x = pY[j] + GAP_OPEN; tx = 2; } if (pX[j] + GAP_EXT > x) { x = pX[j] + GAP_EXT; tx = 1; }
      cX[j] = x; tr |= tx << 2;
      let y = cM[j - 1] + GAP_OPEN, ty = 0; if (cX[j - 1] + GAP_OPEN > y) { y = cX[j - 1] + GAP_OPEN; ty = 1; } if (cY[j - 1] + GAP_EXT > y) { y = cY[j - 1] + GAP_EXT; ty = 2; }
      cY[j] = y; tr |= ty << 4;
      T[i * W + j] = tr;
      if (free ? (i === n || j === m) : (i === n && j === m)) consider(i, j, cM[j], cX[j], cY[j]);
    }
    [pM, cM] = [cM, pM]; [pX, cX] = [cX, pX]; [pY, cY] = [cY, pY];
  }
  const cols = [];
  let i = bestI, j = bestJ, st = bestS;
  for (let k = n - 1; k >= i; k--) cols.push([k, -1]);
  for (let k = m - 1; k >= j; k--) cols.push([-1, k]);
  while (i > 0 && j > 0) {
    const tr = T[i * W + j];
    if (st === 0) { cols.push([i - 1, j - 1]); st = tr & 3; i--; j--; }
    else if (st === 1) { cols.push([i - 1, -1]); st = (tr >> 2) & 3; i--; }
    else { cols.push([-1, j - 1]); st = (tr >> 4) & 3; j--; }
  }
  for (let k = i - 1; k >= 0; k--) cols.push([k, -1]);
  for (let k = j - 1; k >= 0; k--) cols.push([-1, k]);
  cols.reverse();
  let pairs = 0, matches = 0;
  cols.forEach(([x, y]) => { if (x >= 0 && y >= 0) { pairs++; if (a[x] === b[y] && a[x] !== 'N') matches++; } });
  return { cols, score: bestV, pairs, matches, identity: pairs ? Math.round(1000 * matches / pairs) / 10 : 0 };
}

/* ---------- multiple alignment: centre-star ---------- */
/* seqs: array of strings. -> {rows, centre, length, identityToCentre:[...]} */
function* msaGen(seqs, o = {}) {
  const k = seqs.length;
  if (k < 2) throw new Error('Add at least two sequences to align.');
  const mode = o.mode || 'overlap';
  // centre = sequence sharing the most 8-mers with the others (cheap and stable)
  const ks = seqs.map(s => kmers(s, 8)); let centre = 0, bestSh = -1;
  for (let i = 0; i < k; i++) {
    let sh = 0; for (let j = 0; j < k; j++) if (i !== j) for (const x of ks[j]) if (ks[i].has(x)) sh++;
    if (sh > bestSh || (sh === bestSh && seqs[i].length > seqs[centre].length)) { bestSh = sh; centre = i; }
  }
  const c = seqs[centre], n = c.length, ins = new Array(k), cell = new Array(k), ident = new Array(k).fill(100);
  const width = new Int32Array(n + 1);
  for (let r = 0; r < k; r++) {
    if (r === centre) continue;
    const al = pairAlign(c, seqs[r], { mode }); ident[r] = al.identity; yield r;
    const slots = Array.from({ length: n + 1 }, () => ''), mapped = new Array(n).fill('-'); let slot = 0;
    for (const [x, y] of al.cols) {
      if (x >= 0) { mapped[x] = y >= 0 ? seqs[r][y] : '-'; slot = x + 1; } else slots[slot] += seqs[r][y];
    }
    ins[r] = slots; cell[r] = mapped; slots.forEach((t, s) => { if (t.length > width[s]) width[s] = t.length; });
  }
  const rows = seqs.map((s, r) => {
    if (r === centre) { let o2 = ''; for (let p = 0; p <= n; p++) { o2 += '-'.repeat(width[p]); if (p < n) o2 += c[p]; } return o2; }
    let o2 = '';
    for (let p = 0; p <= n; p++) {
      const t = ins[r][p], pad = '-'.repeat(width[p] - t.length);
      o2 += p === 0 ? pad + t : t + pad;               // overhang before the centre hugs it; later insertions start at the left
      if (p < n) o2 += cell[r][p];
    }
    return o2;
  });
  return { rows, centre, length: rows[0].length, identityToCentre: ident };
}
function msa(seqs, o = {}) { const g = msaGen(seqs, o); let x; while (!(x = g.next()).done); return x.value; }
/* Same, but gives the page a turn between sequences so it stays responsive; returns null if cancelled. */
async function msaAsync(seqs, o = {}) {
  const g = msaGen(seqs, o); let x, n = 0;
  while (!(x = g.next()).done) { n++; if (o.cancelled && o.cancelled()) return null; if (o.onProgress) o.onProgress(n, seqs.length - 1); await new Promise(r => setTimeout(r, 0)); }
  return x.value;
}
/* Remove columns where more than maxGapFrac of the rows have a gap. */
function dropGappyColumns(rows, maxGapFrac) {
  const L = rows[0].length, keep = [];
  for (let c = 0; c < L; c++) { let g = 0; for (const r of rows) if (r[c] === '-') g++; if (g / rows.length <= maxGapFrac) keep.push(c); }
  return rows.map(r => keep.map(c => r[c]).join(''));
}
/* Cut the ragged ends: leading/trailing columns where fewer than minFrac of the rows have a base. */
function trimRaggedEnds(rows, minFrac) {
  const L = rows[0].length, k = rows.length, occ = c => { let n = 0; for (const r of rows) if (r[c] !== '-') n++; return n / k; };
  let s = 0, e = L; while (s < e && occ(s) < minFrac) s++; while (e > s && occ(e - 1) < minFrac) e--;
  return { rows: rows.map(r => r.slice(s, e)), cutLeft: s, cutRight: L - e };
}
function alignmentStats(rows) {
  const L = rows[0].length, k = rows.length; let conserved = 0, gapCells = 0, variable = 0;
  for (let c = 0; c < L; c++) {
    const seen = new Set(); let g = 0;
    for (const r of rows) { if (r[c] === '-') g++; else seen.add(r[c]); }
    gapCells += g; if (!g && seen.size === 1) conserved++; else if (seen.size > 1) variable++;
  }
  return { sequences: k, length: L, conserved, variable, conservedPct: L ? Math.round(1000 * conserved / L) / 10 : 0, gapPct: L ? Math.round(1000 * gapCells / (L * k)) / 10 : 0 };
}
function isAligned(records) { return records.length > 1 && records.every(r => r.seq.length === records[0].seq.length) && records.some(r => r.seq.includes('-')); }

/* ---------- consensus ---------- */
/* rows: aligned strings.  threshold: share of informative rows a base needs (0.5 = majority).
   iupac: when no base reaches the threshold (or two tie) write an ambiguity code, otherwise N.
   minDepth: ends covered by fewer than this many sequences are cut; inside they become N. */
function consensus(rows, o = {}) {
  const thr = o.threshold ?? 0.5, minDepth = Math.max(1, o.minDepth ?? 1), iupac = o.iupac !== false;
  const L = rows[0].length, k = rows.length, cols = [];
  for (let c = 0; c < L; c++) {
    const cnt = [0, 0, 0, 0]; let gaps = 0, used = 0;
    for (let r = 0; r < k; r++) {
      const ch = rows[r][c];
      if (ch === '-') { gaps++; continue; }
      const m = MASK[ch]; if (!m || m === 15) continue;
      const share = 1 / popcnt(m); for (let b = 0; b < 4; b++) if (m & (1 << b)) cnt[b] += share; used++;
    }
    cols.push({ cnt, gaps, depth: used, present: k - gaps });
  }
  let s = 0, e = L;
  while (s < e && cols[s].depth < minDepth) s++;
  while (e > s && cols[e - 1].depth < minDepth) e--;
  let seq = '', gapsDropped = 0, ambiguous = 0, lowDepth = 0, sumFrac = 0, nFrac = 0; const detail = [];
  const B = 'ACGT';
  for (let c = s; c < e; c++) {
    const { cnt, gaps, depth } = cols[c];
    if (gaps * 2 > k || (depth === 0 && gaps > 0)) { gapsDropped++; continue; }          // most sequences have a gap: no base here
    let ch, frac = 0;
    if (depth < minDepth) { ch = 'N'; lowDepth++; }
    else {
      const tot = cnt[0] + cnt[1] + cnt[2] + cnt[3];
      const ord = [0, 1, 2, 3].sort((x, y) => cnt[y] - cnt[x] || x - y);
      frac = cnt[ord[0]] / tot;
      const tie = cnt[ord[0]] === cnt[ord[1]];
      if (frac >= thr - 1e-9 && !tie) ch = B[ord[0]];
      else if (!iupac) ch = 'N';
      else {
        let cum = 0, set = '';
        for (const b of ord) { if (cnt[b] === 0) break; set += B[b]; cum += cnt[b] / tot; if (cum >= thr - 1e-9 && !(cnt[b] === (cnt[ord[ord.indexOf(b) + 1]] ?? -1))) break; }
        ch = codeFor(set);
      }
      if (ch === 'N') ambiguous++; else if (!B.includes(ch)) ambiguous++;
      sumFrac += frac; nFrac++;
    }
    seq += ch; detail.push({ ch, depth, frac: Math.round(frac * 1000) / 1000 });
  }
  return { sequence: seq, detail, length: seq.length, ambiguous, gapsDropped, lowDepth, cutLeft: s, cutRight: L - e,
    meanAgreement: nFrac ? Math.round(1000 * sumFrac / nFrac) / 10 : 0, rows: k, threshold: thr, minDepth, iupac };
}

/* ---------- distances ---------- */
const BASE = { A: 0, C: 1, G: 2, T: 3 };
const isPurine = b => b === 0 || b === 2;
function encode(rows) { return rows.map(r => { const u = new Uint8Array(r.length); for (let i = 0; i < r.length; i++) { const v = BASE[r[i]]; u[i] = v === undefined ? 4 : v; } return u; }); }
/* Pairwise deletion: a column counts for a pair only if both have A, C, G or T there. */
function pairDist(a, b, cols, model) {
  let n = 0, ts = 0, tv = 0;
  for (let q = 0; q < cols.length; q++) {
    const c = cols[q], x = a[c], y = b[c]; if (x > 3 || y > 3) continue;
    n++; if (x !== y) { if (isPurine(x) === isPurine(y)) ts++; else tv++; }
  }
  if (n < (cols.length > 10 ? 10 : 1)) return { d: NaN, n };
  const p = (ts + tv) / n;
  if (model === 'p') return { d: p, n };
  if (model === 'jc') { const t = 1 - 4 * p / 3; return { d: t > 0 ? -0.75 * Math.log(t) : NaN, n }; }
  const P = ts / n, Q = tv / n, t1 = 1 - 2 * P - Q, t2 = 1 - 2 * Q;
  return { d: t1 > 0 && t2 > 0 ? -0.5 * Math.log(t1) - 0.25 * Math.log(t2) : NaN, n };
}
function distanceMatrix(rows, model = 'k2p', colIdx) {
  const E = Array.isArray(rows) && rows[0] instanceof Uint8Array ? rows : encode(rows), k = E.length, L = E[0].length;
  const cols = colIdx || Array.from({ length: L }, (_, i) => i);
  const D = Array.from({ length: k }, () => new Array(k).fill(0)), N = Array.from({ length: k }, () => new Array(k).fill(0));
  let maxFinite = 0, bad = 0;
  for (let i = 0; i < k; i++) for (let j = i + 1; j < k; j++) {
    const { d, n } = pairDist(E[i], E[j], cols, model); D[i][j] = D[j][i] = d; N[i][j] = N[j][i] = n;
    if (Number.isFinite(d)) maxFinite = Math.max(maxFinite, d);
  }
  const fill = maxFinite > 0 ? maxFinite * 1.5 : 1;
  for (let i = 0; i < k; i++) for (let j = i + 1; j < k; j++) if (!Number.isFinite(D[i][j])) { D[i][j] = D[j][i] = fill; bad++; }
  return { D, N, replaced: bad, fill };
}

/* ---------- trees ---------- */
/* Unrooted graph: nodes[i] = {adj:{id:len}, name?}.  Leaves are ids 0..k-1. */
function njGraph(D0, names) {
  const k = D0.length, nodes = names.map(name => ({ name, adj: {} }));
  const size = 2 * k, M = new Float64Array(size * size);
  for (let i = 0; i < k; i++) for (let j = 0; j < k; j++) M[i * size + j] = D0[i][j];
  let active = Array.from({ length: k }, (_, i) => i), negative = 0;
  const link = (a, b, len) => { if (len < 0) { negative++; len = 0; } nodes[a].adj[b] = len; nodes[b].adj[a] = len; };
  while (active.length > 3) {
    const n = active.length, r = new Map();
    for (const i of active) { let s = 0; for (const j of active) s += M[i * size + j]; r.set(i, s); }
    let bi = -1, bj = -1, bq = Infinity;
    for (let x = 0; x < n; x++) for (let y = x + 1; y < n; y++) {
      const i = active[x], j = active[y], q = (n - 2) * M[i * size + j] - r.get(i) - r.get(j);
      if (q < bq - 1e-12) { bq = q; bi = i; bj = j; }
    }
    const u = nodes.length; nodes.push({ adj: {} });
    const dij = M[bi * size + bj], di = dij / 2 + (r.get(bi) - r.get(bj)) / (2 * (n - 2));
    link(bi, u, di); link(bj, u, dij - di);
    for (const m of active) if (m !== bi && m !== bj) { const d = (M[bi * size + m] + M[bj * size + m] - dij) / 2; M[u * size + m] = M[m * size + u] = d; }
    active = active.filter(v => v !== bi && v !== bj); active.push(u);
  }
  if (active.length === 3) {
    const [a, b, c] = active, dab = M[a * size + b], dac = M[a * size + c], dbc = M[b * size + c], u = nodes.length; nodes.push({ adj: {} });
    link(a, u, (dab + dac - dbc) / 2); link(b, u, (dab + dbc - dac) / 2); link(c, u, (dac + dbc - dab) / 2);
  } else if (active.length === 2) link(active[0], active[1], M[active[0] * size + active[1]]);
  return { nodes, negative };
}
function farthest(nodes, from) {
  const dist = new Map([[from, 0]]), par = new Map([[from, -1]]), stack = [from]; let far = from;
  while (stack.length) {
    const u = stack.pop();
    for (const key of Object.keys(nodes[u].adj)) { const v = +key; if (dist.has(v)) continue; dist.set(v, dist.get(u) + nodes[u].adj[v]); par.set(v, u); stack.push(v); }
  }
  for (const [v, d] of dist) if (nodes[v].name !== undefined && d > dist.get(far)) far = v;
  return { far, dist, par };
}
/* Put a root on the edge (u, v), x from u, and hang the graph from it as nested objects. */
function rootOnEdge(nodes, u, v, x) {
  const len = nodes[u].adj[v], g = nodes.map(n => ({ name: n.name, adj: Object.assign({}, n.adj) }));
  delete g[u].adj[v]; delete g[v].adj[u];
  const r = g.length; g.push({ adj: { [u]: x, [v]: len - x } }); g[u].adj[r] = x; g[v].adj[r] = len - x;
  const build = (id, from, blen) => {
    const node = { name: g[id].name, length: blen, children: [], id };
    for (const key of Object.keys(g[id].adj)) { const w = +key; if (w !== from) node.children.push(build(w, id, g[id].adj[w])); }
    return node;
  };
  return build(r, -1, 0);
}
function rootGraph(nodes, rooting, outgroup) {
  if (rooting === 'outgroup' && outgroup >= 0 && outgroup < nodes.length) {
    const nb = +Object.keys(nodes[outgroup].adj)[0]; return rootOnEdge(nodes, outgroup, nb, nodes[outgroup].adj[nb] / 2);
  }
  const a = farthest(nodes, 0).far, { far: b, dist, par } = farthest(nodes, a), half = dist.get(b) / 2;
  let cur = b;
  while (par.get(cur) !== -1 && dist.get(par.get(cur)) > half) cur = par.get(cur);
  const p = par.get(cur);
  if (p === -1 || p === undefined) { const nb = +Object.keys(nodes[a].adj)[0]; return rootOnEdge(nodes, a, nb, nodes[a].adj[nb] / 2); }
  return rootOnEdge(nodes, p, cur, Math.max(0, Math.min(nodes[p].adj[cur], half - dist.get(p))));
}
function upgma(D0, names) {
  const k = D0.length; let clusters = names.map((name, i) => ({ node: { name, length: 0, children: [], id: i }, h: 0, size: 1, id: i }));
  const M = D0.map(r => r.slice());
  let alive = clusters.map((_, i) => i); const dist = (a, b) => M[a][b];
  const nodeOf = new Map(clusters.map(c => [c.id, c])); let nextId = k;
  while (alive.length > 1) {
    let bi = alive[0], bj = alive[1], bd = Infinity;
    for (let x = 0; x < alive.length; x++) for (let y = x + 1; y < alive.length; y++) { const d = dist(alive[x], alive[y]); if (d < bd) { bd = d; bi = alive[x]; bj = alive[y]; } }
    const ci = nodeOf.get(bi), cj = nodeOf.get(bj), h = bd / 2;
    ci.node.length = Math.max(0, h - ci.h); cj.node.length = Math.max(0, h - cj.h);
    const id = nextId++, merged = { node: { name: undefined, length: 0, children: [ci.node, cj.node], id }, h, size: ci.size + cj.size, id };
    nodeOf.set(id, merged); M[id] = new Array(2 * k).fill(0);
    for (const m of alive) if (m !== bi && m !== bj) { const d = (dist(bi, m) * ci.size + dist(bj, m) * cj.size) / merged.size; M[id][m] = d; M[m][id] = d; }
    alive = alive.filter(v => v !== bi && v !== bj); alive.push(id);
  }
  return nodeOf.get(alive[0]).node;
}
const leavesOf = t => t.children.length ? t.children.flatMap(leavesOf) : [t.id];
function annotate(t) { t.leaves = leavesOf(t); t.children.forEach(annotate); return t; }
function splitsOf(t, k) {
  const out = new Map();
  (function walk(n, isRoot) {
    if (n.children.length && !isRoot) {
      const l = leavesOf(n); if (l.length >= 2 && l.length <= k - 2) {
        const has0 = l.includes(0), set = has0 ? Array.from({ length: k }, (_, i) => i).filter(i => !l.includes(i)) : l.slice().sort((a, b) => a - b);
        out.set(set.join(','), n);
      }
    }
    n.children.forEach(c => walk(c, false));
  })(t, true);
  return out;
}
/* rows: aligned strings; names.  o: {model:'k2p'|'jc'|'p', method:'nj'|'upgma', rooting:'midpoint'|'outgroup', outgroup:index}
   -> {tree, newick, D, warnings, negativeLengths} */
function buildTree(rows, names, o = {}) {
  const k = rows.length, model = o.model || 'k2p', method = o.method || 'nj', warnings = [];
  if (k < 3) throw new Error('A tree needs at least three sequences.');
  const dm = distanceMatrix(rows, model);
  if (dm.replaced) warnings.push(`${dm.replaced} pair${dm.replaced > 1 ? 's were' : ' was'} too different or too short to measure, so a large placeholder distance was used. Treat those branches with care.`);
  let tree, neg = 0;
  if (method === 'upgma') tree = upgma(dm.D, names);
  else { const g = njGraph(dm.D, names); neg = g.negative; tree = rootGraph(g.nodes, o.rooting === 'outgroup' ? 'outgroup' : 'midpoint', o.outgroup); }
  if (neg) warnings.push(`${neg} negative branch length${neg > 1 ? 's were' : ' was'} set to zero. This is normal with Neighbor-Joining on closely related sequences.`);
  annotate(tree);
  return { tree, D: dm.D, N: dm.N, warnings, negativeLengths: neg, model, method };
}
/* Seeded bootstrap: resample alignment columns, rebuild, count how often each split of the main tree appears. Async so the page stays responsive. */
function mulberry32(a) { return () => { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
async function bootstrap(rows, names, ref, o = {}, onProgress) {
  const reps = o.replicates ?? 100, rnd = mulberry32(o.seed ?? 12345), E = encode(rows), L = E[0].length, k = rows.length, model = o.model || 'k2p', method = o.method || 'nj';
  const refSplits = splitsOf(ref.tree, k), counts = new Map([...refSplits.keys()].map(key => [key, 0]));
  for (let r = 0; r < reps; r++) {
    if (o.cancelled && o.cancelled()) return null;
    const idx = new Array(L); for (let i = 0; i < L; i++) idx[i] = Math.floor(rnd() * L);
    const dm = distanceMatrix(E, model, idx);
    const t = method === 'upgma' ? upgma(dm.D, names) : rootGraph(njGraph(dm.D, names).nodes, 'midpoint');
    for (const key of splitsOf(t, k).keys()) if (counts.has(key)) counts.set(key, counts.get(key) + 1);
    if (onProgress && (r % 5 === 4 || r === reps - 1)) { onProgress(r + 1, reps); await new Promise(res => setTimeout(res, 0)); }
  }
  const root = ref.tree; let rootShown = false;
  for (const [key, node] of refSplits) { node.support = Math.round(100 * counts.get(key) / reps); }
  // the two children of a root share one split; show it once
  if (root.children.length === 2 && root.children.every(c => c.children.length)) {
    const [c0, c1] = root.children; c0.support = c0.support ?? c1.support; c1.support = undefined; rootShown = true;
  }
  return { replicates: reps, seed: o.seed ?? 12345, rootShown };
}
const cleanLabel = s => String(s).replace(/[\s()\[\]:;,']+/g, '_');
function toNewick(tree, o = {}) {
  const w = n => {
    const len = n.length === undefined ? '' : ':' + (Math.round(n.length * 1e6) / 1e6).toFixed(6).replace(/0+$/, '').replace(/\.$/, '.0');
    if (!n.children.length) return cleanLabel(n.name) + len;
    return '(' + n.children.map(w).join(',') + ')' + (n.support !== undefined && o.support !== false ? n.support : '') + len;
  };
  return w(tree) + ';';
}
function ladderize(t) { t.children.forEach(ladderize); t.children.sort((a, b) => leavesOf(a).length - leavesOf(b).length); return t; }

/* ---------- tree drawing (SVG string, used for display and export) ---------- */
const esc = s => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
function treeSvg(tree, o = {}) {
  const phylo = (o.style || 'phylogram') === 'phylogram', rowH = 22, padL = 16, padT = 16, fs = 12;
  const lab = n => n.name === undefined ? '' : String(n.name), leaves = [];
  let y = 0;
  (function lay(n) {
    if (!n.children.length) { n.y = y++; leaves.push(n); } else { n.children.forEach(lay); n.y = (n.children[0].y + n.children[n.children.length - 1].y) / 2; }
  })(tree);
  const height = (function h(n) { return n.children.length ? 1 + Math.max(...n.children.map(h)) : 0; })(tree);
  let maxX = 0;
  (function pos(n, d) { n.x = phylo ? d : (height - (function hh(m) { return m.children.length ? 1 + Math.max(...m.children.map(hh)) : 0; })(n)); maxX = Math.max(maxX, n.x); n.children.forEach(c => pos(c, d + (c.length || 0))); })(tree, 0);
  if (maxX === 0) maxX = 1;
  const maxLab = Math.max(1, ...leaves.map(l => lab(l).length)), labW = Math.min(420, maxLab * 7.2 + 12);
  const plotW = o.width ?? 720, W = padL + plotW + labW + 16, H = padT * 2 + leaves.length * rowH + 40, sx = plotW / maxX, ink = '#27434a';
  const X = n => padL + n.x * sx, Y = n => padT + n.y * rowH + rowH / 2;
  let p = '', t = '';
  (function draw(n) {
    if (n.children.length) {
      const ys = n.children.map(Y);
      p += `M${X(n)} ${Math.min(...ys)}V${Math.max(...ys)}`;
      n.children.forEach(c => { p += `M${X(n)} ${Y(c)}H${X(c)}`; draw(c); });
      if (n.support !== undefined && o.support !== false) t += `<text x="${X(n) - 4}" y="${Y(n) - 4}" text-anchor="end" font-size="10" fill="#6a7a7e">${n.support}</text>`;
    } else t += `<text x="${X(n) + 6}" y="${Y(n) + 4}" font-size="${fs}" fill="#16262a">${esc(lab(n))}</text>`;
  })(tree);
  let scale = '';
  if (phylo) {
    const target = maxX * 0.25, nice = [0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5]; let u = nice[0]; for (const v of nice) if (v <= target) u = v;
    const yy = padT + leaves.length * rowH + 16;
    scale = `<path d="M${padL} ${yy}h${u * sx}M${padL} ${yy - 3}v6M${padL + u * sx} ${yy - 3}v6" stroke="${ink}" stroke-width="1.2" fill="none"/><text x="${padL + u * sx + 8}" y="${yy + 4}" font-size="10" fill="#6a7a7e">${u} substitutions per site</text>`;
  }
  return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" font-family="system-ui, -apple-system, Segoe UI, Roboto, sans-serif"><rect width="${W}" height="${H}" fill="#ffffff"/><path d="${p}" stroke="${ink}" stroke-width="1.4" fill="none" stroke-linejoin="round"/>${t}${scale}</svg>`;
}

/* ---------- primers ---------- */
const cleanPrimer = s => String(s || '').toUpperCase().replace(/[^ACGTRYSWKMBDHVN]/g, '');
/* Best placement of primer p inside s[from, to): fewest mismatches (IUPAC-aware; N in the sequence counts as a mismatch). */
function findPrimer(s, p, from, to, maxMismatch) {
  let best = null; const pm = [...p].map(c => MASK[c]);
  for (let i = Math.max(0, from); i + p.length <= Math.min(s.length, to); i++) {
    let mm = 0;
    for (let j = 0; j < p.length && mm <= maxMismatch; j++) { const m = MASK[s[i + j]] || 15; if (m === 15 || !(m & pm[j])) mm++; }
    if (mm <= maxMismatch && (!best || mm < best.mismatches)) best = { pos: i, mismatches: mm };
  }
  return best;
}
/* Forward primer is expected near the start, reverse primer (given 5'->3' as ordered) near the end as its reverse complement.
   Tries the sequence as given and reverse-complemented, and keeps the orientation that finds more. */
function trimPrimers(seq, fwd, rev, o = {}) {
  const f = cleanPrimer(fwd), r = cleanPrimer(rev), mm = o.maxMismatch ?? 2, win = o.window ?? 60, minLen = o.minLength ?? 30;
  const tryOne = s => {
    let a = 0, b = s.length, fm = null, rm = null;
    if (f.length >= 10) { fm = findPrimer(s, f, 0, f.length + win, mm); if (fm) a = fm.pos + f.length; }
    if (r.length >= 10) { const rc = revcomp(r); rm = findPrimer(s, rc, s.length - rc.length - win, s.length, mm); if (rm && rm.pos >= a) b = rm.pos; else rm = null; }
    return { s: s.slice(a, b), fm, rm, a, b, found: (fm ? 1 : 0) + (rm ? 1 : 0) };
  };
  const x = tryOne(seq), y = tryOne(revcomp(seq)), flipped = y.found > x.found, pick = flipped ? y : x;
  const out = { sequence: pick.s, flipped, forwardFound: !!pick.fm, reverseFound: !!pick.rm, removedStart: pick.a, removedEnd: (flipped ? seq.length : seq.length) - pick.b, mismatches: { forward: pick.fm ? pick.fm.mismatches : null, reverse: pick.rm ? pick.rm.mismatches : null } };
  if (!pick.found) { out.sequence = seq; out.flipped = false; out.removedStart = 0; out.removedEnd = 0; out.note = 'Neither primer was found.'; }
  else if (pick.s.length < minLen) { out.sequence = seq; out.flipped = false; out.removedStart = 0; out.removedEnd = 0; out.note = 'Trimming would leave fewer than ' + minLen + ' bases, so the sequence was left as it was.'; out.forwardFound = out.reverseFound = false; }
  return out;
}

/* ---------- exports ---------- */
function wrap(s, w = 70) { const o = []; for (let i = 0; i < s.length; i += w) o.push(s.slice(i, i + w)); return o.join('\n'); }
function toFasta(items) { return items.map(it => `>${it.name}\n${wrap(it.seq)}\n`).join(''); }
function toPhylip(names, rows) {
  const used = new Set(), ids = names.map(n => { let id = cleanLabel(n).slice(0, 50) || 'seq', t = id, c = 2; while (used.has(t)) t = id.slice(0, 46) + '_' + c++; used.add(t); return t; });
  const w = Math.max(...ids.map(i => i.length)) + 2;
  return ` ${rows.length} ${rows[0].length}\n` + rows.map((r, i) => ids[i].padEnd(w) + r.replace(/\./g, '-')).join('\n') + '\n';
}

/* ---------- NCBI E-utilities ---------- */
const EUTILS = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi';
function efetchUrl(ids, region) {
  let u = `${EUTILS}?db=nuccore&rettype=fasta&retmode=text&tool=sanger-automator-standalone&id=${encodeURIComponent(ids.join(','))}`;
  if (region && region.start > 0 && region.stop >= region.start) u += `&seq_start=${region.start}&seq_stop=${region.stop}`;
  return u;
}
/* fetchFn(url) -> Promise<{ok, status, text}>.  Fetches in batches, falls back to single ids when a batch fails.
   -> {records:[{name,id,seq,accession}], missing:[...], errors:[...]} */
async function fetchAccessions(ids, fetchFn, o = {}) {
  const batch = o.batchSize ?? 10, wait = o.delayMs ?? 400, records = [], errors = []; let done = 0;
  const pause = () => new Promise(r => setTimeout(r, wait));
  const stripVer = a => a.replace(/\.\d+$/, '');
  const run = async list => {
    const res = await fetchFn(efetchUrl(list, o.region));
    if (!res.ok) throw Object.assign(new Error(`NCBI answered ${res.status}`), { status: res.status });
    return parseFasta(res.text);
  };
  const fromBatch = recs => recs.filter(r => !r.protein && r.seq).forEach(r => records.push(r));
  for (let i = 0; i < ids.length; i += batch) {
    const list = ids.slice(i, i + batch);
    try { fromBatch(await run(list)); }
    catch (e) {
      if (e.status === 429) { errors.push('NCBI asked us to slow down (too many requests). Wait a minute and try again.'); break; }
      if (list.length > 1 && (!e.status || e.status === 400 || e.status === 404)) {
        for (const one of list) { await pause(); try { fromBatch(await run([one])); } catch (e2) { errors.push(`${one}: ${e2.status ? 'NCBI answered ' + e2.status : 'could not be reached'}`); } }
      } else errors.push(`${list.join(', ')}: ${e.status ? e.message : 'could not be reached'}`);
    }
    done += list.length; if (o.onProgress) o.onProgress(done, ids.length);
    if (i + batch < ids.length) await pause();
  }
  const got = new Set(); records.forEach(r => { got.add(r.id.replace(/^[a-z]+\|/i, '').split('|')[0]); });
  const gotBare = new Set([...got].map(stripVer));
  const missing = ids.filter(a => !(got.has(a) || gotBare.has(stripVer(a)))), clean = records.map(r => { const acc = r.id.replace(/^[a-z]+\|/i, '').split('|')[0]; return Object.assign(r, { accession: acc }); });
  return { records: clean, missing, errors };
}

return { MASK, revcomp, codeFor, parseFasta, parseAccessions, seqStats, detectOrientation, pairAlign, msa, msaAsync, dropGappyColumns, trimRaggedEnds, alignmentStats, isAligned,
  consensus, distanceMatrix, njGraph, upgma, buildTree, bootstrap, toNewick, ladderize, treeSvg, cleanLabel, trimPrimers, findPrimer, toFasta, toPhylip, efetchUrl, fetchAccessions };
})();
if (typeof module !== 'undefined') module.exports = SeqTools;
