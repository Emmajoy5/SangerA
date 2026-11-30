/* Sanger core: AB1 (ABIF) parsing, quality trimming, forward/reverse merge. Pure functions, no DOM. */
const SangerCore = (() => {
'use strict';
const IUPAC2 = { AG: 'R', GA: 'R', CT: 'Y', TC: 'Y', CG: 'S', GC: 'S', AT: 'W', TA: 'W', GT: 'K', TG: 'K', AC: 'M', CA: 'M' };
const COMP = { A: 'T', C: 'G', G: 'C', T: 'A', R: 'Y', Y: 'R', S: 'S', W: 'W', K: 'M', M: 'K', B: 'V', D: 'H', H: 'D', V: 'B', N: 'N' };

/* ---------- ABIF ---------- */
function parseAbif(buf) {
  if (buf.byteLength < 40) throw new Error('This file is too small to be an AB1 file.');
  const dv = new DataView(buf), u8 = new Uint8Array(buf);
  const ascii = (o, n) => { let s = ''; for (let i = 0; i < n; i++) s += String.fromCharCode(u8[o + i]); return s; };
  if (ascii(0, 4) !== 'ABIF') throw new Error('This is not an AB1 (ABIF) file.');
  let n = dv.getInt32(18); const dirOff = dv.getInt32(26), ents = {};
  if (dirOff < 0 || dirOff >= buf.byteLength) throw new Error('This AB1 file has a damaged index and cannot be read.');
  n = Math.min(n, Math.floor((buf.byteLength - dirOff) / 28));
  for (let i = 0; i < n; i++) {
    const e = dirOff + 28 * i; if (e < 0 || e + 28 > buf.byteLength) break;
    const size = dv.getInt32(e + 16), off = size <= 4 ? e + 20 : dv.getInt32(e + 20);
    if (off < 0 || off + size > buf.byteLength) continue;
    ents[ascii(e, 4) + dv.getInt32(e + 4)] = { type: dv.getInt16(e + 8), cnt: dv.getInt32(e + 12), size, off };
  }
  const first = (name, nums) => { for (const k of nums) if (ents[name + k]) return ents[name + k]; return null; };
  const bytes = en => u8.subarray(en.off, en.off + en.size);
  const shorts = en => { const a = new Array(en.cnt); for (let i = 0; i < en.cnt; i++) a[i] = dv.getInt16(en.off + 2 * i); return a; };
  const pb = first('PBAS', [2, 1]), pc = first('PCON', [2, 1]), pl = first('PLOC', [2, 1]);
  if (!pb) throw new Error('No base calls found in this file.');
  const bases = ascii(pb.off, pb.size).toUpperCase().replace(/[^ACGTRYSWKMBDHVN]/g, 'N');
  if (!bases.length) throw new Error('This file has no base calls.');
  const noQual = !pc || pc.size < 1;
  const qual = noQual ? new Array(bases.length).fill(0) : Array.from(bytes(pc));
  while (qual.length < bases.length) qual.push(0);
  const ploc = pl ? shorts(pl).slice(0, bases.length).map(v => v & 0xffff) : [];
  let order = 'GATC';                                   // dye order of DATA9..DATA12 (tag FWO_, number 1)
  const fo = ents['FWO_1'];
  if (fo) { const o = ascii(fo.off, Math.min(4, fo.size)).toUpperCase(); if ([...o].sort().join('') === 'ACGT') order = o; }
  const traces = {};
  [9, 10, 11, 12].forEach((num, i) => { const en = ents['DATA' + num]; if (en && en.type === 4) traces[order[i]] = shorts(en); });
  const have = Object.keys(traces).length === 4;
  const len = have ? Math.min(...Object.values(traces).map(a => a.length)) : 0;
  if (have) Object.keys(traces).forEach(b => { traces[b] = traces[b].slice(0, len); });
  return { bases, qual: qual.slice(0, bases.length), noQual, ploc, traces: have ? traces : null, traceLength: len, order };
}

/* ---------- helpers ---------- */
function revcomp(seq) { let o = ''; for (let i = seq.length - 1; i >= 0; i--) o += COMP[seq[i]] || 'N'; return o; }
const mean = (a, s, e) => { let t = 0; for (let i = s; i < e; i++) t += a[i]; return e > s ? t / (e - s) : 0; };

/* Usable window: sliding-window quality trim from both ends, then the fixed trims. -> {s, e} (e exclusive) */
function usableRegion(read, o) {
  const q = read.qual, n = q.length, win = 10, minQ = o.minQ ?? 20, ts = o.trimStart ?? 25, te = o.trimEnd ?? 25;
  let s = 0, e = n;
  if (n >= win && !read.noQual) {
    s = n; for (let i = 0; i + win <= n; i++) if (mean(q, i, i + win) >= minQ) { s = i; break; }
    e = 0; for (let j = n; j - win >= 0; j--) if (mean(q, j - win, j) >= minQ) { e = j; break; }
  }
  if (!read.noQual) {
    while (s < e && q[s] < minQ) s++;                  // the window can start on a low-quality base
    while (e > s && q[e - 1] < minQ) e--;
  }
  const qs = s, qe = e;                                 // after quality trimming, before the fixed trims
  s = Math.max(s, ts); e = Math.min(e, n - te);
  const info = { noQual: !!read.noQual, n, qs, qe, win, minQ, trimStart: ts, trimEnd: te, qualStart: qs, qualEnd: n - qe };
  return e - s >= 30 ? Object.assign({ s, e }, info) : Object.assign({ s: 0, e: 0, tooShort: true }, info);
}
function readStats(read, reg) {
  const q = read.qual, pct = (a, s, e, t) => { let c = 0; for (let i = s; i < e; i++) if (a[i] >= t) c++; return e > s ? 100 * c / (e - s) : 0; };
  const r1 = x => Math.round(x * 10) / 10;
  return { length: q.length, usable: reg.e - reg.s, meanQ: r1(mean(q, reg.s, reg.e)), q20: r1(pct(q, reg.s, reg.e, 20)), q30: r1(pct(q, reg.s, reg.e, 30)), meanQAll: r1(mean(q, 0, q.length)) };
}
/* Positions in the usable region where a second channel is more than half as tall as the called one. */
function mixedSignals(read, reg) {
  if (!read.traces || !read.ploc.length) return 0;
  let n = 0;
  for (let i = reg.s; i < reg.e && i < read.ploc.length; i++) {
    const x = read.ploc[i], b = read.bases[i]; if (!read.traces[b]) continue;
    const prim = read.traces[b][x] || 0; let sec = 0;
    for (const k of ['A', 'C', 'G', 'T']) if (k !== b) sec = Math.max(sec, read.traces[k][x] || 0);
    if (prim > 50 && sec / prim > 0.5) n++;
  }
  return n;
}

/* ---------- forward / reverse merge ---------- */
/* a = forward, b = reverse-complemented reverse: {seq, qual}. Overlap (semi-global) alignment. */
function merge(a, b, minIdentity, opts = {}) {
  const minOverlap = opts.minOverlap ?? 20, iupacTies = !!opts.iupacTies;
  const n = a.seq.length, m = b.seq.length, W = m + 1, H = new Int32Array((n + 1) * W), T = new Uint8Array((n + 1) * W);
  for (let i = 1; i <= n; i++) {
    const ai = a.seq[i - 1];
    for (let j = 1; j <= m; j++) {
      const bj = b.seq[j - 1], d = H[(i - 1) * W + j - 1] + (ai === bj && ai !== 'N' ? 2 : -3), u = H[(i - 1) * W + j] - 5, l = H[i * W + j - 1] - 5;
      let best = d, t = 1; if (u > best) { best = u; t = 2; } if (l > best) { best = l; t = 3; }
      if (best <= 0) { best = 0; t = 0; } H[i * W + j] = best; T[i * W + j] = t;
    }
  }
  let bi = n, bj = 0, bs = -1;
  for (let j = 0; j <= m; j++) if (H[n * W + j] > bs) { bs = H[n * W + j]; bi = n; bj = j; }
  for (let i = 0; i <= n; i++) if (H[i * W + m] > bs) { bs = H[i * W + m]; bi = i; bj = m; }
  const cols = []; let i = bi, j = bj;
  while (i > 0 && j > 0 && T[i * W + j] !== 0) {
    const t = T[i * W + j];
    if (t === 1) { cols.push([i - 1, j - 1]); i--; j--; } else if (t === 2) { cols.push([i - 1, -1]); i--; } else { cols.push([-1, j - 1]); j--; }
  }
  cols.reverse();
  const i0 = i, j0 = j, iE = bi, jE = bj;
  let pairs = 0, matches = 0; cols.forEach(([x, y]) => { if (x >= 0 && y >= 0) { pairs++; if (a.seq[x] === b.seq[y] && a.seq[x] !== 'N') matches++; } });
  const identity = cols.length ? 100 * matches / cols.length : 0;
  const base = { n, m, overlap: cols.length, identity: Math.round(identity * 10) / 10, matches, pairs, minIdentity: minIdentity ?? 70, minOverlap, iupacTies, score: bs, scoring: { match: 2, mismatch: -3, gap: -5 },
    aStart: i0 + 1, aEnd: iE, bStart: j0 + 1, bEnd: jE, gapCols: cols.filter(c => c[0] < 0 || c[1] < 0).length };
  if (cols.length < minOverlap || identity < (minIdentity ?? 70)) return Object.assign({ ok: false }, base);
  let seq = '', amb = 0, mism = 0, byQual = 0, gapKept = 0, gapDropped = 0; const audit = [];
  seq += j0 === 0 ? a.seq.slice(0, i0) : b.seq.slice(0, j0);
  const prefixLen = seq.length, prefixFrom = j0 === 0 ? 'forward' : 'reverse';
  cols.forEach(([x, y]) => {
    if (x >= 0 && y >= 0) {
      const ca = a.seq[x], cb = b.seq[y], qa = a.qual[x], qb = b.qual[y];
      if (ca === cb) seq += ca;
      else if (ca === 'N') seq += cb; else if (cb === 'N') seq += ca;
      else {
        mism++; let pick;
        if (qa >= qb + 5) { pick = ca; byQual++; } else if (qb >= qa + 5) { pick = cb; byQual++; } else { pick = iupacTies ? (IUPAC2[ca + cb] || 'N') : 'N'; amb++; }
        seq += pick; audit.push({ position: seq.length, forward: ca, forwardQ: qa, reverse: cb, reverseQ: qb, chosen: pick });
      }
    } else if (x >= 0) { if (a.qual[x] >= 20) { seq += a.seq[x]; gapKept++; } else gapDropped++; } else if (y >= 0) { if (b.qual[y] >= 20) { seq += b.seq[y]; gapKept++; } else gapDropped++; }
  });
  const beforeSuffix = seq.length, suffixFrom = iE === n ? 'reverse' : 'forward';
  seq += iE === n ? b.seq.slice(jE) : a.seq.slice(iE);
  return Object.assign(base, { ok: true, sequence: seq, mismatches: mism, ambiguousN: amb, audit, byQual, gapKept, gapDropped,
    parts: { prefix: prefixLen, prefixFrom, overlap: beforeSuffix - prefixLen, suffix: seq.length - beforeSuffix, suffixFrom } });
}

/* ---------- one sample ---------- */
function analysePair(fwdRead, revRead, o) {
  const rf = usableRegion(fwdRead, o), rr = usableRegion(revRead, o);
  const fs = readStats(fwdRead, rf), rs = readStats(revRead, rr);
  const out = { kind: 'AB1_PAIR', reads: { forward: fwdRead, reverse: revRead }, regions: { forward: rf, reverse: rr }, stats: { forward: fs, reverse: rs },
    mixedBy: { forward: mixedSignals(fwdRead, rf), reverse: mixedSignals(revRead, rr) }, warnings: [], consensus: null, sequence: '', source: '' };
  out.mixed = out.mixedBy.forward + out.mixedBy.reverse;
  if (!fs.usable && !rs.usable) { out.qc = 'FAIL'; out.warnings.push('Neither read has a usable high-quality stretch.'); return out; }
  if (fs.usable && rs.usable) {
    const fa = { seq: fwdRead.bases.slice(rf.s, rf.e), qual: fwdRead.qual.slice(rf.s, rf.e) };
    const rseq = revcomp(revRead.bases.slice(rr.s, rr.e)), rq = revRead.qual.slice(rr.s, rr.e).reverse();
    const mo = { minOverlap: o.minOverlap ?? 20, iupacTies: !!o.iupacTies };
    let mg = merge(fa, { seq: rseq, qual: rq }, o.minIdentity ?? 70, mo);
    if (!mg.ok) {                                       // some labs upload a reverse read that is already reverse-complemented
      const asGiven = merge(fa, { seq: revRead.bases.slice(rr.s, rr.e), qual: revRead.qual.slice(rr.s, rr.e) }, o.minIdentity ?? 70, mo);
      if (asGiven.ok && asGiven.identity >= 90 && asGiven.overlap >= 2 * mg.overlap) { mg = asGiven; out.reverseAsGiven = true; out.warnings.push('The reverse read matched the forward read as it was given, so it looks like it was already reverse-complemented. It was used as it is.'); }
    }
    out.mergeInfo = mg;
    if (rf.noQual || rr.noQual) out.warnings.push('This file has no quality scores, so low-quality ends could not be trimmed and bases could not be weighed by quality. Check the chromatogram.');
    if (mg.ok) {
      out.consensus = mg; out.sequence = mg.sequence; out.source = 'F/R consensus';
      const nfrac = mg.ambiguousN / Math.max(1, mg.sequence.length);
      if (mg.identity < 95) { out.low = true; out.qc = 'UNVERIFIED'; out.warnings.push(`Forward and reverse agree on only ${mg.identity}% of the overlap (below 95%). Treat this sequence as unverified.`); }
      else if (nfrac > 0.01) { out.qc = 'REVIEW'; out.warnings.push('More than 1% of the consensus is unresolved (N).'); }
      else out.qc = 'PASS';
      return out;
    }
    out.warnings.push(mg.overlap < (o.minOverlap ?? 20) ? 'The forward and reverse reads do not overlap enough to be merged.' : `The reads overlap but agree on only ${mg.identity}%, so they were not merged.`);
  } else out.warnings.push('Only one read had a usable stretch, so no consensus was built.');
  const useF = fs.usable >= rs.usable, rd = useF ? fwdRead : revRead, reg = useF ? rf : rr;
  const s = rd.bases.slice(reg.s, reg.e); out.sequence = useF ? s : revcomp(s); out.source = `${useF ? 'forward' : 'reverse'} read only (provisional)`; out.qc = 'REVIEW';
  return out;
}
function analyseSingle(read, o) {
  const reg = usableRegion(read, o), st = readStats(read, reg);
  const out = { kind: 'AB1_FORWARD', reads: { forward: read }, regions: { forward: reg }, stats: { forward: st }, mixed: mixedSignals(read, reg), warnings: [], consensus: null };
  out.mixedBy = { forward: out.mixed };
  if (read.noQual) out.warnings.push('This file has no quality scores, so low-quality ends could not be trimmed. Check the chromatogram.');
  if (!st.usable) { out.qc = 'FAIL'; out.sequence = ''; out.source = ''; out.warnings.push('No usable high-quality stretch in this read.'); return out; }
  out.sequence = read.bases.slice(reg.s, reg.e); out.source = 'single read';
  out.qc = st.usable >= 300 && st.meanQ >= 25 && !read.noQual ? 'PASS' : 'REVIEW';
  if (out.qc === 'REVIEW') out.warnings.push('Short or lower-quality read. Check the chromatogram.');
  return out;
}
function analyseFasta(text) {
  const lines = text.replace(/^﻿/, '').split(/\r?\n/); let name = '', seq = '', records = 0, inFirst = false;
  for (const l of lines) { if (l.startsWith('>')) { records++; inFirst = records === 1; if (inFirst) name = l.slice(1).trim(); } else if (inFirst) seq += l.replace(/\s/g, ''); }
  seq = seq.toUpperCase().replace(/[^A-Z]/g, ''); const bad = seq.replace(/[ACGTRYSWKMBDHVN]/g, '');
  const out = { kind: 'FASTA', reads: {}, regions: {}, stats: {}, mixed: 0, warnings: [], consensus: null, sequence: bad ? '' : seq, source: 'FASTA', qc: 'NOT_ASSESSED' };
  if (!records) { out.warnings.push('The file does not start with a ">" header line.'); out.qc = 'FAIL'; }
  else if (bad) { out.warnings.push('The sequence contains characters that are not DNA codes (for example protein letters).'); out.qc = 'FAIL'; }
  else if (!seq) { out.warnings.push('The first record has no sequence.'); out.qc = 'FAIL'; }
  out.fastaInfo = { records, name, length: seq.length, invalid: bad.length };
  if (records > 1) out.warnings.push(`This FASTA file has ${records} records; only the first was used.`);
  return out;
}

return { parseAbif, revcomp, usableRegion, readStats, merge, analysePair, analyseSingle, analyseFasta };
})();
if (typeof module !== 'undefined') module.exports = SangerCore;
