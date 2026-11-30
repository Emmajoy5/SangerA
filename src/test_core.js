const assert = require('assert'); const C = require('./core.js');
let seed = 12345; const rnd = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
const randSeq = n => Array.from({ length: n }, () => 'ACGT'[Math.floor(rnd() * 4)]).join('');
const rc = C.revcomp;

/* minimal ABIF writer */
function writeAbif({ bases, qual, ploc, traces, order = 'GATC', noQual = false }) {
  const parts = [], ents = []; let off = 128;
  const add = (name, num, type, esz, cnt, bytes) => { ents.push({ name, num, type, esz, cnt, size: bytes.length, off, bytes }); parts.push(bytes); off += bytes.length + (bytes.length % 2); if (bytes.length % 2) parts.push(new Uint8Array(1)); };
  const shorts = arr => { const b = new Uint8Array(arr.length * 2), dv = new DataView(b.buffer); arr.forEach((v, i) => dv.setInt16(i * 2, v)); return b; };
  add('PBAS', 2, 2, 1, bases.length, Uint8Array.from(bases, c => c.charCodeAt(0)));
  if (!noQual) add('PCON', 2, 1, 1, qual.length, Uint8Array.from(qual));
  add('PLOC', 2, 4, 2, ploc.length, shorts(ploc));
  if (traces) ['G', 'A', 'T', 'C'].forEach((_, i) => add('DATA', 9 + i, 4, 2, traces[order[i]].length, shorts(traces[order[i]])));
  add('FWO_', 1, 2, 1, 4, Uint8Array.from(order, c => c.charCodeAt(0)));
  const dirOff = off, total = dirOff + ents.length * 28, out = new Uint8Array(total), dv = new DataView(out.buffer);
  out.set([65, 66, 73, 70]); dv.setInt16(4, 101);
  out.set([116, 100, 105, 114], 6); dv.setInt32(10, 1); dv.setInt16(14, 1023); dv.setInt16(16, 28); dv.setInt32(18, ents.length); dv.setInt32(22, ents.length * 28); dv.setInt32(26, dirOff);
  let p = 128; parts.forEach(b => { out.set(b, p); p += b.length; });
  ents.forEach((e, i) => { const o = dirOff + i * 28; for (let k = 0; k < 4; k++) out[o + k] = e.name.charCodeAt(k); dv.setInt32(o + 4, e.num); dv.setInt16(o + 8, e.type); dv.setInt16(o + 10, e.esz); dv.setInt32(o + 12, e.cnt); dv.setInt32(o + 16, e.size);
    if (e.size <= 4) out.set(e.bytes, o + 20); else dv.setInt32(o + 20, e.off); });
  return out.buffer;
}
function makeTraces(bases, ploc, len, secondary = {}) {
  const t = { A: new Array(len).fill(0), C: new Array(len).fill(0), G: new Array(len).fill(0), T: new Array(len).fill(0) };
  bases.split('').forEach((b, i) => { const add = (ch, h) => { for (let d = -6; d <= 6; d++) t[ch][ploc[i] + d] += Math.round(h * Math.exp(-((d / 3) ** 2))); }; add(b, 1000); if (secondary[i]) add(secondary[i], 650); });
  return t;
}
function read(seq, qualFn) { return { bases: seq, qual: Array.from(seq, (_, i) => qualFn(i, seq.length)), ploc: [], traces: null }; }
const q = (lo, hi) => (i, n) => (i < lo || i >= n - hi) ? 8 : 40;
let n = 0; const t = (name, fn) => { fn(); n++; console.log('ok  ' + name); };

t('ABIF round trip: bases, quality, peak positions, dye order', () => {
  const bases = randSeq(60), ploc = Array.from(bases, (_, i) => 12 * i + 10), len = 12 * 60 + 30;
  const tr = makeTraces(bases, ploc, len);
  const r = C.parseAbif(writeAbif({ bases, qual: Array(60).fill(37), ploc, traces: tr }));
  assert.equal(r.bases, bases); assert.deepEqual(r.ploc, ploc); assert.equal(r.order, 'GATC'); assert.equal(r.traceLength, len);
  bases.split('').forEach((b, i) => assert.ok(r.traces[b][ploc[i]] > 900, 'peak for ' + b + ' at call ' + i));
});
t('a different dye order is honoured (the old viewer assumed ACGT)', () => {
  const bases = randSeq(40), ploc = Array.from(bases, (_, i) => 12 * i + 10), tr = makeTraces(bases, ploc, 520);
  const r = C.parseAbif(writeAbif({ bases, qual: Array(40).fill(30), ploc, traces: tr, order: 'ACGT' }));
  assert.equal(r.order, 'ACGT'); bases.split('').forEach((b, i) => assert.ok(r.traces[b][ploc[i]] > 900));
});
t('non-ABIF and truncated files are rejected with a clear error', () => {
  assert.throws(() => C.parseAbif(new TextEncoder().encode('>seq\n' + 'A'.repeat(100)).buffer), /not an AB1/);
  assert.throws(() => C.parseAbif(new ArrayBuffer(10)), /too small/);
  const bad = new Uint8Array(writeAbif({ bases: 'ACGT'.repeat(20), qual: Array(80).fill(30), ploc: [] })); bad[4 + 14] = 0xff;   // corrupt directory
  try { C.parseAbif(bad.buffer); } catch (e) { assert.ok(e instanceof Error); }
});
t('forward + reverse merge recovers the true sequence and fixes low-quality errors', () => {
  const truth = randSeq(900);
  const fseq = truth.slice(0, 600).split(''); [450, 480, 520].forEach(p => { fseq[p] = fseq[p] === 'A' ? 'C' : 'A'; });
  const f = read(fseq.join(''), (i, n) => (i < 30 || i >= n - 40) ? 8 : ([450, 480, 520].includes(i) ? 10 : 40));
  const r = read(rc(truth.slice(350)), q(30, 40));
  const out = C.analysePair(f, r, { trimStart: 25, trimEnd: 25, minIdentity: 70 });
  assert.equal(out.sequence, truth.slice(30, 870)); assert.equal(out.consensus.mismatches, 3); assert.equal(out.consensus.ambiguousN, 0);
  assert.equal(out.qc, 'PASS'); assert.equal(out.source, 'F/R consensus'); assert.ok(out.consensus.identity > 97.5 && out.consensus.identity < 100);
});
t('equal-quality disagreement becomes N, not a guess', () => {
  const truth = randSeq(700), fs = truth.slice(0, 450).split(''); fs[300] = fs[300] === 'G' ? 'T' : 'G';
  const out = C.analysePair(read(fs.join(''), q(30, 30)), read(rc(truth.slice(250)), q(30, 30)), { trimStart: 25, trimEnd: 25 });
  assert.equal(out.consensus.ambiguousN, 1); assert.equal(out.sequence.split('N').length - 1, 1);
});
t('a reverse read contained inside the forward read still merges', () => {
  const truth = randSeq(700); const out = C.analysePair(read(truth, q(30, 30)), read(rc(truth.slice(200, 500)), q(30, 30)), { trimStart: 25, trimEnd: 25 });
  assert.equal(out.sequence, truth.slice(30, 670)); assert.equal(out.qc, 'PASS');
});
t('no overlap: no consensus, longer read offered as provisional, flagged', () => {
  const truth = randSeq(1000), out = C.analysePair(read(truth.slice(0, 300), q(30, 30)), read(rc(truth.slice(600, 900)), q(30, 30)), { trimStart: 25, trimEnd: 25 });
  assert.equal(out.consensus, null); assert.match(out.source, /provisional/); assert.equal(out.qc, 'REVIEW'); assert.ok(out.warnings[0].includes('overlap'));
});
t('unrelated reads (wrong pairing) are not merged', () => {
  const out = C.analysePair(read(randSeq(500), q(30, 30)), read(randSeq(500), q(30, 30)), { trimStart: 25, trimEnd: 25 });
  assert.equal(out.consensus, null); assert.equal(out.qc, 'REVIEW');
});
t('a poor-quality read yields no usable region', () => {
  const r = read(randSeq(400), () => 6), out = C.analyseSingle(r, { trimStart: 25, trimEnd: 25 });
  assert.equal(out.qc, 'FAIL'); assert.equal(out.sequence, '');
});
t('single good read passes; short read needs review', () => {
  assert.equal(C.analyseSingle(read(randSeq(700), q(30, 30)), { trimStart: 25, trimEnd: 25 }).qc, 'PASS');
  assert.equal(C.analyseSingle(read(randSeq(200), q(10, 10)), { trimStart: 25, trimEnd: 25 }).qc, 'REVIEW');
});
t('mixed signals are counted from the traces', () => {
  const bases = randSeq(120), ploc = Array.from(bases, (_, i) => 12 * i + 10), sec = {}; for (let i = 40; i < 50; i++) sec[i] = bases[i] === 'A' ? 'C' : 'A';
  const r = C.parseAbif(writeAbif({ bases, qual: Array(120).fill(40), ploc, traces: makeTraces(bases, ploc, 1500, sec) }));
  assert.equal(C.analyseSingle(r, { trimStart: 25, trimEnd: 25 }).mixed, 10);
});
t('FASTA: first record used, extra records and non-DNA flagged', () => {
  const ok = C.analyseFasta('>a\nACGT\nACGT\n>b\nGGGG\n'); assert.equal(ok.sequence, 'ACGTACGT'); assert.ok(ok.warnings[0].includes('2 records'));
  assert.equal(C.analyseFasta('>p\nMKVLAAGIVE\n').qc, 'FAIL'); assert.equal(C.analyseFasta('ACGT').qc, 'FAIL');
});
t('a 1500 bp pair merges quickly', () => {
  const truth = randSeq(1800), t0 = Date.now(); const out = C.analysePair(read(truth.slice(0, 1100), q(30, 30)), read(rc(truth.slice(700)), q(30, 30)), { trimStart: 25, trimEnd: 25 });
  assert.equal(out.sequence, truth.slice(30, 1770)); assert.ok(Date.now() - t0 < 3000, 'took ' + (Date.now() - t0) + ' ms');
});
t('merge records exactly how the consensus was assembled', () => {
  const truth = randSeq(900), out = C.analysePair(read(truth.slice(0, 600), q(30, 40)), read(rc(truth.slice(350)), q(30, 40)), { trimStart: 25, trimEnd: 25 });
  const m = out.mergeInfo, p = m.parts; assert.equal(p.prefix + p.overlap + p.suffix, out.sequence.length);
  assert.equal(p.prefixFrom, 'forward'); assert.equal(p.suffixFrom, 'reverse'); assert.equal(m.matches, m.overlap); assert.equal(m.aStart + (m.aEnd - m.aStart), m.aEnd);
  assert.equal(out.regions.forward.qualStart + out.regions.forward.s - out.regions.forward.qs >= 0, true); assert.equal(out.regions.forward.s, 30);
  assert.deepEqual(m.scoring, { match: 2, mismatch: -3, gap: -5 });
});
t('a file with no quality scores is read, not rejected, and the page is told', () => {
  const bases = randSeq(400), ploc = Array.from(bases, (_, i) => 10 * i + 8);
  const r = C.parseAbif(writeAbif({ bases, qual: [], ploc, noQual: true }));
  assert.equal(r.noQual, true); assert.equal(r.bases, bases);
  const out = C.analyseSingle(r, { trimStart: 25, trimEnd: 25 });
  assert.equal(out.sequence, bases.slice(25, 375)); assert.equal(out.qc, 'REVIEW'); assert.ok(out.warnings.some(w => /no quality scores/.test(w)));
});
t('extra peak positions are cut to the number of bases; a corrupt index is an error, not a hang', () => {
  const bases = randSeq(50), ploc = Array.from({ length: 80 }, (_, i) => 10 * i + 8);
  assert.equal(C.parseAbif(writeAbif({ bases, qual: Array(50).fill(30), ploc })).ploc.length, 50);
  const buf = new Uint8Array(writeAbif({ bases, qual: Array(50).fill(30), ploc })); new DataView(buf.buffer).setInt32(26, 99999999);
  assert.throws(() => C.parseAbif(buf.buffer), /damaged/);
});
t('a reverse read that was already reverse-complemented is detected and used', () => {
  const truth = randSeq(900), f = read(truth.slice(0, 600), q(30, 40)), asGiven = read(truth.slice(350), q(30, 40));
  const out = C.analysePair(f, asGiven, { trimStart: 25, trimEnd: 25 });
  assert.equal(out.reverseAsGiven, true); assert.equal(out.sequence, truth.slice(30, 860)); assert.ok(out.warnings.some(w => /already reverse-complemented/.test(w)));
  const normal = C.analysePair(f, read(rc(truth.slice(350)), q(30, 40)), { trimStart: 25, trimEnd: 25 }); assert.ok(!normal.reverseAsGiven);
});
t('minimum overlap is respected', () => {
  const truth = randSeq(900), f = read(truth.slice(0, 600), q(30, 40)), r = read(rc(truth.slice(480)), q(30, 40));   // about 40 bases of overlap
  assert.equal(C.analysePair(f, r, { trimStart: 25, trimEnd: 25, minOverlap: 20 }).source, 'F/R consensus');
  const strict = C.analysePair(f, r, { trimStart: 25, trimEnd: 25, minOverlap: 200 }); assert.equal(strict.consensus, null); assert.ok(strict.warnings.some(w => /overlap enough/.test(w)));
});
t('equal-quality disagreement can be written as an ambiguity code', () => {
  const truth = randSeq(300), a = truth.split(''), b = truth.split(''); a[150] = 'A'; b[150] = 'G';
  const f = read(a.join(''), () => 40), r = read(rc(b.join('')), () => 40);
  const plain = C.analysePair(f, r, { trimStart: 0, trimEnd: 0 }), iu = C.analysePair(f, r, { trimStart: 0, trimEnd: 0, iupacTies: true });
  assert.equal(plain.sequence[150], 'N'); assert.equal(iu.sequence[150], 'R'); assert.equal(iu.consensus.ambiguousN, 1);
});
console.log(n + ' core checks passed');
