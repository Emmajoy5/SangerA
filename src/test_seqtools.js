const T = require('./seqtools.js');
const assert = require('assert');
let passed = 0, failed = 0;
const tests = [];
const test = (name, fn) => tests.push([name, fn]);

/* seeded rng and a simple evolver */
function rng(seed) { let a = seed; return () => { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
const R = rng(7), pick = s => s[Math.floor(R() * s.length)];
const randSeq = n => Array.from({ length: n }, () => pick('ACGT')).join('');
const TS = { A: 'G', G: 'A', C: 'T', T: 'C' };
function mutate(s, rate, indel = 0) {
  let o = '';
  for (const c of s) {
    const r = R();
    if (r < rate) o += R() < 0.67 ? TS[c] : pick('ACGT'.replace(c, '').replace(TS[c], ''));
    else if (r < rate + indel / 2) { /* deletion */ }
    else if (r < rate + indel) o += c + pick('ACGT') + (R() < 0.5 ? pick('ACGT') : '');
    else o += c;
  }
  return o;
}
const splitKeys = (tree, k) => {
  const keys = new Set();
  (function walk(n, root) { if (n.children.length && !root) { const l = n.leaves; if (l.length >= 2 && l.length <= k - 2) { const has0 = l.includes(0); keys.add((has0 ? [...Array(k).keys()].filter(i => !l.includes(i)) : l.slice().sort((a, b) => a - b)).join(',')); } } n.children.forEach(c => walk(c, false)); })(tree, true);
  return keys;
};

test('parseFasta: records, bare text, digits, U, protein', () => {
  const r = T.parseFasta('>a desc one\nACGT\nACGU\n>b\nacgt 10 ggcc\n');
  assert.equal(r.length, 2); assert.equal(r[0].seq, 'ACGTACGT'); assert.equal(r[0].id, 'a'); assert.equal(r[1].seq, 'ACGTGGCC');
  const bare = T.parseFasta('ACGTACGTAC\nACGT'); assert.equal(bare.length, 1); assert.equal(bare[0].seq, 'ACGTACGTACACGT'); assert.match(bare[0].name, /sequence_1/);
  const p = T.parseFasta('>prot\nMKVLAAGIVGLLLAQPSEEDLFE'); assert.ok(p[0].protein);
  const g = T.parseFasta('>x\nAC-GT..A', { keepGaps: true }); assert.equal(g[0].seq, 'AC-GT--A');
  assert.equal(T.parseFasta('').length, 0);
});
test('parseAccessions: valid, versions, dedupe, rejects', () => {
  const r = T.parseAccessions('MN908947.3, NC_045512.2\nmn908947.3 KY123456 junk ;; U12345 NP_000001 AB12');
  assert.deepEqual(r.ok, ['MN908947.3', 'NC_045512.2', 'KY123456', 'U12345', 'NP_000001']);
  assert.deepEqual(r.bad, ['junk', 'AB12']);
});
test('pairAlign: identical, substitution, deletion, free end gaps', () => {
  const s = randSeq(300);
  let al = T.pairAlign(s, s); assert.equal(al.identity, 100); assert.equal(al.cols.length, 300);
  const del = s.slice(0, 100) + s.slice(105); al = T.pairAlign(s, del);
  assert.equal(al.cols.filter(c => c[1] < 0).length, 5); assert.equal(al.identity, 100);
  const sub = s.slice(40, 220); al = T.pairAlign(s, sub); assert.equal(al.identity, 100);
  assert.equal(al.cols.filter(c => c[0] >= 0 && c[1] >= 0).length, 180);
  const glob = T.pairAlign(s, sub, { mode: 'global' }); assert.ok(glob.score < al.score);
  assert.throws(() => T.pairAlign('', 'ACGT'));
  assert.throws(() => T.pairAlign('A'.repeat(7000), 'A'.repeat(7000)), /too long/);
});
test('pairAlign: each column list covers both sequences exactly once, in order', () => {
  const a = randSeq(250), b = mutate(a, 0.05, 0.04);
  for (const mode of ['overlap', 'global']) {
    const { cols } = T.pairAlign(a, b, { mode });
    assert.deepEqual(cols.filter(c => c[0] >= 0).map(c => c[0]), [...Array(a.length).keys()]);
    assert.deepEqual(cols.filter(c => c[1] >= 0).map(c => c[1]), [...Array(b.length).keys()]);
  }
});
test('detectOrientation flags reverse-complemented sequences', () => {
  const base = randSeq(400), a = mutate(base, 0.02), b = T.revcomp(mutate(base, 0.02)), c = mutate(base, 0.02);
  assert.deepEqual(T.detectOrientation([a, b, c]), [false, true, false]);
  assert.deepEqual(T.detectOrientation([randSeq(30), randSeq(30)]), [false, false]);
});
test('msa: removing gaps returns every original sequence', () => {
  const root = randSeq(500), seqs = [root, mutate(root, 0.04, 0.03), mutate(root, 0.04, 0.03), root.slice(60, 430), mutate(root.slice(20), 0.03, 0.03), mutate(root.slice(0, 450), 0.05, 0.02)];
  const { rows, length } = T.msa(seqs);
  assert.equal(rows.length, 6); rows.forEach((r, i) => { assert.equal(r.length, length); assert.equal(r.replace(/-/g, ''), seqs[i]); });
  const st = T.alignmentStats(rows); assert.ok(st.conservedPct > 40, 'conserved ' + st.conservedPct);   // ragged ends and indels count against it
  assert.throws(() => T.msa(['ACGT']), /at least two/);
});
test('msa: handles an identical set and very short sequences', () => {
  const s = randSeq(60), { rows } = T.msa([s, s, s]); rows.forEach(r => assert.equal(r, s));
  const t = T.msa(['ACGTAC', 'ACGTTAC', 'ACGAC']); t.rows.forEach((r, i) => assert.equal(r.replace(/-/g, ''), ['ACGTAC', 'ACGTTAC', 'ACGAC'][i]));
});
test('msa: 20 sequences of 1200 bases finish quickly', () => {
  const root = randSeq(1200), seqs = Array.from({ length: 20 }, () => mutate(root, 0.05, 0.01)), t0 = Date.now();
  const { rows } = T.msa(seqs); const ms = Date.now() - t0;
  rows.forEach((r, i) => assert.equal(r.replace(/-/g, ''), seqs[i])); assert.ok(ms < 8000, ms + ' ms');
});
test('trimRaggedEnds and dropGappyColumns', () => {
  const rows = ['--ACGTACGT--', 'TTACGTACGTGG', '--ACGTACGTGG', 'TTACGTACGT--'];
  const t = T.trimRaggedEnds(rows, 0.75); assert.equal(t.rows[0], 'ACGTACGT'); assert.equal(t.cutLeft, 2); assert.equal(t.cutRight, 2);
  assert.equal(T.dropGappyColumns(rows, 0.25)[1], 'ACGTACGT');
});
test('consensus: majority, thresholds, ties, gaps, depth', () => {
  const rows = ['ACGTAC', 'ACGTAC', 'ACGAAC'];
  assert.equal(T.consensus(rows).sequence, 'ACGTAC');
  assert.equal(T.consensus(rows, { threshold: 0.9 }).sequence, 'ACGWAC');
  assert.equal(T.consensus(rows, { threshold: 0.9, iupac: false }).sequence, 'ACGNAC');
  assert.equal(T.consensus(['ACGT', 'ACAT']).sequence, 'ACRT');                       // tie -> ambiguity code
  assert.equal(T.consensus(['ACGT', 'ACAT'], { iupac: false }).sequence, 'ACNT');
  assert.equal(T.consensus(['AC-GT', 'AC-GT', 'ACTGT']).sequence, 'ACGT');             // majority gap drops the column
  assert.equal(T.consensus(['ACGT', 'ACGT', 'AC-T']).sequence, 'ACGT');                // minority gap does not
  const ends = T.consensus(['--ACGTAC--', 'TTACGTACGG', 'TTACGTACGG'], { minDepth: 2 }); assert.equal(ends.sequence, 'TTACGTACGG'.slice(0, 10)); // depth 2 everywhere after gaps
  const e2 = T.consensus(['--ACGTAC--', '--ACGTAC--', 'TTACGTACGG'], { minDepth: 2 }); assert.equal(e2.sequence, 'ACGTAC'); assert.equal(e2.cutLeft, 2);
  assert.equal(T.consensus(['ANGT', 'ANGT']).sequence, 'ANGT');
  assert.equal(T.consensus(['ARGT', 'ARGT']).sequence, 'ARGT');
  const c = T.consensus(rows); assert.equal(c.detail.length, 6); assert.ok(c.meanAgreement > 90);
});
test('distances: JC69 and K2P against hand-computed values', () => {
  const a = 'ACGT'.repeat(25), b = a.split(''); for (let i = 0; i < 10; i++) b[i * 10] = TS[b[i * 10]];
  const rows = [a, b.join('')];
  const p = T.distanceMatrix(rows, 'p').D[0][1], jc = T.distanceMatrix(rows, 'jc').D[0][1], k2 = T.distanceMatrix(rows, 'k2p').D[0][1];
  assert.ok(Math.abs(p - 0.1) < 1e-9); assert.ok(Math.abs(jc - (-0.75 * Math.log(1 - 0.4 / 3))) < 1e-9);
  assert.ok(Math.abs(k2 - (-0.5 * Math.log(1 - 0.2))) < 1e-9);                          // transitions only: P=0.1, Q=0
  const gap = T.distanceMatrix(['ACGT--ACGTAC', 'ACGTTTACGTAA'], 'p'); assert.ok(Math.abs(gap.D[0][1] - 1 / 10) < 1e-9); assert.equal(gap.N[0][1], 10);
});
test('distances: saturated pairs get a placeholder and are counted', () => {
  const x = 'AAAAAAAAAAAAAAAAAAAAAAAAA', y = 'CCCCCCCCCCCCCCCCCCCCCCCCC', z = 'AAAAAAAAAAAAAAAAAAAAAAACC';
  const m = T.distanceMatrix([x, y, z], 'jc'); assert.ok(m.replaced >= 1); m.D.forEach(r => r.forEach(v => assert.ok(Number.isFinite(v))));
});

/* simulated 6-taxon tree: ((A,B),((C,D),(E,F))) */
const root = randSeq(1500);
const AB = mutate(root, 0.03), CDEF = mutate(root, 0.03), CD = mutate(CDEF, 0.04), EF = mutate(CDEF, 0.05);
const taxa = { A: mutate(AB, 0.02), B: mutate(AB, 0.02), C: mutate(CD, 0.03), D: mutate(CD, 0.03), E: mutate(EF, 0.01), F: mutate(EF, 0.01) };
const names = Object.keys(taxa), seqs = Object.values(taxa);
const trueSplits = new Set(['0,1', '2,3', '4,5'].map(s => s));            // AB | CD | EF
const canon = keys => new Set([...keys].map(k => { const l = k.split(',').map(Number); return l.includes(0) ? [...Array(6).keys()].filter(i => !l.includes(i)).join(',') : k; }));
test('NJ recovers the simulated topology (after aligning) and roots it by midpoint', () => {
  const { rows } = T.msa(seqs);
  const r = T.buildTree(rows, names, { model: 'k2p', method: 'nj' });
  assert.deepEqual([...splitKeys(r.tree, 6)].sort(), [...canon(trueSplits)].sort());
  assert.equal(r.tree.leaves.length, 6); assert.equal(r.tree.children.length, 2);
  const nw = T.toNewick(r.tree); assert.ok(nw.endsWith(';')); assert.equal((nw.match(/\(/g) || []).length, (nw.match(/\)/g) || []).length);
  names.forEach(n => assert.ok(nw.includes(n + ':')));
});
test('UPGMA gives a rooted tree with the same grouping and equal root-to-tip distances for a clock-like set', () => {
  const rows = T.msa(seqs).rows, r = T.buildTree(rows, names, { method: 'upgma' });
  assert.deepEqual([...splitKeys(r.tree, 6)].sort(), [...canon(trueSplits)].sort());
  const depth = (n, d = 0) => n.children.length ? n.children.flatMap(c => depth(c, d + c.length)) : [d];
  const ds = depth(r.tree); assert.ok(Math.max(...ds) - Math.min(...ds) < 1e-9);
});
test('outgroup rooting puts the outgroup alone on one side of the root', () => {
  const rows = T.msa(seqs).rows, r = T.buildTree(rows, names, { rooting: 'outgroup', outgroup: 0 });
  const sides = r.tree.children.map(c => c.leaves.length).sort(); assert.deepEqual(sides, [1, 5]);
  assert.equal(r.tree.children.find(c => c.leaves.length === 1).name, 'A');
});
test('bootstrap is seeded and gives high support to the true clades', async () => {
  const rows = T.msa(seqs).rows, r = T.buildTree(rows, names, {});
  const b1 = await T.bootstrap(rows, names, r, { replicates: 50, seed: 3 });
  const sup = []; (function w(n) { if (n.children.length && n.support !== undefined) sup.push(n.support); n.children.forEach(w); })(r.tree);
  assert.ok(sup.length >= 3 && sup.every(v => v >= 0 && v <= 100)); assert.ok(sup.filter(v => v >= 90).length >= 3, JSON.stringify(sup));
  const r2 = T.buildTree(rows, names, {}); await T.bootstrap(rows, names, r2, { replicates: 50, seed: 3 });
  assert.equal(T.toNewick(r.tree), T.toNewick(r2.tree)); assert.equal(b1.replicates, 50);
});
test('buildTree needs three sequences and survives identical sequences', () => {
  assert.throws(() => T.buildTree(['ACGT', 'ACGA'], ['a', 'b']), /three/);
  const s = randSeq(80), r = T.buildTree([s, s, s, s], ['a', 'b', 'c', 'd'], {}); assert.equal(r.tree.leaves.length, 4);
  const u = T.buildTree([s, s, s, s], ['a', 'b', 'c', 'd'], { method: 'upgma' }); assert.equal(u.tree.leaves.length, 4);
  const three = T.buildTree([randSeq(100), randSeq(100), randSeq(100)], ['x', 'y', 'z'], {}); assert.equal(three.tree.leaves.length, 3);
});
test('Newick sanitises names; SVG escapes them and draws every label', () => {
  const rows = T.msa(seqs).rows, nm = ['A (one)', 'B:two', "C'three", 'D,four', 'E<&>', 'F f'];
  const r = T.buildTree(rows, nm, {}), nw = T.toNewick(r.tree); assert.ok(!/[ ']/.test(nw)); assert.ok(nw.includes('A_one_'));
  const svg = T.treeSvg(T.ladderize(r.tree)); assert.ok(svg.startsWith('<svg')); assert.ok(svg.includes('E&lt;&amp;&gt;')); assert.ok(!svg.includes('E<&>')); assert.ok(svg.includes('substitutions per site'));
  assert.ok(!T.treeSvg(r.tree, { style: 'cladogram' }).includes('substitutions per site'));
});
test('primers: found at both ends, orientation flip, absent, too short', () => {
  const core = randSeq(200), f = 'ACGTTGCAAGGTCCATGACC', r = 'TTGACCGGATCCAAGTCTAG', full = f + core + T.revcomp(r);
  let o = T.trimPrimers(full, f, r); assert.equal(o.sequence, core); assert.ok(o.forwardFound && o.reverseFound); assert.equal(o.flipped, false);
  o = T.trimPrimers(T.revcomp(full), f, r); assert.equal(o.flipped, true); assert.equal(o.sequence, core);
  const mm = f.slice(0, 5) + (f[5] === 'A' ? 'C' : 'A') + f.slice(6); o = T.trimPrimers(mm + core + T.revcomp(r), f, r, { maxMismatch: 2 }); assert.equal(o.sequence, core);
  o = T.trimPrimers(mm + core + T.revcomp(r), f, r, { maxMismatch: 0 }); assert.equal(o.forwardFound, false); assert.ok(o.reverseFound);
  o = T.trimPrimers(core, f, r); assert.equal(o.sequence, core); assert.match(o.note, /Neither/);
  o = T.trimPrimers(f + 'ACGTACGT', f, ''); assert.equal(o.sequence, f + 'ACGTACGT'); assert.match(o.note, /fewer than/);
  o = T.trimPrimers(f.slice(0, 9) + 'R' + f.slice(10) + core, f.slice(0, 9) + 'R' + f.slice(10), ''); assert.equal(o.sequence, core);
});
test('FASTA and PHYLIP exports', () => {
  assert.equal(T.toFasta([{ name: 'a', seq: 'A'.repeat(75) }]), '>a\n' + 'A'.repeat(70) + '\n' + 'AAAAA\n');
  const ph = T.toPhylip(['one one', 'one one'], ['AC-T', 'ACGT']).split('\n'); assert.equal(ph[0], ' 2 4'); assert.ok(ph[1].startsWith('one_one ')); assert.ok(ph[2].startsWith('one_one_2'));
});
test('efetchUrl, and fetchAccessions with batching, fallback, missing and rate limit', async () => {
  const u = T.efetchUrl(['MN908947.3', 'NC_045512.2'], { start: 10, stop: 99 });
  assert.ok(u.startsWith('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?')); assert.ok(u.includes('seq_start=10&seq_stop=99')); assert.ok(u.includes('MN908947.3%2CNC_045512.2'));
  const db = { 'AA000001.1': 'ACGTACGTAC', 'AA000002.1': 'GGGGCCCCAA', 'AA000003.1': 'TTTTAAAACC' }, calls = [];
  const fake = async url => {
    calls.push(url); const ids = decodeURIComponent(url.match(/id=([^&]+)/)[1]).split(',');
    if (ids.includes('AA999999.1') && ids.length > 1) return { ok: false, status: 400, text: '' };
    if (ids.includes('AA999999.1')) return { ok: false, status: 400, text: '' };
    return { ok: true, status: 200, text: ids.filter(i => db[i]).map(i => `>${i} test record\n${db[i]}\n`).join('') };
  };
  const out = await T.fetchAccessions(['AA000001.1', 'AA999999.1', 'AA000002.1', 'AA000004.1'], fake, { delayMs: 0, batchSize: 10 });
  assert.deepEqual(out.records.map(r => r.accession), ['AA000001.1', 'AA000002.1']); assert.deepEqual([...out.missing].sort(), ['AA000004.1', 'AA999999.1']);
  assert.ok(out.errors.some(e => e.startsWith('AA999999.1')));
  const rl = await T.fetchAccessions(['AA000001.1'], async () => ({ ok: false, status: 429, text: '' }), { delayMs: 0 }); assert.match(rl.errors[0], /slow down/);
  const net = await T.fetchAccessions(['AA000001.1'], async () => { throw new Error('offline'); }, { delayMs: 0 }); assert.match(net.errors[0], /could not be reached/);
  const prot = await T.fetchAccessions(['AA000001.1'], async () => ({ ok: true, status: 200, text: '>AA000001.1 protein\nMKVLAAGIVGLLLAQPSEEDLFE\n' }), { delayMs: 0 }); assert.equal(prot.records.length, 0); assert.deepEqual(prot.missing, ['AA000001.1']);
  const unversioned = await T.fetchAccessions(['AA000001'], async () => ({ ok: true, status: 200, text: '>AA000001.1 x\nACGTACGTAC\n' }), { delayMs: 0 }); assert.equal(unversioned.missing.length, 0);
});

(async () => {
  for (const [name, fn] of tests) {
    try { await fn(); passed++; console.log('ok   ' + name); } catch (e) { failed++; console.log('FAIL ' + name + '\n     ' + (e.stack || e).toString().split('\n').slice(0, 4).join('\n     ')); }
  }
  console.log(`\n${passed} passed, ${failed} failed`); process.exit(failed ? 1 : 0);
})();
