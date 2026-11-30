/* Sanger Automator (standalone): the Sequences, Consensus and Align-and-tree tabs.
   The only network call in this file is the accession lookup, and it asks first. */
(() => {
'use strict';
const A = window.SangerApp, T = SeqTools;
const $ = (s, r = document) => r.querySelector(s), $$ = (s, r = document) => Array.from(r.querySelectorAll(s));
const esc = A.esc, toast = A.toast, tick = () => new Promise(r => setTimeout(r, 0));
const ALIGN_MAX = 6000, MAX_SEQS = 200, MAX_LEN = 100000, MAX_FILE = 20 * 1024 * 1024, MAX_ACC = 100;
const P = { items: [], id: 1 }, R = { cons: null, aln: null }, N = { ctl: null, stopped: false, runId: 0 };
const plural = (n, w) => `${n} ${w}${n === 1 ? '' : 's'}`;
const selected = () => P.items.filter(i => i.sel);
const median = a => { const b = a.slice().sort((x, y) => x - y), m = b.length >> 1; return b.length % 2 ? b[m] : Math.round((b[m - 1] + b[m]) / 2); };
const fmt = (v, d = 3) => Number.isFinite(v) ? String(+v.toFixed(d)) : 'n/a';

/* ---------- tabs ---------- */
const TABS = { traces: '#tabTraces', seqs: '#tabSeqs', cons: '#tabCons', aln: '#tabAln' };
function setTab(name) {
  Object.keys(TABS).forEach(k => { $(TABS[k]).hidden = k !== name; });
  $$('.tab').forEach(b => { const on = b.dataset.tab === name; b.setAttribute('aria-selected', String(on)); b.tabIndex = on ? 0 : -1; });
  if (name === 'cons' || name === 'aln') refreshUse();
  if (name === 'aln') { drawAlnNow(); }
  window.scrollTo({ top: 0 });
}
function wireTabs() {
  const tabs = $$('.tab');
  tabs.forEach(b => b.addEventListener('click', () => setTab(b.dataset.tab)));
  $('.tabs').addEventListener('keydown', e => {
    const i = tabs.findIndex(b => b.dataset.tab === document.activeElement.dataset.tab); if (i < 0) return;
    const j = e.key === 'ArrowRight' ? (i + 1) % tabs.length : e.key === 'ArrowLeft' ? (i + tabs.length - 1) % tabs.length : e.key === 'Home' ? 0 : e.key === 'End' ? tabs.length - 1 : -1;
    if (j >= 0) { e.preventDefault(); tabs[j].focus(); setTab(tabs[j].dataset.tab); }
  });
  $$('[data-tab-go]').forEach(b => b.addEventListener('click', () => setTab(b.dataset.tabGo)));
}

/* ---------- the pool ---------- */
function uniqueName(name, ignore) {
  const taken = new Set(P.items.filter(i => i !== ignore).map(i => i.name)); const base = (String(name).trim().slice(0, 80)) || 'sequence'; let n = base, k = 2;
  while (taken.has(n)) n = `${base} (${k++})`; return n;
}
function addItems(list) {
  let added = 0; const skipped = [], t = A.nowSec();
  for (const it of list) {
    if (P.items.length >= MAX_SEQS) { skipped.push(`${it.name}: the limit is ${MAX_SEQS} sequences`); continue; }
    if (!it.seq) { skipped.push(`${it.name}: no sequence`); continue; }
    if (it.seq.length > MAX_LEN) { skipped.push(`${it.name}: longer than ${MAX_LEN.toLocaleString()} bases. Fetch or paste just the region you need`); continue; }
    P.items.push(Object.assign({ id: P.id++, sel: true, created: t, expires: t + A.RETENTION, note: '', aln: null }, it, { name: uniqueName(it.name) })); added++;
  }
  renderPool(); return { added, skipped };
}
function report(added, skipped, what) {
  if (added) toast(`Added ${plural(added, 'sequence')}${what ? ' from ' + what : ''}.`, 'good');
  if (skipped.length) toast(`Skipped ${skipped.length}: ${skipped.slice(0, 3).join('; ')}${skipped.length > 3 ? '…' : ''}`, 'warn');
  if (!added && !skipped.length) toast('No sequences were found.', 'warn');
}
function recordsToItems(recs, source, skipped) {
  const good = [];
  for (const r of recs) {
    const nm = r.name.slice(0, 80);
    if (r.protein) { skipped.push(`${nm}: looks like a protein, not DNA`); continue; }
    if (r.invalid) { skipped.push(`${nm}: has characters that are not DNA codes`); continue; }
    if (!r.seq.replace(/-/g, '')) { skipped.push(`${nm}: no sequence`); continue; }
    good.push(r);
  }
  const aligned = T.isAligned(good);
  return good.map(r => ({ name: r.name, seq: r.seq.replace(/-/g, ''), aln: aligned ? r.seq : null, source, desc: r.name.slice(r.id.length).trim() }));
}
async function addFastaFiles(files) {
  const skipped = []; let added = 0;
  for (const f of Array.from(files)) {
    if (/\.(ab1|abi)$/i.test(f.name)) { skipped.push(`${f.name}: AB1 trace files go in the Traces tab`); continue; }
    if (f.size > MAX_FILE) { skipped.push(`${f.name}: larger than 20 MB`); continue; }
    let text; try { text = await f.text(); } catch (e) { skipped.push(`${f.name}: could not be read`); continue; }
    const recs = T.parseFasta(text, { keepGaps: true });
    if (!recs.length) { skipped.push(`${f.name}: no sequences found`); continue; }
    const r = addItems(recordsToItems(recs, 'File: ' + f.name, skipped)); added += r.added; skipped.push(...r.skipped);
  }
  report(added, skipped, 'your files');
}
function addPasted() {
  const text = $('#seqPaste').value; if (!text.trim()) { toast('Paste a sequence or FASTA text first.', 'warn'); return; }
  const skipped = [], r = addItems(recordsToItems(T.parseFasta(text, { keepGaps: true }), 'Pasted', skipped)); report(r.added, skipped.concat(r.skipped), 'what you pasted');
  if (r.added) $('#seqPaste').value = '';
}
function addFromTraces() {
  const have = A.samples().filter(s => s.sequence); if (!have.length) { toast('There are no trace results yet. Analyse AB1 files in the Traces tab first.', 'warn'); return; }
  const skipped = [], list = []; have.forEach(s => { if (P.items.some(i => i.source === 'Trace' && i.seq === s.sequence && i.base === s.name)) skipped.push(`${s.name}: already added`); else list.push({ name: s.name, seq: s.sequence, source: 'Trace', base: s.name, note: s.qc === 'PASS' ? '' : `Trace quality: ${(A.QC && A.QC[s.qc]) || s.qc}`, warn: s.qc !== 'PASS' }); });
  const r = addItems(list); report(r.added, skipped.concat(r.skipped), 'your traces'); if (r.added) setTab('seqs');
}
const speciesOf = d => { const m = /^([A-Z][a-z]+) ([a-z][a-z.\-]+)/.exec(d || ''); return m ? m[1] + ' ' + m[2] : ''; };
function seqFlags(i) {
  const st = T.seqStats(i.seq), out = [];
  if (st.length < 50) out.push('Very short');
  if (st.length && (st.n + st.ambiguous) / st.length > 0.05) out.push('Many ambiguous bases');
  if (st.length > ALIGN_MAX) out.push('Too long to align here: keep a region');
  if (i.note) out.push(i.note);
  return { st, out };
}
function renderPool() {
  const n = P.items.length; $('#seqCount').textContent = n ? String(n) : '';
  $('#poolEmpty').hidden = n > 0; $('#poolWrap').hidden = !n;
  $('#poolSub').innerHTML = n ? `${selected().length} of ${n} selected. Cleared in <span data-left="${Math.min(...P.items.map(i => i.expires))}">${A.fmtLeft(Math.min(...P.items.map(i => i.expires)))}</span>.` : '';
  $('#poolRows').innerHTML = P.items.map(i => {
    const { st, out } = seqFlags(i), bad = out.filter(x => x !== i.note);
    return `<tr data-id="${i.id}"><td><input type="checkbox" data-sel ${i.sel ? 'checked' : ''} aria-label="Use ${esc(i.name)}"></td>
      <td><input class="nm" data-name value="${esc(i.name)}" maxlength="80" aria-label="Name" autocomplete="off">${i.desc ? `<div class="small muted" style="margin-left:.45rem">${esc(i.desc.slice(0, 90))}</div>` : ''}${out.length ? `<div class="note ${bad.length || i.warn ? 'warn' : ''}">${esc(out.join('. '))}</div>` : ''}</td>
      <td>${st.length.toLocaleString()}</td><td>${st.gc}%</td><td>${st.n + st.ambiguous}</td><td class="small">${esc(i.source)}</td><td><button class="btn small" type="button" data-rm>Remove</button></td></tr>`;
  }).join('');
  const all = $('#poolAllBox'); all.checked = n > 0 && selected().length === n; all.indeterminate = selected().length > 0 && selected().length < n;
  refreshUse(); fillOutgroup(); $('#traceHint').textContent = A.samples().filter(s => s.sequence).length ? `${plural(A.samples().filter(s => s.sequence).length, 'trace result')} ready to add.` : 'Analyse AB1 files in the Traces tab first.';
}
function wirePool() {
  const pick = $('#seqFile'); $('#seqPick').addEventListener('click', () => pick.click());
  pick.addEventListener('change', () => { addFastaFiles(pick.files); pick.value = ''; });
  const drop = $('#seqDrop');
  ['dragenter', 'dragover'].forEach(ev => drop.addEventListener(ev, e => { e.preventDefault(); drop.classList.add('over'); }));
  ['dragleave', 'drop'].forEach(ev => drop.addEventListener(ev, e => { e.preventDefault(); drop.classList.remove('over'); if (ev === 'drop' && e.dataTransfer && e.dataTransfer.files.length) addFastaFiles(e.dataTransfer.files); }));
  $('#seqPasteAdd').addEventListener('click', addPasted); $('#seqFromTraces').addEventListener('click', addFromTraces); $('#toSeqs').addEventListener('click', addFromTraces);
  $('#poolRows').addEventListener('change', e => { const tr = e.target.closest('tr'), it = tr && P.items.find(x => x.id == tr.dataset.id); if (!it) return; if (e.target.matches('[data-sel]')) { it.sel = e.target.checked; renderPool(); } });
  $('#poolRows').addEventListener('input', e => { const tr = e.target.closest('tr'), it = tr && P.items.find(x => x.id == tr.dataset.id); if (it && e.target.matches('[data-name]')) it.name = e.target.value; });
  $('#poolRows').addEventListener('focusout', e => { const tr = e.target.closest('tr'), it = tr && P.items.find(x => x.id == tr.dataset.id); if (it && e.target.matches('[data-name]')) { it.name = uniqueName(e.target.value, it); e.target.value = it.name; } });
  $('#poolRows').addEventListener('click', e => { if (!e.target.matches('[data-rm]')) return; const id = e.target.closest('tr').dataset.id; P.items = P.items.filter(x => x.id != id); renderPool(); });
  $('#poolAllBox').addEventListener('change', e => { P.items.forEach(i => { i.sel = e.target.checked; }); renderPool(); });
  $('#poolRc').addEventListener('click', () => { const s = selected(); if (!s.length) { toast('Select sequences first.', 'warn'); return; } s.forEach(i => { i.seq = T.revcomp(i.seq); i.aln = null; i.note = 'Reverse-complemented by you'; }); renderPool(); toast(`Reverse-complemented ${plural(s.length, 'sequence')}.`, 'good'); });
  $('#poolRm').addEventListener('click', () => { const n = selected().length; if (!n) { toast('Select sequences first.', 'warn'); return; } P.items = P.items.filter(i => !i.sel); renderPool(); });
  $('#poolClear').addEventListener('click', () => { if (P.items.length && confirm('Remove all sequences from this tab now?')) { P.items = []; renderPool(); toast('Sequences cleared.', 'good'); } });
  $('#poolDl').addEventListener('click', () => { const s = selected(); if (!s.length) { toast('Select sequences first.', 'warn'); return; } A.saveBlob(new Blob([T.toFasta(s.map(i => ({ name: i.name, seq: i.seq })))], { type: 'text/plain' }), 'sequences.fasta'); });
  $('#primGo').addEventListener('click', trimPrimers); $('#primUndo').addEventListener('click', () => { let n = 0; P.items.forEach(i => { if (i.orig) { i.seq = i.orig; i.orig = null; i.aln = null; i.note = ''; n++; } }); renderPool(); toast(n ? `Restored ${plural(n, 'sequence')}.` : 'Nothing to undo.', n ? 'good' : 'warn'); });
  $('#regGo').addEventListener('click', keepRegion); $('#accGo').addEventListener('click', fetchAcc); $('#accStop').addEventListener('click', () => { N.stopped = true; if (N.ctl) N.ctl.abort(); });
}
function keepRegion() {
  const s = selected(), a = parseInt($('#regFrom').value, 10), b = parseInt($('#regTo').value, 10);
  if (!s.length) { toast('Select sequences first.', 'warn'); return; }
  if (!(a > 0 && b >= a)) { toast('Give a first base and a last base that is not smaller.', 'warn'); return; }
  let n = 0; s.forEach(i => { if (a > i.seq.length) { i.note = `Region starts after the end (${i.seq.length} bases)`; return; } i.orig = i.orig || i.seq; i.seq = i.seq.slice(a - 1, b); i.aln = null; i.note = `Kept bases ${a} to ${Math.min(b, i.orig.length)}`; n++; });
  renderPool(); toast(n ? `Kept the region in ${plural(n, 'sequence')}.` : 'No sequence was long enough for that region.', n ? 'good' : 'warn');
}
function trimPrimers() {
  const s = selected(), f = $('#primF').value, r = $('#primR').value, mm = Math.max(0, Math.min(5, parseInt($('#primMm').value, 10) || 0));
  if (!s.length) { toast('Select sequences first.', 'warn'); return; } if (f.trim().length < 10 && r.trim().length < 10) { toast('Enter a primer of at least 10 bases.', 'warn'); return; }
  let hit = 0; s.forEach(i => {
    const out = T.trimPrimers(i.orig || i.seq, f, r, { maxMismatch: mm });
    if (out.forwardFound || out.reverseFound) { i.orig = i.orig || i.seq; i.seq = out.sequence; i.aln = null; hit++; i.note = `Primers: ${out.forwardFound ? 'forward' : ''}${out.forwardFound && out.reverseFound ? ' and ' : ''}${out.reverseFound ? 'reverse' : ''} found; removed ${out.removedStart} at the start and ${out.removedEnd} at the end${out.flipped ? '; turned over' : ''}`; }
    else i.note = out.note || 'No primer found';
  });
  renderPool(); toast(`Primers found in ${hit} of ${s.length} sequence${s.length === 1 ? '' : 's'}.`, hit ? 'good' : 'warn');
}

/* ---------- NCBI accession lookup ---------- */
function confirmNet(list) {
  return new Promise(res => {
    const d = $('#netDialog'); $('#netList').textContent = list.slice(0, 12).join(', ') + (list.length > 12 ? ` and ${list.length - 12} more` : '');
    d.returnValue = ''; d.addEventListener('close', () => res(d.returnValue === 'send'), { once: true }); d.showModal();
  });
}
async function fetchAcc() {
  const msg = $('#accMsg'), { ok, bad } = T.parseAccessions($('#accIn').value);
  if (!ok.length) { msg.textContent = bad.length ? `"${bad[0]}" does not look like an accession number. Examples: MN908947.3, NC_045512.2, KY123456.` : 'Enter at least one accession number.'; return; }
  if (ok.length > MAX_ACC) { msg.textContent = `Please fetch at most ${MAX_ACC} accession numbers at a time.`; return; }
  const a = parseInt($('#accFrom').value, 10), b = parseInt($('#accTo').value, 10); let region = null;
  if (a || b) { if (!(a > 0 && b >= a)) { msg.textContent = 'For a region, give a first base and a last base that is not smaller.'; return; } region = { start: a, stop: b }; }
  if (!(await confirmNet(ok))) { msg.textContent = 'Cancelled. Nothing was sent.'; return; }
  N.stopped = false; N.ctl = new AbortController(); $('#accGo').disabled = true; $('#accStop').hidden = false;
  const fetchFn = async url => {
    const ctl = N.ctl, timer = setTimeout(() => ctl.abort(), 30000);
    try { const r = await fetch(url, { signal: ctl.signal, credentials: 'omit', referrerPolicy: 'no-referrer', cache: 'no-store' }); return { ok: r.ok, status: r.status, text: await r.text() }; }
    finally { clearTimeout(timer); if (!N.stopped) N.ctl = new AbortController(); }
  };
  let out;
  try { out = await T.fetchAccessions(ok, fetchFn, { region, onProgress: (d, t) => { msg.textContent = `Asked NCBI for ${d} of ${t}…`; } }); }
  catch (e) { out = { records: [], missing: ok, errors: ['Something went wrong while contacting NCBI.'] }; }
  $('#accGo').disabled = false; $('#accStop').hidden = true;
  const skipped = [], items = out.records.filter(r => { if (P.items.some(i => i.accession === r.accession && !!i.region === !!region)) { skipped.push(`${r.accession}: already added`); return false; } return true; })
    .map(r => ({ name: r.accession, seq: r.seq, source: 'NCBI', accession: r.accession, region: !!region, desc: r.name.slice(r.id.length).trim(), species: speciesOf(r.name.slice(r.id.length).trim()) }));
  const r = addItems(items); report(r.added, skipped.concat(r.skipped), 'NCBI');
  const parts = [`Added ${r.added}.`]; if (out.missing.length) parts.push(`Not found: ${out.missing.join(', ')}.`); if (bad.length) parts.push(`Not accession numbers: ${bad.join(', ')}.`); if (out.errors.length) parts.push(out.errors.slice(0, 2).join(' '));
  if (N.stopped) parts.push('Stopped.');
  const unreachable = out.errors.length && !out.records.length && out.errors.every(e => /could not be reached/.test(e));
  if (unreachable) parts.push('This page could not reach NCBI. Check your connection, or download the FASTA from NCBI and add it as a file.');
  msg.textContent = parts.join(' '); $('#accIn').value = out.missing.concat(bad).join(', ');
}

/* ---------- shared: gather, orient, align ---------- */
function labelsFor(items, mode) {
  const used = new Set();
  return items.map(i => { let l = (mode === 'species' && i.species) ? `${i.name} ${i.species}` : i.name, t = l, k = 2; while (used.has(t)) t = `${l}_${k++}`; used.add(t); return t; });
}
function collect(items, names) {
  const lens = items.map(i => i.seq.length), steps = [], lines = [], by = {};
  const label = { File: 'files', Pasted: 'pasted text', NCBI: 'NCBI', Trace: 'traces', Consensus: 'a consensus' };
  items.forEach(i => { const k = label[i.source.replace(/^File: .*/, 'File')] || i.source; by[k] = (by[k] || 0) + 1; });
  lines.push(`${plural(items.length, 'sequence')} selected (${Object.entries(by).map(([k, v]) => `${v} from ${k}`).join(', ')}).`);
  lines.push(`Lengths: shortest ${Math.min(...lens)}, median ${median(lens)}, longest ${Math.max(...lens)} bases.`);
  const dupes = []; const seen = new Map(); items.forEach((i, k) => { if (seen.has(i.seq)) dupes.push(names[k]); else seen.set(i.seq, names[k]); });
  const short = items.filter(i => i.seq.length < 50).length, amb = items.filter(i => { const s = T.seqStats(i.seq); return (s.n + s.ambiguous) / s.length > 0.05; }).length;
  if (dupes.length) lines.push(`${plural(dupes.length, 'sequence')} identical to another one: ${dupes.slice(0, 4).join(', ')}${dupes.length > 4 ? '…' : ''}.`);
  if (short) lines.push(`${plural(short, 'sequence')} shorter than 50 bases.`);
  if (amb) lines.push(`${plural(amb, 'sequence')} with more than 5% ambiguous bases.`);
  steps.push({ title: 'Collect the sequences', status: dupes.length || short || amb ? 'warn' : 'done', lines });
  return steps;
}
function orient(seqs, names, on) {
  if (!on) return { seqs, flips: [], step: { title: 'Check the direction', status: 'skip', lines: ['Skipped because you turned it off. All sequences are assumed to run in the same direction.'] } };
  const flips = T.detectOrientation(seqs), out = seqs.map((s, i) => flips[i] ? T.revcomp(s) : s), who = names.filter((_, i) => flips[i]);
  return { seqs: out, flips, step: { title: 'Check the direction', status: who.length ? 'warn' : 'done', lines: ['Method: compare 8-letter words with the longest sequence, as written and reverse-complemented. A sequence is turned over when the reverse complement shares at least twice as many words and at least 5.', who.length ? `Turned over: ${who.join(', ')}.` : 'None looked reverse-complemented.'] } };
}
function alignStep(res, mode, given) {
  if (given) return { title: 'Use your alignment', status: 'done', lines: [`All selected sequences came from an alignment of ${res.length} columns, so it is used as it is.`] };
  const low = Math.min(...res.identityToCentre.filter((_, i) => i !== res.centre));
  return { title: 'Align the sequences', status: low < 60 ? 'warn' : 'done', lines: [
    low < 60 ? `Warning: at least one sequence is only ${low}% identical to the centre. It may be unrelated, a different region, or too divergent for this method. Check the alignment before trusting anything built from it.` : '',
    `Method: centre-star. The sequence that shares the most 8-letter words with the others becomes the centre${res.centreName ? ` (${res.centreName})` : ''}; every other sequence is aligned to it and the results are merged.`,
    'Pairwise alignment: match +2, mismatch -3, gap opening -8 and -2 for each further gap base. Ends can overhang freely, so sequences of different extent line up without penalty.',
    `Alignment length: ${res.length} columns.`,
    `Identity to the centre: ${Math.min(...res.identityToCentre.filter((_, i) => i !== res.centre))}% to ${Math.max(...res.identityToCentre.filter((_, i) => i !== res.centre))}%.`,
    'This is a fast, approximate method. For very divergent sequences, or for a result you will publish, check the alignment (below) or use a dedicated aligner.'] };
}
async function alignRows(seqs, items, names, orientOn, hooks = {}) {
  const o = orient(seqs, names, orientOn), allAln = items.every(i => i.aln) && new Set(items.map(i => i.aln.length)).size === 1 && !o.flips.some(Boolean);
  if (allAln) return { rows: items.map(i => i.aln), orientStep: o.step, alignStep: alignStep({ length: items[0].aln.length }, 'overlap', true), flips: o.flips, seqs: o.seqs };
  const res = await T.msaAsync(o.seqs, hooks); if (!res) return null; res.centreName = names[res.centre];
  return { rows: res.rows, orientStep: o.step, alignStep: alignStep(res, 'overlap', false), flips: o.flips, seqs: o.seqs };
}
function refreshUse() {
  const s = selected(), msg = s.length < 2 ? (P.items.length ? 'Select at least two sequences in the Sequences tab.' : 'Add at least two sequences in the Sequences tab first.') : `${plural(s.length, 'sequence')} selected, ${s.reduce((a, i) => a + i.seq.length, 0).toLocaleString()} bases in total.`;
  const tooLong = s.filter(i => i.seq.length > ALIGN_MAX).length;
  ['#consUse', '#alnUse'].forEach(id => { const el = $(id); el.textContent = msg; el.className = 'notice' + (s.length < 2 || tooLong ? ' warn' : ''); if (tooLong) el.textContent += ` ${plural(tooLong, 'sequence')} over ${ALIGN_MAX.toLocaleString()} bases cannot be aligned here. Keep a region in the Sequences tab first.`; });
  $('#consGo').disabled = s.length < 2 || tooLong > 0; $('#alnGo').disabled = s.length < 2 || tooLong > 0;
}
function fillOutgroup() {
  const sel = $('#alnRoot'), cur = sel.value, s = selected();
  sel.innerHTML = '<option value="midpoint">Midpoint of the longest path</option>' + s.map(i => `<option value="og:${i.id}">Outgroup: ${esc(i.name)}</option>`).join('');
  if ([...sel.options].some(o => o.value === cur)) sel.value = cur;
}
const stepsPlain = steps => `<ol>${steps.map(st => `<li><strong>${esc(st.title)}</strong> (${esc(A.STEP_STATUS[st.status][0])})<ul>${st.lines.filter(Boolean).map(l => `<li>${esc(l)}</li>`).join('')}</ul></li>`).join('')}</ol>`;
const seqView = s => { let o = ''; for (let i = 0; i < s.length; i += 50) { const bl = s.slice(i, i + 50).match(/.{1,10}/g).map(b => Array.from(b).map(ch => `<span class="b${'ACGT'.includes(ch) ? ch : 'N'}">${esc(ch)}</span>`).join('')); o += `<div class="ln"><span class="pos">${i + 1}</span><span>${bl.join(' ')}</span></div>`; } return o; };
const csvCell = v => { v = String(v ?? ''); if (/^[=+\-@\t\r]/.test(v)) v = "'" + v; return /[",\n]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; };
const REPORT_CSS = 'body{font:15px/1.5 system-ui,sans-serif;max-width:960px;margin:32px auto;padding:0 20px;color:#14212b}h1,h2{font-family:Georgia,serif}.note{background:#eef6f6;border-left:4px solid #0a5c63;padding:10px 14px;margin:16px 0}pre{background:#f2f5f7;padding:10px;overflow:auto}';

/* ---------- consensus ---------- */
async function runConsensus() {
  const items = selected(); if (items.length < 2) { toast('Select at least two sequences first.', 'warn'); return; }
  const busy = $('#consBusy'); busy.textContent = 'Working…'; $('#consGo').disabled = true; await tick();
  try {
    const names = labelsFor(items, 'name'), thr = parseFloat($('#consThr').value), depth = Math.max(1, parseInt($('#consDepth').value, 10) || 1), iupac = $('#consIupac').checked;
    const steps = collect(items, names), al = await alignRows(items.map(i => i.seq), items, names, $('#consOrient').checked, { onProgress: (d, n) => { busy.textContent = `Aligning ${d} of ${n}…`; } }); steps.push(al.orientStep, al.alignStep);
    const c = T.consensus(al.rows, { threshold: thr, minDepth: Math.min(depth, items.length), iupac });
    if (!c.sequence) throw new Error('No consensus could be built. The sequences may not overlap, or the minimum coverage is too high.');
    const ambCodes = c.detail.filter(d => !'ACGT'.includes(d.ch)).length;
    steps.push({ title: 'Call each position', status: 'done', lines: [
      `Rule: at each alignment column, count A, C, G and T among the sequences that have a base there. Ambiguity codes in your sequences count as shares of their possible bases; N and gaps do not vote.`,
      `A base is called when it has at least ${Math.round(thr * 100)}% of the votes and is not tied. Otherwise ${iupac ? 'the smallest set of bases that together reach that share is written as an ambiguity code' : 'N is written'}.`,
      `A column is left out when most sequences have a gap there. Positions covered by fewer than ${c.minDepth} sequence${c.minDepth === 1 ? '' : 's'} are trimmed from the ends and written as N inside.`] });
    steps.push({ title: 'Result', status: c.meanAgreement < 90 || ambCodes + c.ambiguous > c.length * 0.02 ? 'warn' : 'done', lines: [
      `${c.length} bases from ${items.length} sequences (${al.rows[0].length} alignment columns).`,
      `Columns left out because most sequences had a gap: ${c.gapsDropped}. Trimmed from the ends for low coverage: ${c.cutLeft} at the start and ${c.cutRight} at the end.`,
      `Positions that are not a single clear base: ${c.detail.filter(d => !'ACGT'.includes(d.ch)).length}.`,
      `Average agreement at called positions: ${c.meanAgreement}%.`,
      c.meanAgreement < 90 ? 'Agreement is low. The sequences may not cover the same region, or may come from different organisms. Check the alignment below.' : '' ] });
    R.cons = { created: A.nowSec(), expires: A.nowSec() + A.RETENTION, c, names, rows: al.rows, steps, thr, items: items.length };
    renderConsensus();
  } catch (e) { R.cons = null; $('#consOut').innerHTML = `<p class="notice bad">${esc(e.message)}</p>`; }
  busy.textContent = ''; $('#consGo').disabled = selected().length < 2;
}
function stripSvg(detail, thr) {
  const n = detail.length, step = Math.max(1, Math.ceil(n / 1500)), w = Math.ceil(n / step); let bars = '';
  for (let i = 0; i < w; i++) { let m = 1; for (let k = i * step; k < Math.min(n, (i + 1) * step); k++) m = Math.min(m, detail[k].ch === 'N' ? 0 : detail[k].frac); const h = Math.max(2, Math.round(m * 34)); bars += `<rect class="${m >= thr - 1e-9 ? 'hi' : 'lo'}" x="${i}" y="${36 - h}" width="1" height="${h}"/>`; }
  return `<svg class="strip" viewBox="0 0 ${w} 38" preserveAspectRatio="none" role="img" aria-label="Agreement at each position of the consensus. Orange bars are positions below the threshold.">${bars}</svg>`;
}
function renderConsensus() {
  const r = R.cons, out = $('#consOut'); if (!r) { out.innerHTML = ''; return; } const c = r.c;
  const amb = c.detail.filter(d => !'ACGT'.includes(d.ch)).length;
  out.innerHTML = `<div class="panel stack"><div class="panel-head"><h3>Consensus sequence</h3><span class="muted small">Cleared in <span data-left="${r.expires}">${A.fmtLeft(r.expires)}</span></span></div>
    <div class="cards"><div class="card"><span>Length</span><strong>${c.length} bp</strong></div><div class="card"><span>Sequences used</span><strong>${r.items}</strong></div><div class="card"><span>Average agreement</span><strong>${c.meanAgreement}%</strong></div><div class="card"><span>Ambiguous positions</span><strong>${amb}</strong></div></div>
    ${c.meanAgreement < 90 ? '<p class="notice warn">Agreement is low. Check that these sequences cover the same region.</p>' : ''}
    <div class="seq wide" tabindex="0" aria-label="Consensus sequence">${seqView(c.sequence)}</div>
    <div><p class="small muted">Agreement at each position (taller is better; orange is below your threshold).</p>${stripSvg(c.detail, r.thr)}</div>
    <div class="row-actions"><label class="field" style="min-width:12rem"><span>Name</span><input id="consName" value="consensus" maxlength="80"></label></div>
    <div class="row-actions"><button class="btn" type="button" id="consCopy">Copy</button><button class="btn" type="button" id="consDl">Download FASTA</button><button class="btn" type="button" id="consAdd">Add to Sequences</button><button class="btn" type="button" id="consAln">Show the alignment</button><button class="btn" type="button" id="consRep">Download report</button><button class="btn danger" type="button" id="consClear">Clear this result</button></div>
    <a class="btn" href="https://blast.ncbi.nlm.nih.gov/Blast.cgi?PROGRAM=blastn&PAGE_TYPE=BlastSearch&LINK_LOC=blasthome&QUERY=${encodeURIComponent(c.sequence.slice(0, 20000))}" target="_blank" rel="noopener noreferrer">Open NCBI BLAST with this sequence (sends it to NCBI)</a>
    <div id="consAlnBox" hidden><div class="aln-wrap"><canvas id="consCv" role="img" aria-label="Alignment the consensus was built from"></canvas></div></div></div>
    <div class="panel"><div class="panel-head"><h3>How this result was made</h3></div>${A.stepsListHtml(r.steps)}</div>`;
}
function wireConsensus() {
  $('#consGo').addEventListener('click', runConsensus);
  $('#consOut').addEventListener('click', async e => {
    const r = R.cons; if (!r) return; const nm = ($('#consName') && $('#consName').value.trim()) || 'consensus', id = e.target.id;
    if (id === 'consCopy') { try { await navigator.clipboard.writeText(r.c.sequence); toast('Consensus copied.', 'good'); } catch (x) { toast('Select the sequence and copy it by hand.', 'warn'); } }
    if (id === 'consDl') A.saveBlob(new Blob([T.toFasta([{ name: `${nm}|${r.items}_sequences|${r.c.length}bp`, seq: r.c.sequence }])], { type: 'text/plain' }), 'consensus.fasta');
    if (id === 'consAdd') { const x = addItems([{ name: nm, seq: r.c.sequence, source: 'Consensus', note: `Built from ${r.items} sequences` }]); report(x.added, x.skipped, 'this consensus'); }
    if (id === 'consAln') { const box = $('#consAlnBox'); box.hidden = !box.hidden; if (!box.hidden) drawAln($('#consCv'), r.names, r.rows, null); }
    if (id === 'consClear') { R.cons = null; renderConsensus(); }
    if (id === 'consRep') A.saveBlob(new Blob([`<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Consensus report</title><style>${REPORT_CSS}</style></head><body><h1>Consensus report</h1><div class="note">Made in the browser by Sanger Automator (standalone). A quick method: confirm results you rely on.</div><h2>Sequence (${r.c.length} bp)</h2><pre>${esc(T.toFasta([{ name: nm, seq: r.c.sequence }]))}</pre><h2>Alignment</h2><pre>${esc(T.toFasta(r.names.map((n, i) => ({ name: n, seq: r.rows[i] }))))}</pre><h2>How this result was made</h2>${stepsPlain(r.steps)}</body></html>`], { type: 'text/html' }), 'consensus_report.html');
  });
}

/* ---------- alignment viewer (canvas) ---------- */
function drawAln(cv, names, rows, cons) {
  if (!cv) return; const css = getComputedStyle(document.documentElement), colour = { A: css.getPropertyValue('--bA'), C: css.getPropertyValue('--bC'), G: css.getPropertyValue('--bG'), T: css.getPropertyValue('--bT') };
  const cw = 9, rh = 16, nameW = 150, per = 80, k = rows.length, L = rows[0].length, blocks = Math.ceil(L / per), blockH = (k + 2) * rh + 12, maxBlocks = Math.max(1, Math.floor(24000 / blockH)), shown = Math.min(blocks, maxBlocks);
  const W = nameW + per * cw + 12, H = shown * blockH + 8, ratio = Math.min(2, window.devicePixelRatio || 1);
  cv.width = W * ratio; cv.height = H * ratio; cv.style.width = W + 'px'; cv.style.height = H + 'px';
  const g = cv.getContext('2d'); g.scale(ratio, ratio); g.clearRect(0, 0, W, H); g.textBaseline = 'middle';
  const ink = css.getPropertyValue('--ink'), muted = css.getPropertyValue('--muted'), warn = css.getPropertyValue('--warn'), sunk = css.getPropertyValue('--sunk');
  for (let b = 0; b < shown; b++) {
    const y0 = b * blockH + 4, c0 = b * per, c1 = Math.min(L, c0 + per);
    g.font = '10px system-ui, sans-serif'; g.fillStyle = muted; g.textAlign = 'left';
    for (let c = c0; c < c1; c++) if ((c + 1) % 10 === 0 || c === c0) g.fillText(String(c + 1), nameW + (c - c0) * cw, y0 + rh / 2);
    for (let r = 0; r < k; r++) {
      const y = y0 + (r + 1) * rh + rh / 2; g.font = '12px system-ui, sans-serif'; g.fillStyle = ink; g.textAlign = 'left';
      const label = names[r].length > 21 ? names[r].slice(0, 20) + '…' : names[r]; g.fillText(label, 4, y);
      g.font = '600 12px ui-monospace, Menlo, Consolas, monospace'; g.textAlign = 'center';
      for (let c = c0; c < c1; c++) { const ch = rows[r][c]; g.fillStyle = ch === '-' ? muted : (colour[ch] || warn); g.globalAlpha = ch === '-' ? 0.6 : 1; g.fillText(ch, nameW + (c - c0) * cw + cw / 2, y); }
      g.globalAlpha = 1;
    }
    const yc = y0 + (k + 1) * rh + rh / 2; g.fillStyle = sunk; g.fillRect(nameW, yc - rh / 2 + 2, (c1 - c0) * cw, rh - 4); g.fillStyle = muted; g.font = '10px system-ui, sans-serif'; g.textAlign = 'left'; g.fillText('same in all', 4, yc);
    g.font = '600 12px ui-monospace, Menlo, Consolas, monospace'; g.textAlign = 'center';
    for (let c = c0; c < c1; c++) { let same = true, f = null; for (let r = 0; r < k; r++) { const ch = rows[r][c]; if (ch === '-') { same = false; break; } if (f === null) f = ch; else if (ch !== f) { same = false; break; } } if (same) { g.fillStyle = ink; g.fillText('*', nameW + (c - c0) * cw + cw / 2, yc + 2); } }
  }
  return { shown: Math.min(L, shown * per), total: L };
}
function drawAlnNow() { const r = R.aln; if (r && $('#alnCv') && !$('#tabAln').hidden) { const d = drawAln($('#alnCv'), r.names, r.rows, null); if (d && d.shown < d.total) $('#alnMsg').textContent = `Showing the first ${d.shown} of ${d.total} columns. Download the alignment for the rest.`; } }

/* ---------- align and tree ---------- */
async function runAlign() {
  const items = selected(); if (items.length < 2) { toast('Select at least two sequences first.', 'warn'); return; }
  const wantTree = $('#alnTree').checked; if (wantTree && items.length < 3) { toast('A tree needs at least three sequences. Aligning only.', 'warn'); }
  const id = ++N.runId, cancelled = () => N.runId !== id, busy = $('#alnBusy');
  $('#alnGo').disabled = true; $('#alnStop').hidden = false; busy.innerHTML = 'Aligning…'; await tick();
  try {
    const names = labelsFor(items, $('#alnLabel').value), steps = collect(items, names), al = await alignRows(items.map(i => i.seq), items, names, $('#alnOrient').checked, { cancelled, onProgress: (d, n) => { busy.textContent = `Aligning ${d} of ${n}…`; } });
    if (!al) { busy.textContent = 'Stopped.'; $('#alnGo').disabled = false; $('#alnStop').hidden = true; return; } steps.push(al.orientStep, al.alignStep);
    let rows = al.rows;
    const cutPct = Math.max(0, Math.min(100, parseFloat($('#alnCut').value) || 0)), gapPct = Math.max(0, Math.min(100, parseFloat($('#alnGap').value) || 0));
    const before = rows[0].length; let cutNote = `Skipped (set to 0%).`, cutStatus = 'skip';
    if (cutPct > 0) { const t = T.trimRaggedEnds(rows, cutPct / 100); if (t.rows[0].length >= 20) { rows = t.rows; cutNote = `Removed ${t.cutLeft} column${t.cutLeft === 1 ? '' : 's'} at the start and ${t.cutRight} at the end where fewer than ${cutPct}% of sequences had a base.`; cutStatus = 'done'; } else { cutNote = `Cutting at ${cutPct}% would leave fewer than 20 columns, so the ends were kept.`; cutStatus = 'warn'; } }
    const st = T.alignmentStats(rows);
    steps.push({ title: 'Tidy the alignment ends', status: cutStatus, lines: [cutNote, `Alignment now ${rows[0].length} columns (was ${before}): ${st.conservedPct}% identical in every sequence, ${st.variable} variable columns, ${st.gapPct}% of cells are gaps.`] });
    const out = { created: A.nowSec(), expires: A.nowSec() + A.RETENTION, names, rows, stats: st, steps, tree: null, items: items.length, wantTree: wantTree && items.length >= 3 };
    if (out.wantTree) {
      busy.innerHTML = 'Building the tree…'; await tick();
      const model = $('#alnModel').value, method = $('#alnMethod').value, rootSel = $('#alnRoot').value, reps = parseInt($('#alnBoot').value, 10) || 0;
      const treeRows = T.dropGappyColumns(rows, gapPct / 100); if (treeRows[0].length < 20) throw new Error('Fewer than 20 alignment columns are left for the tree. Raise the gap limit or choose sequences that cover the same region.');
      steps.push({ title: 'Choose columns for the tree', status: treeRows[0].length < rows[0].length ? 'done' : 'skip', lines: [`Columns where more than ${gapPct}% of sequences have a gap are left out: ${rows[0].length - treeRows[0].length} left out, ${treeRows[0].length} used.`, 'Within each pair of sequences, columns where either has a gap or an ambiguous base are ignored.'] });
      let og = -1; if (method === 'nj' && rootSel.startsWith('og:')) og = items.findIndex(i => 'og:' + i.id === rootSel);
      const res = T.buildTree(treeRows, names, { model, method, rooting: og >= 0 ? 'outgroup' : 'midpoint', outgroup: og });
      const dv = []; let lo = [Infinity, 0, 1], hi = [-Infinity, 0, 1]; for (let i = 0; i < names.length; i++) for (let j = i + 1; j < names.length; j++) { const d = res.D[i][j]; dv.push(d); if (d < lo[0]) lo = [d, i, j]; if (d > hi[0]) hi = [d, i, j]; }
      const mean = dv.reduce((a, b) => a + b, 0) / dv.length, MN = { k2p: 'Kimura 2-parameter (K2P)', jc: 'Jukes-Cantor (JC69)', p: 'simple difference (p-distance)' };
      steps.push({ title: 'Measure distances between sequences', status: res.warnings.some(w => /placeholder/.test(w)) ? 'warn' : 'done', lines: [`Model: ${MN[model]}, in substitutions per site. ${model === 'p' ? 'This does not correct for repeated changes at the same site, so it underestimates distance between distant sequences.' : model === 'jc' ? 'Corrects for repeated changes, assuming all bases change equally.' : 'Corrects for repeated changes and counts transitions (A to G, C to T) separately from transversions.'}`,
        `Smallest distance ${fmt(lo[0])} (${names[lo[1]]} and ${names[lo[2]]}); largest ${fmt(hi[0])} (${names[hi[1]]} and ${names[hi[2]]}); mean ${fmt(mean)}.`, res.warnings.find(w => /placeholder/.test(w)) || ''] });
      const rootTxt = method === 'upgma' ? 'UPGMA gives a rooted tree directly, assuming the same rate of change on every branch.' : og >= 0 ? `Rooted on the branch leading to the outgroup, ${names[og]}.` : 'Rooted at the midpoint of the longest path between two sequences. This assumes a steady rate and is only a guess at the root. Use an outgroup if you have one.';
      steps.push({ title: 'Build the tree', status: res.warnings.some(w => /negative/.test(w)) ? 'warn' : 'done', lines: [method === 'nj' ? 'Method: Neighbor-Joining (Saitou and Nei 1987), which repeatedly joins the pair of sequences that are closest relative to all the others.' : 'Method: UPGMA, which repeatedly joins the two closest clusters and averages their distances.', rootTxt, res.warnings.find(w => /negative/.test(w)) || '', 'Branch lengths are substitutions per site.'] });
      out.tree = { res, model, method, reps, names, seed: 12345 };
      if (reps) {
        busy.innerHTML = `<progress class="wide" id="bootProg" max="${reps}" value="0" aria-label="Bootstrap progress"></progress><span id="bootTxt">Bootstrap 0 of ${reps}</span>`;
        const b = await T.bootstrap(treeRows, names, res, { replicates: reps, seed: 12345, model, method, cancelled }, (d, t) => { const p = $('#bootProg'); if (p) { p.value = d; $('#bootTxt').textContent = `Bootstrap ${d} of ${t}`; } });
        if (b === null || cancelled()) { busy.textContent = 'Stopped.'; $('#alnGo').disabled = false; $('#alnStop').hidden = true; return; }
        steps.push({ title: 'Measure support (bootstrap)', status: 'done', lines: [`${reps} replicates. Each resamples the ${treeRows[0].length} columns with replacement, rebuilds the tree the same way and counts how often each group of sequences appears. The random seed is ${out.tree.seed}, so you get the same numbers again.`, 'The numbers on the branches are the percentage of replicates that contain that group. Support of 70% or more is often read as reasonable and 90% or more as strong, but it is not a probability that the group is real.'] });
      } else steps.push({ title: 'Measure support (bootstrap)', status: 'skip', lines: ['Turned off, so the branches carry no support values.'] });
      out.tree.newick = T.toNewick(T.ladderize(res.tree)); out.tree.treeRows = treeRows; out.tree.D = res.D;
    }
    if (cancelled()) return;
    R.aln = out; renderAln(); busy.textContent = '';
  } catch (e) { R.aln = null; $('#alnOut').innerHTML = `<p class="notice bad">${esc(e.message)}</p>`; busy.textContent = ''; }
  refreshUse(); $('#alnStop').hidden = true;
}
function treeSvgNow() { const t = R.aln && R.aln.tree; if (!t) return ''; return T.treeSvg(T.ladderize(t.res.tree), { style: ($('#treeStyle') || {}).value || 'phylogram', support: !$('#treeSupport') || $('#treeSupport').checked }); }
function renderAln() {
  const r = R.aln, out = $('#alnOut'); if (!r) { out.innerHTML = ''; return; } const s = r.stats;
  out.innerHTML = `<div class="panel stack"><div class="panel-head"><h3>Alignment</h3><span class="muted small">Cleared in <span data-left="${r.expires}">${A.fmtLeft(r.expires)}</span></span></div>
    <div class="cards"><div class="card"><span>Sequences</span><strong>${s.sequences}</strong></div><div class="card"><span>Columns</span><strong>${s.length}</strong></div><div class="card"><span>Identical in all</span><strong>${s.conservedPct}%</strong></div><div class="card"><span>Variable columns</span><strong>${s.variable}</strong></div><div class="card"><span>Gaps</span><strong>${s.gapPct}%</strong></div></div>
    <div class="aln-wrap"><canvas id="alnCv" role="img" aria-label="The alignment. Rows are sequences, columns are positions."></canvas></div><p class="muted small" id="alnMsg">An asterisk marks columns where every sequence has the same base.</p></div>
    ${r.tree ? `<div class="panel stack"><div class="panel-head"><h3>Tree</h3></div>
      ${r.tree.res.warnings.map(w => `<p class="notice warn">${esc(w)}</p>`).join('')}
      <div class="tools-line"><label>Style <select id="treeStyle"><option value="phylogram">Branch lengths</option><option value="cladogram">Branching order only</option></select></label>${r.tree.reps ? '<label><input type="checkbox" id="treeSupport" checked> Show bootstrap support</label>' : ''}</div>
      <div class="tree-wrap" id="treeBox" role="img" aria-label="Phylogenetic tree">${treeSvgNow()}</div>
      <p class="muted small">${r.tree.method === 'nj' ? 'Neighbor-Joining' : 'UPGMA'} tree, ${({ k2p: 'K2P', jc: 'JC69', p: 'p-distance' })[r.tree.model]} distances, ${r.tree.reps ? `${r.tree.reps} bootstrap replicates (numbers on branches)` : 'no bootstrap'}. Newick: <span class="mono" id="nwShow" style="word-break:break-all"></span></p></div>` : ''}
    <div class="panel"><div class="panel-head"><h3>Download</h3></div><div class="row-actions" style="margin-top:0">
      <button class="btn" type="button" data-dl="zip">All (.zip)</button><button class="btn" type="button" data-dl="fasta">Alignment (FASTA)</button><button class="btn" type="button" data-dl="phy">Alignment (PHYLIP)</button>
      ${r.tree ? '<button class="btn" type="button" data-dl="nwk">Tree (Newick)</button><button class="btn" type="button" data-dl="svg">Tree (SVG)</button><button class="btn" type="button" data-dl="png">Tree (PNG)</button><button class="btn" type="button" data-dl="dist">Distances (CSV)</button>' : ''}
      <button class="btn" type="button" data-dl="rep">Report</button><button class="btn danger" type="button" data-dl="clear">Clear this result</button></div></div>
    <div class="panel"><div class="panel-head"><h3>How this result was made</h3></div>${A.stepsListHtml(r.steps)}</div>`;
  if (r.tree) $('#nwShow').textContent = r.tree.newick;
  drawAlnNow();
}
function distCsv(r) { const t = r.tree, n = r.names; return [[''].concat(n)].concat(n.map((x, i) => [x].concat(n.map((_, j) => i === j ? 0 : +t.D[i][j].toFixed(6))))).map(row => row.map(csvCell).join(',')).join('\n') + '\n'; }
function svgToPng(svg, name) {
  const img = new Image(); img.onload = () => { const sc = 2, cv = document.createElement('canvas'); cv.width = img.width * sc; cv.height = img.height * sc; const g = cv.getContext('2d'); g.fillStyle = '#fff'; g.fillRect(0, 0, cv.width, cv.height); g.drawImage(img, 0, 0, cv.width, cv.height); cv.toBlob(b => b ? A.saveBlob(b, name) : toast('The image could not be made. Download the SVG instead.', 'warn'), 'image/png'); };
  img.onerror = () => toast('The image could not be made. Download the SVG instead.', 'warn'); img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(svg);
}
function alnReport(r, svg) {
  return `<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Alignment and tree report</title><style>${REPORT_CSS}</style></head><body><h1>Alignment and tree report</h1><div class="note">Made in the browser by Sanger Automator (standalone). Centre-star alignment and a distance-based tree. These are quick methods. Check anything you will publish with a dedicated aligner and tree program.</div>
  ${svg ? `<h2>Tree</h2>${svg}<pre>${esc(r.tree.newick)}</pre>` : ''}<h2>Alignment (${r.stats.sequences} sequences, ${r.stats.length} columns)</h2><pre>${esc(T.toFasta(r.names.map((n, i) => ({ name: n, seq: r.rows[i] }))))}</pre><h2>How this result was made</h2>${stepsPlain(r.steps)}</body></html>`;
}
function wireAlign() {
  $('#alnGo').addEventListener('click', runAlign); $('#alnStop').addEventListener('click', () => { N.runId++; $('#alnBusy').textContent = 'Stopped.'; refreshUse(); $('#alnStop').hidden = true; });
  $('#alnTree').addEventListener('change', e => { ['#alnModel', '#alnMethod', '#alnRoot', '#alnBoot'].forEach(id => { $(id).disabled = !e.target.checked; }); });
  $('#alnMethod').addEventListener('change', e => { $('#alnRoot').disabled = e.target.value === 'upgma'; });
  $('#alnOut').addEventListener('change', e => { if (e.target.id === 'treeStyle' || e.target.id === 'treeSupport') $('#treeBox').innerHTML = treeSvgNow(); });
  $('#alnOut').addEventListener('click', e => {
    const k = e.target.dataset && e.target.dataset.dl, r = R.aln; if (!k || !r) return;
    const fa = T.toFasta(r.names.map((n, i) => ({ name: n, seq: r.rows[i] }))), phy = T.toPhylip(r.names, r.rows), svg = r.tree ? treeSvgNow() : '', S = (t, ty) => new Blob([t], { type: ty });
    if (k === 'clear') { R.aln = null; renderAln(); }
    if (k === 'fasta') A.saveBlob(S(fa, 'text/plain'), 'alignment.fasta');
    if (k === 'phy') A.saveBlob(S(phy, 'text/plain'), 'alignment.phy');
    if (k === 'nwk') A.saveBlob(S(r.tree.newick + '\n', 'text/plain'), 'tree.nwk');
    if (k === 'svg') A.saveBlob(S(svg, 'image/svg+xml'), 'tree.svg');
    if (k === 'png') svgToPng(svg, 'tree.png');
    if (k === 'dist') A.saveBlob(S(distCsv(r), 'text/csv'), 'distances.csv');
    if (k === 'rep') A.saveBlob(S(alnReport(r, svg), 'text/html'), 'alignment_report.html');
    if (k === 'zip') { const f = { 'alignment.fasta': A.enc(fa), 'alignment.phy': A.enc(phy), 'report.html': A.enc(alnReport(r, svg)) }; if (r.tree) { f['tree.nwk'] = A.enc(r.tree.newick + '\n'); f['tree.svg'] = A.enc(svg); f['distances.csv'] = A.enc(distCsv(r)); } A.saveBlob(A.makeZip(f), 'alignment_results.zip'); }
  });
  window.addEventListener('resize', drawAlnNow); if (window.matchMedia) window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', drawAlnNow);
}

/* ---------- clearing ---------- */
function expire() {
  const t = A.nowSec(), n = P.items.length; P.items = P.items.filter(i => i.expires > t);
  if (P.items.length !== n) { renderPool(); toast(`${plural(n - P.items.length, 'sequence')} cleared because 24 hours passed.`, 'warn'); }
  if (R.cons && R.cons.expires <= t) { R.cons = null; renderConsensus(); }
  if (R.aln && R.aln.expires <= t) { R.aln = null; renderAln(); }
}
window.SeqApp = { expire, hasData: () => P.items.length > 0 || !!R.cons || !!R.aln, setTab, __state: { P, R } };
wireTabs(); wirePool(); wireConsensus(); wireAlign(); renderPool(); setInterval(expire, 30000);
})();
