/* Sanger Automator (standalone): the page. Everything runs in this tab; this file makes no network requests. */
(() => {
'use strict';
const $ = (s, r = document) => r.querySelector(s);
const $$ = (s, r = document) => Array.from(r.querySelectorAll(s));
const esc = s => String(s ?? '').replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const RETENTION = 24 * 3600;                       // seconds a result stays in memory
const S = { files: [], rows: [], ignored: [], samples: [], sel: null, rowId: 1, sid: 1, busy: false, trace: null, ids: new Map() };

function toast(msg, kind) { const el = document.createElement('div'); el.className = 'notice ' + (kind || ''); el.textContent = msg; const box = $('#toast'); box.appendChild(el); while (box.children.length > 3) box.firstChild.remove(); setTimeout(() => el.remove(), 7000); }
const nowSec = () => Date.now() / 1000;
function fmtLeft(t) { const s = t - nowSec(); if (s <= 0) return 'clearing now'; const m = Math.floor(s / 60), h = Math.floor(m / 60); return h >= 1 ? `${h} h ${String(m % 60).padStart(2, '0')} m` : (m >= 1 ? `${m} m` : 'under 1 m'); }
const fmtClock = ts => new Date(ts * 1000).toLocaleTimeString([], { hour: '2-digit', minute: '2-digit' });
const fmtPct = v => (v == null || v === '' || isNaN(Number(v))) ? 'n/a' : `${(+Number(v).toFixed(1))}%`;
const QC = { PASS: ['Pass', 'good'], REVIEW: ['Check', 'warn'], UNVERIFIED: ['Unverified', 'warn'], FAIL: ['Fail', 'bad'], NOT_ASSESSED: ['Not assessed', ''] };
const qcPill = q => { const [t, c] = QC[q] || [q || 'n/a', 'warn']; return `<span class="pill ${c}">${esc(t)}</span>`; };

function show(view) {
  ['Start', 'Stage', 'Results'].forEach(v => { $('#view' + v).hidden = v !== view; });
  const has = S.samples.length || (window.SeqApp && window.SeqApp.hasData());
  $('#topNote').innerHTML = has
    ? '<strong>Results are in this tab only.</strong> Closing the tab clears them, and each is cleared after 24 hours.'
    : '<strong>Your files stay in this tab.</strong> The only thing that can leave is an accession number you ask NCBI to fetch.';
}

/* ---------- decorative trace ---------- */
function drawTraceBg() {
  const svg = $('#traceBg'), ns = 'http://www.w3.org/2000/svg', W = 1200, H = 240, cols = ['#1b8a3c', '#1f5fbf', '#6b7780', '#d1342f'];
  let seed = 7; const rnd = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
  const peaks = []; for (let x = 20; x < W; x += 24 + rnd() * 10) peaks.push({ x, ch: Math.floor(rnd() * 4), h: 0.35 + rnd() * 0.6 });
  cols.forEach((c, ci) => {
    let d = ''; for (let x = 0; x <= W; x += 4) { let y = 0; peaks.forEach(p => { const dx = (x - p.x) / 7; y += (p.ch === ci ? 1 : 0.06) * p.h * Math.exp(-dx * dx); }); d += (x ? 'L' : 'M') + x + ' ' + (H - 14 - Math.min(y, 1) * (H - 40)).toFixed(1) + ' '; }
    const p = document.createElementNS(ns, 'path'); p.setAttribute('d', d); p.setAttribute('fill', 'none'); p.setAttribute('stroke', c); p.setAttribute('stroke-width', '1.6'); p.setAttribute('vector-effect', 'non-scaling-stroke'); svg.appendChild(p);
  });
}

/* ---------- choosing files and checking pairs ---------- */
const AB1RE = /\.(ab1|abi)$/i;
function addFiles(list) {
  const incoming = Array.from(list || []); if (!incoming.length) return;
  const seen = new Set(S.files.map(f => f.name + '|' + f.size + '|' + f.lastModified));
  incoming.forEach(f => { const k = f.name + '|' + f.size + '|' + f.lastModified; if (!seen.has(k)) { seen.add(k); S.files.push(f); } });
  regroup();
}
function regroup() {
  const kept = S.rows.filter(r => r.touched), used = new Set(); kept.forEach(r => [r.forward, r.reverse, r.fasta].forEach(f => f && used.add(f)));
  const g = Pairing.group(S.files.filter(f => !used.has(f)));
  S.rows = kept.concat(g.samples.map(s => ({ id: S.rowId++, name: s.name, forward: s.forward || s.single || null, reverse: s.reverse || null, fasta: s.fasta || null, note: s.note || '', assumed: !!s.assumed, touched: false, state: '', error: '' })));
  S.ignored = S.ignored.concat(g.ignored).filter((v, i, a) => a.indexOf(v) === i);
  renderStage(); show('Stage');
}
function ab1Options(sel) {
  const o = ['<option value="-1">None</option>']; S.files.forEach((f, i) => { if (AB1RE.test(f.name)) o.push(`<option value="${i}" ${sel === f ? 'selected' : ''}>${esc(f.name)}</option>`); }); return o.join('');
}
const rowKind = r => r.fasta ? 'FASTA file' : (r.forward && r.reverse) ? 'Forward and reverse reads, merged into a consensus' : (r.forward || r.reverse) ? 'Single read, no consensus' : 'No file chosen';
function duplicates() { const c = new Map(); S.rows.forEach(r => [r.forward, r.reverse, r.fasta].forEach(f => f && c.set(f, (c.get(f) || 0) + 1))); return c; }
function renderStage() {
  const dup = duplicates(), n = S.rows.length;
  $('#stageSub').textContent = `${S.files.length} file${S.files.length === 1 ? '' : 's'} in ${n} sample${n === 1 ? '' : 's'}.`;
  $('#stageNotice').innerHTML = S.ignored.length ? `<p class="notice warn">Skipped ${S.ignored.length} file${S.ignored.length === 1 ? '' : 's'} that are not AB1 or FASTA: ${esc(S.ignored.slice(0, 5).join(', '))}${S.ignored.length > 5 ? '…' : ''}</p>` : '';
  $('#pairs').innerHTML = S.rows.map(r => {
    const dupl = [r.forward, r.reverse, r.fasta].some(f => f && dup.get(f) > 1);
    const body = r.fasta ? `<div class="field"><span>File</span><div class="mono small">${esc(r.fasta.name)}</div></div><div></div>`
      : `<label>Forward read<select data-role="forward" data-id="${r.id}">${ab1Options(r.forward)}</select></label><label>Reverse read<select data-role="reverse" data-id="${r.id}">${ab1Options(r.reverse)}</select></label>`;
    const note = dupl ? 'A file is used in more than one sample. Each file can be used once.' : (r.error || r.note || rowKind(r));
    return `<div class="pair ${dupl || r.error ? 'bad' : ''}"><label class="nm">Sample name<input data-role="name" data-id="${r.id}" value="${esc(r.name)}" maxlength="80" autocomplete="off"></label>${body}
      <button class="btn small" type="button" data-remove="${r.id}" aria-label="Remove sample ${esc(r.name)}">Remove</button>
      <p class="kind ${(dupl || r.error || r.assumed || (r.note && !r.fasta)) ? 'warn' : ''}">${esc(note)}</p>${r.state === 'working' ? '<progress aria-label="Analysing"></progress>' : ''}</div>`;
  }).join('');
  $('#stageGo').disabled = S.busy || !n;
}
function validateRows() {
  const dup = duplicates(); let bad = 0;
  S.rows.forEach(r => { r.error = ''; if (!r.fasta && !r.forward && !r.reverse) r.error = 'Choose at least one AB1 file for this sample.'; else if (![r.name].join('').trim()) r.error = 'Give this sample a name.'; else if ([r.forward, r.reverse, r.fasta].some(f => f && dup.get(f) > 1)) r.error = 'A file is used in more than one sample.'; if (r.error) bad++; });
  return bad;
}

/* ---------- analysing ---------- */
const readBuf = f => f.arrayBuffer();
const tick = () => new Promise(r => setTimeout(r, 0));
function uniqueName(name) { const taken = new Set(S.samples.map(s => s.name)); let n = Pairing.cleanName(name), b = n, i = 2; while (taken.has(n)) n = `${b} (${i++})`; return n; }
async function analyseRow(r, o) {
  let out;
  if (r.fasta) out = SangerCore.analyseFasta(await r.fasta.text());
  else {
    const f = r.forward || r.reverse, rv = r.forward && r.reverse ? r.reverse : null, parse = async (file, label) => { try { return SangerCore.parseAbif(await readBuf(file)); } catch (e) { throw new Error(`${label} "${file.name}": ${e.message}`); } };
    const a = await parse(f, rv ? 'Forward file' : 'File'); await tick();
    out = rv ? SangerCore.analysePair(a, await parse(rv, 'Reverse file'), o) : SangerCore.analyseSingle(a, o);
  }
  const t = nowSec();
  return Object.assign(out, { sid: 's' + S.sid++, name: uniqueName(r.name.trim()), created: t, expires: t + RETENTION, params: o, files: [r.forward, r.reverse, r.fasta].filter(Boolean).map(f => f.name) });
}
async function analyseAll() {
  if (S.busy) return;
  if (validateRows()) { renderStage(); toast('Fix the highlighted samples first.', 'warn'); return; }
  S.busy = true; $('#stageGo').disabled = true;
  const num = (id, d, lo, hi) => { const v = parseFloat($(id).value); return isNaN(v) ? d : Math.max(lo, Math.min(hi, v)); };
  const o = { trimStart: num('#setTrimStart', 25, 0, 200), trimEnd: num('#setTrimEnd', 25, 0, 200), minIdentity: num('#setIdent', 70, 50, 100), minOverlap: num('#setOverlap', 20, 10, 500), iupacTies: $('#setIupac').checked };
  let ok = 0; const failed = [];
  for (const r of S.rows.slice()) {
    r.state = 'working'; r.error = ''; renderStage(); await tick();
    try { S.samples.push(await analyseRow(r, o)); r.done = true; ok++; } catch (e) { r.error = e.message; failed.push(r); }
    r.state = '';
  }
  S.busy = false;
  S.rows = S.rows.filter(r => !r.done); S.files = S.files.filter(f => S.rows.some(r => r.forward === f || r.reverse === f || r.fasta === f));
  renderRows();
  if (!S.rows.length) { S.files = []; S.ignored = []; show('Results'); toast(`${ok} sample${ok === 1 ? '' : 's'} analysed.`, 'good'); }
  else { renderStage(); show('Stage'); toast(`${ok} analysed, ${S.rows.length} could not be read. See the notes on each sample.`, 'warn'); }
}


/* ---------- the steps behind each result, itemised from the numbers the analysis actually recorded ---------- */
function stepsFor(s) {
  const steps = [], P = s.params || {}, plural = (n, w) => `${n} ${w}${n === 1 ? '' : 's'}`;
  const add = (title, status, lines) => steps.push({ title, status, lines: lines.filter(Boolean) });
  const rname = k => s.kind === 'AB1_PAIR' ? (k === 'forward' ? 'Forward' : 'Reverse') : 'The';
  if (s.kind === 'FASTA') {
    const f = s.fastaInfo || {};
    add('Read the FASTA file', 'done', [`File: ${s.files[0] || ''}.`, `${plural(f.records || 0, 'record')} found${f.name ? `; the first is "${f.name}"` : ''}.`, f.records > 1 ? 'Only the first record is analysed.' : '']);
    add('Check the characters', f.invalid ? 'fail' : 'done', [f.invalid ? `${plural(f.invalid, 'character')} are not DNA codes (A, C, G, T or the ambiguity letters), so the sequence was rejected.` : `All ${f.length} characters are valid DNA codes.`]);
    add('Quality grading', 'skip', ['A FASTA file carries no quality scores or traces, so it is not graded. The sequence is used as given.']);
    return steps;
  }
  const keys = Object.keys(s.reads), names = s.kind === 'AB1_PAIR' ? { forward: s.files[0], reverse: s.files[1] } : { forward: s.files[0] };
  add('Read the AB1 files', 'done', keys.map(k => { const r = s.reads[k]; return `${rname(k)} read${s.kind === 'AB1_PAIR' ? '' : ''} (${names[k]}): ${plural(r.bases.length, 'base')} called, ${r.traces ? `trace of ${r.traceLength} points per channel, dye order ${r.order}` : 'no trace data in the file'}.`; }));
  add('Trim low-quality ends', keys.every(k => s.regions[k].tooShort) ? 'fail' : 'done', [keys.some(k => s.regions[k].noQual) ? 'This file has no quality scores, so only the fixed trims below could be applied.' : null, `Rule: slide a ${(s.regions.forward || {}).win || 10}-base window in from each end until its mean quality is at least Q${(s.regions.forward || {}).minQ || 20}, then step in to the first base that is itself at least that good. After that, the fixed trims (${P.trimStart} from the start, ${P.trimEnd} from the end) are applied if they cut further.`]
    .concat(keys.map(k => { const g = s.regions[k], t = s.stats[k]; if (g.noQual) return `${rname(k)} read: no quality scores. Kept ${g.e - g.s} of ${g.n} bases (positions ${g.s + 1} to ${g.e}).`; if (g.tooShort) return `${rname(k)} read: no stretch of 30 or more bases passed, so this read is not used.`;
      const extraS = g.s - g.qs, extraE = g.qe - g.e;
      return `${rname(k)} read: quality trimming removed ${g.qualStart} from the start and ${g.qualEnd} from the end${extraS > 0 || extraE > 0 ? `; the fixed trims removed a further ${extraS} and ${extraE}` : ''}. Kept ${g.e - g.s} of ${g.n} bases (positions ${g.s + 1} to ${g.e}), mean quality Q${t.meanQ}, ${fmtPct(t.q20)} at Q20 or better.`; })));
  if (s.kind === 'AB1_PAIR') {
    const mi = s.mergeInfo, usable = keys.filter(k => !s.regions[k].tooShort).length === 2;
    if (!usable) { add('Merge forward and reverse', 'skip', ['Only one read had a usable stretch, so there is nothing to merge.']); }
    else {
      add('Reverse-complement the reverse read', s.reverseAsGiven ? 'warn' : 'done', s.reverseAsGiven ? ['Reverse-complementing the reverse read gave no usable overlap, but the read matched the forward read as it was given. It looks like it was already reverse-complemented, so it was used as it is.'] : [`The reverse read's ${s.regions.reverse.e - s.regions.reverse.s} kept bases were reverse-complemented (and their quality scores reversed) so that both reads run in the same direction.`]);
      add('Find the overlap', mi.ok ? 'done' : 'warn', [`Method: overlap alignment that lets either read start or end freely (match +${mi.scoring.match}, mismatch ${mi.scoring.mismatch}, gap ${mi.scoring.gap}).`,
        `Best overlap: ${mi.overlap} columns, forward bases ${mi.aStart} to ${mi.aEnd} of ${mi.n} against reverse bases ${mi.bStart} to ${mi.bEnd} of ${mi.m} (counting within the trimmed reads).`,
        `Agreement: ${mi.matches} of ${mi.overlap} columns identical = ${mi.identity}%${mi.gapCols ? `, with ${plural(mi.gapCols, 'insertion/deletion column')}` : ''}.`,
        mi.ok ? `Merged: at least ${mi.minOverlap} columns and at least ${mi.minIdentity}% agreement were needed.` : `Not merged: at least ${mi.minOverlap} columns and ${mi.minIdentity}% agreement were needed.`]);
    }
    if (usable && mi.ok) {
      const c = s.consensus, same = mi.overlap - mi.gapCols - c.mismatches;
      add('Decide each base in the overlap', 'done', [`${same} columns had the same base in both reads and were kept as they are.`,
        `${plural(c.mismatches, 'column')} disagreed: ${c.byQual} settled in favour of the read whose base quality was at least 5 points higher, and ${c.ambiguousN} ${mi.iupacTies ? 'written as an ambiguity code (R, Y, S, W, K or M)' : 'left as N'} because the qualities were too close to call.`,
        `${plural(mi.gapCols, 'column')} had a base in one read only; ${c.gapKept} kept (quality Q20 or better) and ${c.gapDropped} dropped.`,
        c.audit.length ? 'The disagreements are listed below, with both qualities.' : '']);
      const p = c.parts;
      add('Build the consensus', 'done', [`${p.prefix} bases from the ${p.prefixFrom} read alone + ${p.overlap} bases from the overlap + ${p.suffix} bases from the ${p.suffixFrom} read alone = ${s.sequence.length} bp.`]);
    } else if (s.sequence) add('Choose a provisional sequence', 'warn', [`No consensus was built. The longer usable read (${s.source.replace(' (provisional)', '')}) is offered instead, reverse-complemented if it is the reverse read. Treat it as provisional.`]);
  }
  const mixedLine = keys.map(k => s.reads[k].traces ? `${rname(k)} read: ${s.mixedBy[k]}` : null).filter(Boolean);
  add('Look for overlapping peaks', mixedLine.length ? 'done' : 'skip', mixedLine.length ? [`Counted the kept positions where a second peak is more than half as tall as the called peak (and the called peak is taller than 50). ${mixedLine.join('; ')}.`, 'These are flagged for your review. This page does not change a base because of them.'] : ['The file has no trace data, so this check was skipped.']);
  const g = s.qc, why = [];
  if (s.kind === 'AB1_PAIR' && s.consensus) {
    why.push('Rule: Pass needs forward/reverse agreement of at least 95% and no more than 1% of the consensus left as N. Below 95% agreement is Unverified.');
    why.push(`Result: agreement ${s.consensus.identity}%, ${s.consensus.ambiguousN} N (${(100 * s.consensus.ambiguousN / Math.max(1, s.sequence.length)).toFixed(1)}%).`);
  } else if (s.kind === 'AB1_PAIR') why.push('No consensus was built, so the best this can be is Check (provisional single read).');
  else { why.push('Rule: Pass needs at least 300 usable bases and mean quality of at least Q25; fewer than 30 usable bases is a Fail.'); const t = s.stats.forward; why.push(`Result: ${t.usable} usable bases, mean quality Q${t.meanQ}.`); }
  add('Grade the result', g === 'FAIL' ? 'fail' : g === 'PASS' ? 'done' : 'warn', why.concat([`Outcome: ${(QC[g] || [g])[0]}.`]));
  return steps;
}
const STEP_STATUS = { done: ['Done', 'good'], warn: ['Check', 'warn'], skip: ['Not applicable', ''], fail: ['Failed', 'bad'] };
function stepsHtml(s) { return stepsListHtml(stepsFor(s)); }
function stepsListHtml(steps) {
  return `<ol class="steps">${steps.map(st => `<li class="${st.status}"><div class="step-head"><strong>${esc(st.title)}</strong> <span class="pill ${STEP_STATUS[st.status][1]}">${STEP_STATUS[st.status][0]}</span></div><ul>${st.lines.filter(Boolean).map(l => `<li>${esc(l)}</li>`).join('')}</ul></li>`).join('')}</ol>`;
}

/* ---------- results ---------- */
function renderRows() {
  $('#resSub').textContent = `${S.samples.length} sample${S.samples.length === 1 ? '' : 's'}. Each is cleared from this tab 24 hours after analysis.`;
  $('#rows').innerHTML = S.samples.map(s => `<tr class="row ${S.sel === s.sid ? 'sel' : ''}" data-sid="${s.sid}">
    <td><button class="name" type="button" data-open="${s.sid}">${esc(s.name)}</button>${s.warnings.length ? `<br><span class="small muted">${esc(s.warnings[0])}</span>` : ''}</td>
    <td>${qcPill(s.qc)}</td><td>${s.sequence.length ? `${s.sequence.length} bp<br><span class="small muted">${esc(s.source)}</span>` : 'n/a'}</td>
    <td>${s.consensus ? fmtPct(s.consensus.identity) : 'n/a'}</td><td><span data-left="${s.expires}">${fmtLeft(s.expires)}</span></td></tr>`).join('');
  const sel = S.samples.find(s => s.sid === S.sel); if (!sel) { S.sel = null; closeDetail(); }
}
function closeDetail() { $('#detail').hidden = true; $('#layout').classList.remove('has-detail'); $('#detail').innerHTML = ''; S.trace = null; }
function seqHtml(seq) {
  let out = '';
  for (let i = 0; i < seq.length; i += 50) { const blocks = seq.slice(i, i + 50).match(/.{1,10}/g).map(b => Array.from(b).map(ch => `<span class="b${'ACGT'.includes(ch) ? ch : 'N'}">${esc(ch)}</span>`).join('')); out += `<div class="ln"><span class="pos">${i + 1}</span><span>${blocks.join(' ')}</span></div>`; }
  return out;
}
function openSample(sid) {
  S.sel = sid; renderRows(); const s = S.samples.find(x => x.sid === sid); if (!s) return;
  const el = $('#detail'); el.hidden = false; $('#layout').classList.add('has-detail');
  const hasTrace = s.kind !== 'FASTA' && Object.values(s.reads).some(r => r.traces), c = s.consensus, nCall = Object.keys(s.reads);
  const statRows = Object.keys(s.stats).map(k => { const t = s.stats[k]; return `<tr><th scope="row">${s.kind === 'AB1_PAIR' ? (k === 'forward' ? 'Forward' : 'Reverse') + ' read' : 'Read'}</th><td>${t.length}</td><td>${t.usable}</td><td>${t.meanQ}</td><td>${fmtPct(t.q20)}</td><td>${fmtPct(t.q30)}</td></tr>`; }).join('');
  const blast = s.sequence ? `https://blast.ncbi.nlm.nih.gov/Blast.cgi?PROGRAM=blastn&PAGE_TYPE=BlastSearch&LINK_LOC=blasthome&QUERY=${encodeURIComponent(s.sequence)}` : '';
  el.innerHTML = `<div class="panel stack">
    <div class="panel-head"><h3>${esc(s.name)}</h3>${qcPill(s.qc)}</div>
    <p class="muted small">Cleared from this tab in <span data-left="${s.expires}">${fmtLeft(s.expires)}</span>. Download what you need before then.</p>
    ${s.warnings.map(w => `<p class="notice warn">${esc(w)}</p>`).join('')}
    <div class="cards"><div class="card"><span>Sequence</span><strong>${s.sequence.length ? s.sequence.length + ' bp' : 'n/a'}</strong></div><div class="card"><span>Source</span><strong>${esc(s.source || 'n/a')}</strong></div>
    ${c ? `<div class="card"><span>Forward/reverse agreement</span><strong>${fmtPct(c.identity)}</strong></div><div class="card"><span>Overlap</span><strong>${c.overlap} bp</strong></div><div class="card"><span>Disagreements fixed</span><strong>${c.mismatches - c.ambiguousN}</strong></div><div class="card"><span>Unresolved (N)</span><strong>${c.ambiguousN}</strong></div>` : ''}
    ${s.kind !== 'FASTA' ? `<div class="card"><span>Positions with a strong second peak</span><strong>${s.mixed}</strong></div>` : ''}</div>
    ${s.sequence ? `<div><div class="panel-head"><h3>Sequence</h3><div class="row-actions"><button class="btn small" type="button" id="copySeq">Copy</button><button class="btn small" type="button" id="dlSeq">Download FASTA</button></div></div><div class="seq" tabindex="0" aria-label="Sequence">${seqHtml(s.sequence)}</div></div>` : '<p class="notice warn">No sequence could be produced from these files.</p>'}
    ${hasTrace ? `<div><div class="panel-head"><h3>Chromatogram</h3><span class="legend small" aria-hidden="true"><span class="bA">A</span><span class="bC">C</span><span class="bG">G</span><span class="bT">T</span></span></div>
      <div class="trace-tools">${nCall.length > 1 ? '<label>Read <select id="traceRead"><option value="forward">Forward</option><option value="reverse">Reverse</option></select></label>' : ''}<label class="sr-only" for="traceScroll">Scroll along the trace</label><input type="range" id="traceScroll" min="0" max="0" value="0"></div>
      <canvas id="trace" role="img" aria-label="Chromatogram of the selected read"></canvas><p class="muted small" id="traceMsg"></p></div>` : (s.kind !== 'FASTA' ? '<p class="notice warn">This file has no trace data to draw.</p>' : '')}
    ${statRows ? `<div class="table-wrap"><table class="sub-table"><thead><tr><th></th><th>Bases</th><th>Kept after trimming</th><th>Mean quality</th><th>Q20</th><th>Q30</th></tr></thead><tbody>${statRows}</tbody></table></div>` : ''}
    ${c && c.audit.length ? `<details class="more"><summary>Positions where the reads disagreed (${c.audit.length})</summary><div class="table-wrap"><table class="sub-table"><thead><tr><th>Position</th><th>Forward</th><th>Reverse</th><th>Chosen</th></tr></thead><tbody>${c.audit.slice(0, 60).map(a => `<tr><td>${a.position}</td><td>${esc(a.forward)} <span class="muted">Q${a.forwardQ}</span></td><td>${esc(a.reverse)} <span class="muted">Q${a.reverseQ}</span></td><td><b>${esc(a.chosen)}</b></td></tr>`).join('')}</tbody></table></div></details>` : ''}
    <div><div class="panel-head"><h3>How this result was made</h3></div>${stepsHtml(s)}</div>
    ${blast ? `<div><div class="panel-head"><h3>Identify it</h3></div><p class="muted">This page cannot run BLAST. The link opens NCBI BLAST with this sequence filled in. <strong>Clicking it sends the sequence to NCBI.</strong></p><div class="row-actions"><a class="btn" href="${blast}" target="_blank" rel="noopener noreferrer">Open NCBI BLAST with this sequence</a></div></div>` : ''}
    <details class="more"><summary>Technical details</summary><div class="small mono stack"><p>Trim ${s.params.trimStart} / ${s.params.trimEnd} bases plus low-quality ends (10-base window, mean Q20). Minimum merge agreement ${s.params.minIdentity}%; minimum overlap ${s.params.minOverlap ?? 20} columns; ties ${s.params.iupacTies ? 'written as ambiguity codes' : 'written as N'}.</p><p>Files: ${esc(s.files.join(', '))}</p></div></details>
    <div class="row-actions"><button class="btn danger small" type="button" id="delOne">Clear this sample now</button></div></div>`;
  if (hasTrace) { S.trace = { sample: s, read: s.reads.forward && s.reads.forward.traces ? 'forward' : 'reverse' }; if ($('#traceRead')) $('#traceRead').value = S.trace.read; setupTrace(); }
  if (window.matchMedia('(max-width: 1099px)').matches) el.scrollIntoView({ behavior: 'smooth', block: 'start' });
}

/* ---------- chromatogram ---------- */
const TW = 90;
function setupTrace() {
  const t = S.trace, rd = t.sample.reads[t.read], msg = $('#traceMsg'), sc = $('#traceScroll');
  if (!rd || !rd.traces) { msg.textContent = 'No trace data for this read.'; const cv = $('#trace'); cv.getContext('2d').clearRect(0, 0, cv.width, cv.height); return; }
  const reg = t.sample.regions[t.read]; sc.max = Math.max(0, rd.ploc.length - TW); sc.value = String(reg.s);
  msg.textContent = 'Letters are the base calls; faint letters have a low quality score. Grey shading is trimmed off.'; drawTrace();
}
function drawTrace() {
  const t = S.trace, cv = $('#trace'); if (!t || !cv) return; const rd = t.sample.reads[t.read]; if (!rd || !rd.traces) return; const reg = t.sample.regions[t.read];
  const css = getComputedStyle(document.documentElement), col = { A: css.getPropertyValue('--bA'), C: css.getPropertyValue('--bC'), G: css.getPropertyValue('--bG'), T: css.getPropertyValue('--bT') };
  const ratio = window.devicePixelRatio || 1, W = Math.max(300, cv.clientWidth), H = 220;
  cv.width = W * ratio; cv.height = H * ratio; const g = cv.getContext('2d'); g.scale(ratio, ratio); g.clearRect(0, 0, W, H);
  const start = +$('#traceScroll').value, end = Math.min(rd.ploc.length, start + TW); if (end <= start) return;
  const x0 = Math.max(0, rd.ploc[start] - 8), x1 = Math.min(rd.traceLength - 1, rd.ploc[end - 1] + 8), span = Math.max(1, x1 - x0);
  let max = 1; ['A', 'C', 'G', 'T'].forEach(b => { for (let i = x0; i <= x1; i++) max = Math.max(max, rd.traces[b][i] || 0); });
  const px = x => (x - x0) / span * W, py = v => H - 8 - (v / max) * (H - 52);
  g.fillStyle = css.getPropertyValue('--sunk'); for (let i = start; i < end; i++) if (i < reg.s || i >= reg.e) { const a = i > 0 ? (rd.ploc[i - 1] + rd.ploc[i]) / 2 : rd.ploc[i] - 6, b = i + 1 < rd.ploc.length ? (rd.ploc[i] + rd.ploc[i + 1]) / 2 : rd.ploc[i] + 6; g.fillRect(px(a), 0, Math.max(1, px(b) - px(a)), H); }
  ['A', 'C', 'G', 'T'].forEach(b => { g.beginPath(); for (let i = x0; i <= x1; i++) { const X = px(i), Y = py(rd.traces[b][i] || 0); i === x0 ? g.moveTo(X, Y) : g.lineTo(X, Y); } g.strokeStyle = col[b]; g.lineWidth = 1.4; g.stroke(); });
  g.font = '600 13px ui-monospace, Menlo, Consolas, monospace'; g.textAlign = 'center';
  for (let i = start; i < end; i++) { g.globalAlpha = rd.qual[i] < 20 ? 0.4 : 1; g.fillStyle = col[rd.bases[i]] || css.getPropertyValue('--warn'); g.fillText(rd.bases[i], px(rd.ploc[i]), 16); }
  g.globalAlpha = 1; g.fillStyle = css.getPropertyValue('--muted'); g.font = '11px system-ui, sans-serif'; g.textAlign = 'left'; g.fillText(`bases ${start + 1} to ${end} of ${rd.ploc.length}`, 4, 32);
}

/* ---------- downloads ---------- */
const enc = s => new TextEncoder().encode(s);
const csvSafe = v => (typeof v === 'string' && /^[=+\-@\t\r]/.test(v)) ? "'" + v : v;
const csvCell = v => { v = csvSafe(v == null ? '' : v); v = String(v); return /[",\n]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; };
const fmtUtc = ts => new Date(ts * 1000).toISOString().slice(0, 16).replace('T', ' ') + ' UTC';
function csvText() {
  const head = ['sample', 'input_type', 'qc_status', 'sequence_source', 'sequence_length', 'fr_agreement_percent', 'overlap_bp', 'disagreements_fixed', 'ambiguous_N', 'strong_second_peak_positions', 'warnings', 'cleared_at'];
  const rows = S.samples.map(s => [s.name, s.kind, s.qc, s.source, s.sequence.length, s.consensus ? s.consensus.identity : '', s.consensus ? s.consensus.overlap : '', s.consensus ? s.consensus.mismatches - s.consensus.ambiguousN : '', s.consensus ? s.consensus.ambiguousN : '', s.mixed, s.warnings.join('; '), fmtUtc(s.expires)]);
  return [head].concat(rows).map(r => r.map(csvCell).join(',')).join('\n') + '\n';
}
function fastaText() { return S.samples.filter(s => s.sequence).map(s => `>${s.name}|${s.source}|qc=${s.qc}${s.low ? '|LOW-IDENTITY/UNVERIFIED' : ''}\n${s.sequence.match(/.{1,80}/g).join('\n')}\n`).join(''); }
function jsonText() {
  return JSON.stringify({ software: 'Sanger Automator (standalone, in-browser)', note: 'Quick-check method; not the validated desktop/server engine.', generated: new Date().toISOString(),
    samples: S.samples.map(s => ({ name: s.name, input_type: s.kind, steps: stepsFor(s), qc_status: s.qc, source: s.source, sequence: s.sequence, warnings: s.warnings, parameters: s.params, files: s.files, stats: s.stats, regions: s.regions, strong_second_peak_positions: s.mixed,
      consensus: s.consensus && { overlap_bp: s.consensus.overlap, identity_percent: s.consensus.identity, mismatches: s.consensus.mismatches, ambiguous_N: s.consensus.ambiguousN, disagreements: s.consensus.audit }, cleared_at: fmtUtc(s.expires) })) }, null, 2);
}
function reportText() {
  const e = v => esc(v == null || v === '' ? 'n/a' : v);
  const body = S.samples.map(s => `<tr>${[s.name, (QC[s.qc] || [s.qc])[0], s.source, s.sequence.length || '', s.consensus ? fmtPct(s.consensus.identity) : '', s.warnings.join('; ')].map(x => `<td>${e(x)}</td>`).join('')}</tr>`).join('');
  return `<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Sanger report</title><style>body{font:15px/1.5 system-ui,sans-serif;max-width:1000px;margin:32px auto;padding:0 20px;color:#14212b}table{border-collapse:collapse;width:100%;font-size:13px}th,td{border:1px solid #cfd8dc;padding:6px 8px;text-align:left;vertical-align:top}th{background:#eef2f5}.note{background:#eef6f6;border-left:4px solid #0a5c63;padding:10px 14px;margin:16px 0}</style></head><body><h1>Sanger report</h1><div class="note">Made in the browser by Sanger Automator (standalone). Quick-check method: it does not resolve overlapping peaks and is not the validated desktop or server engine. Confirm results you rely on.</div><table><thead><tr><th>Sample</th><th>Quality</th><th>Sequence</th><th>Length (bp)</th><th>F/R agreement</th><th>Warnings</th></tr></thead><tbody>${body}</tbody></table>${S.samples.map(s => `<h2>${esc(s.name)}: how this result was made</h2><ol>${stepsFor(s).map(st => `<li><strong>${esc(st.title)}</strong> (${esc(STEP_STATUS[st.status][0])})<ul>${st.lines.filter(Boolean).map(l => `<li>${esc(l)}</li>`).join('')}</ul></li>`).join('')}</ol>`).join('')}</body></html>`;
}
/* store-only zip (no compression needed for these small text files) */
const CRC = (() => { const t = new Uint32Array(256); for (let n = 0; n < 256; n++) { let c = n; for (let k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1; t[n] = c >>> 0; } return t; })();
const crc32 = u => { let c = 0xffffffff; for (let i = 0; i < u.length; i++) c = CRC[(c ^ u[i]) & 255] ^ (c >>> 8); return (c ^ 0xffffffff) >>> 0; };
function makeZip(files) {
  const chunks = [], central = []; let off = 0; const d = new Date(), dt = ((d.getHours() << 11) | (d.getMinutes() << 5) | (d.getSeconds() >> 1)), dd = (((d.getFullYear() - 1980) << 9) | ((d.getMonth() + 1) << 5) | d.getDate());
  Object.keys(files).forEach(name => {
    const nm = enc(name), data = files[name], crc = crc32(data), h = new DataView(new ArrayBuffer(30));
    h.setUint32(0, 0x04034b50, true); h.setUint16(4, 20, true); h.setUint16(6, 0x0800, true); h.setUint16(8, 0, true); h.setUint16(10, dt, true); h.setUint16(12, dd, true); h.setUint32(14, crc, true); h.setUint32(18, data.length, true); h.setUint32(22, data.length, true); h.setUint16(26, nm.length, true);
    chunks.push(new Uint8Array(h.buffer), nm, data);
    const c = new DataView(new ArrayBuffer(46)); c.setUint32(0, 0x02014b50, true); c.setUint16(4, 20, true); c.setUint16(6, 20, true); c.setUint16(8, 0x0800, true); c.setUint16(12, dt, true); c.setUint16(14, dd, true); c.setUint32(16, crc, true); c.setUint32(20, data.length, true); c.setUint32(24, data.length, true); c.setUint16(28, nm.length, true); c.setUint32(42, off, true);
    central.push(new Uint8Array(c.buffer), nm); off += 30 + nm.length + data.length;
  });
  const csz = central.reduce((a, b) => a + b.length, 0), end = new DataView(new ArrayBuffer(22)); const n = Object.keys(files).length;
  end.setUint32(0, 0x06054b50, true); end.setUint16(8, n, true); end.setUint16(10, n, true); end.setUint32(12, csz, true); end.setUint32(16, off, true);
  return new Blob(chunks.concat(central, [new Uint8Array(end.buffer)]), { type: 'application/zip' });
}
function saveBlob(blob, name) { const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name; document.body.appendChild(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 1000); }
function download(kind) {
  if (!S.samples.length) { toast('There is nothing to download yet.', 'warn'); return; }
  const m = { csv: [csvText, 'sanger_results.csv', 'text/csv'], fasta: [fastaText, 'sanger_sequences.fasta', 'text/plain'], json: [jsonText, 'sanger_results.json', 'application/json'], report: [reportText, 'sanger_report.html', 'text/html'] };
  if (kind === 'zip') { saveBlob(makeZip({ 'results.csv': enc(csvText()), 'sequences.fasta': enc(fastaText()), 'results.json': enc(jsonText()), 'report.html': enc(reportText()) }), 'sanger_results.zip'); return; }
  saveBlob(new Blob([m[kind][0]()], { type: m[kind][2] }), m[kind][1]);
}

/* ---------- clearing ---------- */
function clearAll() { S.samples = []; S.sel = null; closeDetail(); renderRows(); show('Start'); }
function expire() {
  const before = S.samples.length; S.samples = S.samples.filter(s => s.expires > nowSec());
  if (S.samples.length !== before) { renderRows(); toast(`${before - S.samples.length} sample${before - S.samples.length === 1 ? ' was' : 's were'} cleared because 24 hours passed.`, 'warn'); if (!S.samples.length && !$('#viewResults').hidden) show('Start'); else show($('#viewStage').hidden ? 'Results' : 'Stage'); }
  $$('[data-left]').forEach(el => { el.textContent = fmtLeft(+el.dataset.left); });
}

/* ---------- wiring ---------- */
function wire() {
  const drop = $('#drop'), input = $('#fileInput'), choose = () => input.click();
  $('#pick').addEventListener('click', choose); $('#addFiles').addEventListener('click', choose); $('#stageMore').addEventListener('click', choose);
  input.addEventListener('change', () => { addFiles(input.files); input.value = ''; });
  ['dragenter', 'dragover'].forEach(ev => window.addEventListener(ev, e => { e.preventDefault(); drop.classList.add('over'); }));
  ['dragleave', 'drop'].forEach(ev => window.addEventListener(ev, e => { e.preventDefault(); if (ev === 'drop' || !e.relatedTarget) drop.classList.remove('over'); }));
  window.addEventListener('drop', e => { if (!$('#tabTraces').hidden && e.dataTransfer && e.dataTransfer.files.length) addFiles(e.dataTransfer.files); });
  $('#privacyBtn').addEventListener('click', () => $('#privacyDialog').showModal());
  $('#stageCancel').addEventListener('click', () => { S.files = []; S.rows = []; S.ignored = []; show(S.samples.length ? 'Results' : 'Start'); });
  $('#stageGo').addEventListener('click', analyseAll);
  $('#pairs').addEventListener('input', e => { const t = e.target, r = S.rows.find(x => x.id == t.dataset.id); if (r && t.dataset.role === 'name') { r.name = t.value; r.touched = true; } });
  $('#pairs').addEventListener('change', e => { const t = e.target, r = S.rows.find(x => x.id == t.dataset.id); if (r && (t.dataset.role === 'forward' || t.dataset.role === 'reverse')) { r[t.dataset.role] = +t.value >= 0 ? S.files[+t.value] : null; r.touched = true; r.assumed = false; r.note = ''; renderStage(); } });
  $('#pairs').addEventListener('click', e => {
    const b = e.target.closest('[data-remove]'); if (!b) return; const r = S.rows.find(x => x.id == b.dataset.remove); S.rows = S.rows.filter(x => x !== r);
    S.files = S.files.filter(f => ![r.forward, r.reverse, r.fasta].includes(f) || S.rows.some(x => x.forward === f || x.reverse === f || x.fasta === f));
    if (!S.rows.length) { S.files = []; show(S.samples.length ? 'Results' : 'Start'); } else renderStage();
  });
  $('#rows').addEventListener('click', e => { const b = e.target.closest('[data-sid]'); if (b) openSample(b.dataset.sid); });
  $$('[data-export]').forEach(b => b.addEventListener('click', () => download(b.dataset.export)));
  $('#wipe').addEventListener('click', () => { if (confirm('Clear all results from this tab now? Download them first if you need them.')) { clearAll(); toast('Everything was cleared.', 'good'); } });
  $('#detail').addEventListener('click', async e => {
    const s = S.trace ? S.trace.sample : S.samples.find(x => x.sid === S.sel);
    if (e.target.id === 'delOne') { if (confirm('Clear this sample now?')) { S.samples = S.samples.filter(x => x.sid !== S.sel); S.sel = null; closeDetail(); renderRows(); show(S.samples.length ? 'Results' : 'Start'); } }
    if (e.target.id === 'copySeq' && s) { try { await navigator.clipboard.writeText(s.sequence); toast('Sequence copied.', 'good'); } catch (err) { toast('Select the sequence and copy it by hand.', 'warn'); } }
    if (e.target.id === 'dlSeq' && s) saveBlob(new Blob([`>${s.name}|${s.source}\n${s.sequence.match(/.{1,80}/g).join('\n')}\n`], { type: 'text/plain' }), `${s.name}.fasta`);
  });
  $('#detail').addEventListener('change', e => { if (e.target.id === 'traceRead' && S.trace) { S.trace.read = e.target.value; setupTrace(); } });
  $('#detail').addEventListener('input', e => { if (e.target.id === 'traceScroll') drawTrace(); });
  window.addEventListener('resize', drawTrace);
  if (window.matchMedia) window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', drawTrace);
  window.addEventListener('beforeunload', e => { if (S.samples.length || (window.SeqApp && window.SeqApp.hasData())) { e.preventDefault(); e.returnValue = ''; } });
  setInterval(expire, 30000);
}
window.SangerApp = { QC, esc, toast, saveBlob, makeZip, enc, fmtPct, fmtLeft, nowSec, RETENTION, stepsListHtml, STEP_STATUS, samples: () => S.samples, showTraces: () => show(S.samples.length ? 'Results' : (S.rows.length ? 'Stage' : 'Start')) };
window.__sangerState = S;     // for the test page only: lets tests read results
drawTraceBg(); wire(); show('Start');
})();
