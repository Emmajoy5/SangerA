"""Opens the single HTML file from disk (file://) in Chromium with synthetic AB1 files."""
import io, math, random, struct, sys, zipfile, tempfile
from pathlib import Path
from playwright.sync_api import sync_playwright, expect
HERE = Path(__file__).resolve().parent; out = Path(sys.argv[1] if len(sys.argv) > 1 else tempfile.mkdtemp()); out.mkdir(parents=True, exist_ok=True)
random.seed(5)
COMP = str.maketrans('ACGT', 'TGCA'); rc = lambda s: s.translate(COMP)[::-1]

def abif(bases, qual, order='GATC'):
    ploc = [12 * i + 10 for i in range(len(bases))]; n = 12 * len(bases) + 30
    tr = {b: [0] * n for b in 'ACGT'}
    for b, p in zip(bases, ploc):
        for d in range(-6, 7): tr[b][p + d] += int(1000 * math.exp(-((d / 3) ** 2)))
    ents, blobs, off = [], [], 128
    def add(name, num, typ, esz, cnt, data):
        nonlocal off
        ents.append((name, num, typ, esz, cnt, len(data), off, data)); pad = len(data) % 2; blobs.append(data + b'\0' * pad); off += len(data) + pad
    sh = lambda a: b''.join(struct.pack('>h', v) for v in a)
    add(b'PBAS', 2, 2, 1, len(bases), bases.encode()); add(b'PCON', 2, 1, 1, len(qual), bytes(qual)); add(b'PLOC', 2, 4, 2, len(ploc), sh(ploc))
    for i in range(4): add(b'DATA', 9 + i, 4, 2, n, sh(tr[order[i]]))
    add(b'FWO_', 1, 2, 1, 4, order.encode())
    dir_off = off; buf = bytearray(b'ABIF' + struct.pack('>h', 101)) + struct.pack('>4siHHiii', b'tdir', 1, 1023, 28, len(ents), len(ents) * 28, dir_off)[:] + b'\0' * 4
    buf = bytearray(buf[:34]); buf += b'\0' * (128 - len(buf)); [buf.extend(b) for b in blobs]
    for (name, num, typ, esz, cnt, size, o, data) in ents:
        buf += struct.pack('>4siHHii', name, num, typ, esz, cnt, size) + (data.ljust(4, b'\0') if size <= 4 else struct.pack('>i', o)) + b'\0' * 4
    return bytes(buf)
def quals(n, lo=30, hi=40): return [8 if (i < lo or i >= n - hi) else 40 for i in range(n)]
truth = ''.join(random.choice('ACGT') for _ in range(900))
fwd = truth[:600]; rev = rc(truth[350:])
files = [('S1_27F.ab1', abif(fwd, quals(len(fwd)))), ('S1_1492R.ab1', abif(rev, quals(len(rev), 30, 40), 'ACGT')),
         ('S2F.ab1', abif(truth[:500], quals(500))), ('S2R.ab1', abif(rc(truth[100:700]), quals(600))), ('bad_F.ab1', b'this is not an ab1 file at all' * 5), ('notes.pdf', b'x')]
fx = lambda n, d: {'name': n, 'mimeType': 'application/octet-stream', 'buffer': d}
problems = []; ok = lambda c, m: (print(('ok   ' if c else 'FAIL ') + m), c or problems.append(m))
page_url = (HERE / 'sanger_automator_standalone.html').as_uri()
with sync_playwright() as pw:
    br = pw.chromium.launch(); ctx = br.new_context(viewport={'width': 1360, 'height': 900}); page = ctx.new_page(); msgs, reqs = [], []
    page.on('console', lambda m: msgs.append(m.text) if m.type in ('error', 'warning') else None); page.on('pageerror', lambda e: msgs.append('PAGEERROR ' + str(e)))
    page.on('request', lambda r: reqs.append(r.url))
    page.goto(page_url); page.wait_for_selector('#drop'); page.screenshot(path=out / 'a_start.png')
    page.set_input_files('#fileInput', [fx(n, d) for n, d in files]); page.wait_for_selector('#viewStage:not([hidden])')
    ok(page.locator('.pair').count() == 3, f"3 samples from 5 AB1 files ({page.locator('.pair').count()})")
    page.screenshot(path=out / 'b_stage.png'); page.click('#stageGo')
    page.locator('#rows tr').first.wait_for(state='attached', timeout=20000)
    ok(page.locator('#rows tr').count() == 2, f"2 good samples analysed ({page.locator('#rows tr').count()})")
    ok('bad_F' in page.inner_text('#pairs') and 'not an AB1' in page.inner_text('#pairs'), 'unreadable file is reported on its own row and others still ran')
    st = page.evaluate("() => window.__sangerState.samples.map(s => ({name: s.name, seq: s.sequence, qc: s.qc, src: s.source}))")
    s1 = next(s for s in st if s['name'] == 'S1')
    ok(s1['seq'] == truth[30:870] and s1['qc'] == 'PASS', f"S1 consensus equals the true sequence ({len(s1['seq'])} bp, {s1['qc']})")
    s2 = next(s for s in st if s['name'] == 'S2'); ok(len(s2['seq']) > 400 and s2['src'] == 'F/R consensus', f"S2 merged ({len(s2['seq'])} bp)")
    page.screenshot(path=out / 'c_stage_error.png')
    page.click('#stageCancel'); page.wait_for_selector('#viewResults:not([hidden])')
    page.screenshot(path=out / 'd_results.png')
    page.click('button.name >> nth=0'); page.wait_for_selector('#detail:not([hidden])')
    px = page.evaluate("() => { const c=document.querySelector('#trace'), g=c.getContext('2d'), d=g.getImageData(0,0,c.width,c.height).data; let n=0; for(let i=0;i<d.length;i+=4) if(d[i+3]>0) n++; return n; }")
    ok(px > 2000, f'chromatogram drawn ({px} px)'); page.select_option('#traceRead', 'reverse'); page.screenshot(path=out / 'e_detail.png', full_page=True)
    st_txt = page.inner_text('#detail .steps'); n_steps = page.locator('#detail .steps > li').count()
    ok(n_steps == 8, f'8 itemised steps shown for a merged pair ({n_steps})')
    ok(all(k in st_txt for k in ['Read the AB1 files', 'Trim low-quality ends', 'Reverse-complement', 'Find the overlap', 'Decide each base', 'Build the consensus', 'Look for overlapping peaks', 'Grade the result']), 'every step is named')
    ok('170 columns' in st_txt and '= 840 bp' in st_txt and '30 from the start and 40 from the end' in st_txt, 'steps quote the real numbers (overlap 170, 840 bp, trims 30/40)')
    page.locator('#detail .steps').screenshot(path=out / 'g_steps.png')
    ok('blast.ncbi.nlm.nih.gov' in page.get_attribute('a[href*=blast]', 'href') and 'sends the sequence to NCBI' in page.inner_text('#detail'), 'BLAST link is explicit about sending the sequence')
    with page.expect_download() as dl: page.click('[data-export=csv]')
    csv_t = Path(dl.value.path()).read_text(); ok(csv_t.splitlines()[0].startswith('sample,') and 'S1,AB1_PAIR,PASS' in csv_t, 'CSV download')
    with page.expect_download() as dl: page.click('[data-export=zip]')
    z = zipfile.ZipFile(dl.value.path()); ok(sorted(z.namelist()) == ['report.html', 'results.csv', 'results.json', 'sequences.fasta'] and z.testzip() is None, 'zip is valid (CRC checked): ' + ', '.join(z.namelist()))
    rep_t = z.read('report.html').decode(); ok('how this result was made' in rep_t and 'Find the overlap' in rep_t, 'the report includes the steps')
    import json as _j; ok(len(_j.loads(z.read('results.json'))['samples'][0]['steps']) == 8, 'the JSON includes the steps')
    ok(z.read('sequences.fasta').decode().count('>') == 2, 'FASTA has both sequences')
    # privacy guarantees
    res = page.evaluate("async () => { try { await fetch('https://example.com/'); return 'sent'; } catch (e) { return 'blocked'; } }")
    ok(res == 'blocked', f'the page cannot make network requests (fetch {res})')
    ok(all(u.startswith(('file:', 'data:', 'blob:')) for u in reqs), f'no network requests were made: {[u for u in reqs if not u.startswith(("file:", "data:", "blob:"))][:3]}')
    page.once('dialog', lambda d: d.accept()); page.click('#wipe'); page.wait_for_selector('#viewStart:not([hidden])')
    ok(page.evaluate("() => window.__sangerState.samples.length") == 0, 'Clear everything empties memory')
    page.reload(); ok(page.locator('#viewStart').is_visible(), 'reload starts empty (nothing was stored)')
    ok(page.evaluate("() => localStorage.length + sessionStorage.length") == 0, 'nothing written to browser storage')
    m = br.new_context(viewport={'width': 390, 'height': 844}, color_scheme='dark', device_scale_factor=2).new_page(); m.goto(page_url)
    m.set_input_files('#fileInput', [fx(n, d) for n, d in files[:2]]); m.click('#stageGo'); m.locator('#rows tr').first.wait_for(timeout=20000); m.click('button.name >> nth=0'); m.wait_for_selector('#detail:not([hidden])')
    ok(m.evaluate('document.documentElement.scrollWidth') <= 392, 'no horizontal scroll on a phone'); m.screenshot(path=out / 'f_mobile_dark.png', full_page=True)
    bad = [x for x in msgs if 'PAGEERROR' in x or 'Content Security' in x or 'Refused' in x]
    ok(not any('PAGEERROR' in x for x in msgs), f'no script errors: {msgs[:3]}'); print('console:', msgs[:4])
    br.close()
print('\nFAILED: %s' % problems if problems else '\nALL PAGE CHECKS PASSED'); sys.exit(1 if problems else 0)
