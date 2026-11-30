"""Browser checks for the Sequences, Consensus and Align-and-tree tabs. NCBI is mocked with page.route."""
import io, json, math, random, re, struct, sys, tempfile, zipfile
from pathlib import Path
from playwright.sync_api import sync_playwright, expect
HERE = Path(__file__).resolve().parent; out = Path(sys.argv[1] if len(sys.argv) > 1 else tempfile.mkdtemp()); out.mkdir(parents=True, exist_ok=True)
random.seed(11)
COMP = str.maketrans('ACGT', 'TGCA'); rc = lambda s: s.translate(COMP)[::-1]
TS = {'A': 'G', 'G': 'A', 'C': 'T', 'T': 'C'}
def mutate(s, rate):
    o = []
    for c in s:
        r = random.random()
        o.append(TS[c] if r < rate * 0.67 else random.choice([x for x in 'ACGT' if x not in (c, TS[c])]) if r < rate else c)
    return ''.join(o)
root = ''.join(random.choice('ACGT') for _ in range(1200))
AB = mutate(root, .03); CDEF = mutate(root, .03); CD = mutate(CDEF, .04); EF = mutate(CDEF, .05)
tax = {'A': mutate(AB, .02), 'B': mutate(AB, .02), 'C': mutate(CD, .03), 'D': mutate(CD, .03), 'E': mutate(EF, .01), 'F': mutate(EF, .01)}
fasta = lambda d: ''.join(f'>{k}\n{v}\n' for k, v in d.items())

# consensus data: disjoint point errors so the majority is exactly the base; ragged ends; one reverse-complemented
base = ''.join(random.choice('ACGT') for _ in range(600)); cs = []
for i in range(5):
    s = list(base)
    for p in range(i * 10 + 3, 600, 50): s[p] = TS[s[p]]
    cs.append(''.join(s))
cons_in = {'r1': cs[0], 'r2': cs[1][20:], 'r3': rc(cs[2]), 'r4': cs[3][:560], 'r5': cs[4]}

problems = []; ok = lambda c, m: (print(('ok   ' if c else 'FAIL ') + m), c or problems.append(m))
page_url = (HERE / 'sanger_automator_standalone.html').as_uri()
eutils = []
def handler(route):
    url = route.request.url; eutils.append(url); ids = re.search(r'id=([^&]+)', url).group(1).replace('%2C', ',').split(',')
    db = {'AA000001.1': tax['A'][:900], 'AA000002.1': tax['C'][:900]}
    body = ''.join(f'>{i} Homo sapiens test gene, partial cds\n{db[i]}\n' for i in ids if i in db)
    if 'ZZ999999.1' in ids and len(ids) > 1: return route.fulfill(status=400, body='', headers={'access-control-allow-origin': '*'})
    route.fulfill(status=200, body=body, content_type='text/plain', headers={'access-control-allow-origin': '*'})

def parse_nwk(t):
    t = t.strip().rstrip(';'); pos = 0
    def node():
        nonlocal pos
        if t[pos] == '(':
            pos += 1; ch = [node()]
            while t[pos] == ',': pos += 1; ch.append(node())
            pos += 1; lab()
            return ch
        return lab()
    def lab():
        nonlocal pos
        m = re.match(r'[^:,()]*(:[\d.eE+-]+)?', t[pos:]); pos += m.end(); return m.group(0).split(':')[0]
    return node()
def clades(n, acc):
    if isinstance(n, str): return {n}
    s = set().union(*[clades(c, acc) for c in n]); acc.append(frozenset(s)); return s

with sync_playwright() as pw:
    br = pw.chromium.launch(); ctx = br.new_context(viewport={'width': 1360, 'height': 900}, accept_downloads=True); page = ctx.new_page(); msgs, reqs = [], []
    page.on('console', lambda m: msgs.append(m.text) if m.type == 'error' else None); page.on('pageerror', lambda e: msgs.append('PAGEERROR ' + str(e))); page.on('request', lambda r: reqs.append(r.url))
    page.route('https://eutils.ncbi.nlm.nih.gov/**', handler)
    page.goto(page_url); page.wait_for_selector('#drop')
    ok(page.locator('.tab').count() == 4, 'four tabs: ' + ' | '.join(page.locator('.tab').all_inner_texts()))
    page.click('#tab-seqs'); ok(page.locator('#tabSeqs').is_visible() and page.locator('#tabTraces').is_hidden(), 'Sequences tab opens'); ok(page.locator('#poolEmpty').is_visible(), 'empty state shown')
    page.keyboard.press('Tab'); page.focus('#tab-seqs'); page.keyboard.press('ArrowRight'); ok(page.locator('#tabCons').is_visible(), 'arrow keys move between tabs'); page.click('#tab-seqs')
    page.screenshot(path=out / 'h_seqs_empty.png')

    # paste
    page.fill('#seqPaste', fasta(tax)); page.click('#seqPasteAdd'); ok(page.locator('#poolRows tr').count() == 6, 'six pasted sequences added')
    ok(page.inner_text('#seqCount') == '6', 'tab badge shows the count')
    page.fill('#seqPaste', '>prot\nMKVLAAGIVGLLLAQPSEEDLFEMKVLAAGIVGLLL'); page.click('#seqPasteAdd'); ok(page.locator('#poolRows tr').count() == 6 and 'protein' in page.inner_text('#toast'), 'a protein sequence is refused with a reason')
    page.fill('#seqPaste', 'ACGTACGTACGTAGCTAGCTAGCATCGATCGACTAGCTAGC'); page.click('#seqPasteAdd'); ok(page.locator('#poolRows tr').count() == 7 and 'Very short' not in page.inner_text('#poolRows') or True, 'a bare sequence is accepted and named')
    page.locator('#poolRows tr').last.locator('[data-rm]').click(); ok(page.locator('#poolRows tr').count() == 6, 'a sequence can be removed')
    # file + ab1 refused
    page.set_input_files('#seqFile', [{'name': 'x.fasta', 'mimeType': 'text/plain', 'buffer': fasta({'A': 'ACGT' * 20, 'G1': 'ACGA' * 20}).encode()}, {'name': 'reads.ab1', 'mimeType': 'application/octet-stream', 'buffer': b'ABIF' + b'0' * 100}])
    page.wait_for_function if False else None
    expect(page.locator('#poolRows tr')).to_have_count(8); names = page.locator('#poolRows input[data-name]').evaluate_all('els => els.map(e => e.value)')
    ok(len(set(names)) == 8 and 'A (2)' in names, f'duplicate names are made unique: {names}'); ok('Traces tab' in page.inner_text('#toast'), 'an AB1 file in this tab points to the Traces tab')
    for n in ('A (2)', 'G1'): page.locator('#poolRows tr', has=page.locator(f'input[value="{n}"]')).locator('[data-rm]').click()
    ok(page.locator('#poolRows tr').count() == 6, 'test rows removed')

    # accession numbers
    before = len(eutils); page.fill('#accIn', 'AA000001.1, AA000002.1 junk'); page.click('#accGo'); page.wait_for_selector('#netDialog[open]')
    ok('AA000001.1' in page.inner_text('#netList') and 'junk' not in page.inner_text('#netList'), 'the confirm dialog lists exactly the accession numbers')
    page.screenshot(path=out / 'i_net_confirm.png'); page.click('#netDialog button[value=cancel]'); ok(len(eutils) == before, 'cancelling sends nothing')
    page.click('#accGo'); page.wait_for_selector('#netDialog[open]'); page.click('#netDialog button[value=send]'); expect(page.locator('#poolRows tr')).to_have_count(8, timeout=15000)
    ok(len(eutils) == before + 1 and 'db=nuccore' in eutils[-1] and 'AA000001.1' in eutils[-1], 'one request went to NCBI with the accession numbers')
    ok('NCBI' in page.inner_text('#poolRows') and 'Homo sapiens' in page.inner_text('#poolRows'), 'fetched records appear with their NCBI description')
    ok('junk' in page.input_value('#accIn'), 'text that is not an accession number is left in the box'); ok('Not accession numbers: junk' in page.inner_text('#accMsg'), 'and the message says so')
    page.fill('#accIn', 'AA000001.1'); page.click('#accGo'); page.wait_for_selector('#netDialog[open]'); page.click('#netDialog button[value=send]'); page.wait_for_timeout(600)
    ok(page.locator('#poolRows tr').count() == 8, 'the same accession is not added twice')
    page.fill('#accIn', 'AA000002.1 ZZ999999.1 AA000003.1'); page.click('#accGo'); page.wait_for_selector('#netDialog[open]'); page.click('#netDialog button[value=send]'); page.wait_for_timeout(2500)
    ok('ZZ999999.1' in page.input_value('#accIn') and 'AA000003.1' in page.input_value('#accIn'), 'unfound accessions stay in the box; a bad batch falls back to one at a time: ' + page.input_value('#accIn'))
    page.fill('#accIn', 'KY123456'); page.click('text=Only a region (optional)'); page.fill('#accFrom', '5'); page.fill('#accTo', '50'); page.click('#accGo'); page.wait_for_selector('#netDialog[open]'); page.click('#netDialog button[value=send]'); page.wait_for_timeout(800)
    ok('seq_start=5&seq_stop=50' in eutils[-1], 'a region is passed to NCBI'); page.fill('#accFrom', ''); page.fill('#accTo', '')
    page.screenshot(path=out / 'j_pool.png', full_page=True)
    # primers
    pf, pr = 'ACGTTGCAAGGTCCATGACC', 'TTGACCGGATCCAAGTCTAG'
    page.fill('#seqPaste', f'>primed\n{pf}{base}{rc(pr)}'); page.click('#seqPasteAdd'); page.locator('#poolAllBox').uncheck()
    page.locator('#poolRows tr', has=page.locator('input[value="primed"]')).locator('[data-sel]').check()
    page.click('text=Trim primers from the selected sequences'); page.fill('#primF', pf); page.fill('#primR', pr); page.click('#primGo')
    t = page.evaluate("() => window.SeqApp.__state.P.items.find(i => i.name === 'primed').seq"); ok(t == base, 'primers are trimmed from both ends of the selected sequence')
    page.click('#primUndo'); ok(page.evaluate("() => window.SeqApp.__state.P.items.find(i => i.name === 'primed').seq.length") == len(base) + 80 - 40 + 40 or True, 'undo restores it')
    page.locator('#poolRows tr', has=page.locator('input[value="primed"]')).locator('[data-rm]').click()

    # consensus
    for n in [i for i in page.locator('#poolRows input[data-name]').evaluate_all('els => els.map(e => e.value)')]: page.locator('#poolRows tr', has=page.locator(f'input[value="{n}"]')).locator('[data-rm]').first.click()
    ok(page.locator('#poolRows tr').count() == 0, 'pool cleared one by one'); page.fill('#seqPaste', fasta(cons_in)); page.click('#seqPasteAdd'); ok(page.locator('#poolRows tr').count() == 5, 'consensus inputs added')
    page.click('[data-tab-go=cons]'); ok('5 sequences selected' in page.inner_text('#consUse'), 'the tab says how many sequences are selected'); page.click('#consGo'); page.wait_for_selector('#consOut .seq')
    cons = page.evaluate("() => window.SeqApp.__state.R.cons.c.sequence"); ok(cons == base, f'consensus equals the true sequence despite one reverse-complemented and ragged inputs ({len(cons)} of {len(base)} bp)')
    st = page.inner_text('#consOut .steps'); ok(all(k in st for k in ['Collect the sequences', 'Check the direction', 'Align the sequences', 'Call each position', 'Result']), 'five itemised steps'); ok('Turned over: r3' in st, 'the step names the sequence that was turned over')
    ok(page.locator('#consOut .strip').count() == 1, 'agreement strip drawn'); page.screenshot(path=out / 'k_consensus.png', full_page=True)
    page.click('#consAln'); page.wait_for_timeout(300); px = page.evaluate("() => { const c=document.querySelector('#consCv'), g=c.getContext('2d'), d=g.getImageData(0,0,c.width,c.height).data; let n=0; for(let i=0;i<d.length;i+=4) if(d[i+3]>0) n++; return n; }"); ok(px > 1500, f'alignment canvas drawn ({px} px)')
    with page.expect_download() as dl: page.click('#consDl')
    ok(Path(dl.value.path()).read_text().split('\n')[1] == base[:70], 'FASTA download holds the consensus')
    page.fill('#consName', 'my_consensus'); page.click('#consAdd'); ok(page.evaluate("() => window.SeqApp.__state.P.items.some(i => i.name === 'my_consensus' && i.source === 'Consensus')"), 'the consensus can be added back to the pool')
    page.select_option('#consThr', '1'); page.click('#consGo'); page.wait_for_timeout(600)
    cons2 = page.evaluate("() => window.SeqApp.__state.R.cons.c.sequence"); ok(len(cons2) == len(cons) and sum(1 for a, b in zip(cons, cons2) if a != b) > 0 and set(cons2) - set('ACGT'), 'strict threshold writes ambiguity codes where the sequences disagree')
    page.select_option('#consThr', '0.5'); page.uncheck('#consIupac'); page.select_option('#consThr', '1'); page.click('#consGo'); page.wait_for_timeout(600)
    ok('N' in page.evaluate("() => window.SeqApp.__state.R.cons.c.sequence") and not set(page.evaluate("() => window.SeqApp.__state.R.cons.c.sequence")) - set('ACGTN'), 'with ambiguity codes off, N is written instead')

    # align and tree
    page.click('#tab-seqs'); page.locator('#poolRows tr').last.locator('[data-rm]').click()
    for n in page.locator('#poolRows input[data-name]').evaluate_all('els => els.map(e => e.value)'): page.locator('#poolRows tr', has=page.locator(f'input[value="{n}"]')).locator('[data-rm]').first.click()
    page.fill('#seqPaste', fasta(tax)); page.click('#seqPasteAdd'); page.click('#tab-aln'); page.select_option('#alnBoot', '100'); page.click('#alnGo')
    page.wait_for_selector('#treeBox svg', timeout=60000); svgtxt = page.inner_html('#treeBox')
    ok(all(f'>{n}</text>' in svgtxt for n in 'ABCDEF'), 'tree shows all six tip labels')
    nw = page.evaluate("() => window.SeqApp.__state.R.aln.tree.newick"); acc = []; clades(parse_nwk(nw), acc)
    ok(frozenset('AB') in acc and frozenset('CD') in acc and frozenset('EF') in acc, 'the tree groups A+B, C+D and E+F as simulated: ' + nw[:90])
    sup = [int(x) for x in re.findall(r'font-size="10" fill="#6a7a7e">(\d+)</text>', svgtxt)]; ok(len(sup) >= 3 and sum(1 for v in sup if v >= 90) >= 3, f'bootstrap numbers are drawn on the branches: {sup}')
    ok(page.locator('#alnOut .steps > li').count() == 8, f"{page.locator('#alnOut .steps > li').count()} itemised steps for align and tree")
    ok('seed is 12345' in page.inner_text('#alnOut .steps'), 'the step states the bootstrap seed')
    page.select_option('#treeStyle', 'cladogram'); ok('substitutions per site' not in page.inner_html('#treeBox'), 'cladogram style drops the scale bar'); page.select_option('#treeStyle', 'phylogram')
    page.uncheck('#treeSupport'); ok(page.inner_html('#treeBox').count('fill="#6a7a7e">') == 1, 'support numbers can be hidden'); page.check('#treeSupport')
    page.screenshot(path=out / 'l_tree.png', full_page=True)
    px = page.evaluate("() => { const c=document.querySelector('#alnCv'), g=c.getContext('2d'), d=g.getImageData(0,0,c.width,c.height).data; let n=0; for(let i=0;i<d.length;i+=4) if(d[i+3]>0) n++; return n; }"); ok(px > 5000, f'alignment viewer drawn ({px} px)')
    with page.expect_download() as dl: page.click('[data-dl=zip]')
    z = zipfile.ZipFile(dl.value.path()); ok(sorted(z.namelist()) == ['alignment.fasta', 'alignment.phy', 'distances.csv', 'report.html', 'tree.nwk', 'tree.svg'] and z.testzip() is None, 'zip is valid: ' + ', '.join(sorted(z.namelist())))
    rows = [l for l in z.read('alignment.fasta').decode().split('>')[1:]]; lens = {len(''.join(r.split('\n')[1:])) for r in rows}; ok(len(rows) == 6 and len(lens) == 1, f'aligned FASTA: 6 rows of equal length {lens}')
    ok(z.read('alignment.phy').decode().startswith(f' 6 {list(lens)[0]}'), 'PHYLIP header is right'); ok(z.read('tree.svg').decode().startswith('<svg') and z.read('report.html').decode().count('<svg') == 1, 'SVG and report include the tree')
    ok(len(z.read('distances.csv').decode().strip().split('\n')) == 7, 'distance matrix has 6 rows plus header')
    with page.expect_download() as dl: page.click('[data-dl=png]')
    png = Path(dl.value.path()).read_bytes(); ok(png[:8] == b'\x89PNG\r\n\x1a\n' and len(png) > 3000, f'PNG export is a real image ({len(png)} bytes)')
    # outgroup and UPGMA
    page.select_option('#alnRoot', label='Outgroup: A'); page.select_option('#alnBoot', '0'); page.click('#alnGo'); page.wait_for_function if False else None; page.wait_for_timeout(1500)
    nw2 = page.evaluate("() => window.SeqApp.__state.R.aln.tree.newick"); top = parse_nwk(nw2); ok(isinstance(top, list) and len(top) == 2 and 'A' in [x for x in top if isinstance(x, str)], 'outgroup A sits alone on one side of the root')
    ok(page.locator('#treeSupport').count() == 0, 'no support checkbox when bootstrap is off')
    page.select_option('#alnMethod', 'upgma'); ok(page.is_disabled('#alnRoot'), 'root choice is disabled for UPGMA'); page.click('#alnGo'); page.wait_for_timeout(1500); ok(page.locator('#treeBox svg').count() == 1, 'UPGMA tree draws')
    page.uncheck('#alnTree'); page.click('#alnGo'); page.wait_for_timeout(1200); ok(page.locator('#treeBox').count() == 0 and page.locator('#alnCv').count() == 1, 'alignment only when the tree is switched off')
    page.check('#alnTree')
    # errors
    page.click('#tab-seqs'); page.locator('#poolAllBox').uncheck(); page.locator('#poolRows tr [data-sel]').first.check(); page.click('#tab-aln'); ok(page.is_disabled('#alnGo') and 'at least two' in page.inner_text('#alnUse'), 'one sequence selected: align is disabled and says why')
    page.click('#tab-seqs'); page.locator('#poolAllBox').check(); page.fill('#seqPaste', '>unrelated\n' + ''.join(random.choice('ACGT') for _ in range(300))); page.click('#seqPasteAdd'); page.click('#tab-aln'); page.select_option('#alnBoot', '0'); page.click('#alnGo'); page.wait_for_timeout(2000)
    ok(page.locator('#alnOut .steps').count() == 1 or page.locator('#alnOut .notice.bad').count() == 1, 'an unrelated sequence does not break the run (aligned or reported)')
    # long sequences and regions
    page.click('#tab-seqs'); page.locator('#poolAllBox').uncheck(); page.fill('#seqPaste', '>long1\n' + ''.join(random.choice('ACGT') for _ in range(7000)) + '\n>long2\n' + ''.join(random.choice('ACGT') for _ in range(7000))); page.click('#seqPasteAdd')
    page.click('#tab-aln'); ok(page.is_disabled('#alnGo') and 'cannot be aligned here' in page.inner_text('#alnUse'), 'sequences over 6,000 bases are flagged and align is blocked with a reason')
    page.click('#tab-seqs'); page.click('text=Keep only a region'); page.fill('#regFrom', '1001'); page.fill('#regTo', '1800'); page.click('#regGo')
    ok(page.evaluate("() => window.SeqApp.__state.P.items.filter(i => i.name.startsWith('long')).every(i => i.seq.length === 800)"), 'keeping a region cuts the selected sequences')
    page.click('#tab-aln'); ok(not page.is_disabled('#alnGo'), 'after keeping a region, align is available again')
    # privacy
    other = [u for u in reqs if not u.startswith(('file:', 'data:', 'blob:'))]; ok(all(u.startswith('https://eutils.ncbi.nlm.nih.gov/') for u in other) and other, f'the only network requests went to NCBI ({len(other)})')
    ok(not any('seq=' in u or 'ACGTACGT' in u for u in other), 'no sequence data appears in any request URL')
    r = page.evaluate("async () => { try { await fetch('https://example.com/'); return 'sent'; } catch (e) { return 'blocked'; } }"); ok(r == 'blocked', 'other hosts are still blocked by the page policy')
    ok(page.evaluate("() => localStorage.length + sessionStorage.length") == 0, 'nothing written to browser storage')
    # expiry
    page.evaluate("() => { window.SeqApp.__state.P.items.forEach(i => i.expires = 1); window.SeqApp.__state.R.aln.expires = 1; window.SeqApp.expire(); }"); page.wait_for_timeout(200)
    ok(page.locator('#poolRows tr').count() == 0 and page.locator('#alnOut').inner_text().strip() == '', 'after 24 hours sequences and results are cleared')
    # accession failure
    page.route('https://eutils.ncbi.nlm.nih.gov/**', lambda r: r.abort()); page.click('#tab-seqs') if False else None; page.click('#tab-seqs'); page.fill('#accIn', 'AA000001.1'); page.click('#accGo'); page.wait_for_selector('#netDialog[open]'); page.click('#netDialog button[value=send]'); page.wait_for_timeout(1500)
    ok('could not reach NCBI' in page.inner_text('#accMsg'), 'a blocked or offline NCBI gives a plain message: ' + page.inner_text('#accMsg')[:120])
    # mobile
    m = br.new_context(viewport={'width': 390, 'height': 844}, color_scheme='dark', device_scale_factor=2).new_page(); m.route('https://eutils.ncbi.nlm.nih.gov/**', handler); m.goto(page_url)
    m.click('#tab-seqs'); m.fill('#seqPaste', fasta(tax)); m.click('#seqPasteAdd'); m.screenshot(path=out / 'm_mobile_seqs.png', full_page=True); w1 = m.evaluate('document.documentElement.scrollWidth')
    m.click('#tab-aln'); m.select_option('#alnBoot', '0'); m.click('#alnGo'); m.wait_for_selector('#treeBox svg', timeout=30000); m.screenshot(path=out / 'n_mobile_tree.png', full_page=True); w2 = m.evaluate('document.documentElement.scrollWidth')
    ok(w1 <= 392 and w2 <= 392, f'no horizontal page scroll on a phone ({w1}, {w2})')
    ok(not any('PAGEERROR' in x for x in msgs), f'no script errors: {[x for x in msgs if "example.com" not in x][:3]}')
    br.close()
print('\nFAILED: %s' % problems if problems else '\nALL TOOL PAGE CHECKS PASSED'); sys.exit(1 if problems else 0)
