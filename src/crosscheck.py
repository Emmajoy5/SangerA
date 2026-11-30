"""Independent checks of the tree code: NJ must reproduce an additive matrix exactly; UPGMA must match scipy's average linkage."""
import json, random, subprocess, sys
import numpy as np
from scipy.cluster.hierarchy import linkage, cophenet
from scipy.spatial.distance import squareform
random.seed(3); bad = []
ok = lambda c, m: (print(('ok   ' if c else 'FAIL ') + m), c or bad.append(m))
js = r"""
const T = require('/home/claude/standalone/seqtools.js'); const inp = JSON.parse(require('fs').readFileSync(0, 'utf8')); const k = inp.D.length, names = inp.D.map((_, i) => 'L' + i);
function pathD(nodes) { const out = []; for (let s = 0; s < k; s++) { const d = {[s]: 0}, st = [s]; while (st.length) { const u = st.pop(); for (const key of Object.keys(nodes[u].adj)) { const v = +key; if (d[v] === undefined) { d[v] = d[u] + nodes[u].adj[v]; st.push(v); } } } out.push(Array.from({length: k}, (_, j) => d[j])); } return out; }
function coph(t) { const out = Array.from({length: k}, () => new Array(k).fill(0)); (function w(n, h) { })(t, 0);
  const H = n => n.children.length ? Math.max(...n.children.map(c => H(c) + c.length)) : 0;
  (function w(n) { if (!n.children.length) return; for (let a = 0; a < n.children.length; a++) for (let b = a + 1; b < n.children.length; b++) for (const x of T_leaves(n.children[a])) for (const y of T_leaves(n.children[b])) out[x][y] = out[y][x] = 2 * H(n); n.children.forEach(w); })(t); return out; }
const T_leaves = n => n.children.length ? n.children.flatMap(T_leaves) : [n.id];
const res = {};
if (inp.mode === 'nj') { const g = T.njGraph(inp.D, names); res.path = pathD(g.nodes); res.neg = g.negative; } else { res.coph = coph(T.upgma(inp.D, names)); }
console.log(JSON.stringify(res));
"""
import os, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); XC = os.path.join(tempfile.mkdtemp(), 'xc.js'); open(XC, 'w').write(js.replace('/home/claude/standalone', HERE))
def run(mode, D):
    p = subprocess.run(['node', XC], input=json.dumps({'mode': mode, 'D': D}), capture_output=True, text=True, cwd=HERE); 
    if p.returncode: print(p.stderr); sys.exit(1)
    return json.loads(p.stdout)
# 1. textbook additive example (Wikipedia, Neighbor joining)
W = [[0,5,9,9,8],[5,0,10,10,9],[9,10,0,8,7],[9,10,8,0,3],[8,9,7,3,0]]
r = run('nj', W); ok(np.allclose(np.array(r['path'])[:5, :5], W), 'NJ reproduces the textbook 5-taxon matrix exactly')
# 2. random additive matrices from random trees, 6 to 40 taxa
for k in (6, 12, 25, 40):
    # random tree: attach each new leaf to a random existing edge, random lengths
    edges = [(0, 1, random.uniform(.05, .5))]; nxt = k
    for leaf in range(2, k):
        i = random.randrange(len(edges)); a, b, L = edges.pop(i); m = nxt; nxt += 1; x = random.uniform(.1, .9) * L
        edges += [(a, m, x), (m, b, L - x), (m, leaf, random.uniform(.05, .5))]
    adj = {}
    for a, b, L in edges: adj.setdefault(a, {})[b] = L; adj.setdefault(b, {})[a] = L
    def dist(s):
        d = {s: 0}; st = [s]
        while st:
            u = st.pop()
            for v, L in adj[u].items():
                if v not in d: d[v] = d[u] + L; st.append(v)
        return d
    D = [[dist(i)[j] for j in range(k)] for i in range(k)]
    r = run('nj', D); ok(np.allclose(np.array(r['path'])[:k, :k], D, atol=1e-9) and r['neg'] == 0, f'NJ recovers a random additive tree exactly ({k} taxa)')
# 3. UPGMA vs scipy average linkage on random (non-ultrametric) matrices
for k in (5, 10, 30):
    M = np.random.RandomState(k).uniform(.1, 1, (k, k)); M = (M + M.T) / 2; np.fill_diagonal(M, 0)
    r = run('upgma', M.tolist()); mine = np.array(r['coph']); ref = squareform(cophenet(linkage(squareform(M), 'average')))
    ok(np.allclose(mine, ref, atol=1e-9), f'UPGMA matches scipy average linkage ({k} taxa)')
print('\nFAILED: %s' % bad if bad else '\nCROSS-CHECKS PASSED'); sys.exit(1 if bad else 0)
