/* Group uploaded file names into samples: forward + reverse AB1 reads, single reads and FASTA files.
   Pure functions (no DOM), so they can be tested in Node:  node tests/test_pairing.js            */
(function (root) {
  'use strict';
  var AB1 = /\.(ab1|abi)$/i, FASTA = /\.(fa|fasta|fna|fas|txt)$/i;
  var WORD_F = /^(f|fw|fwd|for|forward)$/i, WORD_R = /^(r|rv|rev|reverse)$/i;
  var PRIMER = /^(?:u?\d{1,4}|m13)([fr])$/i;          // 27F, 1492R, U1492R, M13F
  var ITS = /^its([1-5])$/i;
  var SUFFIX = /^(.*\d)([fr])$/i;                      // S1F, Isolate12R (a digit must precede the letter)
  var WELL = /^[A-H]\d{1,2}$/i, JOB = /^\d{6,}$/;      // plate position and order number: may differ between F and R

  function stem(name) { return name.replace(/\.[^.]+$/, ''); }

  /* -> {key, dir: 'F'|'R'|null, tokens} for one AB1 file name */
  function classify(fileName) {
    var tokens = stem(fileName).split(/[\s_.\-()]+/).filter(Boolean), dir = null, m;
    for (var i = tokens.length - 1; i >= 0 && !dir; i--) {
      var t = tokens[i];
      if (WORD_F.test(t)) { dir = 'F'; tokens.splice(i, 1); }
      else if (WORD_R.test(t)) { dir = 'R'; tokens.splice(i, 1); }
      else if ((m = PRIMER.exec(t))) { dir = m[1].toUpperCase(); tokens.splice(i, 1); }
      else if ((m = ITS.exec(t))) { dir = (+m[1] % 2 === 0) ? 'R' : 'F'; tokens.splice(i, 1); }   // ITS1/3/5 forward, ITS2/4 reverse
      else if ((m = SUFFIX.exec(t))) { dir = m[2].toUpperCase(); tokens[i] = m[1]; }
    }
    return { dir: dir, tokens: tokens };
  }

  function natural(a, b) { return a.localeCompare(b, undefined, { numeric: true, sensitivity: 'base' }); }
  function cleanName(s) { return (s || '').replace(/[^A-Za-z0-9 ._()\-]/g, '_').replace(/^[ ._\-]+|[ ._\-]+$/g, '').slice(0, 80) || 'Sample'; }

  /* files: array of objects with a .name. Returns {samples: [...], ignored: [names]}.
     sample = {name, kind: 'PAIR'|'SINGLE'|'FASTA', forward, reverse, single, fasta, note} (file objects) */
  function group(files) {
    var ignored = [], fasta = [], groups = {}, order = [];
    files.forEach(function (f) {
      if (FASTA.test(f.name)) { fasta.push(f); return; }
      if (!AB1.test(f.name)) { ignored.push(f.name); return; }
      var c = classify(f.name), key = c.tokens.join('_');
      if (!groups[key]) { groups[key] = { key: key, tokens: c.tokens, F: [], R: [], U: [] }; order.push(key); }
      groups[key][c.dir === 'F' ? 'F' : c.dir === 'R' ? 'R' : 'U'].push(f);
    });

    /* second pass: forward and reverse reads whose names differ only by plate position / order number */
    function loose(g) { return g.tokens.filter(function (t) { return !WELL.test(t) && !JOB.test(t); }).join('_').toLowerCase(); }
    var keys = order.slice();
    keys.forEach(function (k) {
      var g = groups[k]; if (!g) return;
      if (g.F.length === 1 && !g.R.length && !g.U.length) {
        var mate = keys.filter(function (k2) { var h = groups[k2]; return h && k2 !== k && h.R.length === 1 && !h.F.length && !h.U.length && loose(h) === loose(g) && loose(g) !== ''; });
        if (mate.length === 1) { g.R.push(groups[mate[0]].R[0]); delete groups[mate[0]]; }
      }
    });

    var samples = [];
    Object.keys(groups).forEach(function (k) {
      var g = groups[k], base = cleanName(g.tokens.join('_') || stem((g.F[0] || g.R[0] || g.U[0]).name));
      if (g.F.length === 1 && g.R.length === 1 && !g.U.length) {
        samples.push({ name: base, kind: 'PAIR', forward: g.F[0], reverse: g.R[0], note: '' });
      } else if (!g.F.length && !g.R.length && g.U.length === 2) {
        var u = g.U.slice().sort(function (a, b) { return natural(a.name, b.name); });
        samples.push({ name: base, kind: 'PAIR', forward: u[0], reverse: u[1], note: 'Direction is not in the file names. Check which file is forward and which is reverse.', assumed: true });
      } else {
        var all = [].concat(g.F, g.R, g.U);
        all.forEach(function (f, i) {
          var role = g.F.indexOf(f) >= 0 ? 'forward' : g.R.indexOf(f) >= 0 ? 'reverse' : '';
          var nm = all.length > 1 ? cleanName(stem(f.name)) : base;
          samples.push({ name: nm, kind: 'SINGLE', single: f,
            note: all.length > 1 ? 'Several files share this name, so each is treated as its own sample. Pair them below if they belong together.'
                                 : (role ? 'Only a ' + role + ' read was found, so it is analysed on its own (no consensus).' : 'One read, analysed on its own (no consensus).') });
        });
      }
    });
    fasta.forEach(function (f) { samples.push({ name: cleanName(stem(f.name)), kind: 'FASTA', fasta: f, note: '' }); });
    samples.sort(function (a, b) { return natural(a.name, b.name); });
    return { samples: samples, ignored: ignored };
  }

  var api = { group: group, classify: classify, cleanName: cleanName };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.Pairing = api;
})(typeof window !== 'undefined' ? window : this);
