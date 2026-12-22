// The search for the character that explains the gaps of another (bit masks, parser.js) against a plain
// version of the same rule, on random matrices; and its speed on a matrix with thousands of characters.
const P = require('../src/parser.js');
let seed = 7; const rnd = (k) => { seed = (seed * 48271) % 2147483647; return seed % k; };
const make = (n, c, cell) => { let s = `#NEXUS\nbegin data; dimensions ntax=${n} nchar=${c}; format symbols="0123" missing=? gap=-;\nmatrix\n`; for (let i = 0; i < n; i++) { s += `T${i} `; for (let j = 0; j < c; j++) s += cell(i, j); s += '\n'; } return P.parseMatrix(s + ';\nend;'); };
function plain(mx, c, minAgree) {
  const n = mx.taxa.length, nc = mx.nchar, far = (p) => (p < c ? c - p : nc + p - c);
  let gaps = 0, best = null; for (let t = 0; t < n; t++) if (mx.cells[t][c] === '-') gaps++;
  if (gaps >= 2) for (let p = 0; p < nc; p++) {
    if (p === c) continue;
    const tally = new Map(); let all = 0;
    for (let t = 0; t < n; t++) {
      const x = mx.cells[t][c], y = mx.cells[t][p]; if (x === '?' || !Array.isArray(y) || y.length !== 1) continue;
      if (!tally.has(y[0])) tally.set(y[0], [0, 0]); if (x === '-') { tally.get(y[0])[0]++; all++; } else tally.get(y[0])[1]++;
    }
    if (tally.size >= 2) for (const [s, [g, q]] of tally) { const a = g / (all + q); if (g >= 2 && a >= minAgree && (!best || a > best.agree || (a === best.agree && (g > best.explained || (g === best.explained && far(p) < far(best.c)))))) best = { c: p, state: s, agree: a, explained: g }; }
  }
  return { gaps, best };
}
let n = 0, bad = 0, found = 0;
for (let q = 0; q < 1500; q++) {
  const taxa = 4 + rnd(70), chars = 2 + rnd(12);
  const mx = make(taxa, chars, (i, j) => { const u = rnd(10); return u < 1 ? '?' : u < 5 && j % 2 ? '-' : u === 9 ? '(01)' : '012'[rnd(3)]; });
  for (const min of [0.4, 0.75]) for (const r of P.lintInapplicable(mx, { minAgree: min }).chars) { const w = plain(mx, r.c, min); n++; if (w.best) found++; if (w.gaps !== r.gaps || JSON.stringify(w.best) !== JSON.stringify(r.parent)) { if (bad++ < 3) console.log('  FAIL', q, r.c, r.parent, w.best); } }
}
const big = make(86, 4541, (i, j) => (rnd(10) < 3 ? '?' : j % 3 === 1 && rnd(10) < 4 ? '-' : '01'[rnd(2)])), t0 = Date.now();
P.lintInapplicable(big); P.findHierarchy(big, 0.9); const ms = Date.now() - t0;
if (ms > 8000) { bad++; console.log('  FAIL 86 taxa x 4541 characters took', ms, 'ms'); }
console.log(`${n - bad}/${n} characters explained as by the plain rule (${found} have an explanation); 86 x 4541 in ${ms} ms`);
process.exit(bad ? 1 : 0);
