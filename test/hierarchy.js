// Hierarchical characters (Hopkins & St John 2021). The reference scorer in engine.js against
// brute force: every assignment of "structure absent / present" to the internal nodes of small
// trees, with the dependent characters optimised inside each stretch where it is present.
// Then the properties the method must have, and the worked example of the paper's Figure 1.
const E = require('../src/engine.js'), P = require('../src/parser.js');
let pass = 0, fail = 0;
const check = (n, c, x) => { if (c) pass++; else { if (fail++ < 12) console.log('  FAIL', n, x === undefined ? '' : JSON.stringify(x)); } };
const mxOf = (rows) => ({ taxa: rows.map((_, i) => 't' + (i + 1)), nchar: rows[0].length, symbols: ['0', '1', '2', '3'],
  cells: rows.map((r) => r.map((x) => (x === '?' || x === '-' ? x : x.split('')))) });

// least cost of one block, by enumeration
function brute(b, tree, n) {
  const m = 2 * n - 1, inner = []; for (let v = n; v < m; v++) inner.push(v);
  const both = []; for (let t = 0; t < n; t++) if (b.only[t] === 3) both.push(t);
  const free = inner.concat(both), here = new Uint8Array(m), post = E.postorder(tree, []);
  for (let t = 0; t < n; t++) here[t] = b.only[t] === 2 ? 1 : 0;
  let best = Infinity;
  for (let k = 0; k < 1 << free.length; k++) {
    free.forEach((v, i) => { here[v] = k >> i & 1; });
    let c = 0; for (let v = 0; v < m; v++) if (tree.parent[v] >= 0 && here[v] !== here[tree.parent[v]]) c += b.change;
    if (c >= best) continue;
    for (const s of b.secs) { // Sankoff over 5 states inside the stretches
      const S = 5, cost = new Float64Array(m * S);
      for (let t = 0; t < n; t++) for (let x = 0; x < S; x++) cost[t * S + x] = !here[t] || !s.sets[t] || s.sets[t] >> x & 1 ? 0 : Infinity;
      const low = (v) => { let y = Infinity; for (let x = 0; x < S; x++) y = Math.min(y, cost[v * S + x]); return y; };
      for (const v of post) for (const ch of [tree.left[v], tree.right[v]]) { const l = low(ch); if (!here[v]) { c += l; continue; } for (let x = 0; x < S; x++) cost[v * S + x] += here[ch] ? Math.min(cost[ch * S + x], l + s.w) : l; if (!here[ch]) continue; }
      if (here[tree.root]) c += low(tree.root);
    }
    if (c < best) best = c;
  }
  return best;
}
const rng = new E.RNG(2021);
let multi = 0, cases = 0;
for (let r = 0; r < 1500; r++) {
  const n = 5 + rng.int(3), m = 1 + rng.int(5), S = 2 + rng.int(2), forms = 1 + rng.int(2), rows = [], pAbs = 0.2 + 0.5 * rng.next();
  for (let t = 0; t < n; t++) {
    const u = rng.next(), p = u < pAbs ? '0' : u < pAbs + 0.07 ? '?' : String(1 + rng.int(forms));
    const row = [p]; for (let j = 0; j < m; j++) row.push(p === '0' ? (rng.next() < 0.05 ? '1' : '-') : rng.next() < 0.1 ? '?' : rng.next() < 0.05 ? '01' : String(rng.int(S)));
    row.push(String(rng.int(2))); rows.push(row);
  }
  const alpha = [0, 0.25, 0.5, 1][r % 4], deps = Array.from({ length: m }, (_, i) => i + 1);
  const list = [{ c: 0, absent: '0', deps }]; if (m > 2 && r % 3 === 0) { list[0].deps = [1, 2]; list.push({ c: 1, absent: '0', deps: deps.slice(2) }); }
  const data = E.encode(mxOf(rows), 'hierarchical', { hierarchy: list, alpha }), sc = new E.Scorer(data), b = data.hs.blocks[0];
  for (let q = 0; q < 4; q++) {
    const tree = E.rootOn(E.randomTree(n, rng), 0), x = E.blockCost(b, tree, n, E.postorder(tree, [])), y = brute(b, tree, n);
    cases++; check('block cost = brute force', x === y, { r, x, y, rows: rows.map((z) => z.join(' ')) });
    const L = sc.length(tree);
    const moved = E.rootOn(tree, 1 + rng.int(n - 1));
    check('the same wherever the tree is rooted', sc.length(moved) === L);
    // the screening score is a lower bound
    const cs = sc.colSteps(tree); let low = 0; for (let j = 0; j < data.nchar; j++) low += data.baseW[j] * cs[j];
    check('screening score <= score', low <= L, [low, L]);
    if (alpha === 0) { // "equivalent to the Fitch approaches when alpha = 0": the controlling character alone
      const rec = E.encode(mxOf(rows.map((z, t) => [['?', '0', '1', '?'][b.only[t]], z[z.length - 1]])), 'missing');
      check('alpha = 0 is Fitch on the primary characters', Math.abs(L / data.scoreDiv - new E.Scorer(rec).length(tree)) < 1e-9);
    }
  }
}
// Figure 1 of the paper, with the values that TreeSearch's developers derived from it: 6 + alpha and 3 + 2 alpha
const fig = mxOf([['1', '1', '1', '1', '1', '0', '0', '0'], ['1', '1', '1', '1', '1', '1', '1', '1'], ['1', '0', '0', '0', '0', '1', '1', '1'], ['1', '0', '0', '0', '0', '0', '0', '0']]);
for (const alpha of [0, 0.5, 1]) {
  const d = E.encode(fig, 'hierarchical', { hierarchy: [{ c: 0, absent: '0', deps: [1, 2, 3, 4] }], alpha }), sc = new E.Scorer(d);
  const len = (nt) => sc.length(E.fromNested(4, nt)) / d.scoreDiv;
  check(`Figure 1, alpha ${alpha}`, Math.abs(len([0, [1, [2, 3]]]) - (6 + alpha)) < 1e-9 && Math.abs(len([0, [3, [1, 2]]]) - (3 + 2 * alpha)) < 1e-9, [len([0, [1, [2, 3]]]), len([0, [3, [1, 2]]])]);
}
// Smallest case in which fixing the dependent states first is not optimal (see VALIDATION.md): the least cost is 3, not 4
{
  const mx = mxOf([['1', '0'], ['1', '1'], ['1', '0'], ['0', '-'], ['0', '-'], ['1', '1']]);
  const d = E.encode(mx, 'hierarchical', { hierarchy: [{ c: 0, absent: '0', deps: [1] }], alpha: 1 });
  check('six-taxon case of VALIDATION.md', new E.Scorer(d).length(E.fromNested(6, [0, [1, [2, [3, [4, 5]]]]])) / d.scoreDiv === 3, new E.Scorer(d).length(E.fromNested(6, [0, [1, [2, [3, [4, 5]]]]])) / d.scoreDiv);
}
console.log(`${pass}/${pass + fail} checks of hierarchical characters passed (${cases} trees against brute force)`);
process.exit(fail ? 1 : 0);
