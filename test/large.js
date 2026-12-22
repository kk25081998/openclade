// Matrices above 100 taxa, where the search works region by region. Simulated matrices with known
// trees: scores against engine.js, at least as short as the tree the data were made on, the same
// result on 1 and 2 workers, and constraints respected. Needs no data files.
const E = require('../src/engine.js'), K = require('../src/kernel.js');
const { run } = require('./driver.js');
function simulate(N, C, seed, rate, gaps) { // a quarter of the cells of whole clades become gaps in some characters
  const rng = new E.RNG(seed), tree = E.randomTree(N, rng), cells = Array.from({ length: N }, () => []);
  for (let c = 0; c < C; c++) {
    const S = 2 + rng.int(3), na = rng.next() < gaps, at = new Array(N);
    (function rec(v, s, g) { if (rng.next() < rate) s = rng.int(S); if (na && rng.next() < 0.02) g = !g; if (v < N) at[v] = g ? '-' : [String(s)]; else { rec(tree.left[v], s, g); rec(tree.right[v], s, g); } })(tree.root, 0, false);
    for (let i = 0; i < N; i++) cells[i].push(rng.next() < 0.2 ? '?' : at[i]);
  }
  return { mx: { taxa: Array.from({ length: N }, (_, i) => 'T' + (i + 1)), cells, nchar: C, symbols: ['0', '1', '2', '3'] }, tree: E.rootOn(tree, 0) };
}
let pass = 0, fail = 0;
const check = (n, c, x) => { if (c) pass++; else { fail++; console.log('  FAIL', n, x === undefined ? '' : JSON.stringify(x)); } };
(async () => {
  for (const [N, C, rate] of [[120, 150, 0.15], [250, 250, 0.2]]) for (const gapMode of ['inapplicable', 'missing']) for (const charOpts of [null, { concavity: 10 }]) {
    const { mx, tree } = simulate(N, C, N, rate, 0.4), data = E.encode(mx, gapMode, charOpts), sc = new E.Scorer(data), tol = data.tieTol + 1e-9;
    const label = `${N} taxa, ${gapMode}, ${charOpts ? 'implied' : 'equal'} weights`;
    for (const build of ['simd', 'base']) {
      const ker = new K.Kernel(data, { slack: 2, keepSlack: 4, build }), x = ker.x;
      x.seed(1, 0, 1); const s = x.replicate(4, 1, 0), t = ker.tree();
      check(`${label}: score as engine.js (${build})`, Math.abs(sc.length(t) - s) <= tol, [sc.length(t), s]);
      check(`${label}: a complete tree`, E.clades(t).length === N - 3 && new Set(E.clades(t)).size === N - 3);
      if (build === 'simd') var first = E.treeKey(t); else check(`${label}: both builds give the same tree`, E.treeKey(t) === first);
    }
  }
  const { mx, tree } = simulate(130, 200, 5, 0.1, 0.4), sc = new E.Scorer(E.encode(mx, 'inapplicable'));
  const group = [3, 7, 11], opts = { hits: 2, minReps: 4, maxReps: 40, ratchetIter: 4, mix: 20, maxTrees: 500, seed: 3, timeLimit: 300000, collapse: true };
  const key = (() => { const w = new Uint32Array(Math.ceil(130 / 32)); for (const i of group) w[i >> 5] |= 1 << (i & 31); return Array.from(w).join('.'); })();
  for (const constraint of [null, { pos: [group] }]) {
    const r = []; for (const W of [1, 2]) r.push((await run({ mx, gapMode: 'inapplicable', constraint, opts }, W)).trees);
    const same = JSON.stringify([r[0].best, r[0].hits, r[0].reps, r[0].rounds, r[0].trees]) === JSON.stringify([r[1].best, r[1].hits, r[1].reps, r[1].rounds, r[1].trees]);
    check('same result on 1 and 2 workers' + (constraint ? ', with a constraint' : ''), same && !r[0].timedOut, [r[0].best, r[1].best]);
    check('trees re-score to the reported length', r[0].trees.slice(0, 20).every((t) => sc.length(E.fromNested(130, t)) === r[0].best));
    if (constraint) check('the constraint holds in every tree', r[0].trees.every((t) => E.clades(E.fromNested(130, t)).includes(key)));
    else check('at least as short as the true tree', r[0].best <= sc.length(tree), [r[0].best, sc.length(tree)]);
  }
  console.log(`${pass}/${pass + fail} checks on large matrices passed`);
  process.exit(fail ? 1 : 0);
})();
