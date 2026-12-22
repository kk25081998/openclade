// The search as the app runs it (kernel + parallel driver) against exhaustive enumeration.
// 8-taxon subsets of all 31 matrices; all 10,395 trees scored with engine.js. For equal and
// implied weights, plain characters and random ordered/weighted ones:
//   - the best score, and every fully resolved tree that has it (collapsing off);
//   - every distinct collapsed tree, one tree each (collapsing on);
//   - a group that must be a clade, and a group that must not;
//   - Bremer support of every clade of the strict consensus.
// The same for hierarchical characters (Hopkins & St John 2021), with two scaling factors.
const fs = require('fs'), path = require('path');
const P = require('../src/parser.js'), E = require('../src/engine.js'), K = require('../src/kernel.js');
globalThis.OCEngine = E; globalThis.OCKernel = K;
require('../src/worker.js');
const { runParallel, localSpawn } = require('../src/parallel.js');
const D = process.env.DATASETS;
if (!D) { console.error('Set DATASETS to the folder of the 31 TreeSearch matrices.'); process.exit(1); }
const N = 8;
let pass = 0, fail = 0, cases = 0, bremerValues = 0, bremerHigh = 0;
const check = (n, c, x) => { if (c) pass++; else { if (fail++ < 15) console.log('  FAIL', n, x === undefined ? '' : JSON.stringify(x)); } };
function run(cfg) {
  return new Promise((resolve) => {
    const out = {};
    runParallel(Object.assign({ engine: E, kernel: K, spawn: localSpawn(globalThis.OCWorkerHandle), nWorkers: 1, onTrees: (r) => { out.trees = r; }, onBremer: (b) => { out.bremer = b; }, onError: (e) => { out.error = e; resolve(out); }, onDone: () => resolve(out) }, cfg));
  });
}
function allTrees(n, f) {
  const t = E.fromNested(n, [0, [1, 2]]);
  (function rec(k) {
    if (k === n) { f(t); return; }
    const w = n + k - 1, edges = [];
    for (let v = 1; v < 2 * n - 1; v++) if (t.parent[v] >= 0) edges.push(v);
    for (const e of edges) {
      const p = t.parent[e];
      t.parent[w] = p; if (t.left[p] === e) t.left[p] = w; else t.right[p] = w;
      t.left[w] = e; t.right[w] = k; t.parent[e] = w; t.parent[k] = w;
      rec(k + 1);
      if (t.left[p] === w) t.left[p] = e; else t.right[p] = e;
      t.parent[e] = p; t.parent[w] = -1; t.parent[k] = -1; t.left[w] = -1; t.right[w] = -1;
    }
  })(3);
}
const same = (A, B) => A.size === B.size && [...A].every((x) => B.has(x));
(async () => {
  const rng = new E.RNG(77);
  for (const f of fs.readdirSync(D).filter((x) => x.endsWith('.nex')).sort()) {
    if (process.argv[2] && !f.startsWith(process.argv[2])) continue;
    const mx = P.parseMatrix(fs.readFileSync(path.join(D, f), 'utf8'));
    const H = P.findHierarchy(mx).blocks; // which character controls which, from the whole matrix
    for (const [gapMode, k, mixed, alpha] of [['inapplicable', null, false], ['missing', null, true], ['inapplicable', 3, true], ['extra', 10, false], ['hierarchical', null, false, 1], ['hierarchical', null, true, 0.4]]) {
      if (alpha && !H.length) continue;
      const idx = rng.shuffle([...mx.taxa.keys()]).slice(0, N).sort((a, b) => a - b);
      const sub = { taxa: idx.map((i) => mx.taxa[i]), cells: idx.map((i) => mx.cells[i]), nchar: mx.nchar, symbols: mx.symbols };
      if (mixed) { sub.ordered = Array.from({ length: mx.nchar }, () => rng.next() < 0.4); sub.weights = Array.from({ length: mx.nchar }, () => [1, 1, 2, 0.5][rng.int(4)]); }
      const charOpts = alpha ? { hierarchy: H, alpha } : { concavity: k }, data = E.encode(sub, gapMode, charOpts), sc = new E.Scorer(data), tol = data.tieTol, tag = `${f} ${gapMode} ${alpha ? 'alpha=' + alpha : 'k=' + k}`;
      const all = []; allTrees(N, (t) => all.push([sc.length(t), new Set(E.clades(t)), E.toNested(t)]));
      const pick = (test) => { let b = Infinity; for (const x of all) if (x[0] < b && test(x[1])) b = x[0]; return { best: b, trees: all.filter((x) => x[0] <= b + tol && test(x[1])) }; };
      const treeOf = (nt) => E.rootOn(E.fromNested(N, nt), 0), id = (nt) => E.treeKey(treeOf(nt));
      const base = { mx: sub, gapMode, charOpts, opts: { hits: 10, mix: 100, minReps: 30, maxReps: 1000, ratchetIter: 5, maxTrees: 20000, seed: 1, timeLimit: 600000 } };
      const truth = pick(() => true); cases++;
      const r = await run(base);
      if (r.error) { check(tag + ' ' + r.error, false); continue; }
      check(tag + ' best score', Math.abs(r.trees.best - truth.best) <= tol, [r.trees.best, truth.best]);
      check(tag + ' every best tree', same(new Set(r.trees.trees.map(id)), new Set(truth.trees.map((x) => id(x[2])))), [r.trees.trees.length, truth.trees.length]);
      check(tag + ' settled', r.trees.settled && !r.trees.timedOut);
      const c = await run(Object.assign({}, base, { opts: Object.assign({}, base.opts, { collapse: true }), bremer: { enabled: true, reps: 2, ratchetIter: 4 } }));
      const ck = (list) => E.collapseAll(data, list).map((x) => x.keys.slice().sort().join('|')), want = new Set(ck(truth.trees.map((x) => treeOf(x[2])))), got = ck(c.trees.trees.map(treeOf));
      check(tag + ' every collapsed tree, once', got.length === c.trees.trees.length && same(new Set(got), want), [got.length, c.trees.trees.length, want.size]);
      // Bremer support, against the best tree lacking the clade
      for (const v of c.bremer.values) {
        const t = pick((cl) => !cl.has(v.key)).best; bremerValues++;
        check(tag + ' Bremer value below the true one', v.bound === null || v.bound >= t - tol, [v.bound, t]);
        if (v.bound === null || v.bound > t + tol) bremerHigh++;
      }
      // constraints: a clade the best trees lack, and one they all have
      const strict = [...truth.trees[0][1]].filter((x) => truth.trees.every((t) => t[1].has(x)));
      const lacking = all[rng.int(all.length)][1], force = [...lacking].find((x) => !truth.trees[0][1].has(x));
      for (const [kind, key] of [['pos', force], ['neg', strict[0]]]) {
        if (!key) continue;
        const w = pick((cl) => cl.has(key) === (kind === 'pos'));
        const q = await run(Object.assign({}, base, { constraint: { [kind]: [E.cladeTips(key, N)] } }));
        if (q.error) { check(tag + ' ' + kind + ' ' + q.error, false); continue; }
        check(tag + ' ' + kind + ' constraint: best score', Math.abs(q.trees.best - w.best) <= tol, [q.trees.best, w.best]);
        check(tag + ' ' + kind + ' constraint: every tree obeys it', q.trees.trees.every((nt) => E.clades(treeOf(nt)).includes(key) === (kind === 'pos')));
        // the collection moves through allowed trees only, so every best tree must still be found through further replicates
        check(tag + ' ' + kind + ' constraint: every best tree', same(new Set(q.trees.trees.map(id)), new Set(w.trees.map((x) => id(x[2])))), [q.trees.trees.length, w.trees.length]);
      }
    }
  }
  console.log(`${pass}/${pass + fail} checks against exhaustive enumeration passed (${cases} analyses; ${bremerValues} Bremer values, none below the true value, ${bremerHigh} above it)`);
  process.exit(fail ? 1 : 0);
})();
