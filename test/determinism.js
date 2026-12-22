// The same analysis must give the same result on 1, 2 or 3 workers: best score, replicates used,
// mixing rounds, the set of trees, bootstrap frequencies and Bremer values. A second seed and the
// reference engine (engine.js, a separate implementation of the search) must agree on the best score.
const fs = require('fs');
const P = require('../src/parser.js');
const E = require('../src/engine.js');
const { run } = require('./driver.js');
const D = process.env.DATASETS;
let pass = 0, fail = 0;
const check = (n, c, x) => { if (c) pass++; else { fail++; console.log('  FAIL', n, x === undefined ? '' : JSON.stringify(x)); } };
const sig = (mx, r) => ({
  best: r.trees.best, reps: r.trees.reps, hits: r.trees.hits, rounds: r.trees.rounds, islands: r.trees.islands, timedOut: r.trees.timedOut,
  trees: r.trees.trees.map((nt) => E.treeKey(E.fromNested(mx.taxa.length, nt))).join('#'),
  support: r.support ? r.support.freq.map(([k, f]) => k + '=' + f.toFixed(6)).sort().join(' ') : '',
  bremer: r.bremer ? r.bremer.values.map((v) => v.key + '=' + v.bound).sort().join(' ') : '',
});

(async () => {
  const cases = [
    { file: 'Vinther2008', gapMode: 'inapplicable', charOpts: null, constraint: null, label: 'equal weights' },
    { file: 'Longrich2010', gapMode: 'inapplicable', charOpts: { concavity: 12 }, constraint: null, label: 'implied weights k=12' },
    { file: 'Aria2015', gapMode: 'missing', charOpts: null, constraint: { pos: [[3, 4, 5]] }, label: 'constraint, some characters ordered', order: true },
    { file: 'Capa2011', gapMode: 'missing', charOpts: null, constraint: null, label: 'one tree per collapsed tree', collapse: true },
    { file: 'Dikow2009', gapMode: 'inapplicable', charOpts: null, constraint: null, label: 'best length in few replicates', collapse: true, noSupport: true },
    { file: 'Wortley2006', gapMode: 'missing', charOpts: null, constraint: null, label: 'limit on trees reached', collapse: true, maxTrees: 60, noSupport: true },
    { file: 'Sano2011', gapMode: 'hierarchical', charOpts: null, constraint: null, label: 'hierarchical characters', collapse: true, noReference: true },
  ];
  for (const c of cases) {
    const mx = P.parseMatrix(fs.readFileSync(D + '/' + c.file + '.nex', 'utf8'));
    if (c.order) mx.ordered = Array.from({ length: mx.nchar }, (_, i) => i % 4 === 0);
    if (c.gapMode === 'hierarchical') c.charOpts = { hierarchy: P.findHierarchy(mx, 0.9).blocks, alpha: 0.5 };
    const cfg = { mx: { taxa: mx.taxa, cells: mx.cells, nchar: mx.nchar, symbols: mx.symbols, ordered: mx.ordered, weights: mx.weights, excluded: mx.excluded },
      gapMode: c.gapMode, charOpts: c.charOpts, constraint: c.constraint,
      opts: { hits: 3, minReps: 12, maxReps: 60, ratchetIter: 4, maxTrees: c.maxTrees || 2000, mix: 40, seed: 11, timeLimit: 240000, collapse: !!c.collapse },
      support: c.noSupport ? null : { method: 'bootstrap', replicates: 30 }, bremer: c.noSupport ? null : { enabled: true, reps: 2, ratchetIter: 1 } };
    const sigs = []; let result = null;
    for (const W of [1, 2, 3]) { const r = await run(cfg, W); check(`${c.file}: no error on ${W} worker(s)`, !r.error, r.error); sigs.push(sig(mx, r)); result = r.trees; }
    const data = E.encode(mx, c.gapMode, c.charOpts);
    const sc = new E.Scorer(data);
    console.log(`  ${c.file} (${c.label}): score ${(sigs[0].best / data.scoreDiv).toFixed(data.iw || data.hs ? 5 : 0)}, found by ${sigs[0].hits} of ${sigs[0].reps} replicates, ${sigs[0].trees.split('#').length} trees, ${sigs[0].bremer.split(' ').length} Bremer values`);
    check(`${c.file}: not cut short by the time limit`, !sigs[0].timedOut);
    for (const key of ['best', 'reps', 'hits', 'rounds', 'islands', 'trees', 'support', 'bremer']) {
      check(`${c.file}: same ${key} on 1 and 2 workers`, sigs[0][key] === sigs[1][key], !['trees', 'support', 'bremer'].includes(key) ? [sigs[0][key], sigs[1][key]] : undefined);
      check(`${c.file}: same ${key} on 1 and 3 workers`, sigs[0][key] === sigs[2][key], !['trees', 'support', 'bremer'].includes(key) ? [sigs[0][key], sigs[2][key]] : undefined);
    }
    const trees = result.trees.map((nt) => E.fromNested(mx.taxa.length, nt));
    check(`${c.file}: every tree re-scores to the reported score`, trees.every((t) => Math.abs(sc.length(t) - result.best) <= data.tieTol));
    check(`${c.file}: no tree listed twice`, new Set(trees.map((t) => E.treeKey(t))).size === trees.length);
    if (c.constraint) {
      const w = new Uint32Array(Math.ceil(mx.taxa.length / 32)); for (const i of c.constraint.pos[0]) w[i >> 5] |= 1 << (i & 31);
      const key = Array.from(w).join('.');
      check(`${c.file}: every tree satisfies the constraint`, trees.every((t) => E.clades(t).includes(key)));
    }
    // a different seed is a different search, but must still agree on the best score
    const other = await run(Object.assign({}, cfg, { support: null, bremer: null, opts: Object.assign({}, cfg.opts, { seed: 12 }) }), 2);
    check(`${c.file}: second seed agrees on the best score`, Math.abs(other.trees.best - result.best) <= data.tieTol, [other.trees.best, result.best]);
    // the reference engine's own search must not find anything better
    if (!c.noSupport && !c.noReference) { // (it has no search for hierarchical characters)
      const ref = E.analyse(data, { hits: 3, maxReps: 12, ratchetIter: 4, maxTrees: 50, seed: 11, timeLimit: 120000, constraint: c.constraint });
      check(`${c.file}: the reference engine finds nothing better`, ref.bestScore >= result.best - data.tieTol, [ref.bestScore, result.best]);
    }
  }
  console.log(`${pass}/${pass + fail} reproducibility checks passed`);
  process.exit(fail ? 1 : 0);
})();
