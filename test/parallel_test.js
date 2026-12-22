// Runs the parallel driver with real worker_threads (as the browser does with Web Workers):
// results, support merging, stopping by hand, the time limit, and the rule that ends the mixing.
const fs = require('fs');
const P = require('../src/parser.js');
const E = require('../src/engine.js');
const { mixEnd } = require('../src/parallel.js');
const { run: runDriver } = require('./driver.js');
const D = process.env.DATASETS;
const run = (mx, gapMode, opts, support, nWorkers, stopAfter) => runDriver({ mx, gapMode, opts, support }, nWorkers, stopAfter);

let pass = 0, fail = 0;
const check = (n, c, x) => { if (c) pass++; else { fail++; console.log('  FAIL', n, x === undefined ? '' : JSON.stringify(x)); } };
(async () => {
  const mx = P.parseMatrix(fs.readFileSync(D + '/Vinther2008.nex', 'utf8'));
  const data = E.encode(mx, 'inapplicable');
  const sc = new E.Scorer(data);
  const r = await run(mx, 'inapplicable', { replicates: 6, ratchetIter: 5, maxTrees: 100, mix: 50, seed: 1, timeLimit: 30000 }, { method: 'bootstrap', replicates: 40 }, 2);
  check('no worker error', !r.error, r.error);
  check('parallel search finds 79', r.trees && r.trees.best === 79, r.trees && r.trees.best);
  check('52 MPTs (as the TreeSearch documentation)', r.trees && r.trees.trees.length === 52, r.trees && r.trees.trees.length);
  check('all returned trees re-score to best', r.trees.trees.every((nt) => sc.length(E.fromNested(23, nt)) === 79));
  check('support merged from 40 replicates', r.support && r.support.replicates === 40, r.support && r.support.replicates);
  check('support frequencies in [0,1]', r.support.freq.every(([, f]) => f >= 0 && f <= 1));
  check('progress reported', r.progress > 0);
  // early stop on a big matrix
  const big = P.parseMatrix(fs.readFileSync(D + '/Conrad2008.nex', 'utf8'));
  const s = await run(big, 'inapplicable', { hits: 1000, minReps: 1000, maxReps: 5000, ratchetIter: 10, maxTrees: 100, seed: 1, timeLimit: 120000 }, { method: 'none' }, 2, 4000);
  check('stop returns best-so-far trees', s.stopped && s.stopped.trees.length > 0 && isFinite(s.stopped.best), s.stopped && s.stopped.best);
  if (s.stopped) {
    const bsc = new E.Scorer(E.encode(big, 'inapplicable'));
    check('stopped trees re-score to reported best', s.stopped.trees.every((nt) => bsc.length(E.fromNested(big.taxa.length, nt)) === s.stopped.best));
  }
  // the time limit: the search ends close to it, says so, and still gives real trees
  const t = Date.now(), q = await run(big, 'inapplicable', { hits: 1000, minReps: 1000, maxReps: 5000, ratchetIter: 10, maxTrees: 100, seed: 1, timeLimit: 3000 }, null, 2);
  check('time limit reported', q.trees && q.trees.timedOut && !q.trees.settled);
  check('time limit kept to within 2 s', Date.now() - t < 5000, Date.now() - t);
  const qsc = new E.Scorer(E.encode(big, 'inapplicable'));
  check('trees of a search cut short re-score to the reported best', q.trees.trees.length > 0 && q.trees.trees.every((nt) => qsc.length(E.fromNested(big.taxa.length, nt)) === q.trees.best));
  // a limit on trees to keep is respected and reported
  const f = await run(mx, 'inapplicable', { hits: 3, minReps: 10, maxReps: 50, ratchetIter: 5, maxTrees: 20, mix: 20, seed: 1, timeLimit: 30000 }, null, 2);
  check('limit on trees to keep', f.trees.trees.length === 20 && f.trees.full && !f.trees.collected, f.trees.trees.length);
  // fewer than four taxa: one possible tree
  const three = { taxa: ['a', 'b', 'c'], cells: mx.cells.slice(0, 3), nchar: mx.nchar, symbols: mx.symbols };
  const th = await run(three, 'inapplicable', { hits: 3, minReps: 10, maxReps: 50, seed: 1, timeLimit: 3000 }, null, 2);
  check('three taxa', th.trees && th.trees.trees.length === 1 && !th.error, th.error);
  // the rule that ends the mixing: at least `mix` rounds, and at least half of all, without a new tree
  check('mixing: nothing new', mixEnd(0, 300) === 300);
  check('mixing: early find', mixEnd(40, 300) === 340);
  check('mixing: late find', mixEnd(1000, 300) === 2000);
  console.log(`${pass}/${pass + fail} parallel checks passed`);
  process.exit(fail ? 1 : 0);
})();
