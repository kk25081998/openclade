// The WebAssembly kernel against engine.js, which shares no scoring code with it.
//  1. Scores and screening bounds of random trees: every benchmark matrix, three gap
//     treatments, random ordered characters, weights and exclusions, equal and implied weights.
//  2. Searches: the kernel's score of every tree it returns = engine.js's score of that tree.
//  3. Equally good neighbours: the trees reported by expand() = those found by engine.js's TBR,
//     and "same tree once collapsed" means the same in both.
//  4. The builds with and without SIMD give the same trees.
//  5. src/kernel.wasm.js was built from the current kernel.c.
const fs = require('fs'), path = require('path'), crypto = require('crypto');
const P = require('../src/parser.js'), E = require('../src/engine.js'), K = require('../src/kernel.js'), W = require('../src/kernel.wasm.js');
const D = process.env.DATASETS;
if (!D) { console.error('Set DATASETS to the folder of the 31 TreeSearch matrices.'); process.exit(1); }
let bad = 0; const fail = (...a) => { if (bad++ < 12) console.log('  FAIL', ...a); };
const hash = crypto.createHash('sha256').update(Buffer.concat(['kernel.c', 'hier.h'].map((f) => fs.readFileSync(path.join(__dirname, '../src/kernel', f))))).digest('hex');
if (hash !== W.source) fail('src/kernel.wasm.js is out of date: run src/kernel/build.sh');

const files = fs.readdirSync(D).filter((f) => f.endsWith('.nex')).sort();
const only = process.argv[2]; let nScore = 0, nSearch = 0, nEq = 0, nEqTrees = 0, nBuild = 0;
const rng = new E.RNG(2026);
for (const f of files) {
  if (only && !f.startsWith(only)) continue;
  const mx = P.parseMatrix(fs.readFileSync(path.join(D, f), 'utf8')), n = mx.taxa.length, nc = mx.nchar;
  const settings = [];
  for (const mode of ['inapplicable', 'missing', 'extra']) for (const k of [null, 3, 10.5]) settings.push([mode, k, false], [mode, k, true]);
  for (const [mode, k, mixed] of settings) {
    const m2 = Object.assign({}, mx);
    if (mixed) {
      m2.ordered = Array.from({ length: nc }, () => rng.next() < 0.4);
      m2.weights = Array.from({ length: nc }, () => [1, 1, 1, 2, 3, 0.5, 1.25, 40, 0][rng.int(9)]);
      m2.excluded = Array.from({ length: nc }, () => rng.next() < 0.1);
    }
    const co = { concavity: k };
    if (mixed && rng.next() < 0.3) co.orderedRegions = 'decompose';
    const data = E.encode(m2, mode, co), sc = new E.Scorer(data), S = new E.Searcher(data, { seed: 1 }), ker = new K.Kernel(data);
    const tag = `${f} ${mode} k=${k} ${mixed ? 'mixed' : 'plain'}`;
    for (let i = 0; i < 12; i++) {
      const t = E.randomTree(n, rng); ker.load(t);
      let w = null;
      if (i >= 8) { const mult = new Float64Array(data.nOrig); for (let c = 0; c < mult.length; c++) mult[c] = rng.int(4); w = E.expandWeights(data, mult); const per = new Float64Array(data.nchar); for (let j = 0; j < data.nchar; j++) per[j] = mult[data.colChar[j]]; ker.setMult(per); }
      const a = sc.length(t, w), b = ker.x.score(), lb = ker.x.screen(); nScore++;
      if (a !== b) fail(tag, 'score', a, b);
      if (lb > b) fail(tag, 'screen', lb, '>', b);
      if (w) ker.setMult(null);
    }
    // one short search: the running score must equal an independent rescoring at every stage
    ker.x.seed(7, nSearch, 1); ker.x.wagner();
    const steps = [() => ker.x.climb(0), () => ker.x.climb(1), () => ker.x.drift(6), () => ker.x.ratchet()];
    for (const st of steps) { const s = st(), t = ker.tree(), r = sc.length(t); nSearch++; if (s !== r) fail(tag, 'search score', s, 'rescored', r); }
    // equal neighbours (small matrices, where the slow engine can keep up)
    if (n <= 40 && !mixed) {
      const s = ker.x.climb(1), t = ker.tree();
      if (sc.length(t) === s) {
        for (const collapse of [0, 1]) {
          ker.load(t); ker.x.setCollapse(collapse); ker.x.outReset(1);
          const r = ker.x.expand(s);
          if (r === s) {
            const mine = ker.collected().map((o) => K.decode(n, o.code));
            const pool = new Map(), q = []; const keyOf = collapse ? (rt) => E.collapseTree(sc, rt).keys.sort().join('|') : E.treeKey;
            E.collectEqual(S, t, s, pool, 1e9, q, 0, keyOf);
            const A = new Set(mine.map((x) => keyOf(E.rootOn(x, 0)))), B = new Set(pool.keys());
            nEq++; nEqTrees += B.size;
            for (const x of mine) if (Math.abs(sc.length(x) - s) > data.tieTol) fail(tag, 'collected tree is not equal');
            if (A.size !== mine.length) fail(tag, 'collected trees repeat', A.size, mine.length);
            const self = keyOf(t); A.delete(self); B.delete(self);
            if (A.size !== B.size || [...A].some((x) => !B.has(x))) fail(tag, collapse ? 'collapsed' : 'binary', 'equal neighbours', A.size, B.size);
          }
        }
      }
    }
  }
  // hierarchical characters (Hopkins & St John 2021)
  const H = P.findHierarchy(mx).blocks;
  if (H.length) for (const alpha of [1, 0.5, 0.3]) {
    const data = E.encode(mx, 'hierarchical', { hierarchy: H, alpha }), sc = new E.Scorer(data), ker = new K.Kernel(data, { slack: 2, keepSlack: 4 }), x = ker.x;
    for (let i = 0; i < 6; i++) { const t = E.rootOn(E.randomTree(n, rng), 0); ker.load(t); const a = sc.length(t), b = x.score(), lb = x.screen(); nScore++; if (a !== b) fail(f, 'hierarchical score', a, b); if (lb > b) fail(f, 'hierarchical screen', lb, '>', b); }
    x.seed(7, nSearch, 1); x.wagner();
    for (const st of [() => x.climb(0), () => x.climb(1), () => x.drift(6), () => x.ratchet(), () => x.improve(2, -1)]) {
      const s = st(), t = ker.tree(), r = sc.length(t); nSearch++; if (s !== r) fail(f, 'hierarchical search score', s, 'rescored', r);
      const sup = new Uint8Array(x.memory.buffer, (x.key(1), x.supported()), ker.m).slice(); if (E.collapseFrom(t, sup).keys.sort().join('|') !== E.collapseTree(sc, t).keys.sort().join('|')) fail(f, 'hierarchical collapsing');
    }
    if (x.blockOverflow()) fail(f, 'possibilities dropped', x.blockOverflow());
  }
  if (n <= 60) {
    const data = E.encode(mx, 'inapplicable'), res = ['simd', 'base'].map((b) => { const k = new K.Kernel(data, { build: b }); k.x.seed(3, 0, 1); const s = k.x.replicate(4, 1, 0); return s + ' ' + E.treeKey(k.tree()); });
    nBuild++; if (res[0] !== res[1]) fail(f, 'SIMD and plain builds differ');
  }
}
console.log(`${nScore} tree scores, ${nSearch} search stages, ${nEq} neighbourhoods (${nEqTrees} equally good trees), ${nBuild} build comparisons: ${bad} mismatches`);
process.exit(bad ? 1 : 0);
