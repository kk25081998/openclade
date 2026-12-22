// Hierarchical characters in the search kernel against the reference scorer (engine.js) on the
// published matrices: scores of random trees, the score at the end of every stage of a search,
// the screening bound, and which branches are collapsed.
const fs = require('fs');
const E = require('../src/engine.js'), K = require('../src/kernel.js'), P = require('../src/parser.js');
const D = process.env.DATASETS, rng = new E.RNG(5);
let pass = 0, fail = 0;
const check = (n, c, x) => { if (c) pass++; else if (fail++ < 12) console.log('  FAIL', n, x === undefined ? '' : JSON.stringify(x)); };
let scores = 0, stages = 0, collapsed = 0, matrices = 0;
for (const f of fs.readdirSync(D).filter((x) => x.endsWith('.nex'))) {
  const mx = P.parseMatrix(fs.readFileSync(D + '/' + f, 'utf8')), h = P.findHierarchy(mx, 0.9);
  if (!h.blocks.length) continue;
  matrices++;
  for (const alpha of [1, 0.5]) {
    const d = E.encode(mx, 'hierarchical', { hierarchy: h.blocks, alpha }), n = d.ntax, sc = new E.Scorer(d);
    const k = new K.Kernel(d, { slack: 2, keepSlack: 4 }), x = k.x;
    const equal = (what, a, b) => check(`${f} alpha ${alpha} ${what}`, Math.abs(a - b) <= 1e-6, [a, b]);
    for (let i = 0; i < 6; i++) { const t = E.rootOn(E.randomTree(n, rng), 0); k.load(t); equal('random tree', x.score(), sc.length(t)); scores++; }
    x.seed(1, 0, 1); x.wagner();
    for (const [step, go] of [['climb', () => x.climb(1)], ['drift', () => x.drift(5)], ['ratchet', () => x.ratchet()], ['improve', () => x.improve(2, -1)], ['quick', () => x.quick(1)]]) { equal(step, go(), sc.length(k.tree())); stages++; }
    if (alpha === 1) {
      const byKey = new Map();
      for (let i = 0; i < 12; i++) {
        x.seed(1, i, 1); x.replicate(1, 1, 0);
        check(`${f}: screening bound`, x.screen() <= x.score() + 1e-6);
        const key = k.key(true), ref = E.collapseTree(sc, k.tree()).keys.sort().join('|');
        for (const [a, b] of byKey) check(`${f}: collapsed trees told apart as in engine.js`, (a === key) === (b === ref));
        byKey.set(key, ref);
        const sup = new Uint8Array(x.memory.buffer, x.supported(), k.m).slice();
        check(`${f}: same branches collapsed`, E.collapseFrom(k.tree(), sup).keys.sort().join('|') === ref); collapsed++;
      }
    }
    check(`${f}: no possibility dropped`, x.blockOverflow() === 0, x.blockOverflow());
  }
}
console.log(`${pass}/${pass + fail} checks of hierarchical characters in the kernel passed (${matrices} matrices, ${scores} random trees, ${stages} search stages, ${collapsed} collapsed trees)`);
process.exit(fail || !matrices ? 1 : 0);
