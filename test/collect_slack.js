// When equally good trees are collected, a rearrangement is skipped if its screening score (Fitch
// length with gaps as missing) is more than `keepSlack` average steps above the current tree's.
// That is a shortcut, not a bound, so this test measures what it could miss: from optimal trees of
// all matrices, under the inapplicable treatment, with equal and implied weights, the equally good
// TBR neighbours are collected with and without the shortcut. Reports the largest difference in
// screening score seen between equally good neighbours, and fails if any neighbour was missed.
//   DATASETS=... node test/collect_slack.js [seconds of search per matrix, default 3] [files...]
const fs = require('fs');
const P = require('../src/parser.js'), E = require('../src/engine.js'), K = require('../src/kernel.js');
const D = process.env.DATASETS;
if (!D) { console.error('Set DATASETS to the folder of the 31 TreeSearch matrices.'); process.exit(1); }
const secs = +(process.argv[2] || 3), KEEP = 4;
const files = process.argv.length > 3 ? process.argv.slice(3) : fs.readdirSync(D).filter((f) => f.endsWith('.nex')).map((f) => f.replace('.nex', ''));
let fail = 0;
for (const charOpts of [null, { concavity: 3 }, { concavity: 12 }]) {
  let pairs = 0, largest = 0, where = '', missed = 0, trees = 0;
  for (const f of files) {
    const data = E.encode(P.parseMatrix(fs.readFileSync(D + '/' + f + '.nex', 'utf8')), 'inapplicable', charOpts), n = data.ntax;
    if (!data.naChars.length) continue;
    const ker = new K.Kernel(data, { slack: 2, keepSlack: null }), x = ker.x, step = ker.step;
    let best = Infinity, code = null; const t0 = Date.now();
    for (let i = 0; i < 2 || Date.now() - t0 < secs * 1000; i++) { x.seed(1, i, 1); const s = x.replicate(10, 1, 0); if (s < best) { best = s; code = ker.code(); } }
    x.setCollapse(0);
    // the optimal tree and up to 9 others found from it
    const list = [code], seen = new Set();
    for (let i = 0; i < list.length && i < 10; i++) {
      ker.load(K.decode(n, list[i])); const sc = x.screen(); trees++;
      x.setSlack(2 * step, -1); x.outReset(1); const s = x.expand(best); if (s < best - data.tieTol) break; // not optimal after all
      const all = ker.collected();
      ker.load(K.decode(n, list[i])); x.setSlack(2 * step, KEEP * step); x.outReset(1); x.expand(best);
      const kept = new Set(ker.collected().map((o) => o.key));
      for (const o of all) {
        if (!kept.has(o.key)) missed++;
        const d = (ker.load(K.decode(n, o.code)).x.screen() - sc) / step; pairs++; if (d > largest) { largest = d; where = f; }
        if (!seen.has(o.key) && list.length < 400) { seen.add(o.key); list.push(o.code); }
      }
      if (list.length > 10) { const k = 1 + (i * 37) % (list.length - 1); if (k > i + 1) [list[i + 1], list[k]] = [list[k], list[i + 1]]; }
    }
  }
  console.log(`${charOpts ? 'implied weights, k = ' + charOpts.concavity : 'equal weights'}: ${pairs} equally good neighbours of ${trees} trees; screening scores at most ${largest.toFixed(2)} steps apart${where ? ' (' + where + ')' : ''}; missed with keepSlack ${KEEP}: ${missed}`);
  if (missed) fail = 1;
}
process.exit(fail);
