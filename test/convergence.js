// Does the app's search give the same answer from different random seeds, and how long does it take?
//   DATASETS=path/to/TreeSearch/inst/datasets node test/convergence.js [seeds, e.g. 1,2] [files...]
// Uses the app's Standard settings. Prints one JSON line per matrix and seed: best length, how many
// independent replicates found it, number of trees (one per collapsed tree), clades in the strict
// consensus (count and a fingerprint), and seconds. Then a line per matrix that differs between seeds.
//   GAP=inapplicable|missing|state (default inapplicable)   K=12 for implied weights
//   CORES (default 2)   LIMIT seconds (default 900)   TREES=dir to also write the trees
const fs = require('fs'), path = require('path'), crypto = require('crypto');
const P = require('../src/parser.js'), E = require('../src/engine.js'), K = require('../src/kernel.js');
const { run } = require('./driver.js');
const D = process.env.DATASETS, GAP = process.env.GAP || 'inapplicable', LIMIT = +(process.env.LIMIT || 900);
const STANDARD = { hits: 50, mix: 1000, minReps: 100, maxReps: 5000, ratchetIter: 20, maxTrees: 25000, collapse: true };
function strictClades(data, trees) {
  let s = null;
  for (const c of K.collapseAll(data, trees)) { const has = new Set(c.keys); s = s ? s.filter((k) => has.has(k)) : [...has]; }
  return s.sort();
}
async function search(name, seed, gap, opts) {
  const mx = P.parseMatrix(fs.readFileSync(path.join(D, name + '.nex'), 'utf8')), charOpts = process.env.K ? { concavity: +process.env.K } : null;
  const data = E.encode(mx, gap, charOpts);
  const r = await run({ mx, gapMode: gap, charOpts, opts: Object.assign({}, STANDARD, { seed, timeLimit: LIMIT * 1000 }, opts) }, +(process.env.CORES || 2));
  if (r.error) throw new Error(name + ': ' + r.error);
  const x = r.trees, trees = x.trees.map((t) => E.fromNested(mx.taxa.length, t)), sc = new E.Scorer(data);
  if (Math.abs(sc.length(trees[0]) - x.best) > data.tieTol) throw new Error(name + ': the JavaScript engine disagrees on the length');
  return { mx, data, x, trees, strict: strictClades(data, trees) };
}
module.exports = { search, strictClades };
if (require.main === module) (async () => {
  const seeds = (process.argv[2] || '1,2').split(',').map(Number);
  const files = process.argv.length > 3 ? process.argv.slice(3) : fs.readdirSync(D).filter((f) => f.endsWith('.nex')).map((f) => f.replace('.nex', ''));
  const differ = [];
  for (const f of files) {
    const got = [];
    for (const seed of seeds) {
      const { mx, data, x, strict } = await search(f, seed, GAP);
      const print = crypto.createHash('sha1').update(strict.join('|')).digest('hex').slice(0, 8);
      if (process.env.TREES) fs.writeFileSync(path.join(process.env.TREES, `${f}.${GAP}.${seed}.json`), JSON.stringify({ best: x.best, strict, trees: x.trees }));
      const row = { matrix: f, taxa: mx.taxa.length, characters: mx.nchar, seed, best: +(x.best / data.scoreDiv).toFixed(5), foundIn: x.hits, replicates: x.reps, mixingRounds: x.rounds, trees: x.trees.length, strictClades: strict.length, strictId: print, seconds: +(x.elapsed / 1000).toFixed(1), settled: x.settled, treeLimit: x.full, timedOut: x.timedOut };
      console.log(JSON.stringify(row)); got.push(row);
    }
    if (new Set(got.map((r) => r.best)).size > 1) differ.push(f + ': best length');
    else if (new Set(got.map((r) => r.strictId)).size > 1) differ.push(f + ': strict consensus (' + got.map((r) => r.strictClades).join(' vs ') + ' clades)');
  }
  if (seeds.length > 1) console.log(differ.length ? 'Seeds differ on ' + differ.join('; ') : `Seeds agree on the best length and the strict consensus of all ${files.length} matrices.`);
  process.exit(0);
})();
