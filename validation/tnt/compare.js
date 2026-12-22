// Compares TNT's results (out/<name>.tre, written by the scripts from make_runs.js)
// with the app's search of the same matrix (Standard effort), gaps as missing data, equal weights.
//   DATASETS=path/to/TreeSearch/inst/datasets node compare.js [seconds per matrix, default 900, the app's default]
// For each matrix: the length of TNT's trees as scored by OpenClade, OpenClade's own best
// length, how many of each program's trees the other found, and whether the two strict
// consensus trees have the same clades. TNT collapses branches with no support, so trees and
// consensus trees are compared after collapsing OpenClade's trees the same way.
// Settings: SEED (1), CORES (2), TREES=dir to read the tree files from another folder and
// CSVOUT=file for the table (both used by the self-test), ONLY=name,name for some matrices.
const fs = require('fs');
const path = require('path');
const E = require('../../src/engine.js'), K = require('../../src/kernel.js');
const { search } = require('../../test/convergence.js');
const D = process.env.DATASETS;
const DIR = process.env.TREES || path.join(__dirname, 'out');
const LIMIT = parseInt(process.argv[2] || '900', 10) * 1000;
// clade keys of a tree as written, which may have polytomies; seen from tip 0
function cladeKeys(nested, n) {
  const given = new Set();
  (function walk(x) {
    if (typeof x === 'number') return [x];
    const tips = x.flatMap(walk);
    const s = new Set(tips); let set = tips;
    if (s.has(0)) { set = []; for (let i = 0; i < n; i++) if (!s.has(i)) set.push(i); }
    if (set.length > 1 && set.length < n - 1) { const w = new Uint32Array(Math.ceil(n / 32)); for (const i of set) w[i >> 5] |= 1 << (i & 31); given.add(Array.from(w).join('.')); }
    return tips;
  })(nested);
  return given;
}
const strict = (sets) => { let s = null; for (const x of sets) s = s ? s.filter((k) => x.has(k)) : [...x]; return s.sort(); };
const csv = process.env.CSVOUT || path.join(__dirname, 'openclade_vs_tnt.csv');
const only = process.env.ONLY ? process.env.ONLY.split(',') : null;
(async () => {
  const rows = []; let same = 0, shorterOC = 0, shorterTNT = 0, consensus = 0, allFound = 0, done = 0;
  for (const f of fs.readdirSync(D).filter((x) => x.endsWith('.nex')).sort()) {
    const name = f.replace('.nex', '');
    if (only && !only.includes(name)) continue;
    // TNT's trees: from the random-addition run and, if present, the driven (xmult) run
    const files = [name + '.tre', name + '.xmult.tre'].map((x) => path.join(DIR, x)).filter((x) => fs.existsSync(x));
    if (!files.length) { console.log(name.padEnd(14), 'no TNT trees found (' + path.relative(process.cwd(), path.join(DIR, name + '.tre')) + ')'); continue; }
    const r = await search(name, +(process.env.SEED || 1), 'missing', { timeLimit: LIMIT });
    const data = r.data, n = data.ntax, labels = Array.from({ length: n }, (_, i) => 't' + (i + 1)), sc = new E.Scorer(data), sets = [];
    for (const file of files) {
      const parsed = E.parseTrees(fs.readFileSync(file, 'utf8'), labels);
      if (!parsed.trees.length) { console.log(name.padEnd(14), 'could not read', path.basename(file) + ':', parsed.errors[0]); continue; }
      const trees = parsed.trees.map((t) => { const full = E.rootOn(E.fromNested(n, t.nested), 0); return { nested: t.nested, full, len: sc.length(full) }; });
      sets.push({ file: path.basename(file), trees, best: trees.reduce((a, t) => Math.min(a, t.len), Infinity) });
    }
    if (!sets.length) continue;
    const tntBest = Math.min(...sets.map((x) => x.best)), lenOf = (suffix) => { const x = sets.find((y) => y.file === name + suffix); return x ? x.best : ''; };
    // every distinct collapsed tree at TNT's best length, from either run. Polytomies were resolved
    // arbitrarily to score a tree, so only clades that are in the tree as written are kept.
    const tnt = new Map();
    for (const x of sets) for (const t of x.trees) if (t.len === tntBest) {
      const given = cladeKeys(t.nested, n), keys = E.collapseAll(data, [t.full])[0].keys.filter((k) => given.has(k)).sort();
      tnt.set(keys.join('|'), new Set(keys));
    }
    const oc = new Map(K.collapseAll(data, r.trees).map((c) => [c.keys.slice().sort().join('|'), new Set(c.keys)]));
    const both = [...tnt.keys()].filter((k) => oc.has(k)).length;
    const a = strict(oc.values()), b = strict(tnt.values()), consSame = a.join('|') === b.join('|'), x = r.x;
    done++; if (consSame) consensus++; if (both === tnt.size) allFound++;
    if (x.best === tntBest) same++; else if (x.best < tntBest) shorterOC++; else shorterTNT++;
    rows.push([name, n, lenOf('.tre'), lenOf('.xmult.tre'), tntBest, x.best, x.hits + ' of ' + x.reps, (x.elapsed / 1000).toFixed(1), tnt.size, oc.size, both, b.length, a.length, consSame ? 'yes' : 'no', x.timedOut ? 'time limit' : x.full ? 'tree limit' : x.settled ? '' : 'not settled'].join(','));
    console.log(name.padEnd(14), 'TNT', String(tntBest).padStart(5), ' OpenClade', String(x.best).padStart(5), x.best === tntBest ? ' same length' : x.best < tntBest ? ' OpenClade SHORTER' : ' TNT SHORTER',
      `| trees: TNT ${tnt.size}, OpenClade ${oc.size}, both ${both} | strict consensus`, consSame ? `identical (${a.length} clades)` : `differs (${b.length} vs ${a.length} clades)`, `| ${(x.elapsed / 1000).toFixed(1)} s`, x.timedOut ? '| time limit reached' : x.full ? '| tree limit reached' : '');
  }
  fs.writeFileSync(csv, 'matrix,taxa,tnt_mult,tnt_xmult,tnt_best,openclade_best,openclade_found_in,openclade_seconds,tnt_trees,openclade_trees,trees_in_both,tnt_strict_clades,openclade_strict_clades,strict_identical,note\n' + rows.join('\n') + '\n');
  console.log(`\n${done} matrices compared: same best length on ${same}; OpenClade shorter on ${shorterOC}; TNT shorter on ${shorterTNT}; strict consensus identical on ${consensus}; all of TNT's trees found on ${allFound}`);
  process.exit(0);
})();
