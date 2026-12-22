// Random trees of the 31 benchmark matrices, one group of hierarchical characters at a time, scored
// with TreeSearch's code (compiled by run.sh) and with OpenClade. Run it through run.sh.
const fs = require('fs'), path = require('path'), { execFileSync } = require('child_process');
const E = require('../../src/engine.js'), P = require('../../src/parser.js');
const D = process.env.DATASETS, prog = process.argv[2], TREES = 20;
const rng = new E.RNG(77), input = [], mine = [], where = [];
let withGaps = 0, blocks = 0, deps = 0, nested = 0, several = 0;
for (const f of fs.readdirSync(D).filter((x) => x.endsWith('.nex'))) {
  const mx = P.parseMatrix(fs.readFileSync(path.join(D, f), 'utf8')), h = P.findHierarchy(mx, 0.9), n = mx.taxa.length;
  withGaps += h.withGaps;
  const trees = Array.from({ length: TREES }, () => E.rootOn(E.randomTree(n, rng), 0));
  for (const alpha of [1, 0.5]) {
    const d = E.encode(mx, 'hierarchical', { hierarchy: h.blocks, alpha });
    for (const b of d.hs.blocks) {
      if (alpha === 1) { blocks++; deps += b.secs.length; }
      // TreeSearch's code takes groups of two levels, without the extra "form" character that OpenClade
      // adds when the controlling character has several present states: leave out the first, drop the second
      if (h.blocks.some((x) => x.c === b.c && x.deps.some((c) => h.blocks.some((y) => y.c === c)))) { if (alpha === 1) nested++; continue; }
      const forms = b.secs.some((s) => d.colChar[s.j] === b.c), secs = b.secs.filter((s) => d.colChar[s.j] !== b.c), w = b.change * alpha / secs.length;
      if (forms && alpha === 1) several++;
      if (!secs.length || (forms && Math.abs(w - Math.round(w)) > 1e-9)) continue; // the share must stay a whole number of units
      const bb = Object.assign({}, b, { secs: forms ? secs.map((s) => Object.assign({}, s, { w: Math.round(w) })) : secs });
      let s = `${n} ${secs.length} ${alpha} 12\n`;
      for (let t = 0; t < n; t++) s += [b.only[t] === 3 ? 6 : b.only[t] === 1 ? 2 : 4].concat(secs.map((x) => (x.sets[t] ? x.sets[t] * 2 : (1 << 12) - 2))).join(' ') + '\n';
      s += trees.length + '\n';
      for (const t of trees) {
        const post = E.postorder(t, []);
        for (const v of post) s += `${v} ${t.left[v]} ${t.right[v]}\n`;
        mine.push(E.blockCost(bb, t, n, post) / b.change); where.push(`${f} character ${b.c + 1}, alpha ${alpha}`);
      }
      input.push(s);
    }
  }
}
const theirs = execFileSync(prog, { input: input.length + '\n' + input.join(''), maxBuffer: 1e9 }).toString().trim().split('\n').map(Number);
let same = 0, lower = 0, higher = 0, max = 0, sum = 0;
theirs.forEach((x, i) => { const d = x - mine[i]; if (Math.abs(d) < 1e-6) same++; else if (d > 0) { lower++; max = Math.max(max, d); sum += d; } else { if (higher++ < 5) console.log('OpenClade higher:', where[i], mine[i], x); } });
console.log(`characters with gaps ${withGaps}; groups found ${blocks}, holding ${deps} dependent characters; nested groups left out ${nested}; groups whose controlling character has several present states ${several}`);
console.log(`scores compared ${mine.length}: identical ${same}, OpenClade lower ${lower} (by ${(sum / Math.max(1, lower)).toFixed(3)} on average, at most ${max.toFixed(3)}), OpenClade higher ${higher}`);
process.exit(theirs.length !== mine.length || higher ? 1 : 0);
