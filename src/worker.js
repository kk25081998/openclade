/* OpenClade — analysis worker. Runs inside a Web Worker (browser) or a
 * worker_threads Worker (Node tests) after parser.js, engine.js, kernel.wasm.js and kernel.js.
 * Messages in:  {cmd:'init', mx, gapMode, charOpts, constraint, slack}, then
 *   {cmd:'rep', index, seed, ratchetIter, collapse, timeLeft}       one independent search replicate
 *   {cmd:'fuse', trees, timeLeft}                                   exchange clades between trees
 *   {cmd:'mix', id, from, to, best, found, pool?, seed, collapse, timeLeft}  search from altered replicate trees
 *   {cmd:'certify', tree, timeLeft}                                every TBR move of the best tree, none skipped
 *   {cmd:'expand', ids, epoch, trees, best, collapse, timeLeft}     equally good trees one TBR move away
 *   {cmd:'resample', indices, method, seed, timeLeft}
 *   {cmd:'bremer', clades, indices, known, startTrees, reps, ratchetIter, seed, timeLeft}
 * Messages out: rep, fused, mixed, certified, expanded, snap, sprogress, support, bprogress, bremer, error.
 * Trees travel in compact form (kernel.js encodeTree). License: GPL-3.0-or-later */
(function (root) {
  'use strict';
  const E = root.OCEngine, K = root.OCKernel;
  let st = null; // { data, ker, constraint, epoch }
  function handle(msg, post) {
    try {
      if (msg.cmd === 'init') {
        const data = E.encode(msg.mx, msg.gapMode, msg.charOpts);
        const ker = new K.Kernel(data, { slack: msg.slack === undefined ? 2 : msg.slack, keepSlack: msg.keepSlack === undefined ? 4 : msg.keepSlack, build: msg.build });
        if (msg.constraint) ker.setConstraint(msg.constraint);
        st = { data, ker, constraint: msg.constraint || null, epoch: -1 };
        return;
      }
      if (!st) throw new Error('worker used before init');
      const { data, ker } = st, x = ker.x, n = data.ntax;
      const deadline = Date.now() + (msg.timeLeft == null ? 60000 : msg.timeLeft);
      let lastSnap = Date.now();
      ker.onTick = () => {
        const now = Date.now();
        if (msg.cmd === 'rep' && now - lastSnap > 1000) { lastSnap = now; post({ type: 'snap', index: msg.index }); }
        return now > deadline;
      };
      x.clearAbort();
      if (msg.cmd === 'rep') {
        x.seed(msg.seed, msg.index, 1);
        const s = x.replicate(msg.ratchetIter, 1, 0);
        if (s < 0) throw new Error(st.constraint && st.constraint.neg && st.constraint.neg.length ? 'No starting tree satisfies the constraints.' : 'The constraints cannot all be satisfied together.');
        const cut = !!x.aborted();
        post({ type: 'rep', index: msg.index, score: cut ? x.score() : s, key: ker.key(msg.collapse), tree: ker.code(), timedOut: cut, evaluations: x.candidates() });
      } else if (msg.cmd === 'fuse') {
        x.seed(msg.seed, 0, 2); x.fuseClear();
        for (const c of msg.trees) { ker.load(K.decode(n, c)); x.fuseAdd(); }
        ker.load(K.decode(n, msg.trees[0]));
        const before = x.score(); let s = x.fuse();
        if (s < before && !x.aborted()) s = x.climb(1);
        const cut = !!x.aborted();
        post({ type: 'fused', score: x.score(), key: ker.key(msg.collapse), tree: ker.code(), timedOut: cut });
      } else if (msg.cmd === 'mix') {
        if (msg.pool) st.mix = { id: msg.id, pool: msg.pool }; // sent once per mixing stage
        const target = msg.best + data.tieTol, pool = st.mix.pool, results = []; let cut = false;
        const all = pool.map((r) => r.tree), misses = pool.filter((r) => r.score > target).map((r) => r.tree);
        const known = pool.filter((r) => r.score <= target).map((r) => r.tree).concat(msg.found); // best trees of different islands
        const few = n > 100 ? 1 : 4, many = n > 100 ? 3 : 15; // above 100 taxa each round is itself many regional searches
        for (let i = msg.from; i < msg.to && !cut; i++) {
          const at = st.mix.id * 1000003 + i, rng = new E.RNG(E.mixSeed(msg.seed, at, 6)), pick = (l) => ker.load(K.decode(n, l[rng.int(l.length)]));
          x.seed(msg.seed, at, 6);
          // Every other round takes a random share of the taxa off a best tree and puts them back one by one.
          // The others exchange clades between trees of different replicates, starting from one that just missed
          // the best score and taking in any trees or other near misses. Then a short search from the result.
          let s;
          if (i % 2 || misses.length < 10) { pick(known); x.reinsert(0.1 + 0.7 * rng.next()); s = x.improve(many, target); } else {
            const near = i % 4 === 2; x.fuseClear();
            for (let j = 0; j < 8; j++) { pick(near ? misses : all); x.fuseAdd(); }
            pick(misses); x.fuse(); s = x.improve(near ? many : few, target);
          }
          if (s < msg.best - data.tieTol) s = x.climb(1);
          cut = !!x.aborted();
          if (!cut) results.push({ score: s, key: ker.key(msg.collapse), tree: ker.code() });
        }
        post({ type: 'mixed', results, timedOut: cut });
      } else if (msg.cmd === 'certify') {
        // the searches skip rearrangements that are very unlikely to be better; here none is skipped
        ker.load(K.decode(n, msg.tree)); x.setSlack(-1, 4 * ker.step);
        x.seed(msg.seed, 0, 7);
        const s = x.climb(1), cut = !!x.aborted();
        x.setSlack(2 * ker.step, 4 * ker.step);
        post({ type: 'certified', score: s, key: ker.key(msg.collapse), tree: ker.code(), timedOut: cut });
      } else if (msg.cmd === 'expand') {
        // The set of trees already seen by this worker is kept between calls: a tree it leaves out was
        // reported for an earlier tree of the same epoch, so merging in order of id gives the same result.
        x.setCollapse(msg.collapse ? 1 : 0); x.outReset(st.epoch !== msg.epoch ? 1 : 0); st.epoch = msg.epoch;
        const results = []; let cut = false;
        for (let i = 0; i < msg.trees.length && !cut; i++) {
          if (i) x.outReset(0);
          ker.load(K.decode(n, msg.trees[i]));
          const s = x.expand(msg.best); cut = !!x.aborted();
          if (cut) break;
          if (s < msg.best - data.tieTol) { // a better tree: climb from it
            x.seed(msg.seed, msg.ids[i], 5); x.climb(1); cut = !!x.aborted();
            results.push({ better: { score: x.score(), key: ker.key(msg.collapse), tree: ker.code() }, items: [] });
          } else results.push({ better: null, items: ker.collected() });
        }
        post({ type: 'expanded', epoch: msg.epoch, results, timedOut: cut });
      } else if (msg.cmd === 'resample') {
        const counts = new Map(), inc = [];
        const inside = new Set(data.hs ? data.hs.blocks.flatMap((b) => b.secs.map((x) => data.colChar[x.j]).filter((c) => c !== b.c)) : []);
        for (let c = 0; c < data.nOrig; c++) if (data.charCols[c].length && !inside.has(c)) inc.push(c);
        let done = 0, last = 0;
        // characters of the matrix are resampled (an ordered character keeps its columns together);
        // each replicate is one random addition sequence with TBR. The user's constraints apply.
        const mult = new Float64Array(data.nOrig), per = new Float64Array(data.nchar);
        for (const i of msg.indices) {
          if (Date.now() > deadline) break;
          const rng = new E.RNG(E.mixSeed(msg.seed, i, 3)); mult.fill(0);
          if (msg.method === 'jackknife') { for (const c of inc) mult[c] = rng.next() < Math.exp(-1) ? 0 : 1; } else for (let q = 0; q < inc.length; q++) mult[inc[rng.int(inc.length)]]++;
          for (let j = 0; j < data.nchar; j++) per[j] = mult[data.colChar[j]];
          if (data.hs) for (const b of data.hs.blocks) for (const x of b.secs) per[x.j] = per[b.j]; // a block goes in or out as one
          ker.setMult(per); x.seed(msg.seed, i, 3);
          const s = x.quick(1);
          if (x.aborted()) break; // cut by the time limit: not counted, so no frequency depends on the clock
          if (s < 0) throw new Error('The constraints cannot all be satisfied together.');
          for (const c of E.clades(ker.tree())) counts.set(c, (counts.get(c) || 0) + 1);
          done++;
          const now = Date.now();
          if (now - last > 400) { last = now; post({ type: 'sprogress', p: { replicate: done, of: msg.indices.length } }); }
        }
        ker.setMult(null);
        post({ type: 'support', counts: [...counts], replicates: done, asked: msg.indices.length });
      } else if (msg.cmd === 'bremer') {
        let last = 0;
        const r = bremer(ker, st.constraint, msg, deadline, function (d, of) { const now = Date.now(); if (now - last > 300) { last = now; post({ type: 'bprogress', p: { replicate: d, of } }); } });
        post({ type: 'bremer', bounds: r.bounds.map(([k, v]) => [k, isFinite(v) ? v : null]), done: r.done, skipped: r.skipped, timedOut: r.timedOut });
      }
    } catch (e) {
      post({ type: 'error', message: String(e && e.message || e) });
    }
  }

  // Bremer support by converse constraints: for each clade, the best tree found that lacks it.
  // Every tree met, here or in the main search, also updates the bound of each other clade it lacks. The searches are
  // heuristic, so a value is an upper bound on the true Bremer support.
  function bremer(ker, constraint, msg, deadline, onProgress) {
    const x = ker.x, n = ker.n, all = msg.clades, bound = new Map(all.map((k) => [k, Infinity]));
    const pos = (constraint && constraint.pos) || [], neg = (constraint && constraint.neg) || [];
    const done = [], skipped = [];
    const lower = (has, s) => { for (const k of all) if (!has.has(k) && s < bound.get(k)) bound.set(k, s); };
    for (const r of msg.known || []) lower(new Set(E.clades(K.decode(n, r.tree))), r.score);
    for (const ci of msg.indices) {
      if (Date.now() > deadline) break;
      ker.setConstraint({ pos, neg: neg.concat([E.cladeTips(all[ci], n)]) });
      let any = false; const found = []; // used only if this clade's search finishes, so that no value depends on the clock
      const note = (s) => found.push([new Set(E.clades(ker.tree())), s]);
      for (let rep = 0; rep < msg.reps && !x.aborted(); rep++) {
        x.seed(msg.seed, ci * 64 + rep, 4);
        let ok = false;
        // first try: the best TBR neighbour of an optimal tree that lacks the clade; then random addition
        if (rep === 0 && msg.startTrees.length) { ker.load(E.rootOn(E.fromNested(n, msg.startTrees[ci % msg.startTrees.length]), 0)); ok = x.scan() >= 0; }
        if (!ok && !x.aborted()) ok = x.wagner() >= 0;
        if (!ok) break; // the clade is enforced by a constraint: no tree lacks it
        any = true;
        let cur = x.climb(1), keep = ker.code(); note(cur);
        for (let it = 0; it < msg.ratchetIter && !x.aborted(); it++) {
          const s = x.ratchet();
          if (x.aborted()) break;
          note(s);
          if (s <= cur) { cur = s; keep = ker.code(); } else ker.load(K.decode(n, keep));
        }
      }
      if (x.aborted()) break;
      for (const [has, s] of found) lower(has, s);
      (any ? done : skipped).push(ci);
      if (onProgress) onProgress(done.length + skipped.length, msg.indices.length);
    }
    ker.setConstraint(constraint || {});
    return { bounds: [...bound], done, skipped, timedOut: done.length + skipped.length < msg.indices.length };
  }

  root.OCWorkerHandle = handle;
  if (typeof root.postMessage === 'function' && typeof root.addEventListener === 'function' && typeof window === 'undefined') {
    root.onmessage = function (ev) { handle(ev.data, function (m) { root.postMessage(m); }); };
  }
})(typeof self !== 'undefined' ? self : globalThis);
