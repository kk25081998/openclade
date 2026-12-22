/* OpenClade — parallel analysis driver (environment-agnostic).
 * spawn() must return {postMessage(msg), onmessage: fn(msg), terminate()}.
 *
 * Search. Independent replicates 0, 1, 2, ... are handed to workers. Replicate i depends only
 * on (seed, i). Results are *judged* strictly in order of i:
 *   1. The first minReps replicates always run. Their trees are then fused once (Goloboff 1999).
 *   2. From the best tree, every equally good tree that can be reached by TBR rearrangements
 *      through equally good trees is collected ("expanded"), again merged in a fixed order.
 *   3. Each replicate that reaches the best score is checked against that collection.
 *      If its tree is new, it opens another island of trees, which is collected too.
 *   4. Mixing rounds look for islands that independent replicates reach only rarely. In turn: a
 *      random share of the taxa is taken off a best tree and put back one by one; or clades are
 *      exchanged between trees of different replicates, near misses included. Each is followed by
 *      a short search. This goes on until the latest rounds (at least `mix`, and at least half of
 *      all of them) brought no tree that was not known.
 *   5. If the best score has been found by fewer than `hits` independent replicates, the first
 *      mixing is short, more replicates run until it has, and the mixing is repeated with all of them.
 *   6. Last, every TBR rearrangement of the best tree is tried once with its exact score (the
 *      searches skip those that are very unlikely to be better).
 * Workers compute ahead, but nothing is used out of order, so the result is the same on one core
 * or sixteen, and on a slow or a fast computer. Only the time limit (or the user) can cut a
 * search short, and the result then says so.
 * Then: optional bootstrap/jackknife (replicate i goes to worker i mod W) and Bremer support.
 * License: GPL-3.0-or-later */
(function (root) {
  'use strict';
  function options(o) {
    o = Object.assign({ ratchetIter: 20, maxTrees: 25000, seed: 1, timeLimit: 60000, collapse: false, mix: 1000 }, o || {});
    if (!o.hits || o.hits <= 0) { o.hits = 0; o.maxReps = o.maxReps || o.replicates || 5; o.minReps = o.maxReps; }
    else if (!o.maxReps) o.maxReps = Math.max(o.hits * 20, 100);
    o.minReps = Math.max(1, Math.min(o.minReps || 1, o.maxReps));
    return o;
  }
  // The mixing ends after this many rounds, if round number `last` was the last to bring a new tree.
  const mixEnd = (last, mix) => Math.max(last + mix, 2 * last);
  const MIX_BLOCK = 64;
  const MIX_CAP = 20; // give up after this many times `mix` rounds; the result then says that new trees still turned up

  function runParallel(cfg) {
    const E = cfg.engine, K = cfg.kernel || root.OCKernel;
    const opts = options(cfg.opts);
    const n = cfg.mx.taxa.length, W = Math.max(1, cfg.nWorkers || 1), T = opts.timeLimit;
    const t0 = Date.now(), deadline = t0 + T;
    const workers = [];
    let stopped = false, phase = 'search', finalTrees = null;
    const emit = (f, o) => { if (f) f(o); };
    const init = { cmd: 'init', mx: cfg.mx, gapMode: cfg.gapMode, charOpts: cfg.charOpts || null, constraint: cfg.constraint || null, build: cfg.build };
    function spawn() { const w = cfg.spawn(); workers.push(w); w.postMessage(init); return w; }
    function kill(w) { try { w.terminate(); } catch (e) { /* ignore */ } const i = workers.indexOf(w); if (i >= 0) workers.splice(i, 1); }
    function killAll() { for (const w of workers.slice()) kill(w); }
    const fail = (m) => { if (!stopped) { stopped = true; killAll(); emit(cfg.onError, m); } };
    const nested = (code) => E.toNested(K.decode(n, code));

    /* ---- search ---- */
    // implied weights: scores this close are the same fit (see engine setImplied)
    const tol = (cfg.charOpts && cfg.charOpts.concavity) || cfg.gapMode === 'hierarchical' ? E.encode(cfg.mx, cfg.gapMode, cfg.charOpts).tieTol : 0;
    const recs = [];                 // replicate results by index
    let next = 0, cursor = 0;        // next replicate to hand out; replicates 0..cursor-1 are in
    let judged = 0;                  // replicates 0..judged-1 have been judged
    let fuseState = 0;               // 0 = not started, 1 = running, 2 = done
    let best = Infinity, hits = 0, islands = 0, seenBest = Infinity;
    const extras = [];               // better trees that did not come from a replicate; they join the mixing
    let mix = null, mixedAt = -1, mixCapped = false; // current mixing stage; number of replicates in the last finished one
    let certified = -1, certifying = -1; // epoch in which every TBR rearrangement of the best tree has been tried
    let rounds = 0, met = [];        // mixing rounds judged in all; their trees (for Bremer support)
    let epoch = 0, pool = new Set(), trees = [], expNext = 0, expMerged = 0, expBuf = [], full = false;
    let evaluations = 0, cut = false, busy = 0, batch = 1, mixBatch = 1;
    const idle = [];

    function resetPool() { epoch++; pool = new Set(); trees = []; expNext = expMerged = 0; expBuf = []; full = false; islands = 0; mix = null; mixedAt = -1; }
    function add(key, code) {
      if (pool.has(key)) return false;
      if (trees.length >= opts.maxTrees) { full = true; return false; }
      pool.add(key); trees.push(code); if (trees.length >= opts.maxTrees) full = true;
      return true;
    }
    const collecting = () => !full && expMerged < trees.length;
    function newBest(score, key, code) { best = score; hits = 0; resetPool(); add(key, code); islands = 1; }
    const enough = () => judged >= opts.maxReps || (opts.hits > 0 && judged >= opts.minReps && hits >= opts.hits);
    // is it time to mix? At once after the first minReps replicates, and again when the replicates suffice
    const mixDue = () => opts.mix > 0 && (mixedAt < 0 || (enough() && mixedAt !== judged));
    // While more replicates are still to come, a short stage is enough: it is there to find a better score
    const mixNeed = () => (enough() ? opts.mix : Math.ceil(opts.mix / 10));
    const mixRounds = () => Math.min(mixEnd(mix.last, mixNeed()), MIX_CAP * mixNeed());
    function openMix() {
      const count = Math.max(opts.minReps, judged);
      if (mix && mix.epoch === epoch && mix.count === count) return;
      const pool = recs.slice(0, count).map((r) => ({ score: r.score, tree: r.tree })).concat(extras);
      mix = { id: epoch * 2 + (count > opts.minReps ? 1 : 0), epoch, count, pool, best, buf: [], next: 0, judged: 0, last: 0, found: [] };
    }

    // Advances the search as far as the results allow. Everything that decides the result is here.
    function advance() {
      if (stopped || phase !== 'search') return;
      while (recs[cursor]) cursor++;
      for (;;) {
        if (cursor < opts.minReps) return;
        if (fuseState < 2) return; // the pump starts it
        // merge expansions in order
        while (!full && expBuf[expMerged]) {
          const r = expBuf[expMerged]; expBuf[expMerged] = null; expMerged++;
          if (r.better) { newBest(r.better.score, r.better.key, r.better.tree); extras.push(r.better); break; }
          for (const it of r.items) if (!add(it.key, it.code) && full) break;
        }
        if (collecting()) return;
        if (judged < opts.minReps || !(mixDue() || enough())) { // the next replicate
          if (judged >= cursor) return;
          const r = recs[judged++];
          if (r.score < best - tol) { newBest(r.score, r.key, r.tree); hits = 1; }
          else if (r.score <= best + tol) { hits++; if (r.score < best) best = r.score; if (add(r.key, r.tree)) islands++; }
        } else if (mixDue()) { // the next mixing round
          openMix();
          if (mix.judged >= mixRounds()) { mixCapped = mix.judged < mixEnd(mix.last, mixNeed()); mixedAt = judged; continue; }
          const r = mix.buf[mix.judged];
          if (!r) return;
          mix.buf[mix.judged++] = null; rounds++; met.push(r);
          if (r.score < best - tol) { newBest(r.score, r.key, r.tree); extras.push(r); }
          else if (r.score <= best + tol && add(r.key, r.tree)) { islands++; mix.last = mix.judged; mix.found.push({ at: mix.judged - 1, tree: r.tree }); }
        } else if (certified !== epoch) return; // the pump starts it
        else { finish(false); return; }
      }
    }

    function report() {
      if (phase !== 'search' || stopped) return; // the search may have ended while a result was being handled
      let h = 0, done = 0; for (let i = 0; i < recs.length; i++) if (recs[i]) { done++; if (recs[i].score <= seenBest + tol) h++; }
      const a = Math.min(1, done / opts.minReps), b = opts.hits ? Math.min(1, h / opts.hits) : 1;
      let f = 0.6 * a * (0.5 + 0.5 * b);
      if (fuseState === 2) { const q = mix && opts.mix ? mix.judged / mixRounds() : 0, c = trees.length ? expMerged / trees.length : 0; f = 0.6 + 0.1 * (collecting() ? c : 1) + 0.3 * q * (0.5 + 0.5 * b); }
      emit(cfg.onProgress, { phase: collecting() ? 'collect' : fuseState === 2 && mix && mixDue() ? 'mix' : 'search', best: Math.min(best, seenBest), hits: h, reps: done, trees: trees.length, islands, workers: W, fraction: 0.85 * f, elapsed: Date.now() - t0 });
    }

    // Gives a worker something to do. Which worker does what, and when, never affects the result.
    function pump(w) {
      if (stopped || phase !== 'search') return;
      const left = deadline - Date.now();
      if (left <= 0) { cut = true; idle.push(w); if (!busy) finish(true); return; }
      const send = (msg, on) => {
        busy++;
        w.onmessage = (m) => {
          if (stopped || phase !== 'search') return;
          if (m.type === 'snap') { report(); return; }
          if (m.type === 'error') { fail(m.message); return; }
          busy--; if (m.timedOut) cut = true;
          on(m); advance(); report(); pump(w); wake();
        };
        w.postMessage(Object.assign({ timeLeft: left, seed: opts.seed, collapse: opts.collapse }, msg));
      };
      if (cursor >= opts.minReps && fuseState === 0) {
        fuseState = 1;
        // best trees first; one of each
        const list = recs.slice(0, opts.minReps).map((r, i) => [r.score, i, r]).sort((a, b) => a[0] - b[0] || a[1] - b[1]).map((x) => x[2]);
        const seen = new Set(), use = []; for (const r of list) if (!seen.has(r.key) && use.length < 60) { seen.add(r.key); use.push(r); }
        const top = list[0];
        if (use.length < 2 || cfg.opts.fuse === false) { fuseState = 2; newBest(top.score, top.key, top.tree); advance(); pump(w); wake(); return; }
        send({ cmd: 'fuse', trees: use.map((r) => r.tree) }, (m) => {
          fuseState = 2;
          if (!m.timedOut && m.score < top.score - tol) { newBest(m.score, m.key, m.tree); extras.push({ score: m.score, tree: m.tree }); if (best < seenBest) seenBest = best; } else newBest(top.score, top.key, top.tree);
        });
        return;
      }
      if (fuseState === 2 && !full && expNext < trees.length) {
        const ids = []; while (ids.length < batch && expNext < trees.length) ids.push(expNext++);
        const ep = epoch, started = Date.now();
        send({ cmd: 'expand', ids, epoch: ep, trees: ids.map((i) => trees[i]), best }, (m) => {
          const dt = Date.now() - started; batch = Math.max(1, Math.min(64, Math.round(ids.length * 40 / Math.max(1, dt))));
          if (m.epoch !== epoch || m.timedOut) return;
          m.results.forEach((r, i) => { expBuf[ids[i]] = r; if (r.better && r.better.score < seenBest) seenBest = r.better.score; });
        });
        return;
      }
      if (fuseState === 2 && (judged < opts.minReps || mixDue())) {
        openMix();
        // Rounds come in blocks. A block starts from the trees known when the block before the last had been
        // judged, so what a round does cannot depend on how fast the others were.
        const M = mix, end = mixRounds(), block = Math.floor(M.next / MIX_BLOCK), since = (block - 1) * MIX_BLOCK;
        if (M.next < end && M.judged < since) { idle.push(w); return; }
        if (M.next < end) {
          const from = M.next, to = M.next = Math.min(end, from + mixBatch, (block + 1) * MIX_BLOCK), started = Date.now();
          const msg = { cmd: 'mix', id: M.id, from, to, best: M.best, found: M.found.filter((r) => r.at < since).map((r) => r.tree) };
          if (w.mixId !== M.id) { w.mixId = M.id; msg.pool = M.pool; }
          send(msg, (m) => {
            mixBatch = Math.max(1, Math.min(64, Math.round((to - from) * 200 / Math.max(1, Date.now() - started))));
            if (M !== mix || m.timedOut) return;
            m.results.forEach((r, i) => { M.buf[from + i] = r; if (r.score < seenBest) seenBest = r.score; });
          });
          return;
        }
        if (judged >= opts.minReps) { idle.push(w); return; } // the last rounds are being worked on elsewhere
      }
      if (fuseState === 2 && judged >= opts.minReps && !collecting() && !mixDue() && enough() && certified !== epoch) {
        if (certifying === epoch) { idle.push(w); return; }
        const ep = certifying = epoch;
        send({ cmd: 'certify', tree: trees[0] }, (m) => {
          if (ep !== epoch || m.timedOut) return;
          if (m.score < best - tol) { newBest(m.score, m.key, m.tree); extras.push({ score: m.score, tree: m.tree }); if (best < seenBest) seenBest = best; }
          else certified = epoch;
        });
        return;
      }
      // replicates, a limited number ahead of the one being judged
      const ahead = Math.max(opts.minReps, judged) + 2 * W + (judged >> 3);
      if (next < opts.maxReps && next < ahead) {
        const index = next++;
        send({ cmd: 'rep', index, ratchetIter: opts.ratchetIter }, (m) => {
          evaluations = Math.max(evaluations, m.evaluations || 0);
          if (m.score < seenBest) seenBest = m.score;
          recs[index] = m; // a replicate cut by the time limit still has a usable tree; the result is then flagged
        });
        return;
      }
      idle.push(w);
    }
    function wake() { const k = idle.splice(0); for (const w of k) pump(w); }

    function current() { // the best trees known now, for a search that is cut short
      let b = best, list = trees.slice();
      let top = null; for (const r of recs) if (r && (top === null || r.score < top.score)) top = r;
      if (top && (fuseState < 2 || top.score < best - tol)) {
        b = top.score; const seen = new Set(); list = [];
        for (const r of recs) if (r && r.score <= b + tol && !seen.has(r.key)) { seen.add(r.key); list.push(r.tree); }
      }
      let h = 0, used = 0; for (const r of recs) if (r) { used++; if (r.score <= b + tol) h++; }
      return { best: b, list, hits: h, reps: used };
    }
    function finish(early) {
      if (phase !== 'search') return;
      const c = early ? current() : { best, list: trees, hits, reps: judged };
      if (!c.list.length) { fail('The time limit ran out before the first tree was built. Raise the time limit.'); return; }
      phase = 'finish'; killAll();
      finalTrees = { best: c.best, trees: c.list.map(nested) };
      emit(cfg.onTrees, { best: c.best, trees: finalTrees.trees, hits: c.hits, reps: c.reps, repScores: recs.filter(Boolean).slice(0, c.reps).map((r) => r.score),
        islands, full, rounds, settled: !early && opts.hits > 0 && hits >= opts.hits && (full || !mixCapped), collected: !early && !full, timedOut: early, elapsed: Date.now() - t0, workers: W });
      afterTrees();
    }

    /* ---- phases 3 and 4 ---- */
    function afterTrees() {
      if (cfg.support && cfg.support.method && cfg.support.method !== 'none') supportPhase();
      else if (cfg.bremer && cfg.bremer.enabled) bremerPhase();
      else done();
    }
    function supportPhase() {
      phase = 'support';
      const S = cfg.support;
      const Ws = Math.max(1, Math.min(cfg.nWorkers || 1, S.replicates));
      const counts = new Map(); let total = 0, asked = 0, left = Ws;
      const prog = new Array(Ws).fill(0);
      for (let i = 0; i < Ws; i++) {
        const w = spawn();
        const indices = []; for (let r = i; r < S.replicates; r += Ws) indices.push(r);
        w.onmessage = (m) => {
          if (stopped) return;
          if (m.type === 'sprogress') { prog[i] = m.p.replicate; const d = prog.reduce((a, b) => a + b, 0); emit(cfg.onProgress, { phase: S.method, replicate: d, of: S.replicates, fraction: d / S.replicates, workers: Ws }); }
          else if (m.type === 'support') {
            for (const [k, c] of m.counts) counts.set(k, (counts.get(k) || 0) + c);
            total += m.replicates; asked += m.asked; kill(w);
            if (--left === 0) {
              const freq = []; for (const [k, c] of counts) freq.push([k, c / Math.max(1, total)]);
              emit(cfg.onSupport, { freq, replicates: total, method: S.method, timedOut: total < asked });
              if (cfg.bremer && cfg.bremer.enabled) bremerPhase(); else done();
            }
          } else if (m.type === 'error') fail(m.message);
        };
        w.postMessage({ cmd: 'resample', indices, method: S.method, seed: opts.seed, timeLeft: T });
      }
    }
    function bremerPhase() {
      phase = 'bremer';
      const B = cfg.bremer;
      const trees = finalTrees.trees.map((nt) => E.fromNested(n, nt));
      // clades of the strict consensus, largest first so the order is fixed
      const sets = opts.collapse ? K.collapseAll(E.encode(cfg.mx, cfg.gapMode, cfg.charOpts), trees).map((c) => c.keys) : trees.map((t) => E.clades(t));
      const cnt = E.countKeys(sets);
      const clades = [...cnt].filter(([, v]) => v === sets.length).map(([k]) => k).sort();
      if (!clades.length) { emit(cfg.onBremer, { values: [], best: finalTrees.best, timedOut: false, skipped: [] }); done(); return; }
      const Wb = Math.max(1, Math.min(cfg.nWorkers || 1, clades.length));
      // longer trees met during the search: each is a bound for every clade it lacks
      const known = [], seen = new Set();
      for (const r of recs.concat(met)) if (r && r.score > finalTrees.best + tol && !seen.has(r.key)) { seen.add(r.key); known.push({ score: r.score, tree: r.tree }); }
      const bound = new Map(clades.map((k) => [k, Infinity]));
      const skipped = new Set(), finished = new Set(); let left = Wb, timedOut = false;
      const prog = new Array(Wb).fill(0);
      for (let i = 0; i < Wb; i++) {
        const w = spawn();
        const indices = []; for (let r = i; r < clades.length; r += Wb) indices.push(r);
        w.onmessage = (m) => {
          if (stopped) return;
          if (m.type === 'bprogress') { prog[i] = m.p.replicate; const d = prog.reduce((a, b) => a + b, 0); emit(cfg.onProgress, { phase: 'bremer', replicate: d, of: clades.length, fraction: d / clades.length, workers: Wb }); }
          else if (m.type === 'bremer') {
            for (const [k, v] of m.bounds) if (v !== null && v < bound.get(k)) bound.set(k, v);
            for (const ci of m.skipped) skipped.add(clades[ci]);
            for (const ci of m.done) finished.add(clades[ci]);
            if (m.timedOut) timedOut = true;
            kill(w);
            if (--left === 0) {
              // value = extra cost of the best tree found without the clade; searched = its own search ran
              const values = clades.map((k) => ({ key: k, bound: isFinite(bound.get(k)) ? bound.get(k) : null, searched: finished.has(k), enforced: skipped.has(k) }));
              let lowest = Infinity; for (const v of bound.values()) if (v < lowest) lowest = v;
              emit(cfg.onBremer, { values, best: finalTrees.best, lowest: isFinite(lowest) ? lowest : null, timedOut });
              done();
            }
          } else if (m.type === 'error') fail(m.message);
        };
        w.postMessage({ cmd: 'bremer', clades, indices, known: known.filter((_, j) => j % Wb === i), startTrees: finalTrees.trees.slice(0, 8), reps: B.reps || 2, ratchetIter: B.ratchetIter || 0, seed: opts.seed, timeLeft: B.timeLimit || T });
      }
    }
    function done() { phase = 'done'; killAll(); emit(cfg.onDone, {}); }

    if (n < 4) { // one possible tree
      const data = E.encode(cfg.mx, cfg.gapMode, cfg.charOpts), nt = n === 3 ? [0, [1, 2]] : n === 2 ? [0, 1] : 0;
      setTimeout(() => {
        if (stopped) return;
        phase = 'finish'; finalTrees = { best: n > 1 ? new E.Scorer(data).length(E.fromNested(n, nt)) : 0, trees: [nt] };
        emit(cfg.onTrees, { best: finalTrees.best, trees: finalTrees.trees, hits: 1, reps: 1, repScores: [finalTrees.best], islands: 1, full: false, settled: true, collected: true, timedOut: false, elapsed: 0, workers: 1 });
        done();
      }, 0);
    } else for (let i = 0; i < W; i++) pump(spawn());

    return {
      stop: function () { // best trees so far
        let snap = finalTrees;
        if (!snap) { const c = current(); snap = { best: c.best, trees: c.list.map(nested) }; }
        stopped = true;
        killAll();
        return snap;
      },
      nWorkers: W,
    };
  }

  // A "worker" that runs in the calling thread, for scripts and tests: runs everything on one core.
  function localSpawn(handle) {
    return function () {
      const w = { onmessage: null, dead: false, terminate: () => { w.dead = true; } };
      let q = Promise.resolve();
      w.postMessage = (m) => { q = q.then(() => { if (!w.dead) handle(m, (x) => { q = q.then(() => { if (!w.dead && w.onmessage) w.onmessage(x); }); }); }); };
      return w;
    };
  }
  const api = { runParallel, options, mixEnd, localSpawn };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  root.OCParallel = api;
})(typeof globalThis !== 'undefined' ? globalThis : this);
