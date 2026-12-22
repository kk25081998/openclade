/* OpenClade — wrapper around the WebAssembly search kernel (src/kernel/kernel.c).
 * A Kernel holds one encoded matrix (from engine.encode) and one current tree.
 * Scores have the same units as engine.js, which stays the reference for them.
 * License: GPL-3.0-or-later */
(function (root) {
  'use strict';
  const E = root.OCEngine || (typeof require !== 'undefined' ? require('./engine.js') : null);
  const W = root.OCKernelWasm || (typeof require !== 'undefined' ? require('./kernel.wasm.js') : null);
  const mods = {};
  function bytes(b64) {
    if (typeof Buffer !== 'undefined') return new Uint8Array(Buffer.from(b64, 'base64'));
    const s = atob(b64), a = new Uint8Array(s.length);
    for (let i = 0; i < s.length; i++) a[i] = s.charCodeAt(i);
    return a;
  }
  // The build with SIMD where the browser supports it, otherwise the same code without. Same results.
  function moduleFor(which) {
    if (mods[which]) return mods[which];
    const b = bytes(W[which]);
    if (which === 'simd' && !WebAssembly.validate(b)) return null;
    return (mods[which] = new WebAssembly.Module(b));
  }
  function available() {
    try { return typeof WebAssembly !== 'undefined' && !!(moduleFor('simd') || moduleFor('base')); } catch (e) { return false; }
  }

  // Taxon sets as masks. A set that contains tip 0 (the root tip) is replaced by its complement,
  // the same split of the taxa. Sets that hold on every tree are dropped.
  function masks(list, n) {
    const out = [];
    for (const tips of list || []) {
      const s = new Uint8Array(n); for (const x of tips) s[x] = 1;
      if (s[0]) for (let i = 0; i < n; i++) s[i] = s[i] ? 0 : 1;
      let k = 0; for (let i = 0; i < n; i++) k += s[i];
      if (k > 1 && k < n - 1) out.push(s);
    }
    return out;
  }

  function Kernel(data, opts) {
    opts = opts || {};
    const n = data.ntax, nc = data.nchar;
    if (n < 4) throw new Error('The search kernel needs at least four taxa');
    this.data = data; this.n = n; this.m = 2 * n - 1;
    this.onTick = null; // (phase, best) -> true to stop
    const self = this;
    const mod = opts.build ? moduleFor(opts.build) : moduleFor('simd') || moduleFor('base');
    this.x = new WebAssembly.Instance(mod, { env: { tick: (phase, best) => (self.onTick && self.onTick(phase, best) ? 1 : 0) } }).exports;
    const x = this.x;
    const grp = new Int32Array(nc);
    for (let g = 0; g < data.nGroups; g++) for (let q = 0; q < data.gLen[g]; q++) grp[data.gCol[g] + q] = g;
    const cols = new Int32Array(4 * nc), tips = new Int32Array(nc * n);
    for (let j = 0; j < nc; j++) {
      cols[4 * j] = data.isNA[j]; cols[4 * j + 1] = data.regionFree[j]; cols[4 * j + 2] = grp[j]; cols[4 * j + 3] = data.colChar[j];
      for (let t = 0; t < n; t++) tips[j * n + t] = data.tips[t * nc + j];
    }
    const iw = data.iw, F = iw ? iw.F : new Float64Array(2);
    // typical cost of one step, the scale for "slightly worse" in tree drifting
    let unit = 0, cnt = 0; for (let j = 0; j < nc; j++) if (data.baseW[j] > 0) { unit += data.baseW[j]; cnt++; }
    unit = cnt ? unit / cnt : 1; if (iw) unit *= iw.F[1] / 4;
    const hs = data.hs && data.hs.blocks.length ? data.hs : null;
    if (hs) { for (let j = 0; j < nc; j++) cols[4 * j] = hs.inBlock[j]; unit = data.scoreDiv; }
    x.init(this.put(Int32Array.from([n, nc, iw ? 1 : 0, data.nGroups, F.length, data.nOrig, hs ? hs.blocks.length : 0])), this.put(cols), this.put(tips), this.put(Float64Array.from(data.baseW)),
      this.put(F), this.put(iw ? iw.min : new Int32Array(data.nGroups + 1)), data.tieTol, unit);
    if (hs) this.setBlocks(hs.blocks);
    this.multPtr = x.alloc(8 * (nc + 1));
    this.treePtr = x.tree();
    // Skipping rearrangements by the screening score (inapplicable-type columns only), in units of one
    // average step; null = never skip. `slack`: climbs inside a replicate (its last climb never skips).
    // `keepSlack`: looking for equally good trees. Among 490,000 equally good TBR neighbours on 11
    // matrices the screening scores differed by 3 steps at most (test/collect_slack.js).
    const step = this.step = (iw ? 4 : 1) * unit, sl = (v) => (v == null ? -1 : v * step);
    x.setSlack(sl(opts.slack), sl(opts.keepSlack));
  }
  Kernel.prototype.put = function (a) {
    const p = this.x.alloc(a.byteLength + 8);
    new a.constructor(this.x.memory.buffer, p, a.length).set(a);
    return p;
  };
  // hierarchical characters: see src/kernel/hier.h
  Kernel.prototype.setBlocks = function (blocks) {
    const n = this.n, hdr = [], cost = [], tip = [];
    for (const b of blocks) {
      if (b.secs.length > 128) throw new Error('A character may control at most 128 others');
      let planes = 1; // states of each dependent character numbered from 0
      const maps = b.secs.map((s) => { let u = 0; for (const x of s.sets) u |= x; const mp = []; for (let q = 0; q < 32; q++) if (u >>> q & 1) mp.push(q); planes = Math.max(planes, mp.length); return mp; });
      hdr.push(planes, b.j, b.secs.length);
      cost.push(b.change); for (let j = 0; j < 128; j++) cost.push(j < b.secs.length ? b.secs[j].w : 0);
      for (let t = 0; t < n; t++) { tip.push(b.only[t]); b.secs.forEach((s, j) => { let y = 0; maps[j].forEach((q, i) => { if (s.sets[t] >>> q & 1) y |= 1 << i; }); tip.push(y); }); }
    }
    this.x.setBlocks(this.put(Int32Array.from(hdr)), this.put(Float64Array.from(cost)), this.put(Int32Array.from(tip)));
  };
  Kernel.prototype.setConstraint = function (c) {
    const pos = masks(c && c.pos, this.n), neg = masks(c && c.neg, this.n);
    const a = new Uint8Array((pos.length + neg.length) * this.n);
    pos.concat(neg).forEach((s, i) => a.set(s, i * this.n));
    this.x.setConstraint(pos.length, neg.length, this.put(a));
    return pos.length + neg.length > 0;
  };
  // trees go in and out as engine Tree objects rooted on tip 0
  Kernel.prototype.load = function (t) {
    const a = new Int32Array(this.x.memory.buffer, this.treePtr, 3 * this.m + 1), m = this.m;
    a.set(t.left, 0); a.set(t.right, m); a.set(t.parent, 2 * m); a[3 * m] = t.root;
    this.x.touch();
    return this;
  };
  Kernel.prototype.tree = function () {
    const a = new Int32Array(this.x.memory.buffer, this.treePtr, 3 * this.m + 1), m = this.m, t = new E.Tree(this.n);
    t.left.set(a.subarray(0, m)); t.right.set(a.subarray(m, 2 * m)); t.parent.set(a.subarray(2 * m, 3 * m)); t.root = a[3 * m];
    for (let v = 0; v < this.n; v++) { t.left[v] = -1; t.right[v] = -1; }
    t.parent[t.root] = -1;
    return t;
  };
  Kernel.prototype.setMult = function (perColumn) { // factors on the base weights, or null
    if (!perColumn) { this.x.setMult(0); return; }
    new Float64Array(this.x.memory.buffer, this.multPtr, this.data.nchar).set(perColumn);
    this.x.setMult(this.multPtr);
  };
  // Equally good trees collected since the last reset: [{key, code}], code = compact Int32Array
  Kernel.prototype.collected = function () {
    const c = this.x.outCount(), rec = 3 + 2 * (this.n - 1), p = this.x.outPtr(), out = [];
    if (!c) return out;
    const a = new Int32Array(this.x.memory.buffer, p, c * rec);
    for (let i = 0; i < c; i++) out.push({ key: keyText(a[i * rec], a[i * rec + 1]), code: a.slice(i * rec + 2, (i + 1) * rec) });
    return out;
  };
  const keyText = (lo, hi) => (hi >>> 0).toString(36) + '.' + (lo >>> 0).toString(36);
  // identity of the current tree: with collapse, trees that are the same once unsupported branches are collapsed share it
  Kernel.prototype.key = function (collapse) { const lo = this.x.key(collapse ? 1 : 0); return keyText(lo, this.x.keyHi()); };
  Kernel.prototype.code = function () { // compact form of the current tree
    const a = new Int32Array(this.x.memory.buffer, this.treePtr, 3 * this.m + 1), n = this.n, m = this.m, c = new Int32Array(1 + 2 * (n - 1));
    c[0] = a[3 * m];
    for (let v = n; v < m; v++) { c[1 + 2 * (v - n)] = a[v]; c[2 + 2 * (v - n)] = a[m + v]; }
    return c;
  };
  function encodeTree(t) { // Tree rooted on tip 0 -> compact form
    const n = t.n, c = new Int32Array(1 + 2 * (n - 1)); c[0] = t.root;
    for (let v = n; v < 2 * n - 1; v++) { c[1 + 2 * (v - n)] = t.left[v]; c[2 + 2 * (v - n)] = t.right[v]; }
    return c;
  }
  function decode(n, code) { // compact form -> Tree
    const t = new E.Tree(n);
    t.root = code[0];
    for (let v = n; v < 2 * n - 1; v++) { const l = code[1 + 2 * (v - n)], r = code[2 + 2 * (v - n)]; t.left[v] = l; t.right[v] = r; t.parent[l] = v; t.parent[r] = v; }
    t.parent[t.root] = -1;
    return t;
  }
  // Same result as engine.collapseAll, with the kernel deciding which branches are supported.
  // Falls back to the engine where the kernel cannot run.
  function collapseAll(data, trees) {
    if (trees.length < 20 || data.ntax < 4 || !available()) return E.collapseAll(data, trees);
    let ker; try { ker = new Kernel(data); } catch (e) { return E.collapseAll(data, trees); }
    const p = ker.x.supported(), m = ker.m, seen = new Map(), list = [];
    trees.forEach((t, i) => {
      const id = ker.load(t).key(true);
      if (seen.has(id)) { list[seen.get(id)].from.push(i); return; }
      seen.set(id, list.length);
      const sup = new Uint8Array(ker.x.memory.buffer, p, m).slice();
      const rec = E.collapseFrom(t, sup); rec.from = [i];
      list.push(rec);
    });
    return list;
  }
  const api = { collapseAll, Kernel, decode, encodeTree, available, masks };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  root.OCKernel = api;
})(typeof self !== 'undefined' ? self : globalThis);
