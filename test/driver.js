// Shared by tests and scripts: runs the parallel driver with real worker_threads (as the browser does with Web Workers).
const path = require('path');
const { Worker } = require('worker_threads');
const E = require('../src/engine.js');
const K = require('../src/kernel.js');
const { runParallel } = require('../src/parallel.js');
const src = (f) => JSON.stringify(path.join(__dirname, '../src', f));
const code = `
const { parentPort } = require('worker_threads');
globalThis.OCEngine = require(${src('engine.js')}); globalThis.OCKernel = require(${src('kernel.js')});
require(${src('worker.js')});
parentPort.on('message', (m) => globalThis.OCWorkerHandle(m, (x) => parentPort.postMessage(x)));
`;
function spawn() {
  const w = new Worker(code, { eval: true });
  const wrap = { onmessage: null, postMessage: (m) => w.postMessage(m), terminate: () => w.terminate() };
  w.on('message', (m) => wrap.onmessage && wrap.onmessage(m));
  w.on('error', (e) => console.log('worker error', e));
  return wrap;
}
// cfg: { mx, gapMode, charOpts, constraint, opts, support, bremer }; resolves to { trees, support, bremer, error, progress }
function run(cfg, nWorkers, stopAfter) {
  return new Promise((resolve) => {
    const out = { progress: 0 };
    const h = runParallel(Object.assign({ engine: E, kernel: K, spawn, nWorkers: nWorkers || 1,
      onProgress: () => out.progress++, onTrees: (r) => { out.trees = r; }, onSupport: (s) => { out.support = s; }, onBremer: (b) => { out.bremer = b; },
      onError: (e) => { out.error = e; resolve(out); }, onDone: () => resolve(out) }, cfg));
    if (stopAfter) setTimeout(() => { out.stopped = h.stop(); resolve(out); }, stopAfter);
  });
}
module.exports = { run, spawn };
