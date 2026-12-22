// End-to-end test of what is new in 0.4, on the built page in jsdom: links that open a matrix, and
// hierarchical characters (Hopkins & St John 2021). The web worker is emulated as in ui_features.js.
const fs = require('fs'), vm = require('vm'), path = require('path');
const { JSDOM } = require('jsdom');
const E = require('../src/engine.js'), P = require('../src/parser.js');
const html = fs.readFileSync(path.join(__dirname, '../dist/openclade.html'), 'utf8');
let pass = 0, fail = 0;
const check = (n, c, x) => { if (c) pass++; else { fail++; console.log('  FAIL', n, x === undefined ? '' : x); } };
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
const NEXUS = '#NEXUS\nbegin data; dimensions ntax=7 nchar=8; format symbols="0123" missing=? gap=-;\nmatrix\nOut 0--00000\nA 11010001\nB 11110001\nC 10011010\nD 10111010\nE 0--01100\nF 0--01101\n;\nend;';
const fetched = [];
function open(hash) { // a fresh page at this address
  const dom = new JSDOM(html, { runScripts: 'dangerously', pretendToBeVisual: true, url: 'https://example.test/openclade/' + (hash || ''),
    beforeParse(win) {
      const blobs = new Map();
      win.URL.createObjectURL = (b) => { const id = 'blob:' + blobs.size; blobs.set(id, b); return id; }; win.URL.revokeObjectURL = () => {};
      Object.assign(win, { TextEncoder, TextDecoder, CompressionStream, DecompressionStream, WebAssembly });
      win.fetch = async (u, o) => {
        fetched.push([u, o]);
        if (/blocked/.test(u)) throw new TypeError('Failed to fetch');
        if (/missing/.test(u)) return { ok: false, status: 404, statusText: 'Not Found', headers: { get: () => null } };
        return { ok: true, status: 200, headers: { get: () => null }, text: async () => (/page/.test(u) ? '<!DOCTYPE html><html></html>' : NEXUS) };
      };
      win.Worker = class {
        constructor(url) {
          this.terminated = false;
          const self = { addEventListener() {}, postMessage: (m) => { if (!this.terminated) setTimeout(() => this.onmessage && this.onmessage({ data: structuredClone(m) }), 0); } };
          self.self = self;
          const ctx = vm.createContext({ self, globalThis: self, Date, Math, JSON, Map, Set, Int32Array, Uint32Array, Uint8Array, Float64Array, Array, Object, Number, String, Error, setTimeout, console, WebAssembly, atob });
          ctx.self = self; vm.runInContext(blobs.get(url).__text, ctx); this.self = self;
        }
        postMessage(m) { setTimeout(() => { try { this.self.onmessage({ data: structuredClone(m) }); } catch (e) { console.log('worker error', e); } }, 0); }
        terminate() { this.terminated = true; }
      };
      const B = win.Blob; win.Blob = class extends B { constructor(parts, opts) { super(parts, opts); this.__text = parts.join(''); } };
      win.navigator.clipboard = { writeText: (t) => { win.__copied = t; return Promise.resolve(); } };
    } });
  const win = dom.window, $ = (id) => win.document.getElementById(id);
  const wait = async (f, ms) => { for (let i = 0; i < (ms || 60000) / 20; i++) { if (f()) return true; await sleep(20); } return false; };
  return { win, $, wait, done: () => wait(() => /Finished/.test($('progText').textContent)), fire: (id, ev) => $(id).dispatchEvent(new win.Event(ev || 'change', { bubbles: true })),
    gap: () => win.document.querySelector('input[name=gap]:checked').value, stat: () => win.document.querySelector('#stats .stat .v').textContent, close: () => win.close() };
}
(async () => {
  // ---- a link to a file, with settings
  let p = open('#matrix=https://github.com/me/repo/blob/main/data/my%20matrix.nex&gap=missing&support=none&seed=4&int=quick&run=1');
  check('a linked matrix loads and runs', await p.done(), p.$('progText').textContent);
  check('GitHub page addresses become the file itself', fetched[0][0] === 'https://raw.githubusercontent.com/me/repo/main/data/my%20matrix.nex', fetched[0]);
  check('nothing about the reader is sent along', fetched[0][1].credentials === 'omit' && fetched[0][1].referrerPolicy === 'no-referrer');
  check('settings from the link', p.gap() === 'missing' && p.$('support').value === 'none' && p.$('seed').value === '4' && p.$('intQuick').checked);
  check('the welcome text and the example stay away', p.$('welcome').hidden && /my matrix\.nex/.test(p.$('dataInfo').textContent) && p.$('sample').value === '');
  p.$('tab-export').click(); await sleep(50);
  p.$('linkAddress').click(); await p.wait(() => p.win.__copied);
  const byAddress = p.win.__copied;
  check('the link to the file keeps the address and only the changed settings', byAddress === 'https://example.test/openclade/#matrix=https://github.com/me/repo/blob/main/data/my%20matrix.nex&gap=missing&int=quick&seed=4&support=none&run=1', byAddress);
  p.win.__copied = null; p.$('linkData').click(); await p.wait(() => p.win.__copied);
  const byData = p.win.__copied, score = p.stat(); p.close();
  // ---- the two copied links give the same analysis back
  for (const [name, link] of [['to the file', byAddress], ['with the matrix in it', byData]]) {
    const n = fetched.length; p = open(link.slice(link.indexOf('#')));
    check(`copied link ${name} runs`, await p.done(), p.$('progText').textContent + p.$('dataInfo').textContent);
    check(`copied link ${name}: same settings and score`, p.gap() === 'missing' && p.$('seed').value === '4' && p.stat() === score, [p.gap(), p.stat(), score]);
    check(`copied link ${name}: ${name === 'to the file' ? 'fetches the file' : 'asks no server for anything'}`, fetched.length - n === (name === 'to the file' ? 1 : 0));
    p.close();
  }
  // ---- things that go wrong
  for (const [hash, re] of [['#matrix=https://blocked.test/a.nex&run=1', /Could not read the file from blocked\.test/], ['#matrix=https://x.test/missing.nex', /404 Not Found/], ['#matrix=https://x.test/page', /is a web page, not a matrix file/],
    ['#matrix=javascript:alert(1)', /starts with https/], ['#matrix=http://x.test/a.nex', /starts with https/], ['#a=zH4sI&run=1', /incomplete or damaged/], ['#a=' + byData.split('#a=')[1].split('&')[0].slice(0, 200), /incomplete or damaged/]]) {
    p = open(hash); await p.wait(() => re.test(p.$('dataInfo').textContent), 3000);
    check('message for ' + hash.slice(0, 40), re.test(p.$('dataInfo').textContent) && !/<|undefined/.test(p.$('dataInfo').textContent), p.$('dataInfo').textContent); p.close();
  }
  p = open('#matrix=https://x.test/<img src=x onerror=alert(1)>.nex'); await p.wait(() => /Taxa/.test(p.$('dataInfo').textContent), 3000);
  check('text from a link is never read as HTML', !p.win.document.querySelector('#dataInfo img'), p.$('dataInfo').innerHTML.slice(0, 200)); p.close();

  // ---- hierarchical characters
  p = open(''); await p.done();
  check('without a link the example runs', /machaeridians/.test(p.$('dataInfo').textContent) && p.gap() === 'inapplicable' && p.$('hierBox').hidden);
  p.$('paste').value = NEXUS; p.$('loadPaste').click(); p.$('gapHier').checked = true; p.fire('gapHier');
  check('the box for dependent characters appears, filled in from the gaps', !p.$('hierBox').hidden && p.$('hierarchy').value === '1=0: 2-3', p.$('hierarchy').value);
  check('implied weights are switched off', p.$('wtImplied').disabled && p.$('wtEqual').checked);
  p.$('support').value = 'none'; p.$('run').click(); await sleep(50); check('a hierarchical search finishes', await p.done(), p.$('progText').textContent);
  const mx = P.parseMatrix(NEXUS), d = E.encode(mx, 'hierarchical', { hierarchy: [{ c: 0, absent: '0', deps: [1, 2] }], alpha: 1 }), sc = new E.Scorer(d);
  let best = Infinity; const rng = new E.RNG(1); for (let i = 0; i < 4000; i++) best = Math.min(best, sc.length(E.rootOn(E.randomTree(7, rng), 0)));
  check('the score is the least there is', Math.abs(parseFloat(p.stat()) - best / d.scoreDiv) < 1e-3, [p.stat(), best / d.scoreDiv]);
  p.$('tab-methods').click();
  check('the methods text describes it', /Hopkins & St John \(2021\), with a scaling factor α of 1: 1 controlling character and the 2 characters that depend on it \(1=0: 2-3;/.test(p.$('methodsText').textContent) && !/MorphyLib|undefined/.test(p.$('methodsText').textContent), p.$('methodsText').textContent.slice(0, 700));
  p.$('tab-export').click(); const ex = Object.fromEntries([...p.win.document.querySelectorAll('#exports .export')].filter((x) => x.querySelector('textarea')).map((x) => [x.querySelector('.lbl').textContent, x.querySelector('textarea').value]));
  const R = ex[Object.keys(ex).find((k) => /^R script/.test(k))];
  check('the R script passes the hierarchy on', /hierarchy <- CharacterHierarchy\("1" = list\(2, 3\)\)/.test(R) && /inapplicable = "hsj", hsj_alpha = 1/.test(R), R.slice(0, 600));
  const saved = JSON.parse(ex['Analysis file: matrix, settings and result, to open in OpenClade and run again']);
  check('the analysis file keeps the settings', saved.form.gap === 'hierarchical' && saved.form.hierarchy === '1=0: 2-3' && saved.form.alpha === '1');
  // the list in words
  const words = () => (p.$('hierPairs').hidden ? null : p.$('hierPairs').textContent), put = (text) => { p.$('hierarchy').value = text; p.fire('hierarchy', 'input'); };
  check('the suggestion is called a guess', /guessed from where the gaps are.*check each one/.test(p.$('hierHint').textContent), p.$('hierHint').textContent);
  check('the pairs are listed in words', /^Where 1.* is 0.*do not apply:/.test(words()) && p.win.document.querySelectorAll('#hierPairs li').length === 2 && !/Doubtful|undefined/.test(words()), words());
  put('5=0: 2'); check('a pair that explains few of the gaps is marked', /Doubtful: this explains only \d+ of its \d+ gaps/.test(words()), words());
  put('1=03: 2'); check('one state means absent', /no state 03/.test(p.$('hierHint').textContent) && words() === null, p.$('hierHint').textContent);
  // mistakes in the box are explained and stop the run
  for (const [text, re] of [['1: 1', /cannot depend on itself/], ['1=0: 2\n4=0: 2', /already depends on character 1/], ['1=0: 99', /numbers from 1 to 8/], ['1=7: 2', /no state 7/], ['1=0: 4\n4=0: 1', /depend on each other/], ['abc', /write it as/]]) {
    p.$('hierarchy').value = text; p.fire('hierarchy', 'input'); p.$('run').click(); await sleep(20);
    check('dependent characters: ' + JSON.stringify(text), re.test(p.$('hierHint').textContent) && /Not started/.test(p.$('progText').textContent), [p.$('hierHint').textContent, p.$('progText').textContent]);
  }
  p.$('hierAuto').click(); check('"Work out again" restores what the gaps say', p.$('hierarchy').value === '1=0: 2-3');
  // in the robustness comparison
  p.$('tab-gaps').click(); p.$('planGapE').checked = false; p.$('planGapH').checked = true; p.$('planK').value = '10'; p.fire('planGapH');
  check('compared with equal weights only', /5 analyses/.test(p.$('planCount').textContent), p.$('planCount').textContent);
  p.$('planK').value = ''; p.fire('planK', 'input'); p.$('planRun').click();
  check('comparison with the hierarchical method', await p.wait(() => /Compared 3 analyses/.test(p.$('progText').textContent)), p.$('progText').textContent);
  p.close();
  console.log(`${pass}/${pass + fail} checks of links and hierarchical characters passed`);
  process.exit(fail ? 1 : 0);
})();
