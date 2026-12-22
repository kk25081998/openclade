// The layout of 0.5 on the built page in jsdom: the matrix beside the tree, the settings lines, titles,
// exports and dropped files. A stand-in canvas records what is drawn. The web worker is emulated as in ui_features.js.
const fs = require('fs'), vm = require('vm'), path = require('path');
const { JSDOM } = require('jsdom');
const E = require('../src/engine.js'), P = require('../src/parser.js');
const html = fs.readFileSync(path.join(__dirname, '../dist/openclade.html'), 'utf8');
let pass = 0, fail = 0;
const check = (n, c, x) => { if (c) pass++; else { fail++; console.log('  FAIL', n, x === undefined ? '' : x); } };
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
const NEXUS = '#NEXUS\nbegin data; dimensions ntax=7 nchar=8; format symbols="0123" missing=? gap=-;\nmatrix\nOut 0--0?000\nA 11010001\nB 11110001\nC 1001(01)010\nD 10111010\nE 0--01100\nF 0--01101\n;\nend;\nbegin assumptions; typeset * t = ord: 6; end;';
const blobs = new Map(), drawn = [];
const dom = new JSDOM(html, { runScripts: 'dangerously', pretendToBeVisual: true, url: 'https://example.test/openclade/',
  beforeParse(win) {
    win.URL.createObjectURL = (b) => { const id = 'blob:' + blobs.size; blobs.set(id, b); return id; }; win.URL.revokeObjectURL = () => {};
    Object.assign(win, { TextEncoder, TextDecoder, CompressionStream, DecompressionStream, WebAssembly });
    win.CanvasRenderingContext2D = class {};
    win.HTMLCanvasElement.prototype.getContext = () => ({ globalAlpha: 1, setTransform() {}, clearRect() { drawn.length = 0; }, fillText() {}, measureText: (t) => ({ width: t.length * 7 }), fillRect(x, y, w, h) { drawn.push({ x, y, w, h, a: this.globalAlpha }); } });
    win.HTMLAnchorElement.prototype.click = function () {};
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
  } });
const win = dom.window, doc = win.document, $ = (id) => doc.getElementById(id);
const wait = async (f, ms) => { for (let i = 0; i < (ms || 60000) / 20; i++) { if (f()) return true; await sleep(20); } return false; };
const done = () => wait(() => !$('progress').hidden && /^(Finished|Compared)/.test($('progText').textContent));
const fire = (el, ev, extra) => el.dispatchEvent(Object.assign(new win.Event(ev, { bubbles: true, cancelable: true }), extra || {}));
const set = (id, v, ev) => { $(id).value = v; fire($(id), ev || 'input'); };
const painted = () => { fire($('cells'), 'scroll'); return drawn.filter((r) => r.h !== 3); }; // without the ticks of the header
const lastFile = () => [...blobs.values()].pop().__text;
(async () => {
  check('no other site is asked for fonts', !/fonts\.g(oogleapis|static)\.com/.test(html) && /font\/woff2;base64/.test(html));
  check('the example runs', await done(), $('progText').textContent);
  check('the result is the heading', $('h-res').textContent === '5 shortest trees, 79 steps', $('h-res').textContent);

  // ---- a matrix before its analysis
  $('paste').value = NEXUS; $('loadPaste').click();
  const mx = P.parseMatrix(NEXUS), filled = mx.cells.flat().filter((c) => c !== '?').length, two = mx.cells.flat().filter((c) => Array.isArray(c) && c.length === 2).length;
  check('test matrix holds a ? and a cell with two states', two === 1 && filled === 55);
  check('heading before the analysis', $('h-res').textContent === 'Matrix loaded, no tree yet' && $('progress').hidden);
  check('nothing to choose or save before the analysis', $('pane-tree').classList.contains('raw') && $('figSvg').disabled);
  const names = () => [...$('treebox').querySelectorAll('text')].filter((t) => mx.taxa.includes(t.textContent)).map((t) => [t.textContent, +t.getAttribute('y')]);
  check('taxa in file order', names().map((x) => x[0]).join() === mx.taxa.join(), names());
  check('every cell but ? is drawn, one mark per state', painted().length === filled + two, drawn.length);

  // ---- the settings lines
  const v = (id) => $(id).textContent;
  check('values at the start', v('vGap') === 'Inapplicable' && v('vWt') === 'Equal' && v('vChar') === '1 ordered' && v('vOut') === 'Out' && v('vSup') === 'Bootstrap, 100' && v('vCon') === 'None' && v('vMore') === '15 min, 25,000 trees', ['vGap', 'vWt', 'vChar', 'vOut', 'vSup', 'vCon', 'vMore'].map(v));
  $('wtImplied').click(); set('concavity', '6'); check('weighting line', v('vWt') === 'Implied, k = 6', v('vWt'));
  $('gapHier').click(); check('gap line', v('vGap') === 'Hierarchical, α = 1' && v('vWt') === 'Equal', [v('vGap'), v('vWt')]);
  $('gapInapp').click();
  set('ordered', '6 x'); check('a mistake shows on its line', v('vChar') === 'Check the numbers' && $('vChar').classList.contains('bad'), v('vChar')); set('ordered', '');
  set('constraints', 'A, B\nnot: C, D'); check('constraint line', v('vCon') === '2 groups', v('vCon')); set('constraints', '');
  set('support', 'none', 'change'); $('bremer').click(); check('support line', v('vSup') === 'Bremer', v('vSup')); $('bremer').click(); check('no support', v('vSup') === 'None', v('vSup'));
  set('timeLimit', '60'); set('seed', '7'); check('limits line', v('vMore') === '60 s, 25,000 trees, seed 7', v('vMore'));
  set('outgroup', '1', 'change'); check('outgroup line', v('vOut') === 'A', v('vOut')); set('outgroup', '0', 'change');
  check('the same settings in one line, for phones', /^Gaps inapplicable, equal weights, standard search\.$/.test(v('setsNow')), v('setsNow'));

  // ---- the matrix beside the tree
  $('run').click(); check('run finishes', await done(), $('progText').textContent); await sleep(1100);
  check('one matrix row per tip, in the order of the tree', (() => { const rows = [...new Set(painted().filter((r) => r.h > 1.5).map((r) => Math.round(r.y)))]; return names().length === 7 && rows.length >= 7 && names().every(([, y], i) => rows.some((q) => Math.abs(q - (y - 14.5)) <= 1) && (i === 0 || y > names()[i - 1][1])); })(), names());
  check('all cells are drawn', painted().length === filled + two, drawn.length);
  check('cells keep their taxon', (() => { // the dashes of the first controlled character are in the rows of Out, E and F
    const cw = 15, dash = painted().filter((r) => r.h === 1.5 && Math.floor(r.x / cw) === 1).map((r) => Math.round(r.y + 0.75)), want = names().filter((x) => ['Out', 'E', 'F'].includes(x[0])).map((x) => Math.round(x[1] - 4.5));
    return dash.sort((a, b) => a - b).join() === want.sort((a, b) => a - b).join(); })(), painted().filter((r) => r.h === 1.5));
  const box = { left: 0, top: 0 }; $('cells').getBoundingClientRect = () => box;
  const yOf = (t) => names().find((x) => x[0] === t)[1] - 4.5;
  fire($('cells'), 'mousemove', { clientX: 15 * 1 + 5, clientY: yOf('E') });
  check('a cell is named under the pointer', /^2\. Character 2E: does not apply/.test($('cellTip').textContent) && !$('cellTip').hidden, $('cellTip').textContent);
  fire($('cells'), 'mousemove', { clientX: 15 * 4 + 5, clientY: yOf('C') }); check('two states', /state 0 or state 1/.test($('cellTip').textContent), $('cellTip').textContent);
  fire($('cells'), 'mousemove', { clientX: 15 * 4 + 5, clientY: yOf('Out') }); check('unknown', /unknown/.test($('cellTip').textContent), $('cellTip').textContent);
  fire($('cells'), 'click', { clientX: 5, clientY: yOf('A') });
  check('a click colours the tree', $('mapChar').value === '0' && /^1\. Character 1/.test($('charInfo').textContent.trim()), $('mapChar').value);
  const strokes = [...$('treebox').querySelectorAll('line')].map((l) => l.getAttribute('stroke'));
  check('branches take the colours of the states', strokes.includes('var(--s0)') && strokes.includes('var(--s1)') && !strokes.includes('var(--ink)'), [...new Set(strokes)]);
  check('the other columns step back', painted().filter((r) => r.x >= 15).every((r) => r.a < 0.31) && drawn.filter((r) => r.x < 15 && r.h > 3).every((r) => r.a === 1));
  fire($('cells'), 'keydown', { key: 'ArrowRight' }); check('arrow key: next character', $('mapChar').value === '1', $('mapChar').value);
  fire($('cells'), 'keydown', { key: 'Escape' }); check('escape: no character', $('mapChar').value === '-1', $('mapChar').value);

  // ---- what is saved is what is shown
  const rects = (svg) => (svg.match(/<rect /g) || []).length - 1; // without the background
  $('figSvg').click(); check('a saved figure holds the matrix', rects(lastFile()) === filled + two, rects(lastFile()));
  check('a saved figure has no page variables', !/var\(/.test(lastFile()));
  $('figPdf').click(); check('PDF too', /^%PDF/.test(lastFile()) && lastFile().length > 2000);
  $('showCells').click(); check('without the matrix', $('cells').hidden); $('figSvg').click(); check('then the figure is the tree alone', rects(lastFile()) === 0, rects(lastFile())); $('showCells').click();

  // ---- exports, phones, files dropped anywhere
  // on a phone tree and matrix scroll as one: each column keeps its full width, or the matrix covers the names
  check('on a phone the matrix starts after the names', /\.plate\.with \{ grid-template-columns: max-content max-content;/.test(html));
  $('tab-export').click(); const view = doc.querySelector('[data-view]'), text = $(view.dataset.view);
  check('texts are closed at first', text.hidden && text.value.length > 10); view.click(); check('and open on request', !text.hidden && view.textContent === 'Hide' && view.getAttribute('aria-expanded') === 'true');
  $('setsToggle').click(); check('settings unfold on a phone', doc.body.classList.contains('sets-open') && $('setsToggle').textContent === 'Done');
  fire(doc.body, 'dragover', { dataTransfer: { types: ['Files'], files: [] } }); check('the page says it takes the file', doc.body.classList.contains('dropping'));
  fire($('results'), 'drop', { dataTransfer: { types: ['Files'], files: [new win.File([NEXUS], 'dropped.nex')] } });
  check('a file dropped on the results is opened', await wait(() => /dropped\.nex/.test($('dataInfo').textContent), 5000) && !doc.body.classList.contains('dropping'));
  console.log(`${pass}/${pass + fail} checks of the layout passed`);
  process.exit(fail ? 1 : 0);
})();
