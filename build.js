// Builds the single-file app: inlines parser, engine and example matrices.
const fs = require('fs');
const D = process.env.DATASETS;
const samples = [
  ['Vinther2008', 'Vinther et al. 2008, machaeridians (23 taxa)', 'Vinther, J., Van Roy, P. & Briggs, D. E. G. 2008. Machaeridians are Palaeozoic armoured annelids. Nature 451: 185–188.'],
  ['Longrich2010', 'Longrich et al. 2010, pachycephalosaurs (20 taxa)', 'Longrich, N. R., Sankey, J. & Tanke, D. 2010. Texacephale langstoni, a new genus of pachycephalosaurid from the upper Campanian Aguja Formation, Texas. Cretaceous Research 31: 274–284.'],
  ['Sansom2010', 'Sansom et al. 2010, jawless vertebrates (23 taxa)', 'Sansom, R. S., Freedman, K., Gabbott, S. E., Aldridge, R. J. & Purnell, M. A. 2010. Taphonomy and affinity of an enigmatic Silurian vertebrate, Jamoytius kerwoodi. Palaeontology 53: 1393–1409.'],
  ['OLeary1999', "O'Leary & Geisler 1999, Cetacea in Mammalia (40 taxa)", "O'Leary, M. A. & Geisler, J. H. 1999. The position of Cetacea within Mammalia: phylogenetic analysis of morphological data from extinct and extant taxa. Systematic Biology 48: 455–490."],
  ['Aria2015', 'Aria et al. 2015, stem arthropods (35 taxa)', 'Aria, C., Caron, J.-B. & Gaines, R. 2015. A large new leanchoiliid from the Burgess Shale and the influence of inapplicable states on stem arthropod phylogeny. Palaeontology 58: 629–660.'],
].map(([f, label, citation]) => ({ label, citation, text: fs.readFileSync(D + '/' + f + '.nex', 'utf8') }));
const VERSION = require('./package.json').version;
let html = fs.readFileSync('src/app.html', 'utf8').split('{{VERSION}}').join(VERSION).split('{{SITE}}').join('https://kartikkhosa.com/openclade/');
// The two typefaces are built into the pages, so that no page asks another site for a font.
const face = (family, file, style, weight) => `@font-face{font-family:"${family}";font-style:${style};font-weight:${weight};font-display:swap;src:url(data:font/woff2;base64,${fs.readFileSync('src/fonts/' + file + '.woff2').toString('base64')}) format("woff2")}`;
const FONTS = [face('National Park', 'national-park-normal', 'normal', '400 700'), face('OpenClade Text', 'openclade-text-normal', 'normal', '400 700'), face('OpenClade Text', 'openclade-text-italic', 'italic', '400 600')].join('\n');
html = html.split('{{FONTS}}').join(FONTS);
const safe = (s) => s.replace(/<\/script/gi, '<\\/script');
html = html.split('{{PARSER}}').join(safe(fs.readFileSync('src/parser.js', 'utf8')))
  .split('{{ENGINE}}').join(safe(fs.readFileSync('src/engine.js', 'utf8')))
  .split('{{WASM}}').join(safe(fs.readFileSync('src/kernel.wasm.js', 'utf8')))
  .split('{{KERNEL}}').join(safe(fs.readFileSync('src/kernel.js', 'utf8')))
  .split('{{WORKER}}').join(safe(fs.readFileSync('src/worker.js', 'utf8')))
  .split('{{PARALLEL}}').join(safe(fs.readFileSync('src/parallel.js', 'utf8')))
  .split('{{SAMPLES}}').join(JSON.stringify(samples).replace(/</g, '\\u003c'));
fs.mkdirSync('dist/docs', { recursive: true });
// Links between the app and the user guide: relative on the website, absolute in the single-file copy.
const SITE = 'https://kartikkhosa.com/openclade/';
const links = (s, app, docs) => s.split('{{APP}}').join(app).split('{{DOCS}}').join(docs);
fs.writeFileSync('dist/openclade.html', links(html, SITE, SITE + 'docs/'));
// Standalone pages for static hosting (GitHub Pages): full document skeleton
// The mark: a three-taxon tree, two of its branches stained
const ICON = '<link rel="icon" type="image/svg+xml" href="data:image/svg+xml,' + encodeURIComponent('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 32 32"><rect width="32" height="32" rx="5" fill="#fff"/><g fill="none" stroke-width="4" stroke-linecap="square"><path d="M27 6H7v14M7 13" stroke="#000"/><path d="M27 16H17v10" stroke="#c4123f"/><path d="M27 26H17" stroke="#0088a8"/><path d="M7 21H17" stroke="#000"/></g></svg>') + '">';
function page(src, description, extraHead) {
  const title = (src.match(/<title>[\s\S]*?<\/title>/) || [''])[0];
  const body = src.replace(title, '');
  return '<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">\n' + title +
    `\n<meta name="description" content="${description}">\n<meta name="author" content="Kartik Khosa">\n${ICON}\n${extraHead || ''}<style>body{margin:0}img{max-width:100%}[hidden]{display:none!important}</style>\n</head>\n<body>\n` + body + '\n</body>\n</html>\n';
}
const standalone = page(links(html, './', 'docs/'), 'OpenClade: parsimony analysis of morphological character matrices in the browser, with correct handling of inapplicable characters.');
fs.writeFileSync('dist/index.html', standalone);
const docs = page(links(fs.readFileSync('src/docs.html', 'utf8').split('{{VERSION}}').join(VERSION).split('{{FONTS}}').join(FONTS), '../', './'), 'User guide for OpenClade: preparing a matrix, treating inapplicable characters, search settings, reading and exporting results.',
  `<link rel="canonical" href="${SITE}docs/">\n`);
fs.writeFileSync('dist/docs/index.html', docs);
for (const f of fs.existsSync('docs/img') ? fs.readdirSync('docs/img') : []) {
  fs.mkdirSync('dist/docs/img', { recursive: true });
  fs.copyFileSync('docs/img/' + f, 'dist/docs/img/' + f);
}
console.log('dist/index.html', (standalone.length / 1024).toFixed(0) + ' KB');
console.log('dist/openclade.html', (html.length / 1024).toFixed(0) + ' KB');
console.log('dist/docs/index.html', (docs.length / 1024).toFixed(0) + ' KB');
