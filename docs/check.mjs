#!/usr/bin/env node
// Check the built site against what nb2book.py wrote.
//
//   node check.mjs          (build.sh runs it after `mdbook build`)
//
// Reads .build/manifest.json (written by nb2book.py) and the site in build-dir (book/), and
// tests that nothing was lost or damaged on the way through mdBook:
//
//   - every formula of the notebook is in its page, in order, with exactly its TeX, and KaTeX
//     (the vendored copy that the pages load) parses it;
//   - every page has its code cells, library listings, text outputs, tables and images;
//   - no `$` of a formula is left in the prose;
//   - every image and its preview is in the site, byte for byte the size that was written;
//   - every local link and image address of every page points at a file of the site;
//   - the files of KaTeX, the paper and .nojekyll are there, and the site is not a
//     live-reload build of `mdbook serve`.
//
// Exits with status 1 and a list of what is wrong if any test fails. No dependencies.

import { existsSync, readFileSync, readdirSync, statSync } from 'node:fs';
import { createRequire } from 'node:module';
import { dirname, join, relative, resolve, sep } from 'node:path';
import { fileURLToPath } from 'node:url';

const here = fileURLToPath(new URL('.', import.meta.url));
const toml = readFileSync(join(here, 'book.toml'), 'utf8');
const setting = (key, fallback) =>
  toml.match(new RegExp(`^\\s*${key}\\s*=\\s*"([^"]*)"`, 'm'))?.[1] ?? fallback;
const root = resolve(here, setting('build-dir', 'book'));
// "/fractal-math-001/": where GitHub Pages serves the site. Absolute addresses start with it.
const prefix = ('/' + setting('site-url', '/') + '/').replace(/\/+/g, '/');
const manifestPath = join(here, '.build', 'manifest.json');

const problems = [];
const notes = [];
let tests = 0;
const problem = (message) => problems.push(message);
const expect = (condition, message) => {
  tests += 1;
  if (!condition) problem(message);
};

if (!existsSync(manifestPath)) {
  console.error('check.mjs: no .build/manifest.json. Run nb2book.py (or ./build.sh) first.');
  process.exit(1);
}
if (!existsSync(join(root, 'index.html'))) {
  console.error(`check.mjs: no index.html in ${root}. Run \`mdbook build\` (or ./build.sh) first.`);
  process.exit(1);
}

const manifest = JSON.parse(readFileSync(manifestPath, 'utf8'));
const katex = createRequire(import.meta.url)('./src/assets/katex/katex.min.js');

const isFile = (path) => statSync(path, { throwIfNoEntry: false })?.isFile() ?? false;
const size = (path) => statSync(path, { throwIfNoEntry: false })?.size ?? -1;
const count = (text, pattern) => (text.match(pattern) ?? []).length;
const kb = (bytes) => (bytes >= 1e6 ? `${(bytes / 1e6).toFixed(1)} MB` : `${Math.round(bytes / 1e3)} KB`);

const named = { amp: '&', lt: '<', gt: '>', quot: '"', apos: "'", nbsp: '\u00a0' };
const decode = (text) =>
  text.replace(/&(#[0-9]+|#[xX][0-9a-fA-F]+|[A-Za-z]+);/g, (whole, name) => {
    if (name[0] !== '#') return named[name] ?? whole;
    const code = /^#[xX]/.test(name) ? parseInt(name.slice(2), 16) : parseInt(name.slice(1), 10);
    return String.fromCodePoint(code);
  });

// The content of a page: what mdBook puts between <main> and </main>.
function mainOf(file) {
  const page = readFileSync(join(root, file), 'utf8');
  const match = page.match(/<main>([\s\S]*?)<\/main>/);
  expect(match !== null, `${file}: no <main> element`);
  return match ? match[1] : '';
}

const MATH = /<span class="nb-math( nb-display)?">([\s\S]*?)<\/span>/g;
const formulasOf = (main) => [...main.matchAll(MATH)].map((m) => [m[1] ? 'd' : 'i', decode(m[2])]);

function compareFormulas(file, found, wanted) {
  expect(found.length === wanted.length, `${file}: ${found.length} formulas, the notebook has ${wanted.length}`);
  for (let i = 0; i < Math.min(found.length, wanted.length); i += 1) {
    if (found[i][0] !== wanted[i][0] || found[i][1] !== wanted[i][1]) {
      problem(`${file}: formula ${i + 1} differs\n      notebook: ${wanted[i][1]}\n      page:     ${found[i][1]}`);
      return;
    }
  }
}

// --- 1. KaTeX parses every formula ---------------------------------------------------------------
const warnings = new Map();
const parsed = new Set();
for (const page of manifest.pages) {
  page.formulas.forEach(([kind, tex], i) => {
    const key = kind + tex;
    if (parsed.has(key)) return;
    parsed.add(key);
    tests += 1;
    try {
      katex.renderToString(tex, {
        displayMode: kind === 'd',
        throwOnError: true,
        strict: (code) => {
          warnings.set(code, (warnings.get(code) ?? 0) + 1);
          return 'ignore';
        },
      });
    } catch (error) {
      problem(`${page.source}: KaTeX cannot render formula ${i + 1}: ${tex}\n      ${error.message}`);
    }
  });
}
for (const [code, n] of warnings) notes.push(`KaTeX accepts ${n} formulas with the remark "${code}"`);

// --- 2. Each page holds what nb2book.py wrote ----------------------------------------------------
const rows = [];
for (const page of manifest.pages) {
  if (!isFile(join(root, page.html))) {
    expect(false, `${page.html}: not in the site`);
    continue;
  }
  const main = mainOf(page.html);
  compareFormulas(page.html, formulasOf(main), page.formulas);

  const counts = {
    'code cells': [count(main, /<details class="nb-code">/g), page.code_cells],
    'library listings': [count(main, /<details class="nb-code nb-source">/g), page.listings],
    'text outputs': [count(main, /<pre class="nb-stream/g), page.streams],
    tables: [count(main, /<table>/g), page.tables],
    images: [count(main, /<p class="nb-figure">/g), page.images.length],
    // One highlighted block per code cell and per listing; a missing one was not read as code.
    'code blocks': [count(main, /<pre><code class="language-python">/g), page.code_cells + page.listings],
  };
  for (const [what, [found, wanted]] of Object.entries(counts)) {
    expect(found === wanted, `${page.html}: ${found} ${what}, expected ${wanted}`);
  }

  // What is left of the prose once code, outputs, formulas and tags are taken out.
  const prose = main
    .replace(/<pre[\s\S]*?<\/pre>/g, '')
    .replace(/<summary>[\s\S]*?<\/summary>/g, '')
    .replace(/<code[\s\S]*?<\/code>/g, '')
    .replace(MATH, '')
    .replace(/<[^>]*>/g, '');
  const dollars = count(prose, /\$/g);
  expect(dollars === page.literal_dollars,
    `${page.html}: ${dollars} "$" in the prose, expected ${page.literal_dollars}: a formula was not converted`);
  expect(!/\*\*[^\s*][^*\n]*\*\*/.test(prose), `${page.html}: "**…**" left in the prose: Markdown was not rendered`);

  let shown = 0;
  let originals = 0;
  for (const image of page.images) {
    for (const [path, bytes] of [[image.original, image.original_bytes], [image.shown, image.shown_bytes]]) {
      expect(size(join(root, path)) === bytes, `${path}: not in the site with its ${bytes} bytes`);
      expect(main.includes(`"${path.replace(/^notebook\//, '')}"`), `${page.html}: does not refer to ${path}`);
    }
    shown += image.shown_bytes;
    originals += image.original_bytes;
  }
  rows.push([page.slug, size(join(root, page.html)), shown, originals, page.formulas.length]);
}

// The print page holds every chapter, so every formula once more, in the order of the book.
if (isFile(join(root, 'print.html'))) {
  const order = [...readFileSync(join(here, 'src', 'SUMMARY.md'), 'utf8').matchAll(/\]\((notebook\/[^)#]+)\.md\)/g)]
    .map((m) => m[1] + '.md');
  const bySource = new Map(manifest.pages.map((page) => [page.source, page]));
  const wanted = order.flatMap((source) => bySource.get(source)?.formulas ?? []);
  compareFormulas('print.html', formulasOf(mainOf('print.html')), wanted);
}

// --- 3. Every local address of every page leads to a file ----------------------------------------
function walk(dir) {
  return readdirSync(dir, { withFileTypes: true }).flatMap((entry) =>
    entry.isDirectory() ? walk(join(dir, entry.name)) : [join(dir, entry.name)]);
}
const files = walk(root);
const pages = files.filter((file) => file.endsWith('.html'));
let addresses = 0;
for (const file of pages) {
  const text = readFileSync(file, 'utf8');
  const name = relative(root, file).split(sep).join('/');
  expect(!text.includes('__livereload'), `${name}: written by \`mdbook serve\` (live reload); run ./build.sh`);
  // A page with <base href> (the 404 page) resolves its addresses from the root of the site.
  const base = /<base href=/.test(text) ? root : dirname(file);
  const missing = new Set();
  for (const [, address] of text.matchAll(/\s(?:href|src)="([^"]*)"/g)) {
    const target = decode(address).split('#')[0].split('?')[0];
    if (target === '' || /^([a-z][a-z0-9+.-]*:|\/\/)/i.test(target)) continue;   // in-page or external
    addresses += 1;
    let path = null;
    try {
      const plain = decodeURIComponent(target);
      if (!plain.startsWith('/')) path = resolve(base, plain);
      else if (plain.startsWith(prefix)) path = resolve(root, plain.slice(prefix.length));
    } catch {
      path = null;                               // not a valid address
    }
    const inside = path !== null && (path === root || path.startsWith(root + sep));
    const found = inside && (isFile(path) || isFile(join(path, 'index.html')));
    if (!found) missing.add(target);
  }
  expect(missing.size === 0, `${name}: nothing in the site at ${[...missing].join(', ')}`);
}

// --- 4. The files that the pages rely on ---------------------------------------------------------
for (const asset of ['assets/katex/katex.min.js', 'assets/katex/katex.min.css', manifest.paper, '.nojekyll']) {
  expect(isFile(join(root, asset)), `${asset}: not in the site`);
}
const css = join(root, 'assets/katex/katex.min.css');
if (isFile(css)) {
  const fonts = new Set([...readFileSync(css, 'utf8').matchAll(/url\((fonts\/[^)]+\.woff2)\)/g)].map((m) => m[1]));
  expect(fonts.size > 0, 'assets/katex/katex.min.css: names no .woff2 font');
  for (const font of fonts) expect(isFile(join(root, 'assets/katex', font)), `assets/katex/${font}: not in the site`);
}
expect(size(join(root, manifest.paper)) === size(join(here, '..', manifest.paper)),
  `${manifest.paper}: differs from the paper in the repository`);

// --- Report ----------------------------------------------------------------------------------
const pad = (value, width) => String(value).padStart(width);
console.log(`${'page'.padEnd(9)} ${pad('HTML', 8)} ${pad('formulas', 8)} ${pad('images shown', 13)} ${pad('originals', 10)}`);
for (const [slug, html, shown, originals, formulas] of rows) {
  console.log(`${slug.padEnd(9)} ${pad(kb(html), 8)} ${pad(formulas, 8)} ${pad(kb(shown), 13)} ${pad(kb(originals), 10)}`);
}
const total = files.reduce((sum, file) => sum + size(file), 0);
console.log(`site: ${files.length} files, ${kb(total)}; ${pages.length} pages, ${addresses} local addresses followed`);
for (const note of notes) console.log(`note: ${note}`);

if (problems.length) {
  console.error(`\ncheck.mjs: ${problems.length} of ${tests} tests FAILED`);
  for (const message of problems) console.error(`  - ${message}`);
  process.exit(1);
}
console.log(`check.mjs: all ${tests} tests passed (${parsed.size} distinct formulas parsed by KaTeX ${katex.version})`);
