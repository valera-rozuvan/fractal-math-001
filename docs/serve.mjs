#!/usr/bin/env node
// Preview the built book the way GitHub Pages will serve it.
//
//   ./build.sh && node serve.mjs          (PORT=9000 node serve.mjs for another port)
//
// Serves build-dir (docs/) under the site-url prefix from book.toml and answers unknown
// paths with 404.html. No dependencies, no live reload: for that use `mdbook serve`.

import { createServer } from 'node:http';
import { createReadStream, existsSync, readFileSync, statSync } from 'node:fs';
import { extname, join, resolve, sep } from 'node:path';
import { fileURLToPath } from 'node:url';

const here = fileURLToPath(new URL('.', import.meta.url));
const toml = readFileSync(join(here, 'book.toml'), 'utf8');
const setting = (key, fallback) =>
  toml.match(new RegExp(`^\\s*${key}\\s*=\\s*"([^"]*)"`, 'm'))?.[1] ?? fallback;

const root = resolve(here, setting('build-dir', 'book'));
// "/YOUR-REPO/" → "/YOUR-REPO";  "/" → ""
const prefix = ('/' + setting('site-url', '/')).replace(/\/+/g, '/').replace(/\/$/, '');
const host = process.env.HOST ?? '127.0.0.1';
const port = Number(process.env.PORT ?? 8080);

const types = {
  '.html': 'text/html; charset=utf-8',
  '.css': 'text/css; charset=utf-8',
  '.js': 'text/javascript; charset=utf-8',
  '.json': 'application/json; charset=utf-8',
  '.txt': 'text/plain; charset=utf-8',
  '.svg': 'image/svg+xml',
  '.png': 'image/png',
  '.jpg': 'image/jpeg',
  '.jpeg': 'image/jpeg',
  '.gif': 'image/gif',
  '.ico': 'image/x-icon',
  '.pdf': 'application/pdf',
  '.woff2': 'font/woff2',
  '.woff': 'font/woff',
};

const isFile = (p) => statSync(p, { throwIfNoEntry: false })?.isFile() ?? false;

// Map a URL path (prefix already removed) to a file inside root, or null.
function lookup(urlPath) {
  let decoded;
  try {
    decoded = decodeURIComponent(urlPath);
  } catch {
    return null;
  }
  if (decoded.includes('\0')) return null;
  const target = resolve(root, '.' + decoded);
  if (target !== root && !target.startsWith(root + sep)) return null; // escaped the build dir
  if (isFile(target)) return target;
  if (isFile(join(target, 'index.html'))) return join(target, 'index.html');
  return isFile(target + '.html') ? target + '.html' : null; // Pages serves /page for page.html
}

function send(req, res, status, file) {
  res.writeHead(status, {
    'Content-Type': types[extname(file).toLowerCase()] ?? 'application/octet-stream',
    'Content-Length': statSync(file).size,
    'Cache-Control': 'no-cache',
  });
  if (req.method === 'HEAD') return res.end();
  createReadStream(file).pipe(res);
}

function redirect(res, status, location) {
  res.writeHead(status, { Location: location, 'Content-Length': 0 });
  res.end();
}

const server = createServer((req, res) => {
  res.on('finish', () => console.log(`${res.statusCode} ${req.method} ${req.url}`));

  if (req.method !== 'GET' && req.method !== 'HEAD') {
    res.writeHead(405, { Allow: 'GET, HEAD', 'Content-Length': 0 });
    return res.end();
  }

  const queryAt = req.url.indexOf('?');
  const path = queryAt === -1 ? req.url : req.url.slice(0, queryAt);
  const query = queryAt === -1 ? '' : req.url.slice(queryAt);

  if (prefix && path === '/') return redirect(res, 302, prefix + '/');
  if (prefix && path === prefix) return redirect(res, 301, prefix + '/' + query);

  if (path.startsWith(prefix + '/')) {
    const rest = path.slice(prefix.length);
    const file = lookup(rest);
    if (file) {
      // A directory asked for without its trailing slash would break relative links.
      if (!rest.endsWith('/') && file.endsWith(sep + 'index.html') && !rest.endsWith('/index.html')) {
        return redirect(res, 301, path + '/' + query);
      }
      return send(req, res, 200, file);
    }
  }

  const notFound = join(root, '404.html');
  if (isFile(notFound)) return send(req, res, 404, notFound);
  res.writeHead(404, { 'Content-Type': 'text/plain; charset=utf-8' });
  res.end('404 Not Found\n');
});

if (!existsSync(join(root, 'index.html'))) {
  console.error(`No index.html in ${root}. Run ./build.sh first.`);
  process.exit(1);
}
if (readFileSync(join(root, 'index.html'), 'utf8').includes('__livereload')) {
  console.warn(
    `Warning: ${root} was written by \`mdbook serve\` (it contains the live-reload script).\n` +
      'Run ./build.sh before deploying it.\n',
  );
}

server.on('error', (err) => {
  console.error(err.code === 'EADDRINUSE' ? `Port ${port} is already in use. Try PORT=<other> node serve.mjs` : err);
  process.exit(1);
});
server.listen(port, host, () => {
  console.log(`Serving ${root}`);
  console.log(`  http://localhost:${port}${prefix}/`);
});
