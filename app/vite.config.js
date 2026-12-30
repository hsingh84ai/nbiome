import { defineConfig } from 'vite';
import { svelte } from '@sveltejs/vite-plugin-svelte';

// Cross-origin isolation enables SharedArrayBuffer (fast webR channel) and
// performance.measureUserAgentSpecificMemory(). COEP "require-corp": R packages come from the app's own
// wasm-repo, and the only cross-origin files (webR from webr.r-wasm.org, CDN builds) are served with
// "Cross-Origin-Resource-Policy: cross-origin". Safari supports require-corp but not "credentialless"; with
// credentialless it was not isolated, webR fell back to its PostMessage channel and MIDASim failed to load
// (bench/webkit, 2026-11-21). COEP=credentialless overrides; NO_ISO=1 turns isolation off.
const isolation = process.env.NO_ISO ? {} : {
  'Cross-Origin-Opener-Policy': 'same-origin',
  'Cross-Origin-Embedder-Policy': process.env.COEP || 'require-corp',
};

// Vite's static server (sirv) sends "Content-Encoding: gzip" for every *.gz file, so the browser inflates
// webR's vfs/*.data.gz images before webR does and webR fails (self-hosted build, public/webr/). Serve .gz
// files as plain bytes, as webr.r-wasm.org and ordinary static servers do.
const gzAsBytes = (req, res, next) => {
  if (/\.gz(\?|$)/.test(req.url)) {
    const writeHead = res.writeHead;
    res.writeHead = function (code, ...rest) {
      const h = rest.find(x => x && typeof x === 'object');
      if (h) { delete h['Content-Encoding']; h['Content-Type'] = 'application/octet-stream'; }
      res.removeHeader('Content-Encoding');
      return writeHead.call(this, code, ...rest);
    };
  }
  next();
};
const plainGz = { name: 'plain-gz', configureServer: s => { s.middlewares.use(gzAsBytes); }, configurePreviewServer: s => { s.middlewares.use(gzAsBytes); } };
// The isolation headers on every response, 304 Not Modified included: Vite's `headers` option reaches only full
// responses, and WebKit applies COEP to a revalidated worker script's 304, so it refused cached worker loads
// ("Worker load was blocked by Cross-Origin-Embedder-Policy", bench/webkit, 2026-11-21).
const isoAll = (req, res, next) => { for (const [k, v] of Object.entries(isolation)) res.setHeader(k, v); next(); };
const isoHeaders = { name: 'iso-headers', configureServer: s => { s.middlewares.use(isoAll); }, configurePreviewServer: s => { s.middlewares.use(isoAll); } };

export default defineConfig({
  plugins: [svelte(), plainGz, isoHeaders],
  server: { headers: isolation, host: '127.0.0.1' },
  preview: { headers: isolation, host: '127.0.0.1' },
  worker: { format: 'es' },
  // h5wasm (BIOM 2 / QIIME 2 reader) is a ~4.8 MB lazy chunk loaded only when such a file is uploaded.
  build: { chunkSizeWarningLimit: 6000 },
});
