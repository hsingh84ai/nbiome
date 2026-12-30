// Where webR and the R packages come from. Default: webR from its CDN, R packages from our own wasm repo only
// (public/wasm-repo: the packages we build plus a mirror of the rest of the dependency closure, made by
// scripts/mirror_webr.sh). The public webR and Bioconductor repos are not consulted at run time: webr::install keeps
// the highest version it finds across repos, so a newer build there (bioc.r-universe.dev serves Bioconductor devel)
// would silently replace the versions frozen in our repo (ANCOMBC 2.15.1, maaslin3 1.5.7, MIDASim 2.0, SparseDOSSA2
// 0.99.2). Those give the same calls and estimates, up to floating-point noise, as the paper's native versions
// (ANCOMBC 2.14.0, maaslin3 1.2.0) on the parity inputs, and are much faster (paper/results/parity_v2, NEXT_STEPS.md).
// A self-hosted build also loads webR itself from same-origin files: build with VITE_SELF_HOSTED=1.
export const SELF_HOSTED = import.meta.env.VITE_SELF_HOSTED === '1';
const CDN_WEBR = 'https://webr.r-wasm.org/v0.6.0/webr.mjs';
const local = p => new URL(p, document.baseURI).href.replace(/\/$/, '');

export const webrUrl = () => SELF_HOSTED ? local('webr/webr.mjs') : CDN_WEBR;
// options for new WebR(): self-hosted, webr-worker.js, R.js/R.wasm, libRblas/libRlapack and the vfs/ images
// load from public/webr/ (baseUrl), and webR's default package repo is ours (repoUrl)
export const webrOptions = () => SELF_HOSTED
  ? { interactive: false, baseUrl: local('webr') + '/', repoUrl: local('wasm-repo') + '/' }
  : { interactive: false };
// R vector literal of package repositories
export const reposR = () => `c("${local('wasm-repo')}")`;
export async function loadWebR() { const { WebR } = await import(/* @vite-ignore */ webrUrl()); return WebR; }
// A WebAssembly crash of an R instance (seen in WebKit, the engine of Safari: "Out of bounds memory access" in about
// 1 of 4 fits, bench/webkit, 2026-11-21). The runs that did not crash gave results identical to Chrome and Node, and
// every R step here is deterministic given its seed, so the callers restart the instance and repeat the step.
export const isWasmCrash = e => /out of bounds memory access|memory access out of bounds|RuntimeError|unreachable code|null function/i.test(String(e?.message || e));
export const WASM_RETRIES = 2;
// WebKit (Safari, and every browser on iOS): webR 0.6.0 there crashed in about 1 of 4 runs and, worse, sometimes ran
// on with corrupted memory ("byte code version mismatch", wrong MIDASim power) in Playwright's WebKit 18.2
// (bench/webkit, 2026-11-21). The R-based methods are therefore off in WebKit; the JavaScript methods passed every
// check there. Desktop Chrome and Edge also say "AppleWebKit" but carry "Chrome/"; Firefox does not say AppleWebKit.
// ?webkit-r in the address turns R back on (for testing).
const UA = typeof navigator !== 'undefined' ? navigator.userAgent : '';
export const WEBKIT_NO_R = /AppleWebKit\//.test(UA) && !/(Chrome|Chromium)\//.test(UA) && !(typeof location !== 'undefined' && new URLSearchParams(location.search).has('webkit-r'));
export const WEBKIT_R_NOTE = 'In this browser (WebKit, the engine of Safari) R in the browser gave corrupted results in our tests, so the methods that run in R (SparseDOSSA2, MIDASim, ANCOM-BC2, MaAsLin 3 and phyloseq files) are off. Use Chrome, Edge or Firefox for them; the other methods work here.';
