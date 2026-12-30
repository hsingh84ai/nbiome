# Nbiome

Nbiome estimates statistical power for microbiome studies in the web browser. It covers PERMANOVA power and differential-abundance power (ANCOM-BC2, MaAsLin 3 or Wilcoxon on CLR), from pilot data or from an effect of stated size. Nothing is installed, and the data stay on the user's computer.

## Run it

Needs Node.js 24.

```bash
cd app
npm install
npm run build
npm run preview
```

Open <http://127.0.0.1:5199/>. The R-based methods run in Chrome, Edge and Firefox. In Safari they are switched off, and the other methods work.

## Host it

By default the app loads webR 0.6.0 from `https://webr.r-wasm.org` and the R packages from its own `app/public/wasm-repo/`. To serve everything from one origin, build with `VITE_SELF_HOSTED=1 npm run build`; webR is then read from `app/public/webr/`.

Serve `app/dist/` with these rules:

- Send `Cross-Origin-Opener-Policy: same-origin` and `Cross-Origin-Embedder-Policy: require-corp` on every response, 304 responses included.
- Serve `*.gz` files as plain bytes (`application/octet-stream`, no `Content-Encoding: gzip`).

`app/vite.config.js` does both for the preview server.

## Licence

Nbiome's own code is under the MIT NON-AI License (see `LICENSE`; the template is from <https://github.com/non-ai-licenses/non-ai-licenses>). It adds to the MIT terms that the software may not be used to train or improve machine learning systems.

That licence does not cover the third-party files stored here, which keep their own licences:

- webR and R under `app/public/webr/`;
- the R packages under `app/public/wasm-repo/` (each archive holds its `DESCRIPTION` file);
- the fonts under `app/src/assets/fonts/`;
- the example datasets under `app/public/data/` and `app/public/examples/`, which belong to their original sources.
