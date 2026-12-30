# Nbiome

Nbiome estimates statistical power for microbiome studies in the web browser. It covers PERMANOVA power and differential-abundance power (ANCOM-BC2, MaAsLin 3 or Wilcoxon on CLR), from pilot data or from an effect of stated size. Nothing is installed, and the data stay on the user's computer.

## Run it

Download or clone this repository, then start it:

- **Windows:** double-click `start.bat`, or run it in a terminal.
- **macOS:** double-click `start.command`, or run `./start.sh` in a terminal. If macOS refuses to open a downloaded file, right-click it and choose Open.
- **Linux:** run `./start.sh` in a terminal.

The first start takes a few minutes: it installs the packages the app is built with, builds the app and opens it in your browser. Later starts open it at once. Keep the window open while you use the app, and close it to stop.

The starter uses the Node.js on your computer if it is version 22.12 or later. If there is none, it downloads Node.js 24 from nodejs.org into the folder `.node/` inside this one, checks the file against a fixed SHA-256, and uses it from there. Nothing is installed system-wide. The first start needs the internet for this and for the packages. After that the app runs without it: webR and the R packages are served from this folder.

The R-based methods run in Chrome, Edge and Firefox. In Safari they are switched off, and the other methods work.

To do the steps by hand (Node.js 22.12 or later):

```bash
cd app
npm ci
VITE_SELF_HOSTED=1 npm run build
npm run preview
```

Then open <http://127.0.0.1:5199/>.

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
