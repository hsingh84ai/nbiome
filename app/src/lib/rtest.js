// Differential-abundance tests in R (webR): ANCOM-BC2 and MaAsLin 3. A small pool of R instances
// runs datasets in parallel; each returns the taxa called significant, signed by direction.
import { loadWebR, webrOptions, reposR, isWasmCrash, WASM_RETRIES } from './webr-config.js';
export const DA_TESTS = {
  ancombc2: { label: 'ANCOM-BC2', pkg: 'ANCOMBC', engine: 'r' },
  maaslin3: { label: 'MaAsLin 3', pkg: 'maaslin3', engine: 'r' },
  wilcox: { label: 'Wilcoxon on CLR', engine: 'js' },
};


// Shared reader. Counts: binary int32, taxa x samples. Metadata TSV: g (A = reference, B, C, ...), then the
// covariates: n_* numeric, c_* categorical. Covariates that are constant in this dataset are dropped.
const READ = `read_input <- function(path, mpath, K, N) {
  x <- readBin(path, "integer", n = K * N, size = 4)
  cnt <- matrix(x, nrow = K); rownames(cnt) <- paste0("t", seq_len(K)); colnames(cnt) <- paste0("s", seq_len(N))
  md <- read.delim(mpath, colClasses = "character"); rownames(md) <- colnames(cnt)
  ok <- colSums(cnt) > 0; cnt <- cnt[, ok, drop = FALSE]; md <- md[ok, , drop = FALSE]
  for (v in setdiff(names(md), "g")) md[[v]] <- if (startsWith(v, "n_")) as.numeric(md[[v]]) else factor(md[[v]])
  md$g <- factor(md$g, levels = sort(unique(md$g)))
  covs <- Filter(function(v) length(unique(md[[v]])) > 1, setdiff(names(md), c("g", "id")))
  # paired / repeated measures: subject id as a random intercept; subject-level covariates are then redundant but harmless
  list(cnt = cnt, md = md[, c(covs, intersect("id", names(md)), "g"), drop = FALSE], form = paste(c(covs, "g"), collapse = " + "),
       rand = if ("id" %in% names(md)) "(1 | id)" else NULL, K = K)
}
encode <- function(K, L, taxon, est) {   # signed index (j - 1) * K + t for group letter L (B -> j = 1)
  j <- match(L, LETTERS) - 1L; as.integer(((j - 1L) * K + as.integer(sub("^t", "", taxon))) * sign(est))
}`;

// run_da(path, mpath, K, N, q, prv, seed) -> integer vector: status (1 ok, 0 failed), then signed detections.
const SETUP = {
  ancombc2: `suppressPackageStartupMessages(library(ANCOMBC))
${READ}
run_da <- function(path, mpath, K, N, q, prv, seed, kind = "abundance") {
  d <- read_input(path, mpath, K, N); md <- d$md; md$sample_id <- rownames(md)
  # paired designs are not offered for ANCOM-BC2 (engine.js): its sensitivity analysis refits once per model term
  paired <- FALSE
  set.seed(seed)
  out <- tryCatch(suppressWarnings(suppressMessages(ancombc2(data = d$cnt, taxa_are_rows = TRUE, meta_data = md, fix_formula = d$form,
    rand_formula = NULL, p_adj_method = "BH", prv_cut = prv, lib_cut = 0, group = "g", struc_zero = FALSE, neg_lb = FALSE, alpha = q,
    global = FALSE, pairwise = FALSE, n_cl = 1, verbose = FALSE, pseudo_sens = !paired))), error = function(e) NULL)
  if (is.null(out)) return(0L)
  r <- out$res; res <- 1L
  for (L in levels(md$g)[-1]) {
    hit <- r[[paste0("diff_g", L)]]; ss <- r[[paste0("passed_ss_g", L)]]; if (!is.null(ss)) hit <- hit & ss; hit[is.na(hit)] <- FALSE
    res <- c(res, encode(K, L, r$taxon[hit], r[[paste0("lfc_g", L)]][hit]))
  }
  res
}`,
  maaslin3: `suppressPackageStartupMessages(library(maaslin3))
${READ}
run_da <- function(path, mpath, K, N, q, prv, seed, kind = "abundance") {
  d <- read_input(path, mpath, K, N); dat <- as.data.frame(t(d$cnt))
  set.seed(seed); od <- tempfile()
  out <- tryCatch(suppressWarnings(suppressMessages(maaslin3(input_data = dat, input_metadata = d$md, output = od,
    formula = paste("~", d$form, if (!is.null(d$rand)) paste("+", d$rand) else ""), normalization = "TSS", transform = "LOG", min_prevalence = prv, max_significance = q,
    plot_summary_plot = FALSE, plot_associations = FALSE, save_models = FALSE, save_plots_rds = FALSE, verbosity = "ERROR", warn_prevalence = FALSE, cores = 1))),
    error = function(e) NULL)
  # warn_prevalence = FALSE skips a third pass that refits every abundance model only to flag prevalence hits that an abundance
  # change could explain (the joint q-values and the error column). The individual q-values used here are computed before it,
  # so the calls are identical; unpaired runs take about 20% less time and paired (lmer) runs about 40% less.
  unlink(od, recursive = TRUE)
  if (is.null(out)) return(0L)
  # abundance changes: abundance model; prevalence changes: prevalence (logistic) model; both: either model
  models <- switch(kind, abundance = "fit_data_abundance", prevalence = "fit_data_prevalence", c("fit_data_abundance", "fit_data_prevalence"))
  r <- do.call(rbind, lapply(models, function(m) { x <- out[[m]]$results; x[x$metadata == "g" & !is.na(x$qval_individual) & x$qval_individual < q, c("feature", "value", "coef")] }))
  r <- r[!duplicated(paste(r$feature, r$value)), ]
  c(1L, encode(K, r$value, r$feature, r$coef))
}`,
};

// Metadata TSV for one dataset: group letters plus covariates. cov: { info: [{ type }], rows: per sample values } or null.
export function metaTSV(sizes, cov, ids = null) {
  const names = ['g', ...(cov?.info || []).map((c, j) => `${c.type === 'numeric' ? 'n' : 'c'}_${j + 1}`), ...(ids ? ['id'] : [])];
  const lines = [names.join('\t')]; let i = 0;
  sizes.forEach((m, g) => { for (let s = 0; s < m; s++, i++) lines.push([String.fromCharCode(65 + g), ...(cov ? cov.rows[i].map(v => String(v).replace(/["\t\n]/g, ' ')) : []), ...(ids ? [`s${ids[i]}`] : [])].join('\t')); });
  return lines.join('\n') + '\n';
}

export class RTester {
  constructor(test, size, log) { this.test = test; this.size = size; this.log = log; this.inst = []; this.idle = []; this.queue = []; this.closed = false; this.job = 0; }

  async start(onPhase) {
    const t0 = performance.now();
    onPhase(`Starting ${this.size} R instance${this.size > 1 ? 's' : ''} for ${DA_TESTS[this.test].label} and installing ${DA_TESTS[this.test].pkg}; the first run downloads it`);
    this.inst = await Promise.all(Array.from({ length: this.size }, async (_, i) => {
      for (let a = 0; ; a++) {
        try { return await this.#newInstance(); }
        catch (e) { if (this.closed || !isWasmCrash(e) || a >= WASM_RETRIES) throw e; this.log(`R instance ${i + 1}: R crashed while starting (${String(e.message || e).slice(0, 80)}); starting it again`); }
      }
    }));
    if (this.closed) throw new Error('cancelled');
    this.log(`${DA_TESTS[this.test].label} ready in ${this.size} R instance${this.size > 1 ? 's' : ''} after ${((performance.now() - t0) / 1000).toFixed(1)} s`);
    this.idle = [...this.inst];
  }
  // one R instance with the test's package and functions loaded (closed again if it fails)
  async #newInstance() {
    if (this.closed) throw new Error('cancelled');
    const WebR = await loadWebR(), w = new WebR(webrOptions()); this.inst.push(w);   // close() reaches it while it starts
    try {
      await w.init();
      await w.evalRVoid(`webr::install("${DA_TESTS[this.test].pkg}", repos = ${reposR()}, quiet = TRUE)`);
      await w.evalRVoid(SETUP[this.test]);
      await w.FS.mkdir('/da');
      return w;
    } catch (e) { try { w.close(); } catch {} this.inst = this.inst.filter(x => x !== w); throw e; }
  }

  // counts: Int32Array sum(sizes) * K, sample-major. Resolves { ok, det: Int32Array of signed detections }.
  run(counts, K, sizes, cov, q, prv, seed, ids = null, kind = 'abundance') {
    return new Promise((resolve, reject) => { this.queue.push({ counts, K, sizes, cov, q, prv, seed, ids, kind, resolve, reject }); this.#pump(); });
  }
  #pump() {
    while (this.idle.length && this.queue.length && !this.closed) {
      const w = this.idle.pop(), j = this.queue.shift(), id = this.job++, path = `/da/c${id}.bin`, mpath = `/da/m${id}.tsv`;
      const N = j.sizes.reduce((a, b) => a + b, 0);
      (async () => {
        await w.FS.writeFile(path, new Uint8Array(j.counts.buffer, j.counts.byteOffset, j.counts.byteLength));
        await w.FS.writeFile(mpath, new TextEncoder().encode(metaTSV(j.sizes, j.cov, j.ids)));
        const r = await w.evalR(`local({ on.exit(unlink(c("${path}", "${mpath}"))); run_da("${path}", "${mpath}", ${j.K}, ${N}, ${j.q}, ${j.prv}, ${j.seed}, "${j.kind}") })`);
        try { return await r.toTypedArray(); } finally { w.destroy?.(r); }
      })().then(v => { this.idle.push(w); this.#pump(); j.resolve({ ok: v[0] === 1, det: Int32Array.from(v.subarray(1)) }); },
        e => {
          // a WebAssembly crash (WebKit): replace the instance and test the same dataset again (the test is deterministic)
          if (!this.closed && isWasmCrash(e) && (j.tries || 0) < WASM_RETRIES) {
            j.tries = (j.tries || 0) + 1; this.queue.unshift(j);
            this.log(`R crashed during ${DA_TESTS[this.test].label} (${String(e.message || e).slice(0, 80)}); restarting that R instance and testing the dataset again`);
            try { w.close(); } catch {} this.inst = this.inst.filter(x => x !== w);
            this.#newInstance().then(n => { this.idle.push(n); this.#pump(); },   // #newInstance adds it to this.inst
              e2 => { const q = this.queue; this.queue = []; for (const x of q) x.reject(e2); });
            return;
          }
          this.idle.push(w); this.#pump(); j.reject(e);
        });
    }
  }
  close() {
    this.closed = true;
    for (const w of this.inst) { try { w.close(); } catch {} }
    const err = new Error('cancelled'); for (const j of this.queue) j.reject(err);
    this.inst = []; this.idle = []; this.queue = [];
  }
}
