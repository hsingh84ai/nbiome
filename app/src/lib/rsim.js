// R-based simulators (SparseDOSSA2, MIDASim) running in webR. One webR instance per group, so the
// two group fits run in parallel. Each instance fits once, then generates batches of samples.
import { loadWebR, webrOptions, reposR, isWasmCrash, WASM_RETRIES } from './webr-config.js';
const PKG = { sd2: ['SparseDOSSA2', 'jsonlite', 'dplyr'], midas: ['MIDASim'] };


const enc = new TextEncoder();
// rows: array of Int32Array (samples x K) -> whitespace text, sample-major (= column-major taxa x samples)
const toText = rows => { const parts = []; for (const r of rows) parts.push(r.join(' ')); return enc.encode(parts.join('\n')); };

export class RSimulator {
  constructor(model, log) { this.model = model; this.log = log; this.instances = []; this.live = new Set(); this.K = 0; this.closed = false; }

  async start(groups, depths, { seed, onPhase, exact = false }) {
    const WebR = await loadWebR();
    this.K = groups[0][0].length;
    const patch = this.model === 'sd2' ? await (await fetch(new URL('r/sd2_patch.R', document.baseURI))).text() : '';
    this.fitArgs = { groups, depths, seed, exact, patch };   // kept to refit an instance after a WebAssembly crash
    onPhase('Starting R (webR) and installing its packages; the first run downloads them');
    const t1 = performance.now();
    this.instances = await Promise.all(groups.map((_, g) => this.#retry(`group ${g + 1}: model fit`, () => this.#fitInstance(g, onPhase))));
    if (this.closed) throw new Error('cancelled');
    this.log(`model fits done in ${((performance.now() - t1) / 1000).toFixed(1)} s`);
  }

  // retry a step that crashed WebAssembly (isWasmCrash), up to WASM_RETRIES times; `step` builds a new instance itself
  async #retry(what, step) {
    for (let a = 0; ; a++) {
      try { return await step(); }
      catch (e) {
        if (this.closed || !isWasmCrash(e) || a >= WASM_RETRIES) throw e;
        this.log(`${what}: R crashed (${String(e.message || e).slice(0, 80)}); restarting it and repeating the step`);
      }
    }
  }
  async #newInstance() {
    if (this.closed) throw new Error('cancelled');
    const WebR = await loadWebR(), w = new WebR(webrOptions()); this.live.add(w);   // close() reaches it even mid-fit
    await w.init();
    await w.evalRVoid(`webr::install(c(${PKG[this.model].map(p => `"${p}"`).join(',')}), repos = ${reposR()}, quiet = TRUE)`);
    return w;
  }
  // a new R instance with group g's model fitted (the same seed as the first fit, so the same model)
  async #fitInstance(g, onPhase) {
    const { groups, depths, seed, exact, patch } = this.fitArgs;
    const w = await this.#newInstance();
    try {
      onPhase?.(this.model === 'sd2' ? 'Fitting SparseDOSSA2 to each group (several minutes)' : 'Fitting MIDASim to each group');
      await w.FS.mkdir('/work');
      await w.FS.writeFile('/work/g.txt', toText(groups[g]));
      await w.FS.writeFile('/work/depths.txt', enc.encode(Array.from(depths).join(' ')));
      if (patch) await w.FS.writeFile('/work/sd2_patch.R', enc.encode(patch));
      const code = this.model === 'sd2' ? `
        options(future.rng.onMisuse = "ignore", nbiome.sd2_fast = ${exact ? "FALSE" : "TRUE"})
        suppressPackageStartupMessages(library(SparseDOSSA2)); source("/work/sd2_patch.R")
        m <- matrix(scan("/work/g.txt", quiet = TRUE), nrow = ${this.K}); rownames(m) <- paste0("t", seq_len(nrow(m)))
        set.seed(${seed + g}); fit <- fit_SparseDOSSA2(m, control = list(verbose = FALSE))
        med <- median(colSums(m)); invisible(TRUE)` : `
        suppressPackageStartupMessages(library(MIDASim))
        m <- t(matrix(scan("/work/g.txt", quiet = TRUE), nrow = ${this.K})); keepc <- colSums(m) > 0
        depths <- scan("/work/depths.txt", quiet = TRUE)
        set.seed(${seed + g}); setup <- MIDASim.setup(m[, keepc, drop = FALSE], mode = "parametric"); invisible(TRUE)`;
      const t = performance.now();
      await w.evalRVoid(code);
      this.log(`group ${g + 1}: ${this.model === 'sd2' ? 'SparseDOSSA2' : 'MIDASim'} fit in ${((performance.now() - t) / 1000).toFixed(1)} s`);
      return w;
    } catch (e) { try { w.close(); } catch {} this.live.delete(w); throw e; }
  }
  // replace instance `inst` after a crash: refit its group, or (an extra DA instance) load the copied model
  async #rebuild(inst) {
    try { this.instances[inst]?.close(); } catch {} this.live.delete(this.instances[inst]);
    const w = inst < this.fitArgs.groups.length ? await this.#fitInstance(inst) : await this.#stateInstance();
    if (this.closed) { try { w.close(); } catch {} throw new Error('cancelled'); }
    this.instances[inst] = w;
    return w;
  }
  // an R instance holding the fitted model saved by replicate()
  async #stateInstance() {
    const w = await this.#newInstance();
    try {
      await w.evalRVoid(this.model === 'sd2' ? 'suppressPackageStartupMessages(library(SparseDOSSA2))' : 'suppressPackageStartupMessages(library(MIDASim))');
      await w.FS.mkdir('/work'); await w.FS.writeFile('/work/state.rds', this.state);
      await w.evalRVoid('list2env(readRDS("/work/state.rds"), globalenv()); invisible(TRUE)');
      return w;
    } catch (e) { try { w.close(); } catch {} this.live.delete(w); throw e; }
  }
  // evaluate on instance `inst`; after a WebAssembly crash rebuild the instance and repeat (same code, same seed)
  async #evalOn(inst, what, run) {
    for (let a = 0; ; a++) {
      try { return await run(this.instances[inst]); }
      catch (e) {
        if (this.closed || !isWasmCrash(e) || a >= WASM_RETRIES) throw e;
        this.log(`${what}: R crashed (${String(e.message || e).slice(0, 80)}); restarting it and repeating the step`);
        await this.#rebuild(inst);
      }
    }
  }

  // Ns: samples to generate per group. Returns per group an Int32Array of K * N counts, sample-major.
  async generate(Ns, seed) {
    return Promise.all(this.instances.map(async (_, g) => {
      const N = Ns[g];
      const code = this.model === 'sd2' ? `
        set.seed(${seed + 7919 * g})
        s <- SparseDOSSA2(template = fit, n_sample = ${N}, new_features = FALSE, median_read_depth = med, verbose = FALSE)$simulated_data
        out <- matrix(0L, ${this.K}, ${N}); out[as.integer(sub("^t", "", rownames(s))), ] <- s; as.integer(round(out))` : `
        set.seed(${seed + 7919 * g})
        mod <- MIDASim.modify(setup, lib.size = sample(depths, ${N}, replace = TRUE)); x <- MIDASim(mod)$sim_count
        out <- matrix(0L, ${this.K}, ${N}); out[which(keepc), ] <- t(x); as.integer(round(out))`;
      return this.#evalOn(g, `group ${g + 1}: simulation`, async w => { const r = await w.evalR(code); try { return await r.toTypedArray(); } finally { w.destroy?.(r); } });
    }));
  }

  // DA mode: the model was fitted to the reference group (or one covariate cell of it) only. Draws sizes[g] samples
  // per group; group g > 0 gets the per-taxon multipliers mult[(g - 1) * K + t] (1 = unchanged).
  // SparseDOSSA2 uses its own spike-in: kind 'abundance' shifts the log-normal mean of the non-zero abundances by
  // log(mult), 'prevalence' shifts the log-odds of presence by log(mult), 'both' does both. MIDASim scales the
  // taxon's mean relative abundance (abundance only). Calls on one instance are serialised.
  generateDA(sizes, mult, seed, inst = 0, kind = 'abundance') {
    const K = this.K, k = sizes.length, N = sizes.reduce((a, b) => a + b, 0);
    const props = kind === 'both' ? '"abundance", "prevalence"' : `"${kind}"`;
    const code = this.model === 'sd2' ? `local({
        set.seed(${seed}); feats <- names(fit$EM_fit$fit$pi0); sizes <- c(${sizes.join(',')})
        mult <- matrix(readBin("/work/mult.bin", "double", n = ${K * (k - 1)}), nrow = ${K})
        sp <- which(mult != 1, arr.ind = TRUE); sp <- sp[paste0("t", sp[, 1]) %in% feats, , drop = FALSE]
        props <- c(${props})
        df <- do.call(rbind, lapply(props, function(pr) data.frame(metadata_datum = sp[, 2], feature_spiked = paste0("t", sp[, 1]),
                associated_property = rep(pr, nrow(sp)), effect_size = log(mult[sp]))))
        g <- rep(seq_along(sizes) - 1L, sizes)
        mm <- sapply(seq_len(${k - 1}), function(j) as.numeric(g == j)); mm <- matrix(mm, nrow = ${N}, dimnames = list(paste0("s", seq_len(${N})), NULL))
        s <- if (nrow(df)) SparseDOSSA2(template = fit, n_sample = ${N}, new_features = FALSE, spike_metadata = df, metadata_matrix = mm,
                                       median_read_depth = med, verbose = FALSE)$simulated_data
             else SparseDOSSA2(template = fit, n_sample = ${N}, new_features = FALSE, median_read_depth = med, verbose = FALSE)$simulated_data
        out <- matrix(0L, ${K}, ${N}); out[as.integer(sub("^t", "", rownames(s))), ] <- s; as.integer(round(out)) })` : `local({
        set.seed(${seed}); mra <- setup$mean.rel.abund; sizes <- c(${sizes.join(',')})
        mult <- matrix(readBin("/work/mult.bin", "double", n = ${K * (k - 1)}), nrow = ${K})
        x <- do.call(rbind, lapply(seq_along(sizes), function(g) {
          if (sizes[g] == 0) return(NULL)
          m <- if (g == 1) MIDASim.modify(setup, lib.size = sample(depths, sizes[g], replace = TRUE))
               else { f <- mult[keepc, g - 1]; MIDASim.modify(setup, lib.size = sample(depths, sizes[g], replace = TRUE), mean.rel.abund = mra * f / sum(mra * f)) }
          MIDASim(m)$sim_count }))
        out <- matrix(0L, ${K}, ${N}); out[which(keepc), ] <- t(x); as.integer(round(out)) })`;
    const job = () => this.#evalOn(inst, `R instance ${inst + 1}: simulation`, async w => {
      await w.FS.writeFile('/work/mult.bin', new Uint8Array(mult.buffer, mult.byteOffset, mult.byteLength));
      const r = await w.evalR(code); try { return await r.toTypedArray(); } finally { w.destroy?.(r); }
    });
    this.chains = this.chains || [];
    const p = (this.chains[inst] || Promise.resolve()).then(job, job);
    this.chains[inst] = p.catch(() => {});
    return p;
  }

  // Copy instance 0's fitted model into `extra` new R instances, so DA datasets can be generated in parallel.
  async replicate(extra, onPhase) {
    if (extra < 1) return;
    const w0 = this.instances[0];
    await w0.evalRVoid(`saveRDS(mget(intersect(c("fit", "med", "setup", "keepc", "depths"), ls())), "/work/state.rds")`);
    this.state = await w0.FS.readFile('/work/state.rds');
    onPhase?.(`Copying the fitted model to ${extra} more R instance${extra > 1 ? 's' : ''}`);
    const more = await Promise.all(Array.from({ length: extra }, (_, i) => this.#retry(`R instance ${i + 2}: model copy`, () => this.#stateInstance())));
    if (this.closed) { more.forEach(w => { try { w.close(); } catch {} }); throw new Error('cancelled'); }
    this.instances.push(...more);
    this.log(`model copied to ${extra} more R instance${extra > 1 ? 's' : ''} for parallel generation`);
  }

  // (with several instances: the taxa kept by every one of them)
  async features() {
    const code = this.model === 'sd2' ? 'as.integer(sub("^t", "", names(fit$EM_fit$fit$pi0)))' : 'which(keepc)';
    const sets = await Promise.all(this.instances.map(async w => {
      const r = await w.evalR(code);
      try { return new Set(Array.from(await r.toTypedArray(), v => v - 1)); } finally { w.destroy?.(r); }
    }));
    return [...sets[0]].filter(t => sets.every(x => x.has(t)));
  }

  close() { this.closed = true; for (const w of new Set([...this.instances, ...this.live])) { try { w.close(); } catch {} } this.instances = []; this.live.clear(); }
}
