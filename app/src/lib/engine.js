// Power analysis orchestration (simulation-based power): for each per-group sample size n, draw `reps`
// two-group sample sets, test each with PERMANOVA, and report power = share of p < alpha.
import { Pool } from './pool.js';
import { dmMoM, mixSeed } from './stats.js';
// R seeds must be integers below 2^31; the simulators add small offsets (group, cell), so stay below 2e9
const rSeed = (...xs) => (mixSeed(...xs) % 2000000000) + 1;
import { RSimulator } from './rsim.js';
import { parseNewick, unifracContext } from './phylo.js';
import { RTester, DA_TESTS } from './rtest.js';
import { eligibleTaxa, spikesFor, multFrom, score } from './da.js';
import { MAX_LOOKS } from './stated.js';

export const METHODS = {
  // PERMANOVA only (stated_engine.js): resampling up to half the smallest pilot group, then the stated-effect design
  auto: { label: 'Resampling, then stated effect', engine: 'js', permOnly: true },
  resample: { label: 'Resampling', engine: 'js' },
  stated: { label: 'Stated effect', engine: 'js', permOnly: true },
  dm: { label: 'Dirichlet-multinomial', engine: 'js' },
  sd2: { label: 'SparseDOSSA2', engine: 'r' },
  midas: { label: 'MIDASim', engine: 'r' },
};
export const DISTANCES = {
  bray: { label: 'Bray–Curtis' },
  jaccard: { label: 'Jaccard (presence/absence)' },
  aitchison: { label: 'Aitchison (CLR, pseudocount 1)' },
  unifrac_u: { label: 'Unweighted UniFrac', tree: true },
  unifrac_w: { label: 'Weighted UniFrac (normalized)', tree: true },
};

export function wilson(x, n, z = 1.96) {
  const p = x / n, d = 1 + z * z / n, c = (p + z * z / (2 * n)) / d, h = z * Math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d;
  return [Math.max(0, c - h), Math.min(1, c + h)];
}

export function groupSummary(ds, variable) {
  const counts = new Map();
  for (const v of ds.meta[variable]) if (!isMissing(v)) counts.set(String(v), (counts.get(String(v)) || 0) + 1);
  return [...counts.entries()].sort((a, b) => b[1] - a[1]);
}

export const isMissing = v => v == null || v === '' || /^(na|nan|none|null|missing|unknown|not applicable|not provided)$/i.test(String(v).trim());

// Covariate type from the values of the given samples: numeric if every non-missing value is a number.
// Categorical levels are ordered by frequency (the most common is the reference level).
export function covariateInfo(values) {
  const v = values.filter(x => !isMissing(x));
  const uniq = new Map(); for (const x of v) uniq.set(String(x), (uniq.get(String(x)) || 0) + 1);
  const numeric = v.length > 0 && v.every(x => x !== '' && Number.isFinite(+x)) && uniq.size > 2;
  const levels = numeric ? [] : [...uniq.entries()].sort((a, b) => b[1] - a[1]).map(x => x[0]);
  const usable = v.length >= 4 && uniq.size >= 2 && (numeric || levels.length <= Math.min(20, Math.floor(v.length / 3)));
  return { type: numeric ? 'numeric' : 'categorical', levels, missing: values.length - v.length, unique: uniq.size, usable };
}

// The chosen groups (levels[0] is the reference), restricted to taxa observed in them (optionally the top
// taxaCap by prevalence). Samples with a missing covariate are dropped. cov: per group, per sample, the
// covariate values (strings for categorical, numbers for numeric).
// Paired / repeated measures (subject = metadata column): only subjects with a sample at every chosen level are
// kept, and idx[g][s] is subject s's sample at level g (the first one if several), so groups align by subject.
export function prepareGroups(ds, variable, levels, taxaCap = 0, covariates = [], subject = null) {
  let missing = 0, subjects = null;
  let idx = levels.map(l => ds.meta[variable].map((v, i) => {
    if (String(v) !== l) return -1;
    if (covariates.some(c => isMissing(ds.meta[c][i])) || (subject && isMissing(ds.meta[subject][i]))) { missing++; return -1; }
    return i;
  }).filter(i => i >= 0));
  let multi = 0;   // samples left out because their subject already had a sample at that level
  if (subject) {
    const at = idx.map(g => { const m = new Map(); for (const i of g) { const s = String(ds.meta[subject][i]); if (isMissing(ds.meta[subject][i])) continue; if (!m.has(s)) m.set(s, i); else multi++; } return m; });
    subjects = [...at[0].keys()].filter(s => at.every(m => m.has(s)));
    idx = at.map(m => subjects.map(s => m.get(s)));
  }
  const all = idx.flat();
  const covInfo = covariates.map(c => ({ name: c, ...covariateInfo(all.map(i => ds.meta[c][i])) }));
  const T = ds.taxa.length, prev = new Float64Array(T), tot = new Float64Array(T);
  for (const g of idx) for (const i of g) { const r = ds.counts[i]; for (let t = 0; t < T; t++) { if (r[t] > 0) prev[t]++; tot[t] += r[t]; } }
  let keep = [...Array(T).keys()].filter(t => tot[t] > 0);
  if (taxaCap > 0 && keep.length > taxaCap) keep = keep.sort((a, b) => prev[b] - prev[a] || tot[b] - tot[a]).slice(0, taxaCap).sort((a, b) => a - b);
  const rows = idx.map(g => g.map(i => Int32Array.from(keep, t => ds.counts[i][t])));
  const cov = idx.map(g => g.map(i => covInfo.map(c => c.type === 'numeric' ? +ds.meta[c.name][i] : String(ds.meta[c.name][i]))));
  // read depths of the compared samples over the taxa kept (with a taxa cap, the depth the simulators will spread
  // over those taxa; without one, the samples' full depth)
  const depths = Float64Array.from(rows.flat(), r => r.reduce((a, b) => a + b, 0)).filter(d => d > 0);
  return { rows, keep, taxa: keep.map(t => ds.taxa[t]), depths, sizes: idx.map(g => g.length), sampleIdx: idx, cov, covInfo, missing, subjects, multi };
}

// ---- covariates with model-based simulators: one fitted model per group x covariate cell ----
export function cellFitOK(cfg, ds, covs) {
  // typed from the samples in the chosen groups, as the covariate list in the UI and prepareGroups are
  const inSel = ds.meta[cfg.variable].map(v => cfg.levels.includes(String(v)));
  return covs.every(c => covariateInfo(ds.meta[c].filter((_, i) => inSel[i])).type === 'categorical');
}
// Units: within each group, samples sharing the same covariate values. Cells smaller than minCell are pooled into
// one unit per group (its samples keep their own covariate values, assigned in turn).
export function buildUnits(G, groups = null, minCell = 5) {
  const units = [];
  (groups || G.rows.map((_, g) => g)).forEach(g => {
    const byKey = new Map();
    G.cov[g].forEach((v, i) => { const key = v.join('\u0001'); if (!byKey.has(key)) byKey.set(key, []); byKey.get(key).push(i); });
    const big = [...byKey.entries()].filter(([, m]) => m.length >= minCell), small = [...byKey.entries()].filter(([, m]) => m.length < minCell);
    for (const [key, m] of big) units.push({ g, key, members: m, pooled: false });
    const rest = small.flatMap(([, m]) => m);
    if (rest.length >= 2 || (!big.length && rest.length)) units.push({ g, key: '(pooled small cells)', members: rest, pooled: true });
    else if (rest.length) { const u = units.filter(x => x.g === g).sort((a, b) => b.members.length - a.members.length)[0]; u.members.push(...rest); u.pooled = true; }
  });
  units.forEach(u => { u.rows = u.members.map(i => G.rows[u.g][i]); u.covVals = u.members.map(i => G.cov[u.g][i]); });
  return units;
}
// n samples of group g spread over its units in proportion to their pilot sizes (largest remainder)
export function allocate(units, g, n) {
  const us = units.map((u, i) => ({ i, m: u.g === g ? u.members.length : 0 })).filter(x => x.m > 0);
  const tot = us.reduce((a, x) => a + x.m, 0), raw = us.map(x => n * x.m / tot), out = new Array(units.length).fill(0);
  us.forEach((x, j) => { out[x.i] = Math.floor(raw[j]); });
  let left = n - out.reduce((a, b) => a + b, 0);
  us.map((x, j) => ({ i: x.i, r: raw[j] - Math.floor(raw[j]) })).sort((a, b) => b.r - a.r).forEach(x => { if (left > 0) { out[x.i]++; left--; } });
  return out;
}
// covariate values for the samples of a unit, in turn (pure cells: all the same)
export const unitCov = (u, i) => u.covVals[i % u.covVals.length];
const fitUnitDM = u => {
  const K = u.rows[0].length, idx = [...Array(K).keys()].filter(t => u.rows.some(r => r[t] > 0));
  const fit = dmMoM(u.rows.map(r => idx.map(t => r[t])));
  return { gamma: fit.gamma, idx: Int32Array.from(idx), theta: fit.theta };
};

// Numeric settings, checked and normalised before a run (an empty number field arrives as null). Throws a
// readable error for anything that cannot run, e.g. a step of 0 (an endless design loop) or an empty target.
export function checkSettings(cfg) {
  const c = { ...cfg }, da = c.analysis === 'da', type = c.powerType || 'apriori';
  const num = (key, label, lo, hi, { int = false, open = false } = {}) => {
    const raw = c[key], v = raw === null || raw === '' || raw === undefined ? NaN : Number(raw);
    if (!Number.isFinite(v)) throw new Error(`${label} is empty. Enter a number.`);
    const x = int ? Math.round(v) : v;
    if (open ? !(x > lo && x < hi) : !(x >= lo && x <= hi)) throw new Error(`${label} must be ${open ? 'strictly ' : ''}between ${lo} and ${hi}.`);
    c[key] = x;
  };
  if (type === 'apriori') {
    num('nFrom', 'Smallest n', 2, 100000, { int: true }); num('nTo', 'Largest n', 2, 100000, { int: true }); num('nStep', 'Step', 1, 100000, { int: true });
    if (c.nFrom > c.nTo) throw new Error('Smallest n is larger than largest n.');
  } else if (type === 'sequential') {
    if (da) throw new Error('Sequential designs are available for PERMANOVA only.');
    num('seqMax', 'Largest n per group', 2, 100000, { int: true });
    if (c.seqDesign === 'internal') {   // internal pilot: first batch, then n re-estimated on a grid
      num('ipFirst', 'First batch', 2, 100000, { int: true }); num('ipStep', 'Re-estimated n in steps of', 1, 100000, { int: true });
      if (c.ipFirst >= c.seqMax) throw new Error(`The first batch (${c.ipFirst} per group) must be smaller than the largest n per group (${c.seqMax}).`);
      if (Math.ceil((c.seqMax - c.ipFirst) / c.ipStep) + 1 > 40) throw new Error(`At most 40 sample sizes for the re-estimated n: use steps of at least ${Math.ceil((c.seqMax - c.ipFirst) / 39)}.`);
    } else {
      num('seqStep', 'Look every', 2, 100000, { int: true });
      if (c.seqMax % c.seqStep) throw new Error(`Largest n per group (${c.seqMax}) must be a multiple of the look interval (${c.seqStep}).`);
      if (c.seqMax / c.seqStep > MAX_LOOKS) throw new Error(`At most ${MAX_LOOKS} looks: with a look every ${c.seqStep}, the largest n can be ${MAX_LOOKS * c.seqStep}.`);
    }
  } else num('nFixed', 'Sample size', 2, 100000, { int: true });
  num('alpha', da ? 'False discovery rate' : 'α', 0, type === 'sequential' ? 0.5 : 1, { open: true });
  num('target', 'Power target', 0, 1, { open: true });
  num('maxMinutes', 'Time limit', 0.1, 100000);
  num('workers', 'Workers', 1, 256, { int: true });
  num('seed', 'Seed', 1, 1000000, { int: true });
  if (!c.subject) num('ratio', 'Allocation ratio', 0.05, 20); else c.ratio = 1;   // paired: every subject at every level
  if (METHODS[c.method]?.engine === 'r') num('taxaCap', 'Taxa used for the model fit', 2, 100000, { int: true });
  if (da && METHODS[c.method]?.engine !== 'r') { if (c.daTaxaCap === null || c.daTaxaCap === '' || c.daTaxaCap === undefined) c.daTaxaCap = 0; num('daTaxaCap', 'Taxa kept (0 = all)', 0, 100000, { int: true }); if (c.daTaxaCap === 1) throw new Error('Keep at least 2 taxa, or 0 for all.'); }
  if (da) {
    num('daReps', 'Simulated datasets per n', 1, 100000, { int: true });
    if (c.daEffect === 'pilot') num('pilotMinFC', 'Minimum pilot fold change', 1, 1000, { open: true });
    else if (type !== 'sensitivity') num('fc', 'Fold change', 1, 1000, { open: true });
    num('spikeShare', 'Share of taxa changed', 0, 1); num('spikeMinPrev', 'Minimum prevalence for changed taxa', 0, 1); num('testPrev', 'Prevalence filter', 0, 1);
    if (DA_TESTS[c.daTest]?.engine === 'r') num('rInstances', 'R instances for the tests', 1, 16, { int: true });
    if (METHODS[c.method]?.engine === 'r') num('rSimInstances', 'R instances generating datasets', 1, 16, { int: true });
  } else {
    num('reps', 'Replicates per n', 1, 1000000, { int: true });
    num('perms', 'Permutations', 99, 1000000, { int: true });   // fewer cannot reach p < 0.01
    if (type !== 'sensitivity') num('effect', 'Effect strength', 0, 100);
    if (METHODS[c.method]?.permOnly || type === 'sequential') {
      if (c.statedEffect === 'omega2') num('statedOmega2', 'Stated ω²', 0, 1, { open: true });
      if (c.statedEffect === 'cohenf') num('statedF', "Stated Cohen's f", 0, 10, { open: true });
    }
  }
  return c;
}
// One promise per run that rejects when the run is cancelled or hits its time limit. webR's close() does not
// settle calls in flight, so every await on R races against this instead of hanging the run.
export function abortable(signal) {
  let fail; const p = new Promise((_, rej) => { fail = rej; }); p.catch(() => {});
  const stop = () => fail(new Error('cancelled'));
  if (signal.aborted) stop(); else signal.addEventListener('abort', stop, { once: true });
  return { guard: x => Promise.race([x, p]), stop };
}
// Worker init payload. Builds the UniFrac context when a tree distance is chosen.
function workerData(ds, G, dist) {
  let uf = null;
  if (DISTANCES[dist].tree) {
    if (!ds.tree) throw new Error('UniFrac needs a phylogenetic tree. Add a Newick or rooted-tree.qza file, or choose another distance.');
    const ctx = unifracContext(parseNewick(ds.tree), G.taxa);
    if (ctx.missing === G.taxa.length) throw new Error('None of the taxa IDs match tips of the tree.');
    uf = ctx;
  }
  return { nTaxa: G.keep.length, groups: G.rows.map((r, g) => ({ rows: r, cov: G.cov[g] })), covInfo: G.covInfo, paired: !!G.subjects, depths: G.depths, dm: null, uf, ufMissing: uf?.missing || 0 };
}

// Real-data summary for the report: PCoA, PERMANOVA and PERMDISP on the two pilot groups.
export async function runPilot(ds, variable, levels, dist, seed = 1, covariates = [], subject = null) {
  const G = prepareGroups(ds, variable, levels, 0, covariates, subject);
  if (G.sizes.some(s => s < 2)) throw new Error(subject ? `Fewer than 2 subjects have a sample at every chosen level of ${variable}.` : `Each group needs at least 2 samples${covariates.length ? ' with covariate values' : ''}.`);
  const pool = new Pool(1);
  try {
    await pool.init(workerData(ds, G, dist));
    const r = await pool.run({ type: 'pilot', dist, seed });
    const depth = G.rows.map(rows => rows.map(r => r.reduce((a, b) => a + b, 0)).sort((a, b) => a - b));
    return { ...r, sizes: G.sizes, depth, taxa: G.keep.length, covInfo: G.covInfo, missing: G.missing, subjects: G.subjects?.length || 0, sampleIdx: G.sampleIdx };
  } finally { pool.terminate(); }
}

export async function runPower(ds, cfg, ui) {
  cfg = checkSettings(cfg);
  const t0 = performance.now(), deadline = t0 + cfg.maxMinutes * 60000;
  const log = m => ui.onLog(`${((performance.now() - t0) / 1000).toFixed(1).padStart(6)} s  ${m}`);
  const engineR = METHODS[cfg.method].engine === 'r', covs = cfg.covariates || [];
  const paired = !!cfg.subject;
  if (paired && cfg.method !== 'resample') throw new Error('Paired and repeated-measures designs need the resampling simulator, which keeps each subject\'s own samples together.');
  if (covs.length && cfg.method !== 'resample' && !cellFitOK(cfg, ds, covs)) throw new Error('Model-based simulators can adjust only for categorical covariates (each group × covariate cell is fitted separately). Use resampling for numeric covariates.');
  const G = prepareGroups(ds, cfg.variable, cfg.levels, engineR ? cfg.taxaCap : 0, covs, cfg.subject || null), k = G.rows.length;
  if (G.sizes.some(s => s < 2)) throw new Error(paired ? `Fewer than 2 subjects have a sample at every chosen level of ${cfg.variable}.` : `Each group needs at least 2 samples${covs.length ? ' with covariate values' : ''} (${cfg.levels.map((l, g) => `${l}: ${G.sizes[g]}`).join(', ')}).`);
  const ratio = paired ? 1 : cfg.ratio > 0 ? cfg.ratio : 1, nB = n => paired ? n : Math.max(2, Math.round(n * ratio));
  if (paired) log(`paired design: ${G.subjects.length} subjects (${cfg.subject}) with a sample at every level; permutations within subject, as adonis2(d ~ subject + ${covs.length ? covs.join(' + ') + ' + ' : ''}group, strata = subject)`);
  if (paired && G.multi) log(`warning: ${G.multi} samples were left out because their subject already had a sample at that level (only the first is used). Check that ${cfg.subject} identifies subjects.`);
  const sizesFor = n => [n, ...Array(k - 1).fill(nB(n))];
  log(`${cfg.levels.map((l, g) => `${l}: ${G.sizes[g]}`).join(', ')} samples; ${G.keep.length} taxa`);
  if (covs.length) log(`adjusting for ${G.covInfo.map(c => `${c.name} (${c.type === 'numeric' ? 'numeric' : `${c.levels.length} levels`})`).join(', ')}; group tested last, as adonis2(d ~ ${covs.join(' + ')} + group)` + (G.missing ? `; ${G.missing} samples with missing covariates dropped` : ''));

  // design points, as G*Power's types of power analysis
  const type = cfg.powerType || 'apriori', w0 = Math.min(1, Math.max(0, (cfg.effect ?? 100) / 100));
  let design;
  if (type === 'apriori') { design = []; for (let n = cfg.nFrom; n <= cfg.nTo; n += cfg.nStep) design.push({ n, w: w0, x: n }); }
  else if (type === 'posthoc') design = [{ n: cfg.nFixed, w: w0, x: cfg.nFixed }];
  else design = [1, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1].map(w => ({ n: cfg.nFixed, w, x: w }));
  if (cfg.method === 'resample') {
    const ok = n => sizesFor(n).every((m, g) => m <= G.sizes[g]);
    if (design.some(d => !ok(d.n))) log(`Resampling draws without replacement, so sample sizes are capped by the pilot groups (${G.sizes.join(', ')}).`);
    design = design.filter(d => ok(d.n));
    if (!paired && design.some(d => d.w < 1 && sizesFor(d.n).reduce((a, b) => a + b, 0) > G.sizes[0]))
      log(`With effect strength below 100%, the reference group also supplies the mixed-in samples; where that needs more than its ${G.sizes[0]} samples, only the extra mixed-in samples are drawn with replacement.`);
  }
  if (!design.length) throw new Error('No sample sizes to test. With resampling, n cannot exceed the pilot group sizes.');
  if (type !== 'sensitivity' && w0 < 1) log(`effect strength ${Math.round(w0 * 100)}% of the pilot effect (non-reference samples drawn from the reference group with probability ${(1 - w0).toFixed(2)})`);

  const workers = Math.max(1, Math.min(cfg.workers, navigator.hardwareConcurrency || 4));
  const pool = new Pool(workers);
  let sim = null, stopReason = null;
  const ab = abortable(ui.signal), guard = ab.guard;
  const cancel = () => { pool.terminate(); sim?.close(); };
  const onAbort = () => { stopReason = stopReason || 'cancelled'; cancel(); };
  ui.signal.addEventListener('abort', onAbort);
  const timer = setTimeout(() => { stopReason = 'time limit'; cancel(); ab.stop(); }, Math.max(0, deadline - performance.now()));

  const points = [];
  try {
    const init = workerData(ds, G, cfg.dist);
    if (init.ufMissing) log(`${init.ufMissing} taxa are not in the tree and are ignored by UniFrac`);
    const cells = covs.length > 0 && cfg.method !== 'resample';
    let units = null;
    if (cells) {
      units = buildUnits(G);
      if (units.length > 16) throw new Error(`The covariates split the groups into ${units.length} cells; at most 16 can be fitted. Use fewer covariate levels or resampling.`);
      log(`model fitted per group x covariate cell: ${units.map(u => `${cfg.levels[u.g]} / ${u.key.replace(/\u0001/g, ', ')} (${u.members.length})`).join('; ')}`);
      // a non-reference sample mixed in (w < 1) comes from the reference unit with the same covariate values
      units.forEach(u => { const same = units.find(v => v.g === 0 && v.key === u.key); u.src = u.g === 0 ? -1 : units.indexOf(same || units.filter(v => v.g === 0).sort((a, b) => b.members.length - a.members.length)[0]); });
      init.units = units.map(u => ({ g: u.g, src: u.src, covVals: u.covVals }));
      if (cfg.method === 'dm') { ui.onPhase('Fitting Dirichlet-multinomial per cell'); units.forEach((u, i) => { init.units[i].dm = fitUnitDM(u); }); }
    }
    if (cfg.method === 'dm' && !cells) {
      ui.onPhase('Fitting Dirichlet-multinomial (method of moments)');
      init.dm = G.rows.map((rows, g) => {
        const idx = [...Array(G.keep.length).keys()].filter(t => rows.some(r => r[t] > 0));
        const fit = dmMoM(rows.map(r => idx.map(t => r[t])));
        log(`${cfg.levels[g]}: DM fit, theta = ${fit.theta.toFixed(4)}`);
        return { gamma: fit.gamma, idx: Int32Array.from(idx) };
      });
    }
    if (engineR) {
      sim = new RSimulator(cfg.method, log);
      await guard(sim.start(cells ? units.map(u => u.rows) : G.rows, G.depths, { seed: cfg.seed, onPhase: ui.onPhase, exact: cfg.sd2Exact }));
    }
    ui.onPhase(`Starting ${workers} worker${workers > 1 ? 's' : ''}`);
    await guard(pool.init(init));

    const total = design.length * cfg.reps; let done = 0;
    for (const { n, w, x } of design) {
      const sizes = sizesFor(n), m = sizes[1];
      ui.onPhase(type === 'sensitivity' ? `Testing ${Math.round(w * 100)}% of the pilot effect at n = ${n}` : ratio === 1 ? `Testing n = ${n} per group` : `Testing n = ${n} and ${m}`);
      const tn = performance.now(), K = G.keep.length;
      // R simulators: with w < 1 the reference batch also carries the samples mixed into the other groups
      let per = sizes.map((s0, g) => g === 0 && w < 1 ? s0 + sizes.slice(1).reduce((a, b) => a + b, 0) : s0), alloc = null;
      if (cells) {
        alloc = new Array(units.length).fill(0);
        sizes.forEach((m0, g) => allocate(units, g, m0).forEach((c, i) => { alloc[i] += c; }));
        per = alloc.map((c, i) => c + (w < 1 && units[i].g === 0 ? units.reduce((a, v, j) => a + (v.src === i ? alloc[j] : 0), 0) : 0));
      }
      const batches = engineR ? await guard(sim.generate(per.map(x => x * cfg.reps), rSeed(cfg.seed, n, Math.round(w * 100), 1))) : null;
      const jobs = [];
      for (let rep = 0; rep < cfg.reps; rep++) {
        const task = { method: engineR ? 'sim' : cfg.method, sizes, rep, seed: cfg.seed, dist: cfg.dist, perms: cfg.perms, w, alpha: cfg.alpha, alloc, keep: rep === 0 && !!ui.onExample };
        let transfer = [];
        if (engineR) {
          const counts = batches.map((b, g) => b.slice(rep * per[g] * K, (rep + 1) * per[g] * K));
          task.sim = { taxa: K, counts }; transfer = counts.map(c => c.buffer);
        }
        jobs.push(pool.run(task, transfer).then(r => { done++; ui.onProgress(done, total); return r; }));
      }
      const all = await guard(Promise.all(jobs));
      // one simulated dataset per design point (replicate 1), for the simulated-vs-pilot figures
      const ex = all.find(r => r.example)?.example;
      if (ex) ui.onExample({ x, n, nB: m, flat: ex.flat, group: ex.group, pilot: G.rows, taxa: G.taxa });
      // replicates where the test could not run (a group with < 2 non-empty samples, or no degrees of freedom
      // left for the group term) are left out of the denominator and reported, instead of counting as misses
      const res = all.filter(r => !r.invalid && Number.isFinite(r.F)), invalid = all.length - res.length;
      if (!res.length) throw new Error(`No replicate at n = ${n} could be tested: ${all.find(r => r.invalid)?.invalid || 'the group term has no degrees of freedom left after the covariates (the covariates are confounded with the groups)'}.`);
      if (invalid) log(`n = ${n}: ${invalid} of ${all.length} replicates could not be tested (${all.find(r => r.invalid)?.invalid || 'no degrees of freedom for the group term'}) and were left out`);
      const hits = res.filter(r => r.p < cfg.alpha).length;
      const ok = res.filter(r => Number.isFinite(r.R2)), avg = f => ok.reduce((a, r) => a + f(r), 0) / (ok.length || 1);
      const med = a => { const s = [...a].sort((p, q) => p - q); return s.length ? s[Math.floor(s.length / 2)] : NaN; };
      const pt = { n, nB: m, w, x, power: hits / res.length, ci: wilson(hits, res.length), meanR2: avg(r => r.R2), meanW2: avg(r => r.w2),
        df: med(ok.map(r => r.df)), dfr: med(ok.map(r => r.dfr)), crit: med(ok.map(r => r.crit)), meanF: avg(r => r.F),
        dist: { F: ok.map(r => r.F), nullF: ok.flatMap(r => r.nullF || []) },
        reps: res.length, invalid, seconds: (performance.now() - tn) / 1000, dropped: res.reduce((a, r) => a + (r.dropped || 0), 0) };
      points.push(pt); ui.onPoint(pt);
      log(`${type === 'sensitivity' ? `effect ${Math.round(w * 100)}%, ` : ''}n = ${n}${ratio !== 1 ? `/${m}` : ''}: power ${pt.power.toFixed(2)} (95% CI ${pt.ci[0].toFixed(2)}-${pt.ci[1].toFixed(2)}), omega2 ${pt.meanW2.toFixed(4)}, critical F ${pt.crit?.toFixed(2)}, ${pt.seconds.toFixed(1)} s`);
      if (cfg.stopAtTarget && type === 'apriori' && pt.power >= cfg.target) { stopReason = 'target reached'; break; }
      if (type === 'sensitivity' && pt.power < cfg.target) { stopReason = 'power fell below the target'; break; }
    }
    stopReason = stopReason || 'finished';
  } catch (e) {
    if (!stopReason) throw e;
  } finally {
    clearTimeout(timer); ui.signal.removeEventListener('abort', onAbort); cancel();
  }
  const minutes = (performance.now() - t0) / 60000;
  log(`stopped: ${stopReason} after ${minutes.toFixed(1)} min`);
  return { points, stopReason, minutes, taxa: G.keep.length, sizes: G.sizes, covInfo: G.covInfo, missing: G.missing };
}

// Differential-abundance power. The reference group (levels[0]) is the population; every dataset draws all k
// groups from it, and each other group gets its own random share of eligible taxa changed by fc (half up, half
// down). Power = mean share of the changes detected (right taxon, group and direction) at FDR q; also the
// empirical FDR. With covariates (resampling only), each drawn sample keeps its covariate values and the
// R tests adjust for them.
export async function runDA(ds, cfg, ui) {
  cfg = checkSettings(cfg);
  const t0 = performance.now(), deadline = t0 + cfg.maxMinutes * 60000;
  const log = m => ui.onLog(`${((performance.now() - t0) / 1000).toFixed(1).padStart(6)} s  ${m}`);
  const simR = METHODS[cfg.method].engine === 'r', testR = DA_TESTS[cfg.daTest].engine === 'r', covs = cfg.covariates || [];
  const paired = !!cfg.subject;
  if (paired && cfg.method !== 'resample') throw new Error('Paired and repeated-measures designs need the resampling simulator, which keeps each subject\'s own samples together.');
  if (covs.length && cfg.method !== 'resample' && !cellFitOK(cfg, ds, covs)) throw new Error('Model-based simulators can adjust only for categorical covariates (each covariate cell is fitted separately). Use resampling for numeric covariates.');
  if (covs.length && !testR) throw new Error('The Wilcoxon test cannot adjust for covariates. Choose ANCOM-BC2 or MaAsLin 3.');
  if (paired && cfg.daTest === 'ancombc2') throw new Error('ANCOM-BC2 is not offered for paired designs: without its pseudocount sensitivity analysis its false discovery rate is not controlled (51-81% in tests), and with it a paired run takes minutes per dataset. Use MaAsLin 3 (random subject intercept) or the Wilcoxon signed-rank test.');
  // taxa: the model fit's cap for R simulators; for resampling and DM, optionally the most prevalent daTaxaCap (0 = all),
  // which shortens slow tests (MaAsLin 3 with a subject random intercept) at the cost of a smaller BH family
  const G = prepareGroups(ds, cfg.variable, cfg.levels, simR ? cfg.taxaCap : cfg.daTaxaCap > 0 ? cfg.daTaxaCap : 0, covs, cfg.subject || null), K = G.keep.length, k = cfg.levels.length;
  if (G.sizes.some(s => s < 2)) throw new Error(paired ? `Fewer than 2 subjects have a sample at every chosen level of ${cfg.variable}.` : `Each group needs at least 2 samples${covs.length ? ' with covariate values' : ''} (${cfg.levels.map((l, g) => `${l}: ${G.sizes[g]}`).join(', ')}).`);
  const ref = paired ? G.rows.flat() : G.rows[0];   // the population the changes are added to
  const ratio = paired ? 1 : cfg.ratio > 0 ? cfg.ratio : 1, nB = n => paired ? n : Math.max(2, Math.round(n * ratio));
  const sizesFor = n => [n, ...Array(k - 1).fill(nB(n))], sum = a => a.reduce((x, y) => x + y, 0);
  log(paired ? `paired design: ${G.subjects.length} subjects (${cfg.subject}) with samples at ${cfg.levels.join(', ')}; ${K} taxa; ${DA_TESTS[cfg.daTest].label} at FDR ${cfg.alpha}, ${testR ? 'subject as a random intercept' : 'signed-rank test within subject'}`
    : `reference group ${cfg.levels[0]}: ${ref.length} samples, ${K} taxa; ${k} simulated groups; ${DA_TESTS[cfg.daTest].label} at FDR ${cfg.alpha}`);
  if (paired && G.multi) log(`warning: ${G.multi} samples were left out because their subject already had a sample at that level (only the first is used). Check that ${cfg.subject} identifies subjects.`);
  if (covs.length) log(`adjusting for ${G.covInfo.map(c => c.name).join(', ')}` + (G.missing ? `; ${G.missing} samples with missing covariates dropped` : ''));

  const type = cfg.powerType || 'apriori';
  // effect: 'spike' (random taxa x fold change) or 'pilot' (the taxa that differ in the pilot by at least
  // pilotMinFC, each with its own observed fold change; in sensitivity runs the observed log fold changes are scaled)
  const pilotFx = cfg.daEffect === 'pilot', kind = cfg.spikeKind || 'abundance';
  if (kind !== 'abundance' && cfg.method !== 'sd2') throw new Error('Prevalence changes are simulated only with SparseDOSSA2.');
  if (kind !== 'abundance' && cfg.daTest === 'ancombc2') log('note: ANCOM-BC2 tests abundance only; prevalence changes are detected only through their effect on abundance');
  let design;
  if (type === 'apriori') { design = []; for (let n = cfg.nFrom; n <= cfg.nTo; n += cfg.nStep) design.push({ n, fc: pilotFx ? 1 : cfg.fc, x: n }); }
  else if (type === 'posthoc' && pilotFx) design = [{ n: cfg.nFixed, fc: 1, x: cfg.nFixed }];
  else if (type === 'posthoc') design = [{ n: cfg.nFixed, fc: cfg.fc, x: cfg.nFixed }];
  else design = pilotFx ? [0.25, 0.5, 0.75, 1, 1.25, 1.5, 2].map(sc => ({ n: cfg.nFixed, fc: sc, x: sc }))
    : [1.25, 1.5, 2, 3, 4, 6, 8, 12, 16].map(fc => ({ n: cfg.nFixed, fc, x: fc }));
  if (cfg.method === 'resample') {
    const ok = n => paired ? n <= G.subjects.length : sum(sizesFor(n)) <= ref.length;
    if (design.some(d => !ok(d.n))) log(paired ? `Paired resampling draws subjects without replacement, so n cannot exceed ${G.subjects.length}.` : `Resampling splits the ${ref.length} ${cfg.levels[0]} samples into the ${k} groups, so the total cannot exceed ${ref.length}.`);
    design = design.filter(d => ok(d.n));
  }
  if (!design.length) throw new Error(`No sample sizes to test. With resampling, all ${k} simulated groups come from the ${ref.length} ${cfg.levels[0]} samples; choose a smaller n or a model-based simulator.`);

  const workers = Math.max(1, Math.min(cfg.workers, navigator.hardwareConcurrency || 4));
  const pool = new Pool(workers);
  let sim = null, tester = null, stopReason = null;
  const ab = abortable(ui.signal), guard = ab.guard;
  const cancel = () => { pool.terminate(); sim?.close(); tester?.close(); };
  const onAbort = () => { stopReason = stopReason || 'cancelled'; cancel(); };
  ui.signal.addEventListener('abort', onAbort);
  const timer = setTimeout(() => { stopReason = 'time limit'; cancel(); ab.stop(); }, Math.max(0, deadline - performance.now()));

  const points = [], perTaxon = { taxa: G.taxa, meanRel: null, hits: null, times: null, n: 0 };
  const rel = new Float64Array(K);
  for (const r of ref) { let d = 0; for (const v of r) d += v; if (d) for (let t = 0; t < K; t++) rel[t] += r[t] / d / ref.length; }
  perTaxon.meanRel = Array.from(rel);
  try {
    const init = paired ? { nTaxa: K, groups: G.rows.map((r, g) => ({ rows: r, cov: G.cov[g] })), paired: true, covInfo: G.covInfo, depths: G.depths, dm: null, uf: null }
      : { nTaxa: K, groups: [{ rows: ref, cov: G.cov[0] }], covInfo: G.covInfo, depths: G.depths, dm: null, uf: null };
    const cells = covs.length > 0 && cfg.method !== 'resample';
    let units = null;
    if (cells) {
      units = buildUnits(G, [0]);
      if (units.length > 12) throw new Error(`The covariates split ${cfg.levels[0]} into ${units.length} cells; at most 12 can be fitted. Use fewer covariate levels or resampling.`);
      log(`model fitted per covariate cell of ${cfg.levels[0]}: ${units.map(u => `${u.key.replace(/\u0001/g, ', ')} (${u.members.length})`).join('; ')}`);
      if (cfg.method === 'dm') init.units = units.map(u => ({ dm: fitUnitDM(u) }));
    }
    if (cfg.method === 'dm' && !cells) {
      ui.onPhase('Fitting Dirichlet-multinomial to the reference group');
      const idx = [...Array(K).keys()].filter(t => ref.some(r => r[t] > 0));
      const fit = dmMoM(ref.map(r => idx.map(t => r[t])));
      log(`${cfg.levels[0]}: DM fit, theta = ${fit.theta.toFixed(4)}`);
      init.dm = [{ gamma: fit.gamma, idx: Int32Array.from(idx) }];
    }
    let allowed = null;
    if (simR) {
      sim = new RSimulator(cfg.method, log);
      const startSim = sim.start(cells ? units.map(u => u.rows) : [ref], G.depths, { seed: cfg.seed, onPhase: ui.onPhase, exact: cfg.sd2Exact });
      if (testR) { tester = new RTester(cfg.daTest, cfg.rInstances, log); await guard(Promise.all([startSim, tester.start(() => {})])); }
      else await guard(startSim);
      allowed = new Set(await guard(sim.features()));
    } else if (testR) {
      tester = new RTester(cfg.daTest, cfg.rInstances, log); await guard(tester.start(ui.onPhase));
    }
    const eligible = eligibleTaxa(ref, cfg.spikeMinPrev, allowed);
    if (!eligible.length) throw new Error(`No taxa are present in at least ${Math.round(cfg.spikeMinPrev * 100)}% of the ${cfg.levels[0]} samples. Lower that threshold.`);
    let pilotSpike = null, pilotLog = null;
    if (pilotFx) {
      // observed fold changes of mean relative abundance, each other group vs the reference, on eligible taxa
      const meanRel = rows => { const m = new Float64Array(K); for (const r of rows) { let d = 0; for (const v of r) d += v; if (d) for (let t = 0; t < K; t++) m[t] += r[t] / d / rows.length; } return m; };
      const A = meanRel(G.rows[0]); pilotSpike = new Int8Array((k - 1) * K); pilotLog = new Float64Array((k - 1) * K);
      const thr = Math.log(cfg.pilotMinFC || 2);
      for (let j = 1; j < k; j++) { const B = meanRel(G.rows[j]); for (const t of eligible) {
        if (!(A[t] > 0 && B[t] > 0)) continue;
        const lf = Math.max(-Math.log(16), Math.min(Math.log(16), Math.log(B[t] / A[t])));
        if (Math.abs(lf) >= thr) { pilotSpike[(j - 1) * K + t] = lf > 0 ? 1 : -1; pilotLog[(j - 1) * K + t] = lf; }
      } }
      const nT = pilotSpike.reduce((a, v) => a + (v ? 1 : 0), 0);
      if (!nT) throw new Error(`No eligible taxa differ by at least ${cfg.pilotMinFC || 2}-fold in the pilot. Lower the threshold or use a fixed fold change.`);
      log(`effect from the pilot: ${nT} taxon-group changes of at least ${cfg.pilotMinFC || 2}-fold (observed fold changes, capped at 16), the same taxa in every dataset`);
    } else {
      const kSpiked = Math.max(1, Math.round(cfg.spikeShare * eligible.length));
      log(`${eligible.length} taxa eligible for changes; ${kSpiked} changed per non-reference group (${Math.ceil(kSpiked / 2)} up, ${Math.floor(kSpiked / 2)} down)${type === 'sensitivity' ? '' : `, fold change ${cfg.fc}`}${kind !== 'abundance' ? `, ${kind} changed` : ''}`);
    }
    if (simR && !cells && (cfg.rSimInstances || 1) > 1) await guard(sim.replicate(cfg.rSimInstances - 1, ui.onPhase));
    ui.onPhase(`Starting ${workers} worker${workers > 1 ? 's' : ''}`);
    await guard(pool.init(init));

    const total = design.length * cfg.daReps; let done = 0;
    for (const { n, fc, x } of design) {
      const sizes = sizesFor(n), m = sizes[1];
      ui.onPhase(type === 'sensitivity' ? `Testing a ${fc}-fold change at n = ${n}` : ratio === 1 ? `Testing n = ${n} per group` : `Testing n = ${n} and ${m}`);
      const tn = performance.now(), hits = new Float64Array(K), times = new Float64Array(K);
      let failed = 0;
      const allocs = cells ? sizes.map(m0 => allocate(units, 0, m0)) : null;
      // covariate rows in sample order (group-major, then unit) for the cell-fitted simulators
      const cellCov = cells ? sizes.flatMap((_, g) => units.flatMap((u, ui) => Array.from({ length: allocs[g][ui] }, (_, i) => unitCov(u, i)))) : null;
      const one = async rep => {
        const spike = pilotFx ? pilotSpike : spikesFor(K, k, eligible, cfg.spikeShare, cfg.seed, n, rep);
        const mult = pilotFx ? Float64Array.from(pilotLog, (l, i) => pilotSpike[i] ? Math.exp(l * fc) : 1) : multFrom(spike, fc);
        const task = { type: 'da', method: simR ? 'sim' : cfg.method, sizes, rep, seed: cfg.seed, mult,
          test: testR ? 'none' : 'wilcox', prv: cfg.testPrev, q: cfg.alpha, allocs };
        let transfer = [];
        const seedR = rSeed(cfg.seed, n, rep, Math.round(fc * 100), 2);
        if (simR && !cells) { task.counts = await guard(sim.generateDA(sizes, mult, seedR, rep % sim.instances.length, kind)); transfer = [task.counts.buffer]; }
        else if (simR) {
          // one R instance per cell; reassemble group-major
          const parts = await guard(Promise.all(units.map((u, ui) => { const su = allocs.map(a => a[ui]); return su.some(x => x > 0) ? sim.generateDA(su, mult, seedR + 7 * ui, ui, kind) : null; })));
          const N = sizes.reduce((a, b) => a + b, 0), out = new Int32Array(N * K); let row = 0;
          for (let g = 0; g < k; g++) units.forEach((u, ui) => {
            const m0 = allocs[g][ui]; if (!m0) return;
            const off = allocs.slice(0, g).reduce((a, al) => a + al[ui], 0);
            out.set(parts[ui].subarray(off * K, (off + m0) * K), row * K); row += m0;
          });
          task.counts = out; transfer = [out.buffer];
        }
        let r = simR && testR ? { counts: task.counts } : await guard(pool.run(task, transfer));
        if (testR) {
          const cov = !covs.length ? null : cells ? { info: G.covInfo, rows: cellCov } : { info: G.covInfo, rows: Array.from(r.pick, (i, j) => paired ? G.cov[r.src[j]][i] : G.cov[0][i]) };
          r = await guard(tester.run(r.counts, K, sizes, cov, cfg.alpha, cfg.testPrev, cfg.seed + rep, paired ? r.pick : null, kind));
          // a failed R fit has no detections: leave it out of the estimates (as the paper does) and count it
          if (!r.ok) { failed++; done++; ui.onProgress(done, total); return null; }
        }
        const sc = score(r.det, spike);
        spike.forEach((s, i) => { if (s) times[i % K]++; });
        for (const i of sc.hit) hits[i % K]++;
        done++; ui.onProgress(done, total);
        return sc;
      };
      const res = (await guard(Promise.all(Array.from({ length: cfg.daReps }, (_, rep) => one(rep))))).filter(Boolean);
      if (!res.length) throw new Error(`Every ${DA_TESTS[cfg.daTest].label} fit failed at n = ${n}. Try a larger n or a lower prevalence filter.`);
      if (failed > 0.1 * cfg.daReps) log(`warning: ${failed} of ${cfg.daReps} ${DA_TESTS[cfg.daTest].label} fits failed at n = ${n} and were left out; the estimate rests on ${res.length} datasets`);
      const R = res.length, mean = a => a.reduce((x, y) => x + y, 0) / R;
      const sens = res.map(r => r.sens), mu = mean(sens), sd = Math.sqrt(sens.reduce((a, v) => a + (v - mu) ** 2, 0) / Math.max(1, R - 1));
      const half = 1.96 * sd / Math.sqrt(R);
      const pt = { n, nB: m, fc, x, power: mu, ci: [Math.max(0, mu - half), Math.min(1, mu + half)], fdr: mean(res.map(r => r.fdp)),
        anyHit: res.filter(r => r.tp > 0).length / R, meanDet: mean(res.map(r => r.tp + r.fp)), spiked: res[0].S,
        reps: R, failed, seconds: (performance.now() - tn) / 1000 };
      points.push(pt); ui.onPoint(pt);
      Object.assign(perTaxon, { hits: Array.from(hits), times: Array.from(times), n, nB: m });
      log(`${type === 'sensitivity' ? `${fc}-fold, ` : ''}n = ${n}${ratio !== 1 ? `/${m}` : ''}: sensitivity ${pt.power.toFixed(2)} (95% CI ${pt.ci[0].toFixed(2)}-${pt.ci[1].toFixed(2)}), FDR ${pt.fdr.toFixed(2)}${failed ? `, ${failed} fits failed` : ''}, ${pt.seconds.toFixed(1)} s`);
      if ((cfg.stopAtTarget || type === 'sensitivity') && type !== 'posthoc' && pt.power >= cfg.target) { stopReason = 'target reached'; break; }
    }
    stopReason = stopReason || 'finished';
  } catch (e) {
    if (!stopReason) throw e;
  } finally {
    clearTimeout(timer); ui.signal.removeEventListener('abort', onAbort); cancel();
  }
  const minutes = (performance.now() - t0) / 60000;
  log(`stopped: ${stopReason} after ${minutes.toFixed(1)} min`);
  return { points, stopReason, minutes, taxa: K, sizes: G.sizes, perTaxon, covInfo: G.covInfo, missing: G.missing };
}
