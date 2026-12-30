// PERMANOVA power with a stated effect, the pilot safeguard omega^2 and group-sequential designs (stated.js), run
// on the worker pool. Called by App.svelte for the 'auto' and 'stated' simulators and for sequential designs;
// everything else goes through engine.js runPower.
//   auto:   resampling of the pilot for n up to half the smallest pilot group, the stated-effect design beyond it;
//   stated: the stated-effect design at every n.
// The effect is the pilot's omega^2 (safeguard: lower limit of its two-sided 60% CI; or the point estimate, both
// with the 80% range drawn as a band) or an omega^2 / Cohen's f typed by the user. Reference set: all pilot samples
// pooled (default), the pilot's reference group, or a bundled cohort passed in by the caller.
import { Pool } from './pool.js';
import { checkSettings, prepareGroups, abortable, wilson } from './engine.js';
import { calibration, calibPrecision, calibSE, calibCovers, invertCalibration, safeguard, omegaFromCohenF, pocockNominal, fmtNominal, OMEGA_GRID, CAL_SPLITS, FC_GRID, Z60 } from './stated.js';

// Calibration stops on precision (or 480 splits) only, never on time, so the splits and the fold change depend on
// the data and the seed alone and a run can be reproduced on any machine.
export const MAX_SPLITS = 480;
// calibration grid: computed up to grid value CAL_GRID0 - 1 first (fold change 2), then CAL_GRID_STEP more at a time
const CAL_GRID0 = 5, CAL_GRID_STEP = 4;
export const STATED_EFFECTS = {
  safeguard: 'Pilot ω², safeguarded (lower limit of its 60% CI)',
  point: 'Pilot ω², point estimate',
  omega2: 'An ω² I state',
  cohenf: "A Cohen's f I state",
};
// Why the stated-effect design cannot run with these settings ('' if it can).
export function statedBlock({ analysis, dist, levels, covariates = [], subject }) {
  if (analysis === 'da') return 'The stated-effect design is for PERMANOVA; differential abundance already spikes the reference group.';
  if (dist !== 'bray') return 'The stated-effect design is calibrated for Bray–Curtis only.';
  if (levels.length < 2) return 'The stated-effect design needs at least two groups.';
  if (subject) return 'The stated-effect design is for independent groups, not paired samples.';
  return '';
}
// The largest n per group a reference set of N samples supports (all k groups drawn without replacement from it)
export const refCap = (N, ratio = 1, k = 2) => { let n = Math.floor(N / k); while (n > 1 && n + (k - 1) * Math.max(2, Math.round(n * ratio)) > N) n--; return n; };

// calibrations, kept per dataset object (or cohort key) and reference choice, so later runs reuse their splits
const calByDs = new WeakMap(), calByKey = new Map();
const calSplits = (owner, key) => {
  const top = typeof owner === 'string' ? calByKey : calByDs;
  if (!top.has(owner)) top.set(owner, new Map());
  const m = top.get(owner); if (!m.has(key)) m.set(key, []);
  return m.get(key);
};

function summarise(all, alpha) {
  // replicates that could not be tested are left out of the denominator, as in runPower
  const res = all.filter(r => !r.invalid && Number.isFinite(r.F));
  if (!res.length) throw new Error('No replicate could be tested.');
  const hits = res.filter(r => r.p < alpha).length, avg = f => res.reduce((a, r) => a + f(r), 0) / res.length;
  const med = a => { const s = [...a].sort((p, q) => p - q); return s[Math.floor(s.length / 2)]; };
  return { power: hits / res.length, ci: wilson(hits, res.length), meanR2: avg(r => r.R2), meanW2: avg(r => r.w2), df: med(res.map(r => r.df)), dfr: med(res.map(r => r.dfr)),
    crit: med(res.map(r => r.crit)), meanF: avg(r => r.F), dist: { F: res.map(r => r.F), nullF: res.flatMap(r => r.nullF || []) }, reps: res.length, invalid: all.length - res.length };
}

export async function runStated(ds, cfg, ui, cohort = null) {
  cfg = checkSettings(cfg);
  const t0 = performance.now(), deadline = t0 + cfg.maxMinutes * 60000;
  const log = m => ui.onLog(`${((performance.now() - t0) / 1000).toFixed(1).padStart(6)} s  ${m}`);
  const type = cfg.powerType || 'apriori', seqMode = type === 'sequential', internal = seqMode && cfg.seqDesign === 'internal', auto = cfg.method === 'auto' && !seqMode && type !== 'sensitivity';
  const block = statedBlock({ ...cfg, covariates: cfg.covariates || [] }); if (block) throw new Error(block);
  const covs = cfg.covariates || [], k = cfg.levels.length;
  if (cohort && covs.length) throw new Error('A bundled cohort has none of the covariates. Use the pilot samples as the reference set, or remove the covariates.');
  const G = prepareGroups(ds, cfg.variable, cfg.levels, 0, covs, null);
  if (G.sizes.some(s => s < 2)) throw new Error(`Each group needs at least 2 samples (${cfg.levels.map((l, g) => `${l}: ${G.sizes[g]}`).join(', ')}).`);
  const refChoice = cohort ? 'cohort' : cfg.statedRef === 'group' ? 'group' : 'pooled';
  // reference samples (with their covariate values, which each simulated sample keeps)
  const refAll = cohort ? cohort.rows.map(r => ({ r, c: null })) : (refChoice === 'group' ? [0] : G.rows.map((_, g) => g)).flatMap(g => G.rows[g].map((r, i) => ({ r, c: G.cov[g][i] })));
  const refKept = refAll.filter(x => x.r.some(v => v > 0)), refRows = refKept.map(x => x.r), refCov = covs.length ? refKept.map(x => x.c) : null;
  const Nref = refRows.length, ratio = seqMode ? 1 : cfg.ratio > 0 ? cfg.ratio : 1, nB = n => Math.max(2, Math.round(n * ratio));
  const refLabel = cohort ? cohort.label : refChoice === 'group' ? `the ${Nref} ${cfg.levels[0]} pilot samples` : `all ${Nref} pilot samples (${cfg.levels.join(' and ')} pooled, labels ignored)`;
  const cap = refCap(Nref, ratio, k), half = Math.floor(Math.min(...G.sizes) / 2);
  const useRes = n => auto && n <= half && nB(n) <= half;
  log(`${cfg.levels.map((l, g) => `${l}: ${G.sizes[g]}`).join(', ')} pilot samples; ${G.keep.length} taxa`);
  log(`reference set: ${refLabel}; it supports up to ${cap} per group${ratio !== 1 ? ` (n + ${k > 2 ? `${k - 1} × ` : ''}${ratio}n ≤ ${Nref})` : ''}, ${k > 2 ? `all ${k} groups` : 'both arms'} drawn without replacement${covs.length ? `; adjusting for ${G.covInfo.map(c => c.name).join(', ')} (each simulated sample keeps its own values)` : ''}`);
  if (Nref < 4) throw new Error(`The reference set has ${Nref} samples; it needs at least 4.`);

  const workers = Math.max(1, Math.min(cfg.workers, navigator.hardwareConcurrency || 4));
  const pool = new Pool(workers);
  let stopReason = null;
  const ab = abortable(ui.signal), guard = ab.guard;
  const onAbort = () => { stopReason = stopReason || 'cancelled'; pool.terminate(); };
  ui.signal.addEventListener('abort', onAbort);
  const timer = setTimeout(() => { stopReason = 'time limit'; pool.terminate(); ab.stop(); }, Math.max(0, deadline - performance.now()));
  const points = [], out = { ref: { label: refLabel, N: Nref, cap, choice: refChoice, cohort: cohort?.id || null }, half: auto ? half : 0 };
  try {
    ui.onPhase(`Starting ${workers} worker${workers > 1 ? 's' : ''}`);
    await guard(pool.init({ nTaxa: G.keep.length, groups: G.rows.map((r, g) => ({ rows: r, cov: G.cov[g] })), covInfo: G.covInfo, paired: false, depths: G.depths, dm: null, uf: null, ufMissing: 0, stated: { rows: refRows, cov: refCov } }));

    // ---- effect ----
    const src = cfg.statedEffect || 'safeguard', fromPilot = src === 'safeguard' || src === 'point';
    let target, band = null, pilot = null;
    if (fromPilot) {
      const j = await guard(pool.run({ type: 'pilotOmega' }));
      pilot = safeguard(j); target = src === 'safeguard' ? pilot.safeguard : pilot.w2; band = [pilot.lo, pilot.hi];
      log(`pilot ω² ${pilot.w2.toFixed(5)} (jackknife SE ${pilot.se.toFixed(5)}, ${j.N} samples); safeguard ω² ${pilot.safeguard.toFixed(5)}; 80% range ${pilot.lo.toFixed(5)} to ${pilot.hi.toFixed(5)}; planning with the ${src === 'safeguard' ? 'safeguard' : 'point estimate'}`);
    } else target = src === 'cohenf' ? omegaFromCohenF(cfg.statedF) : cfg.statedOmega2;
    if (!fromPilot) log(`stated effect: ω² ${target.toFixed(5)} (Cohen's f ${Math.sqrt(target / (1 - target)).toFixed(4)})`);
    out.effect = { source: src, target, band, pilot };

    // ---- design points ----
    let design = [];
    if (seqMode) design = [];
    else if (type === 'apriori') for (let n = cfg.nFrom; n <= cfg.nTo; n += cfg.nStep) design.push({ n, x: n, src: useRes(n) ? 'resample' : 'stated', w2: target });
    else if (type === 'posthoc') design = [{ n: cfg.nFixed, x: cfg.nFixed, src: useRes(cfg.nFixed) ? 'resample' : 'stated', w2: target }];
    else design = OMEGA_GRID.map(w => ({ n: cfg.nFixed, x: w, src: 'stated', w2: w }));
    const nMax = seqMode ? cfg.seqMax : Math.max(0, ...design.filter(d => d.src === 'stated').map(d => d.n));
    const over = design.filter(d => d.src === 'stated' && d.n > cap);
    if (over.length || (seqMode && cfg.seqMax > cap)) {
      out.overCap = { n: nMax, cap };
      const msg = `The reference set (${refLabel}) supports up to ${cap} per group, because ${k > 2 ? 'all groups are' : 'both arms are'} drawn without replacement from it${seqMode ? `; the sequential design needs ${cfg.seqMax}` : `; n = ${[...new Set(over.map(d => d.n))].join(', ')} cannot be tested`}. A larger set of samples from the same kind of population is needed (control-type samples only, no cases), for example one of the bundled cohorts, as long as it matches the planned population.`;
      if (seqMode || type === 'sensitivity' || design.length === over.length) throw new Error(msg);
      log(msg); design = design.filter(d => !(d.src === 'stated' && d.n > cap));
    }
    if (auto && design.some(d => d.src === 'resample')) log(`n ≤ ${half} per group (half the smallest pilot group): resampling the pilot groups, which keeps their own effect; larger n: the stated-effect design`);

    // ---- calibration (only if some point needs the stated design with an effect) ----
    // an internal pilot also needs the planning map, the stated-effect power over the omega^2 grid
    const targets = seqMode ? (internal ? [target, ...OMEGA_GRID] : [target]) : type === 'sensitivity' ? OMEGA_GRID : [target, ...(band || [])];
    const needCal = seqMode ? internal || target > 0 : design.some(d => d.src === 'stated') && targets.some(w => w > 0);
    let cal = null;
    if (needCal) {
      // split i always uses the same random stream (seed, i), so cached splits are the ones a fresh run would draw
      const splits = calSplits(cohort ? `cohort|${cohort.key}` : ds, cohort ? `${cfg.seed}|k${k}` : `${cfg.variable}|${cfg.levels.join('+')}|${refChoice}|${covs.join('+')}|${cfg.seed}`);
      // Only a prefix of the fold-change grid is computed: up to just above the largest omega^2 the run inverts at
      // (calibCovers), extended on demand, for every split, with the same draws. The fold changes and SEs are
      // identical to those of the whole grid; the prefix is usually 5 to 13 of the 33 grid values.
      const top = Math.max(0, ...targets.filter(w => w > 0), pilot?.w2 > 0 ? pilot.w2 : 0);
      let L = splits.length ? Math.min(...splits.map(x => x.length)) : CAL_GRID0;
      const add = async () => { const base = splits.length; const r = await guard(Promise.all(Array.from({ length: CAL_SPLITS }, (_, i) => pool.run({ type: 'calib', split: base + i, seed: cfg.seed, from: 0, to: L })))); if (splits.length === base) splits.push(...r.map(x => x.w2)); };
      const extendTo = async L2 => {
        const r = await guard(Promise.all(splits.map((x, i) => x.length >= L2 ? null : pool.run({ type: 'calib', split: i, seed: cfg.seed, from: x.length, to: L2 }))));
        r.forEach((x, i) => { if (x) { const y = new Float64Array(L2); y.set(splits[i]); y.set(x.w2, splits[i].length); splits[i] = y; } });
        L = L2;
      };
      const calNow = async () => {
        if (splits.some(x => x.length < L)) await extendTo(L);
        let c = calibration(splits, FC_GRID.slice(0, L));
        while (!calibCovers(c, top)) { await extendTo(Math.min(FC_GRID.length, L + CAL_GRID_STEP)); c = calibration(splits, FC_GRID.slice(0, L)); }
        return c;
      };
      const splitWord = k > 2 ? `splits into ${k} parts` : 'half-splits';
      ui.onPhase(`Calibrating ω² against fold change (${CAL_SPLITS} ${splitWord} of the reference set)`);
      const tc = performance.now();
      if (splits.length < CAL_SPLITS) await add();
      cal = await calNow();
      let prec = calibPrecision(splits, cal, targets);
      while (prec > 1 && splits.length < MAX_SPLITS) {
        ui.onPhase(`Calibrating: ${splits.length} splits so far, not yet within 5% of the target ω²; adding ${CAL_SPLITS}`);
        await add(); cal = await calNow(); prec = calibPrecision(splits, cal, targets);
      }
      cal.prec = prec;
      log(`calibration: ${splits.length} ${splitWord} of ${k * Math.floor(Nref / k)} samples, ω² from ${cal.w2[0].toFixed(4)} (fold change 1) to ${cal.max.toFixed(4)} (fold change ${+cal.fc.at(-1).toPrecision(3)}${cal.fc.length < FC_GRID.length ? `; the grid was computed only up to just above the largest planned ω², ${top.toFixed(4)}` : ''}); SE at the targets ≤ ${(5 * prec).toFixed(1)}% of each target${prec > 1 ? ' (stopped at the split limit)' : ''}; ${((performance.now() - tc) / 1000).toFixed(1)} s`);
      // the achieved SE of the mean omega^2 at each planned value (as calibPrecision), for the protocol and methods text
      const seAt = (type === 'sensitivity' ? [] : targets).filter(w => w > 0 && w <= cal.max).map(w => ({ w, se: calibSE(splits, invertCalibration(cal, w)) }));
      out.cal = { fc: cal.fc, w2: cal.w2, mono: cal.mono, max: cal.max, splits: splits.length, prec, seAt };
      if (!(target <= cal.max) && type !== 'sensitivity') throw new Error(`ω² = ${target.toFixed(4)} is larger than this reference set can produce: fold changes up to 256 reach ω² ≈ ${cal.max.toFixed(4)}. State a smaller effect, or use another reference set.`);
    }
    if (type === 'sensitivity') { design = design.filter(d => d.w2 <= cal.max); if (!design.length) throw new Error('No ω² of the sensitivity grid is reachable with this reference set.'); }
    const fcFor = w => w > 0 ? invertCalibration(cal, Math.min(w, cal.max)) : 1;

    // ---- internal pilot: planning map, then trials ----
    if (internal) {
      const n1 = cfg.ipFirst, st = cfg.ipStep, nmax = cfg.seqMax, rule = 'safeguard', fc = fcFor(target);
      const grid = []; for (let n = n1; n < nmax; n += st) grid.push(n); grid.push(nmax);
      const W = OMEGA_GRID.filter(w => w <= cal.max), mapReps = Math.min(400, cfg.reps);
      log(`internal pilot: a first batch of ${n1} per group, then n re-estimated from its safeguard ω² (point estimate − ${Z60.toFixed(4)} jackknife SE) as the first of n = ${grid.join(', ')} whose power at that ω² reaches ${cfg.target}; at most ${nmax} per group; one test at the end at α ${cfg.alpha}`);
      log(`planning map: stated-effect power at ${W.length} values of ω² (${W.join(', ')}) for each of the ${grid.length} sample sizes, ${mapReps} studies each`);
      const total = W.length * grid.length * mapReps + 2 * cfg.reps; let done = 0;
      const tick = r => { done++; ui.onProgress(done, total); return r; };
      const tm = performance.now(), P = [];
      for (const n of grid) {
        ui.onPhase(`Planning map: power at n = ${n} per group for ${W.length} values of ω²`);
        P.push(await guard(Promise.all(W.map(w => Promise.all(Array.from({ length: mapReps }, (_, rep) => pool.run({ type: 'stated', n, nB: n, fc: fcFor(w), rep, seed: cfg.seed, perms: cfg.perms, alpha: cfg.alpha, tag: 3, keep: false }).then(tick)))
          .then(rs => summarise(rs, cfg.alpha).power)))));
      }
      // the smallest batch omega^2 at which each n is chosen (for the report): where the map first reaches the target
      const thresholds = P.map(row => { const j = row.findIndex(p => p >= cfg.target); if (j < 0) return null;
        const [w0, p0] = j ? [W[j - 1], row[j - 1]] : [0, cfg.alpha]; return row[j] > p0 ? w0 + (cfg.target - p0) * (W[j] - w0) / (row[j] - p0) : W[j]; });
      log(`planning map: ${((performance.now() - tm) / 1000).toFixed(1)} s; ${grid.map((n, i) => `n = ${n}: ${thresholds[i] === null ? 'never reaches the target' : `chosen from ω² ≥ ${thresholds[i].toFixed(4)}`}`).join('; ')}`);
      ui.onPhase(`Simulating ${cfg.reps} internal-pilot trials with and ${cfg.reps} without the effect`);
      const tn = performance.now();
      const trial = (h0, t) => pool.run({ type: 'internal', nmax, n1, grid, W, P, target: cfg.target, alpha: cfg.alpha, fc, trial: t, seed: cfg.seed, perms: cfg.perms, h0: h0 || !(target > 0), rule }).then(tick);
      const [h1, h0] = await guard(Promise.all([Promise.all(Array.from({ length: cfg.reps }, (_, t) => trial(false, t))), Promise.all(Array.from({ length: cfg.reps }, (_, t) => trial(true, t)))]));
      const sum = rs => { const x = rs.filter(r => r.reject).length, fx = rs.filter(r => r.pFixed < cfg.alpha).length;
        return { reject: x / rs.length, ci: wilson(x, rs.length), meanN: rs.reduce((a, r) => a + r.n, 0) / rs.length, fixed: fx / rs.length, fixedCi: wilson(fx, rs.length),
          share: grid.map(g => rs.filter(r => r.n === g).length / rs.length) }; };
      const s1 = sum(h1), s0 = sum(h0);
      const pt = { n: nmax, nB: nmax, w: 1, x: nmax, power: s1.reject, ci: s1.ci, reps: cfg.reps, invalid: 0, src: 'stated', omega2: target, fc, seconds: (performance.now() - tn) / 1000,
        seq: { design: 'internal', n1, step: st, grid, rule, W, P, mapReps, thresholds, K: grid.length, h1: s1, h0: s0 } };
      points.push(pt); ui.onPoint(pt);
      log(`internal pilot: power ${s1.reject.toFixed(3)} with on average ${s1.meanN.toFixed(1)} per group (fixed design at ${nmax}: ${s1.fixed.toFixed(3)}); without an effect: rejections ${s0.reject.toFixed(3)} (α), on average ${s0.meanN.toFixed(1)} per group; ${pt.seconds.toFixed(1)} s`);
      stopReason = 'finished';
      return { points, stopReason, minutes: (performance.now() - t0) / 60000, taxa: G.keep.length, sizes: G.sizes, covInfo: G.covInfo, missing: G.missing, stated: out };
    }

    // ---- sequential design ----
    if (seqMode) {
      const step = cfg.seqStep, looks = Array.from({ length: cfg.seqMax / step }, (_, i) => (i + 1) * step), K = looks.length, nominal = pocockNominal(K, cfg.alpha), fc = fcFor(target);
      log(`sequential: looks at n = ${looks.join(', ')} per group, Pocock nominal level ${fmtNominal(nominal)} per look (overall α ${cfg.alpha}); ${cfg.reps} trials with the effect and ${cfg.reps} without${target > 0 ? `; fold change ${fc.toFixed(3)} for ω² ${target.toFixed(5)}` : '; ω² ≤ 0, so the trials with the effect equal those without'}`);
      if (nominal * (cfg.perms + 1) < 5) log(`note: with ${cfg.perms} permutations the smallest p-value is 1/${cfg.perms + 1}, so fewer than 5 p-values can fall below the nominal level ${fmtNominal(nominal)}; each look then tests at a lower level than planned (use at least ${Math.ceil(5 / nominal / 1000) * 1000 - 1} permutations)`);
      const total = 2 * cfg.reps; let done = 0;
      ui.onPhase(`Simulating ${cfg.reps} sequential trials with and ${cfg.reps} without the effect`);
      const tn = performance.now();
      const trial = (h0, t) => pool.run({ type: 'seq', nmax: cfg.seqMax, step, nominal, fc, trial: t, seed: cfg.seed, perms: cfg.perms, h0: h0 || !(target > 0) }).then(r => { done++; ui.onProgress(done, total); return r; });
      const [h1, h0] = await guard(Promise.all([Promise.all(Array.from({ length: cfg.reps }, (_, t) => trial(false, t))), Promise.all(Array.from({ length: cfg.reps }, (_, t) => trial(true, t)))]));
      const sum = rs => { const x = rs.filter(r => r.reject).length, fx = rs.filter(r => r.pFixed < cfg.alpha).length;
        return { reject: x / rs.length, ci: wilson(x, rs.length), meanN: rs.reduce((a, r) => a + r.n, 0) / rs.length, fixed: fx / rs.length, fixedCi: wilson(fx, rs.length),
          byLook: looks.map(n => rs.filter(r => r.reject && r.stopN <= n).length / rs.length) }; };
      const s1 = sum(h1), s0 = sum(h0);
      const pt = { n: cfg.seqMax, nB: cfg.seqMax, w: 1, x: cfg.seqMax, power: s1.reject, ci: s1.ci, reps: cfg.reps, invalid: 0, src: 'stated', omega2: target, fc, seconds: (performance.now() - tn) / 1000,
        seq: { looks, K, nominal, step, h1: s1, h0: s0 } };
      points.push(pt); ui.onPoint(pt);
      log(`sequential: power ${s1.reject.toFixed(3)} with on average ${s1.meanN.toFixed(1)} per group (fixed design at ${cfg.seqMax}: ${s1.fixed.toFixed(3)}); without an effect: rejections ${s0.reject.toFixed(3)} (α), on average ${s0.meanN.toFixed(1)} per group; ${pt.seconds.toFixed(1)} s`);
      stopReason = 'finished';
      return { points, stopReason, minutes: (performance.now() - t0) / 60000, taxa: G.keep.length, sizes: G.sizes, covInfo: G.covInfo, missing: G.missing, stated: out };
    }

    // ---- power per design point ----
    const pilotBand = !!band;
    const perPoint = d => d.src === 'resample' ? 1 : (d.w2 > 0 ? 1 : 0) + (pilotBand ? band.filter(w => w > 0).length : 0);
    const total = design.reduce((a, d) => a + perPoint(d), 0) * cfg.reps; let done = 0;
    const reps = (task, tag) => Promise.all(Array.from({ length: cfg.reps }, (_, rep) => pool.run({ ...task, rep, seed: cfg.seed, perms: cfg.perms, alpha: cfg.alpha, tag, keep: false }).then(r => { done++; ui.onProgress(done, total); return r; })));
    const at = async (w, n, tag) => {   // power of the stated design at omega^2 w (alpha when w <= 0: no effect to detect)
      if (!(w > 0)) return { power: cfg.alpha, ci: [cfg.alpha, cfg.alpha], noEffect: true, reps: 0 };
      const fc = fcFor(w); return { ...summarise(await guard(reps({ type: 'stated', n, nB: nB(n), fc }, tag)), cfg.alpha), fc, capped: w > cal.max };
    };
    for (const d of design) {
      const { n } = d, m = nB(n), tn = performance.now();
      ui.onPhase(type === 'sensitivity' ? `Testing ω² = ${d.w2} at n = ${n}` : `Testing n = ${n}${ratio !== 1 ? ` and ${m}` : ' per group'} (${d.src === 'resample' ? 'resampling the pilot' : 'stated effect'})`);
      let pt;
      if (d.src === 'resample') {
        const all = await guard(reps({ method: 'resample', sizes: [n, ...Array(k - 1).fill(m)], dist: 'bray', w: 1 }, 0));
        pt = { ...summarise(all, cfg.alpha), src: 'resample' };
      } else {
        const main = await at(d.w2, n, 0);
        pt = { ...main, src: 'stated' };
        if (pilotBand) { const [lo, hi] = [await at(band[0], n, 1), await at(band[1], n, 2)]; pt.band = [lo.power, hi.power]; pt.bandCapped = !!hi.capped; }
      }
      Object.assign(pt, { n, nB: m, w: 1, x: d.x, omega2: d.src === 'stated' ? d.w2 : null, seconds: (performance.now() - tn) / 1000 });
      if (!pt.dist) pt.dist = { F: [], nullF: [] };
      points.push(pt); ui.onPoint(pt);
      log(`${type === 'sensitivity' ? `ω² ${d.w2}, ` : ''}n = ${n}${ratio !== 1 ? `/${m}` : ''} (${pt.src === 'resample' ? 'resampled' : pt.noEffect ? 'no effect: power = α' : `fold change ${pt.fc.toFixed(3)}`}): power ${pt.power.toFixed(3)}${pt.ci ? ` (95% CI ${pt.ci[0].toFixed(2)}-${pt.ci[1].toFixed(2)})` : ''}${pt.band ? `, 80% range of the pilot ω² ${pt.band[0].toFixed(2)} to ${pt.band[1].toFixed(2)}${pt.bandCapped ? ' (upper end capped at the largest reachable ω²)' : ''}` : ''}, ${pt.seconds.toFixed(1)} s`);
      if (type !== 'posthoc' && (cfg.stopAtTarget || type === 'sensitivity') && pt.power >= cfg.target) { stopReason = 'target reached'; break; }
    }
    stopReason = stopReason || 'finished';
  } catch (e) {
    if (!stopReason) throw e;
  } finally {
    clearTimeout(timer); ui.signal.removeEventListener('abort', onAbort); pool.terminate();
  }
  const minutes = (performance.now() - t0) / 60000;
  log(`stopped: ${stopReason} after ${minutes.toFixed(1)} min`);
  return { points, stopReason, minutes, taxa: G.keep.length, sizes: G.sizes, covInfo: G.covInfo, missing: G.missing, stated: out };
}
