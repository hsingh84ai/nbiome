// Stated-effect PERMANOVA design, the pilot safeguard omega^2 and the group-sequential design. Shared by the
// main thread and the workers. Reference implementation: paper/R/18_alternatives.R (options 1b, 2 and 3).
//
// Design ("1b"): both arms are real samples drawn without replacement from one reference set; arm 1 is unchanged,
// arm 2 gets a spike-in. In every simulated study 10% of the taxa present in >= 25% of the reference samples are
// picked; half are multiplied by the fold change fc and the rest by 1 / fc, on relative abundances, and the rows
// are renormalised. Bray-Curtis on relative abundances, as everywhere in the app.
// Effect size: the bias-adjusted omega^2 of a balanced two-group design. A stated omega^2 is mapped to fc by
// calibration: for each fc on a grid, the mean omega^2 over random half-splits of the reference set (half A
// unchanged, half B spiked), made monotone with a running maximum and inverted by linear interpolation.
import { sampleWithout, permanova, permanovaX, groupColumns, covariateColumns } from './stats.js';
import { eligibleTaxa, multFrom } from './da.js';
import { pnorm, qnorm } from './gpower/dist.js';

export const FC_GRID = Array.from({ length: 33 }, (_, i) => 2 ** (i * 0.25));   // 2^seq(0, 8, 0.25)
export const CAL_SPLITS = 24;
export const SPIKE_SHARE = 0.1, SPIKE_MIN_PREV = 0.25;
// qnorm(0.8): lower limit of the two-sided 60% CI (the safeguard, Perugini et al. 2014); qnorm(0.9): 80% range
export const Z60 = 0.8416212335729143, Z80 = 1.2815515655446004;
// Pocock nominal level per look for an overall alpha of 0.05, K = 1..10 looks (Pocock 1977, Table 1; also in R)
export const POCOCK = [0.05, 0.0294, 0.0221, 0.0182, 0.0158, 0.0142, 0.0130, 0.0120, 0.0112, 0.0106];
export const MAX_LOOKS = 20;
// Pocock nominal two-sided level for K equally spaced looks and an overall two-sided level alpha: 2 (1 - Phi(c)),
// where c solves P(|Z_k| >= c for some k <= K) = alpha under H0, with Z_k = S_k / sqrt(k) and S_k a sum of k
// independent N(0, 1) increments (Armitage, McPherson and Rowe 1969). The density of S_k on the continuation region
// |S_k| < c sqrt(k) is carried from look to look with Simpson's rule, and c is found by bisection. For alpha = 0.05
// and K <= 10 the published table is used, as in the paper's R code; the computed c agrees with Pocock's table
// (2.178 ... 2.555 for alpha = 0.05; 2.772 ... 2.986 for 0.01; 1.875 ... 2.122 for 0.10) and with mvtnorm
// (bench/stated/test_pocock.mjs).
const pocockCache = new Map();
export function pocockNominal(K, alpha = 0.05) {
  if (!(K >= 1) || K > MAX_LOOKS || K !== Math.round(K)) throw new Error(`Pocock levels need 1 to ${MAX_LOOKS} looks.`);
  if (!(alpha > 0 && alpha < 0.5)) throw new Error('Pocock levels need 0 < α < 0.5.');
  if (K === 1) return alpha;
  if (Math.abs(alpha - 0.05) < 1e-12 && K <= POCOCK.length) return POCOCK[K - 1];
  return 2 * pnorm(pocockBoundary(K, alpha), false);
}
// A nominal level for display: the table's 4 decimals as printed, otherwise 3 significant digits
export const fmtNominal = x => +x.toPrecision(3) === x || POCOCK.includes(x) ? String(x) : x.toPrecision(3);
// The Pocock constant c itself (always computed, never from the table)
export function pocockBoundary(K, alpha) {
  const key = `${K}|${alpha}`;
  if (!pocockCache.has(key)) {
    let lo = qnorm(1 - alpha / 2), hi = qnorm(1 - alpha / (2 * K));   // one look; Bonferroni
    for (let it = 0; it < 60 && hi - lo > 1e-9; it++) { const c = (lo + hi) / 2; if (pocockCross(c, K) > alpha) lo = c; else hi = c; }
    pocockCache.set(key, (lo + hi) / 2);
  }
  return pocockCache.get(key);
}
// P(|Z_k| >= c at some look k <= K) under H0 (see pocockNominal); grid step about 0.05 on the S_k scale
export function pocockCross(c, K, H = 0.05) {
  const SQ2PI = Math.sqrt(2 * Math.PI);
  const simpson = (m, h) => { const w = new Float64Array(m + 1); for (let i = 0; i <= m; i++) w[i] = (i === 0 || i === m ? 1 : i % 2 ? 4 : 2) * h / 3; return w; };
  let xs = null, f = null, w = null;
  for (let k = 1; k <= K; k++) {
    const b = c * Math.sqrt(k), m = 2 * Math.ceil(b / H), h = 2 * b / m, x = new Float64Array(m + 1), g = new Float64Array(m + 1);
    for (let i = 0; i <= m; i++) x[i] = -b + i * h;
    if (k === 1) for (let i = 0; i <= m; i++) g[i] = Math.exp(-0.5 * x[i] * x[i]) / SQ2PI;
    else {
      const wf = f.map((v, j) => v * w[j]);
      for (let i = 0; i <= m; i++) { let s = 0; for (let j = 0; j < xs.length; j++) { const d = x[i] - xs[j]; s += wf[j] * Math.exp(-0.5 * d * d); } g[i] = s / SQ2PI; }
    }
    xs = x; f = g; w = simpson(m, h);
  }
  let p = 0; for (let j = 0; j < xs.length; j++) p += w[j] * f[j];
  return 1 - p;
}
// omega^2 steps of a sensitivity analysis (the grid of the R power map)
export const OMEGA_GRID = [0.001, 0.002, 0.004, 0.007, 0.012, 0.02, 0.035, 0.06, 0.1, 0.16, 0.25];

// Bias-adjusted omega^2 of a one-way design with k groups and N samples, NOT clamped at 0 (R: omega2()).
export function omega2Raw(R2, N, k = 2) { const ms = (1 - R2) / (N - k); return (R2 - (k - 1) * ms) / (1 + ms); }
export const omegaFromCohenF = f => f * f / (1 + f * f);   // f^2 = omega^2 / (1 - omega^2)
// The same for the group term after covariates (as stats.omega2, NOT clamped): (SS_g - df MS_res) / (SS_T + MS_res)
export function omega2Adj(R2, df, dfr, R2cov = 0) { const ms = (1 - R2 - (R2cov || 0)) / dfr; return (R2 - df * ms) / (1 + ms); }

// PERMANOVA R2 of a grouping, its unclamped omega^2 and the leave-one-out jackknife SE of omega^2 over all N
// samples (R: r2_D, omega2, jack_se). dist: lower triangle in R 'dist' order (stats.distance). Uses
// SS_W = sum_g (1/n_g) sum_{i<j in g} d_ij^2 and SS_T = (1/N) sum_{i<j} d_ij^2, so each left-out sample costs O(k).
export function omegaJack(dist, group) {
  const N = group.length;
  let k = 0; for (let i = 0; i < N; i++) k = Math.max(k, group[i] + 1);
  const rowAll = new Float64Array(N), rowIn = new Float64Array(N), W = new Float64Array(k), size = new Float64Array(k);
  for (let i = 0; i < N; i++) size[group[i]]++;
  let S = 0, q = 0;
  for (let j = 0; j < N; j++) for (let i = j + 1; i < N; i++) {
    const v = dist[q++] ** 2; S += v; rowAll[i] += v; rowAll[j] += v;
    if (group[i] === group[j]) { W[group[i]] += v; rowIn[i] += v; rowIn[j] += v; }
  }
  const r2 = (S0, W0, sz, n) => { let w = 0; for (let g = 0; g < k; g++) if (sz[g] > 0) w += W0[g] / sz[g]; return 1 - w / (S0 / n); };
  const R2 = r2(S, W, size, N), w2 = omega2Raw(R2, N, k);
  const th = new Float64Array(N), W1 = new Float64Array(k), s1 = new Float64Array(k);
  for (let i = 0; i < N; i++) {
    W1.set(W); s1.set(size); W1[group[i]] -= rowIn[i]; s1[group[i]]--;
    th[i] = omega2Raw(r2(S - rowAll[i], W1, s1, N - 1), N - 1, k);
  }
  let m = 0; for (const t of th) m += t; m /= N;
  let ss = 0; for (const t of th) ss += (t - m) ** 2;
  return { R2, w2, se: Math.sqrt((N - 1) / N * ss), N };
}
// With covariates (entered before the group term, as adonis2): the group term's unclamped omega^2 (omega2Adj) and its
// leave-one-out jackknife SE, each left-out fit a PERMANOVA without permutations (stats.permanovaX).
// covRows: per sample, the covariate values (engine.prepareGroups); covInfo: their types and levels.
export function omegaJackX(dist, covRows, covInfo, group) {
  const N = group.length; let k = 0; for (let i = 0; i < N; i++) k = Math.max(k, group[i] + 1);
  const at = (i, j) => { const a = Math.min(i, j), b = Math.max(i, j); return dist[a * N - a * (a + 1) / 2 + (b - a - 1)]; };
  const fit = keep => {
    const m = keep.length, d = new Float64Array(m * (m - 1) / 2); let q = 0;
    for (let j = 0; j < m; j++) for (let i = j + 1; i < m; i++) d[q++] = at(keep[i], keep[j]);
    const r = permanovaX(d, covariateColumns(keep.map(i => covRows[i]), covInfo), groupColumns(keep.map(i => group[i]), k), 0, null);
    return { w2: omega2Adj(r.R2, r.df, r.dfr, r.R2cov), R2: r.R2, R2cov: r.R2cov };
  };
  const all = Array.from({ length: N }, (_, i) => i), full = fit(all);
  const th = all.map(i => fit(all.filter(j => j !== i)).w2);
  const m = th.reduce((a, t) => a + t, 0) / N, ss = th.reduce((a, t) => a + (t - m) ** 2, 0);
  return { R2: full.R2, R2cov: full.R2cov, w2: full.w2, se: Math.sqrt((N - 1) / N * ss), N };
}
// The planning values derived from a pilot omega^2 and its jackknife SE
export function safeguard({ w2, se }) {
  return { w2, se, safeguard: w2 - Z60 * se, lo: w2 - Z80 * se, hi: w2 + Z80 * se };
}

// ---- reference set ----
// rows: count rows (samples with reads); cov (optional): their covariate values, kept with each sample. Returns
// relative abundances, the non-zero taxa of each sample and the taxa eligible for the spike-in.
export function referenceSet(rows, cov = null) {
  const K = rows[0].length;
  const rel = rows.map(r => { let s = 0; for (let t = 0; t < K; t++) s += r[t]; const o = new Float64Array(K); for (let t = 0; t < K; t++) o[t] = r[t] / s; return o; });
  const nz = rel.map(x => { const o = []; for (let t = 0; t < K; t++) if (x[t] > 0) o.push(t); return Int32Array.from(o); });
  return { rel, nz, K, N: rows.length, cov, eligible: Int32Array.from(eligibleTaxa(rows, SPIKE_MIN_PREV)) };
}
// One study's spike pattern (R eff_1b): k = max(2, round(10% of eligible)) taxa, the first floor(k / 2) up, the rest down
export function spikePattern(R, rand) {
  const E = R.eligible.length, k = Math.min(E, Math.max(2, Math.round(SPIKE_SHARE * E))), h = Math.floor(k / 2);
  const pick = sampleWithout(E, k, rand), s = new Int8Array(R.K);
  for (let i = 0; i < k; i++) s[R.eligible[pick[i]]] = i < h ? 1 : -1;
  return s;
}
// relative abundances x times the multipliers, renormalised
function spiked(x, mult, K) {
  const y = new Float64Array(K); let s = 0;
  for (let t = 0; t < K; t++) { y[t] = x[t] * mult[t]; s += y[t]; }
  for (let t = 0; t < K; t++) y[t] /= s;
  return y;
}
// Bray-Curtis between rows that sum to 1: 1 - sum_t min(x_t, y_t), summed over the non-zero taxa of y only.
const bc = (x, y, nzy) => { let s = 0; for (let j = 0; j < nzy.length; j++) { const t = nzy[j], a = x[t], b = y[t]; s += a < b ? a : b; } return Math.max(0, 1 - s); };
// distances (R 'dist' order) among the given relative-abundance rows
function brayRel(rows, nz) {
  const n = rows.length, out = new Float64Array(n * (n - 1) / 2); let q = 0;
  for (let j = 0; j < n; j++) for (let i = j + 1; i < n; i++) out[q++] = bc(rows[j], rows[i], nz[i]);
  return out;
}

// ---- calibration: omega^2 against fold change ----
// One half-split, with the same split and the same spiked taxa for every fold change on the grid (common random
// numbers, so the curve is smooth). Returns omega^2 at grid[from], ..., grid[to - 1]: the split, its spike set and
// the within-A sum are drawn and computed exactly as for the whole grid, so a value does not depend on the range
// asked for, and a calibration can be computed on a prefix of the grid and extended later (stated_engine.js).
// k groups (k parts of floor(N / k), each but the first with its own spike set) or covariates (R.cov; the group term
// after the covariates, permanovaX without permutations) take the general path below; two groups without
// covariates keep this one, so their values and random draws are those of the paper's runs.
export function calibSplit(R, rand, grid = FC_GRID, from = 0, to = grid.length, k = 2, covInfo = null) {
  if (k !== 2 || covInfo?.length) return calibSplitK(R, rand, grid, from, to, k, covInfo);
  const h = Math.floor(R.N / 2), pick = sampleWithout(R.N, 2 * h, rand), A = pick.slice(0, h), B = pick.slice(h, 2 * h);
  const s = spikePattern(R, rand), K = R.K, nzB = Array.from(B, i => R.nz[i]);
  let sAA = 0;
  for (let a = 1; a < h; a++) for (let b = 0; b < a; b++) sAA += bc(R.rel[A[b]], R.rel[A[a]], R.nz[A[a]]) ** 2;
  return Float64Array.from(grid.slice(from, to), fc => {
    const mult = multFrom(s, fc), Y = Array.from(B, i => spiked(R.rel[i], mult, K));
    let sBB = 0, sAB = 0;
    for (let a = 1; a < h; a++) for (let b = 0; b < a; b++) sBB += bc(Y[b], Y[a], nzB[a]) ** 2;
    for (let a = 0; a < h; a++) { const x = R.rel[A[a]]; for (let b = 0; b < h; b++) sAB += bc(x, Y[b], nzB[b]) ** 2; }
    const R2 = 1 - ((sAA + sBB) / h) / ((sAA + sBB + sAB) / (2 * h));
    return omega2Raw(R2, 2 * h);
  });
}
function calibSplitK(R, rand, grid, from, to, k, covInfo) {
  const h = Math.floor(R.N / k), pick = sampleWithout(R.N, k * h, rand), K = R.K;
  const parts = Array.from({ length: k }, (_, g) => pick.slice(g * h, (g + 1) * h));
  const spikes = Array.from({ length: k - 1 }, () => spikePattern(R, rand));
  if (covInfo?.length) {
    const idx = Array.from(pick), grp = groupColumns(Int32Array.from(idx, (_, i) => Math.floor(i / h)), k);
    const cov = covariateColumns(idx.map(i => R.cov[i]), covInfo), nz = idx.map(i => R.nz[i]);
    return Float64Array.from(grid.slice(from, to), fc => {
      const mults = spikes.map(sp => multFrom(sp, fc)), rows = idx.map((i, j) => j < h ? R.rel[i] : spiked(R.rel[i], mults[Math.floor(j / h) - 1], K));
      const r = permanovaX(brayRel(rows, nz), cov, grp, 0, null);
      return omega2Adj(r.R2, r.df, r.dfr, r.R2cov);
    });
  }
  const nzP = parts.map(P => Array.from(P, i => R.nz[i]));
  let W0 = 0; const A = parts[0];
  for (let a = 1; a < h; a++) for (let b = 0; b < a; b++) W0 += bc(R.rel[A[b]], R.rel[A[a]], R.nz[A[a]]) ** 2;
  return Float64Array.from(grid.slice(from, to), fc => {
    const Y = parts.map((P, g) => { const m = g ? multFrom(spikes[g - 1], fc) : null; return Array.from(P, i => m ? spiked(R.rel[i], m, K) : R.rel[i]); });
    let W = W0, X = 0;
    for (let g = 1; g < k; g++) for (let a = 1; a < h; a++) for (let b = 0; b < a; b++) W += bc(Y[g][b], Y[g][a], nzP[g][a]) ** 2;
    for (let g = 0; g < k; g++) for (let g2 = g + 1; g2 < k; g2++) for (let a = 0; a < h; a++) for (let b = 0; b < h; b++) X += bc(Y[g][a], Y[g2][b], nzP[g2][b]) ** 2;
    return omega2Raw(1 - (W / h) / ((W + X) / (k * h)), k * h, k);
  });
}
// mean over splits -> { fc, w2 (mean), mono (running maximum), max }
export function calibration(splits, grid = FC_GRID) {
  const w2 = grid.map((_, i) => splits.reduce((a, s) => a + s[i], 0) / splits.length);
  const mono = []; let m = -Infinity; for (const v of w2) { m = Math.max(m, v); mono.push(m); }
  return { fc: [...grid], w2, mono, max: m, splits: splits.length };
}
// Precision of a calibration. With 24 splits (as in R) the SE of the mean omega^2 is 13-27% of the target on small
// or saturating reference sets (China, Schubert), which moves the calibrated fold change by up to 30% between seeds.
// The app therefore adds splits in batches until, at every target omega^2 of the run, the SE of the mean omega^2 at
// the calibrated fold change is at most `rel` of the target (up to the split cap of the caller).
// SE at fold change f: per-split values interpolated linearly in log f between grid points.
export function calibSE(splits, f, grid = FC_GRID) {
  let i = 0; while (i < grid.length - 2 && grid[i + 1] < f) i++;
  const t = Math.min(1, Math.max(0, Math.log(f / grid[i]) / Math.log(grid[i + 1] / grid[i])));
  const v = splits.map(s => s[i] + t * (s[i + 1] - s[i])), m = v.reduce((a, b) => a + b, 0) / v.length;
  return Math.sqrt(v.reduce((a, x) => a + (x - m) ** 2, 0) / Math.max(1, v.length - 1) / v.length);
}
// Worst ratio SE / allowed over the reachable targets (<= 1: precise enough).
// No absolute floor: an earlier max(5% of the target, 0.0005) let small targets (omega^2 < 0.01) stop with an SE of
// 5-35% of the target, which moved the fold change, and so power, more than Monte Carlo error (parity v2, 2026-11-20).
export function calibPrecision(splits, cal, targets, { rel = 0.05 } = {}) {
  let worst = 0;
  for (const w of targets) { if (!(w > 0) || !(w <= cal.max)) continue; worst = Math.max(worst, calibSE(splits, invertCalibration(cal, w)) / (rel * w)); }
  return worst;
}

// Whether a calibration on a prefix of the grid inverts every omega^2 up to `top` exactly as the whole grid would:
// the running maximum must reach two distinct values above `top`, so that every run of tied values that
// invertCalibration() can use (it averages the fold changes of a run) is complete; or the prefix is the whole grid.
export function calibCovers(cal, top, full = FC_GRID.length) {
  if (cal.mono.length >= full) return true;
  const k = cal.mono.findIndex(v => v > top); if (k < 0) return false;
  for (let j = k + 1; j < cal.mono.length; j++) if (cal.mono[j] > cal.mono[k]) return true;
  return false;
}

// Fold change giving the target omega^2 (R invert(): approx with ties = mean on the monotone curve); NaN above the
// reachable maximum, the smallest grid value at or below the curve's start.
export function invertCalibration(cal, target) {
  const om = cal.mono, fc = cal.fc;
  if (!(target <= cal.max)) return NaN;
  if (target <= om[0]) return fc[0];
  const xs = [], ys = [];
  for (let i = 0; i < om.length;) { let j = i, s = 0; while (j < om.length && om[j] === om[i]) s += fc[j++]; xs.push(om[i]); ys.push(s / (j - i)); i = j; }
  for (let i = 1; i < xs.length; i++) if (target <= xs[i]) return ys[i - 1] + (ys[i] - ys[i - 1]) * (target - xs[i - 1]) / (xs[i] - xs[i - 1]);
  return ys[ys.length - 1];
}

// ---- one simulated study ----
// n + (k - 1) nB distinct reference samples: the first n unchanged (group 0), then nB per further group, each group
// with its own spike set (fc = 1: no spike, the null design). Returns the Bray-Curtis distances, the groups and the
// reference indices drawn (for covariates). With k = 2 the draws are those of the two-group design.
export function statedStudy(R, n, nB, fc, rand, k = 2) {
  const tot = n + (k - 1) * nB;
  if (tot > R.N) throw new Error(`a study of ${n} + ${k > 2 ? `${k - 1} × ` : ''}${nB} samples needs more than the ${R.N} reference samples`);
  const pick = sampleWithout(R.N, tot, rand), rows = [], nz = [], group = new Int32Array(tot);
  const mults = fc !== 1 ? Array.from({ length: k - 1 }, () => multFrom(spikePattern(R, rand), fc)) : null;
  for (let i = 0; i < tot; i++) {
    const s = pick[i], g = i < n ? 0 : 1 + Math.floor((i - n) / nB); group[i] = g;
    rows.push(g && mults ? spiked(R.rel[s], mults[g - 1], R.K) : R.rel[s]); nz.push(R.nz[s]);
  }
  return { dist: brayRel(rows, nz), group, idx: pick };
}
// PERMANOVA of a stated study: with covariates (R.cov and covInfo) the group term after them (permanovaX)
export function testStated(R, st, k, perms, rand, opts = null, covInfo = null) {
  if (!covInfo?.length) return permanova(st.dist, st.group, perms, rand, opts);
  return permanovaX(st.dist, covariateColumns(Array.from(st.idx, i => R.cov[i]), covInfo), groupColumns(st.group, k), perms, rand, opts);
}
// The first n samples of each of k arms of nmax (as drawn by statedStudy(R, nmax, nmax, ...)): distances, groups, indices
function firstOfArms(st, nmax, k, n) {
  const N = k * nmax, dist = st.dist, sel = [];
  for (let g = 0; g < k; g++) for (let i = 0; i < n; i++) sel.push(g * nmax + i);
  const at = (i, j) => { const a = Math.min(i, j), b = Math.max(i, j); return dist[a * N - a * (a + 1) / 2 + (b - a - 1)]; };
  const m = sel.length, d = new Float64Array(m * (m - 1) / 2); let q = 0;
  for (let j = 0; j < m; j++) for (let i = j + 1; i < m; i++) d[q++] = at(sel[i], sel[j]);
  return { dist: d, group: Int32Array.from(sel, x => Math.floor(x / nmax)), idx: Int32Array.from(sel, x => st.idx[x]) };
}

// ---- group-sequential trial ----
// One trial with looks after every `step` samples per group up to nmax (a multiple of step): each look tests the
// first n of each arm and the trial stops at the first p below `nominal`. The samples and the spike (one per
// trial) are fixed for the trial, as in a real study. pFixed: the p-value at nmax (the fixed design).
export function sequentialTrial(R, nmax, step, nominal, fc, perms, rand, k = 2, covInfo = null) {
  const st = statedStudy(R, nmax, nmax, fc, rand, k);
  const test = n => testStated(R, firstOfArms(st, nmax, k, n), k, perms, rand, null, covInfo).p;
  let stopN = 0, pFixed = NaN;
  for (let n = step; n <= nmax; n += step) {
    const p = test(n); if (n === nmax) pFixed = p;
    if (p < nominal) { stopN = n; break; }
  }
  if (!(pFixed >= 0)) pFixed = test(nmax);
  return { stopN, reject: stopN > 0, n: stopN || nmax, pFixed };
}

// ---- internal pilot (sample-size re-estimation; Wittes and Brittain 1990) ----
// One trial (R: paper/R/18_alternatives.R, stage "twostage"): nmax samples per arm are drawn and spiked as in
// sequentialTrial, and the first n1 of each arm form the first batch. Their unclamped omega^2 minus Z60 jackknife SEs
// (the safeguard; or the point estimate) gives the new n: the first n of `grid` at which the planning map (power of
// the stated-effect design at the omega^2 values W, P[i] for grid[i]; stated_engine.js) reaches the target at the
// batch value, but at least n1 and at most nmax (nmax if none does). The first n of each arm are then tested once.
export function internalPilotTrial(R, nmax, n1, grid, W, P, target, alpha, fc, perms, rand, rule = 'safeguard', k = 2, covInfo = null) {
  const st = statedStudy(R, nmax, nmax, fc, rand, k);
  const b = firstOfArms(st, nmax, k, n1);
  const j = covInfo?.length ? omegaJackX(b.dist, Array.from(b.idx, i => R.cov[i]), covInfo, b.group) : omegaJack(b.dist, b.group);
  const w1 = rule === 'point' ? j.w2 : j.w2 - Z60 * j.se;
  const kk = grid.findIndex((_, i) => mapPower(w1, W, P[i], alpha) >= target);
  const n = kk < 0 ? nmax : Math.max(n1, Math.min(grid[kk], nmax));
  const p = testStated(R, firstOfArms(st, nmax, k, n), k, perms, rand, null, covInfo).p;
  const pFixed = n === nmax ? p : testStated(R, firstOfArms(st, nmax, k, nmax), k, perms, rand, null, covInfo).p;
  return { n, reject: p < alpha, p, pFixed, w1 };
}
// Power read from one n of the planning map at omega^2 w (R n80_from): linear between (0, alpha) and the values
// (W, P); alpha for w <= 0; the last value at or beyond the largest W.
export function mapPower(w, W, P, alpha) {
  if (!(w > 0)) return alpha;
  const xs = [0, ...W], ys = [alpha, ...P];
  if (w >= xs[xs.length - 1]) return ys[ys.length - 1];
  for (let i = 1; i < xs.length; i++) if (w <= xs[i]) return ys[i - 1] + (ys[i] - ys[i - 1]) * (w - xs[i - 1]) / (xs[i] - xs[i - 1]);
  return ys[ys.length - 1];
}
