// Exact family (G*Power 3.1 "Test family: Exact").
import { defineTest, out, TAILS, DIRECTION } from './core.js';
import { pbinom, dbinom, lgamma, qt, brent, integrate, ldpois } from './dist.js';

const DIR_NOTE = 'One-tailed tests reject in the direction of the H1 effect.';

// ------------------------------------------------------------ binomial helpers
const SLACK = 1 + 1e-12; // tolerance when comparing tail probabilities with α

/** Smallest c in [0, n+1] with P(X >= c) <= a under Binomial(n, p). */
export function binomUpperCrit(n, p, a) {
  let lo = 0, hi = n + 1;
  while (hi - lo > 1) {
    const mid = (lo + hi) >> 1;
    if (pbinom(mid - 1, n, p, false) <= a * SLACK) hi = mid; else lo = mid;
  }
  return hi;
}
/** Largest c in [-1, n] with P(X <= c) <= a under Binomial(n, p). */
export function binomLowerCrit(n, p, a) {
  let lo = -1, hi = n;
  while (hi - lo > 1) {
    const mid = (lo + hi) >> 1;
    if (pbinom(mid, n, p, true) <= a * SLACK) lo = mid; else hi = mid;
  }
  return lo;
}
const upTail = (c, n, p) => (c > n ? 0 : pbinom(c - 1, n, p, false));
const loTail = (c, n, p) => (c < 0 ? 0 : pbinom(c, n, p, true));

/** Exact binomial test (α/2 assigned to each tail when two-sided). */
export function binomTest(n, p0, p1, alpha, tails) {
  let cL = -1, cU = n + 1;
  if (tails === 2) { cL = binomLowerCrit(n, p0, alpha / 2); cU = binomUpperCrit(n, p0, alpha / 2); }
  else if (p1 >= p0) cU = binomUpperCrit(n, p0, alpha);
  else cL = binomLowerCrit(n, p0, alpha);
  return {
    cL, cU,
    power: Math.min(1, upTail(cU, n, p1) + loTail(cL, n, p1)),
    actualAlpha: upTail(cU, n, p0) + loTail(cL, n, p0),
  };
}

// Power of the randomized one-tail test with size exactly a, in the direction of p1. It is monotone in n and never
// below the non-randomized tail's power, so the first n where it reaches the target is a lower bound for the
// smallest n of the exact (sawtooth) test.
function binomRandPower(n, p0, p1, a) {
  if (p1 >= p0) {
    const c = binomUpperCrit(n, p0, a); if (c <= 0) return 1;
    const m0 = dbinom(c - 1, n, p0), g = m0 > 0 ? Math.min(1, Math.max(0, (a - upTail(c, n, p0)) / m0)) : 0;
    return Math.min(1, upTail(c, n, p1) + g * dbinom(c - 1, n, p1));
  }
  const c = binomLowerCrit(n, p0, a); if (c >= n) return 1;
  const m0 = dbinom(c + 1, n, p0), g = m0 > 0 ? Math.min(1, Math.max(0, (a - loTail(c, n, p0)) / m0)) : 0;
  return Math.min(1, loTail(c, n, p1) + g * dbinom(c + 1, n, p1));
}

export const propOne = defineTest({
  id: 'exact_prop_one', family: 'exact', tier: 2, discrete: true, maxN: 100000,
  label: 'Proportion: Difference from constant (binomial test, one sample case)',
  effect: {
    name: 'g', label: 'Effect size g', default: 0.15, conventions: { small: 0.05, medium: 0.15, large: 0.25 },
    sens: (v) => [0, v.direction === 'less' ? -v.p0 + 1e-12 : 1 - v.p0 - 1e-12], step: 0.05,
  },
  params: [TAILS, { key: 'p0', label: 'Constant proportion', type: 'number', default: 0.5, min: 1e-9, max: 1 - 1e-9 }, DIRECTION],
  sample: { kind: 'total', min: () => 1, default: 50 },
  // a priori: scan for the smallest N from a provable lower bound (two-sided: the other tail adds at most α/2)
  lowerN(v, target, search) {
    const p1 = v.p0 + v.effect, a = v.tails === 2 ? v.alpha / 2 : v.alpha, extra = v.tails === 2 ? v.alpha / 2 : 0;
    return search((n) => binomRandPower(n, v.p0, p1, a) + extra >= target);
  },
  notes: 'Exact binomial test; critical counts chosen so that each tail has probability ≤ α/2 (two-sided) or ≤ α (one-sided) under p0, hence actual α ≤ nominal and power is sawtooth in N. A priori N is the smallest N whose power reaches the target (linear scan). ' + DIR_NOTE,
  evaluate(v) {
    const p0 = v.p0, p1 = p0 + v.effect, n = v.N;
    if (!(p1 >= 0 && p1 <= 1 && n >= 1)) return null;
    const r = binomTest(n, p0, p1, v.alpha, v.tails);
    const outputs = [];
    if (r.cL >= 0) outputs.push(out('critLo', 'Lower critical N', r.cL));
    if (r.cU <= n) outputs.push(out('critHi', 'Upper critical N', r.cU));
    return {
      power: r.power, actualAlpha: r.actualAlpha, critLo: r.cL, critHi: r.cU, outputs,
      dist: { kind: 'binom', tails: v.tails, h0: { n, p: p0 }, h1: { n, p: p1 }, crit: [r.cL >= 0 ? r.cL : null, r.cU <= n ? r.cU : null] },
    };
  },
});

// ------------------------------------------------------------ McNemar
const mcCache = new Map();
function mcRej(D, alpha, tails, upper) {
  const key = `${D}|${alpha}|${tails}|${upper}`;
  let c = mcCache.get(key);
  if (!c) {
    if (mcCache.size > 200000) mcCache.clear();
    let cL = -1, cU = D + 1;
    if (tails === 2) { cL = binomLowerCrit(D, 0.5, alpha / 2); cU = binomUpperCrit(D, 0.5, alpha / 2); }
    else if (upper) cU = binomUpperCrit(D, 0.5, alpha);
    else cL = binomLowerCrit(D, 0.5, alpha);
    c = [cL, cU, upTail(cU, D, 0.5) + loTail(cL, D, 0.5)];
    mcCache.set(key, c);
  }
  return c;
}

export const mcnemar = defineTest({
  id: 'exact_mcnemar', family: 'exact', tier: 2, discrete: true, maxN: 20000,
  label: 'Proportions: Inequality, two dependent groups (McNemar)',
  effect: { name: 'OR', label: 'Odds ratio', default: 2, min: 1e-9, sens: (v) => (v.direction === 'less' ? [1, 1e-9] : [1, Infinity]), step: 0.5 },
  params: [TAILS, { key: 'pD', label: 'Prop discordant pairs', type: 'number', default: 0.3, min: 1e-9, max: 1 }, DIRECTION],
  sample: { kind: 'total', label: 'Total sample size (pairs)', min: () => 1, default: 100 },
  notes: 'Exact unconditional power: the number of discordant pairs D ~ Binomial(N, pD); given D, the McNemar test is the exact binomial test of π = OR/(1+OR) against 0.5 (α/2 per tail when two-sided). Power = Σ_D P(D)·power(D). (exact computation; no faster approximation is used.)',
  evaluate(v) {
    const N = v.N, pD = v.pD, OR = v.effect;
    if (!(N >= 1 && pD > 0 && pD <= 1 && OR > 0)) return null;
    const pi = OR / (1 + OR), upper = OR >= 1;
    const m = N * pD, sd = Math.sqrt(N * pD * (1 - pD));
    const lo = Math.max(1, Math.floor(m - 15 * sd - 10)), hi = Math.min(N, Math.ceil(m + 15 * sd + 10));
    let power = 0, aa = 0;
    for (let D = lo; D <= hi; D++) {
      const w = dbinom(D, N, pD);
      if (w === 0) continue;
      const [cL, cU, a0] = mcRej(D, v.alpha, v.tails, upper);
      power += w * (upTail(cU, D, pi) + loTail(cL, D, pi));
      aa += w * a0;
    }
    return {
      power: Math.min(1, power), actualAlpha: aa,
      outputs: [out('pi', 'Proportion p12/(p12+p21) under H1', pi), out('expDiscordant', 'Expected discordant pairs', m)],
      dist: null,
    };
  },
});

// ------------------------------------------------------------ Fisher's exact test
let lfTable = new Float64Array(1);
function lfact(n) {
  if (n >= lfTable.length) {
    const t = new Float64Array(Math.max(n + 1, 2 * lfTable.length));
    for (let i = 0; i < t.length; i++) t[i] = lgamma(i + 1);
    lfTable = t;
  }
  return lfTable;
}

/** Power of Fisher's exact test (two-sided p as in R's fisher.test, relErr 1e-7). */
export function fisherPower(n1, n2, p1, p2, alpha, tails) {
  const N = n1 + n2, lf = lfact(N);
  const b1 = new Float64Array(n1 + 1), b2 = new Float64Array(n2 + 1);
  for (let x = 0; x <= n1; x++) b1[x] = dbinom(x, n1, p1);
  for (let y = 0; y <= n2; y++) b2[y] = dbinom(y, n2, p2);
  const d = new Float64Array(Math.min(n1, n2) + 2), order = new Int32Array(Math.min(n1, n2) + 2);
  const lowSide = p2 >= p1; // one-sided: few group-1 successes given the margin
  let power = 0;
  for (let m = 0; m <= N; m++) {
    const xlo = Math.max(0, m - n2), xhi = Math.min(n1, m), L = xhi - xlo + 1;
    if (L <= 1) continue;
    const lc = lf[N] - lf[m] - lf[N - m];
    for (let i = 0; i < L; i++) {
      const x = xlo + i;
      d[i] = Math.exp(lf[n1] - lf[x] - lf[n1 - x] + lf[n2] - lf[m - x] - lf[n2 - m + x] - lc);
    }
    if (tails === 1) {
      let S = 0;
      if (lowSide) {
        for (let i = 0; i < L; i++) { S += d[i]; if (S > alpha * SLACK) break; power += b1[xlo + i] * b2[m - xlo - i]; }
      } else {
        for (let i = L - 1; i >= 0; i--) { S += d[i]; if (S > alpha * SLACK) break; power += b1[xlo + i] * b2[m - xlo - i]; }
      }
      continue;
    }
    // ascending order of hypergeometric probabilities (unimodal => from the ends)
    let i = 0, j = L - 1, k = 0;
    while (i <= j) order[k++] = d[i] <= d[j] ? i++ : j--;
    let S = 0, t = 0;
    for (k = 0; k < L; k++) {
      const dk = d[order[k]];
      const lim = dk * (1 + 1e-7);
      while (t < L && d[order[t]] <= lim) S += d[order[t++]];
      if (S > alpha * SLACK) break;
      const x = xlo + order[k];
      power += b1[x] * b2[m - x];
    }
  }
  return Math.min(1, power);
}

export const fisher = defineTest({
  id: 'exact_fisher', family: 'exact', tier: 2, discrete: true, maxN: 1500,
  label: "Proportions: Inequality, two independent groups (Fisher's exact test)",
  effect: { key: 'p2', name: 'p2', label: 'Proportion p2', default: 0.75, min: 1e-9, max: 1 - 1e-9, sens: (v) => [v.p1, v.direction === 'less' ? 1e-12 : 1 - 1e-12] },
  params: [TAILS, { key: 'p1', label: 'Proportion p1', type: 'number', default: 0.5, min: 1e-9, max: 1 - 1e-9 }, DIRECTION],
  sample: { kind: 'groups', min1: 2, min2: 2, default1: 50, default2: 50 },
  notes: "Exact power by full enumeration of both binomial outcomes. Two-sided p-value as in R's fisher.test (sum of table probabilities ≤ observed·(1+1e-7)); one-sided in the direction of p2 − p1. Practical limit a few hundred per group (O(n1·n2) per power evaluation).",
  evaluate(v) {
    const { n1, n2, p1 } = v, p2 = v.p2;
    if (!(p1 >= 0 && p1 <= 1 && p2 >= 0 && p2 <= 1)) return null;
    if (n1 + n2 > 3000) throw new Error('Fisher enumeration limited to n1 + n2 ≤ 3000');
    return { power: fisherPower(n1, n2, p1, p2, v.alpha, v.tails), outputs: [], dist: null };
  },
});

// ------------------------------------------------------------ exact distribution of r
const ZMAX = 19;
function logcosh(z) { const a = Math.abs(z); return a + Math.log1p(Math.exp(-2 * a)) - Math.LN2; }
function hyp2f1Half(c, x) { // 2F1(1/2, 1/2; c; x), 0 <= x < 1
  let term = 1, sum = 1;
  for (let k = 0; k < 100000; k++) {
    term *= (k + 0.5) * (k + 0.5) / ((k + 1) * (c + k)) * x;
    sum += term;
    if (term < 1e-17 * sum) break;
  }
  return sum;
}
const corrConst = (rho, n) => Math.log(n - 2) + lgamma(n - 1) + (n - 1) / 2 * Math.log1p(-rho * rho) - 0.5 * Math.log(2 * Math.PI) - lgamma(n - 0.5);

/** Exact density of the sample correlation r (bivariate normal, sample size n). */
export function corrDensity(r, rho, n) {
  if (!(r > -1 && r < 1)) return 0;
  const C = corrConst(rho, n);
  return Math.exp(C + (n - 4) / 2 * Math.log1p(-r * r) - (n - 1.5) * Math.log1p(-rho * r)) * hyp2f1Half(n - 0.5, (1 + rho * r) / 2);
}

/** CDF of r: returns P(r <= x) (lower) or P(r >= x). Integrates in Fisher-z space. */
export function corrCdf(x, rho, n, lower = true) {
  if (x <= -1) return lower ? 0 : 1;
  if (x >= 1) return lower ? 1 : 0;
  const C = corrConst(rho, n);
  const g = (z) => {
    const r = Math.tanh(z), lc = logcosh(z);
    return Math.exp(C - (n - 2) * lc - (n - 1.5) * Math.log1p(-rho * r)) * hyp2f1Half(n - 0.5, (1 + rho * r) / 2);
  };
  const zc = Math.atanh(x), mu = Math.atanh(rho), s = 1 / Math.sqrt(Math.max(n - 3, 1));
  const W = 45 * s;
  if (zc <= mu) {
    const a = Math.max(-ZMAX, zc - W);
    if (a >= zc) return lower ? 0 : 1;
    const v = integrate(g, a, zc, Math.max(12, Math.ceil((zc - a) / s)));
    return lower ? v : 1 - v;
  }
  const b = Math.min(ZMAX, zc + W);
  if (b <= zc) return lower ? 1 : 0;
  const v = integrate(g, zc, b, Math.max(12, Math.ceil((b - zc) / s)));
  return lower ? 1 - v : v;
}

/** Critical r: P(r >= c) = a (upper) or P(r <= c) = a (lower) under rho0. */
export function corrCrit(rho0, n, a, upper) {
  if (rho0 === 0) {
    const t = qt(a, n - 2, false), c = t / Math.sqrt(n - 2 + t * t);
    return upper ? c : -c;
  }
  const mu = Math.atanh(rho0), s = 1 / Math.sqrt(Math.max(n - 3, 1));
  const lo = Math.max(-ZMAX, mu - 40 * s), hi = Math.min(ZMAX, mu + 40 * s);
  const f = upper ? (z) => corrCdf(Math.tanh(z), rho0, n, false) - a : (z) => a - corrCdf(Math.tanh(z), rho0, n, true);
  // f decreasing (upper) / decreasing (lower); brent needs a sign change
  const z = brent(f, lo, hi, 1e-13);
  return Math.tanh(z);
}

export const corrBivariate = defineTest({
  id: 'exact_corr_bivariate', family: 'exact', tier: 2,
  label: 'Correlation: Bivariate normal model',
  effect: {
    name: 'rho', label: 'Correlation ρ H1', default: 0.3, min: -0.999999, max: 0.999999, conventions: { small: 0.1, medium: 0.3, large: 0.5 },
    sens: (v) => [v.rho0, v.direction === 'less' ? -1 + 1e-9 : 1 - 1e-9],
  },
  params: [TAILS, { key: 'rho0', label: 'Correlation ρ H0', type: 'number', default: 0, min: -0.999, max: 0.999 }, DIRECTION],
  sample: { kind: 'total', min: () => 4, default: 50 },
  notes: 'Exact distribution of the sample correlation (Hotelling\'s ₂F₁ density, integrated numerically in Fisher-z space). Critical r from the H0 distribution (ρ0 = 0: via t with N−2 df), α/2 per tail when two-sided. ' + DIR_NOTE,
  evaluate(v) {
    const n = v.N, r1 = v.effect, r0 = v.rho0;
    if (!(n >= 4 && Math.abs(r1) < 1 && Math.abs(r0) < 1)) return null;
    let lo = null, hi = null, power = 0;
    if (v.tails === 2) {
      lo = corrCrit(r0, n, v.alpha / 2, false); hi = corrCrit(r0, n, v.alpha / 2, true);
      power = corrCdf(hi, r1, n, false) + corrCdf(lo, r1, n, true);
    } else if (r1 >= r0) { hi = corrCrit(r0, n, v.alpha, true); power = corrCdf(hi, r1, n, false); }
    else { lo = corrCrit(r0, n, v.alpha, false); power = corrCdf(lo, r1, n, true); }
    const outputs = [];
    if (lo != null) outputs.push(out('critLo', 'Lower critical r', lo));
    if (hi != null) outputs.push(out('critHi', 'Upper critical r', hi));
    return { power: Math.min(1, Math.max(0, power)), critLo: lo, critHi: hi, outputs, dist: { kind: 'r', tails: v.tails, h0: { n, rho: r0 }, h1: { n, rho: r1 }, crit: [lo, hi] } };
  },
});

export const EXACT_TESTS = [corrBivariate, mcnemar, fisher, propOne];
export { ldpois };
