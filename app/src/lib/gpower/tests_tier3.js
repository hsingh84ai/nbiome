// Tier 3: logistic and Poisson regression (z), random-model regression (exact),
// MANOVA global effects (F). Logistic regression and MANOVA were checked against G*Power 3.1.9.7
// output on 2026-11-19 (bench/gpower/test_gpower.mjs); Poisson and random-model regression were not.
import { defineTest, out, zPower, fPower, fOutputs, fDist, zDist, TAILS, DIRECTION } from './core.js';
import { ibeta, lbetaPrefix, lgamma, mixture, brent, glNodes, pnorm, qnorm } from './dist.js';

// ------------------------------------------------------------ covariate distributions
const XDIST = {
  key: 'xdist', label: 'X distribution', type: 'select', default: 'normal',
  options: [{ value: 'normal', label: 'Normal' }, { value: 'binomial', label: 'Binomial' }, { value: 'uniform', label: 'Uniform' }, { value: 'exponential', label: 'Exponential' }],
};
const XPARAMS = [
  { key: 'xmu', label: 'X parm μ (normal)', type: 'number', default: 0 },
  { key: 'xsd', label: 'X parm σ (normal)', type: 'number', default: 1, min: 1e-9 },
  { key: 'xpi', label: 'X parm π (binomial: P(X = 1))', type: 'number', default: 0.5, min: 1e-9, max: 1 - 1e-9 },
  { key: 'xlo', label: 'X parm lower bound (uniform)', type: 'number', default: 0 },
  { key: 'xhi', label: 'X parm upper bound (uniform)', type: 'number', default: 1 },
  { key: 'xrate', label: 'X parm λ (exponential rate)', type: 'number', default: 1, min: 1e-9 },
];
const R2OTHER = { key: 'r2other', label: 'R² other X', type: 'number', default: 0, min: 0, max: 0.999 };

const nodeCache = new Map();
/** Quadrature nodes {x, w} (Σw = 1) for the covariate distribution. */
function quadrature(v) {
  const key = `${v.xdist}|${v.xmu}|${v.xsd}|${v.xpi}|${v.xlo}|${v.xhi}|${v.xrate}`;
  let q = nodeCache.get(key);
  if (q) return q;
  const xs = [], ws = [];
  const collect = (a, b, panels, dens) => {
    const g = glNodes(a, b, panels);
    for (let i = 0; i < g.xs.length; i++) { xs.push(g.xs[i]); ws.push(g.ws[i] * dens(g.xs[i])); }
  };
  switch (v.xdist) {
    case 'binomial': xs.push(0, 1); ws.push(1 - v.xpi, v.xpi); break;
    case 'normal': collect(v.xmu - 10 * v.xsd, v.xmu + 10 * v.xsd, 20, (x) => Math.exp(-0.5 * ((x - v.xmu) / v.xsd) ** 2) / (v.xsd * Math.sqrt(2 * Math.PI))); break;
    case 'uniform': collect(v.xlo, v.xhi, 2, () => 1 / (v.xhi - v.xlo)); break;
    case 'exponential': collect(0, 45 / v.xrate, 30, (x) => v.xrate * Math.exp(-v.xrate * x)); break;
    default: throw new Error(`unknown X distribution '${v.xdist}'`);
  }
  const s = ws.reduce((a, b) => a + b, 0);
  for (let i = 0; i < ws.length; i++) ws[i] /= s;
  q = { xs, ws };
  if (nodeCache.size > 64) nodeCache.clear();
  nodeCache.set(key, q);
  return q;
}
function moments(q) {
  let m = 0, m2 = 0;
  for (let i = 0; i < q.xs.length; i++) { m += q.ws[i] * q.xs[i]; m2 += q.ws[i] * q.xs[i] * q.xs[i]; }
  return { mean: m, var: m2 - m * m };
}
const xRef = (v, q) => (v.xdist === 'binomial' ? 0 : moments(q).mean);

/** (I^{-1})_{22} for a GLM with per-subject weights h(x) at covariate nodes. */
function var22(q, h) {
  let a = 0, b = 0, c = 0;
  for (let i = 0; i < q.xs.length; i++) {
    const x = q.xs[i], w = q.ws[i] * h(x);
    a += w; b += w * x; c += w * x * x;
  }
  return a / (a * c - b * b);
}

/** Wald-test power with H0 variance v0 and H1 variance v1 (per subject). */
function waldPower(beta1, N, v0, v1, alpha, tails) {
  const s = Math.sqrt(N) * Math.abs(beta1);
  const zc = tails === 1 ? qnorm(alpha, false) : qnorm(alpha / 2, false);
  const sd0 = Math.sqrt(v0), sd1 = Math.sqrt(v1);
  let power = pnorm((s - zc * sd0) / sd1);
  if (tails === 2) power += pnorm((-s - zc * sd0) / sd1);
  return { power: Math.min(1, power), crit: zc, ncp: s / sd0, sd: sd1 / sd0 };
}

// ------------------------------------------------------------ logistic regression
export const logistic = defineTest({
  id: 'z_logistic', family: 'z', tier: 3,
  label: 'Logistic regression',
  effect: { name: 'OR', label: 'Odds ratio', default: 1.5, min: 1e-9, sens: (v) => (v.direction === 'less' ? [1, 1e-9] : [1, Infinity]), step: 0.25 },
  params: [
    TAILS,
    { key: 'p0', label: 'Pr(Y=1) H0 (at X = mean of X; at X = 0 for binary X)', type: 'number', default: 0.2, min: 1e-9, max: 1 - 1e-9 },
    R2OTHER, XDIST, ...XPARAMS,
    { key: 'method', label: 'Procedure', type: 'select', default: 'demidenko_vc', options: [{ value: 'demidenko_vc', label: 'Demidenko (2007) with variance correction' }, { value: 'demidenko', label: 'Demidenko (2007) without variance correction' }, { value: 'hsieh', label: 'Hsieh et al. (1998)' }] },
    DIRECTION,
  ],
  sample: { kind: 'total', min: () => 2, default: 200 },
  notes: 'logit P(Y=1|X) = β0 + β1·X with β1 = ln(OR) per unit X and β0 = logit(p0) − β1·x_ref. Demidenko: Wald z test with Var(β̂1) = [E(p(1−p)(1,X)(1,X)ᵀ)⁻¹]₂₂/N under H1, integrated over the X distribution. Variance correction: power = Φ((√N|β1| − z·√v1)/√v0) with v0 = 1/(p̄(1−p̄)Var X), p̄ = E[P(Y=1|X)]. Hsieh (1998): N = (z_α + z_β)²/(p0(1−p0)(β1σ)²) for normal X, and the two-proportion form for binary X. N is divided by (1 − R² other X).',
  evaluate(v) {
    const OR = v.effect, p0 = v.p0;
    if (!(OR > 0 && p0 > 0 && p0 < 1)) return null;
    const b1 = Math.log(OR), Neff = v.N * (1 - v.r2other);
    const q = quadrature(v);
    let r;
    if (v.method === 'hsieh') {
      const zc = v.tails === 1 ? qnorm(v.alpha, false) : qnorm(v.alpha / 2, false);
      if (v.xdist === 'binomial') {
        const B = v.xpi, P1 = p0, o2 = OR * p0 / (1 - p0), P2 = o2 / (1 + o2), Pb = (1 - B) * P1 + B * P2;
        const num = Math.sqrt(Neff * (1 - B)) * Math.abs(P1 - P2);
        const s0 = Math.sqrt(Pb * (1 - Pb) / B), s1 = Math.sqrt(P1 * (1 - P1) + P2 * (1 - P2) * (1 - B) / B);
        let power = pnorm((num - zc * s0) / s1);
        if (v.tails === 2) power += pnorm((-num - zc * s0) / s1);
        r = { power: Math.min(1, power), crit: zc, ncp: num / s0, sd: s1 / s0 };
      } else {
        const sdx = Math.sqrt(moments(q).var);
        const mu = Math.sqrt(Neff * p0 * (1 - p0)) * Math.abs(b1) * sdx;
        r = zPower(mu, v.alpha, v.tails); r.sd = 1;
      }
    } else {
      const x0 = xRef(v, q), b0 = Math.log(p0 / (1 - p0)) - b1 * x0;
      const v1 = var22(q, (x) => { const p = 1 / (1 + Math.exp(-(b0 + b1 * x))); return p * (1 - p); });
      if (v.method === 'demidenko') r = waldPower(b1, Neff, v1, v1, v.alpha, v.tails);
      else {
        // Variance correction as G*Power 3.1.9.7 computes it (checked against its output, 2026-11-19):
        // power = Φ((√N|β1| − z·√v1)/√v0), v0 = 1/(p̄(1−p̄)Var X), p̄ = E[P(Y=1|X)] under H1.
        // Matches G*Power to ~1e-5 for normal X; ~1.5e-4 for binary X.
        let pb = 0;
        for (let i = 0; i < q.xs.length; i++) pb += q.ws[i] / (1 + Math.exp(-(b0 + b1 * q.xs[i])));
        const v0 = 1 / (pb * (1 - pb) * moments(q).var);
        r = waldPower(b1, Neff, v1, v0, v.alpha, v.tails);
      }
    }
    return { ...r, outputs: [out('ncp', 'Noncentrality parameter (mean of z under H1)', r.ncp), out('crit', 'Critical z', r.crit)], dist: zDist({ ncp: r.ncp, critLo: v.tails === 2 ? -r.crit : null, critHi: r.crit }, v.tails, r.sd) };
  },
});

// ------------------------------------------------------------ Poisson regression
export const poisson = defineTest({
  id: 'z_poisson', family: 'z', tier: 3,
  label: 'Poisson regression',
  effect: { name: 'expB1', label: 'Exp(β1)', default: 1.3, min: 1e-9, sens: (v) => (v.direction === 'less' ? [1, 1e-9] : [1, Infinity]), step: 0.1 },
  params: [
    TAILS,
    { key: 'base', label: 'Base rate exp(β0)', type: 'number', default: 0.85, min: 1e-12 },
    { key: 'exposure', label: 'Mean exposure', type: 'number', default: 1, min: 1e-12 },
    R2OTHER, XDIST, ...XPARAMS, DIRECTION,
  ],
  sample: { kind: 'total', min: () => 2, default: 200 },
  notes: 'log rate = β0 + β1·X, exp(β0) = base rate at X = 0. Signorini (1991): N = (z_α√V(0) + z_β√V(β1))² / (t·exp(β0)·β1²), with V(β1) = [E(e^{β1X}(1,X)(1,X)ᵀ)⁻¹]₂₂ evaluated over the X distribution; N divided by (1 − R² other X).',
  evaluate(v) {
    const b1 = Math.log(v.effect), b0 = Math.log(v.base), t = v.exposure;
    if (!Number.isFinite(b1) || !Number.isFinite(b0) || !(t > 0)) return null;
    const q = quadrature(v), Neff = v.N * (1 - v.r2other);
    const v1 = var22(q, (x) => t * Math.exp(b0 + b1 * x));
    const v0 = var22(q, () => t * Math.exp(b0));
    const r = waldPower(b1, Neff, v0, v1, v.alpha, v.tails);
    return { ...r, outputs: [out('ncp', 'Noncentrality parameter (mean of z under H1)', r.ncp), out('crit', 'Critical z', r.crit)], dist: zDist({ ncp: r.ncp, critLo: v.tails === 2 ? -r.crit : null, critHi: r.crit }, v.tails, r.sd) };
  },
});

// ------------------------------------------------------------ random-model regression
/** CDF of the sample R² (N obs, p random normal predictors, population ρ²): NB mixture of betas. */
export function pR2(c, rho2, N, p, lower = true) {
  if (c <= 0) return lower ? 0 : 1;
  if (c >= 1) return lower ? 1 : 0;
  const a0 = p / 2, b = (N - p - 1) / 2;
  if (!(rho2 > 0)) return ibeta(c, a0, b)[lower ? 0 : 1];
  const s = (N - 1) / 2, lr = Math.log(rho2), l1 = Math.log1p(-rho2);
  const k0 = Math.max(0, Math.floor((s - 1) * rho2 / (1 - rho2)));
  const logw = (k) => lgamma(s + k) - lgamma(s) - lgamma(k + 1) + k * lr + s * l1;
  const wr = (i) => (s + i) * rho2 / (i + 1);
  const at = (i) => { const a = a0 + i; const [I, J] = ibeta(c, a, b); return [I, J, Math.exp(lbetaPrefix(a, b, c, 1 - c)) / a]; };
  const gr = (i) => { const a = a0 + i; return c * (a + b) / (a + 1); };
  // enough terms for the negative-binomial weights (about 40 SDs), capped; an unconverged sum returns NaN
  const sdK = Math.sqrt(s * rho2) / (1 - rho2), maxTerms = Math.min(5e6, Math.max(2e5, Math.ceil(40 * sdK)));
  return Math.min(1, Math.max(0, mixture(k0, logw, wr, at, gr, lower, maxTerms)));
}
function r2Crit(rho2, N, p, a, upper) {
  const f = upper ? (c) => pR2(c, rho2, N, p, false) - a : (c) => a - pR2(c, rho2, N, p, true);
  return brent(f, 1e-300, 1 - 1e-15, 1e-15);
}

export const regRandom = defineTest({
  id: 'exact_reg_random', family: 'exact', tier: 3,
  label: 'Linear multiple regression: Random model',
  effect: { name: 'rho2', label: 'H1 ρ²', default: 0.3, min: 0, max: 0.999999, conventions: { small: 0.02, medium: 0.13, large: 0.26 }, sens: (v) => [v.rho2_0, 0.999] },
  params: [{ ...TAILS, default: 1 }, { key: 'rho2_0', label: 'H0 ρ²', type: 'number', default: 0, min: 0, max: 0.999 }, { key: 'p', label: 'Number of predictors', type: 'int', default: 5, min: 1 }],
  sample: { kind: 'total', min: (v) => v.p + 2, default: 50 },
  notes: 'Exact distribution of R² with p jointly normal predictors: negative-binomial((N−1)/2, ρ²) mixture of Beta(p/2 + k, (N−p−1)/2) (Fisher 1928). Critical R² from the H0 distribution; one-tailed tests H1: ρ² > ρ0².',
  evaluate(v) {
    const { N, p } = v, r1 = v.effect, r0 = v.rho2_0;
    if (!(N - p - 1 > 0 && r1 >= 0 && r1 < 1 && r0 >= 0 && r0 < 1)) return null;
    let lo = null, hi, power;
    if (v.tails === 2) {
      lo = r2Crit(r0, N, p, v.alpha / 2, false); hi = r2Crit(r0, N, p, v.alpha / 2, true);
      power = pR2(hi, r1, N, p, false) + pR2(lo, r1, N, p, true);
    } else { hi = r2Crit(r0, N, p, v.alpha, true); power = pR2(hi, r1, N, p, false); }
    const outputs = [];
    if (lo != null) outputs.push(out('critLo', 'Lower critical R²', lo));
    outputs.push(out('critHi', 'Upper critical R²', hi));
    return { power: Math.min(1, power), critLo: lo, critHi: hi, outputs, dist: null };
  },
});

// ------------------------------------------------------------ MANOVA global (Pillai V)
export const manovaGlobal = defineTest({
  id: 'f_manova_global', family: 'F', tier: 3,
  label: 'MANOVA: Global effects',
  effect: { name: 'f2V', label: 'Effect size f²(V)', default: 0.0625, min: 0, conventions: { small: 0.02, medium: 0.15, large: 0.35 }, sens: () => [0, Infinity], step: 0.05 },
  params: [
    { key: 'k', label: 'Number of groups', type: 'int', default: 3, min: 2 },
    { key: 'p', label: 'Number of response variables', type: 'int', default: 2, min: 1 },
    { key: 'ncpMethod', label: 'Noncentrality', type: 'select', default: 'sN', options: [{ value: 'sN', label: 'λ = f²(V)·s·N (O\'Brien–Shieh, default)' }, { value: 'df2', label: 'λ = f²(V)·df2 (Muller–Peterson)' }] },
  ],
  sample: { kind: 'total', min: (v) => v.k + v.p + 1, default: 60 },
  notes: 'Pillai V: s = min(p, k−1), f²(V) = V/(s − V), df1 = p(k−1), df2 = s(N − k − p + s). Noncentrality default λ = f²(V)·s·N (O\'Brien–Shieh).',
  evaluate(v) {
    const s = Math.min(v.p, v.k - 1), df1 = v.p * (v.k - 1), df2 = s * (v.N - v.k - v.p + s);
    if (!(df2 > 0)) return null;
    const lam = v.ncpMethod === 'sN' ? v.effect * s * v.N : v.effect * df2;
    const r = fPower(lam, df1, df2, v.alpha);
    return r && { ...r, outputs: [...fOutputs(r), out('s', 's = min(p, k−1)', s)], dist: fDist(r) };
  },
});

export const TIER3_TESTS = [logistic, poisson, regRandom, manovaGlobal];
