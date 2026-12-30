// Generic analysis driver shared by all tests in the catalogue.
// A test spec supplies `evaluate(v)` (power and output parameters at fixed α,
// effect size and sample size); this module derives the five G*Power analyses.
import { brent, qt, qnorm, ptNC, pnorm, qf, pfNC, qchisq, pchisqNC } from './dist.js';

export const ANALYSES = [
  { id: 'apriori', label: 'A priori: required sample size', given: 'α, power and effect size' },
  { id: 'compromise', label: 'Compromise: α and power from a β/α ratio', given: 'β/α ratio, sample size and effect size' },
  { id: 'criterion', label: 'Criterion: required α', given: 'power, effect size and sample size' },
  { id: 'posthoc', label: 'Post hoc: achieved power', given: 'α, sample size and effect size' },
  { id: 'sensitivity', label: 'Sensitivity: smallest detectable effect', given: 'α, power and sample size' },
];
const ALL = ANALYSES.map((a) => a.id);

// ----------------------------------------------------- shared input defs
export const TAILS = { key: 'tails', label: 'Tail(s)', type: 'select', default: 2, options: [{ value: 1, label: 'One' }, { value: 2, label: 'Two' }] };
export const DIRECTION = {
  key: 'direction', label: 'Direction of effect (sensitivity)', type: 'select', default: 'greater',
  options: [{ value: 'greater', label: 'Larger than H0 value' }, { value: 'less', label: 'Smaller than H0 value' }],
  analyses: ['sensitivity'],
};
const ALPHA = { key: 'alpha', label: 'Significance level α', type: 'number', default: 0.05, min: 1e-12, max: 0.999999, analyses: ['apriori', 'posthoc', 'sensitivity'] };
const POWER = { key: 'power', label: 'Power (1 − β)', type: 'number', default: 0.95, min: 1e-6, max: 0.999999999, analyses: ['apriori', 'criterion', 'sensitivity'] };
const QRATIO = { key: 'qratio', label: 'β/α ratio', type: 'number', default: 1, min: 1e-6, max: 1e6, analyses: ['compromise'] };
const RATIO = { key: 'ratio', label: 'Group size ratio n2 ÷ n1', type: 'number', default: 1, min: 1e-3, max: 1e3, analyses: ['apriori'] };

// ----------------------------------------------------- shared power kernels

/** t test power. δ is used as |δ| for one-tailed tests (effect in the predicted direction). */
export function tPower(delta, df, alpha, tails) {
  if (!(df > 0) || !Number.isFinite(delta)) return null;
  if (tails === 1) {
    const d = Math.abs(delta), c = qt(alpha, df, false);
    return { power: ptNC(c, df, d, false), crit: c, critLo: null, critHi: c, ncp: d, df };
  }
  const c = qt(alpha / 2, df, false);
  const power = ptNC(c, df, delta, false) + ptNC(-c, df, delta, true);
  return { power: Math.min(1, power), crit: c, critLo: -c, critHi: c, ncp: delta, df };
}

/** z test power where under H1 the statistic is N(mu, sd^2). */
export function zPower(mu, alpha, tails, sd = 1) {
  if (!Number.isFinite(mu) || !(sd > 0)) return null;
  if (tails === 1) {
    const m = Math.abs(mu), c = qnorm(alpha, false);
    return { power: pnorm((c - m) / sd, false), crit: c, critLo: null, critHi: c, ncp: m };
  }
  const c = qnorm(alpha / 2, false);
  const power = pnorm((c - mu) / sd, false) + pnorm((-c - mu) / sd, true);
  return { power: Math.min(1, power), crit: c, critLo: -c, critHi: c, ncp: mu };
}

export function fPower(lambda, df1, df2, alpha) {
  if (!(df1 > 0 && df2 > 0) || !(Number.isFinite(lambda) && lambda >= 0)) return null;
  const c = qf(alpha, df1, df2, false);
  return { power: pfNC(c, df1, df2, lambda, false), crit: c, critLo: null, critHi: c, ncp: lambda, df1, df2 };
}

export function chi2Power(lambda, df, alpha) {
  if (!(df > 0) || !(Number.isFinite(lambda) && lambda >= 0)) return null;
  const c = qchisq(alpha, df, false);
  return { power: pchisqNC(c, df, lambda, false), crit: c, critLo: null, critHi: c, ncp: lambda, df };
}

// ----------------------------------------------------- output helpers
export const out = (key, label, value) => ({ key, label, value });
export const tOutputs = (r) => [out('ncp', 'Noncentrality parameter δ', r.ncp), out('crit', 'Critical t', r.crit), out('df', 'Df', r.df)];
export const fOutputs = (r) => [out('ncp', 'Noncentrality parameter λ', r.ncp), out('crit', 'Critical F', r.crit), out('df1', 'Numerator df', r.df1), out('df2', 'Denominator df', r.df2)];
export const chiOutputs = (r) => [out('ncp', 'Noncentrality parameter λ', r.ncp), out('crit', 'Critical χ²', r.crit), out('df', 'Df', r.df)];
export const zOutputs = (r) => [out('ncp', 'Noncentrality parameter (mean of z under H1)', r.ncp), out('crit', 'Critical z', r.crit)];

export const tDist = (r, tails) => ({ kind: 't', tails, h0: { df: r.df, ncp: 0 }, h1: { df: r.df, ncp: r.ncp }, crit: [r.critLo, r.critHi] });
export const fDist = (r) => ({ kind: 'F', tails: 1, h0: { df1: r.df1, df2: r.df2, ncp: 0 }, h1: { df1: r.df1, df2: r.df2, ncp: r.ncp }, crit: [null, r.critHi] });
export const chiDist = (r) => ({ kind: 'chi2', tails: 1, h0: { df: r.df, ncp: 0 }, h1: { df: r.df, ncp: r.ncp }, crit: [null, r.critHi] });
export const zDist = (r, tails, sd = 1) => ({ kind: 'z', tails, h0: { ncp: 0, sd: 1 }, h1: { ncp: r.ncp, sd }, crit: [r.critLo, r.critHi] });

// ----------------------------------------------------- search utilities

/** Smallest n on the grid lo, lo+step, ... (<= maxN) with ok(n). Monotone unless linear=true. */
function searchInt(ok, lo, step, maxN, linear, from = null) {
  if (linear && from != null) {
    // scan upward from a lower bound supplied by the test (no N below it can reach the target)
    for (let n = Math.max(lo, lo + Math.floor((from - lo) / step) * step); n <= maxN; n += step) if (ok(n)) return n;
    return null;
  }
  if (linear) {
    // Power of exact tests is sawtooth in N, so the smallest N must be found by a
    // linear scan. For large N we first locate the monotone-search boundary Nb and
    // scan upward from 0.8·Nb (sawtooth amplitude is far below the power drop over
    // that range); for Nb <= 200 the scan starts at the minimum.
    let start = lo;
    const nb = searchInt(ok, lo, step, maxN, false);
    if (nb == null) return null;
    if (nb > 200) start = Math.max(lo, lo + Math.floor((0.8 * nb - lo) / step) * step);
    for (let n = start; n <= maxN; n += step) if (ok(n)) return n;
    return null;
  }
  if (ok(lo)) return lo;
  let a = lo, j = 1, b;
  for (;;) {
    b = lo + j * step;
    if (b > maxN) { b = lo + Math.floor((maxN - lo) / step) * step; if (b <= a || !ok(b)) return null; break; }
    if (ok(b)) break;
    a = b; j *= 2;
  }
  // a fails, b succeeds
  while (b - a > step) {
    const mid = a + Math.floor((b - a) / step / 2) * step;
    if (ok(mid)) b = mid; else a = mid;
  }
  return b;
}

const num = (x) => (typeof x === 'string' && x.trim() !== '' && !Number.isNaN(Number(x)) ? Number(x) : x);

/**
 * Wrap a test spec into a catalogue entry.
 * spec: { id, family, label, tier, effect, params, sample, analyses?, discrete?, maxN?, evaluate(v), notes? }
 *   effect: { key='effect', name, label, default, conventions, min, max, sens(v) -> [from, to], step }
 *   sample: { kind: 'total', label?, min(v), multiple?(v), default } | { kind: 'groups', min1, min2, default1, default2 } | { kind: 'none' }
 */
export function defineTest(spec) {
  const eff = { key: 'effect', ...spec.effect };
  const sample = spec.sample;
  const analyses = spec.analyses || (sample.kind === 'none' ? ['compromise', 'criterion', 'posthoc', 'sensitivity'] : spec.discrete ? ['apriori', 'posthoc', 'sensitivity'] : ALL);
  const maxN = spec.maxN || 1e7;

  // ---- input list (G*Power "Input parameters"), each tagged with the analyses that use it
  const notIn = (...xs) => analyses.filter((a) => !xs.includes(a));
  const inputs = [];
  inputs.push({ key: eff.key, label: eff.label, type: 'number', default: eff.default, min: eff.min, max: eff.max, conventions: eff.conventions, analyses: notIn('sensitivity'), isEffect: true });
  inputs.push({ ...ALPHA, analyses: ALPHA.analyses.filter((a) => analyses.includes(a)) });
  inputs.push({ ...POWER, analyses: POWER.analyses.filter((a) => analyses.includes(a)) });
  if (analyses.includes('compromise')) inputs.push({ ...QRATIO });
  if (sample.kind === 'total') {
    inputs.push({ key: 'N', label: sample.label || 'Total sample size', type: 'int', default: sample.default ?? 50, min: 1, analyses: notIn('apriori') });
  } else if (sample.kind === 'groups') {
    inputs.push({ key: 'n1', label: 'Sample size group 1', type: 'int', default: sample.default1 ?? 30, min: sample.min1 ?? 2, analyses: notIn('apriori') });
    inputs.push({ key: 'n2', label: 'Sample size group 2', type: 'int', default: sample.default2 ?? 30, min: sample.min2 ?? 2, analyses: notIn('apriori') });
    inputs.push({ ...RATIO, analyses: analyses.includes('apriori') ? ['apriori'] : [] });
  }
  for (const p of spec.params || []) inputs.push({ analyses: p.analyses || analyses, ...p });

  const defaults = (analysis = 'posthoc') => {
    const v = {};
    for (const i of inputs) if (i.analyses.includes(analysis) || analysis == null) v[i.key] = i.default;
    // sensible defaults for G*Power-style examples
    if (analysis === 'apriori' || analysis === 'sensitivity' || analysis === 'criterion') v.power = 0.95;
    return v;
  };

  const prep = (values) => {
    const v = {};
    for (const i of inputs) v[i.key] = i.default;
    for (const [k, x] of Object.entries(values || {})) v[k] = num(x);
    if (v.tails != null) v.tails = Number(v.tails);
    return v;
  };

  const evalSafe = (v) => {
    let r;
    try { r = spec.evaluate(v); } catch (e) { return { power: NaN, error: e.message }; }
    if (!r) return { power: NaN, error: 'invalid parameter combination' };
    return r;
  };
  const powerOf = (v) => { const r = evalSafe(v); return Number.isFinite(r.power) ? r.power : NaN; };

  function finish(analysis, v, r, extra = {}) {
    if (r.error || !Number.isFinite(r.power)) return { analysis, error: r.error || 'power could not be computed for these inputs', values: v };
    const outputs = [...(r.outputs || [])];
    const res = { analysis, values: v, power: r.power, beta: 1 - r.power, alpha: v.alpha, effect: v[eff.key], dist: r.dist || null, solution: {}, ...extra };
    for (const k of ['ncp', 'crit', 'critLo', 'critHi', 'df', 'df1', 'df2', 'actualAlpha']) if (r[k] !== undefined) res[k] = r[k];
    if (r.extra) Object.assign(res, r.extra);
    if (sample.kind === 'total') res.N = v.N;
    if (sample.kind === 'groups') { res.n1 = v.n1; res.n2 = v.n2; res.N = v.n1 + v.n2; }
    if (analysis === 'apriori') {
      if (sample.kind === 'groups') {
        outputs.push(out('n1', 'Sample size group 1', v.n1), out('n2', 'Sample size group 2', v.n2), out('N', 'Total sample size', v.n1 + v.n2));
        res.solution = { n1: v.n1, n2: v.n2 };
      } else {
        outputs.push(out('N', sample.label || 'Total sample size', v.N));
        res.solution = { N: v.N };
      }
    }
    if (analysis === 'sensitivity') { outputs.push(out(eff.key, eff.label, v[eff.key])); res.solution = { [eff.key]: v[eff.key] }; }
    if (analysis === 'criterion' || analysis === 'compromise') { outputs.push(out('alpha', 'Significance level α', v.alpha)); res.solution = { alpha: v.alpha }; }
    if (analysis === 'compromise') outputs.push(out('beta', 'β (1 − power)', 1 - r.power));
    if (r.actualAlpha !== undefined) outputs.push(out('actualAlpha', 'Actual α', r.actualAlpha));
    outputs.push(out('power', analysis === 'apriori' ? 'Actual power' : 'Power (1 − β)', r.power));
    res.outputs = outputs;
    return res;
  }

  function compute(analysis, values) {
    if (!analyses.includes(analysis)) return { analysis, error: `analysis '${analysis}' not available for this test` };
    const v = prep(values);
    // every input this analysis uses must be a number within its stated range (an empty field arrives as NaN/'')
    for (const i of inputs) {
      if (!i.analyses.includes(analysis) || i.type === 'select' || i.options) continue;
      const x = v[i.key];
      if (typeof x !== 'number' || !Number.isFinite(x)) return { analysis, error: `${i.label}: enter a number`, values: v };
      if ((i.min != null && x < i.min) || (i.max != null && x > i.max)) return { analysis, error: `${i.label} must be between ${i.min ?? '−∞'} and ${i.max ?? '∞'}`, values: v };
    }
    if (analysis !== 'apriori') {
      if (sample.kind === 'total' && sample.min && v.N < sample.min(v)) return { analysis, error: `${sample.label || 'Total sample size'} must be at least ${sample.min(v)}`, values: v };
      if (sample.kind === 'groups' && (v.n1 < (sample.min1 ?? 2) || v.n2 < (sample.min2 ?? 2))) return { analysis, error: `group sizes must be at least ${sample.min1 ?? 2} and ${sample.min2 ?? 2}`, values: v };
    }
    if (!(v.alpha > 0 && v.alpha < 1) && !['criterion', 'compromise'].includes(analysis)) return { analysis, error: 'α must be in (0, 1)' };
    if (['apriori', 'criterion', 'sensitivity'].includes(analysis) && !(v.power > 0 && v.power < 1)) return { analysis, error: 'power must be in (0, 1)' };

    if (analysis === 'posthoc') return finish(analysis, v, evalSafe(v));

    if (analysis === 'apriori') {
      const target = v.power;
      if (sample.kind === 'total') {
        const m = sample.multiple ? sample.multiple(v) : 1;
        let lo = sample.min(v);
        if (m > 1) lo = Math.ceil(lo / m) * m;
        const e0 = evalSafe({ ...v, N: lo }); if (e0.error) return { analysis, error: e0.error, values: v };   // invalid inputs, not too small an N
        const from = spec.lowerN ? spec.lowerN(v, target, (ok) => searchInt(ok, lo, m, maxN, false)) : null;
        const N = searchInt((n) => powerOf({ ...v, N: n }) >= target, lo, m, maxN, spec.discrete, from);
        if (N == null) return { analysis, error: `required sample size exceeds ${maxN}`, values: v };
        v.N = N;
      } else {
        const ratio = v.ratio;
        if (!(ratio > 0)) return { analysis, error: 'allocation ratio must be > 0' };
        const n2of = (n1) => Math.ceil(n1 * ratio - 1e-9);
        let lo = sample.min1 ?? 2;
        while (n2of(lo) < (sample.min2 ?? 2)) lo++;
        const e0 = evalSafe({ ...v, n1: lo, n2: n2of(lo) }); if (e0.error) return { analysis, error: e0.error, values: v };
        const n1 = searchInt((n) => powerOf({ ...v, n1: n, n2: n2of(n) }) >= target, lo, 1, maxN, spec.discrete);
        if (n1 == null) return { analysis, error: `required sample size exceeds ${maxN} per group`, values: v };
        v.n1 = n1; v.n2 = n2of(n1);
      }
      return finish(analysis, v, evalSafe(v));
    }

    if (analysis === 'criterion' || analysis === 'compromise') {
      let lo = Math.log(1e-15); const hi = Math.log(1 - 1e-12);
      const f = analysis === 'criterion'
        ? (la) => powerOf({ ...v, alpha: Math.exp(la) }) - v.power
        : (la) => (1 - powerOf({ ...v, alpha: Math.exp(la) })) - v.qratio * Math.exp(la);
      // some tests cannot be evaluated at α = 1e-15 (e.g. exact regression or correlation at small N): raise the
      // lower end of the bracket until they can
      let flo = f(lo); const fhi = f(hi);
      for (const a of [1e-12, 1e-9, 1e-6, 1e-4]) { if (Number.isFinite(flo)) break; lo = Math.log(a); flo = f(lo); }
      if (!Number.isFinite(flo) || !Number.isFinite(fhi)) return { analysis, error: 'power could not be computed for these inputs', values: v };
      if (analysis === 'criterion' && flo >= 0) { v.alpha = Math.exp(lo); return finish(analysis, v, evalSafe(v), { warning: `required α is below ${Math.exp(lo).toExponential(0)}` }); }
      if (flo * fhi > 0) return { analysis, error: 'no α in (0, 1) satisfies the constraint', values: v };
      const la = brent(f, lo, hi, 1e-13, 400, flo, fhi);
      v.alpha = Math.exp(la);
      return finish(analysis, v, evalSafe(v));
    }

    if (analysis === 'sensitivity') {
      const [from, to] = eff.sens(v);
      const step = eff.step || 0.1;
      const g = (e) => powerOf({ ...v, [eff.key]: e }) - v.power;
      let a = from, b;
      if (Number.isFinite(to)) {
        b = to;
        if (!(g(b) >= 0)) {
          // power need not be monotone up to the range end (e.g. Wald tests whose
          // variance explodes for extreme effects): take the first grid point that reaches it
          let found = false;
          for (let j = 1; j <= 200; j++) {
            const x = from + (to - from) * j / 200;
            if (g(x) >= 0) { b = x; found = true; break; }
            a = x;
          }
          if (!found) return { analysis, error: 'target power not reachable within the admissible effect-size range', values: v };
        }
      } else {
        const dir = to > 0 ? 1 : -1;
        let s = step;
        for (let i = 0; ; i++) {
          b = from + dir * s;
          const gb = g(b);
          if (gb >= 0) break;
          if (Number.isFinite(gb)) a = b;
          s *= 2;
          if (i > 60) return { analysis, error: 'target power not reachable', values: v };
        }
      }
      let e;
      if (spec.discrete) {
        // bisection keeping power(b) >= target (power may jump)
        for (let i = 0; i < 200 && Math.abs(b - a) > 1e-12 * Math.max(1, Math.abs(b)); i++) {
          const m = 0.5 * (a + b);
          if (g(m) >= 0) b = m; else a = m;
        }
        e = b;
      } else {
        const ga = g(a);
        e = ga >= 0 ? a : brent(g, a, b, 1e-14, 400, ga, g(b));
      }
      v[eff.key] = e;
      return finish(analysis, v, evalSafe(v));
    }
    return { analysis, error: 'unknown analysis' };
  }

  /** Power at fully specified values (α, effect, sample size(s), params). Fast path for curves. */
  function powerAt(values) {
    return powerOf(prep(values));
  }

  return {
    id: spec.id, family: spec.family, label: spec.label, tier: spec.tier, notes: spec.notes || '',
    effect: { key: eff.key, name: eff.name, label: eff.label, conventions: eff.conventions || null, default: eff.default, min: eff.min, max: eff.max },
    sample: { kind: sample.kind },
    discrete: !!spec.discrete,
    analyses, inputs,
    inputsFor: (a) => inputs.filter((i) => i.analyses.includes(a)),
    defaults, compute, powerAt,
    evaluate: (values) => evalSafe(prep(values)),
  };
}
