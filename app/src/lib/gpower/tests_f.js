// F family (G*Power 3.1 "Test family: F tests").
import { defineTest, fPower, fOutputs, fDist, out, TAILS, DIRECTION } from './core.js';
import { qf, pf } from './dist.js';

const CONV_F = { small: 0.1, medium: 0.25, large: 0.4 };
const CONV_F2 = { small: 0.02, medium: 0.15, large: 0.35 };
const pos = () => [0, Infinity];
const int = (key, label, def, min = 1) => ({ key, label, type: 'int', default: def, min });

function fResult(r, extra = []) {
  if (!r) return null;
  return { ...r, outputs: [...fOutputs(r), ...extra], dist: fDist(r) };
}

export const anovaOneway = defineTest({
  id: 'f_anova_oneway', family: 'F', tier: 1,
  label: 'ANOVA: Fixed effects, omnibus, one-way',
  effect: { name: 'f', label: 'Effect size f', default: 0.25, conventions: CONV_F, min: 0, sens: pos },
  params: [int('k', 'Number of groups', 4, 2)],
  // G*Power reports a total N that is a multiple of the number of groups (equal n).
  sample: { kind: 'total', min: (v) => 2 * v.k, multiple: (v) => v.k, default: 100 },
  notes: 'λ = f²·N, df1 = k − 1, df2 = N − k. A priori N is searched over multiples of k (equal group sizes).',
  evaluate(v) { return fResult(fPower(v.effect * v.effect * v.N, v.k - 1, v.N - v.k, v.alpha)); },
});

export const anovaSpecial = defineTest({
  id: 'f_anova_special', family: 'F', tier: 1,
  label: 'ANOVA: Fixed effects, special, main effects and interactions',
  effect: { name: 'f', label: 'Effect size f', default: 0.25, conventions: CONV_F, min: 0, sens: pos },
  params: [int('u', 'Numerator df', 2), int('k', 'Number of groups', 6, 1)],
  sample: { kind: 'total', min: (v) => v.k + 1, default: 100 },
  notes: 'λ = f²·N, df1 = numerator df, df2 = N − number of groups (cells).',
  evaluate(v) { return fResult(fPower(v.effect * v.effect * v.N, v.u, v.N - v.k, v.alpha)); },
});

export const ancova = defineTest({
  id: 'f_ancova', family: 'F', tier: 1,
  label: 'ANCOVA: Fixed effects, main effects and interactions',
  effect: { name: 'f', label: 'Effect size f', default: 0.25, conventions: CONV_F, min: 0, sens: pos },
  params: [int('u', 'Numerator df', 2), int('k', 'Number of groups', 3, 1), int('c', 'Number of covariates', 1, 0)],
  sample: { kind: 'total', min: (v) => v.k + v.c + 1, default: 100 },
  notes: 'λ = f²·N, df1 = numerator df, df2 = N − groups − covariates.',
  evaluate(v) { return fResult(fPower(v.effect * v.effect * v.N, v.u, v.N - v.k - v.c, v.alpha)); },
});

// ---- repeated measures, effect size specification "as in G*Power 3.0" (default)
const RM_PARAMS = (kdef) => [
  int('k', 'Number of groups', kdef, 1),
  int('m', 'Number of measurements', 3, 2),
  { key: 'rho', label: 'Corr among rep measures', type: 'number', default: 0.5, min: -0.999, max: 0.999 },
];
const EPS = { key: 'eps', label: 'Nonsphericity correction ε', type: 'number', default: 1, min: 0, max: 1 };
const epsCheck = (v) => { if (!(v.eps >= 1 / (v.m - 1) - 1e-12 && v.eps <= 1)) throw new Error('ε must lie in [1/(m−1), 1]'); };

export const rmBetween = defineTest({
  id: 'f_rm_between', family: 'F', tier: 1,
  label: 'ANOVA: Repeated measures, between factors',
  effect: { name: 'f', label: 'Effect size f', default: 0.25, conventions: CONV_F, min: 0, sens: pos },
  params: RM_PARAMS(2),
  sample: { kind: 'total', min: (v) => v.k + 1, default: 40 },
  notes: 'λ = f²·N·m/(1 + (m−1)ρ), df1 = k − 1, df2 = N − k (the standard effect-size specification).',
  evaluate(v) {
    if (!(1 + (v.m - 1) * v.rho > 0)) throw new Error(`with ${v.m} measurements the correlation must exceed ${(-1 / (v.m - 1)).toFixed(3)} (otherwise the covariance matrix is not valid)`);
    const lam = v.effect * v.effect * v.N * v.m / (1 + (v.m - 1) * v.rho);
    return fResult(fPower(lam, v.k - 1, v.N - v.k, v.alpha));
  },
});

export const rmWithin = defineTest({
  id: 'f_rm_within', family: 'F', tier: 1,
  label: 'ANOVA: Repeated measures, within factors',
  effect: { name: 'f', label: 'Effect size f', default: 0.25, conventions: CONV_F, min: 0, sens: pos },
  params: [...RM_PARAMS(1), EPS],
  sample: { kind: 'total', min: (v) => v.k + 1, default: 20 },
  notes: 'λ = f²·N·m·ε/(1 − ρ), df1 = (m−1)ε, df2 = (N−k)(m−1)ε.',
  evaluate(v) {
    epsCheck(v);
    const lam = v.effect * v.effect * v.N * v.m * v.eps / (1 - v.rho);
    return fResult(fPower(lam, (v.m - 1) * v.eps, (v.N - v.k) * (v.m - 1) * v.eps, v.alpha));
  },
});

export const rmInteraction = defineTest({
  id: 'f_rm_interaction', family: 'F', tier: 1,
  label: 'ANOVA: Repeated measures, within-between interaction',
  effect: { name: 'f', label: 'Effect size f', default: 0.25, conventions: CONV_F, min: 0, sens: pos },
  params: [...RM_PARAMS(2), EPS],
  sample: { kind: 'total', min: (v) => v.k + 1, default: 20 },
  notes: 'λ = f²·N·m·ε/(1 − ρ), df1 = (k−1)(m−1)ε, df2 = (N−k)(m−1)ε.',
  evaluate(v) {
    epsCheck(v);
    const lam = v.effect * v.effect * v.N * v.m * v.eps / (1 - v.rho);
    return fResult(fPower(lam, (v.k - 1) * (v.m - 1) * v.eps, (v.N - v.k) * (v.m - 1) * v.eps, v.alpha));
  },
});

export const regR2Zero = defineTest({
  id: 'f_reg_r2_zero', family: 'F', tier: 1,
  label: 'Linear multiple regression: Fixed model, R² deviation from zero',
  effect: { name: 'f2', label: 'Effect size f²', default: 0.15, conventions: CONV_F2, min: 0, sens: pos, step: 0.05 },
  params: [int('p', 'Number of predictors', 3)],
  sample: { kind: 'total', min: (v) => v.p + 2, default: 50 },
  notes: 'λ = f²·N, df1 = p, df2 = N − p − 1.',
  evaluate(v) { return fResult(fPower(v.effect * v.N, v.p, v.N - v.p - 1, v.alpha)); },
});

export const regR2Increase = defineTest({
  id: 'f_reg_r2_increase', family: 'F', tier: 1,
  label: 'Linear multiple regression: Fixed model, R² increase',
  effect: { name: 'f2', label: 'Effect size f²', default: 0.15, conventions: CONV_F2, min: 0, sens: pos, step: 0.05 },
  params: [int('q', 'Number of tested predictors', 2), int('p', 'Total number of predictors', 5)],
  sample: { kind: 'total', min: (v) => v.p + 2, default: 50 },
  notes: 'λ = f²·N, df1 = q, df2 = N − p − 1.',
  evaluate(v) {
    if (v.q > v.p) throw new Error('tested predictors cannot exceed total predictors');
    return fResult(fPower(v.effect * v.N, v.q, v.N - v.p - 1, v.alpha));
  },
});

export const genericF = defineTest({
  id: 'f_generic', family: 'F', tier: 1,
  label: 'Generic F test',
  effect: { name: 'lambda', label: 'Noncentrality parameter λ', default: 10, min: 0, sens: pos, step: 1 },
  params: [{ key: 'df1', label: 'Numerator df', type: 'number', default: 3, min: 0.1 }, { key: 'df2', label: 'Denominator df', type: 'number', default: 50, min: 0.1 }],
  sample: { kind: 'none' },
  evaluate(v) { return fResult(fPower(v.effect, v.df1, v.df2, v.alpha)); },
});

// ------------------------------------------------------------- Tier 2
// Two variances: F = s1²/s2² ~ ratio · F(n1−1, n2−1), ratio = σ1²/σ2².
export function varRatioPower(ratio, df1, df2, alpha, tails) {
  if (!(ratio > 0 && df1 > 0 && df2 > 0)) return null;
  if (tails === 1) {
    if (ratio >= 1) { const c = qf(alpha, df1, df2, false); return { power: pf(c / ratio, df1, df2, false), critLo: null, critHi: c }; }
    const c = qf(alpha, df1, df2, true); return { power: pf(c / ratio, df1, df2, true), critLo: c, critHi: null };
  }
  const lo = qf(alpha / 2, df1, df2, true), hi = qf(alpha / 2, df1, df2, false);
  return { power: Math.min(1, pf(hi / ratio, df1, df2, false) + pf(lo / ratio, df1, df2, true)), critLo: lo, critHi: hi };
}

export const varTwo = defineTest({
  id: 'f_var_two', family: 'F', tier: 2,
  label: 'Variance: Test of equality (two sample case)',
  effect: { name: 'ratio', label: 'Ratio var1/var2', default: 2, min: 1e-9, sens: (v) => (v.direction === 'less' ? [1, 1e-12] : [1, Infinity]), step: 0.5 },
  params: [TAILS, DIRECTION],
  sample: { kind: 'groups', min1: 2, min2: 2, default1: 30, default2: 30 },
  notes: 'F = s1²/s2²; under H1 F/ratio ~ F(n1−1, n2−1). Two-tailed: α/2 in each tail.',
  evaluate(v) {
    const df1 = v.n1 - 1, df2 = v.n2 - 1;
    const r = varRatioPower(v.effect, df1, df2, v.alpha, v.tails);
    if (!r) return null;
    const outs = [];
    if (r.critLo != null) outs.push(out('critLo', 'Lower critical F', r.critLo));
    if (r.critHi != null) outs.push(out('critHi', 'Upper critical F', r.critHi));
    outs.push(out('df1', 'Numerator df', df1), out('df2', 'Denominator df', df2));
    return { ...r, df1, df2, outputs: outs, dist: { kind: 'F', tails: v.tails, h0: { df1, df2 }, h1: { df1, df2, scale: v.effect }, crit: [r.critLo, r.critHi] } };
  },
});

export const F_TESTS = [ancova, anovaOneway, anovaSpecial, rmBetween, rmWithin, rmInteraction, regR2Zero, regR2Increase, varTwo, genericF];
