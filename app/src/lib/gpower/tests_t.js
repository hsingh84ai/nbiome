// t family (G*Power 3.1 "Test family: t tests").
import { defineTest, tPower, tOutputs, tDist, TAILS } from './core.js';

const CONV_D = { small: 0.2, medium: 0.5, large: 0.8 };
const CONV_R = { small: 0.1, medium: 0.3, large: 0.5 };
const CONV_F2 = { small: 0.02, medium: 0.15, large: 0.35 };
const pos = () => [0, Infinity];

function tResult(r, tails, extraOut = []) {
  if (!r) return null;
  return { ...r, outputs: [...tOutputs(r), ...extraOut], dist: tDist(r, tails) };
}

export const corrPointBiserial = defineTest({
  id: 't_corr_pointbiserial', family: 't', tier: 1,
  label: 'Correlation: Point biserial model',
  effect: { name: 'r', label: 'Effect size |ρ|', default: 0.3, conventions: CONV_R, min: 0, max: 0.999999, sens: () => [0, 1 - 1e-12], step: 0.1 },
  params: [TAILS],
  sample: { kind: 'total', min: () => 3, default: 50 },
  notes: 'δ = √N·ρ/√(1−ρ²), df = N − 2 (N is used, i.e. λ = f²·N with f² = ρ²/(1−ρ²)).',
  evaluate(v) {
    const rho = v.effect, N = v.N;
    if (!(Math.abs(rho) < 1)) return null;
    return tResult(tPower(Math.sqrt(N) * rho / Math.sqrt(1 - rho * rho), N - 2, v.alpha, v.tails), v.tails);
  },
});

export const regSingleCoef = defineTest({
  id: 't_reg_single', family: 't', tier: 1,
  label: 'Linear multiple regression: Fixed model, single regression coefficient',
  effect: { name: 'f2', label: 'Effect size f²', default: 0.15, conventions: CONV_F2, min: 0, sens: pos, step: 0.05 },
  params: [TAILS, { key: 'p', label: 'Number of predictors', type: 'int', default: 2, min: 1 }],
  sample: { kind: 'total', min: (v) => v.p + 2, default: 50 },
  notes: 'δ = √(f²·N), df = N − p − 1.',
  evaluate(v) {
    if (!(v.effect >= 0)) return null;
    return tResult(tPower(Math.sqrt(v.effect * v.N), v.N - v.p - 1, v.alpha, v.tails), v.tails);
  },
});

export const meansPaired = defineTest({
  id: 't_means_paired', family: 't', tier: 1,
  label: 'Means: Difference between two dependent means (matched pairs)',
  effect: { name: 'dz', label: 'Effect size dz', default: 0.5, conventions: CONV_D, sens: pos },
  params: [TAILS],
  sample: { kind: 'total', label: 'Total sample size', min: () => 2, default: 30 },
  notes: 'δ = dz·√N, df = N − 1.',
  evaluate(v) { return tResult(tPower(v.effect * Math.sqrt(v.N), v.N - 1, v.alpha, v.tails), v.tails); },
});

export const meansTwo = defineTest({
  id: 't_means_two', family: 't', tier: 1,
  label: 'Means: Difference between two independent means (two groups)',
  effect: { name: 'd', label: 'Effect size d', default: 0.5, conventions: CONV_D, sens: pos },
  params: [TAILS],
  sample: { kind: 'groups', min1: 2, min2: 2, default1: 30, default2: 30 },
  notes: 'δ = d·√(n1·n2/(n1+n2)), df = n1 + n2 − 2.',
  evaluate(v) {
    const { n1, n2 } = v;
    return tResult(tPower(v.effect * Math.sqrt(n1 * n2 / (n1 + n2)), n1 + n2 - 2, v.alpha, v.tails), v.tails);
  },
});

export const meansOne = defineTest({
  id: 't_means_one', family: 't', tier: 1,
  label: 'Means: Difference from constant (one sample case)',
  effect: { name: 'd', label: 'Effect size d', default: 0.5, conventions: CONV_D, sens: pos },
  params: [TAILS],
  sample: { kind: 'total', min: () => 2, default: 30 },
  notes: 'δ = d·√N, df = N − 1.',
  evaluate(v) { return tResult(tPower(v.effect * Math.sqrt(v.N), v.N - 1, v.alpha, v.tails), v.tails); },
});

export const genericT = defineTest({
  id: 't_generic', family: 't', tier: 1,
  label: 'Generic t test',
  effect: { name: 'delta', label: 'Noncentrality parameter δ', default: 2, sens: pos, step: 0.5 },
  params: [TAILS, { key: 'df', label: 'Df', type: 'number', default: 20, min: 0.1 }],
  sample: { kind: 'none' },
  evaluate(v) { return tResult(tPower(v.effect, v.df, v.alpha, v.tails), v.tails); },
});

// ---------------------------------------------------- Tier 2: A.R.E. method
// G*Power's A.R.E. method: power of the nonparametric test = power of the
// corresponding t test with sample size multiplied by the asymptotic relative
// efficiency k (noncentrality and df both use k·N).
export const ARE = { normal: 3 / Math.PI, laplace: 1.5, logistic: Math.PI * Math.PI / 9, minARE: 0.864 };
const PARENT = {
  key: 'parent', label: 'Parent distribution', type: 'select', default: 'normal',
  options: [{ value: 'laplace', label: 'Laplace' }, { value: 'logistic', label: 'Logistic' }, { value: 'normal', label: 'Normal' }, { value: 'minARE', label: 'min ARE' }],
};
const kOf = (v) => {
  const k = ARE[v.parent];
  if (!k) throw new Error(`unknown parent distribution '${v.parent}'`);
  return k;
};

export const wilcoxonPaired = defineTest({
  id: 't_wilcoxon_signed_pairs', family: 't', tier: 2,
  label: 'Means: Wilcoxon signed-rank test (matched pairs)',
  effect: { name: 'dz', label: 'Effect size dz', default: 0.5, conventions: CONV_D, sens: pos },
  params: [TAILS, PARENT],
  sample: { kind: 'total', min: () => 2, default: 30 },
  notes: 'A.R.E. method: δ = dz·√(k·N), df = k·N − 1; k = 3/π (normal), 1.5 (Laplace), π²/9 (logistic), 0.864 (min ARE).',
  evaluate(v) {
    const k = kOf(v);
    return tResult(tPower(v.effect * Math.sqrt(k * v.N), k * v.N - 1, v.alpha, v.tails), v.tails, [{ key: 'are', label: 'A.R.E.', value: k }]);
  },
});

export const wilcoxonOne = defineTest({
  id: 't_wilcoxon_signed_one', family: 't', tier: 2,
  label: 'Means: Wilcoxon signed-rank test (one sample case)',
  effect: { name: 'd', label: 'Effect size d', default: 0.5, conventions: CONV_D, sens: pos },
  params: [TAILS, PARENT],
  sample: { kind: 'total', min: () => 2, default: 30 },
  notes: 'A.R.E. method: δ = d·√(k·N), df = k·N − 1.',
  evaluate(v) {
    const k = kOf(v);
    return tResult(tPower(v.effect * Math.sqrt(k * v.N), k * v.N - 1, v.alpha, v.tails), v.tails, [{ key: 'are', label: 'A.R.E.', value: k }]);
  },
});

export const wmw = defineTest({
  id: 't_wmw', family: 't', tier: 2,
  label: 'Means: Wilcoxon-Mann-Whitney test (two groups)',
  effect: { name: 'd', label: 'Effect size d', default: 0.5, conventions: CONV_D, sens: pos },
  params: [TAILS, PARENT],
  sample: { kind: 'groups', min1: 2, min2: 2, default1: 30, default2: 30 },
  notes: 'A.R.E. method: δ = d·√(k·n1·n2/(n1+n2)), df = k·(n1+n2) − 2.',
  evaluate(v) {
    const k = kOf(v), { n1, n2 } = v;
    return tResult(tPower(v.effect * Math.sqrt(k * n1 * n2 / (n1 + n2)), k * (n1 + n2) - 2, v.alpha, v.tails), v.tails, [{ key: 'are', label: 'A.R.E.', value: k }]);
  },
});

export const T_TESTS = [corrPointBiserial, regSingleCoef, meansPaired, meansTwo, wilcoxonPaired, wilcoxonOne, wmw, meansOne, genericT];
