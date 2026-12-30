// z family (G*Power 3.1 "Test family: z tests"), Tier 1 entries.
import { defineTest, zPower, zOutputs, zDist, out, TAILS, DIRECTION } from './core.js';

export const corrTwoIndep = defineTest({
  id: 'z_corr_two_indep', family: 'z', tier: 1,
  label: "Correlations: Two independent Pearson r's",
  effect: { name: 'q', label: 'Effect size q', default: 0.3, conventions: { small: 0.1, medium: 0.3, large: 0.5 }, sens: () => [0, Infinity] },
  params: [TAILS],
  sample: { kind: 'groups', min1: 4, min2: 4, default1: 100, default2: 100 },
  notes: "q = atanh(r1) − atanh(r2) (Cohen's q); z = q / √(1/(n1−3) + 1/(n2−3)).",
  evaluate(v) {
    const r = zPower(v.effect / Math.sqrt(1 / (v.n1 - 3) + 1 / (v.n2 - 3)), v.alpha, v.tails);
    return r && { ...r, outputs: zOutputs(r), dist: zDist(r, v.tails) };
  },
});

export const propTwo = defineTest({
  id: 'z_prop_two', family: 'z', tier: 1,
  label: 'Proportions: Difference between two independent proportions',
  effect: {
    key: 'p2', name: 'p2', label: 'Proportion p2', default: 0.65, min: 1e-9, max: 1 - 1e-9,
    sens: (v) => [v.p1, v.direction === 'less' ? 1e-12 : 1 - 1e-12],
  },
  params: [
    TAILS,
    { key: 'p1', label: 'Proportion p1', type: 'number', default: 0.5, min: 1e-9, max: 1 - 1e-9 },
    { key: 'variance', label: 'Variance under H0', type: 'select', default: 'pooled', options: [{ value: 'pooled', label: 'Pooled estimate (standard z test)' }, { value: 'unpooled', label: 'Unpooled' }] },
    DIRECTION,
  ],
  sample: { kind: 'groups', min1: 2, min2: 2, default1: 100, default2: 100 },
  notes: 'Large-sample z test without continuity correction. Pooled: Z = (p̂2−p̂1)/SE0 with SE0² = p̄q̄(1/n1+1/n2), p̄ = (n1p1+n2p2)/N; under H1 Z ~ N(Δ/SE0, SE1²/SE0²), SE1² = p1q1/n1 + p2q2/n2.',
  evaluate(v) {
    const { p1, p2, n1, n2 } = v;
    if (!(p1 > 0 && p1 < 1 && p2 > 0 && p2 < 1)) return null;
    const se1 = Math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2);
    let mu, sd;
    if (v.variance === 'unpooled') { mu = (p2 - p1) / se1; sd = 1; }
    else {
      const pb = (n1 * p1 + n2 * p2) / (n1 + n2);
      const se0 = Math.sqrt(pb * (1 - pb) * (1 / n1 + 1 / n2));
      mu = (p2 - p1) / se0; sd = se1 / se0;
    }
    const r = zPower(mu, v.alpha, v.tails, sd);
    const h = 2 * Math.asin(Math.sqrt(p2)) - 2 * Math.asin(Math.sqrt(p1));
    return r && { ...r, outputs: [...zOutputs(r), out('h', "Cohen's h", h)], dist: zDist(r, v.tails, sd) };
  },
});

export const genericZ = defineTest({
  id: 'z_generic', family: 'z', tier: 1,
  label: 'Generic z test',
  effect: { name: 'mu', label: 'Mean of z under H1 (noncentrality)', default: 2.5, sens: () => [0, Infinity], step: 0.5 },
  params: [TAILS, { key: 'sd', label: 'SD of z under H1', type: 'number', default: 1, min: 1e-9 }],
  sample: { kind: 'none' },
  evaluate(v) {
    const r = zPower(v.effect, v.alpha, v.tails, v.sd);
    return r && { ...r, outputs: zOutputs(r), dist: zDist(r, v.tails, v.sd) };
  },
});

export const Z_TESTS = [corrTwoIndep, propTwo, genericZ];
