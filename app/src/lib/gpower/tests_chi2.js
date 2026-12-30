// χ² family (G*Power 3.1 "Test family: χ² tests").
import { defineTest, chi2Power, chiOutputs, chiDist, out, TAILS, DIRECTION } from './core.js';
import { qchisq, pchisq } from './dist.js';

export const gof = defineTest({
  id: 'chi2_gof', family: 'chi2', tier: 1,
  label: 'Goodness-of-fit tests: Contingency tables',
  effect: { name: 'w', label: 'Effect size w', default: 0.3, conventions: { small: 0.1, medium: 0.3, large: 0.5 }, min: 0, sens: () => [0, Infinity] },
  params: [{ key: 'df', label: 'Df', type: 'int', default: 5, min: 1 }],
  sample: { kind: 'total', min: () => 1, default: 100 },
  notes: 'λ = w²·N.',
  evaluate(v) {
    const r = chi2Power(v.effect * v.effect * v.N, v.df, v.alpha);
    return r && { ...r, outputs: chiOutputs(r), dist: chiDist(r) };
  },
});

// Variance vs constant: (N−1)s²/σ0² ~ ratio · χ²(N−1), ratio = σ²/σ0².
export const varOne = defineTest({
  id: 'chi2_var_one', family: 'chi2', tier: 2,
  label: 'Variance: Difference from constant (one sample case)',
  effect: { name: 'ratio', label: 'Ratio var/var0', default: 1.5, min: 1e-9, sens: (v) => (v.direction === 'less' ? [1, 1e-12] : [1, Infinity]), step: 0.5 },
  params: [TAILS, DIRECTION],
  sample: { kind: 'total', min: () => 2, default: 50 },
  notes: 'Statistic (N−1)s²/σ0²; under H1 it is ratio·χ²(N−1). Two-tailed: α/2 in each tail.',
  evaluate(v) {
    const df = v.N - 1, r0 = v.effect;
    if (!(df > 0 && r0 > 0)) return null;
    let power, lo = null, hi = null;
    if (v.tails === 1) {
      if (r0 >= 1) { hi = qchisq(v.alpha, df, false); power = pchisq(hi / r0, df, false); }
      else { lo = qchisq(v.alpha, df, true); power = pchisq(lo / r0, df, true); }
    } else {
      lo = qchisq(v.alpha / 2, df, true); hi = qchisq(v.alpha / 2, df, false);
      power = Math.min(1, pchisq(hi / r0, df, false) + pchisq(lo / r0, df, true));
    }
    const outs = [];
    if (lo != null) outs.push(out('critLo', 'Lower critical χ²', lo));
    if (hi != null) outs.push(out('critHi', 'Upper critical χ²', hi));
    outs.push(out('df', 'Df', df));
    return { power, critLo: lo, critHi: hi, df, outputs: outs, dist: { kind: 'chi2', tails: v.tails, h0: { df }, h1: { df, scale: r0 }, crit: [lo, hi] } };
  },
});

export const genericChi2 = defineTest({
  id: 'chi2_generic', family: 'chi2', tier: 1,
  label: 'Generic χ² test',
  effect: { name: 'lambda', label: 'Noncentrality parameter λ', default: 10, min: 0, sens: () => [0, Infinity], step: 1 },
  params: [{ key: 'df', label: 'Df', type: 'number', default: 5, min: 0.1 }],
  sample: { kind: 'none' },
  evaluate(v) {
    const r = chi2Power(v.effect, v.df, v.alpha);
    return r && { ...r, outputs: chiOutputs(r), dist: chiDist(r) };
  },
});

export const CHI2_TESTS = [gof, varOne, genericChi2];
