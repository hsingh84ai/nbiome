// Classical (formula-based) power analysis: G*Power 3.1 procedures.
// Usage:
//   import { TESTS, getTest, FAMILIES, ANALYSES } from './gpower/index.js';
//   const t = getTest('t_means_two');
//   t.compute('apriori', { effect: 0.5, tails: 2, alpha: 0.05, power: 0.8, ratio: 1 });
//   t.powerAt({ effect: 0.5, tails: 2, alpha: 0.05, n1: 64, n2: 64 });
import { ANALYSES } from './core.js';
import { T_TESTS } from './tests_t.js';
import { F_TESTS } from './tests_f.js';
import { CHI2_TESTS } from './tests_chi2.js';
import { Z_TESTS } from './tests_z.js';
import { EXACT_TESTS } from './tests_exact.js';
import { TIER3_TESTS } from './tests_tier3.js';
import * as dist from './dist.js';
import { corrDensity } from './tests_exact.js';

export { ANALYSES, dist };
export * as effectsize from './effectsize.js';
export { cohen } from './effectsize.js';

export const FAMILIES = [
  { id: 'exact', label: 'Exact' },
  { id: 'F', label: 'F tests' },
  { id: 't', label: 't tests' },
  { id: 'chi2', label: 'χ² tests' },
  { id: 'z', label: 'z tests' },
];

export const TESTS = [...EXACT_TESTS, ...F_TESTS, ...T_TESTS, ...CHI2_TESTS, ...Z_TESTS, ...TIER3_TESTS]
  .sort((a, b) => FAMILIES.findIndex((f) => f.id === a.family) - FAMILIES.findIndex((f) => f.id === b.family));

const byId = new Map(TESTS.map((t) => [t.id, t]));
export const getTest = (id) => byId.get(id) || null;
export const testsInFamily = (family) => TESTS.filter((t) => t.family === family);

/**
 * Density (or pmf for discrete kinds) of a result's H0 or H1 distribution at x,
 * for drawing G*Power's central/noncentral distribution plot.
 * dist: result.dist; which: 'h0' | 'h1'.
 */
export function distDensity(d, which, x) {
  if (!d) return NaN;
  const p = d[which] || {};
  const s = p.scale || 1; // scaled central distributions (variance tests)
  switch (d.kind) {
    case 'binom': return dist.dbinom(Math.round(x), p.n, p.p);
    case 'r': return corrDensity(x, p.rho, p.n);
    default: return dist.density(d.kind, x / s, p) / s;
  }
}

/** A sensible x-range [lo, hi] covering both distributions of a result, for plotting. */
export function distRange(d) {
  if (!d) return null;
  const crit = (d.crit || []).filter((c) => c != null && Number.isFinite(c));
  const qs = [];
  const add = (p) => {
    const s = p.scale || 1;
    switch (d.kind) {
      case 'z': qs.push((p.ncp || 0) - 4 * (p.sd || 1), (p.ncp || 0) + 4 * (p.sd || 1)); break;
      case 't': { const w = 4.5 * Math.sqrt(p.df / Math.max(p.df - 2, 0.5)) * (1 + Math.abs(p.ncp || 0) / Math.sqrt(p.df) * 0.5);   // widened on both sides (negative ncp too)
        qs.push((p.ncp || 0) - w, (p.ncp || 0) + w); break; }
      case 'chi2': { const m = p.df + (p.ncp || 0), sd = Math.sqrt(2 * (p.df + 2 * (p.ncp || 0))); qs.push(0, s * (m + 4.5 * sd)); break; }
      case 'F': { const m = (p.df1 + (p.ncp || 0)) / p.df1, sd = Math.sqrt(2 * (p.df1 + 2 * (p.ncp || 0))) / p.df1; qs.push(0, s * (m + 5 * sd) * (p.df2 > 4 ? p.df2 / (p.df2 - 2) : 3)); break; }
      case 'binom': { const mu = p.n * p.p, sd = Math.sqrt(p.n * p.p * (1 - p.p));   // about the 1e-6 to 1 - 1e-6 quantiles
        qs.push(Math.max(0, Math.floor(mu - 6 * sd - 2)), Math.min(p.n, Math.ceil(mu + 6 * sd + 2))); break; }
      case 'r': qs.push(-1, 1); break;
      default: break;
    }
  };
  add(d.h0 || {}); add(d.h1 || {});
  let lo = Math.min(...qs, ...crit), hi = Math.max(...qs, ...crit);
  if (d.kind === 'binom') return [Math.max(0, Math.floor(lo)), Math.ceil(hi)];
  if (d.kind === 'r') {
    return [Math.max(-1, Math.min(...crit, d.h0.rho, d.h1.rho) - 0.4), Math.min(1, Math.max(...crit, d.h0.rho, d.h1.rho) + 0.4)];
  }
  return [lo, hi];
}
