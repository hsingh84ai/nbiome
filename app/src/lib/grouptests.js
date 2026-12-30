// Group comparisons for the pilot box plots, matching R's defaults:
// - 2 groups: wilcox.test (rank-sum; exact when both groups have fewer than 50 values and there are no ties,
//   otherwise the normal approximation with tie and continuity correction);
// - 2 paired groups: wilcox.test(paired = TRUE) (signed-rank on differences; exact when fewer than 50
//   non-zero differences and no ties or zeros, otherwise normal with corrections);
// - more groups: kruskal.test; more paired groups: friedman.test (chi-squared, tie-corrected).
import { pchisq } from './gpower/dist.js';
import { pnormUpper } from './da.js';

function ranks(v) {
  const n = v.length, o = [...v.keys()].sort((a, b) => v[a] - v[b]), r = new Float64Array(n);
  let ties = 0, tied = false;
  for (let i = 0; i < n;) {
    let j = i; while (j + 1 < n && v[o[j + 1]] === v[o[i]]) j++;
    const L = j - i + 1; if (L > 1) tied = true; ties += L * L * L - L;
    for (let x = i; x <= j; x++) r[o[x]] = (i + j) / 2 + 1;
    i = j + 1;
  }
  return { r, ties, tied };
}

// exact null distribution of the Mann-Whitney U (counts of rank subsets), as R's dwilcox
function exactU(m, n) {
  // f[k][u]: number of ways to choose k of the first i ranks with U = u; built by the standard recursion
  let f = Array.from({ length: m + 1 }, () => new Float64Array(m * n + 1)); f[0][0] = 1;
  for (let i = 1; i <= m + n; i++) {
    for (let k = Math.min(i, m); k >= 1; k--) {
      const shift = i - k;   // choosing rank i as the k-th of the first group adds (i - k) to U
      if (shift > n) continue;
      const a = f[k], b = f[k - 1];
      for (let u = m * n; u >= shift; u--) a[u] += b[u - shift];
    }
  }
  const d = f[m], tot = d.reduce((s, x) => s + x, 0);
  return Float64Array.from(d, x => x / tot);
}
function exactV(n) {   // signed-rank statistic, as R's dsignrank
  const M = n * (n + 1) / 2, f = new Float64Array(M + 1); f[0] = 1;
  for (let i = 1; i <= n; i++) for (let s = M; s >= i; s--) f[s] += f[s - i];
  const tot = 2 ** n; return Float64Array.from(f, x => x / tot);
}
const twoSided = (dist, s) => {   // R: p = 2 * min(P(S <= s), P(S >= s)), capped at 1
  let lo = 0, hi = 0; for (let u = 0; u < dist.length; u++) { if (u <= s) lo += dist[u]; if (u >= s) hi += dist[u]; }
  return Math.min(1, 2 * Math.min(lo, hi));
};

export function rankSum(a, b) {
  const m = a.length, n = b.length;
  if (m < 1 || n < 1) return null;
  const { r, ties, tied } = ranks([...a, ...b]);
  let ra = 0; for (let i = 0; i < m; i++) ra += r[i];
  const W = ra - m * (m + 1) / 2;   // R's W statistic for x = a
  if (m < 50 && n < 50 && !tied) return { test: 'Wilcoxon rank-sum', stat: W, p: twoSided(exactU(m, n), W), exact: true };
  const N = m + n, mu = m * n / 2, sd = Math.sqrt(m * n / 12 * ((N + 1) - ties / (N * (N - 1)))), d = W - mu;
  return { test: 'Wilcoxon rank-sum', stat: W, p: sd > 0 ? Math.min(1, 2 * pnormUpper(Math.abs((d - 0.5 * Math.sign(d)) / sd))) : 1, exact: false };
}

export function signedRank(a, b) {   // paired: b[i] - a[i]
  const d0 = a.map((x, i) => b[i] - x), d = d0.filter(x => x !== 0), n = d.length, zeros = d.length < d0.length;
  if (!n) return { test: 'Wilcoxon signed-rank', stat: 0, p: 1, exact: false };
  const { r, ties, tied } = ranks(d.map(Math.abs));
  let V = 0; for (let i = 0; i < n; i++) if (d[i] > 0) V += r[i];
  if (n < 50 && !tied && !zeros) return { test: 'Wilcoxon signed-rank', stat: V, p: twoSided(exactV(n), V), exact: true };
  const mu = n * (n + 1) / 4, sd = Math.sqrt(n * (n + 1) * (2 * n + 1) / 24 - ties / 48), z = V - mu;
  return { test: 'Wilcoxon signed-rank', stat: V, p: sd > 0 ? Math.min(1, 2 * pnormUpper(Math.abs((z - 0.5 * Math.sign(z)) / sd))) : 1, exact: false };
}

export function kruskal(groups) {
  const gs = groups.filter(g => g.length), k = gs.length, all = gs.flat(), N = all.length;
  if (k < 2) return null;
  const { r, ties } = ranks(all);
  let H = 0, o = 0;
  for (const g of gs) { let s = 0; for (let i = 0; i < g.length; i++) s += r[o + i]; o += g.length; H += s * s / g.length; }
  H = 12 / (N * (N + 1)) * H - 3 * (N + 1);
  const c = 1 - ties / (N * N * N - N); H = c > 0 ? H / c : 0;
  return { test: 'Kruskal–Wallis', stat: H, df: k - 1, p: pchisq(H, k - 1, false) };
}

export function friedman(groups) {   // groups[j][i]: subject i under level j
  const k = groups.length, n = groups[0]?.length ?? 0;
  if (k < 2 || n < 2) return null;
  const R = new Float64Array(k); let ties = 0;
  for (let i = 0; i < n; i++) { const { r, ties: t } = ranks(groups.map(g => g[i])); ties += t; for (let j = 0; j < k; j++) R[j] += r[j]; }
  let S = 0; for (let j = 0; j < k; j++) S += (R[j] - n * (k + 1) / 2) ** 2;
  const denom = n * k * (k + 1) / 12 - ties / (12 * (k - 1));   // R: 12 * sum((R - n(k+1)/2)^2) / (n k (k+1) - sum(t^3 - t)/(k-1))
  const Q = denom > 0 ? S / denom : 0;
  return { test: 'Friedman', stat: Q, df: k - 1, p: pchisq(Q, k - 1, false) };
}

/** The right test for the panel's groups (arrays of values; when paired, aligned by subject). */
export function compareGroups(groups, paired = false) {
  if (groups.length === 2) return paired ? signedRank(groups[0], groups[1]) : rankSum(groups[0], groups[1]);
  return paired ? friedman(groups) : kruskal(groups);
}

export const fmtP = p => p == null || !Number.isFinite(p) ? 'n/a' : p < 0.001 ? '< 0.001' : p < 0.01 ? p.toFixed(3) : p.toFixed(2);
