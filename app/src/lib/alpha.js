// Alpha diversity per sample and the classical effect sizes it implies between the pilot groups, for the
// G*Power-style calculator ("Determine" effect size from pilot data).
export const ALPHA = {
  shannon: { label: 'Shannon diversity (natural log)' },
  simpson: { label: 'Inverse Simpson' },
  richness: { label: 'Observed richness' },
};

export function alphaOf(row, metric) {
  let tot = 0, obs = 0; for (const v of row) { tot += v; if (v > 0) obs++; }
  if (metric === 'richness') return obs;
  if (!tot) return NaN;
  if (metric === 'shannon') { let h = 0; for (const v of row) if (v > 0) { const p = v / tot; h -= p * Math.log(p); } return h; }
  let s = 0; for (const v of row) { const p = v / tot; s += p * p; } return 1 / s;   // inverse Simpson
}

const mean = a => a.reduce((x, y) => x + y, 0) / a.length;
const sdOf = a => { const m = mean(a); return Math.sqrt(a.reduce((x, y) => x + (y - m) ** 2, 0) / (a.length - 1)); };

// groups: arrays of per-sample values. Returns the summaries and effect sizes G*Power uses:
// two groups: Cohen's d (pooled SD); k groups: Cohen's f = sigma_m / sigma (group means weighted by size, pooled
// within-group SD, as G*Power's "Determine" from means); paired (aligned values): d_z = mean diff / SD of diffs.
export function alphaEffect(groups, paired = false) {
  const stats = groups.map(v => ({ n: v.length, mean: mean(v), sd: sdOf(v) }));
  const N = stats.reduce((a, s) => a + s.n, 0), k = groups.length;
  const pooled = Math.sqrt(stats.reduce((a, s) => a + (s.n - 1) * s.sd ** 2, 0) / (N - k));
  const gm = stats.reduce((a, s) => a + s.n * s.mean, 0) / N;
  const sigmaM = Math.sqrt(stats.reduce((a, s) => a + s.n * (s.mean - gm) ** 2, 0) / N);
  const out = { stats, pooledSD: pooled, f: sigmaM / pooled, eta2: sigmaM ** 2 / (sigmaM ** 2 + pooled ** 2) };
  if (k === 2) out.d = Math.abs(stats[1].mean - stats[0].mean) / pooled;
  if (paired && k === 2) {
    const d = groups[1].map((x, i) => x - groups[0][i]), md = mean(d), sdd = sdOf(d);
    out.dz = Math.abs(md) / sdd;
    const a = groups[0], b = groups[1], ma = mean(a), mb = mean(b);
    out.r = a.reduce((x, _, i) => x + (a[i] - ma) * (b[i] - mb), 0) / ((a.length - 1) * sdOf(a) * sdOf(b));
  }
  return out;
}
