// Small helpers shared by the plot components: nice ticks, box-plot statistics, kernel density, jitter, formats.

export function niceTicks(lo, hi, count = 5) {
  if (!Number.isFinite(lo) || !Number.isFinite(hi)) return [];
  if (hi <= lo) hi = lo + 1;
  const raw = (hi - lo) / Math.max(1, count), mag = 10 ** Math.floor(Math.log10(raw)), f = raw / mag;
  const step = (f <= 1 ? 1 : f <= 2 ? 2 : f <= 2.5 ? 2.5 : f <= 5 ? 5 : 10) * mag;
  const out = []; for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) out.push(+v.toPrecision(12));
  return out;
}
/** Decade ticks for a log10 axis spanning [lo, hi] (values are log10 already). */
export function logTicks(lo, hi) {
  const out = []; for (let e = Math.ceil(lo - 1e-9); e <= Math.floor(hi + 1e-9); e++) out.push(e);
  return out.length >= 2 ? out : niceTicks(lo, hi, 4);
}
export const fmtPow10 = e => { const v = 10 ** e; return v >= 1 ? v.toLocaleString() : v >= 1e-3 ? `${+v.toPrecision(1)}` : `1e${e}`; };
export const fmtPct10 = e => { const v = 10 ** e * 100; return v >= 1 ? `${+v.toPrecision(2)}%` : `${+v.toPrecision(1)}%`; };

export function quantile(sorted, p) {
  if (!sorted.length) return NaN;
  const h = (sorted.length - 1) * p, i = Math.floor(h);
  return sorted[i] + (h - i) * ((sorted[i + 1] ?? sorted[i]) - sorted[i]);
}
/** Tukey box: quartiles (type 7), whiskers to the furthest point within 1.5 IQR. */
export function boxStats(values) {
  const s = values.filter(Number.isFinite).sort((a, b) => a - b);
  if (!s.length) return null;
  const q1 = quantile(s, 0.25), med = quantile(s, 0.5), q3 = quantile(s, 0.75), iqr = q3 - q1;
  const lo = s.find(v => v >= q1 - 1.5 * iqr), hi = [...s].reverse().find(v => v <= q3 + 1.5 * iqr);
  return { n: s.length, q1, med, q3, lo, hi, min: s[0], max: s[s.length - 1], mean: s.reduce((a, b) => a + b, 0) / s.length };
}
/** Gaussian KDE on a grid (Silverman bandwidth), density scaled to max 1. */
export function kde(values, lo, hi, m = 60) {
  const s = values.filter(Number.isFinite), n = s.length;
  if (n < 2 || !(hi > lo)) return [];
  const mean = s.reduce((a, b) => a + b, 0) / n, sd = Math.sqrt(s.reduce((a, b) => a + (b - mean) ** 2, 0) / (n - 1));
  const sorted = [...s].sort((a, b) => a - b), iqr = quantile(sorted, 0.75) - quantile(sorted, 0.25);
  const bw = 0.9 * Math.min(sd || 1, (iqr || sd || 1) / 1.34) * n ** -0.2 || (hi - lo) / 20;
  const out = [];
  for (let i = 0; i <= m; i++) {
    const x = lo + (hi - lo) * i / m; let d = 0;
    for (const v of s) { const z = (x - v) / bw; d += Math.exp(-0.5 * z * z); }
    out.push([x, d]);
  }
  const mx = Math.max(...out.map(p => p[1])) || 1;
  return out.map(([x, d]) => [x, d / mx]);
}
/** Deterministic jitter in [-1, 1] from an index (so points do not jump on redraw). */
export const jitter = i => { const x = Math.sin(i * 12.9898 + 78.233) * 43758.5453; return (x - Math.floor(x)) * 2 - 1; };
export const fmtNum = (v, d = 3) => !Number.isFinite(v) ? 'n/a' : Math.abs(v) >= 1e4 ? Math.round(v).toLocaleString() : +v.toPrecision(d) + '';

/** Legend placement: items laid left to right by estimated text width, wrapping to new rows.
 *  Returns { pos: [{ x, y }], rows }. */
export function legendLayout(labels, width, x0 = 0, { char = 6.4, pad = 30, row = 17 } = {}) {
  const pos = []; let x = x0, y = 0;
  for (const l of labels) {
    const w = Math.min(width - x0, String(l).length * char + pad);
    if (x > x0 && x + w > width) { x = x0; y += row; }
    pos.push({ x, y }); x += w;
  }
  return { pos, rows: labels.length ? y / row + 1 : 0, row };
}

/** Min and max by loop: Math.min(...a) overflows the call stack beyond ~125k values. */
export function minOf(a) { let m = Infinity; for (const v of a) if (v < m) m = v; return m; }
export function maxOf(a) { let m = -Infinity; for (const v of a) if (v > m) m = v; return m; }
/** At most k items, evenly strided (deterministic). */
export function thin(a, k) { if (a.length <= k) return a; const out = new Array(k), step = a.length / k; for (let i = 0; i < k; i++) out[i] = a[Math.floor(i * step)]; return out; }
