// Principal coordinates (classical MDS) and multivariate dispersion (vegan::betadisper, centroid type).

// Symmetric eigen-decomposition by cyclic Jacobi rotations. a: Float64Array n*n (overwritten).
function jacobiEigen(a, n) {
  const v = new Float64Array(n * n); for (let i = 0; i < n; i++) v[i * n + i] = 1;
  for (let sweep = 0; sweep < 100; sweep++) {
    let off = 0; for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += a[i * n + j] ** 2;
    if (off < 1e-22) break;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
      const apq = a[p * n + q]; if (Math.abs(apq) < 1e-300) continue;
      const theta = (a[q * n + q] - a[p * n + p]) / (2 * apq);
      const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
      const c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < n; k++) {
        const akp = a[k * n + p], akq = a[k * n + q];
        a[k * n + p] = c * akp - s * akq; a[k * n + q] = s * akp + c * akq;
      }
      for (let k = 0; k < n; k++) {
        const apk = a[p * n + k], aqk = a[q * n + k];
        a[p * n + k] = c * apk - s * aqk; a[q * n + k] = s * apk + c * aqk;
      }
      for (let k = 0; k < n; k++) {
        const vkp = v[k * n + p], vkq = v[k * n + q];
        v[k * n + p] = c * vkp - s * vkq; v[k * n + q] = s * vkp + c * vkq;
      }
    }
  }
  const vals = Array.from({ length: n }, (_, i) => a[i * n + i]);
  const order = vals.map((x, i) => i).sort((x, y) => vals[y] - vals[x]);
  return { values: order.map(i => vals[i]), vectors: order.map(i => Float64Array.from({ length: n }, (_, k) => v[k * n + i])) };
}

// dist: R 'dist' order. Returns { values, points (k axes), all } where all keeps every axis with its sign.
export function pcoa(dist, n) {
  const A = new Float64Array(n * n); let k = 0;
  for (let j = 0; j < n; j++) for (let i = j + 1; i < n; i++) { const v = -0.5 * dist[k++] ** 2; A[i * n + j] = A[j * n + i] = v; }
  const rm = new Float64Array(n); let gm = 0;
  for (let i = 0; i < n; i++) { let s = 0; for (let j = 0; j < n; j++) s += A[i * n + j]; rm[i] = s / n; gm += s; }
  gm /= n * n;
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) A[i * n + j] = A[i * n + j] - rm[i] - rm[j] + gm;
  const { values, vectors } = jacobiEigen(A, n);
  const tol = Math.max(...values.map(Math.abs)) * 1e-10;
  const axes = values.map((ev, a) => ({ ev, coords: Float64Array.from(vectors[a], x => x * Math.sqrt(Math.abs(ev))) })).filter(a => Math.abs(a.ev) > tol);
  // share of the total variation: eigenvalue / sum of all eigenvalues (the trace of the centred matrix), as
  // ape::pcoa's Relative_eig; the same convention as pcoaTop2, so the report's PCoA figures agree
  const pos = axes.filter(a => a.ev > 0), total = axes.reduce((s, a) => s + a.ev, 0);
  return { axes, explained: pos.map(a => total > 0 ? a.ev / total : 0), points: pos.slice(0, 2).map(a => a.coords) };
}

// Spatial median of points (rows = members, given axes) by Weiszfeld iteration.
function spatialMedian(axes, members) {
  const k = axes.length; if (!k) return [];
  let m = axes.map(ax => members.reduce((s, i) => s + ax.coords[i], 0) / members.length);
  for (let it = 0; it < 1000; it++) {
    const num = new Float64Array(k); let den = 0, onPoint = false;
    for (const i of members) {
      let d2 = 0; for (let a = 0; a < k; a++) d2 += (axes[a].coords[i] - m[a]) ** 2;
      const d = Math.sqrt(d2); if (d < 1e-12) { onPoint = true; continue; }
      for (let a = 0; a < k; a++) num[a] += axes[a].coords[i] / d; den += 1 / d;
    }
    if (!den) break;
    const next = Array.from(num, x => x / den);
    let shift = 0; for (let a = 0; a < k; a++) shift += (next[a] - m[a]) ** 2;
    m = next; if (shift < 1e-24 || onPoint && shift < 1e-20) break;
  }
  return m;
}

// betadisper. Distances to the group centre (spatial median by default, as vegan; or centroid) in full
// PCoA space; negative-eigenvalue axes are subtracted as in vegan. Returns { distances, F, p };
// p comes from permuting residuals, like vegan::permutest.betadisper.
export function betadisper(dist, group, perms = 999, rand = Math.random, type = 'median') {
  const n = group.length, { axes } = pcoa(dist, n);
  let a = 0; for (const g of group) a = Math.max(a, g + 1);
  const d = new Float64Array(n);
  const posAx = axes.filter(x => x.ev > 0), negAx = axes.filter(x => x.ev < 0);
  for (let gi = 0; gi < a; gi++) {
    const members = []; for (let i = 0; i < n; i++) if (group[i] === gi) members.push(i);
    for (const [set, sign] of [[posAx, 1], [negAx, -1]]) {
      const c = type === 'median' ? spatialMedian(set, members) : set.map(ax => members.reduce((s, i) => s + ax.coords[i], 0) / members.length);
      set.forEach((ax, k) => { for (const i of members) d[i] += sign * (ax.coords[i] - c[k]) ** 2; });
    }
  }
  for (let i = 0; i < n; i++) d[i] = Math.sqrt(Math.abs(d[i]));
  const F = anovaF(d, group, a);
  // permutation test on residuals from group means (vegan permutest.betadisper)
  const means = new Float64Array(a), cnt = new Float64Array(a);
  for (let i = 0; i < n; i++) { means[group[i]] += d[i]; cnt[group[i]]++; }
  for (let g = 0; g < a; g++) means[g] /= cnt[g];
  const fitted = Float64Array.from(d, (_, i) => means[group[i]]), res = Float64Array.from(d, (x, i) => x - fitted[i]);
  let ge = 0; const z = new Float64Array(n), perm = Int32Array.from({ length: n }, (_, i) => i);
  for (let q = 0; q < perms; q++) {
    for (let i = n - 1; i > 0; i--) { const j = Math.floor(rand() * (i + 1)); const t = perm[i]; perm[i] = perm[j]; perm[j] = t; }
    for (let i = 0; i < n; i++) z[i] = res[perm[i]];   // vegan: refit the model to permuted residuals
    if (anovaF(z, group, a) >= F * (1 - 1e-12)) ge++;
  }
  return { distances: d, F, p: (ge + 1) / (perms + 1) };
}
function anovaF(y, g, a) {
  const n = y.length, m = new Float64Array(a), c = new Float64Array(a); let tot = 0;
  for (let i = 0; i < n; i++) { m[g[i]] += y[i]; c[g[i]]++; tot += y[i]; }
  const gm = tot / n; let ssb = 0, ssw = 0;
  for (let k = 0; k < a; k++) { m[k] /= c[k]; ssb += c[k] * (m[k] - gm) ** 2; }
  for (let i = 0; i < n; i++) ssw += (y[i] - m[g[i]]) ** 2;
  return (ssb / (a - 1)) / (ssw / (n - a));
}

// First two PCoA axes only, by power iteration with deflation on the double-centred matrix: O(n^2) per
// iteration instead of a full eigendecomposition, for the report's figures (hundreds of samples, main thread).
// `explained` is each axis' eigenvalue over the trace of the centred matrix (the total variation), as pcoa().
// Power iteration finds the eigenvalue of largest magnitude; if that is negative (strongly non-Euclidean
// distances), the axis is recomputed on B + cI, which makes the largest algebraic eigenvalue dominant.
export function pcoaTop2(dist, n) {
  const B = new Float64Array(n * n); let k = 0;
  for (let j = 0; j < n; j++) for (let i = j + 1; i < n; i++) { const v = -0.5 * dist[k++] ** 2; B[i * n + j] = B[j * n + i] = v; }
  const rm = new Float64Array(n); let gm = 0;
  for (let i = 0; i < n; i++) { let s = 0; for (let j = 0; j < n; j++) s += B[i * n + j]; rm[i] = s / n; gm += s; }
  gm /= n * n;
  let trace = 0;
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { B[i * n + j] = B[i * n + j] - rm[i] - rm[j] + gm; if (i === j) trace += B[i * n + j]; }
  const mul = (v, out) => { for (let i = 0; i < n; i++) { let s = 0; const o = i * n; for (let j = 0; j < n; j++) s += B[o + j] * v[j]; out[i] = s; } return out; };
  const dot = (a, b) => { let s = 0; for (let i = 0; i < n; i++) s += a[i] * b[i]; return s; };
  const vecs = [], vals = [];
  for (let a = 0; a < Math.min(2, n - 1); a++) {
    let v = Float64Array.from({ length: n }, (_, i) => Math.sin(i * 1.618 + a * 2.7) + 0.01 * i / n), w = new Float64Array(n), lam = 0;
    for (let it = 0; it < 500; it++) {
      for (const u of vecs) { const d = dot(v, u); for (let i = 0; i < n; i++) v[i] -= d * u[i]; }
      const nv = Math.sqrt(dot(v, v)) || 1; for (let i = 0; i < n; i++) v[i] /= nv;
      mul(v, w);
      for (const u of vecs) { const d = dot(w, u); for (let i = 0; i < n; i++) w[i] -= d * u[i]; }
      const l = dot(v, w), nw = Math.sqrt(dot(w, w)) || 1;
      for (let i = 0; i < n; i++) w[i] /= nw;
      [v, w] = [w, v];
      if (Math.abs(l - lam) <= 1e-9 * Math.abs(l)) { lam = l; break; }
      lam = l;
    }
    if (lam < 0) {   // converged to a negative eigenvalue: shift by its size and redo this axis
      const c = -lam * 1.01; v = Float64Array.from({ length: n }, (_, i) => Math.cos(i * 0.917 + a)); w = new Float64Array(n); let mu = 0;
      for (let it = 0; it < 2000; it++) {
        for (const u of vecs) { const d = dot(v, u); for (let i = 0; i < n; i++) v[i] -= d * u[i]; }
        const nv = Math.sqrt(dot(v, v)) || 1; for (let i = 0; i < n; i++) v[i] /= nv;
        mul(v, w); for (let i = 0; i < n; i++) w[i] += c * v[i];
        for (const u of vecs) { const d = dot(w, u); for (let i = 0; i < n; i++) w[i] -= d * u[i]; }
        const l = dot(v, w), nw = Math.sqrt(dot(w, w)) || 1; for (let i = 0; i < n; i++) w[i] /= nw;
        [v, w] = [w, v];
        if (Math.abs(l - mu) <= 1e-10 * Math.abs(l)) { mu = l; break; }
        mu = l;
      }
      lam = mu - c;
    }
    vecs.push(v); vals.push(Math.max(lam, 0));
  }
  return { explained: vals.map(l => trace > 0 ? l / trace : 0), points: vecs.map((v, a) => Float64Array.from(v, x => x * Math.sqrt(vals[a]))) };
}
