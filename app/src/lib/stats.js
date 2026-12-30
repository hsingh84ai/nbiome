// Nbiome statistics core: PRNG, samplers, distances, PERMANOVA, Dirichlet-multinomial MoM fit.
// Deterministic pieces (distances, PERMANOVA statistic, DM MoM) are validated against R in
// bench/js-core; random pieces are validated statistically (they use their own PRNG, not R's).

// ---------- PRNG: xoshiro128** seeded via splitmix32 ----------
export function rng(seed = 1) {
  let s = seed >>> 0;
  const sm = () => { s = (s + 0x9e3779b9) >>> 0; let z = s; z = Math.imul(z ^ (z >>> 16), 0x85ebca6b); z = Math.imul(z ^ (z >>> 13), 0xc2b2ae35); return (z ^ (z >>> 16)) >>> 0; };
  let a = sm(), b = sm(), c = sm(), d = sm();
  if ((a | b | c | d) === 0) a = 1;
  return () => {
    const r = Math.imul(rotl(Math.imul(b, 5), 7), 9) >>> 0, t = b << 9;
    c ^= a; d ^= b; b ^= c; a ^= d; c ^= t; d = rotl(d, 11);
    return (r + 0.5) / 4294967296;          // in (0, 1), never exactly 0 or 1
  };
}
const rotl = (x, k) => (x << k) | (x >>> (32 - k));

// Mix several integers into one 32-bit seed (for reproducible per-task streams).
export function mixSeed(...xs) {
  let h = 0x811c9dc5;
  for (const x of xs) { h ^= x >>> 0; h = Math.imul(h, 0x01000193); h ^= h >>> 15; }
  return h >>> 0;
}

// ---------- continuous samplers ----------
export function rnorm(rand) {
  let u, v, s;
  do { u = 2 * rand() - 1; v = 2 * rand() - 1; s = u * u + v * v; } while (s >= 1 || s === 0);
  return u * Math.sqrt(-2 * Math.log(s) / s);
}

// Marsaglia & Tsang (2000); boost for shape < 1.
export function rgamma(shape, rand) {
  if (!(shape > 0)) return 0;
  if (shape < 1) {
    // log-space to avoid underflow for tiny shapes
    const g = rgamma(shape + 1, rand);
    return g * Math.exp(Math.log(rand()) / shape);
  }
  const d = shape - 1 / 3, c = 1 / Math.sqrt(9 * d);
  for (;;) {
    let x, v;
    do { x = rnorm(rand); v = 1 + c * x; } while (v <= 0);
    v = v * v * v;
    const u = rand();
    if (u < 1 - 0.0331 * x * x * x * x || Math.log(u) < 0.5 * x * x + d * (1 - v + Math.log(v))) return d * v;
  }
}

// ---------- exact binomial: inversion for small mean, BTRS (Hormann 1993) otherwise ----------
const STIRLING_TAIL = [0.0810614667953272, 0.0413406959554092, 0.0276779256849983, 0.02079067210376509,
  0.0166446911898211, 0.0138761288230707, 0.0118967099458917, 0.010411265261972, 0.00925546218271273, 0.00833056343336287];
function stirlingTail(k) {
  if (k <= 9) return STIRLING_TAIL[k];
  const k2 = (k + 1) * (k + 1);
  return (1 / 12 - (1 / 360 - 1 / 1260 / k2) / k2) / (k + 1);
}
function binomInversion(n, p, rand) {
  const q = 1 - p, s = p / q, a = (n + 1) * s;
  let r = Math.pow(q, n), u = rand(), x = 0;
  while (u > r) { u -= r; x++; if (x > n) return n; r *= a / x - s; if (r <= 0) return x; }
  return x;
}
function binomBTRS(n, p, rand) {
  const spq = Math.sqrt(n * p * (1 - p)), b = 1.15 + 2.53 * spq, a = -0.0873 + 0.0248 * b + 0.01 * p;
  const c = n * p + 0.5, vr = 0.92 - 4.2 / b, r = p / (1 - p), alpha = (2.83 + 5.1 / b) * spq;
  const m = Math.floor((n + 1) * p);
  for (;;) {
    const u = rand() - 0.5; let v = rand();
    const us = 0.5 - Math.abs(u), k = Math.floor((2 * a / us + b) * u + c);
    if (k < 0 || k > n) continue;
    if (us >= 0.07 && v <= vr) return k;
    v = Math.log(v * alpha / (a / (us * us) + b));
    const ub = (m + 0.5) * Math.log((m + 1) / (r * (n - m + 1))) + (n + 1) * Math.log((n - m + 1) / (n - k + 1))
      + (k + 0.5) * Math.log(r * (n - k + 1) / (k + 1)) + stirlingTail(m) + stirlingTail(n - m) - stirlingTail(k) - stirlingTail(n - k);
    if (v <= ub) return k;
  }
}
export function rbinom(n, p, rand) {
  if (!(n > 0) || !(p > 0)) return 0;   // also catches NaN, which would otherwise loop forever in BTRS
  if (p >= 1) return n;
  if (p > 0.5) return n - rbinom(n, 1 - p, rand);
  return n * p < 10 ? binomInversion(n, p, rand) : binomBTRS(n, p, rand);
}

// Multinomial by sequential conditional binomials.
export function rmultinom(N, prob, rand, out = new Int32Array(prob.length)) {
  let left = N, rem = 0;
  for (let i = 0; i < prob.length; i++) rem += prob[i];
  out.fill(0);
  if (!(rem > 0 && Number.isFinite(rem))) throw new Error('multinomial draw with invalid probabilities (zero, infinite or NaN total)');
  for (let i = 0; i < prob.length - 1 && left > 0; i++) {
    if (prob[i] > 0) {
      const pi = Math.min(1, prob[i] / rem);
      out[i] = rbinom(left, pi, rand); left -= out[i];
    }
    rem -= prob[i];
    if (rem <= 0) break;
  }
  if (left > 0) out[prob.length - 1] += left;
  return out;
}

// Dirichlet-multinomial draw (same model as HMP::Dirichlet.multinomial).
export function rDirMult(N, shape, rand, out) {
  const g = new Float64Array(shape.length);
  for (let i = 0; i < shape.length; i++) g[i] = rgamma(shape[i], rand);
  return rmultinom(N, g, rand, out);
}

// ---------- Dirichlet-multinomial method-of-moments fit (port of HMP::DM.MoM) ----------
// data: array of samples (arrays of taxon counts). Returns { gamma, pi, theta }.
export function dmMoM(data) {
  const nS = data.length, nT = data[0].length;
  const rs = data.map(r => { let s = 0; for (let j = 0; j < nT; j++) s += r[j]; return s + 1e-6; });
  const cs = new Float64Array(nT); let tot = 0;
  for (const r of data) for (let j = 0; j < nT; j++) { cs[j] += r[j]; tot += r[j]; }
  const pi = Float64Array.from(cs, c => c / tot);
  // one sample, or under-dispersion (theta <= 0): no overdispersion can be estimated, so fall back to a
  // near-multinomial (theta = 1e-7) instead of infinite or negative Dirichlet parameters
  const fallback = () => ({ gamma: Float64Array.from(pi, p => p * (1 - 1e-7) / 1e-7), pi, theta: 1e-7 });
  if (nS < 2 || !(tot > 0)) return fallback();
  let msp = 0, msg = 0, sumRs = 0, sumRs2 = 0;
  for (let i = 0; i < nS; i++) {
    const r = data[i], n = rs[i]; let a = 0, b = 0;
    for (let j = 0; j < nT; j++) { const p = r[j] / n; a += (p - pi[j]) ** 2; b += p * (1 - p); }
    msp += a * n; msg += b * n; sumRs += n; sumRs2 += n * n;
  }
  msp /= nS - 1; msg /= tot - nS;
  const nc = (sumRs - sumRs2 / sumRs) / (nS - 1);
  const theta = Math.min(1 - 1e-7, (msp - msg) / (msp + (nc - 1) * msg));
  if (!(theta > 0)) return fallback();
  return { gamma: Float64Array.from(pi, p => p * (1 - theta) / theta), pi, theta };
}

// ---------- distances (lower triangle in R 'dist' order) ----------
// rows: array of typed arrays (samples x taxa counts)
export function distance(rows, method) {
  const n = rows.length, p = rows[0].length, out = new Float64Array(n * (n - 1) / 2);
  let X;
  if (method === 'bray') {
    X = rows.map(r => { let s = 0; for (let t = 0; t < p; t++) s += r[t]; const o = new Float64Array(p); if (s > 0) for (let t = 0; t < p; t++) o[t] = r[t] / s; return o; });
  } else if (method === 'jaccard') {
    X = rows.map(r => { const o = new Uint8Array(p); for (let t = 0; t < p; t++) o[t] = r[t] > 0 ? 1 : 0; return o; });
  } else if (method === 'aitchison') {
    X = rows.map(r => { const o = new Float64Array(p); let m = 0; for (let t = 0; t < p; t++) { o[t] = Math.log(r[t] + 1); m += o[t]; } m /= p; for (let t = 0; t < p; t++) o[t] -= m; return o; });
  } else throw new Error('unknown distance ' + method);
  let k = 0;
  for (let j = 0; j < n; j++) for (let i = j + 1; i < n; i++) {
    const x = X[i], y = X[j];
    if (method === 'bray') {
      let num = 0, den = 0;
      for (let t = 0; t < p; t++) { num += Math.abs(x[t] - y[t]); den += x[t] + y[t]; }
      out[k++] = den > 0 ? num / den : 0;
    } else if (method === 'jaccard') {
      let both = 0, any = 0;
      for (let t = 0; t < p; t++) { both += x[t] & y[t]; any += x[t] | y[t]; }
      out[k++] = any > 0 ? 1 - both / any : 0;
    } else {
      let s = 0;
      for (let t = 0; t < p; t++) { const d = x[t] - y[t]; s += d * d; }
      out[k++] = Math.sqrt(s);
    }
  }
  return out;
}

// ---------- one-factor PERMANOVA (same statistic as vegan::adonis2 with one term) ----------
// group: Int32Array of 0..a-1 labels.
// opts.alpha: also return the permutation critical value and
// opts.keepNull permuted F values, for the G*Power-style distribution plot.
function nullSummary(Fp, opts) {
  if (!opts || !Fp.length) return {};
  const sorted = Float64Array.from(Fp).sort();
  // power counts p < alpha with p = (#{permuted F >= F} + 1) / (P + 1), so F is significant when at most
  // g = ceil(alpha (P + 1)) - 2 permuted values reach it, i.e. when F exceeds the (g + 1)-th largest permuted F.
  // crit is that value (Infinity when no F can be significant with this few permutations).
  const P = sorted.length, g = Math.ceil(opts.alpha * (P + 1) - 1e-9) - 2;
  const crit = g < 0 ? Infinity : sorted[Math.max(0, P - 1 - g)];
  const keep = Math.min(opts.keepNull || 0, Fp.length), step = Fp.length / Math.max(1, keep);
  return { crit, nullF: Array.from({ length: keep }, (_, i) => Fp[Math.floor(i * step)]) };
}
export function permanova(dist, group, perms, rand, opts = null) {
  const n = group.length, d2 = new Float64Array(n * n);
  let k = 0, sst = 0;
  for (let j = 0; j < n; j++) for (let i = j + 1; i < n; i++) { const v = dist[k++] ** 2; d2[i * n + j] = d2[j * n + i] = v; sst += v; }
  sst /= n;
  let a = 0; for (let i = 0; i < n; i++) a = Math.max(a, group[i] + 1);
  const sizes = new Float64Array(a); for (let i = 0; i < n; i++) sizes[group[i]]++;
  const within = new Float64Array(a);
  const ssw = g => {
    within.fill(0);
    for (let i = 1; i < n; i++) { const gi = g[i], row = i * n; for (let j = 0; j < i; j++) if (g[j] === gi) within[gi] += d2[row + j]; }
    let s = 0; for (let l = 0; l < a; l++) s += within[l] / sizes[l];
    return s;
  };
  const Fstat = w => ((sst - w) / (a - 1)) / (w / (n - a));
  const w0 = ssw(group), f0 = Fstat(w0);
  const g = Int32Array.from(group); let ge = 0; const Fp = opts ? new Float64Array(perms) : null;
  for (let q = 0; q < perms; q++) {
    for (let i = n - 1; i > 0; i--) { const j = Math.floor(rand() * (i + 1)); const t = g[i]; g[i] = g[j]; g[j] = t; }
    const f = Fstat(ssw(g)); if (Fp) Fp[q] = f;
    if (f >= f0 * (1 - 1e-12)) ge++;
  }
  return { F: f0, R2: (sst - w0) / sst, p: (ge + 1) / (perms + 1), df: a - 1, dfr: n - a, ...nullSummary(Fp || [], opts) };
}

// ---------- PERMANOVA with covariates (vegan::adonis2(d ~ covariates + group), group term last) ----------
// cov: array of design columns (Float64Array, length n) for the covariates; grp: columns for the group term.
// The group term is tested after the covariates (sequential = marginal for the last term). As in vegan 2.7,
// permutations reorder the rows and columns of the Gower matrix (raw-data permutation), with the design fixed.
// Returns { F, R2, p, df, R2cov } where R2cov is the share explained by the covariates (entered first).
export function permanovaX(dist, cov, grp, perms, rand, opts = null) {
  const n = grp[0].length, G = new Float64Array(n * n), rm = new Float64Array(n);
  let k = 0, gm = 0;
  for (let j = 0; j < n; j++) for (let i = j + 1; i < n; i++) { const v = -0.5 * dist[k++] ** 2; G[i * n + j] = G[j * n + i] = v; }
  for (let i = 0; i < n; i++) { let s = 0; for (let j = 0; j < n; j++) s += G[i * n + j]; rm[i] = s / n; gm += s; }
  gm /= n * n;
  let tr = 0;
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { G[i * n + j] += gm - rm[i] - rm[j]; if (i === j) tr += G[i * n + j]; }
  // orthonormal basis: intercept, then covariates, then group (modified Gram-Schmidt, twice; drop dependent columns)
  const basis = [Float64Array.from({ length: n }, () => 1 / Math.sqrt(n))];
  const add = col => {
    const v = Float64Array.from(col); let n0 = 0; for (const x of v) n0 += x * x; n0 = Math.sqrt(n0);
    for (let pass = 0; pass < 2; pass++) for (const q of basis) { let d = 0; for (let i = 0; i < n; i++) d += q[i] * v[i]; for (let i = 0; i < n; i++) v[i] -= d * q[i]; }
    let nv = 0; for (const x of v) nv += x * x; nv = Math.sqrt(nv);
    if (!(nv > 1e-9 * Math.max(1, n0))) return false;
    for (let i = 0; i < n; i++) v[i] /= nv; basis.push(v); return true;
  };
  // Blocks (paired / repeated measures, as adonis2(d ~ subject + ...) with permutations within subject):
  // subject dummies enter first. Within-block permutations leave their projection unchanged, so their
  // sum of squares is computed once, not per permutation.
  const strata = opts?.strata || null;
  if (strata) {
    const ids = [...new Set(strata)];
    for (const b of ids.slice(1)) add(Float64Array.from(strata, x => x === b ? 1 : 0));
  }
  const rb = basis.length;
  for (const c of cov) add(c);
  const r0 = basis.length;
  for (const c of grp) add(c);
  const df = basis.length - r0, dfr = n - basis.length;
  if (df < 1 || dfr < 1) return { F: NaN, R2: 0, p: 1, df, dfr, R2cov: NaN };
  const quad = (q, perm) => {   // q' G[perm, perm] q  =  sum_ab G_ab r_a r_b  with r[perm[i]] = q[i]
    let r = q; if (perm) { r = new Float64Array(n); for (let i = 0; i < n; i++) r[perm[i]] = q[i]; }
    let s = 0; for (let a = 0; a < n; a++) { const ra = r[a]; if (ra === 0) continue; let t = 0; const row = a * n; for (let b = 0; b < n; b++) t += G[row + b] * r[b]; s += ra * t; }
    return s;
  };
  let sb = 0; for (let j = 1; j < rb; j++) sb += quad(basis[j], null);
  const stat = perm => {
    let sc = sb, sg = 0;
    for (let j = rb; j < basis.length; j++) { const v = quad(basis[j], perm); if (j < r0) sc += v; else sg += v; }
    return { F: (sg / df) / ((tr - sc - sg) / dfr), sg, sc };
  };
  // within-strata shuffles: positions of each stratum
  const groupsOf = strata ? [...new Set(strata)].map(b => { const o = []; for (let i = 0; i < n; i++) if (strata[i] === b) o.push(i); return o; }) : null;
  const s0 = stat(null);
  // perms: a count, or (for tests) an explicit list of 0-based permutations
  const list = Array.isArray(perms) ? perms : null, P = list ? list.length : perms;
  const perm = Int32Array.from({ length: n }, (_, i) => i); let ge = 0; const Fp = list || opts ? [] : null;
  for (let q = 0; q < P; q++) {
    if (!list && !groupsOf) for (let i = n - 1; i > 0; i--) { const j = Math.floor(rand() * (i + 1)); const t = perm[i]; perm[i] = perm[j]; perm[j] = t; }
    else if (!list) for (const g of groupsOf) for (let a = g.length - 1; a > 0; a--) { const b = Math.floor(rand() * (a + 1)); const t = perm[g[a]]; perm[g[a]] = perm[g[b]]; perm[g[b]] = t; }
    const f = stat(list ? list[q] : perm).F; if (Fp) Fp.push(f);
    if (f >= s0.F * (1 - 1e-12)) ge++;
  }
  return { F: s0.F, R2: s0.sg / tr, p: (ge + 1) / (P + 1), df, dfr, R2cov: s0.sc / tr, R2block: sb / tr, Fperm: list ? Fp : null, ...nullSummary(opts ? Fp : [], opts) };
}

// Omega-squared for a PERMANOVA term (less biased than R2; as MicEco::adonis_OmegaSq):
// (SS_term - df * MS_res) / (SS_total + MS_res), from R2 values. Cohen's f = sqrt(w2 / (1 - w2)).
export function omega2(R2, df, dfr, R2cov = 0) {
  const msr = (1 - R2 - (R2cov || 0)) / dfr;
  return Math.max(0, (R2 - df * msr) / (1 + msr));
}
export const cohenF = w2 => Math.sqrt(w2 / Math.max(1e-12, 1 - w2));

// Design columns. Group: treatment dummies for levels 1..k-1. Covariates: numeric centred, categorical as dummies.
export function groupColumns(group, k) {
  const out = []; for (let l = 1; l < k; l++) out.push(Float64Array.from(group, g => g === l ? 1 : 0)); return out;
}
export function covariateColumns(values, info) {   // values: array (per sample) of arrays (per covariate)
  const out = [];
  info.forEach((c, j) => {
    if (c.type === 'numeric') { const v = values.map(r => +r[j]); const m = v.reduce((a, b) => a + b, 0) / v.length; out.push(Float64Array.from(v, x => x - m)); }
    else for (const lv of c.levels.slice(1)) out.push(Float64Array.from(values, r => r[j] === lv ? 1 : 0));
  });
  return out;
}

// Sample k distinct indices from 0..n-1 (partial Fisher-Yates).
export function sampleWithout(n, k, rand) {
  const idx = Int32Array.from({ length: n }, (_, i) => i);
  for (let i = 0; i < k; i++) { const j = i + Math.floor(rand() * (n - i)); const t = idx[i]; idx[i] = idx[j]; idx[j] = t; }
  return idx.subarray(0, k);
}
