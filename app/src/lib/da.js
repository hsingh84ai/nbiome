// Differential-abundance (DA) power helpers: spike-in design, a fast Wilcoxon test on CLR values,
// Benjamini-Hochberg, and per-replicate scoring. Shared by the main thread and the workers.
import { rng, mixSeed, sampleWithout, rmultinom, rDirMult } from './stats.js';

// Taxa that may be spiked: present in at least `minPrev` of the reference (group A) samples.
export function eligibleTaxa(rows, minPrev, allowed = null) {
  const K = rows[0].length, out = [];
  for (let t = 0; t < K; t++) {
    if (allowed && !allowed.has(t)) continue;
    let k = 0; for (const r of rows) if (r[t] > 0) k++;
    if (k / rows.length >= minPrev) out.push(t);
  }
  return out;
}

// Spike set for one replicate: a random share of the eligible taxa, half increased and half decreased
// (balanced, so the compositional shift on the other taxa stays small). Returns Int8Array of 0/+1/-1.
export function spikeFor(K, eligible, share, seed, n, rep, group = 1) {
  const rand = rng(mixSeed(seed, n, rep, 7717 + 101 * (group - 1)));
  const k = Math.max(1, Math.round(share * eligible.length));
  const pick = sampleWithout(eligible.length, Math.min(k, eligible.length), rand);
  const s = new Int8Array(K);
  pick.forEach((j, i) => { s[eligible[j]] = i % 2 === 0 ? 1 : -1; });
  return s;
}
// With k groups, each non-reference group j = 1..k-1 gets its own spike set. They are stored one after the
// other: index (j - 1) * K + t. Detections use the same layout, so scoring is unchanged.
export function spikesFor(K, k, eligible, share, seed, n, rep) {
  const out = new Int8Array((k - 1) * K);
  for (let j = 1; j < k; j++) out.set(spikeFor(K, eligible, share, seed, n, rep, j), (j - 1) * K);
  return out;
}

// Generate one k-group dataset from the reference group; group j > 0 gets the fold changes in spike block j - 1.
// Returns { counts: Int32Array of sum(sizes) * K, sample-major, groups in order; pick: reference samples used
// (resampling only, so covariates can follow them) }.
// Per-taxon multipliers for groups 1..k-1 ((k - 1) * K, 1 = unchanged) from a spike pattern and one fold change.
export function multFrom(spike, fc) { return Float64Array.from(spike, s => s === 0 ? 1 : s > 0 ? fc : 1 / fc); }

// mult: Float64Array of (k - 1) * K abundance multipliers (see multFrom; per-taxon values for pilot-based effects).
export function simulateDA(D, method, sizes, mult, rand) {
  const K = D.nTaxa, N = sizes.reduce((a, b) => a + b, 0), out = new Int32Array(N * K);
  const groupOf = []; sizes.forEach((m, g) => { for (let i = 0; i < m; i++) groupOf.push(g); });
  const mults = sizes.map((_, g) => g === 0 ? new Float64Array(K).fill(1) : mult.subarray((g - 1) * K, g * K));
  const p = new Float64Array(K), tmp = new Int32Array(K);
  if (method === 'resample' && D.paired) {
    // paired: n subjects; each subject's samples at the k levels are assigned to the k groups in random order
    // (so the pilot's own time effect averages out), then the changes are applied to groups 1..k-1
    const k = sizes.length, n = sizes[0], S = D.groups[0].rows.length, pick = sampleWithout(S, n, rand);
    const order = Array.from({ length: n }, () => { const o = [...Array(k).keys()]; for (let i = k - 1; i > 0; i--) { const j = Math.floor(rand() * (i + 1)); [o[i], o[j]] = [o[j], o[i]]; } return o; });
    const src = [];
    for (let g = 0, row = 0; g < k; g++) for (let i = 0; i < n; i++, row++) {
      const r = D.groups[order[i][g]].rows[pick[i]], f = mults[g]; let depth = 0, tot = 0;
      for (let t = 0; t < K; t++) { depth += r[t]; p[t] = r[t] * f[t]; tot += p[t]; }
      for (let t = 0; t < K; t++) p[t] /= tot;
      rmultinom(depth, p, rand, tmp); out.set(tmp, row * K); src.push(order[i][g]);
    }
    const subj = []; for (let g = 0; g < k; g++) for (let i = 0; i < n; i++) subj.push(pick[i]);
    return { counts: out, pick: Int32Array.from(subj), src: Int32Array.from(src) };
  }
  if (method === 'resample') {
    // disjoint draw from the reference group, then each sample is re-drawn multinomially at its own depth
    const ref = D.groups[0].rows, pick = sampleWithout(ref.length, N, rand);
    for (let i = 0; i < N; i++) {
      const r = ref[pick[i]], f = mults[groupOf[i]]; let depth = 0, tot = 0;
      for (let t = 0; t < K; t++) { depth += r[t]; p[t] = r[t] * f[t]; tot += p[t]; }
      for (let t = 0; t < K; t++) p[t] /= tot;
      rmultinom(depth, p, rand, tmp); out.set(tmp, i * K);
    }
    return { counts: out, pick: Int32Array.from(pick) };
  }
  if (D.units) {
    // covariates with the DM simulator: samples come from the reference group's covariate cells; allocs[g][u] samples
    // of group g from unit u, group-major then unit order
    let row = 0;
    for (let g = 0; g < sizes.length; g++) D.units.forEach((u, ui) => {
      const { gamma, idx } = u.dm, gm = Float64Array.from(gamma, (x, j) => x * mults[g][idx[j]]), sub = new Int32Array(gamma.length);
      for (let i = 0; i < D.allocs[g][ui]; i++, row++) {
        rDirMult(D.depths[Math.floor(rand() * D.depths.length)], gm, rand, sub);
        for (let j = 0; j < idx.length; j++) out[row * K + idx[j]] = sub[j];
      }
    });
    return { counts: out, pick: null };
  }
  // Dirichlet-multinomial fitted to the reference group
  const { gamma, idx } = D.dm[0], gams = mults.map(f => Float64Array.from(gamma, (g, j) => g * f[idx[j]]));
  const sub = new Int32Array(gamma.length);
  for (let i = 0; i < N; i++) {
    const depth = D.depths[Math.floor(rand() * D.depths.length)];
    rDirMult(depth, gams[groupOf[i]], rand, sub);
    for (let j = 0; j < idx.length; j++) out[i * K + idx[j]] = sub[j];
  }
  return { counts: out, pick: null };
}

// Upper tail of the standard normal, via the Numerical Recipes erfc approximation (relative error < 1.2e-7).
function erfc(x) {
  const z = Math.abs(x), t = 1 / (1 + 0.5 * z);
  const r = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 +
    t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
  return x >= 0 ? r : 2 - r;
}
export const pnormUpper = z => 0.5 * erfc(z / Math.SQRT2);

export function bh(p) {
  const m = p.length, o = [...p.keys()].sort((a, b) => p[a] - p[b]), q = new Float64Array(m);
  let min = 1;
  for (let i = m - 1; i >= 0; i--) { min = Math.min(min, p[o[i]] * m / (i + 1)); q[o[i]] = min; }
  return q;
}

// Wilcoxon rank-sum on CLR values (pseudocount 0.5), normal approximation with tie and continuity
// correction (as R wilcox.test(exact = FALSE)), BH across taxa present in >= prv of samples.
// Returns { det: signed 1-based taxon indices with q < alpha (sign = direction in B), tested }.
export function wilcoxCLR(counts, K, nA, nB, prv, alpha) {
  const N = nA + nB, clr = new Float64Array(N * K);
  for (let i = 0; i < N; i++) {
    let s = 0; for (let t = 0; t < K; t++) { const v = Math.log(counts[i * K + t] + 0.5); clr[i * K + t] = v; s += v; }
    s /= K; for (let t = 0; t < K; t++) clr[i * K + t] -= s;
  }
  const tested = [], pv = [], dir = [], v = new Float64Array(N), ord = new Int32Array(N), rank = new Float64Array(N);
  for (let t = 0; t < K; t++) {
    let k = 0; for (let i = 0; i < N; i++) if (counts[i * K + t] > 0) k++;
    if (k / N < prv || k === 0) continue;
    for (let i = 0; i < N; i++) { v[i] = clr[i * K + t]; ord[i] = i; }
    ord.sort((a, b) => v[a] - v[b]);
    let ties = 0;
    for (let i = 0; i < N;) {
      let j = i; while (j + 1 < N && v[ord[j + 1]] === v[ord[i]]) j++;
      const r = (i + j) / 2 + 1, len = j - i + 1; ties += len * len * len - len;
      for (let x = i; x <= j; x++) rank[ord[x]] = r;
      i = j + 1;
    }
    let rb = 0, mA = 0, mB = 0;
    for (let i = 0; i < N; i++) { if (i >= nA) { rb += rank[i]; mB += v[i]; } else mA += v[i]; }
    const W = rb - nB * (nB + 1) / 2, mu = nA * nB / 2;
    const sd = Math.sqrt(nA * nB / 12 * ((N + 1) - ties / (N * (N - 1))));
    const d = W - mu, z = sd > 0 ? (d - 0.5 * Math.sign(d)) / sd : 0;
    tested.push(t); pv.push(sd > 0 ? Math.min(1, 2 * pnormUpper(Math.abs(z))) : 1); dir.push(mB / nB - mA / nA >= 0 ? 1 : -1);
  }
  const q = bh(pv), det = [];
  for (let i = 0; i < tested.length; i++) if (q[i] < alpha) det.push((tested[i] + 1) * dir[i]);
  return { det: Int32Array.from(det), tested: tested.length, taxa: tested, p: pv };
}

// k groups: each non-reference group against the reference (BH within each comparison, as ANCOM-BC2 does per
// coefficient). Detections are encoded as sign * ((j - 1) * K + t + 1).
export function wilcoxGroups(counts, K, sizes, prv, alpha) {
  const starts = []; let o = 0; for (const m of sizes) { starts.push(o); o += m; }
  const det = [];
  for (let j = 1; j < sizes.length; j++) {
    const nA = sizes[0], nB = sizes[j], sub = new Int32Array((nA + nB) * K);
    sub.set(counts.subarray(0, nA * K), 0); sub.set(counts.subarray(starts[j] * K, (starts[j] + nB) * K), nA * K);
    for (const d of wilcoxCLR(sub, K, nA, nB, prv, alpha).det) det.push(Math.sign(d) * ((j - 1) * K + Math.abs(d)));
  }
  return { det: Int32Array.from(det) };
}

// Paired: Wilcoxon signed-rank test on within-subject CLR differences (group j minus reference), normal
// approximation with zero removal, tie and continuity correction (R wilcox.test(paired = TRUE, exact = FALSE)),
// BH within each comparison. Samples are group-major with the same subject order in every group.
export function wilcoxPaired(counts, K, n, k, prv, alpha) {
  const N = n * k, clr = new Float64Array(N * K);
  for (let i = 0; i < N; i++) {
    let s = 0; for (let t = 0; t < K; t++) { const v = Math.log(counts[i * K + t] + 0.5); clr[i * K + t] = v; s += v; }
    s /= K; for (let t = 0; t < K; t++) clr[i * K + t] -= s;
  }
  const det = [], all = [];
  for (let j = 1; j < k; j++) {
    const tested = [], pv = [], dir = [];
    for (let t = 0; t < K; t++) {
      let nz = 0; for (let i = 0; i < n; i++) { if (counts[i * K + t] > 0) nz++; if (counts[(j * n + i) * K + t] > 0) nz++; }
      if (nz / (2 * n) < prv || nz === 0) continue;
      const d = []; for (let i = 0; i < n; i++) { const x = clr[(j * n + i) * K + t] - clr[i * K + t]; if (Math.abs(x) > 1e-12) d.push(x); }
      const m = d.length; let p = 1, sgn = 1;
      if (m > 0) {
        const o = d.map((x, i) => i).sort((a, b) => Math.abs(d[a]) - Math.abs(d[b])), rk = new Float64Array(m); let ties = 0;
        for (let a = 0; a < m;) { let b = a; while (b + 1 < m && Math.abs(Math.abs(d[o[b + 1]]) - Math.abs(d[o[a]])) < 1e-12) b++; const r = (a + b) / 2 + 1, L = b - a + 1; ties += L * L * L - L; for (let x = a; x <= b; x++) rk[o[x]] = r; a = b + 1; }
        let V = 0; for (let i = 0; i < m; i++) if (d[i] > 0) V += rk[i];
        const mu = m * (m + 1) / 4, sd = Math.sqrt(m * (m + 1) * (2 * m + 1) / 24 - ties / 48), z0 = V - mu;
        p = sd > 0 ? Math.min(1, 2 * pnormUpper(Math.abs((z0 - 0.5 * Math.sign(z0)) / sd))) : 1;
        sgn = z0 >= 0 ? 1 : -1;
      }
      tested.push(t); pv.push(p); dir.push(sgn);
    }
    const q = bh(pv);
    for (let i = 0; i < tested.length; i++) if (q[i] < alpha) det.push(dir[i] * ((j - 1) * K + tested[i] + 1));
    all.push({ tested, p: pv });
  }
  return { det: Int32Array.from(det), all };
}

// Score one replicate. A detection counts as true only if the taxon was spiked and the direction matches.
export function score(det, spike) {
  let S = 0; for (const s of spike) if (s) S++;
  let tp = 0; const hit = [];
  for (const d of det) { const t = Math.abs(d) - 1; if (spike[t] && Math.sign(d) === spike[t]) { tp++; hit.push(t); } }
  const fp = det.length - tp;
  return { S, tp, fp, sens: S ? tp / S : 0, fdp: det.length ? fp / det.length : 0, hit };
}
