// Power worker. One task = one replicate: build a k-group sample set (resampled, DM-simulated here, or
// R-simulated and sent in), compute the distance matrix, run PERMANOVA (with covariates when given).
// A 'pilot' task summarises the real data instead: PCoA, PERMANOVA, PERMDISP.
// A 'da' task simulates one differential-abundance dataset and, for the Wilcoxon test, tests it here.
import { rng, mixSeed, rDirMult, distance, permanova, permanovaX, groupColumns, covariateColumns, sampleWithout, omega2 } from './stats.js';
import { unifrac } from './phylo.js';
import { pcoa, betadisper } from './ordination.js';
import { simulateDA, wilcoxGroups, wilcoxPaired } from './da.js';
import { referenceSet, calibSplit, statedStudy, testStated, sequentialTrial, internalPilotTrial, omegaJack, omegaJackX, FC_GRID } from './stated.js';

let D = null;   // { nTaxa, groups: [{ rows, cov }], covInfo, depths, dm, uf: unifrac context or null, stated: { rows, cov } or null }
let REF = null;   // the stated-effect reference set (relative abundances), built on first use
const ref = () => REF ||= referenceSet(D.stated.rows, D.stated.cov || null);

function dist(rows, method) {
  if (method === 'unifrac_u' || method === 'unifrac_w') return unifrac(rows, D.uf, method === 'unifrac_w');
  return distance(rows, method);
}
// a sample can be tested if it has reads; for UniFrac, reads on taxa that are in the tree
const hasReads = (r, method) => (method === 'unifrac_u' || method === 'unifrac_w') && D.uf
  ? r.some((v, t) => v > 0 && D.uf.tipOf[t] >= 0) : r.some(v => v > 0);
const hasCov = () => D.covInfo?.length > 0;
const statedCov = () => hasCov() && D.stated?.cov ? D.covInfo : null;   // covariates of the stated design's reference samples
function test(d, group, k, covRows, perms, rand, opts = null, strata = null) {
  if (!hasCov() && !strata) return permanova(d, group, perms, rand, opts);
  return permanovaX(d, hasCov() ? covariateColumns(covRows, D.covInfo) : [], groupColumns(group, k), perms, rand, { ...(opts || {}), strata });
}

// Any exception is reported back as an 'error' message for that task, so the pool can reject it instead of the
// run waiting for its time limit.
self.onmessage = ({ data: msg }) => {
  try { handle(msg); }
  catch (e) { self.postMessage({ type: 'error', id: msg?.id ?? null, init: msg?.type === 'init', message: e?.message || String(e) }); }
};
function handle(msg) {
  if (msg.type === 'init') { D = msg.data; REF = null; self.postMessage({ type: 'ready' }); return; }
  const k = D.groups.length;
  // ---- stated-effect design (stated.js) ----
  if (msg.type === 'calib') {   // one half-split of the reference set, omega^2 at grid points from..to - 1
    const w2 = calibSplit(ref(), rng(mixSeed(msg.seed, msg.split, 4241)), FC_GRID, msg.from ?? 0, msg.to ?? FC_GRID.length, k, statedCov());
    self.postMessage({ type: 'result', id: msg.id, w2 }, [w2.buffer]); return;
  }
  if (msg.type === 'stated') {   // one study: n unchanged and nB spiked reference samples, PERMANOVA
    const { id, n, nB, fc, rep, seed, perms, alpha = 0.05, tag = 0 } = msg, rand = rng(mixSeed(seed, n, rep, Math.round(fc * 1e4), tag, 6007));
    const st = statedStudy(ref(), n, nB, fc, rand, k), r = testStated(ref(), st, k, perms, rand, { alpha, keepNull: 10 }, statedCov());
    self.postMessage({ type: 'result', id, p: r.p, F: r.F, R2: r.R2, w2: omega2(r.R2, r.df, r.dfr, r.R2cov), df: r.df, dfr: r.dfr, crit: r.crit, nullF: r.nullF, dropped: 0 }); return;
  }
  if (msg.type === 'seq') {   // one group-sequential trial (h0: both arms unchanged)
    const { id, nmax, step, nominal, fc, trial, seed, perms, h0 } = msg;
    const r = sequentialTrial(ref(), nmax, step, nominal, h0 ? 1 : fc, perms, rng(mixSeed(seed, nmax, trial, h0 ? 2 : 1, 5003)), k, statedCov());
    self.postMessage({ type: 'result', id, ...r }); return;
  }
  if (msg.type === 'internal') {   // one internal-pilot trial (h0: both arms unchanged); the planning map comes with it
    const { id, nmax, n1, grid, W, P, target, alpha, fc, trial, seed, perms, h0, rule } = msg;
    const r = internalPilotTrial(ref(), nmax, n1, grid, W, P, target, alpha, h0 ? 1 : fc, perms, rng(mixSeed(seed, nmax, trial, h0 ? 2 : 1, 5011)), rule, k, statedCov());
    self.postMessage({ type: 'result', id, ...r }); return;
  }
  if (msg.type === 'pilotOmega') {   // the two pilot groups: unclamped omega^2 and its jackknife SE (Bray-Curtis)
    const rows = D.groups.flatMap(G => G.rows), g = Int32Array.from(D.groups.flatMap((G, gi) => G.rows.map(() => gi)));
    const d = distance(rows, 'bray');
    self.postMessage({ type: 'result', id: msg.id, ...(hasCov() ? omegaJackX(d, D.groups.flatMap(G => G.cov), D.covInfo, g) : omegaJack(d, g)) }); return;
  }
  if (msg.type === 'pilot') {
    const rows = [], g = [], cov = [];
    const st = [];
    D.groups.forEach((G, gi) => G.rows.forEach((r, i) => { rows.push(r); g.push(gi); cov.push(G.cov?.[i]); st.push(i); }));
    const group = Int32Array.from(g), d = dist(rows, msg.dist), rand = rng(msg.seed), strata = D.paired ? Int32Array.from(st) : null;
    const pm = permanova(d, group, 999, rand, { alpha: 0.05 }), adj = hasCov() || strata ? test(d, group, k, cov, 999, rand, { alpha: 0.05 }, strata) : null;
    pm.w2 = omega2(pm.R2, pm.df, pm.dfr); if (adj) adj.w2 = omega2(adj.R2, adj.df, adj.dfr, adj.R2cov);
    // unclamped omega^2 and jackknife SE (with covariates: the group term after them, Bray-Curtis only, as the stated design)
    if (!strata && !hasCov()) pm.jack = omegaJack(d, group);
    else if (!strata && msg.dist === 'bray') pm.jack = omegaJackX(d, cov, D.covInfo, group);
    const bd = betadisper(d, group, 999, rand), pc = pcoa(d, rows.length);
    self.postMessage({ type: 'result', id: msg.id, permanova: pm, adjusted: adj && { F: adj.F, R2: adj.R2, p: adj.p, R2cov: adj.R2cov, R2block: adj.R2block, df: adj.df, dfr: adj.dfr, w2: adj.w2 },
      betadisper: { F: bd.F, p: bd.p, distances: Array.from(bd.distances) },
      pcoa: { explained: pc.explained.slice(0, 2), x: Array.from(pc.points[0] || []), y: Array.from(pc.points[1] || []) }, group: Array.from(group) });
    return;
  }
  if (msg.type === 'da') {
    // DA replicate: simulate from the reference group with spiked taxa (or take R-simulated counts), then either
    // run the Wilcoxon test here or hand the counts (and, for resampling, the picked samples) back for an R test.
    const { id, method, sizes, rep, seed, mult, test: t, prv, q } = msg;
    if (msg.allocs) D.allocs = msg.allocs;
    const sim = method === 'sim' ? { counts: msg.counts, pick: null } : simulateDA(D, method, sizes, mult, rng(mixSeed(seed, sizes[0], rep, 31)));
    if (t === 'wilcox') {
      const r = D.paired ? wilcoxPaired(sim.counts, D.nTaxa, sizes[0], sizes.length, prv, q) : wilcoxGroups(sim.counts, D.nTaxa, sizes, prv, q);
      self.postMessage({ type: 'result', id, det: r.det });
    } else self.postMessage({ type: 'result', id, counts: sim.counts, pick: sim.pick, src: sim.src }, [sim.counts.buffer]);
    return;
  }
  if (msg.type !== 'task') return;
  // w = effect strength: each non-reference sample comes from its own group with probability w, otherwise from
  // the reference group (w = 1: the pilot effect; w = 0: no effect).
  const { id, method, sizes, rep, seed, perms, sim, w = 1, alpha = 0.05, alloc = null, keep: keepEx = false } = msg;
  // the simulated samples of this replicate, copied out for the report figures
  // at most 150 samples per group, as one flat Int32Array (transferred, not copied)
  const example = (rows, group, idx) => {
    if (!keepEx) return undefined;
    const per = new Map(), pick = idx.filter(i => { const c = per.get(group[i]) || 0; per.set(group[i], c + 1); return c < 150; });
    const T = D.nTaxa, flat = new Int32Array(pick.length * T); pick.forEach((i, j) => flat.set(rows[i], j * T));
    return { flat, group: pick.map(i => group[i]) };
  };
  const post = (res) => self.postMessage(res, res.example ? [res.example.flat.buffer] : []);
  const rand = rng(mixSeed(seed, sizes[0], rep, w === 1 ? 0 : Math.round(w * 1e6)));
  const T = D.nTaxa, rows = [], group = [], cov = [];
  if (D.paired) {
    // pick n subjects; each contributes its own sample at every level. With w < 1, a share 1 - w of subjects have
    // their level labels shuffled, which scales the expected within-subject effect by w.
    const S = D.groups[0].rows.length, n = sizes[0], pick = sampleWithout(S, n, rand), strata = [];
    const order = Array.from({ length: n }, () => { const o = [...Array(k).keys()]; if (w < 1 && rand() >= w) for (let i = k - 1; i > 0; i--) { const j = Math.floor(rand() * (i + 1)); [o[i], o[j]] = [o[j], o[i]]; } return o; });
    for (let g = 0; g < k; g++) for (let i = 0; i < n; i++) {
      const src = order[i][g], si = pick[i];
      rows.push(D.groups[src].rows[si]); group.push(g); cov.push(D.groups[src].cov?.[si]); strata.push(i);
    }
    const keep = rows.map((r, i) => hasReads(r, msg.dist) ? i : -1).filter(i => i >= 0);
    const r = test(dist(keep.map(i => rows[i]), msg.dist), Int32Array.from(keep, i => group[i]), k, keep.map(i => cov[i]), perms, rand, { alpha, keepNull: 10 }, Int32Array.from(keep, i => strata[i]));
    post({ type: 'result', id, p: r.p, F: r.F, R2: r.R2, w2: omega2(r.R2, r.df, r.dfr, r.R2cov), df: r.df, dfr: r.dfr, crit: r.crit, nullF: r.nullF, dropped: rows.length - keep.length, example: example(rows, group, keep) });
    return;
  }
  if (D.units && alloc) {
    // covariates with a model-based simulator: each group's samples come from its covariate cells (units); a
    // mixed-in sample (w < 1) comes from the reference unit with the same covariate values
    const used = new Int32Array(D.units.length);
    for (let g = 0; g < k; g++) D.units.forEach((u, ui) => {
      if (u.g !== g) return;
      for (let i = 0; i < alloc[ui]; i++) {
        const mix = g > 0 && w < 1 && rand() >= w, su = mix ? u.src : ui, j = mix ? alloc[su] + used[su]++ : i;
        let row;
        if (method === 'dm') {
          const { gamma, idx } = D.units[su].dm, tmp = new Int32Array(gamma.length);
          rDirMult(D.depths[Math.floor(rand() * D.depths.length)], gamma, rand, tmp);
          row = new Int32Array(T); for (let x = 0; x < idx.length; x++) row[idx[x]] = tmp[x];
        } else row = sim.counts[su].subarray(j * sim.taxa, (j + 1) * sim.taxa);
        rows.push(row); group.push(g); cov.push(D.units[su].covVals[(mix ? used[su] - 1 : i) % D.units[su].covVals.length]);
      }
    });
  } else {
  const from = sizes.map((m, g) => Array.from({ length: m }, () => g === 0 || w >= 1 || rand() < w ? g : 0));   // source group per sample
  if (method === 'resample') {
    const need = from.map((_, g) => from.flat().filter(x => x === g).length);
    const picks = need.map((m, g) => {
      const N = D.groups[g].rows.length;
      // without replacement as far as the pilot allows; only the overflow (mixed-in reference samples when w < 1)
      // is drawn with replacement, so a group's own samples are never duplicated
      const a = Array.from(sampleWithout(N, Math.min(m, N), rand));
      for (let i = N; i < m; i++) a.push(Math.floor(rand() * N));
      return a;
    });
    const used = need.map(() => 0);
    for (let g = 0; g < k; g++) for (const src of from[g]) {
      const i = picks[src][used[src]++];
      rows.push(D.groups[src].rows[i]); group.push(g); cov.push(D.groups[src].cov?.[i]);
    }
  } else if (method === 'dm') {
    for (let g = 0; g < k; g++) for (const src of from[g]) {
      const { gamma, idx } = D.dm[src], tmp = new Int32Array(gamma.length);
      const N = D.depths[Math.floor(rand() * D.depths.length)];   // depth drawn from all pilot samples
      rDirMult(N, gamma, rand, tmp);
      const full = new Int32Array(T); for (let j = 0; j < idx.length; j++) full[idx[j]] = tmp[j];
      rows.push(full); group.push(g);
    }
  } else {
    // R-simulated: sim.counts[g] holds sizes[g] samples, and sim.counts[0] holds extra reference samples after
    // the first sizes[0] for the mixed-in ones
    let extra = sizes[0];
    for (let g = 0; g < k; g++) from[g].forEach((src, i) => {
      const j = src === g ? i : extra++;
      rows.push(sim.counts[src].subarray(j * sim.taxa, (j + 1) * sim.taxa)); group.push(g);
    });
  }
  }
  const keep = rows.map((r, i) => hasReads(r, msg.dist) ? i : -1).filter(i => i >= 0);
  const per = new Int32Array(k); for (const i of keep) per[group[i]]++;
  if (per.some(c => c < 2)) { self.postMessage({ type: 'result', id, invalid: 'a group had fewer than 2 non-empty samples', p: 1, F: NaN, R2: NaN, dropped: rows.length - keep.length }); return; }
  const r = test(dist(keep.map(i => rows[i]), msg.dist), Int32Array.from(keep, i => group[i]), k, keep.map(i => cov[i]), perms, rand, { alpha, keepNull: 10 });
  post({ type: 'result', id, p: r.p, F: r.F, R2: r.R2, w2: omega2(r.R2, r.df, r.dfr, r.R2cov), df: r.df, dfr: r.dfr, crit: r.crit, nullF: r.nullF, dropped: rows.length - keep.length, example: example(rows, group, keep) });
}
