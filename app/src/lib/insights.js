// Data for the report figures that describe the pilot data and how the simulated data compare with it.
// Everything here runs on the main thread on pilot-sized data (at most a few hundred samples).
import { distance } from './stats.js';
import { unifrac } from './phylo.js';
import { pcoaTop2 } from './ordination.js';
import { alphaOf } from './alpha.js';
import { wilcoxCLR, wilcoxPaired, bh } from './da.js';
import { thin } from './plotkit.js';
import { kruskal, friedman } from './grouptests.js';

/** A taxon's display name: its ID plus the deepest classified rank, when the data carry a taxonomy. */
export function taxonLabel(ds, t) {
  const id = ds.taxa[t], v = ds.taxonomy?.values?.[t];
  if (!v) return id;
  for (let k = v.length - 1; k >= 0; k--) {
    const x = String(v[k] || '').replace(/^[a-z]__/, '');
    if (x && !/^(unclassified|unknown|uncultured|NA)$/i.test(x)) return x === id || id.includes(x) ? id : `${id} (${x})`;
  }
  return id;
}
const rowSum = r => { let s = 0; for (const v of r) s += v; return s; };
const inLevel = (meta, variable, l) => (meta[variable] || []).map((v, i) => String(v) === l ? i : -1).filter(i => i >= 0);

/** Read depth per sample by group, before the minimum-depth filter (raw data). */
export function depthGroups(raw, variable, levels, colors) {
  if (!raw?.meta[variable]) return [];
  return levels.map((l, g) => { const idx = inLevel(raw.meta, variable, l); return { label: l, color: colors[g], values: idx.map(i => rowSum(raw.counts[i])), ids: idx.map(i => raw.samples?.[i]) }; });
}

/** Sample indices per level: the pilot's own (filtered, subject-aligned) samples when given, else every sample of
 *  each level. */
export const levelIndex = (ds, variable, levels, pilotIdx = null) => pilotIdx && pilotIdx.length === levels.length ? pilotIdx : levels.map(l => inLevel(ds.meta, variable, l));

/** Alpha diversity by group, one panel per metric (on the preprocessed data). idx: sample indices per group. */
export function alphaPanels(ds, idx, levels, colors, metrics = [['shannon', 'Shannon diversity'], ['richness', 'Observed taxa']]) {
  return metrics.map(([key, title]) => ({ title, groups: levels.map((l, g) => ({ label: l, color: colors[g], values: idx[g].map(i => alphaOf(ds.counts[i], key)), ids: idx[g].map(i => ds.samples?.[i]) })) }));
}

/** Prevalence and mean relative abundance per taxon over the compared samples; marks the taxa a capped model
 *  fit keeps (most prevalent first, ties by total reads, as prepareGroups). */
export function prevalenceAbundance(ds, idxByGroup, cap) {
  const idx = idxByGroup.flat(), K = ds.taxa.length, N = idx.length;
  if (!N) return null;
  const prev = new Float64Array(K), rel = new Float64Array(K), tot = new Float64Array(K);
  for (const i of idx) { const r = ds.counts[i], d = rowSum(r); for (let t = 0; t < K; t++) if (r[t] > 0) { prev[t]++; tot[t] += r[t]; if (d) rel[t] += r[t] / d; } }
  const present = [...Array(K).keys()].filter(t => tot[t] > 0);
  const order = [...present].sort((a, b) => prev[b] - prev[a] || tot[b] - tot[a]);
  const kept = new Set(cap > 0 ? order.slice(0, cap) : order);
  const share = order.length ? [...kept].reduce((a, t) => a + rel[t], 0) / Math.max(1e-12, order.reduce((a, t) => a + rel[t], 0)) : 1;
  return { taxa: present.map(t => ({ t, name: taxonLabel(ds, t), prev: prev[t] / N, rel: rel[t] / N, kept: kept.has(t) })), n: N, kept: kept.size, total: present.length, keptShare: share };
}

/** Per-sample relative abundance of chosen taxa (indices into ds.taxa), one panel per taxon. */
export function taxonPanels(ds, idx, levels, colors, taxa) {
  return taxa.map(t => ({ title: taxonLabel(ds, t), groups: levels.map((l, g) => ({ label: l, color: colors[g], ids: idx[g].map(i => ds.samples?.[i]),
    values: idx[g].map(i => { const d = rowSum(ds.counts[i]); return d ? ds.counts[i][t] / d : 0; }) })) }));
}

/** Pilot differential abundance, reference (A) vs one other group (B), with the app's own Wilcoxon test on CLR
 *  values (pseudocount 0.5): rank-sum for independent groups, signed-rank on within-subject differences when
 *  paired (A and B then hold the same subjects in the same order). x = mean CLR difference / ln 2 (a log2 fold
 *  change of geometric means, the quantity the test ranks); p-values BH-adjusted over the taxa tested. */
export function pilotVolcano(ds, A, B, minPrev, paired = false) {
  const K = ds.taxa.length;
  if (A.length < 2 || B.length < 2 || (paired && A.length !== B.length)) return null;
  const flat = new Int32Array((A.length + B.length) * K);
  [...A, ...B].forEach((i, j) => flat.set(ds.counts[i], j * K));
  let taxa, p;
  if (paired) { const r = wilcoxPaired(flat, K, A.length, 2, minPrev, 1).all[0]; taxa = r.tested; p = r.p; }
  else { const r = wilcoxCLR(flat, K, A.length, B.length, minPrev, 1); taxa = r.taxa; p = r.p; }
  const clr = i => { const r = ds.counts[i], l = Float64Array.from(r, v => Math.log(v + 0.5)); let s = 0; for (const v of l) s += v; s /= K; return l.map(v => v - s); };
  const CA = A.map(clr), CB = B.map(clr);
  const rel = (I, t) => I.reduce((a, i) => { const d = rowSum(ds.counts[i]); return a + (d ? ds.counts[i][t] / d : 0); }, 0) / I.length;
  const q = bh(p);
  const rows = taxa.map((t, j) => {
    const d = paired ? CB.reduce((a, c, i) => a + c[t] - CA[i][t], 0) / CB.length : CB.reduce((a, c) => a + c[t], 0) / CB.length - CA.reduce((a, c) => a + c[t], 0) / CA.length;
    return { t, name: taxonLabel(ds, t), mA: rel(A, t), mB: rel(B, t), p: p[j], q: q[j], lfc: d / Math.LN2 };
  });
  return { rows, nA: A.length, nB: B.length, paired };
}

/** Per-taxon tests across all compared groups, for the box plots' "Show test results": the app's Wilcoxon on CLR
 *  for 2 groups (signed-rank when paired; the same p-values as the volcano), Kruskal-Wallis on CLR for more
 *  groups (Friedman when paired). Taxa in at least minPrev of the samples are tested; BH over all of them.
 *  Returns { byTaxon: Map(t -> { p, q }), tested, test }. */
export function taxonTests(ds, idx, minPrev, paired = false) {
  const K = ds.taxa.length, k = idx.length, sizes = idx.map(g => g.length), all = idx.flat(), N = all.length;
  if (k < 2 || sizes.some(m => m < 2) || (paired && sizes.some(m => m !== sizes[0]))) return null;
  const flat = new Int32Array(N * K); all.forEach((i, j) => flat.set(ds.counts[i], j * K));
  let taxa, p, test;
  if (k === 2 && !paired) { const r = wilcoxCLR(flat, K, sizes[0], sizes[1], minPrev, 1); taxa = r.taxa; p = r.p; test = 'Wilcoxon rank-sum on CLR values'; }
  else if (k === 2) { const r = wilcoxPaired(flat, K, sizes[0], 2, minPrev, 1).all[0]; taxa = r.tested; p = r.p; test = 'Wilcoxon signed-rank on within-subject CLR differences'; }
  else {
    const clr = all.map(i => { const r = ds.counts[i], l = Float64Array.from(r, v => Math.log(v + 0.5)); let s = 0; for (const v of l) s += v; s /= K; return l.map(v => v - s); });
    taxa = []; p = [];
    for (let t = 0; t < K; t++) {
      let nz = 0; for (const i of all) if (ds.counts[i][t] > 0) nz++;
      if (!nz || nz / N < minPrev) continue;
      let o = 0; const gs = sizes.map(m => { const g = []; for (let j = 0; j < m; j++) g.push(clr[o + j][t]); o += m; return g; });
      const r = paired ? friedman(gs) : kruskal(gs); if (!r) continue;
      taxa.push(t); p.push(r.p);
    }
    test = paired ? 'Friedman test on CLR values (subjects as blocks)' : 'Kruskal–Wallis test on CLR values';
  }
  const q = bh(p), byTaxon = new Map(taxa.map((t, j) => [t, { p: p[j], q: q[j] }]));
  return { byTaxon, tested: taxa.length, test };
}

// UniFrac with the run's tree context (phylo.js unifracContext over the run's taxa); without one, Bray–Curtis
const isTree = m => m === 'unifrac_u' || m === 'unifrac_w';
const distOf = (rows, method, uf = null) => isTree(method) ? (uf ? unifrac(rows, uf, method === 'unifrac_w') : distance(rows, 'bray')) : distance(rows, method);
// samples that can be placed: some reads, and for UniFrac some reads on taxa that are tips of the tree
const placeable = (r, method, uf) => isTree(method) && uf ? r.some((v, t) => v > 0 && uf.tipOf[t] >= 0) : rowSum(r) > 0;

/** Pilot samples subsampled for the simulated-vs-pilot figures: at most `max` in all, each group in proportion
 *  (evenly strided, so the same samples every time). Returns rows per group. */
export function pilotSubset(pilotRows, max = 300) {
  const N = pilotRows.reduce((a, g) => a + g.length, 0);
  if (N <= max) return pilotRows;
  return pilotRows.map(g => thin(g, Math.max(2, Math.round(g.length / N * max))));
}

/** Joint PCoA (first two axes) of the pilot samples and one simulated dataset (same taxa), coloured by group.
 *  uf: the UniFrac context of the run's taxa, for tree distances. */
export function jointPcoa(pilotRows, ex, method, uf = null) {
  const rows = [...pilotRows.flat(), ...ex.rows], group = [...pilotRows.flatMap((g, gi) => g.map(() => gi)), ...ex.group];
  const hollow = [...pilotRows.flat().map(() => false), ...ex.rows.map(() => true)];
  const keep = rows.map((r, i) => placeable(r, method, uf) ? i : -1).filter(i => i >= 0);
  const d = distOf(keep.map(i => rows[i]), method, uf), pc = pcoaTop2(d, keep.length);
  return { x: Array.from(pc.points[0] || []), y: Array.from(pc.points[1] || []), explained: pc.explained.slice(0, 2), group: keep.map(i => group[i]), hollow: keep.map(i => hollow[i]) };
}

/** Within-group and between-group distances (reference vs each other group), for a set of samples. */
export function distanceSets(rows, group, k, method, cap = 20000, uf = null) {
  const keep = rows.map((r, i) => placeable(r, method, uf) ? i : -1).filter(i => i >= 0);
  const R = keep.map(i => rows[i]), G = keep.map(i => group[i]), n = R.length;
  if (n < 2) return { within: Array.from({ length: k }, () => []), between: Array.from({ length: k }, () => []) };
  const d = distOf(R, method, uf);   // condensed: for each column j, the rows i > j in order
  const within = Array.from({ length: k }, () => []), between = Array.from({ length: k }, () => []);
  let c = 0;
  for (let j = 0; j < n; j++) for (let i = j + 1; i < n; i++) {
    const v = d[c++];
    if (G[i] === G[j]) within[G[i]].push(v);
    else if (G[i] === 0 || G[j] === 0) between[G[i] === 0 ? G[j] : G[i]].push(v);
  }
  // a violin needs no more than a few thousand values: at most `cap` pairs per set
  return { within: within.map(a => thin(a, cap)), between: between.map(a => thin(a, cap)) };
}

/** Categorical view of a metadata column over given samples: levels and a per-sample level index. Missing or blank
 *  values get their own "missing" level. Numeric columns with more than 8 distinct values are cut at their
 *  quartiles (bins merged where ties make cuts coincide); other columns keep their values, sorted numerically
 *  when they are numbers. More than `maxLevels` levels: the most common ones plus "other (N levels)". */
export function categorise(values, maxLevels = 10) {
  const miss = v => v == null || String(v).trim() === '' || /^(na|nan|none|null|missing)$/i.test(String(v).trim());
  const present = values.filter(v => !miss(v)), isNum = present.length > 0 && present.every(v => Number.isFinite(Number(String(v).trim())));
  const hasMissing = present.length < values.length;
  if (isNum && new Set(present.map(Number)).size > 8) {
    const xs = present.map(Number).sort((a, b) => a - b), q = p => xs[Math.min(xs.length - 1, Math.floor(p * xs.length))];
    const cuts = [...new Set([q(0.25), q(0.5), q(0.75)])].filter(c => c < xs[xs.length - 1]);
    const f = v => { const a = Math.abs(v); return a >= 1e6 ? `${+(v / 1e6).toPrecision(3)}M` : a >= 1e4 ? `${+(v / 1e3).toPrecision(3)}k` : `${+(+v).toPrecision(3)}`; };
    const levels = cuts.length ? [`≤ ${f(cuts[0])}`, ...cuts.slice(1).map((c, i) => `${f(cuts[i])}–${f(c)}`), `> ${f(cuts[cuts.length - 1])}`] : [`${f(xs[0])}`];
    const bin = x => { let b = 0; while (b < cuts.length && x > cuts[b]) b++; return b; };
    if (hasMissing) levels.push('missing');
    return { levels, index: values.map(v => miss(v) ? levels.length - 1 : bin(Number(v))), numeric: true };
  }
  const key = v => miss(v) ? 'missing' : String(v).trim();
  const count = new Map(); for (const v of values) count.set(key(v), (count.get(key(v)) || 0) + 1);
  let lv = [...count.keys()].filter(k => k !== 'missing');
  lv.sort(isNum ? (a, b) => Number(a) - Number(b) : (a, b) => a.localeCompare(b, undefined, { numeric: true }));
  let other = null;
  if (lv.length + (count.has('missing') ? 1 : 0) > maxLevels) {
    const top = new Set([...lv].sort((a, b) => count.get(b) - count.get(a)).slice(0, maxLevels - 1 - (count.has('missing') ? 1 : 0)));
    other = `other (${lv.length - top.size} levels)`; lv = lv.filter(l => top.has(l));
  }
  const levels = [...lv, ...(other ? [other] : []), ...(count.has('missing') ? ['missing'] : [])];
  const at = new Map(levels.map((l, i) => [l, i]));
  return { levels, index: values.map(v => at.get(key(v)) ?? at.get(other)), numeric: false, distinct: count.size };
}
