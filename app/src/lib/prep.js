// Pilot-data preprocessing, applied once before analysis: minimum sample depth, rarefaction,
// prevalence filter, aggregation to a taxonomic rank.
import { rng, rbinom } from './stats.js';

// Rarefy one sample to `depth` reads without replacement. Exact for depth totals up to 5M reads;
// beyond that, sequential binomial thinning (approximate) keeps memory bounded.
function rarefyRow(row, depth, rand) {
  let total = 0; for (const v of row) total += v;
  const out = new Int32Array(row.length);
  if (total <= 5e6) {
    const pool = new Int32Array(total); let k = 0;
    for (let t = 0; t < row.length; t++) for (let c = 0; c < row[t]; c++) pool[k++] = t;
    for (let i = 0; i < depth; i++) { const j = i + Math.floor(rand() * (total - i)); const x = pool[j]; pool[j] = pool[i]; pool[i] = x; out[x]++; }
  } else {
    let left = depth, rem = total;
    for (let t = 0; t < row.length && left > 0; t++) { if (!row[t]) continue; const x = rbinom(left, row[t] / rem, rand); out[t] = x; left -= x; rem -= row[t]; }
  }
  return out;
}

export function preprocess(ds, opt) {
  const log = [];
  let keep = ds.counts.map((r, i) => i);
  const depth = ds.counts.map(r => r.reduce((a, b) => a + b, 0));
  // an empty rarefying depth (null) would rarefy every sample to 0 reads: skip rarefying and say so
  if (opt.rarefy && !(opt.rarefyDepth >= 1)) { opt = { ...opt, rarefy: false }; log.push('rarefying skipped: enter a rarefying depth of at least 1'); }
  const minDepth = Math.max(opt.minDepth || 0, opt.rarefy ? opt.rarefyDepth : 0, 1);
  keep = keep.filter(i => depth[i] >= minDepth);
  if (keep.length < ds.counts.length) log.push(`${ds.counts.length - keep.length} samples with fewer than ${minDepth} reads removed`);
  let counts = keep.map(i => ds.counts[i]);
  if (opt.rarefy) {
    const rand = rng(opt.seed || 1);
    counts = counts.map(r => rarefyRow(r, opt.rarefyDepth, rand));
    log.push(`rarefied to ${opt.rarefyDepth} reads per sample`);
  }
  const meta = Object.fromEntries(Object.entries(ds.meta).map(([k, v]) => [k, keep.map(i => v[i])]));
  let taxa = ds.taxa, taxonomy = ds.taxonomy, tree = ds.tree;
  // aggregate to rank
  if (opt.rank && opt.rank !== 'feature' && taxonomy) {
    const r = taxonomy.ranks.indexOf(opt.rank);
    const labelOf = t => {
      const v = taxonomy.values[t];
      if (v[r] && !/^(unclassified|unknown|uncultured|NA)?$/i.test(v[r])) return v[r];
      for (let k = r - 1; k >= 0; k--) if (v[k] && !/^(unclassified|unknown|uncultured|NA)$/i.test(v[k])) return `Unclassified ${v[k]}`;
      return 'Unclassified';
    };
    const groups = new Map(); taxa.forEach((_, t) => { const l = labelOf(t); if (!groups.has(l)) groups.set(l, []); groups.get(l).push(t); });
    const names = [...groups.keys()], members = names.map(n => groups.get(n));
    counts = counts.map(row => Int32Array.from(members, m => m.reduce((s, t) => s + row[t], 0)));
    taxonomy = { ranks: taxonomy.ranks.slice(0, r + 1), values: members.map(m => taxonomy.values[m[0]].slice(0, r + 1)) };
    log.push(`${taxa.length} features aggregated to ${names.length} at ${opt.rank} level`);
    taxa = names; tree = null;
  }
  // prevalence filter (share of all retained samples)
  if (opt.minPrevalence > 0) {
    const n = counts.length, need = Math.ceil(opt.minPrevalence / 100 * n);
    const ok = taxa.map((_, t) => counts.reduce((s, r) => s + (r[t] > 0 ? 1 : 0), 0) >= need);
    const idx = ok.map((x, t) => x ? t : -1).filter(t => t >= 0);
    if (idx.length < taxa.length) log.push(`${taxa.length - idx.length} taxa present in fewer than ${opt.minPrevalence}% of samples removed`);
    counts = counts.map(r => Int32Array.from(idx, t => r[t]));
    taxa = idx.map(t => taxa[t]);
    if (taxonomy) taxonomy = { ranks: taxonomy.ranks, values: idx.map(t => taxonomy.values[t]) };
  }
  return { ...ds, samples: keep.map(i => ds.samples[i]), counts, meta, taxa, taxonomy, tree, prepLog: log };
}
