// Readers for standard microbiome data formats. Every reader returns plain pieces that
// assembleDataset() combines into the app's dataset shape:
//   { label, taxa, samples, counts (samples x taxa Int32Array rows), meta, taxonomy?, tree? }
//
// Feature tables: BIOM 1.0 (JSON), BIOM 2.x (HDF5), QIIME 2 .qza (FeatureTable[Frequency]),
//   mothur .shared, CSV/TSV (either orientation, optional taxonomy column), phyloseq .rds (via webR).
// Sample metadata: CSV/TSV, QIIME 2 metadata (#q2:types row), mothur .design; BIOM sample metadata.
// Taxonomy: QIIME 2 taxonomy TSV / taxonomy.qza, BIOM observation metadata, table taxonomy column.
// Tree: Newick (.nwk/.tre/.tree) or rooted-tree.qza.

export const RANKS = ['Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species'];
const td = new TextDecoder();

// ---------- generic delimited text ----------
function rowsOf(text) {
  const lines = text.replace(/\r/g, '').split('\n');
  const out = []; let header = null;
  for (const l of lines) {
    if (!l.trim()) continue;
    if (l.startsWith('#')) {
      // A leading '#' header (e.g. "#OTU ID", "#SampleID") is the header; other comment lines are skipped.
      if (!header && /^#\s*(OTU|Feature|Sample|ASV|Taxon|Name|ID)/i.test(l) && !/^#q2:/i.test(l)) { header = l.replace(/^#\s*/, ''); out.push(header); }
      continue;
    }
    if (!header) header = l;
    out.push(l);
  }
  if (!out.length) throw new Error('The file is empty.');
  const first = out[0], sep = (first.match(/\t/g) || []).length >= (first.match(/,/g) || []).length ? '\t' : ',';
  return out.map(l => splitLine(l, sep));
}
function splitLine(line, sep) {
  if (sep === '\t' || !line.includes('"')) return line.split(sep).map(s => s.trim());
  const out = []; let cur = '', q = false;
  for (let i = 0; i < line.length; i++) {
    const c = line[i];
    if (q) { if (c === '"' && line[i + 1] === '"') { cur += '"'; i++; } else if (c === '"') q = false; else cur += c; }
    else if (c === '"') q = true; else if (c === sep) { out.push(cur.trim()); cur = ''; } else cur += c;
  }
  out.push(cur.trim()); return out;
}
// Read counts must be non-negative integers. Fractions mean relative abundances or normalised values (e.g. a
// MetaPhlAn table), which would otherwise round to 0/1 "counts" and be removed later without explanation.
const toCount = v => {
  const x = Number(v); if (!Number.isFinite(x) || x < 0) throw new Error(`"${v}" is not a non-negative count.`);
  if (Math.abs(x - Math.round(x)) > 1e-6) throw new Error(`"${v}" is not a whole number. This looks like relative abundance or normalised data; Nbiome needs raw read counts (e.g. the feature table before normalisation).`);
  return Math.round(x);
};

const isMissingValue = v => v == null || v === '' || /^(na|nan|none|null|missing|unknown|not applicable|not provided)$/i.test(String(v).trim());

// Split a lineage string ("k__Bacteria; p__Firmicutes; ..." or "Bacteria;Firmicutes;...") into ranks.
export function splitLineage(s) {
  return String(s ?? '').split(/;\s*/).map(x => x.trim().replace(/^[a-z]__/, '').replace(/^D_\d+__/, '')).slice(0, 7);
}

// ---------- feature tables ----------
// Table: features x samples (header = sample IDs) or samples x features. Orientation is decided later
// against metadata; here we keep both possibilities.
function readTable(text) {
  const R = rowsOf(text), head = R[0].slice(1), body = R.slice(1);
  let taxCol = head.findIndex(h => /^(taxonomy|taxon|lineage)$/i.test(h));
  const valueCols = head.map((h, j) => j).filter(j => j !== taxCol);
  return {
    kind: 'table',
    rowIds: body.map(r => r[0]), colIds: valueCols.map(j => head[j]),
    values: body.map(r => valueCols.map(j => r[j + 1] ?? '0')),
    lineage: taxCol >= 0 ? body.map(r => r[taxCol + 1]) : null,
  };
}
function readShared(text) {
  const R = rowsOf(text), head = R[0];
  const gi = head.findIndex(h => /^group$/i.test(h)), ni = head.findIndex(h => /^numotus$/i.test(h));
  const otuCols = head.map((h, j) => j).filter(j => j !== gi && j !== ni && !/^label$/i.test(head[j]));
  const label0 = R[1][head.findIndex(h => /^label$/i.test(h))];
  const body = R.slice(1).filter(r => r[head.findIndex(h => /^label$/i.test(h))] === label0);   // first distance label only
  return { taxa: otuCols.map(j => head[j]), samples: body.map(r => r[gi]), counts: body.map(r => Int32Array.from(otuCols, j => toCount(r[j]))) };
}
function readBiomJson(text) {
  const b = JSON.parse(text);
  if (!b.shape || !b.rows || !b.columns) throw new Error('This JSON file is not a BIOM table.');
  const [nO, nS] = b.shape, counts = Array.from({ length: nS }, () => new Int32Array(nO));
  if (b.matrix_type === 'sparse') for (const [i, j, v] of b.data) counts[j][i] = toCount(v);
  else b.data.forEach((row, i) => row.forEach((v, j) => { counts[j][i] = toCount(v); }));
  const taxonomy = b.rows.some(r => r.metadata?.taxonomy) ? b.rows.map(r => { const t = r.metadata?.taxonomy; return Array.isArray(t) ? t.map(x => String(x).replace(/^[a-z]__/, '')) : splitLineage(t); }) : null;
  const meta = {};
  if (b.columns.some(c => c.metadata)) for (const k of Object.keys(b.columns.find(c => c.metadata)?.metadata || {})) meta[k] = b.columns.map(c => String(c.metadata?.[k] ?? ''));
  return { taxa: b.rows.map(r => r.id), samples: b.columns.map(c => c.id), counts, taxonomy, meta };
}
async function readBiomHdf5(bytes) {
  const { default: h5wasm } = await import('h5wasm');
  const Module = await h5wasm.ready;
  const path = `/upload-${Math.random().toString(36).slice(2)}.biom`;
  Module.FS.writeFile(path, bytes);
  const f = new h5wasm.File(path, 'r');
  try {
    const shape = f.attrs['shape']?.value; if (!shape) throw new Error('This HDF5 file is not a BIOM table.');
    const [nO, nS] = Array.from(shape, Number);
    const taxa = Array.from(f.get('observation/ids').value), samples = Array.from(f.get('sample/ids').value);
    const data = f.get('observation/matrix/data').value, ind = f.get('observation/matrix/indices').value, ptr = f.get('observation/matrix/indptr').value;
    const counts = Array.from({ length: nS }, () => new Int32Array(nO));
    for (let i = 0; i < nO; i++) for (let k = Number(ptr[i]); k < Number(ptr[i + 1]); k++) counts[Number(ind[k])][i] = toCount(data[k]);
    let taxonomy = null;
    const t = f.get('observation/metadata/taxonomy');
    if (t) {
      const v = Array.from(t.value), w = t.shape.length > 1 ? Number(t.shape[1]) : 1;
      taxonomy = taxa.map((_, i) => w > 1 ? v.slice(i * w, i * w + w).map(x => String(x).replace(/^[a-z]__/, '')) : splitLineage(v[i]));
    }
    return { taxa, samples, counts, taxonomy, meta: {} };
  } finally { f.close(); Module.FS.unlink(path); }
}
async function readQza(bytes) {
  const { unzipSync } = await import('fflate');
  const files = unzipSync(bytes);
  const names = Object.keys(files), find = re => names.find(n => re.test(n));
  const meta = find(/\/metadata\.yaml$/), type = meta ? (td.decode(files[meta]).match(/type:\s*(.+)/) || [])[1]?.trim() : '';
  const biom = find(/\/data\/.*\.biom$/), tax = find(/\/data\/taxonomy\.tsv$/), tree = find(/\/data\/tree\.nwk$/);
  if (biom) return { role: 'table', format: `QIIME 2 artifact (${type})`, ...(await readBiomHdf5(files[biom])) };
  if (tax) return { role: 'taxonomy', format: `QIIME 2 artifact (${type})`, ...readTaxonomy(td.decode(files[tax])) };
  if (tree) return { role: 'tree', format: `QIIME 2 artifact (${type})`, tree: td.decode(files[tree]).trim() };
  throw new Error(`This QIIME 2 artifact (${type || 'unknown type'}) is not a feature table, taxonomy or tree.`);
}
function readTaxonomy(text) {
  const R = rowsOf(text), head = R[0];
  const ti = head.findIndex(h => /^(taxon|taxonomy|lineage)$/i.test(h));
  if (ti >= 0) return { ids: R.slice(1).map(r => r[0]), taxonomy: R.slice(1).map(r => splitLineage(r[ti])) };
  // rank columns (e.g. Kingdom, Phylum, ...)
  const rankCols = head.map((h, j) => j).filter(j => RANKS.some(r => r.toLowerCase() === head[j].toLowerCase()));
  if (rankCols.length) return { ids: R.slice(1).map(r => r[0]), taxonomy: R.slice(1).map(r => rankCols.map(j => r[j] || '')) };
  throw new Error('No taxonomy column found (expected "Taxon" or rank columns such as Phylum, Genus).');
}
function readMetadata(text) {
  const R = rowsOf(text), head = R[0];
  const ids = R.slice(1).map(r => r[0]), meta = {};
  head.slice(1).forEach((col, k) => { meta[col] = R.slice(1).map(r => r[k + 1] ?? ''); });
  return { ids, meta, columns: head.slice(1) };
}

// ---------- phyloseq .rds via webR (lazy; downloads phyloseq on first use) ----------
async function readPhyloseqRds(bytes, onStatus) {
  onStatus?.('Starting R to read the phyloseq object (first use downloads about 30 MB)');
  const { loadWebR, webrOptions, reposR, WEBKIT_NO_R } = await import('./webr-config.js');
  if (WEBKIT_NO_R) throw new Error('phyloseq .rds files are read with R in the browser, which gave corrupted results in WebKit (the engine of Safari) in our tests. Open the file in Chrome, Edge or Firefox, or export the table as BIOM or text (e.g. phyloseq::otu_table) and upload that.');
  const WebR = await loadWebR();
  const w = new WebR(webrOptions()); await w.init();
  try {
    await w.evalRVoid(`webr::install("phyloseq", repos = ${reposR()}, quiet = TRUE)`);
    await w.FS.writeFile('/up.rds', bytes);
    onStatus?.('Reading the phyloseq object');
    const r = await w.evalR(`suppressPackageStartupMessages(library(phyloseq)); ps <- readRDS("/up.rds")
      if (!inherits(ps, "phyloseq")) stop("The .rds file does not contain a phyloseq object.")
      o <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) o <- t(o); storage.mode(o) <- "double"
      md <- if (!is.null(access(ps, "sam_data"))) data.frame(sample_data(ps), check.names = FALSE) else NULL
      tx <- if (!is.null(access(ps, "tax_table"))) { t <- as(tax_table(ps), "matrix"); t[is.na(t)] <- ""; t } else NULL
      tr <- if (!is.null(access(ps, "phy_tree"))) ape::write.tree(phy_tree(ps)) else ""
      jsonlite::toJSON(list(samples = rownames(o), taxa = colnames(o), counts = unname(split(round(o), row(o))),
        meta = if (is.null(md)) NULL else lapply(md, as.character), ranks = colnames(tx),
        tax = if (is.null(tx)) NULL else unname(split(tx[colnames(o), , drop = FALSE], row(tx))), tree = tr), auto_unbox = TRUE)`);
    const j = JSON.parse((await r.toJs()).values[0]);
    return { taxa: j.taxa, samples: j.samples, counts: j.counts.map(c => Int32Array.from(c)), meta: j.meta || {},
      taxonomy: j.tax || null, ranks: j.ranks || null, tree: j.tree || null };
  } finally { w.close(); }
}

// ---------- detection ----------
const isZip = b => b[0] === 0x50 && b[1] === 0x4b;
const isHdf5 = b => b[0] === 0x89 && b[1] === 0x48 && b[2] === 0x44 && b[3] === 0x46;
const isRds = b => (b[0] === 0x1f && b[1] === 0x8b) || (b[0] === 0x58 && b[1] === 0x0a);   // gzip or raw XDR

// Read one file, guess its role. Returns { name, role, format, ...data }.
export async function readFile(file, onStatus) {
  const bytes = new Uint8Array(await file.arrayBuffer()), name = file.name, lower = name.toLowerCase();
  if (isZip(bytes)) return { name, ...(await readQza(bytes)) };
  if (isHdf5(bytes)) return { name, role: 'table', format: 'BIOM 2 (HDF5)', ...(await readBiomHdf5(bytes)) };
  if (lower.endsWith('.rds') || isRds(bytes)) return { name, role: 'phyloseq', format: 'phyloseq object (.rds)', ...(await readPhyloseqRds(bytes, onStatus)) };
  const text = td.decode(bytes), head = text.slice(0, 2000).trimStart();
  if (/\.(nwk|newick|tre|tree)$/.test(lower) || (head.startsWith('(') && text.trim().endsWith(';'))) return { name, role: 'tree', format: 'Newick tree', tree: text.trim() };
  if (head.startsWith('{')) return { name, role: 'table', format: 'BIOM 1 (JSON)', ...readBiomJson(text) };
  const firstLine = head.split('\n').find(l => !/^#(?!\s*(OTU|Feature|Sample|ASV))/i.test(l)) || '';
  if (/^label\tGroup\tnumOtus/i.test(firstLine) || lower.endsWith('.shared')) return { name, role: 'table', format: 'mothur shared', ...readShared(text) };
  if (/(^|\t|,)(taxon|taxonomy)(\t|,)/i.test(firstLine) && /^(feature[ _]id|#?otu[ _]?id|id)/i.test(firstLine) && !/\t\d+\t/.test(head.split('\n')[1] || '')) {
    try { return { name, role: 'taxonomy', format: 'Taxonomy table', ...readTaxonomy(text) }; } catch {}
  }
  if (lower.endsWith('.design') || /^(sample[-_ ]?id|#?sampleid|id|group|sample)\b/i.test(firstLine.replace(/^#/, '')) && !/\t\d+(\t\d+){3,}/.test(text.split('\n')[2] || '')) {
    const m = readMetadata(text);
    // metadata has mostly non-numeric columns or few columns; a count table is mostly integers
    const numericShare = m.columns.length ? m.columns.filter(c => m.meta[c].every(v => /^\d+$/.test(v))).length / m.columns.length : 0;
    if (numericShare < 0.8 || m.columns.length < 4) return { name, role: 'metadata', format: lower.endsWith('.design') ? 'mothur design' : 'Sample metadata', ...m };
  }
  const t = readTable(text);
  return { name, role: 'table', format: `Count table (${text.includes('\t') ? 'TSV' : 'CSV'})`, ...t };
}

// ---------- assemble ----------
export function assembleDataset(parts) {
  const ps = parts.find(p => p.role === 'phyloseq'), tableP = ps || parts.find(p => p.role === 'table');
  if (!tableP) throw new Error('Add a feature table (BIOM, QIIME 2 .qza, mothur .shared, CSV/TSV) or a phyloseq .rds file.');
  const metaP = parts.find(p => p.role === 'metadata'), taxP = parts.find(p => p.role === 'taxonomy'), treeP = parts.find(p => p.role === 'tree');
  let taxa, samples, counts, lineage = null, taxonomy = tableP.taxonomy || null;
  let meta = { ...(tableP.meta || {}) }, metaIds = tableP.samples;
  if (metaP) { meta = metaP.meta; metaIds = metaP.ids; }
  if (tableP.kind === 'table') {
    // decide orientation: samples are whichever axis matches the metadata IDs (or columns if no metadata)
    const idx = new Set(metaIds || []);
    const hitCols = tableP.colIds.filter(h => idx.has(h)).length, hitRows = tableP.rowIds.filter(h => idx.has(h)).length;
    if (metaP && !hitCols && !hitRows) throw new Error('No sample IDs in the feature table match the first column of the metadata file.');
    const samplesInColumns = metaP ? hitCols >= hitRows : true;
    if (samplesInColumns) {
      samples = tableP.colIds; taxa = tableP.rowIds;
      counts = samples.map((_, j) => Int32Array.from(tableP.values, r => toCount(r[j] ?? 0)));
      lineage = tableP.lineage;
    } else {
      samples = tableP.rowIds; taxa = tableP.colIds;
      counts = tableP.values.map(r => Int32Array.from(r, toCount));
    }
    if (lineage) taxonomy = lineage.map(splitLineage);
  } else { ({ taxa, samples, counts } = tableP); }
  if (taxP) { const m = new Map(taxP.ids.map((id, i) => [id, taxP.taxonomy[i]])); if (taxa.some(t => m.has(t))) taxonomy = taxa.map(t => m.get(t) || []); }
  // align metadata to samples; keep samples that have metadata
  const mIndex = new Map((metaIds || []).map((id, i) => [id, i]));
  const keepS = samples.map((s, i) => mIndex.has(s) ? i : -1).filter(i => i >= 0);
  if (!keepS.length) throw new Error('Add a sample metadata file: none of the samples have group information.');
  const outMeta = {};
  // keep every column with at least 2 values: subject IDs and numeric covariates have many levels; only the
  // "Compare by" list is limited to 2-30 groups
  let groupCols = 0;
  for (const [col, vals] of Object.entries(meta)) {
    const v = keepS.map(i => String(vals[mIndex.get(samples[i])] ?? ''));
    const lv = new Set(v.filter(x => !isMissingValue(x)));
    if (lv.size >= 2) outMeta[col] = v;
    if (lv.size >= 2 && lv.size <= 30) groupCols++;
  }
  if (!groupCols) throw new Error('The metadata has no column with 2 to 30 groups to compare.');
  // all samples at about 100 or 1 reads: proportions or percentages, not counts
  const tots = keepS.map(i => counts[i].reduce((a, b) => a + b, 0));
  if (tots.length && tots.every(t => t <= 101)) throw new Error('Every sample has at most 101 reads in total. This looks like relative abundance (percentages or proportions); Nbiome needs raw read counts.');
  const ranks = tableP.ranks || (taxonomy ? RANKS.slice(0, Math.max(...taxonomy.map(t => t.length))) : null);
  return {
    label: tableP.name, taxa, samples: keepS.map(i => samples[i]), counts: keepS.map(i => counts[i]), meta: outMeta,
    taxonomy: taxonomy ? { ranks, values: taxonomy.map(t => ranks.map((_, k) => t[k] ?? '')) } : null,
    tree: ps?.tree || treeP?.tree || null,
    droppedSamples: samples.length - keepS.length,
  };
}
