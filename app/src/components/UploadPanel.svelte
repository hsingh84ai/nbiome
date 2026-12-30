<script>
  import { readFile, assembleDataset } from '../lib/formats.js';
  let { onload } = $props();

  const ROLE = { table: 'Feature table', metadata: 'Sample metadata', taxonomy: 'Taxonomy', tree: 'Phylogenetic tree', phyloseq: 'phyloseq object' };
  const EXAMPLES = [
    { label: 'BIOM 2 (HDF5)', file: 'feature-table-v2.biom' },
    { label: 'BIOM 1 (JSON)', file: 'feature-table-v1.biom' },
    { label: 'QIIME 2 table', file: 'feature-table.qza' },
    { label: 'QIIME 2 taxonomy', file: 'taxonomy.qza' },
    { label: 'QIIME 2 tree', file: 'rooted-tree.qza' },
    { label: 'phyloseq .rds', file: 'phyloseq.rds' },
    { label: 'mothur .shared', file: 'example.shared' },
    { label: 'mothur .design', file: 'example.design' },
    { label: 'TSV with taxonomy', file: 'feature-table.tsv' },
    { label: 'CSV, samples as rows', file: 'counts-samples-as-rows.csv' },
    { label: 'Sample metadata', file: 'sample-metadata.tsv' },
    { label: 'Taxonomy TSV', file: 'taxonomy.tsv' },
    { label: 'Newick tree', file: 'tree.nwk' },
  ];

  let parts = $state([]), busy = $state(''), error = $state(''), dragging = $state(false), dropped = $state(0);
  let input;

  async function add(files) {
    error = '';
    const refused = [];
    for (const f of files) {
      busy = `Reading ${f.name}`;
      try {
        const p = await readFile(f, s => busy = s);
        parts = [...parts.filter(x => x.role !== p.role || p.role === 'unknown'), p];
      } catch (e) { refused.push(`${f.name}: ${e.message}`); }
    }
    busy = '';
    tryAssemble();
    // a file that could not be read stays on screen, whatever the other files gave (tryAssemble sets its own message)
    if (refused.length) error = [...refused, error].filter(Boolean).join(' ');
  }
  function remove(i) { parts = parts.filter((_, k) => k !== i); tryAssemble(); }
  function tryAssemble() {
    dropped = 0;
    if (!parts.some(p => p.role === 'table' || p.role === 'phyloseq')) return;
    try { const ds = assembleDataset(parts); dropped = ds.droppedSamples; onload(ds); error = ''; }
    catch (e) { error = e.message; }
  }
  const dims = p => p.role === 'table' || p.role === 'phyloseq' ? `${p.samples?.length ?? p.colIds?.length ?? '?'} × ${p.taxa?.length ?? p.rowIds?.length ?? '?'}`
    : p.role === 'metadata' ? `${p.ids.length} samples, ${p.columns.length} columns` : p.role === 'taxonomy' ? `${p.ids.length} taxa` : '';
</script>

<div class="upload">
  <button type="button" class="drop" class:dragging
    onclick={() => input.click()}
    ondragover={e => { e.preventDefault(); dragging = true; }} ondragleave={() => dragging = false}
    ondrop={e => { e.preventDefault(); dragging = false; add([...e.dataTransfer.files]); }}>
    <strong>Add files</strong>
    <span>Drop a feature table plus sample metadata, and optionally taxonomy and a tree. Files are read on this computer.</span>
  </button>
  <input bind:this={input} type="file" multiple hidden onchange={e => { add([...e.currentTarget.files]); e.currentTarget.value = ''; }} />

  {#if busy}<p class="note">{busy}…</p>{/if}
  {#if error}<p class="error" role="alert">{error}</p>{/if}
  {#if dropped}<p class="note" role="status">{dropped} {dropped > 1 ? 'samples in the feature table have' : 'sample in the feature table has'} no row in the metadata and {dropped > 1 ? 'were' : 'was'} left out.</p>{/if}

  {#if parts.length}
    <ul class="parts">
      {#each parts as p, i}
        <li>
          <span class="role">{ROLE[p.role]}</span>
          <span class="file">{p.name}<small>{p.format}{dims(p) ? `, ${dims(p)}` : ''}</small></span>
          <button type="button" class="x" aria-label={`Remove ${p.name}`} onclick={() => remove(i)}>×</button>
        </li>
      {/each}
    </ul>
  {/if}

  <details class="formats">
    <summary>Supported formats and example files</summary>
    <p>The examples are the Spain IBS study (286 samples). Download one, then add it above to see how it is read.</p>
    <ul class="examples">
      {#each EXAMPLES as ex}<li><a href={`examples/${ex.file}`} download>{ex.label}</a></li>{/each}
    </ul>
    <p class="note">Count tables can have taxa as rows or as columns; orientation is matched to the metadata IDs. QIIME 2 metadata (with a <code>#q2:types</code> row) and lineage strings such as <code>k__Bacteria; p__Firmicutes</code> are understood. Use a rooted tree for UniFrac. Reading a phyloseq .rds starts R in the browser and takes about a minute the first time.</p>
  </details>
</div>

<style>
  .drop { display: flex; flex-direction: column; gap: 4px; width: 100%; text-align: left; padding: 14px 16px; margin-top: 10px;
    border: 1.5px dashed var(--violet); border-radius: 8px; background: var(--panel); color: var(--ink-2); font: inherit; font-size: 0.88rem; cursor: pointer; }
  .drop strong { color: var(--violet); font-size: 1rem; }
  .drop.dragging { background: var(--violet-soft); }
  .parts { list-style: none; padding: 0; margin: 10px 0 0; display: flex; flex-direction: column; gap: 6px; }
  .parts li { display: grid; grid-template-columns: 7.5rem 1fr auto; gap: 8px; align-items: start; font-size: 0.86rem; padding: 6px 0; border-bottom: 1px solid var(--rule); }
  .role { color: var(--ink); font-weight: 600; }
  .file { overflow-wrap: anywhere; color: var(--ink-2); }
  .file small { display: block; color: var(--muted); }
  .x { background: none; border: 0; color: var(--muted); font-size: 1.1rem; padding: 0 4px; cursor: pointer; }
  .formats { margin-top: 10px; font-size: 0.86rem; color: var(--ink-2); }
  .formats p { margin: 8px 0; }
  .examples { list-style: none; padding: 0; margin: 0; display: grid; grid-template-columns: 1fr 1fr; gap: 4px 12px; }
  .examples a { color: var(--violet); }
  code { font-size: 0.82rem; background: var(--agar); padding: 0 3px; border-radius: 3px; }
</style>
