<script>
  // Per-taxon detection rate (when spiked) against the taxon's mean relative abundance in the reference group.
  let { perTaxon, color = 'var(--g1)' } = $props();   // { taxa, meanRel, hits, times, n }
  let width = $state(560);
  const height = $derived(Math.max(240, Math.min(320, width * 0.5)));
  const m = { l: 52, r: 16, t: 12, b: 46 };
  // taxa absent from the reference group sit at half the smallest positive mean, not at an arbitrary 1e-7
  const floorRel = $derived.by(() => { let m = Infinity; for (const v of perTaxon.meanRel) if (v > 0 && v < m) m = v; return Number.isFinite(m) ? m / 2 : 1e-6; });
  const pts = $derived(perTaxon.taxa.map((name, t) => ({ name, x: Math.log10(Math.max(perTaxon.meanRel[t], floorRel)), y: perTaxon.times[t] ? perTaxon.hits[t] / perTaxon.times[t] : null, k: perTaxon.times[t] }))
    .filter(p => p.y != null));
  const x0 = $derived(pts.length ? Math.floor(Math.min(...pts.map(p => p.x))) : -5);
  const x1 = $derived(pts.length ? Math.ceil(Math.max(...pts.map(p => p.x))) : 0);
  const sx = x => m.l + (x - x0) / Math.max(1, x1 - x0) * (width - m.l - m.r);
  const sy = y => m.t + (1 - y) * (height - m.t - m.b);
  const ticks = $derived(Array.from({ length: x1 - x0 + 1 }, (_, i) => x0 + i));
  const fmt = e => `${+(10 ** e * 100).toPrecision(1)}%`;
  // mean detection within each decade of abundance
  const bins = $derived(ticks.slice(0, -1).map(e => { const b = pts.filter(p => p.x >= e && p.x < e + 1); return b.length >= 2 ? { x: e + 0.5, y: b.reduce((a, p) => a + p.y, 0) / b.length, k: b.length } : null; }).filter(Boolean));
</script>

<div class="plotwrap" bind:clientWidth={width}>
  <svg class="plot" {width} {height} role="img" aria-label="Detection rate per spiked taxon by mean relative abundance">
    {#each [0, 0.25, 0.5, 0.75, 1] as y}
      <line class="grid" x1={m.l} x2={width - m.r} y1={sy(y)} y2={sy(y)} />
      <text class="tick" x={m.l - 8} y={sy(y)} dy="0.32em" text-anchor="end">{Math.round(y * 100)}%</text>
    {/each}
    {#each ticks as e}<text class="tick" x={sx(e)} y={height - m.b + 18} text-anchor="middle">{fmt(e)}</text>{/each}
    <text class="axis" x={(m.l + width - m.r) / 2} y={height - 6} text-anchor="middle">Mean relative abundance in the reference group (log scale)</text>
    <text class="axis" transform={`translate(13 ${(m.t + height - m.b) / 2}) rotate(-90)`} text-anchor="middle">Detected when spiked</text>
    {#each pts as p}
      <circle cx={sx(p.x)} cy={sy(p.y)} r="3.2" fill={color} fill-opacity="0.35" stroke={color} stroke-opacity="0.7" stroke-width="1"
        data-tip={`${p.name}\nmean ${fmt(p.x)} in the reference group\ndetected in ${Math.round(p.y * p.k)} of ${p.k} datasets where it was changed`} />
    {/each}
    {#if bins.length > 1}
      <path d={bins.map((b, i) => `${i ? 'L' : 'M'}${sx(b.x).toFixed(1)},${sy(b.y).toFixed(1)}`).join('')} fill="none" stroke="var(--ink)" stroke-width="2" />
      {#each bins as b}<circle cx={sx(b.x)} cy={sy(b.y)} r="3.5" fill="var(--ink)" data-tip={`${b.k} taxa between ${fmt(b.x - 0.5)} and ${fmt(b.x + 0.5)}\nmean detection ${(b.y * 100).toFixed(0)}%`} />{/each}
    {/if}
  </svg>
</div>

<style>
  .plotwrap { width: 100%; }
  svg { display: block; overflow: visible; }
  .grid { stroke: var(--rule); stroke-width: 1; }
  .tick { font-size: 12px; fill: var(--muted); font-variant-numeric: tabular-nums; }
  .axis { font-size: 13px; fill: var(--ink-2); }
</style>
