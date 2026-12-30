<script>
  // Sample size needed to reach the target, one row per run (a priori runs): a dot at the first n reaching the
  // target, or an arrow past the largest n tested when it was not reached. The reference run is marked.
  import { niceTicks } from '../lib/plotkit.js';
  let { rows = [], target = 0.8, refId = null, xlabel = 'Samples per group needed' } = $props();   // rows: [{ id, label, color, n, max, reached }]
  let width = $state(600);
  const lab = $derived(Math.min(260, Math.max(120, width * 0.38)));
  const m = $derived({ l: lab, r: 30, t: 8, b: 40 });
  const height = $derived(m.t + rows.length * 28 + m.b);
  const hi = $derived(Math.max(10, ...rows.map(r => (r.reached ? r.n : r.max) * 1.12)));
  const sx = v => m.l + v / hi * (width - m.l - m.r);
  const ticks = $derived(niceTicks(0, hi, Math.max(3, Math.floor((width - lab) / 70))));
  const cut = s => s.length > 40 ? s.slice(0, 39) + '…' : s;
</script>

<div class="wrap" bind:clientWidth={width}>
  <svg class="plot" {width} {height} role="img" aria-label="Sample size needed by run">
    {#each ticks as t}
      <line class="grid" x1={sx(t)} x2={sx(t)} y1={m.t} y2={height - m.b} />
      <text class="tick" x={sx(t)} y={height - m.b + 15} text-anchor="middle">{t}</text>
    {/each}
    {#each rows as r, i}
      {@const y = m.t + i * 28 + 14}
      <text class="label" x={m.l - 10} y={y} dy="0.32em" text-anchor="end" font-weight={r.id === refId ? 600 : 400} data-tip={`Run ${r.id}: ${r.label}`}>{cut(`Run ${r.id}: ${r.label}`)}</text>
      <line x1={m.l} x2={sx(r.reached ? r.n : r.max)} y1={y} y2={y} stroke={r.color} stroke-opacity="0.35" stroke-width="2" />
      {#if r.reached}
        <circle cx={sx(r.n)} cy={y} r="6" fill={r.color} data-tip={`Run ${r.id}: ${r.label}\nreaches ${Math.round((r.target ?? target) * 100)}% at n = ${r.n}${r.id === refId ? '\n(reference: resampling)' : ''}`} />
        <text class="val" x={sx(r.n) + 10} y={y} dy="0.32em">{r.n}</text>
      {:else}
        <path d={`M${sx(r.max)},${y - 6} L${sx(r.max) + 10},${y} L${sx(r.max)},${y + 6} Z`} fill={r.color} data-tip={`Run ${r.id}: ${r.label}\nnot reached by n = ${r.max}`} />
        <text class="val" x={sx(r.max) + 14} y={y} dy="0.32em">&gt;{r.max}</text>
      {/if}
    {/each}
    <text class="axis" x={(m.l + width - m.r) / 2} y={height - 6} text-anchor="middle">{xlabel}</text>
  </svg>
</div>

<style>
  .wrap { width: 100%; }
  svg { display: block; overflow: visible; }
  .grid { stroke: var(--rule); opacity: 0.6; }
  .tick { font-size: 11px; fill: var(--muted); }
  .axis { font-size: 12.5px; fill: var(--ink-2); }
  .label { font-size: 12px; fill: var(--ink-2); }
  .val { font-size: 12px; fill: var(--ink); }
</style>
