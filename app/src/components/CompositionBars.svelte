<script>
  // Mean relative abundance per group: top taxa plus "Other", as 100% stacked bars (SVG, so it can be exported).
  let { groups = [], taxa = [] } = $props();   // groups: [{ label, shares: Float64Array }]
  // taxa colours tuned to sit with the violet / safranin / agar identity, and distinct from the group colours
  const PALETTE = ['#3f7fc2', '#c98a2e', '#c2456e', '#3f9a85', '#d9b04a', '#8a6fc4', '#8c6a4f', '#e59bb2'];
  const col = i => i < PALETTE.length ? PALETTE[i] : '#c9d3ce';
  let width = $state(600);
  const lab = $derived(Math.min(150, Math.max(80, width * 0.2))), barH = 22, gap = 9;
  const keyCols = $derived(Math.max(1, Math.floor(width / 190)));
  const keyRows = $derived(Math.ceil(taxa.length / keyCols));
  const height = $derived(groups.length * (barH + gap) + 14 + keyRows * 18);
  const bw = $derived(Math.max(10, width - lab - 8));
  const cum = s => { let a = 0; return Array.from(s, v => { const o = a; a += v; return o; }); };
</script>

<div class="wrap" bind:clientWidth={width}>
  <svg class="plot" {width} {height} role="img" aria-label="Mean relative abundance per group">
    {#each groups as g, gi}
      {@const y = gi * (barH + gap)}
      {@const st = cum(g.shares)}
      <text class="label" x={lab - 10} y={y + barH / 2} dy="0.32em" text-anchor="end">{g.label.length > 20 ? g.label.slice(0, 19) + '…' : g.label}</text>
      <rect x={lab} y={y} width={bw} height={barH} fill="var(--agar)" rx="3" />
      {#each g.shares as s, i}
        {#if s > 0}<rect x={lab + st[i] * bw} y={y} width={Math.max(0.5, s * bw)} height={barH} fill={col(i)} data-tip={`${g.label}\n${taxa[i]}: ${(s * 100).toFixed(1)}%`} />{/if}
      {/each}
    {/each}
    {#each taxa as t, i}
      {@const kx = (i % keyCols) * (width / keyCols)}
      {@const ky = groups.length * (barH + gap) + 14 + Math.floor(i / keyCols) * 18}
      <rect x={kx} y={ky - 9} width="9" height="9" rx="2" fill={col(i)} />
      <text class="key" x={kx + 14} y={ky} data-tip={t}>{t.length > 26 ? t.slice(0, 25) + '…' : t}</text>
    {/each}
  </svg>
</div>

<style>
  .wrap { width: 100%; }
  svg { display: block; }
  .label { font-size: 12.5px; fill: var(--ink-2); }
  .key { font-size: 11.5px; fill: var(--ink-2); }
</style>
