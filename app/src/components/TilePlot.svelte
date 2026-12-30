<script>
  // Counts in a grid (rows x columns), shaded by size; cells below `small` are outlined as a warning.
  let { rows = [], cols = [], counts = [], small = 5, rowTitle = '', colTitle = '', aria = 'Samples per cell' } = $props();   // counts[r][c]
  let width = $state(560);
  const lab = $derived(Math.min(140, Math.max(70, width * 0.18)));
  const top = 40, cell = $derived(Math.max(28, Math.min(70, (width - lab - 8) / Math.max(1, cols.length))));
  const height = $derived(top + rows.length * 30 + 8);
  const max = $derived(Math.max(1, ...counts.flat()));
  const cut = (s, n) => s.length > n ? s.slice(0, n - 1) + '…' : s;
</script>

<div class="wrap" bind:clientWidth={width}>
  <svg class="plot" width={lab + cols.length * cell + 8} {height} role="img" aria-label={aria}>
    {#if colTitle}<text class="title" x={lab} y="12">{colTitle}</text>{/if}
    {#each cols as c, j}<text class="col" x={lab + (j + 0.5) * cell} y={top - 8} text-anchor="middle" data-tip={String(c)}>{cut(String(c), Math.max(4, Math.floor(cell / 7)))}</text>{/each}
    {#each rows as r, i}
      <text class="row" x={lab - 8} y={top + i * 30 + 14} dy="0.32em" text-anchor="end">{cut(String(r), 18)}</text>
      {#each cols as c, j}
        {@const v = counts[i]?.[j] ?? 0}
        <rect x={lab + j * cell + 1} y={top + i * 30 + 1} width={cell - 2} height="28" rx="3" fill="var(--violet)" fill-opacity={v ? 0.12 + 0.6 * v / max : 0.03}
          stroke={v > 0 && v < small ? 'var(--safranin)' : 'none'} stroke-width="2" data-tip={`${rowTitle ? rowTitle + ' ' : ''}${r}, ${colTitle ? colTitle + ' ' : ''}${c}: ${v} sample${v === 1 ? '' : 's'}${v > 0 && v < small ? ` (fewer than ${small})` : ''}`} />
        <text class="val" x={lab + (j + 0.5) * cell} y={top + i * 30 + 15} dy="0.32em" text-anchor="middle" fill={v / max > 0.55 ? '#fff' : 'var(--ink)'}>{v}</text>
      {/each}
    {/each}
  </svg>
</div>

<style>
  .wrap { width: 100%; overflow-x: auto; }
  svg { display: block; }
  .title { font-size: 12px; fill: var(--ink-2); font-weight: 600; }
  .col, .row { font-size: 11.5px; fill: var(--ink-2); }
  .val { font-size: 12px; pointer-events: none; }
</style>
