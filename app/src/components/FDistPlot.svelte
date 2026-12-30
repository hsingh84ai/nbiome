<script>
  // Simulation analogue of G*Power's "central and noncentral distributions" plot: the pseudo-F distribution
  // under H0 (permutation null, pooled over replicates) and under H1 (the simulated datasets), the critical
  // value, alpha (H0 area right of it) and beta (H1 area left of it).
  let { nullF = [], altF = [], crit = NaN, alpha = 0.05, power = NaN, df = null, dfr = null } = $props();
  let width = $state(560);
  // legend: two columns when there is room, otherwise one (phones); the plot starts below it
  const legCols = $derived(width - 32 < 420 ? 1 : 2);
  const m = $derived({ l: 16, r: 16, t: 18 + Math.ceil(4 / legCols) * 16, b: 42 });
  const height = $derived(Math.max(240, Math.min(314, width * 0.46 + 24)) + (legCols === 1 ? 32 : 0));
  const q = (a, p) => { const s = [...a].sort((x, y) => x - y); return s[Math.min(s.length - 1, Math.floor(p * s.length))]; };
  const fin = a => a.filter(Number.isFinite);   // an infinite pseudo-F (zero within-group variation) is left out
  const xmax = $derived(Math.max(q(fin(altF), 0.98) || 1, q(fin(nullF), 0.995) || 1, Number.isFinite(crit) ? crit * 1.3 : 0) * 1.05);
  // Gaussian kernel density on a grid (Silverman bandwidth), reflected at 0 so no mass leaks below F = 0
  function kde(v, grid) {
    v = fin(v);
    if (v.length < 2) return grid.map(() => 0);
    const n = v.length, mu = v.reduce((a, b) => a + b, 0) / n, sd = Math.sqrt(v.reduce((a, b) => a + (b - mu) ** 2, 0) / (n - 1)) || 1;
    const iqr = q(v, 0.75) - q(v, 0.25), h = 0.9 * Math.min(sd, iqr / 1.34 || sd) * n ** -0.2 || 0.1;
    return grid.map(x => { let s = 0; for (const y of v) { const z = (x - y) / h, z2 = (x + y) / h; s += Math.exp(-0.5 * z * z) + Math.exp(-0.5 * z2 * z2); } return s / (n * h * Math.sqrt(2 * Math.PI)); });
  }
  const grid = $derived(Array.from({ length: 161 }, (_, i) => i / 160 * xmax));
  const d0 = $derived(kde(nullF, grid)), d1 = $derived(kde(altF, grid));
  const ymax = $derived(Math.max(...d0, ...d1, 1e-9) * 1.08);
  const sx = x => m.l + x / xmax * (width - m.l - m.r);
  const sy = y => m.t + (1 - y / ymax) * (height - m.t - m.b);
  const line = d => grid.map((x, i) => `${i ? 'L' : 'M'}${sx(x).toFixed(1)},${sy(d[i]).toFixed(1)}`).join('');
  const area = (d, from, to) => {
    const idx = grid.map((x, i) => i).filter(i => grid[i] >= from && grid[i] <= to); if (idx.length < 2) return '';
    return `M${sx(grid[idx[0]]).toFixed(1)},${sy(0)}` + idx.map(i => `L${sx(grid[i]).toFixed(1)},${sy(d[i]).toFixed(1)}`).join('') + `L${sx(grid[idx[idx.length - 1]]).toFixed(1)},${sy(0)}Z`;
  };
  const ticks = $derived.by(() => { const base = 10 ** Math.floor(Math.log10(xmax / 8)), step = [1, 2, 2.5, 5, 10].map(x => x * base).find(s => xmax / s <= 8); const o = []; for (let v = 0; v <= xmax + 1e-9; v += step) o.push(+v.toFixed(6)); return o; });
  // hover: the share of H0 (permutation) and H1 (simulated) pseudo-F values above the cursor
  let hx = $state(null);
  const share = (a, x) => { const f = fin(a); return f.length ? f.filter(v => v >= x).length / f.length : NaN; };
  function hover(e) {
    const r = e.currentTarget.getBoundingClientRect(), x = Math.max(0, Math.min(xmax, (e.clientX - r.left) / r.width * xmax));
    hx = x;
    e.currentTarget.setAttribute('data-tip', `pseudo-F = ${x.toFixed(2)}\nH0: ${(share(nullF, x) * 100).toFixed(1)}% of permutation F above\nH1: ${(share(altF, x) * 100).toFixed(1)}% of simulated F above`);
  }
  const keys = $derived([['line', 'var(--safranin)', 'H0: no difference (permutations)'], ['line', 'var(--violet)', 'H1: simulated datasets'], ['box', 'var(--safranin)', `α = ${alpha}`, 0.35], ['box', 'var(--violet)', `β ≈ ${Number.isFinite(power) ? (1 - power).toFixed(2) : '–'}`, 0.25]]);
</script>

<div class="plotwrap" bind:clientWidth={width}>
  <svg class="plot" {width} {height} role="img" aria-label="Pseudo-F distributions under the null and under the simulated effect">
    {#each keys as [kind, col, text, op], i}
      <g transform={`translate(${m.l + (i % legCols) * Math.max(200, (width - m.l) / 2)} ${6 + Math.floor(i / legCols) * 16})`}>
        {#if kind === 'line'}<line x1="0" x2="14" y1="5" y2="5" stroke={col} stroke-width="2.5" />{:else}<rect width="14" height="10" rx="2" fill={col} fill-opacity={op} />{/if}
        <text class="leg" x="20" y="9.5">{text}</text>
      </g>
    {/each}
    <line class="axis-line" x1={m.l} x2={width - m.r} y1={sy(0)} y2={sy(0)} />
    {#each ticks as v}<text class="tick" x={sx(v)} y={height - m.b + 16} text-anchor="middle">{v}</text>{/each}
    <text class="axis" x={(m.l + width - m.r) / 2} y={height - 6} text-anchor="middle">Pseudo-F{df ? ` (df ${df}, ${dfr})` : ''}</text>
    {#if Number.isFinite(crit)}
      <path d={area(d1, 0, crit)} class="beta" />
      <path d={area(d0, crit, xmax)} class="alpha" />
    {/if}
    <path d={line(d0)} class="h0" />
    <path d={line(d1)} class="h1" />
    {#if Number.isFinite(crit)}
      <line class="crit" x1={sx(crit)} x2={sx(crit)} y1={m.t - 8} y2={sy(0)} />
      <text class="crit-label" x={sx(crit) + 5} y={m.t - 12}>critical F = {crit.toFixed(2)}</text>
    {/if}
    {#if hx != null}<line class="hover-only cursor" x1={sx(hx)} x2={sx(hx)} y1={m.t} y2={sy(0)} />{/if}
    <!-- svelte-ignore a11y_no_static_element_interactions -->
    <rect x={m.l} y={m.t} width={Math.max(0, width - m.l - m.r)} height={Math.max(0, sy(0) - m.t)} fill="transparent" data-tip="Move along the plot to read off values" onpointermove={hover} onpointerleave={() => hx = null} />
  </svg>
</div>

<style>
  .plotwrap { width: 100%; }
  svg { display: block; overflow: visible; }
  .axis-line { stroke: var(--rule); }
  .tick { font-size: 12px; fill: var(--muted); font-variant-numeric: tabular-nums; }
  .axis { font-size: 13px; fill: var(--ink-2); }
  .h0 { fill: none; stroke: var(--safranin); stroke-width: 2; }
  .h1 { fill: none; stroke: var(--violet); stroke-width: 2; }
  .alpha { fill: var(--safranin); opacity: 0.25; }
  .beta { fill: var(--violet); opacity: 0.16; }
  .crit { stroke: var(--ink); stroke-width: 1.2; stroke-dasharray: 4 3; }
  .crit-label { font-size: 12px; fill: var(--ink); }
  .leg { font-size: 12px; fill: var(--ink-2); }
  .cursor { stroke: var(--muted); stroke-width: 1; stroke-dasharray: 2 2; }
</style>
