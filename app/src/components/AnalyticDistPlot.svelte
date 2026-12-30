<script>
  // G*Power's "central and noncentral distributions" plot for a classical test: H0 and H1 densities (pmf bars for
  // discrete tests), critical value(s), alpha (H0 beyond the critical values) and beta (H1 inside them).
  import { distDensity, distRange } from '../lib/gpower/index.js';
  let { dist = null, alpha = NaN, power = NaN } = $props();
  let width = $state(560);
  const height = $derived(Math.max(240, Math.min(314, width * 0.46 + 24)));
  const m = { l: 16, r: 16, t: 50, b: 40 };
  const discrete = $derived(dist?.kind === 'binom');
  const range = $derived(dist ? distRange(dist) : [0, 1]);
  const grid = $derived.by(() => {
    if (!dist) return [];
    const [lo, hi] = range;
    if (discrete) { const a = Math.max(0, Math.floor(lo)), b = Math.ceil(hi); return Array.from({ length: b - a + 1 }, (_, i) => a + i); }
    // start just above 0 for χ² and F: with df = 1 the density is infinite at 0
    const a = (dist.kind === 'chi2' || dist.kind === 'F') && lo <= 0 ? (hi - lo) * 1e-3 : lo;
    return Array.from({ length: 241 }, (_, i) => a + (hi - a) * i / 240);
  });
  const d0 = $derived(grid.map(x => distDensity(dist, 'h0', x) || 0));
  const d1 = $derived(grid.map(x => distDensity(dist, 'h1', x) || 0));
  // height from the finite densities, capped so a spike near 0 (df = 1) does not flatten everything else; a loop,
  // not Math.max(...arr), which overflows the call stack for very long pmf vectors
  const ymax = $derived.by(() => {
    const v = [...d0, ...d1].filter(Number.isFinite).sort((a, b) => a - b);
    if (!v.length) return 1;
    const top = v[v.length - 1], q95 = v[Math.floor(0.95 * (v.length - 1))];
    return Math.max(1e-12, Math.min(top, 4 * q95 || top)) * 1.08;
  });
  const sx = x => m.l + (x - range[0]) / Math.max(1e-12, range[1] - range[0]) * (width - m.l - m.r);
  const sy = y => m.t + (1 - Math.min(Number.isFinite(y) ? y : ymax, ymax) / ymax) * (height - m.t - m.b);
  const crit = $derived((dist?.crit || []).filter(c => c != null && Number.isFinite(c)));
  const lo = $derived(dist?.crit?.[0] ?? null), hi = $derived(dist?.crit?.[1] ?? null);
  // rejection region: x <= lo or x >= hi (each bound may be absent for one-tailed tests)
  const reject = x => (lo != null && Number.isFinite(lo) && x <= lo) || (hi != null && Number.isFinite(hi) && x >= hi);
  const line = d => grid.map((x, i) => `${i ? 'L' : 'M'}${sx(x).toFixed(1)},${sy(d[i]).toFixed(1)}`).join('');
  function area(d, inRegion) {
    let path = '', open = false;
    grid.forEach((x, i) => {
      const inside = inRegion(x);
      if (inside && !open) { path += `M${sx(x).toFixed(1)},${sy(0)}L${sx(x).toFixed(1)},${sy(d[i]).toFixed(1)}`; open = true; }
      else if (inside) path += `L${sx(x).toFixed(1)},${sy(d[i]).toFixed(1)}`;
      if (open && (!inside || i === grid.length - 1)) { const xe = inside ? x : grid[i - 1]; path += `L${sx(xe).toFixed(1)},${sy(0)}Z`; open = false; }
    });
    return path;
  }
  const ticks = $derived.by(() => {
    // a "nice" step (1, 2, 2.5 or 5 × 10^k) giving at most 9 ticks, for any span
    const span = range[1] - range[0], base = 10 ** Math.floor(Math.log10(Math.max(span, 1e-9) / 9)); const step = [1, 2, 2.5, 5, 10].map(x => x * base).find(s => span / s <= 9);
    const o = []; for (let v = Math.ceil(range[0] / step) * step; v <= range[1] + 1e-9; v += step) o.push(+v.toFixed(6)); return o;
  });
  const label = { t: 't', F: 'F', chi2: 'χ²', z: 'z', binom: 'Number of successes', r: 'r' };
  // hover: densities at the cursor
  let hx = $state(null);
  function hover(e) {
    const r = e.currentTarget.getBoundingClientRect(), x = range[0] + Math.max(0, Math.min(1, (e.clientX - r.left) / r.width)) * (range[1] - range[0]);
    const xv = discrete ? Math.round(x) : x; hx = xv;
    const f0 = distDensity(dist, 'h0', xv) || 0, f1 = distDensity(dist, 'h1', xv) || 0, d = discrete ? 'P' : 'density';
    e.currentTarget.setAttribute('data-tip', `${label[dist.kind] || 'x'} = ${discrete ? xv : xv.toPrecision(4)}\nH0 ${d} ${f0.toPrecision(3)}\nH1 ${d} ${f1.toPrecision(3)}${reject(xv) ? '\nin the rejection region' : ''}`);
  }
  const keys = $derived([['line', 'var(--safranin)', 'H0'], ['line', 'var(--violet)', 'H1'], ['box', 'var(--safranin)', `α = ${Number.isFinite(alpha) ? (+alpha).toPrecision(3) : '–'}`, 0.35], ['box', 'var(--violet)', `β = ${Number.isFinite(power) ? (1 - power).toPrecision(3) : '–'}`, 0.25]]);
</script>

<div class="plotwrap" bind:clientWidth={width}>
  {#if dist}
    <svg class="plot" {width} {height} role="img" aria-label="Distributions of the test statistic under H0 and H1">
      {#each keys as [kind, col, text, op], i}
        <g transform={`translate(${m.l + i * Math.max(90, (width - m.l) / 4)} 8)`}>
          {#if kind === 'line'}<line x1="0" x2="14" y1="5" y2="5" stroke={col} stroke-width="2.5" />{:else}<rect width="14" height="10" rx="2" fill={col} fill-opacity={op} />{/if}
          <text class="leg" x="20" y="9.5">{text}</text>
        </g>
      {/each}
      <line class="axis-line" x1={m.l} x2={width - m.r} y1={sy(0)} y2={sy(0)} />
      {#each ticks as v}<text class="tick" x={sx(v)} y={height - m.b + 16} text-anchor="middle">{v}</text>{/each}
      <text class="axis" x={(m.l + width - m.r) / 2} y={height - 4} text-anchor="middle">{label[dist.kind] || dist.kind}</text>
      {#if discrete}
        {@const bw = Math.max(1, (width - m.l - m.r) / grid.length * 0.4)}
        {#each grid as x, i}
          <rect x={sx(x) - bw} y={sy(d0[i])} width={bw} height={sy(0) - sy(d0[i])} class={reject(x) ? 'alpha-bar' : 'h0-bar'} />
          <rect x={sx(x)} y={sy(d1[i])} width={bw} height={sy(0) - sy(d1[i])} class={reject(x) ? 'h1-bar' : 'beta-bar'} />
        {/each}
      {:else}
        <path d={area(d1, x => !reject(x))} class="beta" />
        <path d={area(d0, reject)} class="alpha" />
        <path d={line(d0)} class="h0" />
        <path d={line(d1)} class="h1" />
      {/if}
      {#each crit as c, i}
        <line class="crit" x1={sx(c)} x2={sx(c)} y1={m.t - 8} y2={sy(0)} />
        <text class="crit-label" x={sx(c) + (i === 0 && crit.length > 1 ? -5 : 5)} y={m.t - 12} text-anchor={i === 0 && crit.length > 1 ? 'end' : 'start'}>critical {label[dist.kind] || ''} = {(+c).toFixed(discrete ? 0 : 3)}</text>
      {/each}
      {#if hx != null}<line class="hover-only cursor" x1={sx(hx)} x2={sx(hx)} y1={m.t} y2={sy(0)} />{/if}
      <!-- svelte-ignore a11y_no_static_element_interactions -->
      <rect x={m.l} y={m.t} width={Math.max(0, width - m.l - m.r)} height={Math.max(0, sy(0) - m.t)} fill="transparent" data-tip="Move along the plot to read off values" onpointermove={hover} onpointerleave={() => hx = null} />
    </svg>
  {/if}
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
  .h0-bar { fill: var(--safranin); opacity: 0.45; } .alpha-bar { fill: var(--safranin); opacity: 0.9; }
  .h1-bar { fill: var(--violet); opacity: 0.9; } .beta-bar { fill: var(--violet); opacity: 0.35; }
  .crit { stroke: var(--ink); stroke-width: 1.2; stroke-dasharray: 4 3; }
  .crit-label { font-size: 12px; fill: var(--ink); }
  .leg { font-size: 12px; fill: var(--ink-2); }
  .cursor { stroke: var(--muted); stroke-width: 1; stroke-dasharray: 2 2; }
</style>
