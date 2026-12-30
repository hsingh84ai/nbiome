<script>
  // Power curves for one or more runs: 95% Wilson intervals, target line, n where each run reaches it.
  let { runs = [], target = 0.8, running = false, metric = 'Power', fdr = null, xlabel = 'Samples per group', xfmt = v => String(v) } = $props();   // runs: [{ id, label, color, points }]; fdr: q line for DA runs
  let width = $state(640);
  const height = $derived(Math.max(280, Math.min(400, width * 0.55)) + legRows * 18);
  // legend (inside the SVG, so exported figures carry it): one entry per run, wrapped into rows
  const legW = $derived(Math.max(180, Math.min(320, width / 2)));
  const perRow = $derived(Math.max(1, Math.floor((width - 52) / legW)));
  const legRows = $derived(runs.length ? Math.ceil(runs.length / perRow) : 0);
  const m = $derived({ l: 52, r: 24, t: 18 + legRows * 18, b: 46 });
  const legText = r => r.cfg ? `Run ${r.id}: ${r.label}` : r.label;   // simulation runs are numbered; classical curves are not
  const all = $derived(runs.flatMap(r => r.points));
  const X = p => p.x ?? p.n;
  const x0 = $derived(all.length ? Math.min(...all.map(X)) : 5);
  const x1 = $derived(all.length ? Math.max(...all.map(X), x0 + (all.every(p => X(p) <= 1) ? 0.2 : 5)) : 50);
  const sx = n => m.l + (n - x0) / (x1 - x0) * (width - m.l - m.r);
  const sy = p => m.t + (1 - p) * (height - m.t - m.b);
  const xticks = $derived.by(() => {
    const raw = (x1 - x0) / Math.max(2, Math.floor((width - m.l - m.r) / 70));
    const step = [0.05, 0.1, 0.2, 0.25, 0.5, 1, 2, 5, 10, 20, 25, 50, 100, 200].find(s => s >= raw) || 500;
    const out = []; for (let v = Math.ceil(x0 / step - 1e-9) * step; v <= x1 + 1e-9; v += step) out.push(+v.toFixed(6)); return out;
  });
  const sorted = r => [...r.points].sort((a, b) => X(a) - X(b));
  // runs of "Resampling, then stated effect": the curve is not joined across the switch from resampled to stated points
  const path = r => sorted(r).map((p, i, a) => `${i && !(a[i - 1].src && p.src && a[i - 1].src !== p.src) ? 'L' : 'M'}${sx(X(p)).toFixed(1)},${sy(p.power).toFixed(1)}`).join('');
  const switchX = r => { const a = sorted(r), i = a.findIndex((p, k) => k && a[k - 1].src === 'resample' && p.src === 'stated'); return i > 0 ? (X(a[i - 1]) + X(a[i])) / 2 : null; };
  // each run's own target (runs may differ); the line drawn is the selected run's
  const hit = r => sorted(r).find(p => p.power >= (r.cfg?.target ?? target));
  const fdrPath = r => sorted(r).map((p, i) => `${i ? 'L' : 'M'}${sx(X(p)).toFixed(1)},${sy(p.fdr).toFixed(1)}`).join('');
  const hasFdr = $derived(fdr != null && runs.some(r => r.points.some(p => p.fdr != null)));
  const off = (k, n) => (k - (n - 1) / 2) * 5;   // horizontal jitter so overlapping intervals stay visible
  // stated-effect runs planned from a pilot omega^2: power over its 80% range (p.band = [low, high]), as a shaded band
  const bandPts = r => sorted(r).filter(p => p.band);
  const bandPath = r => { const b = bandPts(r); if (b.length < 2) return '';
    return [...b.map((p, i) => `${i ? 'L' : 'M'}${sx(X(p)).toFixed(1)},${sy(p.band[1]).toFixed(1)}`), ...[...b].reverse().map(p => `L${sx(X(p)).toFixed(1)},${sy(p.band[0]).toFixed(1)}`), 'Z'].join(''); };
  const hasBand = $derived(runs.some(r => r.points.some(p => p.band)));
</script>

<div class="chart" bind:clientWidth={width}>
  <svg class="plot" {width} {height} role="img" aria-label={`Estimated ${metric.toLowerCase()} by samples per group`}>
    {#each runs as r, k}
      {@const lx = m.l + (k % perRow) * legW}
      {@const ly = 8 + Math.floor(k / perRow) * 18}
      <line x1={lx} x2={lx + 16} y1={ly + 4} y2={ly + 4} stroke={r.color} stroke-width="2.4" />
      <circle cx={lx + 8} cy={ly + 4} r="3" fill={r.color} />
      <text class="leg" x={lx + 22} y={ly + 8} data-tip={legText(r)}>{legText(r).length > Math.floor(legW / 6.3) ? legText(r).slice(0, Math.floor(legW / 6.3) - 1) + '…' : legText(r)}</text>
    {/each}
    {#each [0, 0.2, 0.4, 0.6, 0.8, 1] as y}
      <line class="grid" x1={m.l} x2={width - m.r} y1={sy(y)} y2={sy(y)} />
      <text class="tick" x={m.l - 8} y={sy(y)} dy="0.32em" text-anchor="end">{Math.round(y * 100)}%</text>
    {/each}
    {#each xticks as v}<text class="tick" x={sx(v)} y={height - m.b + 18} text-anchor="middle">{xfmt(v)}</text>{/each}
    <text class="axis" x={(m.l + width - m.r) / 2} y={height - 6} text-anchor="middle">{xlabel}</text>
    <text class="axis" transform={`translate(13 ${(m.t + height - m.b) / 2}) rotate(-90)`} text-anchor="middle">{metric}</text>
    <line class="target" x1={m.l} x2={width - m.r} y1={sy(target)} y2={sy(target)} />
    <text class="target-label" x={m.l + 6} y={sy(target) - 6} text-anchor="start">target {Math.round(target * 100)}%</text>

    {#if hasFdr}
      <line class="fdr-ref" x1={m.l} x2={width - m.r} y1={sy(fdr)} y2={sy(fdr)} />
      <text class="fdr-label" x={width - m.r} y={sy(fdr) - 6} text-anchor="end">FDR {Math.round(fdr * 100)}%</text>
      {#each runs as r, k}
        <path d={fdrPath(r)} fill="none" stroke={r.color} stroke-width="1.4" stroke-dasharray="1 3" stroke-linecap="round" transform={`translate(${off(k, runs.length)} 0)`} />
        {#each r.points as p}<rect x={sx(X(p)) + off(k, runs.length) - 2.5} y={sy(p.fdr) - 2.5} width="5" height="5" fill={r.color} opacity="0.7" data-tip={`${legText(r)}\n${xlabel.toLowerCase()} ${xfmt(X(p))}: observed FDR ${(p.fdr * 100).toFixed(0)}%`} />{/each}
      {/each}
    {/if}
    {#each runs as r, k}
      {#if bandPath(r)}<path class="band" d={bandPath(r)} fill={r.color} fill-opacity="0.12" stroke={r.color} stroke-opacity="0.35" stroke-width="1" stroke-dasharray="3 3" transform={`translate(${off(k, runs.length)} 0)`} />{/if}
      {#each bandPts(r) as p}<line x1={sx(X(p)) + off(k, runs.length)} x2={sx(X(p)) + off(k, runs.length)} y1={sy(p.band[0])} y2={sy(p.band[1])} stroke={r.color} stroke-opacity="0.5" stroke-width="1" stroke-dasharray="2 2" />{/each}
    {/each}
    {#each runs as r, k}
      {@const xs = switchX(r)}
      {#if xs != null}
        <line x1={sx(xs)} x2={sx(xs)} y1={m.t} y2={height - m.b} stroke={r.color} stroke-width="1.2" stroke-dasharray="5 4" opacity="0.8" />
        <text class="switch-label" x={sx(xs) - 5} y={m.t + 12} text-anchor="end">resampled</text>
        <text class="switch-label" x={sx(xs) + 5} y={m.t + 12} text-anchor="start">stated effect</text>
      {/if}
    {/each}
    {#if hasBand}<text class="band-label" x={width - m.r} y={height - m.b - 6} text-anchor="end">shaded: power over the 80% range of the pilot ω²</text>{/if}
    {#each runs as r, k}
      {@const h = hit(r)}
      {#if h}<line x1={sx(X(h)) + off(k, runs.length)} x2={sx(X(h)) + off(k, runs.length)} y1={sy(h.power)} y2={height - m.b} stroke={r.color} stroke-width="1" stroke-dasharray="2 3" />{/if}
      {#each r.points as p}
        <line x1={sx(X(p)) + off(k, runs.length)} x2={sx(X(p)) + off(k, runs.length)} y1={sy(p.ci[0])} y2={sy(p.ci[1])} stroke={r.color} stroke-opacity="0.28" stroke-width="5" stroke-linecap="round" />
      {/each}
      <path d={path(r)} fill="none" stroke={r.color} stroke-width="2.4" stroke-linejoin="round" transform={`translate(${off(k, runs.length)} 0)`} />
      {#each r.points as p}
        <circle cx={sx(X(p)) + off(k, runs.length)} cy={sy(p.power)} r="4" fill={p.power >= (r.cfg?.target ?? target) ? r.color : 'var(--panel)'} stroke={r.color} stroke-width="2.2"
          data-tip={`${legText(r)}\n${xlabel.toLowerCase()} ${xfmt(X(p))}: ${metric.toLowerCase()} ${(p.power * 100).toFixed(p.power > 0.995 || p.power < 0.005 ? 1 : 0)}% (95% CI ${(p.ci[0] * 100).toFixed(0)}–${(p.ci[1] * 100).toFixed(0)}%)${p.reps ? `, ${p.reps} ${fdr != null ? 'datasets' : 'replicates'}` : p.noEffect ? ', no detectable effect (power = α)' : ''}${p.band ? `\n80% range of the pilot ω²: ${(p.band[0] * 100).toFixed(0)}–${(p.band[1] * 100).toFixed(0)}%` : ''}${p.src === 'resample' && r.cfg?.method === 'auto' ? '\nresampled from the pilot' : p.src === 'stated' && p.omega2 != null ? `\nstated effect, ω² = ${(+p.omega2).toPrecision(3)}` : ''}`} />
      {/each}
    {/each}
    {#if !runs.length || !all.length}
      <text class="empty" x={(m.l + width - m.r) / 2} y={(m.t + height - m.b) / 2} text-anchor="middle">
        {running ? 'The first point appears when the smallest n is done.' : 'Run an analysis to draw the power curve. Each run is added, so methods can be compared.'}
      </text>
    {/if}
  </svg>
</div>

<style>
  .chart { width: 100%; }
  svg { display: block; overflow: visible; }
  .grid { stroke: var(--rule); stroke-width: 1; }
  .tick { font-size: 12px; fill: var(--muted); font-variant-numeric: tabular-nums; }
  .axis { font-size: 13px; fill: var(--ink-2); }
  .target { stroke: var(--safranin); stroke-width: 1.5; stroke-dasharray: 6 5; }
  .target-label { font-size: 12px; fill: var(--safranin); }
  .empty { font-size: 14px; fill: var(--muted); }
  .fdr-ref { stroke: var(--muted); stroke-width: 1; stroke-dasharray: 2 4; }
  .fdr-label { font-size: 12px; fill: var(--muted); }
  .leg { font-size: 11.5px; fill: var(--ink-2); }
  .band-label { font-size: 11.5px; fill: var(--muted); }
  .switch-label { font-size: 11.5px; fill: var(--ink-2); }
</style>
