<script>
  // General scatter / line plot. points: [{ x, y, color, r?, hollow?, tip?, label? }]; paths: [{ pts: [[x, y]], color, dash?, width? }];
  // hlines / vlines: [{ v, label?, color?, dash? }]; legend: [{ label, color, hollow?, line? }].
  // xlog / ylog: values are given raw and drawn on a log10 axis (non-positive values are dropped).
  import { niceTicks, logTicks, fmtNum, legendLayout, minOf, maxOf } from '../lib/plotkit.js';
  let { points = [], paths = [], hlines = [], vlines = [], legend = [], xlabel = '', ylabel = '', xlog = false, ylog = false,
    xfmt = null, yfmt = null, xdomain = null, ydomain = null, aspect = 0.55, minH = 260, maxH = 420, aria = 'Scatter plot' } = $props();
  let width = $state(600);
  const height = $derived(Math.max(minH, Math.min(maxH, width * aspect)));
  const lay = $derived(legendLayout(legend.map(e => e.label), width, 58));
  const legendH = $derived(lay.rows ? lay.rows * lay.row + 6 : 0);
  const m = $derived({ l: 58, r: 16, t: 12 + legendH, b: 44 });
  const tx = v => xlog ? (v > 0 ? Math.log10(v) : NaN) : v, ty = v => ylog ? (v > 0 ? Math.log10(v) : NaN) : v;
  const P = $derived(points.map(p => ({ ...p, X: tx(p.x), Y: ty(p.y) })).filter(p => Number.isFinite(p.X) && Number.isFinite(p.Y)));
  const L = $derived(paths.map(p => ({ ...p, pts: p.pts.map(([x, y]) => [tx(x), ty(y)]).filter(([x, y]) => Number.isFinite(x) && Number.isFinite(y)) })));
  function dom(vals, given, lg, extra) {
    if (given) return lg ? given.map(v => Math.log10(v)) : given;
    const v = [...vals, ...extra].filter(Number.isFinite);
    if (!v.length) return [0, 1];
    let lo = minOf(v), hi = maxOf(v); if (hi === lo) { lo -= 0.5; hi += 0.5; }
    const pad = (hi - lo) * 0.05; return [lo - pad, hi + pad];
  }
  const xd = $derived(dom([...P.map(p => p.X), ...L.flatMap(p => p.pts.map(q => q[0]))], xdomain, xlog, vlines.map(l => tx(l.v))));
  const yd = $derived(dom([...P.map(p => p.Y), ...L.flatMap(p => p.pts.map(q => q[1]))], ydomain, ylog, hlines.map(l => ty(l.v))));
  const sx = v => m.l + (v - xd[0]) / (xd[1] - xd[0]) * (width - m.l - m.r);
  const sy = v => m.t + (1 - (v - yd[0]) / (yd[1] - yd[0])) * (height - m.t - m.b);
  const xt = $derived(xlog ? logTicks(xd[0], xd[1]) : niceTicks(xd[0], xd[1], Math.max(3, Math.floor(width / 90))));
  const yt = $derived(ylog ? logTicks(yd[0], yd[1]) : niceTicks(yd[0], yd[1], 5));
  const fx = v => xfmt ? xfmt(xlog ? 10 ** v : v) : xlog ? fmtNum(10 ** v, 2) : fmtNum(v);
  const fy = v => yfmt ? yfmt(ylog ? 10 ** v : v) : ylog ? fmtNum(10 ** v, 2) : fmtNum(v);
  const inX = v => v >= xd[0] && v <= xd[1], inY = v => v >= yd[0] && v <= yd[1];
</script>

<div class="wrap" bind:clientWidth={width}>
  <svg class="plot" {width} {height} role="img" aria-label={aria}>
    {#each legend as e, i}
      <g transform={`translate(${lay.pos[i].x} ${6 + lay.pos[i].y})`}>
        {#if e.line}<line x1="0" x2="16" y1="5" y2="5" stroke={e.color} stroke-width="2" stroke-dasharray={e.dash || null} />
        {:else}<circle cx="5" cy="5" r="4.5" fill={e.hollow ? 'var(--panel)' : e.color} stroke={e.color} stroke-width="1.6" />{/if}
        <text class="leg" x={e.line ? 21 : 14} y="9">{e.label}</text>
      </g>
    {/each}
    <rect class="frame" x={m.l} y={m.t} width={Math.max(0, width - m.l - m.r)} height={Math.max(0, height - m.t - m.b)} />
    {#each yt as t}{#if inY(t)}<line class="grid" x1={m.l} x2={width - m.r} y1={sy(t)} y2={sy(t)} /><text class="tick" x={m.l - 6} y={sy(t)} dy="0.32em" text-anchor="end">{fy(t)}</text>{/if}{/each}
    {#each xt as t}{#if inX(t)}<line class="grid" x1={sx(t)} x2={sx(t)} y1={m.t} y2={height - m.b} /><text class="tick" x={sx(t)} y={height - m.b + 16} text-anchor="middle">{fx(t)}</text>{/if}{/each}
    {#each hlines as l}{@const v = ty(l.v)}{#if inY(v)}
      <line x1={m.l} x2={width - m.r} y1={sy(v)} y2={sy(v)} stroke={l.color || 'var(--safranin)'} stroke-width="1.3" stroke-dasharray={l.dash ?? '5 4'} />
      {#if l.label}<text class="ref" x={width - m.r - 4} y={sy(v) - 5} text-anchor="end" fill={l.color || 'var(--safranin)'}>{l.label}</text>{/if}
    {/if}{/each}
    {#each vlines as l}{@const v = tx(l.v)}{#if inX(v)}
      <line x1={sx(v)} x2={sx(v)} y1={m.t} y2={height - m.b} stroke={l.color || 'var(--safranin)'} stroke-width="1.3" stroke-dasharray={l.dash ?? '5 4'} />
      {#if l.label}<text class="ref" x={sx(v) + 4} y={m.t + 12} fill={l.color || 'var(--safranin)'}>{l.label}</text>{/if}
    {/if}{/each}
    {#each L as p}{#if p.pts.length > 1}
      <path d={p.pts.map(([x, y], i) => `${i ? 'L' : 'M'}${sx(x).toFixed(1)},${sy(y).toFixed(1)}`).join('')} fill="none" stroke={p.color} stroke-width={p.width || 1.8} stroke-dasharray={p.dash || null} stroke-linejoin="round" />
    {/if}{/each}
    {#each P as p}
      <circle cx={sx(p.X)} cy={sy(p.Y)} r={p.r || 3.4} fill={p.hollow ? 'var(--panel)' : p.color} fill-opacity={p.hollow ? 1 : (p.opacity ?? 0.75)} stroke={p.color} stroke-width={p.hollow ? 1.5 : 0.6} data-tip={p.tip || null} />
      {#if p.label}<text class="plabel" x={sx(p.X) + 6} y={sy(p.Y) - 6}>{p.label}</text>{/if}
    {/each}
    <text class="axis" x={(m.l + width - m.r) / 2} y={height - 6} text-anchor="middle">{xlabel}</text>
    <text class="axis" transform={`translate(13 ${(m.t + height - m.b) / 2}) rotate(-90)`} text-anchor="middle">{ylabel}</text>
    {#if !P.length && !L.length}<text class="empty" x={(m.l + width - m.r) / 2} y={(m.t + height - m.b) / 2} text-anchor="middle">Nothing to show for these settings.</text>{/if}
  </svg>
</div>

<style>
  .wrap { width: 100%; }
  svg { display: block; overflow: visible; }
  .frame { fill: none; stroke: var(--rule); }
  .grid { stroke: var(--rule); stroke-width: 1; opacity: 0.6; }
  .tick { font-size: 11px; fill: var(--muted); }
  .axis { font-size: 12.5px; fill: var(--ink-2); }
  .leg { font-size: 12px; fill: var(--ink-2); }
  .ref { font-size: 11px; }
  .plabel { font-size: 11px; fill: var(--ink-2); }
  .empty { font-size: 13px; fill: var(--muted); }
</style>
