<script>
  import { legendLayout, maxOf } from '../lib/plotkit.js';
  // PCoA scatter, coloured by group, with 95% normal-theory ellipses per group. Optional:
  // hollow[i] (e.g. simulated samples drawn as open circles), links [[i, j], ...] (lines joining one subject's
  // samples), ids (shown on hover), extraLegend [{ label, hollow }] (marker key), ellipses on/off.
  let { x = [], y = [], group = [], labels = [], explained = [], colors = [], ids = null, hollow = null, links = null,
    ellipses = true, extraLegend = [], aria = 'Principal coordinates of samples by group' } = $props();
  let width = $state(300);   // measured on mount; a small start keeps the first paint inside a phone-width column
  const size = $derived(Math.max(260, Math.min(width, 480)));

  const ext = $derived(Math.max(maxOf(x.map(Math.abs)), maxOf(y.map(Math.abs)), 1e-9) * 1.15);
  const sx = v => m.l + (v + ext) / (2 * ext) * (size - m.l - m.r);
  const sy = v => m.t + (1 - (v + ext) / (2 * ext)) * (size - m.t - m.b);
  function ellipse(g, solid) {
    const idx = group.map((v, i) => v === g && !!hollow?.[i] === !solid ? i : -1).filter(i => i >= 0); if (idx.length < 3) return '';
    const mx = idx.reduce((s, i) => s + x[i], 0) / idx.length, my = idx.reduce((s, i) => s + y[i], 0) / idx.length;
    let sxx = 0, syy = 0, sxy = 0;
    for (const i of idx) { sxx += (x[i] - mx) ** 2; syy += (y[i] - my) ** 2; sxy += (x[i] - mx) * (y[i] - my); }
    sxx /= idx.length - 1; syy /= idx.length - 1; sxy /= idx.length - 1;
    const tr = sxx + syy, det = sxx * syy - sxy * sxy, l1 = tr / 2 + Math.sqrt(Math.max(0, tr * tr / 4 - det)), l2 = tr / 2 - Math.sqrt(Math.max(0, tr * tr / 4 - det));
    const ang = Math.atan2(l1 - sxx, sxy || 1e-12), c = Math.sqrt(5.991);   // chi-square 2 df, 95%
    const pts = [];
    for (let k = 0; k <= 64; k++) {
      const t = k / 64 * 2 * Math.PI, ex = c * Math.sqrt(Math.max(l1, 0)) * Math.cos(t), ey = c * Math.sqrt(Math.max(l2, 0)) * Math.sin(t);
      pts.push(`${sx(mx + ex * Math.cos(ang) - ey * Math.sin(ang)).toFixed(1)},${sy(my + ex * Math.sin(ang) + ey * Math.cos(ang)).toFixed(1)}`);
    }
    return 'M' + pts.join('L') + 'Z';
  }
  const anyHollow = $derived(!!hollow?.some(Boolean));
  const lay = $derived(legendLayout(legend.map(e => e.label.length > 18 ? e.label.slice(0, 17) + '…' : e.label), size, 46));
  const m = $derived({ l: 46, r: 12, t: 12 + lay.rows * lay.row + 4, b: 40 });
  const legend = $derived([...labels.map((l, g) => ({ label: l, color: colors[g] })), ...extraLegend.map(e => ({ ...e, color: 'var(--ink-2)' }))]);
</script>

<div bind:clientWidth={width} class="wrap">
  <svg class="plot" width={size} height={size} role="img" aria-label={aria}>
    {#each legend as e, i}
      <g transform={`translate(${lay.pos[i].x} ${6 + lay.pos[i].y})`}>
        <circle cx="5" cy="5" r="4.5" fill={e.hollow ? 'var(--panel)' : e.color} stroke={e.color} stroke-width="1.5" />
        <text class="leg" x="14" y="9">{e.label.length > 18 ? e.label.slice(0, 17) + '…' : e.label}</text>
      </g>
    {/each}
    <rect class="frame" x={m.l} y={m.t} width={size - m.l - m.r} height={size - m.t - m.b} />
    <line class="zero" x1={sx(0)} x2={sx(0)} y1={m.t} y2={size - m.b} />
    <line class="zero" x1={m.l} x2={size - m.r} y1={sy(0)} y2={sy(0)} />
    {#if links}
      {#each links as [i, j]}<line x1={sx(x[i])} y1={sy(y[i])} x2={sx(x[j])} y2={sy(y[j])} stroke="var(--muted)" stroke-opacity="0.45" stroke-width="1" />{/each}
    {/if}
    {#if ellipses}
      {#each labels as _, g}
        <path d={ellipse(g, true)} fill={colors[g]} fill-opacity="0.07" stroke={colors[g]} stroke-width="1.2" />
        {#if anyHollow}<path d={ellipse(g, false)} fill="none" stroke={colors[g]} stroke-width="1.2" stroke-dasharray="4 3" />{/if}
      {/each}
    {/if}
    {#each x as _, i}
      <circle cx={sx(x[i])} cy={sy(y[i])} r="3.6" fill={hollow?.[i] ? 'var(--panel)' : colors[group[i]]} fill-opacity={hollow?.[i] ? 1 : 0.75}
        stroke={hollow?.[i] ? colors[group[i]] : 'var(--panel)'} stroke-width={hollow?.[i] ? 1.4 : 0.8}
        data-tip={`${ids?.[i] ? ids[i] + '\n' : ''}${labels[group[i]] ?? ''}${hollow?.[i] ? ' (simulated)' : ''}\nPCoA 1 ${x[i].toFixed(3)}, PCoA 2 ${y[i].toFixed(3)}`} />
    {/each}
    <text class="axis" x={(m.l + size - m.r) / 2} y={size - 10} text-anchor="middle">PCoA 1 ({((explained[0] || 0) * 100).toFixed(1)}%)</text>
    <text class="axis" transform={`translate(14 ${(m.t + size - m.b) / 2}) rotate(-90)`} text-anchor="middle">PCoA 2 ({((explained[1] || 0) * 100).toFixed(1)}%)</text>
  </svg>
</div>

<style>
  .wrap { width: 100%; }
  svg { display: block; }
  .frame { fill: none; stroke: var(--rule); }
  .zero { stroke: var(--rule); stroke-dasharray: 2 3; }
  .axis { font-size: 12px; fill: var(--ink-2); }
  .leg { font-size: 11.5px; fill: var(--ink-2); }
</style>
