<script>
  // Box or violin plots with the individual points, in one or more panels (small multiples), one box per group.
  // panels: [{ title?, note? (shown after the title, e.g. a p-value), noteTip?, groups: [{ label, color, values: number[], ids?: string[] }] }]
  // log: log10 axis; zeros are drawn on a floor line below the smallest positive value and counted in the tooltip.
  import { boxStats, kde, niceTicks, logTicks, jitter, fmtNum, legendLayout, minOf, maxOf, thin } from '../lib/plotkit.js';
  let { panels = [], ylabel = '', log = false, mode = 'box', points = true, fmt = v => fmtNum(v), panelHeight = 220, minPanel = 200, refline = null, sharedY = false, aria = 'Box plots by group' } = $props();   // refline: { v, label }
  let width = $state(640);
  const m = { l: 56, r: 10, t: 26, b: 42 };   // bottom: room for two-line group labels
  const ncol = $derived(Math.max(1, Math.min(panels.length, Math.floor(width / minPanel))));
  const nrow = $derived(Math.ceil(panels.length / ncol));
  const pw = $derived(width / ncol);

  const groupsAll = $derived.by(() => { const seen = new Map(); panels.forEach(p => p.groups.forEach(g => { if (!seen.has(g.label)) seen.set(g.label, g.color); })); return [...seen]; });
  const lay = $derived(legendLayout(groupsAll.map(g => g[0]), width, m.l));
  const legendH = $derived(lay.rows * lay.row + 8);
  const height = $derived(legendH + nrow * panelHeight);

  // log axis: zeros sit on a floor line at half the smallest positive value (one floor for all panels when they share
  // the axis). Box statistics are computed on the raw values; only their positions are transformed, so a median of
  // zero reads 0, not the floor.
  const floorOf = ps => { let m = Infinity; for (const p of ps) for (const g of p.groups) for (const v of g.values) if (v > 0 && v < m) m = v; return Math.log10((Number.isFinite(m) ? m : 1e-6) / 2); };
  function prep(p, shared) {
    const floor = log ? shared ?? floorOf([p]) : 0;
    const tr = v => log ? (v > 0 ? Math.log10(v) : floor) : v;
    const tv = p.groups.map(g => g.values.map(tr));
    const flat = [...tv.flat(), ...(refline && (!log || refline.v > 0) ? [log ? Math.log10(refline.v) : refline.v] : [])].filter(Number.isFinite);
    let lo = flat.length ? minOf(flat) : 0, hi = flat.length ? maxOf(flat) : 1;
    if (hi === lo) { lo -= 0.5; hi += 0.5; }
    const pad = (hi - lo) * 0.06; lo -= pad; hi += pad;
    if (!log && minOf(flat) >= 0 && lo < 0) lo = 0;
    const ticks = log ? logTicks(lo, hi) : niceTicks(lo, hi, Math.max(3, Math.floor(panelHeight / 50)));
    return { tv, tr, lo, hi, floor, ticks, stats: p.groups.map(g => boxStats(g.values)), zeros: p.groups.map(g => g.values.filter(v => !(v > 0)).length) };
  }
  const P0 = $derived.by(() => { const f = sharedY && log ? floorOf(panels) : undefined; return panels.map(p => prep(p, f)); });
  // one y-axis for all panels when they are meant to be compared directly
  const P = $derived.by(() => {
    if (!sharedY || P0.length < 2) return P0;
    const lo = Math.min(...P0.map(q => q.lo)), hi = Math.max(...P0.map(q => q.hi));
    const ticks = log ? logTicks(lo, hi) : niceTicks(lo, hi, Math.max(3, Math.floor(panelHeight / 50)));
    return P0.map(q => ({ ...q, lo, hi, ticks }));
  });
  const tickLabel = v => fmt(log ? 10 ** v : v);
  // x-axis group labels: one line if it fits the slot, else two lines split at a space, each cut to fit
  function xLabel(label, slot) {
    const max = Math.max(6, Math.floor(slot / 6.4)), cut = t => t.length > max ? t.slice(0, max - 1) + '…' : t;
    if (label.length <= max) return [label];
    const words = label.split(' ');
    if (words.length < 2) return [cut(label)];
    let best = 1, diff = Infinity;
    for (let k = 1; k < words.length; k++) { const a = words.slice(0, k).join(' ').length, b = words.slice(k).join(' ').length; if (Math.abs(a - b) < diff) { diff = Math.abs(a - b); best = k; } }
    return [cut(words.slice(0, best).join(' ')), cut(words.slice(best).join(' '))];
  }
</script>

<div class="wrap" bind:clientWidth={width}>
  <svg class="plot" {width} {height} role="img" aria-label={aria}>
    {#each groupsAll as [label, color], i}
      <g transform={`translate(${lay.pos[i].x} ${6 + lay.pos[i].y})`}>
        <rect width="10" height="10" rx="2" fill={color} /><text class="leg" x="15" y="9">{label}</text>
      </g>
    {/each}
    {#each panels as p, pi}
      {@const q = P[pi]}
      {@const ox = (pi % ncol) * pw}
      {@const oy = legendH + Math.floor(pi / ncol) * panelHeight}
      {@const iw = pw - m.l - m.r}
      {@const ih = panelHeight - m.t - m.b}
      {@const sy = v => oy + m.t + (1 - (v - q.lo) / (q.hi - q.lo)) * ih}
      {@const bw = iw / Math.max(1, p.groups.length)}
      {@const cx = gi => ox + m.l + bw * (gi + 0.5)}
      <g>
        {#if p.title}{@const mc = Math.max(8, Math.floor((pw - m.l - m.r) / 7) - (p.note ? p.note.length + 2 : 0))}<text class="ptitle" x={ox + m.l} y={oy + 14} data-tip={p.note ? `${p.title}\n${p.noteTip || p.note}` : p.title}>{p.title.length > mc ? p.title.slice(0, mc - 1) + '…' : p.title}{#if p.note}<tspan class="pnote" dx="6">{p.note}</tspan>{/if}</text>{/if}
        {#each q.ticks as t}
          <line class="grid" x1={ox + m.l} x2={ox + pw - m.r} y1={sy(t)} y2={sy(t)} />
          <text class="tick" x={ox + m.l - 6} y={sy(t)} dy="0.32em" text-anchor="end">{tickLabel(t)}</text>
        {/each}
        {#if log && q.zeros.some(z => z > 0)}
          <line class="floor" x1={ox + m.l} x2={ox + pw - m.r} y1={sy(q.floor)} y2={sy(q.floor)} />
          <text class="tick" x={ox + m.l - 6} y={sy(q.floor)} dy="0.32em" text-anchor="end">0</text>
        {/if}
        {#if refline && (!log || refline.v > 0)}
          {@const rv = log ? Math.log10(refline.v) : refline.v}
          <line x1={ox + m.l} x2={ox + pw - m.r} y1={sy(rv)} y2={sy(rv)} stroke="var(--safranin)" stroke-width="1.3" stroke-dasharray="5 4" />
          {#if refline.label}<text class="ref" x={ox + pw - m.r - 2} y={sy(rv) - 4} text-anchor="end">{refline.label}</text>{/if}
        {/if}
        {#if pi % ncol === 0 && ylabel}
          <text class="axis" transform={`translate(${ox + 13} ${oy + m.t + ih / 2}) rotate(-90)`} text-anchor="middle">{ylabel}</text>
        {/if}
        {#each p.groups as g, gi}
          {@const vals = q.tv[gi]}
          {@const raw = q.stats[gi]}
          {@const ball = raw && { lo: q.tr(raw.lo), q1: q.tr(raw.q1), med: q.tr(raw.med), q3: q.tr(raw.q3), hi: q.tr(raw.hi) }}
          {@const half = Math.min(bw * 0.32, 34)}
          {#if mode === 'violin' && ball}
            {@const fv = vals.filter(Number.isFinite)}
            {@const dens = kde(thin(fv, 4000), minOf(fv), maxOf(fv))}
            {#if dens.length}
              <path d={'M' + dens.map(([v, d]) => `${(cx(gi) - d * half).toFixed(1)},${sy(v).toFixed(1)}`).join('L') + 'L' + [...dens].reverse().map(([v, d]) => `${(cx(gi) + d * half).toFixed(1)},${sy(v).toFixed(1)}`).join('L') + 'Z'}
                fill={g.color} fill-opacity="0.18" stroke={g.color} stroke-width="1" />
            {/if}
          {/if}
          {#if ball}
            {@const bb = ball}
            {@const w = mode === 'violin' ? Math.min(8, half * 0.3) : half}
            <g data-tip={`${p.title ? p.title + '\n' : ''}${g.label}: n = ${g.values.length}\nmedian ${fmt(raw.med)}; IQR ${fmt(raw.q1)} to ${fmt(raw.q3)}${log && q.zeros[gi] ? `\n${q.zeros[gi]} zeros` : ''}`}>
              <line x1={cx(gi)} x2={cx(gi)} y1={sy(bb.lo)} y2={sy(bb.q1)} stroke={g.color} stroke-width="1.2" />
              <line x1={cx(gi)} x2={cx(gi)} y1={sy(bb.q3)} y2={sy(bb.hi)} stroke={g.color} stroke-width="1.2" />
              <rect x={cx(gi) - w} y={sy(bb.q3)} width={2 * w} height={Math.max(1, sy(bb.q1) - sy(bb.q3))} fill={mode === 'violin' ? g.color : 'var(--panel)'} fill-opacity={mode === 'violin' ? 0.55 : 1} stroke={g.color} stroke-width="1.4" rx="1.5" />
              <line x1={cx(gi) - w} x2={cx(gi) + w} y1={sy(bb.med)} y2={sy(bb.med)} stroke={mode === 'violin' ? 'var(--panel)' : g.color} stroke-width="2.2" />
            </g>
          {/if}
          {#if points}
            {#each vals as v, i}
              {#if Number.isFinite(v)}
                <circle cx={cx(gi) + jitter(i + gi * 997 + pi * 31) * half * (mode === 'violin' ? 0.55 : 0.85)} cy={sy(v)} r={vals.length > 150 ? 1.6 : 2.4} fill={g.color} fill-opacity="0.5"
                  data-tip={`${g.ids?.[i] ? g.ids[i] + ' · ' : ''}${g.label}: ${fmt(g.values[i])}`} />
              {/if}
            {/each}
          {/if}
          {@const xl = xLabel(g.label, bw)}
          <text class="tick" x={cx(gi)} y={oy + panelHeight - m.b + 16} text-anchor="middle" data-tip={xl.length > 1 || xl[0] !== g.label ? g.label : null}>{#each xl as line, li}<tspan x={cx(gi)} dy={li ? 13 : 0}>{line}</tspan>{/each}</text>
        {/each}
      </g>
    {/each}
    {#if !panels.length}<text class="empty" x={width / 2} y={60} text-anchor="middle">Nothing to show for these settings.</text>{/if}
  </svg>
</div>

<style>
  .wrap { width: 100%; }
  svg { display: block; overflow: visible; }
  .grid { stroke: var(--rule); stroke-width: 1; opacity: 0.7; }
  .floor { stroke: var(--muted); stroke-dasharray: 2 3; }
  .tick { font-size: 11px; fill: var(--muted); }
  .axis { font-size: 12px; fill: var(--ink-2); }
  .ptitle { font-size: 12px; fill: var(--ink); font-weight: 600; }
  .pnote { font-weight: 400; fill: var(--ink-2); }
  .leg { font-size: 12px; fill: var(--ink-2); }
  .empty { font-size: 13px; fill: var(--muted); }
  .ref { font-size: 11px; fill: var(--safranin); }
</style>
