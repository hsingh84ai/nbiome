<script>
  // A report figure: collapsible, with hover read-outs for every mark that carries data-tip (or an SVG <title>),
  // optional plot controls, and downloads of the plot as PNG, SVG or PDF. The first <svg> inside is exported.
  import { fold } from '../lib/ui.svelte.js';
  import { downloadPng, downloadSvg, downloadPdf, downloadCsv } from '../lib/figexport.js';
  // data: rows (array of objects, or a function returning them) offered as CSV, so the values are reachable without a pointer
  let { title, caption = null, controls = null, children, open: start = true, file = '', data = null } = $props();
  // a figure that appears after "Collapse all" / "Expand all" follows that choice
  let open = $state(fold.ver ? fold.open : start);
  let seen = fold.ver;
  $effect(() => { if (fold.ver !== seen) { seen = fold.ver; open = fold.open; } });
  let body = $state(null), tip = $state(null), busy = $state(''), err = $state('');
  const name = $derived(file || `nbiome ${fold.prefix ? fold.prefix + ' ' : ''}${title}`);
  const rows = () => typeof data === 'function' ? data() : data;

  function tipFor(target) {
    const el = target?.closest?.('[data-tip]');
    if (el && body?.contains(el)) return el.getAttribute('data-tip');
    const t = target?.closest?.('svg *');
    if (!t || !body?.contains(t)) return null;
    const title = [...t.children].find(c => c.tagName === 'title');
    return title?.textContent || null;
  }
  function move(e) {
    const text = tipFor(e.target);
    if (!text) { tip = null; return; }
    const r = body.getBoundingClientRect();
    tip = { text, x: e.clientX - r.left, y: e.clientY - r.top, w: r.width, h: r.height };
  }
  async function get(kind) {
    const svg = body?.querySelector('svg.plot') || body?.querySelector('svg');
    if (!svg) return;
    busy = kind; err = '';
    try { await (kind === 'png' ? downloadPng : kind === 'svg' ? downloadSvg : downloadPdf)(svg, name); }
    catch (e) { err = `Could not save the ${kind.toUpperCase()}: ${e.message}`; }
    finally { busy = ''; }
  }
</script>

<figure class="fig xfig" class:closed={!open}>
  <div class="fig-head">
<h3 class="fig-h">    <button type="button" class="fig-toggle" aria-expanded={open} onclick={() => open = !open}>
      <svg class="chev" viewBox="0 0 12 12" aria-hidden="true"><path d="M3 4.5 L6 7.5 L9 4.5" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linecap="round" stroke-linejoin="round" /></svg>
      <b class="fig-num"></b><span class="fig-title">{title}</span>
    </button></h3>
    {#if open}
      <div class="fig-tools" role="group" aria-label={`Download ${title}`}>
        <span class="dl-label">Download</span>
        <button type="button" disabled={!!busy} onclick={() => get('png')}>{busy === 'png' ? '…' : 'PNG'}</button>
        <button type="button" disabled={!!busy} onclick={() => get('svg')}>{busy === 'svg' ? '…' : 'SVG'}</button>
        <button type="button" disabled={!!busy} onclick={() => get('pdf')}>{busy === 'pdf' ? '…' : 'PDF'}</button>
        {#if data}<button type="button" disabled={!!busy} onclick={() => { err = downloadCsv(rows(), name) ? '' : 'There are no values to save yet.'; }} title="The values plotted, as a table">CSV</button>{/if}
      </div>
    {/if}
  </div>
  {#if open}
    {#if controls}<div class="fig-controls">{@render controls()}</div>{/if}
    <!-- svelte-ignore a11y_no_static_element_interactions -->
    <div class="fig-body" bind:this={body} onpointermove={move} onpointerleave={() => tip = null}>
      <svelte:boundary>
        {@render children()}
        {#snippet failed(e, reset)}<p class="error">This figure could not be drawn: {e?.message || e}. <button type="button" class="secondary" onclick={reset}>Try again</button></p>{/snippet}
      </svelte:boundary>
      {#if tip}
        <div class="tip" aria-hidden="true" style:left={`${Math.max(0, Math.min(tip.x + 14, tip.w - 230))}px`} style:top={`${tip.y > tip.h - 70 ? Math.max(0, tip.y - 70) : tip.y + 14}px`}>{tip.text}</div>
      {/if}
    </div>
    {#if err}<p class="error">{err}</p>{/if}
    {#if caption}<figcaption>{@render caption()}</figcaption>{/if}
  {/if}
</figure>

<style>
  .xfig { position: relative; }
  .fig-head { display: flex; align-items: center; justify-content: space-between; gap: 10px; flex-wrap: wrap; margin-bottom: 6px; }
  .fig-h { margin: 0; font: inherit; }
  .fig-num { white-space: nowrap; }
  .fig-title { min-width: 0; }
  .fig-toggle { all: unset; cursor: pointer; display: inline-flex; align-items: baseline; gap: 6px; font-size: 0.92rem; color: var(--ink-2); border-radius: 4px; }
  .fig-toggle:focus-visible { outline: 2px solid var(--focus); outline-offset: 2px; }
  .chev { width: 12px; height: 12px; color: var(--muted); transition: transform 0.15s; flex: none; }
  .closed .chev { transform: rotate(-90deg); }
  .fig-tools { display: inline-flex; align-items: center; gap: 4px; }
  .dl-label { font-size: 0.8125rem; color: var(--muted); margin-right: 2px; }
  .fig-tools button { font: 500 0.8125rem var(--sans); padding: 3px 9px; min-height: 26px; border: 1px solid var(--rule); background: var(--panel); color: var(--ink-2); border-radius: 4px; cursor: pointer; }
  .fig-tools button:hover:not(:disabled) { border-color: var(--violet); color: var(--violet); }
  .fig-controls { display: flex; flex-wrap: wrap; gap: 6px 16px; align-items: center; font-size: 0.85rem; color: var(--ink-2); margin: 2px 0 8px; }
  .fig-body { position: relative; }
  .fig-body :global([data-tip]:hover) { filter: brightness(0.82); }
  .tip { position: absolute; z-index: 5; max-width: 230px; pointer-events: none; background: var(--ink); color: var(--agar); font-size: 0.8125rem; line-height: 1.35; padding: 5px 8px; border-radius: 4px; white-space: pre-line; box-shadow: 0 2px 8px rgba(0, 0, 0, 0.18); }
  @media print { .fig-tools, .fig-controls { display: none; } }
  @media (prefers-reduced-motion: reduce) { .chev { transition: none; } }
</style>
