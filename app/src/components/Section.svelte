<script>
  // A report section that can be collapsed. Follows the report-wide "Expand all / Collapse all".
  import { fold } from '../lib/ui.svelte.js';
  let { title, open: start = true, children, actions = null } = $props();
  let open = $state(fold.ver ? fold.open : start);
  let seen = fold.ver;
  $effect(() => { if (fold.ver !== seen) { seen = fold.ver; open = fold.open; } });
  const id = `sec-${Math.random().toString(36).slice(2, 9)}`;
</script>

<section class="block" class:closed={!open}>
  <div class="sec-head">
    <h2><button type="button" class="sec-toggle" aria-expanded={open} aria-controls={open ? id : undefined} onclick={() => open = !open}>
      <svg class="chev" viewBox="0 0 12 12" aria-hidden="true"><path d="M3 4.5 L6 7.5 L9 4.5" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linecap="round" stroke-linejoin="round" /></svg>{title}</button></h2>
    {#if actions && open}<div class="sec-actions">{@render actions()}</div>{/if}
  </div>
  <!-- unmounted when collapsed, so its figures do no work -->
  {#if open}<div {id} class="sec-body">{@render children()}</div>{/if}
</section>

<style>
  .sec-head { display: flex; align-items: baseline; justify-content: space-between; gap: 12px; flex-wrap: wrap; }
  h2 { margin: 0; }
  .sec-toggle { all: unset; cursor: pointer; display: inline-flex; align-items: center; gap: 8px; font: inherit; color: inherit; border-radius: 4px; }
  .sec-toggle:focus-visible { outline: 2px solid var(--focus); outline-offset: 2px; }
  .chev { width: 14px; height: 14px; color: var(--muted); transition: transform 0.15s; }
  .closed .chev { transform: rotate(-90deg); }
  .closed { padding-bottom: 14px; }
  .sec-body { margin-top: 12px; }
  @media (prefers-reduced-motion: reduce) { .chev { transition: none; } }
</style>
