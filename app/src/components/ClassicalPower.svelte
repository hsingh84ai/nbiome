<script>
  // Classical (formula-based) power analysis, following G*Power 3.1: test family, statistical test, type of power
  // analysis, input and output parameters, effect-size "Determine" helpers (including effect sizes from the pilot's
  // alpha diversity), the H0/H1 distribution plot, an X-Y plot for a range of values and a protocol.
  import { FAMILIES, TESTS, ANALYSES, getTest, effectsize as es, distDensity, distRange } from '../lib/gpower/index.js';
  import { ALPHA, alphaOf, alphaEffect } from '../lib/alpha.js';
  import AnalyticDistPlot from './AnalyticDistPlot.svelte';
  import PowerChart from './PowerChart.svelte';
  import Figure from './Figure.svelte';
  import { stepper, stepFor } from '../lib/stepper.js';
  // short names for the test select (the full name is in the report sub-heading and the protocol)
  const SHORT = {"exact_corr_bivariate": "Correlation (bivariate normal)", "exact_mcnemar": "Two paired proportions (McNemar)", "exact_fisher": "Two independent proportions (Fisher's exact)", "exact_prop_one": "One proportion vs constant (binomial)", "exact_reg_random": "Multiple regression, random X", "f_ancova": "ANCOVA", "f_anova_oneway": "One-way ANOVA", "f_anova_special": "ANOVA: main effects and interactions", "f_rm_between": "Repeated measures: between factors", "f_rm_within": "Repeated measures: within factors", "f_rm_interaction": "Repeated measures: within × between", "f_reg_r2_zero": "Multiple regression: R² vs 0", "f_reg_r2_increase": "Multiple regression: R² increase", "f_var_two": "Two variances (equality)", "f_generic": "Generic F test", "f_manova_global": "MANOVA: global effects", "t_corr_pointbiserial": "Point-biserial correlation", "t_reg_single": "Regression: one coefficient", "t_means_paired": "Paired means (t test)", "t_means_two": "Two independent means (t test)", "t_wilcoxon_signed_pairs": "Wilcoxon signed-rank (pairs)", "t_wilcoxon_signed_one": "Wilcoxon signed-rank (one sample)", "t_wmw": "Wilcoxon–Mann–Whitney (two groups)", "t_means_one": "One mean vs constant (t test)", "t_generic": "Generic t test", "chi2_gof": "Goodness of fit / contingency tables", "chi2_var_one": "One variance vs constant", "chi2_generic": "Generic χ² test", "z_corr_two_indep": "Two independent correlations", "z_prop_two": "Two independent proportions", "z_generic": "Generic z test", "z_logistic": "Logistic regression", "z_poisson": "Poisson regression"};
  let { pilot = null, version = '' } = $props();   // pilot: { label, levels, groups: [count rows per level], paired }

  let family = $state('t'), testId = $state('t_means_two'), analysis = $state('apriori');
  const test = $derived(getTest(testId));
  const famTests = $derived(TESTS.filter(t => t.family === family));
  const analyses = $derived(ANALYSES.filter(a => test.analyses.includes(a.id)));
  let values = $state({});
  // keep values valid for the chosen test and analysis (start from G*Power's defaults, keep what still applies)
  let lastKey = '';
  $effect(() => {
    const key = `${testId}|${analysis}`;
    if (key === lastKey) return; lastKey = key;
    const def = test.defaults(analysis), keep = {};
    for (const i of test.inputsFor(analysis)) keep[i.key] = values[i.key] !== undefined && lastTest === testId ? values[i.key] : def[i.key];
    values = keep; lastTest = testId;
  });
  let lastTest = '';
  function pickFamily(f) { family = f; const t = TESTS.find(x => x.family === f); testId = t.id; if (!t.analyses.includes(analysis)) analysis = t.analyses[0]; }
  function pickTest(id) { testId = id; const t = getTest(id); if (!t.analyses.includes(analysis)) analysis = t.analyses[0]; }

  // computed from the inputs once typing pauses (exact tests can take a second per evaluation)
  let settled = $state({}), settledKey = '';
  $effect(() => {
    const v = $state.snapshot(values), k = `${test?.id}|${analysis}`;
    if (k !== settledKey) { settledKey = k; settled = v; return; }   // a new test or analysis shows at once
    const t = setTimeout(() => { settled = v; }, 250); return () => clearTimeout(t);
  });
  // one-sentence answer above the parameter tables, as on the simulation page
  const headline = $derived.by(() => {
    const r = result;
    if (!r || r.error || !Number.isFinite(r.power)) return null;
    const effIn = test.inputs?.find(i => i.isEffect), eff = (effIn?.label || 'effect size').replace(/^Effect size /, '');
    const p2 = v => Number(v).toFixed(2), a = fmt(r.alpha);
    const sizes = r.n1 != null ? (r.n1 === r.n2 ? `${r.n1} per group (${r.N} in total)` : `n1 = ${r.n1} and n2 = ${r.n2} (${r.N} in total)`) : r.N != null ? `N = ${r.N}` : '';
    if (analysis === 'apriori') return { big: r.n1 != null ? (r.n1 === r.n2 ? `${r.n1}` : `${r.n1} + ${r.n2}`) : `${r.N}`, unit: r.n1 != null ? (r.n1 === r.n2 ? 'per group' : 'samples') : 'in total', text: `${sizes} give ${p2(r.power)} power for ${eff} = ${fmt(r.effect)} at α = ${a}.`,
      rest: `${r.n1 != null ? `(${r.N} in total) ` : ''}give${r.n1 == null ? 's' : ''} ${p2(r.power)} power for ${eff} = ${fmt(r.effect)} at α = ${a}.` };
    if (analysis === 'posthoc') return { big: p2(r.power), unit: 'power', text: `Power is ${p2(r.power)} with ${sizes}, ${eff} = ${fmt(r.effect)} and α = ${a}.` };
    if (analysis === 'sensitivity') return { big: fmt(r.effect), unit: `smallest detectable ${eff}`, text: `With ${sizes}, the smallest ${eff} detected with ${p2(r.power)} power at α = ${a} is ${fmt(r.effect)}.` };
    if (analysis === 'criterion') return { big: fmt(r.alpha), unit: 'required α', text: `α = ${a} gives ${p2(r.power)} power with ${sizes} and ${eff} = ${fmt(r.effect)}.` };
    return { big: `α ${a}`, unit: `power ${p2(r.power)}`, text: `With ${sizes} and ${eff} = ${fmt(r.effect)}, the β/α ratio gives α = ${a} and power ${p2(r.power)}.` };
  });
  // screen readers hear the main result once typing pauses, not every intermediate value
  let status = $state('');
  let statusTimer;
  $effect(() => {
    const r = result;
    const text = !r ? '' : r.error ? `No result: ${r.error}` : headline?.text || '';
    clearTimeout(statusTimer); statusTimer = setTimeout(() => status = text, 600);
    return () => clearTimeout(statusTimer);
  });
  const result = $derived.by(() => {
    if (!test || !Object.keys(settled).length) return null;
    try { return test.compute(analysis, settled); } catch (e) { return { error: e.message }; }
  });
  // trailing zeros are dropped by the Number round trip, never from an exponent (1e-10 stays 1e-10)
  const fmt = v => typeof v !== 'number' ? String(v) : !Number.isFinite(v) ? '—' : Number.isInteger(v) ? String(v) : Math.abs(v) >= 1000 ? v.toFixed(1) : String(Number(v.toPrecision(Math.abs(v) < 1e-3 ? 3 : 6)));

  // ---- X-Y plot for a range of values: power vs total sample size, one curve per effect size ----
  const sampleKind = $derived(test?.sample?.kind || 'none');
  const curves = $derived.by(() => {
    if (!result || result.error || sampleKind === 'none') return [];
    const base = settled, eff = test.effect.key, a = result.alpha ?? base.alpha;
    const N0 = result.N || (result.n1 + result.n2) || 50, Nmax = Math.max(20, Math.ceil(N0 * 2));
    const ratio = result.n1 && result.n2 ? result.n2 / result.n1 : (base.ratio || 1);
    const conv = test.effect.conventions || {}, e0 = result.effect ?? base[eff];
    const effs = [...new Set([e0, conv.small, conv.medium, conv.large].filter(v => Number.isFinite(v)))].slice(0, 4);
    const cols = ['var(--g1)', 'var(--g2)', 'var(--g3)', 'var(--g4)'];
    const step = Math.max(1, Math.round(Nmax / 40));
    return effs.map((e, k) => {
      const pts = [];
      for (let N = Math.max(4, step); N <= Nmax; N += step) {
        const v = { ...base, [eff]: e, alpha: a };
        if (sampleKind === 'groups') { v.n1 = Math.max(2, Math.round(N / (1 + ratio))); v.n2 = Math.max(2, N - v.n1); } else v.N = N;
        let p; try { p = test.powerAt(v); } catch { p = NaN; }
        if (Number.isFinite(p)) pts.push({ x: N, n: N, power: p, ci: [p, p] });
      }
      return { id: k, label: `${test.effect.name ?? eff} = ${fmt(e)}${k === 0 ? ' (current)' : ''}`, color: cols[k], points: pts };
    });
  });

  // ---- Determine effect size ----
  let showDet = $state(false);
  let det = $state({ m1: 0, m2: 1, sd1: 1, sd2: 1, md: 1, sdd: 1, rho: 0.5, means: '0, 0.5, 1', sd: 1, eta2: 0.06, V: 0.3, rows: 2, cols: 2, R2: 0.13, R2r: 0.1, p1: 0.5, p2: 0.65, metric: 'shannon' });
  const effName = $derived(test?.effect?.name || '');
  const pilotEff = $derived.by(() => {
    if (!pilot || !showDet) return null;
    const vals = pilot.groups.map(rows => rows.map(r => alphaOf(r, det.metric)).filter(Number.isFinite));
    try { return alphaEffect(vals, pilot.paired); } catch { return null; }
  });
  function setEffect(v) { if (Number.isFinite(v)) values = { ...values, [test.effect.key]: +v.toPrecision(6) }; }

  // ---- protocol (G*Power's "Protocol of power analyses") ----
  let protocol = $state([]);
  function addProtocol() {
    if (!result || result.error) return;
    const inp = test.inputsFor(analysis).map(i => { const v = values[i.key]; const o = i.options?.find(x => x.value === v); return [i.label, o ? o.label : fmt(v)]; });
    const w = Math.max(...[...inp, ...result.outputs.map(o => [o.label])].map(x => x[0].length)) + 2;
    const row = ([a, b]) => `\t${a.padEnd(w)}= ${b}`;
    protocol = [...protocol, [`[${new Date().toLocaleString()}] Nbiome ${version}`, `${FAMILIES.find(f => f.id === family).label} - ${test.label}`,
      `Analysis:\t${ANALYSES.find(a => a.id === analysis).label}`, 'Input:', ...inp.map(row), 'Output:', ...result.outputs.map(o => row([o.label, fmt(o.value)]))].join('\n')];
  }
  let copied = $state(false);
  // "Clear" can be undone for a few seconds
  let cleared = $state(null), clearTimer;
  function clearProtocol() { cleared = protocol; protocol = []; clearTimeout(clearTimer); clearTimer = setTimeout(() => cleared = null, 8000); }
  function undoClear() { if (cleared) protocol = cleared; cleared = null; clearTimeout(clearTimer); }
  async function copyProtocol() { try { await navigator.clipboard.writeText(protocol.join('\n\n')); copied = true; setTimeout(() => copied = false, 1500); } catch {} }
</script>

<main class="layout">
  <form class="settings" onsubmit={e => { e.preventDefault(); addProtocol(); }} novalidate>
    <fieldset>
      <legend><span class="step">1</span>Test</legend>
      <label class="field"><span>Test family</span>
        <select value={family} onchange={e => pickFamily(e.currentTarget.value)}>{#each FAMILIES as f}<option value={f.id}>{f.label}</option>{/each}</select></label>
      <label class="field"><span>Statistical test</span>
        <select value={testId} onchange={e => pickTest(e.currentTarget.value)}>{#each famTests as t}<option value={t.id} title={t.label}>{SHORT[t.id] || t.label}</option>{/each}</select></label>
      <label class="field"><span>Type of power analysis</span>
        <select bind:value={analysis}>{#each analyses as a}<option value={a.id}>{a.label}</option>{/each}</select></label>
      {#if ANALYSES.find(a => a.id === analysis)?.given}<p class="note">Given {ANALYSES.find(a => a.id === analysis).given}.</p>{/if}
      {#if test.notes}<p class="note">{test.notes}</p>{/if}
    </fieldset>

    <fieldset>
      <legend><span class="step">2</span>Input parameters</legend>
      {#each test.inputsFor(analysis) as i (i.key)}
        <label class="field"><span>{i.label}</span>
          {#if i.type === 'select'}
            <select value={values[i.key]} onchange={e => { const o = i.options.find(x => String(x.value) === e.currentTarget.value); values = { ...values, [i.key]: o ? o.value : e.currentTarget.value }; }}>
              {#each i.options as o}<option value={o.value}>{o.label}</option>{/each}
            </select>
          {:else}
            <input type="number" use:stepper={{ step: stepFor(i), min: i.min, max: i.max, int: i.type === 'int' }} value={values[i.key]} oninput={e => { const v = e.currentTarget.valueAsNumber; values = { ...values, [i.key]: !Number.isFinite(v) ? NaN : i.type === 'int' ? Math.round(v) : v }; }} />
          {/if}
        </label>
        {#if i.conventions}
          <div class="conv">{#each Object.entries(i.conventions) as [k, v]}<button type="button" class="chip" onclick={() => values = { ...values, [i.key]: v }}>{k} {v}</button>{/each}
            {#if i.key === test.effect.key}<button type="button" class="chip det" onclick={() => showDet = !showDet}>{showDet ? 'Close' : 'Determine…'}</button>{/if}</div>
        {/if}
      {/each}
      {#if showDet}
        <div class="detbox">
          <p class="field-title">Determine effect size {effName}</p>
          {#if pilot && ['d', 'dz', 'f'].includes(effName)}
            <label class="field"><span>From the pilot data ({pilot.label}): alpha diversity</span>
              <select bind:value={det.metric}>{#each Object.entries(ALPHA) as [k, a]}<option value={k}>{a.label}</option>{/each}</select></label>
            {#if pilotEff}
              <p class="note">{pilotEff.stats.map((s, g) => `${pilot.levels[g]}: ${s.mean.toFixed(3)} ± ${s.sd.toFixed(3)} (n = ${s.n})`).join('; ')}.</p>
              {@const v = effName === 'dz' ? pilotEff.dz : effName === 'd' ? pilotEff.d : pilotEff.f}
              {#if Number.isFinite(v)}<button type="button" class="secondary" onclick={() => setEffect(v)}>Use {effName} = {v.toFixed(3)}</button>
              {:else}<p class="note">{effName === 'dz' ? 'd_z needs a paired design (choose a subject column on the simulation page).' : effName === 'd' ? 'd needs exactly two groups.' : ''}</p>{/if}
            {/if}
          {/if}
          {#if effName === 'd'}
            <div class="pair"><label class="field"><span>Mean group 1</span><input type="number" use:stepper={{ step: 0.1 }} bind:value={det.m1} /></label><label class="field"><span>Mean group 2</span><input type="number" use:stepper={{ step: 0.1 }} bind:value={det.m2} /></label></div>
            <div class="pair"><label class="field"><span>SD group 1</span><input type="number" use:stepper={{ step: 0.1, min: 0 }} bind:value={det.sd1} /></label><label class="field"><span>SD group 2</span><input type="number" use:stepper={{ step: 0.1, min: 0 }} bind:value={det.sd2} /></label></div>
            <button type="button" class="secondary" onclick={() => setEffect(es.dFromMeans(det.m1, det.m2, det.sd1, det.sd2))}>Calculate and use d</button>
          {:else if effName === 'dz'}
            <div class="pair"><label class="field"><span>Mean of differences</span><input type="number" use:stepper={{ step: 0.1 }} bind:value={det.md} /></label><label class="field"><span>SD of differences</span><input type="number" use:stepper={{ step: 0.1, min: 0 }} bind:value={det.sdd} /></label></div>
            <button type="button" class="secondary" onclick={() => setEffect(es.dzFromDiff(det.md, det.sdd))}>Calculate and use dz</button>
          {:else if effName === 'f'}
            <label class="field"><span>Group means (comma separated)</span><input type="text" bind:value={det.means} /></label>
            <div class="pair"><label class="field"><span>SD within groups</span><input type="number" use:stepper={{ step: 0.1, min: 0 }} bind:value={det.sd} /></label><label class="field"><span>or partial η²</span><input type="number" use:stepper={{ step: 0.01, min: 0, max: 1 }} bind:value={det.eta2} /></label></div>
            <div class="conv"><button type="button" class="secondary" onclick={() => setEffect(es.fFromMeans(det.means.split(',').map(Number), det.sd))}>Use f from means</button>
              <button type="button" class="secondary" onclick={() => setEffect(es.fFromEta2(det.eta2))}>Use f from η²</button></div>
          {:else if effName === 'f2' || effName === 'f²'}
            <div class="pair"><label class="field"><span>R² (full model)</span><input type="number" use:stepper={{ step: 0.01, min: 0, max: 1 }} bind:value={det.R2} /></label><label class="field"><span>R² (reduced, for increase)</span><input type="number" use:stepper={{ step: 0.01, min: 0, max: 1 }} bind:value={det.R2r} /></label></div>
            <div class="conv"><button type="button" class="secondary" onclick={() => setEffect(es.f2FromR2(det.R2))}>Use f² from R²</button>
              <button type="button" class="secondary" onclick={() => setEffect(es.f2FromR2Increase(det.R2, det.R2r))}>Use f² from R² increase</button></div>
          {:else if effName === 'h'}
            <div class="pair"><label class="field"><span>Proportion 1</span><input type="number" use:stepper={{ step: 0.05, min: 0, max: 1 }} bind:value={det.p1} /></label><label class="field"><span>Proportion 2</span><input type="number" use:stepper={{ step: 0.05, min: 0, max: 1 }} bind:value={det.p2} /></label></div>
            <button type="button" class="secondary" onclick={() => setEffect(es.hFromProportions(det.p1, det.p2))}>Calculate and use h</button>
          {:else if effName === 'w'}
            <label class="field"><span>Cramér's V</span><input type="number" use:stepper={{ step: 0.05, min: 0, max: 1 }} bind:value={det.V} /></label>
            <div class="pair"><label class="field"><span>Rows</span><input type="number" use:stepper={{ step: 1, min: 2, int: true }} bind:value={det.rows} /></label><label class="field"><span>Columns</span><input type="number" use:stepper={{ step: 1, min: 2, int: true }} bind:value={det.cols} /></label></div>
            <button type="button" class="secondary" onclick={() => setEffect(es.wFromCramersV(det.V, det.rows, det.cols))}>Use w = V·√(min(rows, columns) − 1)</button>
          {:else}
            <p class="note">Enter {test.effect.label} directly; conventions are shown above.</p>
          {/if}
        </div>
      {/if}
    </fieldset>
  </form>

  <p class="visually-hidden" role="status">{status}</p>
  <article class="report" id="report" tabindex="-1">
    <header class="report-head">
      <div><h1>Classical power report</h1><p class="sub">{FAMILIES.find(f => f.id === family)?.label}: {test.label}. Results update as you type.</p></div>
    </header>
    {#if result?.error}<p class="error" role="alert">{result.error}</p>{/if}
    {#if result?.warning}<p class="caution" role="note">The {result.warning}: the target cannot be met at any practical α, so the α shown is only the search limit.</p>{/if}
    {#if result && !result.error}
      {#if headline}<div class="verdict"><p class="big"><span class="num">{headline.big}</span> {headline.unit}</p><p>{headline.rest || headline.text}</p></div>{/if}
      <section class="block">
        <div class="gpower">
          <dl><dt class="gp-head">Input parameters</dt>
            <div><dt>Analysis</dt><dd>{ANALYSES.find(a => a.id === analysis)?.label.split(':')[0]}</dd></div>
            {#each test.inputsFor(analysis) as i}{@const v = values[i.key]}{@const o = i.options?.find(x => x.value === v)}<div><dt>{i.label}</dt><dd>{o ? o.label : fmt(v)}</dd></div>{/each}
          </dl>
          <dl><dt class="gp-head">Output parameters</dt>{#each result.outputs as o}<div><dt>{o.label}</dt><dd>{fmt(o.value)}</dd></div>{/each}</dl>
        </div>
        <div class="classical-figs">
        {#if result.dist}
          <Figure title="Central and noncentral distributions" data={() => { const [lo, hi] = distRange(result.dist), disc = result.dist.kind === 'binom'; const xs = disc ? Array.from({ length: Math.ceil(hi) - Math.max(0, Math.floor(lo)) + 1 }, (_, i) => Math.max(0, Math.floor(lo)) + i) : Array.from({ length: 201 }, (_, i) => lo + (hi - lo) * i / 200); return xs.map(x => ({ x, h0: distDensity(result.dist, 'h0', x), h1: distDensity(result.dist, 'h1', x) })); }}>
            <AnalyticDistPlot dist={result.dist} alpha={result.actualAlpha ?? result.alpha ?? values.alpha} power={result.power} />
            {#snippet caption()}Central (H0) and noncentral (H1) distributions of the test statistic with the critical value{(result.dist?.crit || []).filter(c => c != null).length > 1 ? 's' : ''}; shaded: α and β = 1 − power. Hover over the curves for their values.{/snippet}
          </Figure>
        {/if}
        {#if curves.length}
          <Figure title="Power by total sample size" data={() => curves.flatMap(c => c.points.map(p => ({ curve: c.label, total_n: p.n ?? p.x, power: p.power })))}>
            <PowerChart runs={curves} target={values.power ?? result.power ?? 0.8} metric="Power" xlabel="Total sample size" />
            {#snippet caption()}Power as a function of total sample size for the current effect size and Cohen's conventions (α = {fmt(result.alpha ?? values.alpha)}{sampleKind === 'groups' ? `, allocation ratio ${fmt(result.n1 && result.n2 ? result.n2 / result.n1 : (values.ratio || 1))}` : ''}). Hover over a point for its value.{/snippet}
          </Figure>
        {/if}
        </div>
      </section>
    {/if}
    <section class="block">
      <h2>Protocol of power analyses</h2>
      <div class="conv"><button type="button" class="secondary" disabled={!result || result.error} onclick={addProtocol}>Add this analysis to the protocol</button>
        {#if protocol.length}<button type="button" class="secondary" onclick={copyProtocol}>{copied ? 'Copied' : 'Copy protocol'}</button><button type="button" class="secondary" onclick={clearProtocol}>Clear</button>{/if}</div>
      {#if cleared}<p class="note" role="status">Protocol cleared. <button type="button" class="inline-link" onclick={undoClear}>Undo</button></p>{/if}
      {#if protocol.length}<pre class="protocol">{protocol.join('\n\n')}</pre>
      {:else if !cleared}<p class="note">No analyses recorded yet.</p>{/if}
    </section>
  </article>
</main>

<style>
  .conv { display: flex; flex-wrap: wrap; gap: 6px; margin-top: 6px; }
  .chip { font: 500 0.8rem var(--sans); padding: 3px 9px; border-radius: 999px; border: 1px solid var(--rule); background: var(--panel); color: var(--ink-2); cursor: pointer; }
  .chip:hover { border-color: var(--violet); color: var(--violet); }
  .chip.det { border-color: var(--violet); color: var(--violet); }
  .detbox { margin-top: 12px; padding: 10px 12px; border: 1px solid var(--rule); border-radius: 8px; background: var(--panel); }
  .detbox .secondary { margin-top: 8px; }
</style>
