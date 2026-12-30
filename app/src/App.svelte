<script>
  import PowerChart from './components/PowerChart.svelte';
  import PcoaPlot from './components/PcoaPlot.svelte';
  import CompositionBars from './components/CompositionBars.svelte';
  import UploadPanel from './components/UploadPanel.svelte';
  import DetectionPlot from './components/DetectionPlot.svelte';
  import FDistPlot from './components/FDistPlot.svelte';
  import ClassicalPower from './components/ClassicalPower.svelte';
  import Figure from './components/Figure.svelte';
  import Section from './components/Section.svelte';
  import BoxPlot from './components/BoxPlot.svelte';
  import ScatterPlot from './components/ScatterPlot.svelte';
  import TilePlot from './components/TilePlot.svelte';
  import NeededChart from './components/NeededChart.svelte';
  import { setAll, fold, theme, setTheme } from './lib/ui.svelte.js';
  import { compareGroups, fmtP as fmtPv } from './lib/grouptests.js';
  import { stepper } from './lib/stepper.js';
  import { tick as nextRender } from 'svelte';
  import { parseNewick, unifracContext } from './lib/phylo.js';
  import { depthGroups, alphaPanels, prevalenceAbundance, taxonPanels, taxonTests, pilotVolcano, jointPcoa, distanceSets, categorise, pilotSubset, levelIndex } from './lib/insights.js';
  import { cohenF } from './lib/stats.js';
  import { runPower, runDA, checkSettings, isMissing, runPilot, groupSummary, covariateInfo, prepareGroups, METHODS, DISTANCES } from './lib/engine.js';
  import { runStated, statedBlock, refCap, STATED_EFFECTS } from './lib/stated_engine.js';
  import { WEBKIT_NO_R, WEBKIT_R_NOTE } from './lib/webr-config.js';
  import { safeguard, omegaFromCohenF, pocockNominal, fmtNominal, MAX_LOOKS } from './lib/stated.js';
  import { DA_TESTS } from './lib/rtest.js';
  import { preprocess } from './lib/prep.js';

  const VERSION = '0.4 preview';
  const EXAMPLES = [
    { id: 'hmp_stool', label: 'HMP stool, female vs male' },
    { id: 'hmp_visits', label: 'HMP stool, visit 1 vs visit 2 (paired)' },
    { id: 'china', label: 'China, Yunnan vs Guangxi (Zhang 2015)' },
    { id: 'spain_ibs', label: 'Spain, healthy vs IBS (Pozuelo 2015)' },
    { id: 'goodrich', label: 'TwinsUK, lean vs obese (Goodrich 2014)' },
    { id: 'baxter', label: 'Colorectal cancer, 16S (Baxter 2016)' },
    { id: 'schubert', label: 'C. difficile infection (Schubert 2014)' },
    { id: 'yachida', label: 'Colorectal cancer, shotgun (Yachida 2019)' },
  ];
  const METHOD_INFO = {
    auto: { text: 'Resamples the pilot up to half the smallest group, which keeps its real effect. Beyond that, adds the effect you plan for to real reference samples.', where: 'Browser, seconds to a minute' },
    resample: { text: 'Draws real samples without replacement. Closest to your data, but n cannot exceed the pilot groups.', where: 'Browser, seconds' },
    stated: { text: 'Draws both groups from one set of real reference samples and adds the planned effect to one of them. In tests on 7 cohorts it came within 1 to 6 points of the observed power on average; it is less accurate at very small n when the effect is very large.', where: 'Browser, seconds to a minute' },
    dm: { text: 'Dirichlet-multinomial model, fitted to each pilot group by method of moments. An upper bound: it overstated power most of all.', where: 'Browser, seconds' },
    sd2: { text: 'Zero-inflated log-normal model with taxon correlations, fitted to each pilot group. An upper bound.', where: 'R in the browser, a few minutes' },
    midas: { text: 'Keeps taxon correlations and sparsity, fitted to each pilot group. An upper bound.', where: 'R in the browser, under a minute' },
  };
  // the same models for differential abundance, where they are fitted to the reference group only (no pilot-noise bias)
  const METHOD_INFO_DA = {
    dm: { text: 'Dirichlet-multinomial model, fitted by method of moments. Known to overestimate power.' },
    sd2: { text: 'Zero-inflated log-normal model with taxon correlations. The most realistic simulator.' },
    midas: { text: 'Keeps taxon correlations and sparsity, with a fast fit.' },
  };
  const MODEL_BASED = ['dm', 'sd2', 'midas'];
  // How well the pilot omega^2 predicts power: 630 calibration pilots (m = 10, 20, 30 per group) from 7 cohorts,
  // paper/R/18_alternatives.R option 2 (summary_option2_*.csv). Update together with the paper.
  const PILOT_OMEGA_CHECK = 'In tests on 630 pilots of 10, 20 and 30 samples per group from 7 public cohorts (averaged over cohorts), planning with the safeguard ω² understated power by 10 to 12 points on average, and overstated it by more than 10 points in only 2 to 6% of estimates (models fitted to the two pilot groups: 73 to 86%). The point estimate was about right on average (mean error +4.8, +0.5 and 0.0 points for pilots of 10, 20 and 30) but typically off by 18, 13 and 10 points. The 80% range contained the true power in 74 to 76% of estimates and was 55, 41 and 33 points wide.';
  // bundled cohorts that can serve as the reference set of the stated-effect design (control-type samples only)
  const REF_COHORTS = [
    { id: 'hmp_stool', level: null, label: 'HMP stool, healthy US adults' },
    { id: 'goodrich', level: 'H', label: 'TwinsUK, lean' },
    { id: 'baxter', level: 'H', label: 'Baxter, healthy' },
    { id: 'schubert', level: 'H', label: 'Schubert, healthy' },
    { id: 'yachida', level: 'control', label: 'Yachida, controls (shotgun)' },
  ];
  const TEST_INFO = {
    ancombc2: { text: 'Bias-corrected log-linear model for compositional data, with a sensitivity filter for pseudocount choice.', where: 'R in the browser, about 4 s per dataset' },
    maaslin3: { text: 'Linear models on log relative abundance, tested against the median coefficient to correct for compositionality.', where: 'R in the browser, about 3 s per dataset' },
    wilcox: { text: 'Rank-sum test on centred log-ratio values. A fast baseline; it does not adjust for compositional bias.', where: 'Browser, seconds' },
  };
  // data colours are theme tokens (app.css --g1…--g8), so they stay readable in dark mode; exports resolve them in the light theme
  const GROUP_COLORS = ['var(--g1)', 'var(--g2)', 'var(--g3)', 'var(--g4)', 'var(--g5)', 'var(--g6)', 'var(--g7)', 'var(--g8)'];
  const MAX_GROUPS = GROUP_COLORS.length;
  const RUN_COLORS = ['var(--g1)', 'var(--g2)', 'var(--g3)', 'var(--g4)', 'var(--g5)', 'var(--g6)'];
  const cores = typeof navigator !== 'undefined' ? navigator.hardwareConcurrency || 4 : 4;

  // ---- data ----
  let source = $state('upload');
  let rawDs = $state.raw(null), loadError = $state('');
  const dataLoading = $derived(!rawDs && !loadError && source !== 'upload');
  let prep = $state({ minDepth: 1000, rarefy: false, rarefyDepth: 0, rank: 'feature', minPrevalence: 0, seed: 1 });
  const ds = $derived(rawDs ? preprocess(rawDs, prep) : null);
  let variable = $state(''), chosen = $state([]), refLevel = $state(''), covariates = $state([]), subject = $state('');   // subject: '' = independent groups
  // levels[0] is the reference group
  const groups = $derived(ds && variable && ds.meta[variable] ? groupSummary(ds, variable) : []);
  const levels = $derived(chosen.includes(refLevel) ? [refLevel, ...chosen.filter(l => l !== refLevel)] : chosen);
  // usable covariates: other metadata columns, typed from the samples in the chosen groups
  const covOptions = $derived.by(() => {
    if (!ds || !variable || !ds.meta[variable]) return [];
    const inSel = ds.meta[variable].map(v => levels.includes(String(v)));
    return Object.keys(ds.meta).filter(c => c !== variable)
      .map(c => ({ name: c, ...covariateInfo(ds.meta[c].filter((_, i) => inSel[i])) })).filter(c => c.usable);
  });
  const covActive = $derived(covariates.filter(c => covOptions.some(o => o.name === c) && c !== subject));
  // "Compare by": columns with 2 to 30 groups (others, such as subject IDs or ages, stay available as covariates
  // or subject IDs)
  const compareVars = $derived(ds ? Object.keys(ds.meta).filter(v => { const g = groupSummary(ds, v).length; return g >= 2 && g <= 30; }) : []);
  // subject column candidates: columns whose values recur across the chosen levels but (mostly) once per level,
  // ranked by how ID-like they are (name, then share of values found at more than one level)
  const subjectOptions = $derived.by(() => {
    if (!ds || !variable || levels.length < 2) return [];
    const lv = ds.meta[variable].map(String);
    return Object.keys(ds.meta).filter(c => c !== variable).map(c => {
      const per = new Map();   // value -> Map(level -> count)
      ds.meta[c].forEach((v, i) => { if (isMissing(v) || !levels.includes(lv[i])) return; const m = per.get(v) || new Map(); m.set(lv[i], (m.get(lv[i]) || 0) + 1); per.set(v, m); });
      const vals = [...per.values()];
      if (vals.length < 4) return null;
      const across = vals.filter(m => m.size >= 2).length / vals.length;
      const cells = vals.flatMap(m => [...m.values()]), once = cells.filter(x => x === 1).length / cells.length;
      const named = /subject|participant|patient|host|individual|donor|person|^id$|_id$|^id_|sid$/i.test(c);
      return across >= 0.2 && once >= 0.8 ? { c, score: (named ? 1 : 0) + across } : null;
    }).filter(Boolean).sort((a, b) => b.score - a.score).map(x => x.c);
  });
  const subjectN = $derived.by(() => {
    if (!ds || !subject || !ds.meta[subject]) return 0;
    const sets = levels.map(l => new Set(ds.meta[subject].filter((_, i) => String(ds.meta[variable][i]) === l)));
    return sets.length ? [...sets[0]].filter(x => sets.every(st => st.has(x))).length : 0;
  });
  const numericCov = $derived(covActive.some(c => covOptions.find(o => o.name === c)?.type === 'numeric'));
  // which simulators the design allows: paired and numeric covariates need resampling; the stated-effect design needs
  // PERMANOVA on Bray–Curtis with two independent groups and no covariates
  const statedWhy = $derived(statedBlock({ analysis: cfg.analysis, dist: cfg.dist, levels, covariates: covActive, subject }));
  const simAllowed = id => METHODS[id]?.permOnly ? !statedWhy : id === 'resample' || (!subject && !numericCov && !(WEBKIT_NO_R && METHODS[id]?.engine === 'r'));
  // WebKit: the R-based DA tests are off (webr-config.js); fall back to the Wilcoxon test
  $effect(() => { if (WEBKIT_NO_R && DA_TESTS[cfg.daTest]?.engine === 'r') cfg.daTest = 'wilcox'; });
  // a stated-effect method put aside while it is unavailable (e.g. differential abundance), restored when it is back
  let stashedMethod = null;
  $effect(() => {
    const m = cfg.method;
    if (!simAllowed(m)) { if (METHODS[m]?.permOnly) stashedMethod = m; cfg.method = 'resample'; }
    else if (stashedMethod && m === 'resample' && simAllowed(stashedMethod)) { cfg.method = stashedMethod; stashedMethod = null; }
  });
  $effect(() => { if (cfg.analysis === 'da' && cfg.powerType === 'sequential') cfg.powerType = 'apriori'; });
  function toggleGroup(g, on) {
    const order = groups.map(x => x[0]);
    chosen = order.filter(l => l === g ? on : chosen.includes(l));
    if (!chosen.includes(refLevel)) refLevel = chosen[0] || '';
  }
  function toggleCov(c, on) {
    covariates = on ? [...covariates, c] : covariates.filter(x => x !== c);
    if (on) { if (!simAllowed(cfg.method)) cfg.method = 'resample'; if (cfg.daTest === 'wilcox') cfg.daTest = 'ancombc2'; }
  }
  const depthQuantiles = $derived.by(() => {
    if (!rawDs) return null;
    const d = rawDs.counts.map(r => r.reduce((a, b) => a + b, 0)).sort((a, b) => a - b), q = p => d[Math.min(d.length - 1, Math.floor(p * d.length))];
    return { min: d[0], q10: q(0.1), median: q(0.5) };
  });

  // ---- settings ----
  let cfg = $state({ method: 'auto', dist: 'bray', perms: 999, reps: 100, alpha: 0.05, target: 0.8, ratio: 1,
    // stated-effect design (stated_engine.js) and sequential designs
    daTaxaCap: 0, statedEffect: 'safeguard', statedOmega2: 0.01, statedF: 0.1, statedRef: 'pooled', seqMax: 50, seqStep: 10, seqDesign: 'pocock', ipFirst: 10, ipStep: 5,
    nFrom: 5, nTo: 50, nStep: 5, stopAtTarget: true, maxMinutes: 30, taxaCap: 200, sd2Exact: false, seed: 1, workers: Math.max(1, cores - 1),
    // differential abundance
    powerType: 'apriori', effect: 100, nFixed: 20, daEffect: 'spike', pilotMinFC: 2, spikeKind: 'abundance', rSimInstances: 2,
    analysis: 'permanova', daTest: 'ancombc2', fc: 2, spikeShare: 0.1, spikeMinPrev: 0.25, testPrev: 0.1, daReps: 20,
    rInstances: Math.max(1, Math.min(4, Math.floor(cores / 3))) });
  const isDA = $derived(cfg.analysis === 'da');
  let page = $state('sim');   // 'sim': microbiome simulation; 'classical': G*Power tests
  // pilot groups for the classical calculator's "Determine from pilot data" (aligned by subject when paired)
  const pilotForClassical = $derived.by(() => {
    if (!ds || levels.length < 2 || !ds.meta[variable]) return null;
    const lv = levels;
    if (subject && ds.meta[subject]) {
      const at = lv.map(l => { const m = new Map(); ds.meta[variable].forEach((v, i) => { if (String(v) === l && !m.has(String(ds.meta[subject][i]))) m.set(String(ds.meta[subject][i]), i); }); return m; });
      const subj = [...at[0].keys()].filter(x => at.every(m => m.has(x)));
      return { label: `${rawDs.label}, ${variable}`, levels: lv, paired: true, groups: at.map(m => subj.map(x => ds.counts[m.get(x)])) };
    }
    return { label: `${rawDs.label}, ${variable}`, levels: lv, paired: false, groups: lv.map(l => ds.counts.filter((_, i) => String(ds.meta[variable][i]) === l)) };
  });
  // G*Power's types of power analysis
  const POWER_TYPES = {
    apriori: 'A priori: compute required sample size',
    posthoc: 'Post hoc: compute achieved power',
    sensitivity: 'Sensitivity: compute required effect size',
    sequential: 'Batches: sequential looks or an internal pilot',
  };
  const statedRun = c => c.analysis !== 'da' && (METHODS[c.method]?.permOnly || c.powerType === 'sequential');
  const xInfo = c => c.powerType === 'sensitivity'
    ? (c.analysis === 'da' ? { label: 'Fold change', fmt: v => `${+(+v).toFixed(2)}×` } : statedRun(c) ? { label: 'Effect size ω²', fmt: v => String(+(+v).toPrecision(3)) } : { label: 'Mixing share w', fmt: v => `${Math.round(v * 100)}%` })
    : { label: 'Samples per group', fmt: v => String(v) };
  // ---- stated-effect design: effect, reference set and its cap ----
  const statedMode = $derived(!isDA && (METHODS[cfg.method]?.permOnly || cfg.powerType === 'sequential'));
  const pilotJack = $derived(pilot?.permanova?.jack && pilot.dist === 'bray' ? safeguard(pilot.permanova.jack) : null);
  const plannedOmega = $derived(cfg.statedEffect === 'safeguard' ? pilotJack?.safeguard : cfg.statedEffect === 'point' ? pilotJack?.w2 : cfg.statedEffect === 'cohenf' ? omegaFromCohenF(+cfg.statedF || 0) : +cfg.statedOmega2);
  // bundled cohorts as reference sets, loaded on choice and preprocessed like the pilot
  let cohort = $state.raw(null), cohortError = $state('');
  const cohortFiles = new Map();
  async function loadCohort(choice, p) {
    const c = REF_COHORTS.find(x => `ex:${x.id}` === choice); if (!c) return null;
    if (!cohortFiles.has(c.id)) { const j = await (await fetch(`data/${c.id}.json`)).json(); j.counts = j.counts.map(r => Int32Array.from(r)); cohortFiles.set(c.id, j); }
    const j = cohortFiles.get(c.id), d = preprocess(j, { ...p, rank: j.taxonomy?.ranks.includes(p.rank) ? p.rank : 'feature' }), v = j.default.var;
    const rows = d.counts.filter((r, i) => (c.level == null || String(d.meta[v][i]) === c.level) && r.some(x => x > 0));
    return { id: c.id, rows, N: rows.length, key: `${c.id}|${c.level}|${JSON.stringify(p)}`, label: `${c.label} (${rows.length} samples from the bundled ${j.label} data)` };
  }
  let cohortToken = 0;
  $effect(() => {
    const choice = cfg.statedRef, p = { ...prep }, token = ++cohortToken;
    if (!choice?.startsWith('ex:')) { cohort = null; cohortError = ''; return; }
    loadCohort(choice, p).then(c => { if (token === cohortToken) { cohort = c; cohortError = ''; } }).catch(e => { if (token === cohortToken) { cohort = null; cohortError = `Could not load the cohort: ${e.message}`; } });
  });
  const refN = $derived(cfg.statedRef?.startsWith('ex:') ? cohort?.N ?? 0 : pilot?.sizes ? (cfg.statedRef === 'group' ? pilot.sizes[0] : pilot.sizes.reduce((a, b) => a + b, 0)) : 0);
  const refMax = $derived(refN ? refCap(refN, cfg.powerType === 'sequential' ? 1 : +cfg.ratio || 1, Math.max(2, levels.length)) : 0);
  const halfPilot = $derived(pilot?.sizes ? Math.floor(Math.min(...pilot.sizes) / 2) : 0);
  const plannedMax = $derived(cfg.powerType === 'apriori' ? +cfg.nTo : cfg.powerType === 'sequential' ? +cfg.seqMax : +cfg.nFixed);
  const seqLooks = $derived(+cfg.seqStep > 0 && +cfg.seqMax > 0 && +cfg.seqMax % +cfg.seqStep === 0 ? +cfg.seqMax / +cfg.seqStep : 0);
  const treeOk = $derived(!!ds?.tree);
  const valid = $derived(!!ds && levels.length >= 2 && levels.length <= MAX_GROUPS);

  // ---- preprocessing defaults that follow the analysis ----
  // Minimum prevalence follows the distance until the user types their own value. Abundance-weighted distances
  // barely notice rare taxa; presence/absence distances and Aitchison (zeros become the pseudocount) do. For
  // differential abundance the test applies its own prevalence filter, so the pre-filter stays at 0.
  const PREV_TYPICAL = { bray: 0, unifrac_w: 0, jaccard: 10, unifrac_u: 10, aitchison: 10 };
  const PREV_WHY = {
    bray: 'abundance-weighted, so rare taxa barely change the distances', unifrac_w: 'abundance-weighted, so rare taxa barely change the distances',
    jaccard: 'presence/absence, so rare and sporadic taxa count as much as common ones (unweighted UniFrac gives rare lineages most weight; Chen et al. 2012)', unifrac_u: 'presence/absence, so rare and sporadic taxa count as much as common ones',
    aitchison: 'zeros must be replaced before the CLR (Gloor et al. 2017), so many rare taxa add many pseudocounts',
  };
  let prevTouched = $state(false);
  const typicalPrev = $derived(cfg.analysis === 'da' ? 0 : PREV_TYPICAL[cfg.dist] ?? 0);
  const prevWhy = $derived(cfg.analysis === 'da' ? `the test filters taxa itself (at least ${Math.round(cfg.testPrev * 100)}% of samples, as in ANCOM-BC2 and the 10% filter of Nearing et al. 2022)` : PREV_WHY[cfg.dist] || '');
  $effect(() => { if (!prevTouched && prep.minPrevalence !== typicalPrev) prep.minPrevalence = typicalPrev; });
  // Minimum reads: the default stays 1,000; this only warns when it removes many compared samples or looks too low.
  const depthCheck = $derived.by(() => {
    if (!rawDs || !variable || !rawDs.meta[variable] || chosen.length < 2) return null;
    const cut = Math.max(+prep.minDepth || 0, prep.rarefy ? +prep.rarefyDepth || 0 : 0), meta = rawDs.meta[variable], on = new Set(chosen.map(String));
    let n = 0, below = 0;
    rawDs.counts.forEach((r, i) => { if (isMissing(meta[i]) || !on.has(String(meta[i]))) return; n++; let d = 0; for (const v of r) d += v; if (d < cut) below++; });
    return { cut, n, below, share: n ? below / n : 0, shotgun: (depthQuantiles?.median || 0) >= 1e6 };
  });

  async function loadExample(id) {
    loadError = ''; rawDs = null;
    try {
      const j = await (await fetch(`data/${id}.json`)).json();
      j.counts = j.counts.map(r => Int32Array.from(r));
      setData(j, j.default);
    } catch (e) { loadError = `Could not load the example data: ${e.message}`; }
  }
  function setData(d, def) {
    if (prep.rank !== 'feature' && !d.taxonomy?.ranks.includes(prep.rank)) prep.rank = 'feature';
    rawDs = d;
    const vars = Object.keys(d.meta).filter(v => { const g = groupSummary(d, v).length; return g >= 2 && g <= 30; });
    // default: the given variable, else the column with the fewest groups (usually the study design)
    variable = def?.var && vars.includes(def.var) ? def.var : [...vars].sort((a, b) => groupSummary(d, a).length - groupSummary(d, b).length)[0];
    const g = groupSummary(d, variable).map(x => x[0]);
    const want = (def?.levels || []).filter(l => g.includes(l));
    chosen = g.filter(l => (want.length >= 2 ? want : g.slice(0, 2)).includes(l));
    refLevel = want[0] && chosen.includes(want[0]) ? want[0] : chosen[0];
    // the subject column has many levels (one per subject), so it is checked against all columns, not the 2-30 group list
    covariates = []; subject = def?.subject && d.meta[def.subject] && def.subject !== variable ? def.subject : '';
    if (subject) { cfg.method = 'resample'; if (cfg.daTest === 'ancombc2') cfg.daTest = 'maaslin3'; }
    if (!d.tree && DISTANCES[cfg.dist].tree) cfg.dist = 'bray';
  }
  function onVariable() { const g = groups.map(x => x[0]); chosen = g.slice(0, 2); refLevel = g[0]; covariates = []; subject = ''; }
  $effect(() => { if (source !== 'upload') loadExample(source); else rawDs = null; });

  // ---- pilot summary ----
  let pilot = $state(null), pilotError = $state(''), pilotBusy = $state(false);
  let pilotToken = 0, pilotFor = null;   // pilotFor: the (non-reactive) dataset the current pilot was computed on
  $effect(() => {
    const d = ds, v = variable, lv = levels, dist = cfg.dist, cv = covActive, sj = subject;
    if (!d || !v || lv.length < 2 || lv.length > MAX_GROUPS || !d.meta[v] || (DISTANCES[dist].tree && !d.tree)) { pilot = null; return; }
    const token = ++pilotToken; pilotBusy = true; pilotError = '';
    runPilot(d, v, lv, dist, 1, cv, sj || null).then(r => { if (token === pilotToken) { pilotFor = d; pilot = { ...r, levels: lv, dist, covariates: cv, subject: sj }; } })
      .catch(e => { if (token === pilotToken) { pilot = null; pilotError = e.message; } })
      .finally(() => { if (token === pilotToken) pilotBusy = false; });
  });
  const composition = $derived.by(() => {
    if (!ds || levels.length < 2 || !ds.meta[variable]) return null;
    let names = ds.taxa, cols = ds.counts, rankLabel = prep.rank === 'feature' ? 'feature' : prep.rank.toLowerCase();
    if (prep.rank === 'feature' && ds.taxonomy) {
      const gi = ds.taxonomy.ranks.indexOf('Genus'), r = gi >= 0 ? gi : ds.taxonomy.ranks.length - 1;
      rankLabel = ds.taxonomy.ranks[r].toLowerCase();
      const lab = ds.taxonomy.values.map(v => v[r] && !/^(unclassified|NA)?$/i.test(v[r]) ? v[r] : 'Unclassified');
      names = [...new Set(lab)]; const ix = new Map(names.map((n, i) => [n, i]));
      cols = ds.counts.map(row => { const o = new Float64Array(names.length); row.forEach((c, t) => { o[ix.get(lab[t])] += c; }); return o; });
    }
    const shareOf = lv => {
      const rows = cols.filter((_, i) => ds.meta[variable][i] === lv), s = new Float64Array(names.length);
      for (const r of rows) { let tot = 0; for (const v of r) tot += v; if (tot) for (let t = 0; t < names.length; t++) s[t] += r[t] / tot / rows.length; }
      return s;
    };
    const S = levels.map(shareOf), tot = t => S.reduce((a, s) => a + s[t], 0);
    const order = names.map((_, t) => t).filter(t => !/^Unclassified/.test(names[t])).sort((x, y) => tot(y) - tot(x)).slice(0, 8);
    const pack = s => { const top = order.map(t => s[t]); return Float64Array.from([...top, Math.max(0, 1 - top.reduce((a, b) => a + b, 0))]); };
    return { rank: rankLabel, taxa: [...order.map(t => names[t]), 'Other'], groups: levels.map((l, g) => ({ label: l, shares: pack(S[g]) })) };
  });

  // observed fold changes between the pilot groups, among taxa common in both: guides the spike-in choice
  const pilotFC = $derived.by(() => {
    if (!ds || levels.length < 2 || !ds.meta[variable]) return null;
    const stat = lv => {
      const rows = ds.counts.filter((_, i) => ds.meta[variable][i] === lv), K = ds.taxa.length, m = new Float64Array(K), prev = new Float64Array(K);
      for (const r of rows) { let d = 0; for (const v of r) d += v; if (d) for (let t = 0; t < K; t++) { m[t] += r[t] / d / rows.length; if (r[t] > 0) prev[t] += 1 / rows.length; } }
      return { m, prev };
    };
    const A = stat(levels[0]), fc = [];
    for (const lv of levels.slice(1)) {   // reference against each other group
      const B = stat(lv);
      for (let t = 0; t < ds.taxa.length; t++) if (A.prev[t] >= cfg.spikeMinPrev && B.prev[t] >= cfg.spikeMinPrev) fc.push(Math.abs(Math.log2(B.m[t] / A.m[t])));
    }
    if (fc.length < 5) return null;
    fc.sort((a, b) => a - b); const q = p => 2 ** fc[Math.floor(p * (fc.length - 1))];
    return { k: fc.length, median: q(0.5), q90: q(0.9) };
  });

  // ---- runs ----
  let runs = $state([]), running = $state(false), phase = $state(''), done = $state(0), total = $state(0);
  let runError = $state(''), elapsed = $state(0), selected = $state(null);
  let tick = null, controller = null, nextId = 1;
  // runs belong to a dataset + comparison; only those matching the current one are shown
  const runKey = $derived(rawDs ? `${rawDs.label}|${variable}|${levels.join('+')}|${covActive.join('+')}|${subject}|${cfg.analysis}|${cfg.powerType}` : '');
  const shown = $derived(runs.filter(r => r.key === runKey));
  // read-only hook for the benchmark scripts (bench/chrome/concordance.mjs): exact power values, not the rounded table
  if (typeof window !== 'undefined') window.__nbiome = {
    // plain JSON (no state proxies), so puppeteer gets arrays back
    points: () => JSON.parse(JSON.stringify(runs.map(r => ({ id: r.id, label: r.label, points: r.points.map(p => ({ n: p.n, nB: p.nB, x: p.x, power: p.power, ci: p.ci, reps: p.reps, invalid: p.invalid || 0,
      src: p.src, omega2: p.omega2, fc: p.fc, band: p.band, noEffect: !!p.noEffect, seq: p.seq })), stated: r.result?.stated ?? null, error: r.error ?? null, stopReason: r.result?.stopReason ?? null })))),
    // the data every engine receives for the current comparison (after preprocessing; taxa observed in the chosen
    // groups, or the top `cap` by prevalence as the R simulators get them), for the app-vs-R input check
    input: (cap = 0) => {
      if (!ds || levels.length < 2) return null;
      const G = prepareGroups(ds, variable, levels, cap, covActive, subject || null);
      return { label: rawDs.label, variable, levels: [...levels], prepLog: ds.prepLog, prep: { ...prep }, sizes: G.sizes, taxa: G.taxa,
        samples: G.sampleIdx.map(g => g.map(i => ds.samples[i])), counts: G.rows.map(g => g.map(r => Array.from(r))) };
    },
    // the pilot summary shown under Question and Results (PERMANOVA on the full pilot, omega^2 with its safeguard)
    pilot: () => pilot && JSON.parse(JSON.stringify({ levels: pilot.levels, dist: pilot.dist, sizes: pilot.sizes, taxa: pilot.taxa,
      permanova: { F: pilot.permanova.F, R2: pilot.permanova.R2, p: pilot.permanova.p, w2: pilot.permanova.w2, df: pilot.permanova.df, dfr: pilot.permanova.dfr },
      jack: pilot.permanova.jack ?? null, safeguard: pilotJack })),
  };
  const current = $derived(shown.find(r => r.id === selected) || shown[shown.length - 1]);

  // Model-based simulators that take the effect from the pilot overstate power (paper/R/10_calibration.R, NEXT_STEPS.md).
  const optimistic = c => MODEL_BASED.includes(c.method) && (c.analysis !== 'da' || c.daEffect === 'pilot');
  const safeN = c => c.pilotSizes?.length ? Math.max(2, Math.floor(Math.min(...c.pilotSizes) / 2)) : 0;
  // the recommended alternative to a model-based PERMANOVA run: resampling, then the stated effect (same n range)
  function rerunResampling() {
    if (simAllowed('auto')) { cfg.method = 'auto'; stashedMethod = null; run(); return; }
    const half = safeN(current.cfg); cfg.method = 'resample';
    if (half && cfg.powerType === 'apriori') { cfg.nTo = half; if (cfg.nFrom >= half) cfg.nFrom = 2; cfg.nStep = Math.min(cfg.nStep, Math.max(1, half - cfg.nFrom)); }
    run();
  }
  // one short announcement per milestone for screen readers (the report itself is not a live region)
  let status = $state('');
  const reducedMotion = () => typeof matchMedia === 'function' && matchMedia('(prefers-reduced-motion: reduce)').matches;
  async function showVerdict(focus) {
    await nextRender();
    const v = document.querySelector('.verdict');
    if (!v) return;
    v.scrollIntoView({ block: 'start', behavior: reducedMotion() ? 'auto' : 'smooth' });
    if (focus) v.focus({ preventScroll: true });
  }
  async function run() {
    if (!valid) { runError = `Pick between 2 and ${MAX_GROUPS} groups to compare.`; return; }
    // checked numbers (an empty field is null); the snapshot keeps the values actually used, e.g. ratio 1 when paired
    let clean;
    try { clean = checkSettings({ ...cfg, subject }); } catch (e) { runError = e.message; return; }
    const id = nextId++, color = RUN_COLORS[(id - 1) % RUN_COLORS.length];
    const pe = pilot && pilot.levels.join('|') === levels.join('|') && pilot.covariates.join('|') === covActive.join('|') && pilot.subject === subject ? (pilot.adjusted || pilot.permanova) : null;
    const snap = { ...clean, variable, levels: [...levels], covariates: [...covActive], subject, data: rawDs.label, prep: { ...prep }, pilotSizes: pilot?.sizes ? [...pilot.sizes] : null,
      pilotEffect: pe && { R2: pe.R2, w2: pe.w2, f: cohenF(pe.w2), dist: cfg.dist } };
    const where = cfg.powerType === 'apriori' ? '' : cfg.powerType === 'sequential' ? (cfg.seqDesign === 'internal' ? `, first ${cfg.ipFirst} then up to ${cfg.seqMax}` : `, looks every ${cfg.seqStep} to ${cfg.seqMax}`) : `, n = ${cfg.nFixed}`;
    const fx = cfg.daEffect === 'pilot' ? ', pilot fold changes' : cfg.powerType === 'sensitivity' ? '' : `, ${cfg.fc}-fold`;
    const st = statedRun({ ...cfg });
    const eff = cfg.powerType === 'sensitivity' ? '' : cfg.statedEffect === 'safeguard' ? ', pilot ω² safeguard' : cfg.statedEffect === 'point' ? ', pilot ω²' : cfg.statedEffect === 'cohenf' ? `, f = ${cfg.statedF}` : `, ω² = ${cfg.statedOmega2}`;
    const refTag = cfg.statedRef === 'group' ? `, ${levels[0]} as reference` : cfg.statedRef?.startsWith('ex:') ? `, ${REF_COHORTS.find(c => `ex:${c.id}` === cfg.statedRef)?.label ?? 'cohort'} as reference` : '';
    const label = isDA ? `${DA_TESTS[cfg.daTest].label}, ${METHODS[cfg.method].label}${fx}${cfg.spikeKind !== 'abundance' && cfg.method === 'sd2' ? `, ${cfg.spikeKind}` : ''}${subject ? ', paired' : ''}${where}`
      : st ? `${cfg.powerType === 'sequential' ? (cfg.seqDesign === 'internal' ? 'Internal pilot, stated effect' : 'Sequential, stated effect') : METHODS[cfg.method].label}${eff}${refTag}${where}`
      : `${METHODS[cfg.method].label}${MODEL_BASED.includes(cfg.method) ? ' (upper bound)' : ''}, ${DISTANCES[cfg.dist].label}${cfg.powerType !== 'sensitivity' && cfg.effect !== 100 ? `, ${cfg.effect}% effect` : ''}${subject ? ', paired' : ''}${where}`;
    runs = [...runs, { id, key: runKey, label, color, cfg: snap, points: [], result: null, log: [] }];
    selected = id;
    const upd = f => { runs = runs.map(r => r.id === id ? f(r) : r); };
    running = true; runError = ''; done = 0; total = 0; phase = 'Preparing';
    status = `Run ${id} started.`;
    if (typeof matchMedia === 'function' && matchMedia('(max-width: 900px)').matches) showVerdict(false);   // phones: the report is below the form
    controller = new AbortController(); const started = performance.now(); elapsed = 0;
    tick = setInterval(() => elapsed = (performance.now() - started) / 1000, 500);
    try {
      if (!simAllowed(cfg.method)) cfg.method = 'resample';
      if (cfg.spikeKind !== 'abundance' && cfg.method !== 'sd2') cfg.spikeKind = 'abundance';
      // the stated-effect design takes the reference cohort (if one is chosen) as an extra argument
      let ref = null;
      if (st && cfg.statedRef?.startsWith('ex:')) { phase = 'Loading the reference cohort'; ref = await loadCohort(cfg.statedRef, { ...prep }); }
      const runner = isDA ? runDA : st ? (d, c, u) => runStated(d, c, u, ref) : runPower;
      const result = await runner(ds, { ...cfg, variable, levels: [...levels], covariates: [...covActive], subject }, {
        signal: controller.signal, onPhase: t => phase = t,
        onLog: t => upd(r => ({ ...r, log: [...r.log, t] })),
        onProgress: (d, t) => { done = d; total = t; },
        onPoint: p => upd(r => ({ ...r, points: [...r.points, p] })),
        onExample: isDA ? undefined : ex => keepExample(id, ex),
      });
      upd(r => ({ ...r, result, seconds: (performance.now() - started) / 1000, at: new Date() }));
    } catch (e) {
      runError = e.message || String(e); upd(r => ({ ...r, error: runError, log: [...r.log, 'error: ' + runError] }));
    } finally { running = false; clearInterval(tick); }
    await nextRender();
    const said = [...(document.querySelector('.verdict')?.querySelectorAll('p') || [])].map(p => p.innerText.trim()).join(' ');
    status = runError ? `Run ${id} stopped: ${runError}` : `Run ${id} finished. ${said}`;
    showVerdict(true);
  }
  function stop() { controller?.abort(); }
  function removeRun(id) { runs = runs.filter(r => r.id !== id); if (selected === id) selected = null; for (const k of [...examples.keys()]) if (k.startsWith(`${id}|`)) examples.delete(k); for (const k of [...figCache.keys()]) if (k.includes(`|${id}|`) || k.endsWith(`|${id}`)) figCache.delete(k); exVer++; }

  const hitOf = r => r ? [...r.points].sort((a, b) => (a.x ?? a.n) - (b.x ?? b.n)).find(p => p.power >= r.cfg.target) : null;
  // the design point the outputs describe: the hit (a priori, sensitivity), the single point (post hoc), else the last
  const focusOf = r => !r?.points.length ? null : r.cfg.powerType === 'posthoc' ? r.points[0] : hitOf(r) || [...r.points].sort((a, b) => (a.x ?? a.n) - (b.x ?? b.n)).at(-1);
  const num = (v, d = 3) => Number.isFinite(v) ? (+v).toFixed(d) : 'n/a';

  // G*Power-style input and output parameters for a run
  function gpower(r) {
    const c = r.cfg, p = focusOf(r), k = c.levels.length, da = c.analysis === 'da', h = hitOf(r);
    if (!p) return null;
    const sizes = [p.n, ...Array(k - 1).fill(p.nB ?? p.n)], total = sizes.reduce((a, b) => a + b, 0);
    const inp = [['Analysis', POWER_TYPES[c.powerType]]];
    if (da) {
      inp.push(['Test', `${DA_TESTS[c.daTest].label}, ${k > 2 ? 'each group vs the reference' : 'two groups'}`], ['Simulator', METHODS[c.method].label]);
      if (c.daEffect === 'pilot') inp.push(['Effect', `pilot fold changes of at least ${c.pilotMinFC}`]);
      else if (c.powerType !== 'sensitivity') inp.push(['Effect size (fold change)', `${c.fc}`]);
      if (c.spikeKind && c.spikeKind !== 'abundance') inp.push(['What changes', c.spikeKind]);
      inp.push(['Taxa changed', `${Math.round(c.spikeShare * 100)}% of taxa in ≥ ${Math.round(c.spikeMinPrev * 100)}% of ${c.levels[0]} samples`], ['False discovery rate (q)', `${c.alpha}`]);
      if (c.daTaxaCap > 0 && METHODS[c.method].engine !== 'r') inp.push(['Taxa kept', `the ${c.daTaxaCap} most prevalent`]);
    } else if (statedRun(c)) {
      const S = r.result?.stated, E = S?.effect;
      inp.push(['Test', `PERMANOVA (pseudo-F), ${DISTANCES[c.dist].label}`], ['Simulator', c.powerType === 'sequential' ? (c.seqDesign === 'internal' ? 'Stated effect (internal pilot)' : 'Stated effect (group-sequential design)') : METHODS[c.method].label]);
      if (E?.pilot) inp.push(['Pilot ω² (jackknife SE)', `${num(E.pilot.w2, 4)} (${num(E.pilot.se, 4)})`]);
      if (c.powerType !== 'sensitivity' && E) inp.push(['Planned effect size ω² (f)', `${num(E.target, 4)} (${E.target > 0 ? num(cohenF(E.target), 3) : 'none'}); ${STATED_EFFECTS[c.statedEffect].toLowerCase()}`]);
      if (E?.band) inp.push(['80% range of the pilot ω²', `${num(E.band[0], 4)} to ${num(E.band[1], 4)}`]);
      if (S?.ref) inp.push(['Reference samples', `${S.ref.label}; supports up to ${S.ref.cap} per group`]);
      if (S?.half) inp.push(['Resampling the pilot groups up to', `${S.half} per group`]);
      if (S?.cal) inp.push(['Calibration of ω² to fold change', `${S.cal.splits} half-splits (seed ${c.seed}); SE of the mean ω² at the planned effect ${S.cal.seAt?.length ? S.cal.seAt.map(x => `${num(x.se, 5)} (${(100 * x.se / x.w).toFixed(1)}% of ${num(x.w, 4)})`).join(', ') : 'n/a'}`]);
      if (c.powerType === 'sequential' && c.seqDesign === 'internal') inp.push(['Batches', `a first batch of ${c.ipFirst} per group, then n re-estimated from its safeguard ω² in steps of ${c.ipStep}, up to ${c.seqMax} per group; one test at the end`], ['Power (1 − β) for the re-estimated n', `${c.target}`]);
      else if (c.powerType === 'sequential') inp.push(['Looks', `every ${c.seqStep} per group up to ${c.seqMax} (Pocock: nominal level ${fmtNominal(pocockNominal(c.seqMax / c.seqStep, c.alpha))} at each look, overall α ${c.alpha})`]);
      inp.push(['Significance level α', `${c.alpha}`]);
    } else {
      inp.push(['Test', `PERMANOVA (pseudo-F), ${DISTANCES[c.dist].label}`], ['Simulator', `${METHODS[c.method].label}${MODEL_BASED.includes(c.method) ? ' (upper bound)' : ''}`]);
      if (c.pilotEffect) inp.push(['Pilot effect size ω² (f)', `${num(c.pilotEffect.w2, 4)} (${num(c.pilotEffect.f, 3)})`]);
      if (c.powerType !== 'sensitivity') inp.push(['Mixing share w', `${c.effect}% (between-group ω² ≈ ${Math.round(c.effect * c.effect / 100)}% of the pilot's)`]);
      inp.push(['Significance level α', `${c.alpha}`]);
    }
    if (c.powerType !== 'posthoc' && c.powerType !== 'sequential') inp.push([da ? 'Target share of changes found' : 'Power (1 − β)', `${c.target}`]);
    if (c.powerType === 'posthoc' || c.powerType === 'sensitivity') inp.push(['Sample size per group', `${c.nFixed}`]);
    if (c.subject) inp.push(['Design', `paired / repeated measures, subject = ${c.subject}`], ['Levels per subject', `${k}`]);
    else inp.push(['Number of groups', `${k}`], ['Group size ratio (other ÷ reference)', `${c.ratio}`]);
    if (c.covariates?.length) inp.push(['Covariates', c.covariates.join(', ')]);
    inp.push([da ? 'Datasets per design' : 'Replicates per design', `${da ? c.daReps : c.reps}`]);
    if (!da) inp.push(['Permutations', `${c.perms}`]);

    const out = [];
    if (c.powerType === 'sequential' && p.seq) {
      const q = p.seq, ci = x => `95% CI ${num(x[0], 3)} to ${num(x[1], 3)}`;
      out.push([q.design === 'internal' ? 'Power (internal pilot)' : 'Power (sequential)', `${num(q.h1.reject, 3)} (${ci(q.h1.ci)})`], ['Expected n per group with the effect', num(q.h1.meanN, 1)],
        ['Fixed design at the largest n', `power ${num(q.h1.fixed, 3)} with ${p.n} per group`],
        ['Type I error without an effect', `${num(q.h0.reject, 3)} (${ci(q.h0.ci)})`], ['Expected n per group without an effect', num(q.h0.meanN, 1)],
        ['Largest total sample size', `${2 * p.n}`]);
      if (p.fc) out.push(['Fold change for the planned ω²', num(p.fc, 3)]);
      return { inp, out, point: p };
    }
    const stated = !da && statedRun(c);
    if (c.powerType === 'sensitivity') out.push([da ? 'Minimum detectable fold change' : 'Minimum detectable effect', h ? (da ? `${h.fc}` : stated ? `ω² ≈ ${num(h.x, 4)}, f ≈ ${num(cohenF(h.x), 3)} (fold change ${num(h.fc, 2)})` : `ω² ≈ ${num(h.meanW2, 4)}, f ≈ ${num(cohenF(h.meanW2), 3)} (mixing share ${Math.round(h.w * 100)}%)`) : `not reached (${da ? `up to ${Math.max(...r.points.map(q => q.fc))}-fold` : stated ? `up to ω² = ${Math.max(...r.points.map(q => q.x))}` : 'even the full pilot effect falls short'})`]);
    if (stated && p.noEffect) out.push(['Note', 'planned ω² ≤ 0: no detectable effect, so power equals α']);
    else if (stated && p.src === 'resample') out.push(['Effect at this design', 'the pilot groups themselves (resampled)']);
    else if (stated && p.fc) out.push(['Fold change for the planned ω²', `${num(p.fc, 3)} on 10% of the common taxa, half up and half down`]);
    if (stated && p.band) out.push(['Power over the 80% range of the pilot ω²', `${num(p.band[0], 3)} to ${num(p.band[1], 3)}${p.bandCapped ? ' (upper end at the largest reachable ω²)' : ''}`]);
    if (!da && !p.noEffect) {
      out.push(['Numerator df', num(p.df, 0)], ['Denominator df', num(p.dfr, 0)], ['Critical pseudo-F (permutation)', num(p.crit, 3)], ['Mean pseudo-F under H1', num(p.meanF, 3)]);
      out.push(['Effect size at this design, ω² (f)', `${num(p.meanW2, 4)} (${num(cohenF(p.meanW2), 3)})`]);
    } else out.push(['Changed taxa per dataset', `${p.spiked}`]);
    if (c.subject) out.push(['Subjects', `${p.n}`], ['Samples per subject', `${k}`], ['Total samples', `${p.n * k}`]);
    else out.push(['Sample size per group', c.levels.map((l, g) => `${l} ${sizes[g]}`).join(', ')], ['Total sample size', `${total}`]);
    out.push([da ? 'Actual share of changes found' : 'Actual power', `${num(p.power, 3)} (95% CI ${num(p.ci[0], 3)} to ${num(p.ci[1], 3)})`]);
    if (da) out.push(['Observed false discovery rate', num(p.fdr, 3)], ['Datasets with at least one change found', num(p.anyHit, 3)]);
    if (c.powerType === 'apriori' && !h) out.push(['Note', `target not reached; values are for the largest n tested`]);
    return { inp, out, point: p };
  }
  function protocol(r) {
    const g = gpower(r); if (!g) return '';
    const w = Math.max(...[...g.inp, ...g.out].map(x => x[0].length)) + 2, row = ([a, b]) => `${a.padEnd(w)}= ${b}`;
    const c = r.cfg, head = c.analysis === 'da' ? `Differential abundance: ${DA_TESTS[c.daTest].label}` : `PERMANOVA: ${DISTANCES[c.dist].label}`;
    return [`[${(r.at || new Date()).toLocaleString()}] Nbiome ${VERSION}`, `${head}; ${c.data}; ${c.variable}: ${c.levels.join(' vs ')}`,
      `Analysis: ${POWER_TYPES[c.powerType]}`, '', 'Input:', ...g.inp.slice(1).map(x => '  ' + row(x)), '', 'Output:', ...g.out.map(x => '  ' + row(x))].join('\n');
  }
  const xiNow = $derived(xInfo(current?.cfg ?? cfg));
  // report order follows G*Power's output screen once a run exists: results first, pilot data after
  const runLabel = $derived(cfg.powerType === 'apriori' ? 'Compute required sample size' : cfg.powerType === 'posthoc' ? 'Compute achieved power' : cfg.powerType === 'sequential' ? (cfg.seqDesign === 'internal' ? 'Simulate the internal pilot' : 'Simulate the sequential design') : 'Compute required effect size');
  // what the next run will do, in one line (empty Power section)
  const nextRunSummary = $derived(`Next: ${isDA ? `${DA_TESTS[cfg.daTest]?.label}` : `PERMANOVA on ${DISTANCES[cfg.dist]?.label}`}, ${cfg.powerType === 'sequential' && !isDA ? (cfg.seqDesign === 'internal' ? 'internal pilot with the stated effect' : 'sequential design with the stated effect') : METHODS[cfg.method]?.label}${cfg.powerType === 'apriori' ? `, n = ${cfg.nFrom} to ${cfg.nTo}` : cfg.powerType === 'sequential' ? (cfg.seqDesign === 'internal' ? `, first batch ${cfg.ipFirst}, then up to ${cfg.seqMax} per group` : `, looks every ${cfg.seqStep} up to ${cfg.seqMax} per group`) : `, n = ${cfg.nFixed} per group`}${subject ? ', paired' : ''}.`);
    const hasRuns = $derived(shown.some(r => r.points.length));
  const allProto = $derived(shown.filter(r => r.result && r.points.length).map(r => `Run ${r.id}: ${r.label}\n${protocol(r)}`).join('\n\n'));
  const xyFig = $derived(!hasRuns ? 3 : (current?.cfg.analysis === 'da' ? 1 : 2));
  let distPick = $state(null);   // design point shown in the distribution figure
  const pct = x => `${Math.round(x * 100)}%`;
  const fmtTime = s => { if (s < 1) return '<1 s'; const r = Math.round(s); return r < 60 ? `${r} s` : `${Math.floor(r / 60)} min ${String(r % 60).padStart(2, '0')} s`; };
  const fmtP = p => p < 0.001 ? '< 0.001' : p.toFixed(3);

  const METHOD_SENTENCE = {
    resample: 'by drawing samples without replacement from each pilot group',
    dm: 'from Dirichlet-multinomial models fitted to each pilot group by the method of moments, with sequencing depths drawn from the pilot samples',
    sd2: 'from SparseDOSSA2 models fitted to each pilot group',
    midas: 'from MIDASim models (parametric mode) fitted to each pilot group',
  };
  const methodsText = $derived.by(() => {
    const r = current; if (!r?.result || !r.points.length) return '';
    const c = r.cfg, h = hitOf(r), pts = [...r.points].sort((a, b) => a.n - b.n), k = c.levels.length;
    const list = xs => xs.length < 3 ? xs.join(' and ') : `${xs.slice(0, -1).join(', ')} and ${xs[xs.length - 1]}`;
    const prepBits = [c.prep.minDepth > 1 ? `samples with fewer than ${c.prep.minDepth} reads were removed` : '',
      c.prep.rarefy ? `counts were rarefied to ${c.prep.rarefyDepth} reads` : '',
      c.prep.rank !== 'feature' ? `features were aggregated to ${c.prep.rank.toLowerCase()} level` : '',
      c.prep.minPrevalence > 0 ? `taxa present in fewer than ${c.prep.minPrevalence}% of samples were removed` : ''].filter(Boolean);
    const covs = c.covariates || [], miss = r.result.missing ? `; ${r.result.missing} samples without covariate values were excluded` : '';
    const span = `n from ${pts[0].n} to ${pts[pts.length - 1].n}`;
    const sizes = c.ratio === 1 ? `per-group sample size ${span}` : `design with n samples in ${c.levels[0]} and ${c.ratio}n in ${k > 2 ? 'each other group' : c.levels[1]} (${span})`;
    const per = h ? `${h.n}${c.ratio !== 1 ? ` (${c.levels[0]}) and ${h.nB} (${k > 2 ? 'each other group' : c.levels[1]})` : ' per group'}` : '';
    if (c.analysis === 'da') {
      const gen = c.method === 'resample' ? `by splitting the ${c.levels[0]} pilot samples at random into ${k} groups and redrawing each sample's counts multinomially at its own depth`
        : `from a ${METHODS[c.method].label} model fitted to the ${c.levels[0]} pilot samples` + (c.method === 'sd2' || c.method === 'midas' ? ` (the ${c.taxaCap} most prevalent taxa)` : '');
      const how = c.method === 'sd2' ? 'shifting the log-normal mean of their non-zero abundances by log(fold change), using the SparseDOSSA2 spike-in'
        : c.method === 'midas' ? 'scaling their mean relative abundance in the MIDASim model' : 'scaling their abundance before renormalisation';
      const test = c.daTest === 'ancombc2' ? 'ANCOM-BC2 (Benjamini-Hochberg adjustment, with its pseudocount sensitivity filter)'
        : c.daTest === 'maaslin3' ? 'MaAsLin 3 (TSS normalisation, log transform; abundance model)' : 'a Wilcoxon rank-sum test on centred log-ratio values (pseudocount 0.5) with Benjamini-Hochberg adjustment';
      return `Power to detect differentially abundant taxa was estimated by simulation with Nbiome (${VERSION}). ` +
        `The ${r.result.sizes[0]} ${c.levels[0]} pilot samples (${c.variable}; ${r.result.taxa} taxa` + (prepBits.length ? `; ${prepBits.join(', ')}` : '') + miss + `) served as the reference population. ` +
        `For each ${sizes}, ${c.daReps} datasets were generated ${gen}. ` +
        (c.daEffect === 'pilot'
          ? `In every dataset the same taxa were changed: those differing by at least ${c.pilotMinFC}-fold between the pilot groups (${pts[0].spiked} taxon-group changes), each by its observed fold change (capped at 16), by ${how}. `
          : `In each dataset, ${Math.round(c.spikeShare * 100)}% of the taxa present in at least ${Math.round(c.spikeMinPrev * 100)}% of reference samples ` +
            `(${Math.round(pts[0].spiked / (k - 1))} taxa) were chosen at random ${k > 2 ? `separately for each of the ${k - 1} non-reference groups ` : ''}and changed ${c.powerType === 'sensitivity' ? 'by the fold change under test' : `${c.fc}-fold`} ${k > 2 ? 'in that group' : 'in the second group'}, half increased and half decreased, by ${how}. `) +
        (c.daTaxaCap > 0 && METHODS[c.method].engine !== 'r' ? `Only the ${c.daTaxaCap} most prevalent taxa were kept. ` : '') +
        `Taxa present in at least ${Math.round(c.testPrev * 100)}% of samples were tested with ${test}` + (covs.length ? `, adjusting for ${list(covs)} (each simulated sample kept its own covariate values)` : '') +
        `${k > 2 ? ', comparing each group with the reference,' : ''} at a false discovery rate of ${c.alpha}. ` +
        `Power was the average share of changes detected for the correct taxon${k > 2 ? ', group' : ''} and direction; the observed false discovery rate was also recorded. ` +
        (h ? `A sample size of ${per} detected on average ${pct(h.power)} of changes (95% CI ${pct(h.ci[0])} to ${pct(h.ci[1])}; observed FDR ${pct(h.fdr)}).`
           : `The average share of changes detected did not reach ${pct(c.target)} up to n = ${pts[pts.length - 1].n} per group.`);
    }
    if (statedRun(c)) {
      const S = r.result.stated, E = S?.effect, seq = c.powerType === 'sequential', p0 = pts[0];
      if (!S || !E) return '';
      const pilotTxt = `Pilot data comprised ${list(c.levels.map((l, g) => `${r.result.sizes[g]} ${l}`))} samples (${c.variable}; ${r.result.taxa} taxa)` + (prepBits.length ? `; ${prepBits.join(', ')}` : '') + '. ';
      const eff = c.powerType === 'sensitivity' ? 'The effect was varied over ω² values from 0.001 upward. '
        : E.pilot ? `The effect was the pilot's bias-adjusted ω² ${c.levels.length > 2 ? `for ${c.levels.length} groups` : 'for two equal groups'}${c.covariates?.length ? ` after ${list(c.covariates)}` : ''} (${num(E.pilot.w2, 4)}; leave-one-out jackknife SE ${num(E.pilot.se, 4)})` +
          (c.statedEffect === 'safeguard' ? `, planned at its safeguard value, the lower limit of its two-sided 60% confidence interval (ω² − 0.84 SE = ${num(E.target, 4)}; Perugini et al. 2014)` : ', used as a point estimate') +
          `${seq ? '' : `; power was also computed at both ends of its 80% range (ω² ± 1.28 SE: ${num(E.band[0], 4)} to ${num(E.band[1], 4)})`}${E.target > 0 ? '' : '; because the planned ω² was not above 0, power was set to α where the stated effect applied'}. `
        : `The planned effect was ω² = ${num(E.target, 4)} (Cohen's f = ${num(cohenF(E.target), 3)}). `;
      const kk = c.levels.length;
      const design = `${kk > 2 ? `All ${kk}` : 'Both'} simulated groups were drawn without replacement from ${S.ref.label}, which allows up to ${S.ref.cap} per group. In each simulated study, 10% of the taxa present in at least 25% of these samples were chosen at random${kk > 2 ? ' separately for each group other than the first' : ''}; in ${kk > 2 ? 'each of those groups' : 'the second group'} half of them were multiplied by a fold change and the rest divided by it, on relative abundances, and the profiles were renormalised. ` +
        (c.covariates?.length ? `Each simulated sample kept its own values of ${list(c.covariates)}, and the group term was tested after them, as was ω². ` : '') +
        (S.cal ? `The fold change for a given ω² was found by calibration on ${S.cal.splits} random ${kk > 2 ? `splits of the reference samples into ${kk} equal parts (all but the first changed` : 'half-splits of the reference samples (one half changed'}; seed ${c.seed}): the mean ω² was computed for fold changes from 1 to ${+S.cal.fc.at(-1).toPrecision(3)} (steps of 2^0.25${S.cal.fc.length < 33 ? '; the grid stops just above the largest planned ω²' : ''}), with the same splits and taxa at every fold change, made monotone with a running maximum and interpolated linearly. Splits were added in batches of 24 until the standard error of the mean ω² at each planned value was at most 5% of it, up to 480${S.cal.seAt?.length ? `; the achieved standard error was ${S.cal.seAt.map(x => `${(100 * x.se / x.w).toFixed(1)}% at ω² = ${num(x.w, 4)}`).join(', ')}` : ''}. ` : '');
      const auto = S.half ? `For n up to ${S.half} per group (half the smallest pilot group), datasets were instead drawn without replacement from each pilot group, which keeps the pilot's own effect. ` : '';
      const head = `Statistical power was estimated by simulation with Nbiome (${VERSION}). ` + pilotTxt + eff + design + auto;
      const test = `Differences in community composition were tested by PERMANOVA on Bray–Curtis distances of relative abundances with ${c.perms} permutations. `;
      if (seq && p0.seq?.design === 'internal') {
        const q = p0.seq;
        return head + test + `An internal-pilot design was simulated: after a first batch of ${q.n1} samples per group, the sample size was re-estimated from the batch's bias-adjusted ω² minus 0.84 leave-one-out jackknife SE (the safeguard value), as the first of n = ${q.grid.join(', ')} per group at which the stated-effect design had at least ${pct(c.target)} power at that ω² (power from ${q.mapReps} simulated studies at each of ${q.W.length} values of ω² and each n, linear in ω² between them), with at most ${c.seqMax} per group, and all samples were tested once at α = ${c.alpha}. ` +
          `${p0.reps} trials were simulated with the effect and ${p0.reps} without it (both groups from the reference samples). With the effect, the design had a power of ${pct(q.h1.reject)} (95% CI ${pct(q.h1.ci[0])} to ${pct(q.h1.ci[1])}) and used on average ${q.h1.meanN.toFixed(1)} samples per group, against ${pct(q.h1.fixed)} for a fixed design with ${c.seqMax} per group; without an effect it rejected in ${(100 * q.h0.reject).toFixed(1)}% of trials and used on average ${q.h0.meanN.toFixed(1)} per group.`;
      }
      if (seq) {
        const q = p0.seq;
        return head + test + `A group-sequential design was simulated with a look after every ${c.seqStep} samples per group up to ${c.seqMax}, each tested at the Pocock nominal level ${fmtNominal(q.nominal)} (overall α ${c.alpha}), stopping at the first look with p below it. ` +
          `${p0.reps} trials were simulated with the effect and ${p0.reps} without it (both groups from the reference samples). With the effect, the design had a power of ${pct(q.h1.reject)} (95% CI ${pct(q.h1.ci[0])} to ${pct(q.h1.ci[1])}) and used on average ${q.h1.meanN.toFixed(1)} samples per group, against ${pct(q.h1.fixed)} for a fixed design with ${c.seqMax} per group; without an effect it rejected in ${(100 * q.h0.reject).toFixed(1)}% of trials and used on average ${q.h0.meanN.toFixed(1)} per group.`;
      }
      const res = `For each design, ${c.reps} datasets were tested and power was the proportion with p < ${c.alpha}. `;
      if (c.powerType === 'posthoc') { const p = r.points[0]; return head + test + res + (p.noEffect ? `At n = ${p.n} per group the planned ω² gave no detectable effect, so power equals α.` : `At n = ${p.n} per group the estimated power was ${pct(p.power)} (95% CI ${pct(p.ci[0])} to ${pct(p.ci[1])})${p.band ? `, and ${pct(p.band[0])} to ${pct(p.band[1])} over the 80% range of the pilot ω²` : ''}.`); }
      if (c.powerType === 'sensitivity') return head + test + res + (h ? `At n = ${c.nFixed} per group, the smallest ω² reaching ${pct(c.target)} power was ${h.x} (Cohen's f ≈ ${num(cohenF(h.x), 3)}).` : `At n = ${c.nFixed} per group, power stayed below ${pct(c.target)} for every ω² tested.`);
      return head + test + `For each ${sizes}, ${c.reps} datasets were tested and power was the proportion with p < ${c.alpha}. ` +
        (h ? `A sample size of ${per} gave an estimated power of ${pct(h.power)} (95% CI ${pct(h.ci[0])} to ${pct(h.ci[1])})${h.band ? `, and ${pct(h.band[0])} to ${pct(h.band[1])} over the 80% range of the pilot ω²` : ''}.`
           : `Power did not reach ${pct(c.target)} up to n = ${pts[pts.length - 1].n} per group.`);
    }
    return `Statistical power was estimated by simulation with Nbiome (${VERSION}). ` +
      `Pilot data comprised ${list(c.levels.map((l, g) => `${r.result.sizes[g]} ${l}`))} samples (${c.variable}; ${r.result.taxa} taxa)` +
      (prepBits.length ? `; ${prepBits.join(', ')}` : '') + miss + '. ' +
      `For each ${sizes}, ${c.reps} datasets were generated ${METHOD_SENTENCE[c.method]}` +
      (c.method === 'sd2' || c.method === 'midas' ? ` using the ${c.taxaCap} most prevalent taxa` : '') +
      (covs.length ? `, each sample keeping its own values of ${list(covs)}` : '') +
      `, and differences in community composition ${k > 2 ? `among the ${k} groups ` : ''}were tested by PERMANOVA on ${DISTANCES[c.dist].label} distances${c.dist === 'bray' ? ' of relative abundances' : ''} with ${c.perms} permutations` +
      (covs.length ? `, with ${c.variable} entered after ${list(covs)} (as adonis2(d ~ ${covs.join(' + ')} + ${c.variable}), permuting the raw data)` : '') + '. ' +
      `Power was the proportion of datasets with p < ${c.alpha}. ` +
      (h ? `A sample size of ${per} gave an estimated power of ${pct(h.power)} (95% CI ${pct(h.ci[0])} to ${pct(h.ci[1])}).`
         : `Power did not reach ${pct(c.target)} up to n = ${pts[pts.length - 1].n} per group.`);
  });
  // methods text, extended with the G*Power analysis type
  const methodsFull = $derived.by(() => {
    const r = current; if (!methodsText || !r || statedRun(r.cfg)) return methodsText;
    const c = r.cfg, h = hitOf(r), da = c.analysis === 'da';
    const cut = methodsText.search(/ (A sample size of|Power did not reach|The average share of changes detected did not reach)/);
    const extra = [
      c.subject ? ` The design was paired (repeated measures within subjects identified by ${c.subject}): whole subjects were resampled, ` +
        (da ? `each subject's samples were assigned to the levels in random order before the changes were added, and the tests included the subject (${c.daTest === 'wilcox' ? 'Wilcoxon signed-rank test on within-subject CLR differences' : 'as a random intercept'}).`
            : 'and PERMANOVA permutations were restricted within subjects with the subject entered first (as adonis2 with strata).') : '',
      c.covariates?.length && c.method !== 'resample' ? ` Because the covariates were categorical, the ${METHODS[c.method].label} model was fitted separately within each ${da ? 'covariate cell of the reference group' : 'group and covariate cell'} (cells with fewer than 5 samples pooled), and simulated samples were allocated to cells in the pilot proportions.` : '',
      optimistic(c) && !da ? ` Note that power from a model fitted to a small pilot is likely to be optimistic, because the fitted group models carry the pilot's chance differences as if they were real; in benchmarks on 7 public datasets the overstatement averaged 0.4 to 0.65 for pilots of 10 to 30 samples per group, whereas resampling the pilot was unbiased for sample sizes well below the pilot size.` : '',
      da && c.daEffect === 'pilot' && c.powerType === 'sensitivity' ? ` In the sensitivity analysis the observed log fold changes were multiplied by a common scale factor.` : '',
      da && c.spikeKind && c.spikeKind !== 'abundance' && c.method === 'sd2' ? ` The changes affected ${c.spikeKind === 'both' ? 'both the abundance and the prevalence' : 'the prevalence (log-odds of presence)'} of the chosen taxa (SparseDOSSA2 spike-in)${c.daTest === 'maaslin3' ? `, and detections used MaAsLin 3's ${c.spikeKind === 'both' ? 'abundance and prevalence models' : 'prevalence model'}` : ''}.` : '',
    ].join('');
    if (c.powerType === 'apriori') return cut < 0 ? methodsText + extra : methodsText.slice(0, cut) + extra + methodsText.slice(cut);
    const base = (cut < 0 ? methodsText : methodsText.slice(0, cut)) + extra;
    const mix = !da && (c.powerType === 'sensitivity' || c.effect !== 100) ? (c.subject
      ? ' The mixing share w was varied by shuffling the level labels within a random share 1 − w of subjects, which scales the between-level ω² roughly by w².'
      : ' The mixing share w was varied by drawing each non-reference sample from the reference group with probability 1 − w; this scales the between-group ω² roughly by w² and makes the non-reference groups slightly more dispersed.') : '';
    if (c.powerType === 'posthoc') { const p = r.points[0]; return `${base}${mix} In a post hoc analysis${!da && c.effect !== 100 ? ` at ${c.effect}% of the pilot effect` : ''}, n = ${p.n} per group gave ${da ? 'an average share of changes detected' : 'an estimated power'} of ${pct(p.power)} (95% CI ${pct(p.ci[0])} to ${pct(p.ci[1])}).`; }
    return `${base}${mix} In a sensitivity analysis at n = ${c.nFixed} per group, ` + (h ? (da ? `the smallest fold change detected with at least ${pct(c.target)} sensitivity was ${h.fc}.` : `the smallest effect reaching ${pct(c.target)} power was ω² ≈ ${num(h.meanW2, 4)} (f ≈ ${num(cohenF(h.meanW2), 3)}; mixing share ${pct(h.w)}).`) : `the target was not reached within the effects tested.`);
  });
  let copiedWhat = $state('');
  async function copyText(t, what) { try { await navigator.clipboard.writeText(t); copiedWhat = what; setTimeout(() => copiedWhat = '', 1500); } catch {} }

  function downloadCsv() {
    if (isDA) {
      const lines = ['run,test,simulator,fold_change,pilot_effect_scale,taxa_changed,n_group_a,n_group_b,share_found,ci_low,ci_high,observed_fdr,at_least_one_found,datasets,failed_fits,seconds'];
      for (const r of shown) for (const p of [...r.points].sort((a, b) => a.n - b.n))
        lines.push([r.id, DA_TESTS[r.cfg.daTest].label, METHODS[r.cfg.method].label, r.cfg.daEffect === 'pilot' ? '' : p.fc ?? r.cfg.fc, r.cfg.daEffect === 'pilot' ? p.fc : '', p.spiked, p.n, p.nB, p.power.toFixed(4), p.ci[0].toFixed(4), p.ci[1].toFixed(4), p.fdr.toFixed(4), p.anyHit.toFixed(4), p.reps, p.failed, p.seconds.toFixed(2)].map(v => `"${v}"`).join(','));
      const a = document.createElement('a'); a.href = URL.createObjectURL(new Blob([lines.join('\n') + '\n'], { type: 'text/csv' })); a.download = 'nbiome-da-power.csv'; a.click(); URL.revokeObjectURL(a.href);
      return;
    }
    // design: resample | stated | model; stated runs add the planned omega^2, its fold change and the power over the
    // pilot's 80% range; sequential runs add expected n and the type I error
    const lines = ['run,analysis,method,distance,effect_strength,n_reference,n_other,total_n,power,ci_low,ci_high,mean_R2,omega2,cohen_f,df,df_residual,critical_F,mean_F,replicates,seconds,design,omega2_planned,fold_change,power_80range_low,power_80range_high,expected_n_with_effect,type1_error,expected_n_without_effect,fixed_design_power'];
    for (const r of shown) for (const p of [...r.points].sort((a, b) => (a.x ?? a.n) - (b.x ?? b.n))) {
      const k = r.cfg.levels.length, nb = p.nB ?? p.n, q = p.seq;
      lines.push([r.id, r.cfg.powerType, r.cfg.powerType === 'sequential' ? (p.seq?.design === 'internal' ? 'Stated effect (internal pilot)' : 'Stated effect (sequential)') : METHODS[r.cfg.method].label, DISTANCES[r.cfg.dist].label, p.w ?? 1, p.n, nb, p.n + (k - 1) * nb, p.power, p.ci[0].toFixed(4), p.ci[1].toFixed(4),
        num(p.meanR2, 5), num(p.meanW2, 5), num(cohenF(p.meanW2), 4), p.df ?? '', p.dfr ?? '', num(p.crit, 4), num(p.meanF, 4), p.reps, p.seconds.toFixed(2),
        p.src ?? (MODEL_BASED.includes(r.cfg.method) ? 'model' : 'resample'), p.omega2 ?? '', p.fc ? p.fc.toFixed(4) : '', p.band ? p.band[0] : '', p.band ? p.band[1] : '',
        q ? q.h1.meanN.toFixed(2) : '', q ? q.h0.reject : '', q ? q.h0.meanN.toFixed(2) : '', q ? q.h1.fixed : ''].map(v => `"${v}"`).join(','));
    }
    const blob = new Blob([lines.join('\n') + '\n'], { type: 'text/csv' });
    const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = 'nbiome-power.csv'; a.click(); URL.revokeObjectURL(a.href);
  }
  let aboutDlg, citeDlg;
  $effect(() => { fold.prefix = rawDs?.label ? rawDs.label.split(/[,(]/)[0].trim() : ''; });

  // ---- report figures: pilot data ----
  const COV_COLORS = ['#4e79a7', '#f28e2b', '#e15759', '#59a14f', '#b07aa1', '#9c755f', '#edc948', '#76b7b2', '#ff9da7', '#5f7780'];
  let pcoaColor = $state('group'), pcoaLinks = $state(true), pcoaEllipses = $state(true);
  let alphaMode = $state('box'), depthLog = $state(true), cellCov = $state('');
  // the pilot's samples in the order the pilot summary uses (groups in turn; aligned by subject when paired)
  const pilotSamples = $derived(pilot?.sampleIdx ? pilot.sampleIdx.flat() : []);
  const pcoaView = $derived.by(() => {
    if (!pilot || !ds) return null;
    const ids = pilotSamples.map(i => ds.samples?.[i]);
    let labels = pilot.levels, colors = GROUP_COLORS, group = pilot.group;
    if (pcoaColorEff !== 'group') {
      // at most 10 levels: the most common ones, "other (N levels)" and "missing" (grey)
      const c = categorise(pilotSamples.map(i => ds.meta[pcoaColorEff][i]));
      labels = c.levels; group = c.index; colors = c.levels.map((l, i) => l === 'missing' ? '#b3bdb9' : COV_COLORS[i % COV_COLORS.length]);
    }
    let links = null;
    if (pilot.subject && pcoaLinks) {
      const S = pilot.sizes[0]; links = [];
      for (let g = 0; g + 1 < pilot.levels.length; g++) for (let i = 0; i < S; i++) links.push([g * S + i, (g + 1) * S + i]);
    }
    return { ids, labels, colors, group, links };
  });
  const pcoaColorEff = $derived(pcoaColor !== 'group' && pcoaColorOptions.includes(pcoaColor) ? pcoaColor : 'group');
  // columns worth colouring by: 2 or more values, and not an ID (a text column with a different value for most samples)
  const pcoaColorOptions = $derived(ds ? Object.keys(ds.meta).filter(c => {
    if (c === variable || c === pilot?.subject || c === subject) return false;
    const v = pilotSamples.map(i => ds.meta[c]?.[i]), k = categorise(v);
    const ints = v.filter(x => x != null && String(x).trim() !== ''), idCodes = ints.length && ints.every(x => Number.isInteger(Number(x))) && new Set(ints.map(String)).size >= Math.max(10, v.length / 2);
    return k.levels.filter(l => l !== 'missing').length >= 2 && !idCodes && (k.numeric || k.distinct <= Math.max(10, v.length / 2));
  }) : []);
  // sample indices per group for the pilot figures: the pilot's own filtered set (subjects with every level, samples
  // with covariate values) when it matches the current choice
  const figIdx = $derived(ds && variable && levels.length >= 2 && ds.meta[variable] ? levelIndex(ds, variable, levels, pilot && pilotFor === ds && pilot.levels.join('|') === levels.join('|') ? pilot.sampleIdx : null) : null);
  const figPaired = $derived(!!(pilot?.subject && figIdx === pilot?.sampleIdx));
  const depthView = $derived(rawDs && variable && levels.length >= 2 ? depthGroups(rawDs, variable, levels, GROUP_COLORS) : []);
  const alphaView = $derived(figIdx ? alphaPanels(ds, figIdx, levels, GROUP_COLORS) : []);
  // "Show test results" (off by default): exact p-values, no stars; the pilot is usually too small for them to settle anything
  let alphaTests = $state(false), daTests = $state(false);
  const alphaStats = $derived(alphaTests ? alphaView.map(p => { try { return compareGroups(p.groups.map(g => g.values), figPaired); } catch { return null; } }) : []);
  const alphaShown = $derived(alphaTests ? alphaView.map((p, i) => alphaStats[i] ? { ...p, note: `p = ${fmtPv(alphaStats[i].p)}`.replace('= <', '<'),
    noteTip: `${alphaStats[i].test}${alphaStats[i].exact ? ' (exact)' : ''}, two-sided: p = ${alphaStats[i].p.toPrecision(3)}` } : p) : alphaView);
  const prevView = $derived(figIdx ? prevalenceAbundance(ds, figIdx, cfg.taxaCap) : null);
  // group x covariate cell sizes. Categorical covariates: the joint cells a model-based simulator fits (as buildUnits:
  // all categorical covariates together; cells under 5 samples are pooled). A numeric covariate: its quartiles, as a
  // balance check only (no simulator fits numeric cells; resampling keeps each sample's own value).
  const cellView = $derived.by(() => {
    if (!pilot || !ds || !pilot.covInfo?.length) return null;
    const info = pilot.covInfo, cat = info.filter(c => c.type !== 'numeric'), num = info.filter(c => c.type === 'numeric');
    const pickNum = num.find(c => c.name === cellCov);
    let col, levelsOf, numeric = false;
    if (cat.length && !pickNum) {
      col = cat.map(c => c.name).join(' × ');
      const keys = pilotSamples.map(i => cat.map(c => String(ds.meta[c.name][i])).join(', '));
      const lv = [...new Set(keys)].sort((a, b) => a.localeCompare(b, undefined, { numeric: true }));
      levelsOf = { levels: lv, index: keys.map(k => lv.indexOf(k)) };
    } else {
      const c = pickNum || num[0]; col = c.name; numeric = true;
      levelsOf = categorise(pilotSamples.map(i => ds.meta[c.name][i]));
    }
    const counts = pilot.levels.map(() => levelsOf.levels.map(() => 0));
    pilot.group.forEach((g, j) => { if (levelsOf.index[j] >= 0) counts[g][levelsOf.index[j]]++; });
    return { col, rows: pilot.levels, cols: levelsOf.levels, counts, numeric, choices: [...(cat.length ? [{ v: '', l: cat.map(c => c.name).join(' × ') }] : []), ...num.map(c => ({ v: c.name, l: `${c.name} (numeric)` }))] };
  });

  // ---- report figures: simulated vs pilot (PERMANOVA runs keep one simulated dataset per design point) ----
  const examples = new Map();   // `${runId}|${x}` -> { rows, group, pilot, taxa, n, nB } (plain, not reactive: large)
  let exVer = $state(0), simPick = $state(null);
  // each example arrives as one flat Int32Array (rows x taxa); kept per run for at most 12 design points (the
  // earliest, the latest and evenly spaced ones in between), so long runs do not hold every simulated dataset
  function keepExample(id, ex) {
    const K = ex.taxa.length, rows = Array.from({ length: ex.group.length }, (_, i) => ex.flat.subarray(i * K, (i + 1) * K));
    examples.set(`${id}|${ex.x}`, { ...ex, rows, flat: undefined, tree: ds?.tree || null });   // the tree: UniFrac in the simulated-vs-pilot figures
    const mine = [...examples.keys()].filter(k => k.startsWith(`${id}|`));
    if (mine.length > 12) { const drop = mine[1 + Math.floor((mine.length - 2) / 2)]; examples.delete(drop); }
    exVer++;
  }
  const exFor = $derived.by(() => {
    exVer;   // re-run when a new example arrives
    const r = current; if (!r || r.cfg.analysis === 'da') return [];
    return [...examples.entries()].filter(([k]) => k.startsWith(`${r.id}|`)).map(([, v]) => v).sort((a, b) => a.x - b.x);
  });
  const exShown = $derived(exFor.find(e => e.x === simPick) || exFor.find(e => e.x === (focusOf(current)?.x ?? focusOf(current)?.n)) || exFor.at(-1));
  // computed once per run and design point (the pilot is subsampled to at most 300 samples for these figures)
  const figCache = new Map();
  const cached = (key, f) => { if (!figCache.has(key)) { try { figCache.set(key, f()); } catch (e) { figCache.set(key, null); } } return figCache.get(key); };
  // UniFrac context of a run's taxa (the run needed the tree, so it is there; null falls back to Bray–Curtis)
  const ufOf = e => DISTANCES[current.cfg.dist]?.tree && e?.tree ? cached(`uf|${current.id}`, () => unifracContext(parseNewick(e.tree), e.taxa)) : null;
  const simUF = $derived(exShown ? !!ufOf(exShown) : false);
  const simPcoa = $derived.by(() => { const e = exShown; if (!e) return null; return cached(`pcoa|${current.id}|${e.x}`, () => jointPcoa(pilotSubset(e.pilot), e, current.cfg.dist, ufOf(e))); });
  const simDist = $derived.by(() => {
    const e = exShown; if (!e) return null;
    const k = e.pilot.length, lv = current.cfg.levels;
    try {
      const sub = pilotSubset(e.pilot);
      const P = cached(`dpilot|${current.id}`, () => distanceSets(sub.flat(), sub.flatMap((g, gi) => g.map(() => gi)), k, current.cfg.dist, 20000, ufOf(e))), S = cached(`dsim|${current.id}|${e.x}`, () => distanceSets(e.rows, e.group, k, current.cfg.dist, 20000, ufOf(e)));
      if (!P || !S) return null;
      const sets = d => [...lv.map((l, g) => ({ label: `within ${l}`, color: GROUP_COLORS[g], values: d.within[g] })), ...lv.slice(1).map((l, g) => ({ label: `${lv[0]} vs ${l}`, color: '#5f7780', values: d.between[g + 1] }))];
      return [{ title: `Pilot (${sub.map(g => g.length).join(' + ')} samples${sub !== e.pilot ? ', subsampled' : ''})`, groups: sets(P) }, { title: `Simulated, n = ${e.n}${e.nB !== e.n ? ` and ${e.nB}` : ' per group'}`, groups: sets(S) }];
    } catch { return null; }
  });

  // ---- report figures: comparing runs ----
  const neededRows = $derived(shown.filter(r => r.cfg.powerType === 'apriori' && r.points.length).map(r => {
    const h = hitOf(r); return { id: r.id, label: r.label, color: r.color, n: h?.n, reached: !!h, max: Math.max(...r.points.map(p => p.n)), target: r.cfg.target };
  }));
  const neededRef = $derived(shown.find(r => r.cfg.powerType === 'apriori' && (r.cfg.method === 'resample' || r.cfg.method === 'auto') && r.points.length)?.id ?? null);

  // ---- report figures: differential abundance ----
  let daSet = $state('least'), daCount = $state(6), daLog = $state(true), volcanoGroup = $state('');
  const daSetEff = $derived(daSet === 'least' && !(current?.cfg.analysis === 'da' && current?.result?.perTaxon?.hits) ? 'abundant' : daSet);
  const daTaxaIdx = $derived.by(() => {
    if (!ds || levels.length < 2) return [];
    const byName = new Map(ds.taxa.map((t, i) => [t, i]));
    const pt = current?.cfg.analysis === 'da' ? current.result?.perTaxon : null;
    if (daSetEff === 'least' && pt?.hits) {
      return pt.taxa.map((name, t) => ({ name, rate: pt.times[t] ? pt.hits[t] / pt.times[t] : null, times: pt.times[t] }))
        .filter(x => x.rate != null && x.times >= 3).sort((a, b) => a.rate - b.rate).slice(0, daCount).map(x => byName.get(x.name)).filter(i => i != null);
    }
    if (daSetEff === 'diff' && volcano) return [...volcano.rows].sort((a, b) => a.p - b.p).slice(0, daCount).map(r => r.t);
    const pv = prevView; if (!pv) return [];
    return [...pv.taxa].sort((a, b) => b.rel - a.rel).slice(0, daCount).map(x => x.t);
  });
  const daPanels = $derived(figIdx ? taxonPanels(ds, figIdx, levels, GROUP_COLORS, daTaxaIdx) : []);
  const daStats = $derived(daTests && figIdx ? (() => { try { return taxonTests(ds, figIdx, daCfg.testPrev, figPaired); } catch { return null; } })() : null);
  const daShown = $derived(daStats ? daPanels.map((p, i) => { const r = daStats.byTaxon.get(daTaxaIdx[i]);
    return { ...p, note: r ? `q = ${fmtPv(r.q)}`.replace('= <', '<') : 'not tested', noteTip: r ? `${daStats.test}: p = ${r.p.toPrecision(3)}, BH-adjusted q = ${r.q.toPrecision(3)} (over ${daStats.tested} taxa)` : `Not tested: present in fewer than ${Math.round(daCfg.testPrev * 100)}% of samples` }; }) : daPanels);
  // the DA figures follow the selected DA run's settings (the form only before a run)
  const daCfg = $derived(current?.cfg.analysis === 'da' ? current.cfg : cfg);
  const daFC = $derived(daCfg.daEffect === 'pilot' ? daCfg.pilotMinFC : daCfg.fc);
  const volcano = $derived.by(() => {
    if (!figIdx) return null;
    const j = Math.max(1, levels.indexOf(volcanoGroup)), other = levels[j];
    try { const v = pilotVolcano(ds, figIdx[0], figIdx[j], daCfg.testPrev, figPaired); return v && { ...v, other }; } catch { return null; }
  });
  const fdrRuns = $derived(shown.filter(r => r.cfg.analysis === 'da' && r.points.length && r.points.some(p => p.fdr != null)));
  const pctFmt = v => `${Math.round(v * 100)}%`;
  const relFmt = v => v >= 0.01 ? `${+(v * 100).toPrecision(2)}%` : v > 0 ? `${+(v * 100).toPrecision(1)}%` : '0';
</script>

<a class="skip-link" href="#report">Skip to report</a>
<p class="visually-hidden" role="status">{status}</p>
<header class="topbar">
  <div class="brand">
    <svg class="mark" viewBox="0 0 32 32" aria-hidden="true"><path d="M4 26 C 11 25, 13 9, 28 6" fill="none" stroke="currentColor" stroke-width="3.2" stroke-linecap="round"/><line x1="3" y1="11" x2="29" y2="11" stroke="var(--safranin)" stroke-width="2" stroke-dasharray="3 2.5"/></svg>
    <span class="name">Nbiome</span>
    <span class="tag">Sample size and power for microbiome studies</span>
  </div>
  <nav>
    <div class="modes" role="group" aria-label="Kind of power analysis">
      <button type="button" class="mode" aria-pressed={page === 'sim'} onclick={() => page = 'sim'}>Microbiome simulation</button>
      <button type="button" class="mode" aria-pressed={page === 'classical'} onclick={() => page = 'classical'}>Classical tests</button>
    </div>
    <button type="button" class="link" onclick={() => aboutDlg.showModal()}>About the methods</button>
    <button type="button" class="link" onclick={() => citeDlg.showModal()}>Cite</button>
  </nav>
</header>

{#if page === 'classical'}
  <ClassicalPower pilot={pilotForClassical} version={VERSION} />
{:else}
<main class="layout">
  <form class="settings" onsubmit={e => { e.preventDefault(); run(); }} novalidate>
    <fieldset disabled={running}>
      <legend><span class="step">1</span>Data</legend>
      <label class="field"><span>Dataset</span>
        <select bind:value={source}>
          <option value="upload">Upload my own data</option>
          <optgroup label="Example datasets">
            {#each EXAMPLES as ex}<option value={ex.id}>{ex.label}</option>{/each}
          </optgroup>
        </select>
      </label>
      {#if source === 'upload'}<UploadPanel onload={d => setData(d, null)} />{/if}
      {#if loadError}<p class="error" role="alert">{loadError}</p>{/if}
      {#if rawDs}
        <p class="note">{rawDs.samples.length} samples, {rawDs.taxa.length} taxa{rawDs.taxonomy ? ', taxonomy' : ''}{rawDs.tree ? ', tree' : ''}. {#if depthQuantiles}Reads per sample: median {depthQuantiles.median.toLocaleString()}, minimum {depthQuantiles.min.toLocaleString()}.{/if}</p>
      {/if}
    </fieldset>

    {#if rawDs}
      <fieldset disabled={running}>
        <legend><span class="step">2</span>Groups</legend>
        <label class="field"><span>Compare by</span>
          <select bind:value={variable} onchange={onVariable}>{#each compareVars as v}<option>{v}</option>{/each}</select></label>
        <div class="field"><span>Groups to compare{groups.length > MAX_GROUPS ? ` (up to ${MAX_GROUPS})` : ''}</span>
          <ul class="picklist" aria-label="Groups to compare">
            {#each groups as [g, k]}
              {@const on = chosen.includes(g)}
              <li><label class="check tight"><input type="checkbox" checked={on} disabled={!on && chosen.length >= MAX_GROUPS} onchange={e => toggleGroup(g, e.currentTarget.checked)} />
                <span class="pick-name">{#if on}<i class="dot" style:background={GROUP_COLORS[levels.indexOf(g)]}></i>{/if}{g}</span><span class="pick-n">{k}</span></label></li>
            {/each}
          </ul>
        </div>
        {#if subjectOptions.length}
          <label class="field"><span>Design</span>
            <select value={subject ? 'paired' : 'independent'} onchange={e => { subject = e.currentTarget.value === 'paired' ? subjectOptions[0] : ''; if (subject) { cfg.method = 'resample'; if (cfg.daTest === 'ancombc2') cfg.daTest = 'maaslin3'; } }}>
              <option value="independent">Independent groups</option>
              <option value="paired">Paired or repeated measures (same subjects)</option>
            </select></label>
          {#if subject}
            <label class="field"><span>Subject ID column</span><select bind:value={subject}>{#each subjectOptions as c}<option>{c}</option>{/each}</select></label>
            <p class="note">{subjectN} subjects have a sample at every chosen level of {variable}. n counts subjects; permutations stay within subjects and the DA tests include the subject.</p>
          {/if}
        {/if}
        {#if chosen.length >= 2}
          <label class="field"><span>Reference {subject ? 'level' : 'group'}</span>
            <select bind:value={refLevel}>{#each chosen as g}<option value={g}>{g}</option>{/each}</select></label>
          {#if !subject}
            <label class="field"><span>Group size ratio (other ÷ {refLevel})</span>
              <input type="number" use:stepper={{ step: 0.1, min: 0.25, max: 4 }} bind:value={cfg.ratio} /></label>
          {/if}
        {:else}
          <p class="note">Tick at least two groups.</p>
        {/if}
        {#if covOptions.length}
          <div class="field"><span>Adjust for covariates</span>
            <ul class="picklist" aria-label="Covariates">
              {#each covOptions as c}
                <li><label class="check tight"><input type="checkbox" checked={covariates.includes(c.name)} onchange={e => toggleCov(c.name, e.currentTarget.checked)} />
                  <span class="pick-name">{c.name}</span><span class="pick-n">{c.type === 'numeric' ? 'numeric' : `${c.levels.length} levels`}{c.missing ? `, ${c.missing} missing` : ''}</span></label></li>
              {/each}
            </ul>
          </div>
          {#if covActive.length}<p class="note">The group effect is tested after the covariates; samples with a missing value are left out. {numericCov ? 'Numeric covariates need the resampling simulator, which keeps each sample\'s own values.' : 'Model-based simulators fit one model per group and covariate level (cells under 5 samples are pooled). Small cells make noisy fits that the simulator treats as real differences, so prefer resampling unless every cell has about 20 samples or more.'}</p>{/if}
        {/if}
      </fieldset>

    {:else if dataLoading}
      <!-- space for the Groups and Preprocessing steps while the example loads, so the form does not jump -->
      <div class="form-wait" aria-hidden="true"></div>
    {/if}

    <fieldset disabled={running}>
      <legend><span class="step">{rawDs ? 3 : 2}</span>Question</legend>
      <div class="choice2">
        <label class="method" class:chosen={cfg.analysis === 'permanova'}>
          <input type="radio" name="analysis" value="permanova" bind:group={cfg.analysis} />
          <span class="method-body"><strong>Do the communities differ?</strong><span>PERMANOVA on a distance</span></span>
        </label>
        <label class="method" class:chosen={cfg.analysis === 'da'}>
          <input type="radio" name="analysis" value="da" bind:group={cfg.analysis} />
          <span class="method-body"><strong>Which taxa differ?</strong><span>Differential abundance per taxon</span></span>
        </label>
      </div>
      {#if isDA}
        <p class="field-title">Differential abundance test</p>
        {#if WEBKIT_NO_R}<p class="note warn-note webkit-note">{WEBKIT_R_NOTE}</p>{/if}
        {#each Object.entries(DA_TESTS) as [id, t]}
          {@const off = (covActive.length > 0 && t.engine === 'js') || (!!subject && id === 'ancombc2') || (WEBKIT_NO_R && t.engine === 'r')}
          <label class="method" class:chosen={cfg.daTest === id} class:off={off}>
            <input type="radio" name="datest" value={id} bind:group={cfg.daTest} disabled={off} />
            <span class="method-body"><strong>{t.label}</strong><span>{TEST_INFO[id].text}</span>
              <small>{subject && id === 'ancombc2' ? 'Not available for paired designs: its false-discovery control needs a sensitivity analysis that takes minutes per dataset with subject terms' : subject && id === 'maaslin3' ? 'R in the browser; with the subject as a random intercept, several minutes per dataset' : subject && id === 'wilcox' ? 'Browser, seconds: signed-rank test within subject' : TEST_INFO[id].where}</small></span>
          </label>
        {/each}
        <p class="field-title">Effect to detect</p>
        <label class="field"><span>Effect</span>
          <select bind:value={cfg.daEffect}>
            <option value="spike">A fixed fold change on randomly chosen taxa</option>
            <option value="pilot">The differences observed in the pilot</option>
          </select></label>
        {#if cfg.daEffect === 'pilot'}
          <label class="field"><span>Count as a true difference when the pilot fold change is at least</span><input type="number" use:stepper={{ step: 0.1, min: 1.1, max: 16 }} bind:value={cfg.pilotMinFC} /></label>
          <label class="field"><span>Change only taxa present in at least this % of {refLevel} samples</span>
            <input type="number" use:stepper={{ step: 5, min: 0, max: 100 }} bind:value={() => +(cfg.spikeMinPrev * 100).toFixed(2), v => cfg.spikeMinPrev = v / 100} /></label>
          <p class="note">Every simulated dataset applies the pilot's observed fold change (capped at 16) to each taxon that differs by at least that much; the others stay unchanged.{cfg.powerType === 'sensitivity' ? ' The sensitivity analysis scales these log fold changes from 0.25 to 2 times.' : ''}</p>
        {:else}
        <div class="pair">
          {#if cfg.powerType === 'sensitivity'}
            <p class="field note-inline">Fold change: varied from 1.25 to 16 (sensitivity analysis)</p>
          {:else}
            <label class="field"><span>Fold change</span><input type="number" use:stepper={{ step: 0.1, min: 1.1, max: 20 }} bind:value={cfg.fc} /></label>
          {/if}
          <label class="field"><span>Taxa changed (%)</span><input type="number" use:stepper={{ step: 1, min: 1, max: 50 }} bind:value={() => +(cfg.spikeShare * 100).toFixed(2), v => cfg.spikeShare = v / 100} /></label>
        </div>
        <label class="field"><span>Change only taxa present in at least this % of {refLevel} samples</span>
          <input type="number" use:stepper={{ step: 5, min: 0, max: 100 }} bind:value={() => +(cfg.spikeMinPrev * 100).toFixed(2), v => cfg.spikeMinPrev = v / 100} /></label>
        <p class="note">{subject ? 'Each subject\'s own samples are the baseline (their order is randomised).' : `${refLevel} is the baseline.`} Each simulated {levels.length > 2 ? 'non-reference group' : 'second group'} gets the chosen taxa raised or lowered by the fold change, half each way.{#if pilotFC}{" "}In the pilot, the {pilotFC.k} taxa this common in both groups differ by a median of {pilotFC.median.toFixed(1)}-fold (90th percentile {pilotFC.q90.toFixed(1)}-fold).{/if}</p>
        {/if}
        <label class="field"><span>What changes</span>
          <select bind:value={cfg.spikeKind} disabled={cfg.method !== 'sd2'}>
            <option value="abundance">Abundance when present</option>
            <option value="prevalence">Prevalence (how often present)</option>
            <option value="both">Both</option>
          </select></label>
        {#if cfg.method !== 'sd2'}<p class="note">Prevalence changes need the SparseDOSSA2 simulator.</p>{/if}
      {:else}
        <label class="field"><span>Distance</span>
          <select bind:value={cfg.dist}>
            {#each Object.entries(DISTANCES) as [k, d]}<option value={k} disabled={d.tree && !treeOk}>{d.label}{d.tree && !treeOk ? ' (needs a tree)' : ''}</option>{/each}
          </select></label>
        {#if statedMode}
          {#if cfg.powerType === 'sensitivity'}
            <p class="note">Effect size: ω² from 0.001 upward until power reaches the target (sensitivity analysis).</p>
          {:else}
            <label class="field"><span>Effect to plan for</span>
              <select bind:value={cfg.statedEffect}>{#each Object.entries(STATED_EFFECTS) as [k, t]}<option value={k}>{t}</option>{/each}</select></label>
            {#if cfg.statedEffect === 'omega2'}
              <label class="field"><span>ω² (bias-adjusted, two equal groups)</span><input type="number" use:stepper={{ step: 0.001, min: 0.0005, max: 0.5 }} bind:value={cfg.statedOmega2} /></label>
            {:else if cfg.statedEffect === 'cohenf'}
              <label class="field"><span>Cohen's f (f² = ω² / (1 − ω²))</span><input type="number" use:stepper={{ step: 0.01, min: 0.01, max: 1 }} bind:value={cfg.statedF} /></label>
            {/if}
          {/if}
          {#if pilotJack}
            <p class="note pilot-omega">Pilot: ω² = {pilotJack.w2.toFixed(4)} (jackknife SE {pilotJack.se.toFixed(4)}). Safeguard ω² = {pilotJack.safeguard.toFixed(4)}, the lower limit of its two-sided 60% interval; 80% range {pilotJack.lo.toFixed(4)} to {pilotJack.hi.toFixed(4)}.{#if (cfg.statedEffect === 'safeguard' || cfg.statedEffect === 'point') && !(plannedOmega > 0)}{" "}This is not above 0, so the pilot shows no detectable effect: power equals α wherever the stated effect is used.{/if}{#if cfg.statedEffect === 'safeguard' || cfg.statedEffect === 'point'}{" "}The run also draws power over the 80% range as a band.{/if}</p>
          {:else if (cfg.statedEffect === 'safeguard' || cfg.statedEffect === 'point') && pilot}
            <p class="note warn-note">The pilot ω² is computed for two independent groups on Bray–Curtis.</p>
          {:else if cfg.statedEffect === 'cohenf' && plannedOmega > 0}
            <p class="note">Cohen's f = {cfg.statedF} is ω² = {plannedOmega.toFixed(4)}.</p>
          {/if}
          <label class="field"><span>Reference samples (both simulated groups are drawn from these)</span>
            <select bind:value={cfg.statedRef}>
              <option value="pooled">All pilot samples, pooled (labels ignored)</option>
              <option value="group">The pilot's {levels[0] ?? 'reference'} group</option>
              <optgroup label="A bundled cohort (must match your population)">
                {#each REF_COHORTS as rc}<option value={`ex:${rc.id}`}>{rc.label}</option>{/each}
              </optgroup>
            </select></label>
          <p class="note">{#if cfg.statedRef === 'pooled'}Pooling includes the pilot's own group difference, so it slightly overstates the spread within groups: the conservative direction.{:else if cfg.statedRef === 'group'}Only the {levels[0]} samples are used.{:else}{cohortError || (cohort ? cohort.label + '.' : 'Loading…')} A public cohort is the "matched public cohort" option: it should come from the population you plan to sample (body site, sequencing method, country).{/if}{#if refMax}{" "}This reference set supports up to <strong>{refMax} per group</strong>; {levels.length > 2 ? `all ${levels.length} groups are` : 'both groups are'} drawn from it without replacement.{/if}</p>
        {:else if cfg.powerType === 'sensitivity'}
          <p class="note">Effect size: varied from the full pilot effect down to 10% of it (sensitivity analysis).</p>
        {:else}
          <label class="field"><span>Mixing share w (%)</span><input type="number" use:stepper={{ step: 5, min: 5, max: 100 }} bind:value={cfg.effect} /></label>
          {@const pe = pilot && (pilot.adjusted || pilot.permanova)}
          <p class="note">Each simulated sample in a non-reference group keeps its own group's profile with probability w and otherwise comes from the reference group, so the difference shrinks as w falls. ω² scales roughly with w²: 50% gives about a quarter of the pilot's ω²{pe ? ` = ${pe.w2.toFixed(4)} (Cohen's f = ${cohenF(pe.w2).toFixed(3)})` : ''}.</p>
        {/if}
      {/if}
    </fieldset>

    {#if rawDs}
      <fieldset disabled={running}>
        <legend><span class="step">4</span>Preprocessing</legend>
        <div class="pair">
          <label class="field"><span>Minimum reads per sample</span><input type="number" min="0" step="100" bind:value={prep.minDepth} /></label>
          <label class="field"><span>Minimum prevalence (%)</span><input type="number" min="0" max="90" step="1" bind:value={prep.minPrevalence} oninput={() => prevTouched = true} /></label>
        </div>
        {#if prevTouched && +prep.minPrevalence !== typicalPrev}
          <p class="note prev-note">Typical here: {typicalPrev}% ({prevWhy}). <button type="button" class="inline-link" onclick={() => { prevTouched = false; prep.minPrevalence = typicalPrev; }}>Use {typicalPrev}%</button></p>
        {:else}
          <p class="note prev-note">{typicalPrev}% prevalence is typical {cfg.analysis === 'da' ? 'for differential abundance' : `for ${DISTANCES[cfg.dist].label.replace(/ \(.*\)$/, '')}`}: {prevWhy}. Reads: 1,000 per sample is a common convention for amplicon data; library-size effects are strongest below about 1,000 (Weiss et al. 2017).</p>
        {/if}
        {#if depthCheck?.shotgun && depthCheck.cut < 100000}
          <p class="note warn-note">The median depth is {depthQuantiles.median.toLocaleString()} reads, as in shotgun data, so {depthCheck.cut.toLocaleString()} reads removes almost nothing. Shallow shotgun profiling of stool recovers species and functional profiles from about 0.5 million reads per sample (Hillmann et al. 2018).</p>
        {:else if depthCheck && depthCheck.share > 0.1}
          <p class="note warn-note">{depthCheck.below} of the {depthCheck.n} compared samples ({Math.round(depthCheck.share * 100)}%) have fewer than {depthCheck.cut.toLocaleString()} reads{prep.rarefy && +prep.rarefyDepth >= +prep.minDepth ? ' (the rarefying depth)' : ''} and will be removed. See the sequencing depth figure before raising it further.</p>
        {/if}
        <label class="field"><span>Taxonomic level</span>
          <select bind:value={prep.rank} disabled={!rawDs.taxonomy}>
            <option value="feature">Features (OTU or ASV)</option>
            {#each rawDs.taxonomy?.ranks || [] as r}<option value={r}>{r}</option>{/each}
          </select></label>
        <label class="check"><input type="checkbox" bind:checked={prep.rarefy}
          onchange={() => { if (prep.rarefy && !prep.rarefyDepth) prep.rarefyDepth = depthQuantiles?.q10 || 1000; }} /> Rarefy to an even depth</label>
        {#if prep.rarefy}
          <label class="field"><span>Reads per sample after rarefying</span><input type="number" min="100" step="100" bind:value={prep.rarefyDepth} /></label>
        {/if}
        {#if ds?.prepLog?.length}<p class="note">{ds.prepLog.join('; ')}.</p>{/if}
      </fieldset>
    {:else if dataLoading}
      <div class="form-wait-pre" aria-hidden="true"></div>
    {/if}

    <fieldset disabled={running}>
      <legend><span class="step">{rawDs ? 5 : 3}</span>Simulation</legend>
      {#if WEBKIT_NO_R && !isDA}<p class="note warn-note webkit-note">{WEBKIT_R_NOTE}</p>{/if}
      {#each Object.entries(METHODS).filter(([, m]) => !isDA || !m.permOnly) as [id, m]}
        {#if !isDA && id === 'dm'}<p class="field-title upper">Upper bound: a model fitted to each pilot group</p>{/if}
        <label class="method" class:chosen={cfg.method === id} class:off={!simAllowed(id)}>
          <input type="radio" name="method" value={id} bind:group={cfg.method} disabled={!simAllowed(id)} onchange={() => stashedMethod = null} />
          <span class="method-body"><strong>{m.label}{!isDA && id === 'auto' ? ' (recommended)' : ''}</strong><span>{subject && id === 'resample' ? 'Draws whole subjects (all their samples) without replacement. n cannot exceed the number of subjects.' : isDA && id === 'resample' ? 'Splits real reference-group samples into the simulated groups, then adds the changes. The total cannot exceed the reference group.' : isDA && METHOD_INFO_DA[id] ? METHOD_INFO_DA[id].text : METHOD_INFO[id].text}</span><small>{!simAllowed(id) ? (m.permOnly ? statedWhy : subject ? 'Not available for paired designs' : 'Not available with numeric covariates') : METHOD_INFO[id].where}</small></span>
        </label>
      {/each}
      {#if statedMode && cfg.powerType === 'sequential' && !METHODS[cfg.method].permOnly}<p class="note">Sequential designs are always simulated with the stated-effect design.</p>{/if}
      {#if !isDA && cfg.method === 'auto' && halfPilot}<p class="note">Here: resampling for n ≤ {halfPilot} per group (half the smallest pilot group), the stated effect for larger n{refMax ? `, up to ${refMax} per group` : ''}.</p>{/if}
      {#if METHODS[cfg.method].engine === 'r'}
        <label class="field"><span>Taxa used for the model fit (most prevalent)</span><input type="number" min="20" max="1000" step="10" bind:value={cfg.taxaCap} /></label>
        {#if cfg.method === 'sd2'}<label class="check"><input type="checkbox" bind:checked={cfg.sd2Exact} /> Exact high-precision fit (3 to 4 times slower)</label>{/if}
      {/if}
      {#if !isDA && MODEL_BASED.includes(cfg.method)}<p class="note warn-note">Model-based simulators fitted to two pilot groups overstated power by 37 to 65 points on average in our tests, because each group's fit absorbs the pilot's chance differences. Treat the result as an upper bound; "Resampling, then stated effect" is more accurate.</p>{/if}
      {#if isDA && cfg.method !== 'resample'}<p class="note">The model is fitted to the reference group only{covActive.length ? ', one fit per covariate level' : ''}.</p>{/if}
      {#if isDA && METHODS[cfg.method].engine === 'r' && !covActive.length}
        <label class="field"><span>R instances generating datasets in parallel</span><input type="number" min="1" max="8" bind:value={cfg.rSimInstances} /></label>
      {/if}
    </fieldset>

    <fieldset disabled={running}>
      <legend><span class="step">{rawDs ? 6 : 4}</span>Power analysis</legend>
      <label class="field"><span>Type of power analysis</span>
        <select bind:value={cfg.powerType}>{#each Object.entries(POWER_TYPES).filter(([k]) => !isDA || k !== 'sequential') as [k, t]}<option value={k}>{t}</option>{/each}</select></label>
      {#if cfg.powerType === 'apriori'}
        <div class="pair three">
          <label class="field"><span>Smallest n</span><input type="number" min="2" bind:value={cfg.nFrom} /></label>
          <label class="field"><span>Largest n</span><input type="number" min="2" bind:value={cfg.nTo} /></label>
          <label class="field"><span>Step</span><input type="number" min="1" bind:value={cfg.nStep} /></label>
        </div>
      {:else if cfg.powerType === 'sequential'}
        <label class="field"><span>Batch design</span><select bind:value={cfg.seqDesign}><option value="pocock">Group-sequential: test after every batch, stop when significant</option><option value="internal">Internal pilot: re-estimate n after the first batch, test once</option></select></label>
        {#if cfg.seqDesign === 'internal'}
        <div class="pair three">
          <label class="field"><span>First batch (n per group)</span><input type="number" min="2" bind:value={cfg.ipFirst} /></label>
          <label class="field"><span>New n in steps of</span><input type="number" min="1" bind:value={cfg.ipStep} /></label>
          <label class="field"><span>Largest n per group</span><input type="number" min="2" bind:value={cfg.seqMax} /></label>
        </div>
        <p class="note">After the first batch, its safeguard ω² (the point estimate minus 0.84 jackknife SE) sets the final n: the smallest n, in the steps given, at which the stated-effect design reaches the target power at that ω². All samples are then tested once at α. Re-estimating from the point estimate instead raised the false-positive rate to 7% in our tests, so the safeguard is used. The report gives power, the false-positive rate and the expected n.</p>
        {:else}
        <div class="pair">
          <label class="field"><span>Look every (n per group)</span><input type="number" min="2" bind:value={cfg.seqStep} /></label>
          <label class="field"><span>Largest n per group</span><input type="number" min="2" bind:value={cfg.seqMax} /></label>
        </div>
        <p class="note">{seqLooks && seqLooks <= MAX_LOOKS && +cfg.alpha > 0 && +cfg.alpha < 0.5 ? `${seqLooks} look${seqLooks > 1 ? 's' : ''}, each tested at the Pocock nominal level ${fmtNominal(pocockNominal(seqLooks, +cfg.alpha))} so that the overall α is ${+cfg.alpha}. The study stops at the first significant look.` : `The largest n must be a multiple of the look interval, with at most ${MAX_LOOKS} looks, and α must be below 0.5.`} Simulated with the stated-effect design; the report gives power and the expected n with and without the effect.</p>
        {#if seqLooks > 1 && seqLooks <= MAX_LOOKS && +cfg.alpha > 0 && +cfg.alpha < 0.5 && +cfg.perms > 0 && pocockNominal(seqLooks, +cfg.alpha) * (+cfg.perms + 1) < 5}
          {@const nom = pocockNominal(seqLooks, +cfg.alpha)}
          <p class="note warn-note">With {cfg.perms} permutations the smallest p-value is 1/{+cfg.perms + 1}, so fewer than 5 values can fall below the nominal level {fmtNominal(nom)} and each look tests at a lower level than planned. Use at least {Math.ceil(5 / nom / 1000) * 1000 - 1} permutations (under Replicates, limits and seed).</p>
        {/if}
        {/if}
      {:else}
        <label class="field"><span>Sample size per group{cfg.ratio !== 1 ? ` (${refLevel})` : ''}</span><input type="number" min="2" bind:value={cfg.nFixed} /></label>
      {/if}
      {#if statedMode && refMax && plannedMax > refMax}
        <p class="note warn-note">The reference set supports up to {refMax} per group ({levels.length > 2 ? 'all groups are' : 'both groups are'} drawn from it without replacement){cfg.powerType === 'apriori' ? `, so n above ${refMax} will not be tested` : ''}. For more, use a larger set of samples from the same kind of population: only control-type samples are needed, not cases. The bundled cohorts under Question are examples, if they match your population.</p>
      {/if}
      <div class="pair">
        {#if cfg.powerType !== 'posthoc' && (cfg.powerType !== 'sequential' || cfg.seqDesign === 'internal')}
          <label class="field"><span>{isDA ? 'Target share of changed taxa found' : cfg.powerType === 'sequential' ? 'Power (1 − β) for the new n' : 'Power (1 − β)'}</span><input type="number" use:stepper={{ step: 0.05, min: 0.1, max: 0.99 }} bind:value={cfg.target} /></label>
        {/if}
        <label class="field"><span>{isDA ? 'False discovery rate (q)' : 'Significance level α'}</span><input type="number" use:stepper={{ step: 0.01, min: 0.001, max: 0.2 }} bind:value={cfg.alpha} /></label>
      </div>
      {#if cfg.powerType === 'apriori'}<label class="check"><input type="checkbox" bind:checked={cfg.stopAtTarget} /> Stop once the target is reached</label>{/if}
      {#if cfg.powerType === 'sequential' && statedWhy}<p class="note warn-note">{statedWhy} Sequential designs use it.</p>{/if}
      <details>
        <summary>Replicates, limits and seed</summary>
        {#if isDA}
          <div class="pair">
            <label class="field"><span>Datasets per n</span><input type="number" min="5" max="500" step="5" bind:value={cfg.daReps} /></label>
            <label class="field"><span>Test taxa in at least (%) of samples</span><input type="number" use:stepper={{ step: 1, min: 0, max: 90 }} bind:value={() => +(cfg.testPrev * 100).toFixed(2), v => cfg.testPrev = v / 100} /></label>
          </div>
          {#if METHODS[cfg.method].engine !== 'r'}
            <label class="field"><span>Taxa kept, most prevalent first (0 = all)</span><input type="number" min="0" max="100000" step="50" bind:value={cfg.daTaxaCap} /></label>
            <p class="note">Fewer taxa make each test faster, mainly MaAsLin 3 in paired designs (several minutes per dataset with 1,000 taxa). The changed taxa are drawn from the kept ones, and the false discovery rate is controlled over fewer taxa, so sensitivity can be a little higher than with all taxa.</p>
          {/if}
          {#if DA_TESTS[cfg.daTest].engine === 'r'}
            <label class="field"><span>R instances running tests in parallel (each uses about 0.5 GB)</span><input type="number" min="1" max={Math.max(1, cores)} bind:value={cfg.rInstances} /></label>
          {/if}
        {:else}
          <div class="pair">
            <label class="field"><span>Replicates per n</span><input type="number" min="10" max="2000" step="10" bind:value={cfg.reps} /></label>
            <label class="field"><span>Permutations</span><input type="number" min="99" max="9999" step="100" bind:value={cfg.perms} /></label>
          </div>
        {/if}
        <div class="pair three">
          <label class="field"><span>Time limit (min)</span><input type="number" min="1" max="120" bind:value={cfg.maxMinutes} /></label>
          <label class="field"><span>Workers</span><input type="number" min="1" max={cores} bind:value={cfg.workers} /></label>
          <label class="field"><span>Seed</span><input type="number" min="1" bind:value={cfg.seed} /></label>
        </div>
      </details>
    </fieldset>

    <div class="actions">
      {#if running}
        <div class="bar" role="progressbar" aria-valuemin="0" aria-valuemax={total || 1} aria-valuenow={done}><div style:width={total ? `${(done / total) * 100}%` : '0%'}></div></div>
        <p class="note">{phase}. {total ? `${done} of ${total} ${isDA ? 'datasets' : 'replicates'}. ` : ''}{fmtTime(elapsed)} of {cfg.maxMinutes} min. Settings are locked while the analysis runs.</p>
        <button type="button" class="stop" onclick={stop}>Stop</button>
      {:else}
        <button type="submit" class="primary" disabled={!valid}>{runLabel}</button>
      {/if}
    </div>
  </form>

  <article class="report" id="report" tabindex="-1">
    <header class="report-head">
      <div>
        <h1>Simulation power report</h1>
        <p class="sub">{rawDs ? rawDs.label : 'No data loaded'}{levels.length >= 2 ? `. ${variable}: ${levels.join(' vs ')}` : ''}{covActive.length ? `, adjusted for ${covActive.join(', ')}` : ''}</p>
      </div>
      <div class="report-actions">
        <span class="report-tools">
          <button type="button" class="tool" onclick={() => setAll(true)}>Expand all</button>
          <button type="button" class="tool" onclick={() => setAll(false)}>Collapse all</button>
        </span>
        {#if shown.some(r => r.points.length)}<button type="button" class="tool" onclick={downloadCsv}>Download results (CSV)</button>{/if}
        <button type="button" class="tool" onclick={() => window.print()}>Print or save as PDF</button>
      </div>
    </header>

    {#snippet pilotSection()}
    <Section title="Pilot data">
      {#if pilotError}<p class="error">{pilotError}</p>{/if}
      {#if pilot && pcoaView}
        <div class="pilot">
          <Figure title={`PCoA of the pilot samples (${DISTANCES[pilot.dist].label})`} data={() => pilot.pcoa.x.map((x, i) => ({ sample: pcoaView.ids[i], group: pilot.levels[pilot.group[i]], ...(pcoaColorEff !== 'group' ? { [pcoaColorEff]: pcoaView.labels[pcoaView.group[i]] } : {}), PCoA1: x, PCoA2: pilot.pcoa.y[i] }))}>
            {#snippet controls()}
              <label>Colour by <select value={pcoaColorEff} onchange={e => pcoaColor = e.currentTarget.value}><option value="group">{variable} (compared groups)</option>{#each pcoaColorOptions as c}<option value={c}>{c}</option>{/each}</select></label>
              <label><input type="checkbox" bind:checked={pcoaEllipses} /> 95% ellipses</label>
              {#if pilot.subject}<label><input type="checkbox" bind:checked={pcoaLinks} /> Join each subject's samples</label>{/if}
            {/snippet}
            <PcoaPlot x={pilot.pcoa.x} y={pilot.pcoa.y} group={pcoaView.group} labels={pcoaView.labels} explained={pilot.pcoa.explained} colors={pcoaView.colors} ids={pcoaView.ids} links={pcoaView.links} ellipses={pcoaEllipses} />
            {#snippet caption()}Principal coordinates of the pilot samples ({DISTANCES[pilot.dist].label}){pcoaEllipses ? ', with 95% ellipses' : ''}{pcoaColorEff !== 'group' ? `, coloured by ${pcoaColorEff}${categorise(pilotSamples.map(i => ds.meta[pcoaColorEff]?.[i])).numeric ? ' (quartiles)' : ''}` : ''}.{pilot.subject && pcoaLinks ? ` Lines join the samples of each subject (${pilot.subject}): short lines mean subjects change little between levels, which is where pairing gains power.` : ''} Hover over a point for its sample ID.{/snippet}
          </Figure>
          <dl class="stats">
            <div><dt>{pilot.subject ? `Subjects with every level (${pilot.subject})` : 'Samples'}{pilot.missing ? ` (${pilot.missing} samples without values left out)` : ''}</dt><dd>{pilot.subject ? `${pilot.subjects} subjects × ${pilot.levels.length} levels` : pilot.levels.map((l, g) => `${pilot.sizes[g]} ${l}`).join(', ')}</dd></div>
            <div><dt>Median reads</dt><dd>{pilot.depth.map(d => d[Math.floor(d.length / 2)].toLocaleString()).join(', ')}</dd></div>
            {#if pilot.adjusted}
              <div><dt>Observed effect after {[pilot.subject ? 'subject' : '', ...pilot.covariates].filter(Boolean).join(', ')}, PERMANOVA R²</dt><dd class="big">{pilot.adjusted.R2.toFixed(3)}</dd></div>
              <div><dt>Pseudo-F, adjusted</dt><dd>{Number.isFinite(pilot.adjusted.F) ? pilot.adjusted.F.toFixed(2) : 'n/a'}, p = {fmtP(pilot.adjusted.p)}</dd></div>
              <div><dt>{pilot.subject ? 'Subjects' + (pilot.covariates.length ? ' and covariates' : '') : 'Covariates'} explain</dt><dd>R² = {pilot.adjusted.R2cov.toFixed(3)}; unadjusted group R² = {pilot.permanova.R2.toFixed(3)}</dd></div>
            {:else}
              <div><dt>Observed effect, PERMANOVA R²</dt><dd class="big">{pilot.permanova.R2.toFixed(3)}</dd></div>
              <div><dt>Pseudo-F</dt><dd>{pilot.permanova.F.toFixed(2)}, p = {fmtP(pilot.permanova.p)}</dd></div>
              {#if pilot.permanova.jack}
                {@const sg = safeguard(pilot.permanova.jack)}
                <div><dt>Bias-adjusted ω²{pilot.adjusted ? ', after the covariates' : ''} (jackknife SE)</dt><dd>{sg.w2.toFixed(4)} ({sg.se.toFixed(4)})</dd></div>
                <div><dt>Safeguard ω² (lower 60% limit); 80% range</dt><dd>{sg.safeguard.toFixed(4)}; {sg.lo.toFixed(4)} to {sg.hi.toFixed(4)}</dd></div>
              {/if}
            {/if}
            <div><dt>Dispersion, PERMDISP</dt><dd>F = {pilot.betadisper.F.toFixed(2)}, p = {fmtP(pilot.betadisper.p)}</dd></div>
          </dl>
        </div>
        {#if pilot.adjusted && pilot.adjusted.df < pilot.levels.length - 1}
          <p class="caution">The covariates {pilot.covariates.join(', ')} are {pilot.adjusted.df === 0 ? 'completely' : 'partly'} confounded with {variable}: after adjusting, the group term keeps {pilot.adjusted.df} of {pilot.levels.length - 1} degrees of freedom. Choose covariates that vary within groups.</p>
        {/if}
        {#if pilot.betadisper.p < 0.05}
          <p class="caution">The groups differ in dispersion (PERMDISP p = {fmtP(pilot.betadisper.p)}). PERMANOVA is sensitive to this, so part of the estimated power may reflect a difference in spread rather than in composition.</p>
        {/if}
      {:else if pilotBusy || dataLoading}<p class="note pilot-wait">{dataLoading ? 'Loading the example data…' : 'Summarising the pilot data…'}</p>
      {:else if !pilotError}<p class="note">{rawDs ? 'Choose two groups to see the pilot data.' : 'Upload your data, or choose an example dataset, to see the pilot data.'}</p>{/if}

      {#if composition}
        <Figure title="Mean composition per group" data={() => composition.taxa.map((t, i) => Object.fromEntries([["taxon", t], ...composition.groups.map(g => [g.label, g.shares[i]])]))}>
          <CompositionBars groups={composition.groups} taxa={composition.taxa} />
          {#snippet caption()}Mean relative abundance per group: the {composition.taxa.length - 1} most abundant taxa at {composition.rank} level. Hover over a segment for its share.{/snippet}
        </Figure>
      {/if}

      {#if cellView}
        <Figure title="Samples per group and covariate cell" data={() => cellView.rows.flatMap((r, i) => cellView.cols.map((c, j) => ({ [variable]: r, [cellView.col]: c, samples: cellView.counts[i][j] })))}>
          {#snippet controls()}
            {#if cellView.choices.length > 1}<label>Cells by <select bind:value={cellCov}>{#each cellView.choices as c}<option value={c.v}>{c.l}</option>{/each}</select></label>{/if}
          {/snippet}
          <TilePlot rows={cellView.rows} cols={cellView.cols} counts={cellView.counts} small={cellView.numeric ? 0 : 5} rowTitle={variable} colTitle={cellView.col + (cellView.numeric ? ' (quartiles)' : '')} />
          {#snippet caption()}{#if cellView.numeric}Pilot samples per {variable} group across the quartiles of {cellView.col}: a balance check only. Simulators do not fit numeric covariates by cell; resampling keeps each sample's own value, and model-based simulators cannot adjust for numeric covariates.{:else}Pilot samples in each {variable} × {cellView.col} cell (all categorical covariates together). A model-based simulator fits each cell separately; cells with fewer than 5 samples (outlined) are pooled within their group, and small cells add estimation noise that can look like a group difference.{/if}{/snippet}
        </Figure>
      {/if}

      {#if depthView.length}
        <Figure title="Sequencing depth per sample" data={() => depthView.flatMap(g => g.values.map((v, i) => ({ sample: g.ids[i], group: g.label, reads: v })))}>
          {#snippet controls()}<label><input type="checkbox" bind:checked={depthLog} /> Log scale</label>{/snippet}
          <BoxPlot panels={[{ groups: depthView }]} ylabel="Reads per sample" log={depthLog} fmt={v => Math.round(v).toLocaleString()} panelHeight={240} minPanel={300}
            refline={Math.max(prep.minDepth, prep.rarefy ? prep.rarefyDepth || 0 : 0) > 1 ? { v: Math.max(prep.minDepth, prep.rarefy ? prep.rarefyDepth || 0 : 0), label: `minimum ${Math.max(prep.minDepth, prep.rarefy ? prep.rarefyDepth || 0 : 0).toLocaleString()} reads` } : null} aria="Sequencing depth per sample by group" />
          {#snippet caption()}Reads per sample in each group, before filtering. Samples below the dashed line are removed{prep.rarefy ? ', and the rest are rarefied to it' : ''}. A large difference in depth between groups can itself separate them in Bray–Curtis and Jaccard distances; consider rarefying.{/snippet}
        </Figure>
      {/if}

      {#if alphaView.length}
        <Figure title="Alpha diversity per group" data={() => alphaView[0].groups.flatMap((g, gi) => g.values.map((v, i) => ({ sample: g.ids[i], group: g.label, shannon: v, observed_taxa: alphaView[1].groups[gi].values[i],
            ...(alphaTests ? { shannon_p: alphaStats[0]?.p, observed_taxa_p: alphaStats[1]?.p, test: alphaStats[0]?.test } : {}) })))}>
          {#snippet controls()}<label>Show as <select bind:value={alphaMode}><option value="box">box plots</option><option value="violin">violins</option></select></label>
            <label><input type="checkbox" bind:checked={alphaTests} /> Show test results</label>{/snippet}
          <BoxPlot panels={alphaShown} mode={alphaMode} panelHeight={230} minPanel={260} aria="Alpha diversity by group" />
          {#snippet caption()}Shannon diversity and the number of observed taxa per sample{prep.rarefy ? ' (after rarefying)' : ' (not rarefied, so observed taxa partly track sequencing depth)'}. Each point is a sample; boxes show the median and quartiles, whiskers 1.5 × IQR.{#if alphaTests && alphaStats[0]}{" "}p-values: {alphaStats[0].test}{figPaired ? ' (samples paired by subject)' : ''}, two-sided, not adjusted for testing two measures. A pilot is usually too small for p &gt; 0.05 to mean there is no difference.{/if}{/snippet}
        </Figure>
      {/if}

      {#if prevView}
        {@const capOn = cfg.method === 'sd2' || cfg.method === 'midas'}
        <Figure title="Prevalence and abundance of taxa" data={() => prevView.taxa.map(t => ({ taxon: t.name, prevalence: t.prev, mean_relative_abundance: t.rel, in_model_fit: t.kept }))}>
          <ScatterPlot xlog xlabel="Mean relative abundance" ylabel="Prevalence (share of samples)" xfmt={relFmt} yfmt={pctFmt} ydomain={[0, 1.02]}
            points={prevView.taxa.map(t => ({ x: t.rel, y: t.prev, color: capOn ? (t.kept ? 'var(--g1)' : 'var(--g-off)') : 'var(--g1)', r: 2.6, opacity: 0.6, tip: `${t.name}\nprevalence ${pctFmt(t.prev)}, mean ${relFmt(t.rel)}${capOn ? (t.kept ? '\nused in the model fit' : '\nnot in the model fit') : ''}` }))}
            legend={capOn ? [{ label: `in the ${METHODS[cfg.method].label} fit (${prevView.kept})`, color: 'var(--g1)' }, { label: `left out (${prevView.total - prevView.kept})`, color: 'var(--g-off)' }] : []} aria="Prevalence against mean relative abundance per taxon" />
          {#snippet caption()}Each point is a taxon in the compared samples ({prevView.n} samples, {prevView.total} taxa). {capOn ? `${METHODS[cfg.method].label} is fitted to the ${prevView.kept} most prevalent taxa (setting "Taxa used for the model fit"), which hold ${pctFmt(prevView.keptShare)} of the mean relative abundance.` : 'SparseDOSSA2 and MIDASim fit only the most prevalent taxa; choose one of them to see which taxa are kept.'} Rare, low-prevalence taxa are hard to simulate and hard to detect.{/snippet}
        </Figure>
      {/if}
    </Section>
    {/snippet}


    <Section title="Power">
      {#if current}
        {@const h = hitOf(current)}
        {@const c = current.cfg}
        {@const da = c.analysis === 'da'}
        <div class="verdict" tabindex="-1">
          {#if !current.result && running}
            <p class="big">Running</p><p>{phase}</p>
          {:else if current.result && statedRun(c) && current.result.stated?.effect && !(current.result.stated.effect.target > 0) && current.points.every(p => p.src !== 'stated' || p.noEffect)}
            <p class="big">No detectable effect</p>
            <p>The planned ω² ({num(current.result.stated.effect.target, 4)}{c.statedEffect === 'safeguard' ? ', the safeguard value of the pilot' : ''}) is not above 0, so power equals α = {c.alpha} wherever the stated-effect design is used{current.result.stated.effect.band?.[1] > 0 ? `; at the top of the pilot's 80% range (ω² = ${num(current.result.stated.effect.band[1], 4)}) the band shows what a real effect of that size would give` : ''}. State the smallest effect worth detecting instead, or run a sensitivity analysis.</p>
          {:else if c.powerType === 'sequential' && current.points[0]?.seq}
            {@const q = current.points[0].seq}
            <p class="big"><span class="num" style:color={current.color}>{pct(q.h1.reject)}</span> power, on average {q.h1.meanN.toFixed(0)} per group</p>
            {#if q.design === 'internal'}
            <p>A first batch of {q.n1} per group, then n re-estimated from its safeguard ω² (up to {current.points[0].n} per group) and one test at the end. A fixed design with {current.points[0].n} per group has {pct(q.h1.fixed)} power. Without an effect the design rejects {(100 * q.h0.reject).toFixed(1)}% of the time (nominal {+(100 * c.alpha).toPrecision(3)}%) and uses on average {q.h0.meanN.toFixed(0)} per group.</p>
            {:else}
            <p>Looking every {q.step} per group up to {current.points[0].n} (Pocock, nominal level {fmtNominal(q.nominal)} at each of {q.K} looks). A fixed design with {current.points[0].n} per group has {pct(q.h1.fixed)} power. Without an effect the design rejects {(100 * q.h0.reject).toFixed(1)}% of the time (nominal {+(100 * c.alpha).toPrecision(3)}%) and uses on average {q.h0.meanN.toFixed(0)} per group.</p>
            {#if q.h1.fixed - q.h1.reject > 0.1}<p>Stopping early costs power here: for weak effects a sequential design can lose about half the power of the fixed design, and saves samples mainly when the effect is large.</p>{/if}
            {/if}
          {:else if c.powerType === 'posthoc' && current.points.length}
            {@const p = current.points[0]}
            <p class="big"><span class="num" style:color={current.color}>{pct(p.power)}</span> {da ? 'of changed taxa found' : 'power'}</p>
            <p>at {p.n}{c.ratio !== 1 ? ` (${c.levels[0]}) and ${p.nB} (other groups)` : ' samples per group'} with {current.label} (95% CI {pct(p.ci[0])} to {pct(p.ci[1])}){da ? `; observed false discovery rate ${pct(p.fdr)}` : ''}.{#if p.band}{" "}Over the 80% range of the pilot ω², power is {pct(p.band[0])} to {pct(p.band[1])}.{/if}</p>
          {:else if c.powerType === 'sensitivity' && h && statedRun(c)}
            <p class="big"><span class="num" style:color={current.color}>ω² ≈ {num(h.x, 4)}</span> is the smallest detectable effect</p>
            <p>With {c.nFixed} samples per group, power is {pct(h.power)} at ω² = {h.x} (Cohen's f ≈ {num(cohenF(h.x), 3)}; fold change {num(h.fc, 2)} on 10% of the common taxa) (target {pct(c.target)}), using {current.label}.</p>
          {:else if c.powerType === 'sensitivity' && h}
            <p class="big"><span class="num" style:color={current.color}>{da ? `${h.fc}×` : `ω² ≈ ${num(h.meanW2, 4)}`}</span> {da ? 'smallest detectable fold change' : 'is the smallest detectable effect'}</p>
            <p>With {c.nFixed} samples per group, {da ? `a ${h.fc}-fold change is found ${pct(h.power)} of the time` : `power is ${pct(h.power)} at ω² ≈ ${num(h.meanW2, 4)} (f ≈ ${num(cohenF(h.meanW2), 3)}), reached with mixing share w = ${pct(h.w)}`} (target {pct(c.target)}), using {current.label}.</p>
          {:else if c.powerType === 'apriori' && h}
            <p class="big"><span class="num" style:color={current.color}>{h.n}{c.ratio !== 1 && !c.subject ? ` + ${h.nB}` : ''}</span> {c.subject ? `subjects, each sampled at ${c.levels.length} ${c.levels.length > 2 ? 'time points' : 'occasions'} (${h.n * c.levels.length} samples)` : c.ratio !== 1 ? `samples in ${c.levels[0]} and in ${c.levels.length > 2 ? 'each other group' : c.levels[1]}` : `samples per group${c.levels.length > 2 ? `, ${c.levels.length} groups` : ''}`}</p>
            {#if da}
              <p>find on average {pct(h.power)} of the {c.daEffect === 'pilot' ? 'taxa that differ in the pilot' : `taxa with a ${c.fc}-fold change`} (target {pct(c.target)}) with {current.label}; observed false discovery rate {pct(h.fdr)}.</p>
            {:else}
              <p>reach {pct(h.power)} power (target {pct(c.target)}) with {current.label}{h.src === 'resample' && statedRun(c) ? ', by resampling the pilot groups' : h.src === 'stated' ? `, with the planned ω² = ${num(h.omega2, 4)} added to the reference samples` : ''}.{#if h.band}{" "}Over the 80% range of the pilot ω², power at this n is {pct(h.band[0])} to {pct(h.band[1])}.{/if}</p>
            {/if}
          {:else if current.result}
            <p class="big">Target not reached</p>
            <p>{current.label}: {da ? 'the share of changed taxa found' : 'power'} stayed below {pct(c.target)} {c.powerType === 'sensitivity' ? (da ? 'even at a 16-fold change' : 'even at the full pilot effect') : `up to n = ${Math.max(...current.points.map(p => p.n), 0)}`}. {c.powerType === 'sensitivity' ? 'Try a larger sample size.' : `Try a larger range of n${da ? ' or a larger fold change' : ''}.`}</p>
          {/if}
          {#if current.result && optimistic(current.cfg)}<p class="visually-hidden">Model-based estimate, likely too optimistic: see the note below.</p>{/if}
        </div>
      {/if}
      {#if current?.result?.stated?.half && current.points.some(p => p.src === 'resample') && current.points.some(p => p.src === 'stated')}
        {@const E = current.result.stated.effect}
        <p class="note">Up to n = {current.result.stated.half} per group: power observed by resampling the pilot groups, which carries the pilot's own effect. Above: power for the planning effect (ω² = {num(E.target, 4)}{current.cfg.statedEffect === 'safeguard' ? ', the safeguard value of the pilot ω²' : current.cfg.statedEffect === 'point' ? ', the pilot ω²' : ''}){current.cfg.statedEffect === 'safeguard' ? ', which is usually smaller, so the curve can drop at the switch' : ''}. The dashed vertical line on the power curve marks the switch.</p>
      {/if}
      {#if current?.result?.stated?.effect?.pilot && current.cfg.powerType !== 'sensitivity'}
        <p class="note">{current.cfg.statedEffect === 'safeguard' ? 'The effect is the pilot ω² lowered by 0.84 jackknife SE (the lower limit of its 60% interval), which guards against the optimism of a small pilot.' : 'The effect is the pilot ω² as observed; a small pilot gives a noisy estimate.'} {PILOT_OMEGA_CHECK}</p>
      {/if}
      {#if current?.result?.stated?.overCap}
        {@const R = current.result.stated.ref}
        <p class="caution">The reference set ({R.label}) supports up to {R.cap} per group, because both simulated groups are drawn from it without replacement, so larger n were not tested. Drawing with replacement would repeat samples, shrink the spread within groups and overstate power. Planning beyond {R.cap} needs a larger set of samples from the same kind of population; only control-type samples are needed, not cases. The bundled cohorts (HMP stool, TwinsUK lean, Baxter and Schubert healthy, Yachida controls) are examples, but they must match the planned population.</p>
      {/if}
      {#if current?.cfg.covariates?.length && MODEL_BASED.includes(current.cfg.method)}
        <p class="caution">This run fitted a separate {METHODS[current.cfg.method].label} model to each covariate cell. With small cells, estimation noise in the separate fits appears as group differences and can make power look higher than it is. Compare with a resampling run.</p>
      {/if}
      {#if current?.result && optimistic(current.cfg)}
        {@const c = current.cfg}
        {@const half = safeN(c)}
        <div class="caution optimistic" role="note">
          <p><strong>Model-based power is likely too optimistic.</strong> {c.analysis === 'da'
            ? `The fold changes were taken from the pilot, where chance differences between small groups look like real changes, so the simulated changes are probably larger than the true ones.`
            : `We tested this on 7 public datasets. A ${METHODS[c.method].label} model fitted to pilots of 10 to 30 samples per group overstated PERMANOVA power by 0.4 to 0.65 on average; for example, it predicted close to 100% where the true power was 30%. Each group's fitted model absorbs the pilot's chance differences, and the simulation treats them as a real effect. With no true difference at all, a model fitted to 10 + 10 samples still predicted up to 100% power.`}</p>
          <p><strong>Recommended:</strong> {c.analysis === 'da'
            ? `use a fixed fold change that is plausible for your system, and treat these numbers as an upper bound.`
            : simAllowed('auto') ? `"Resampling, then stated effect": resampling for n up to about half of your smallest pilot group${half ? ` (n ≤ ${half} here)` : ''}, where it was unbiased, and beyond that real reference samples with the pilot's safeguard ω² added, which came within a few points of the observed power in our tests. Treat model-based results as an upper bound.`
            : `estimate power with resampling for sample sizes up to about half of your smallest pilot group${half ? ` (n ≤ ${half} here)` : ''}; resampling estimates were unbiased in that range. Treat model-based results beyond it as an upper bound, and plan for more samples than they suggest.`}</p>
          {#if c.analysis !== 'da' && simAllowed('resample')}<button type="button" class="secondary" disabled={running} onclick={rerunResampling}>{simAllowed('auto') ? 'Run again with resampling, then stated effect' : `Run again with resampling${half ? ` (n up to ${half})` : ''}`}</button>{/if}
        </div>
      {/if}
      {#if current?.result}
        {@const gp = gpower(current)}
        {#if gp}
          {@const key = gp.out.filter(([k]) => /^(Actual|Total sample size|Subjects|Critical|Effect size at|Observed false|Minimum detectable|Power over|Power \((sequential|internal pilot)|Expected n|Type I error|Fixed design|Note)/.test(k))}
          <dl class="key-figures">{#each key as [k, v]}<div><dt>{k}</dt><dd>{v}</dd></div>{/each}</dl>
          <details class="all-params"><summary>All input and output parameters</summary>
            <div class="gpower">
              <dl><dt class="gp-head">Input parameters</dt>{#each gp.inp as [k, v]}<div><dt>{k}</dt><dd>{v}</dd></div>{/each}</dl>
              <dl><dt class="gp-head">Output parameters</dt>{#each gp.out as [k, v]}<div><dt>{k}</dt><dd>{v}</dd></div>{/each}</dl>
            </div>
          </details>
        {/if}
      {/if}
      {#if runError}<p class="error" role="alert">{runError}</p>{/if}

      {#if !shown.length}
        <div class="empty-state">{#if rawDs}<p><strong>No result yet.</strong> Choose the settings and press <em>{runLabel}</em>; the answer appears here.</p>{:else}<p><strong>No data yet.</strong> Add your feature table and sample metadata under <em>Data</em>, or choose one of the example datasets there.</p>{/if}<p class="note">{nextRunSummary}</p></div>
      {:else}
      <Figure title={isDA ? 'Share of changed taxa found' : 'Power curve'} data={() => shown.flatMap(r => r.points.map(p => ({ run: r.id, label: r.label, n: p.n, n_other: p.nB, x: p.x ?? p.n, value: p.power, ci_low: p.ci[0], ci_high: p.ci[1], ...(p.fdr != null ? { observed_fdr: p.fdr } : {}) })))}>
        <PowerChart runs={shown.filter(r => r.points.length)} target={current?.cfg.target ?? cfg.target} {running} metric={isDA ? 'Changed taxa found' : 'Power'} fdr={isDA ? (current?.cfg.alpha ?? cfg.alpha) : null} xlabel={xiNow.label} xfmt={xiNow.fmt} />
        {#snippet caption()}{isDA ? 'Average share of the changed taxa detected (in the right direction)' : 'Estimated power'} by {xiNow.label.toLowerCase()}, with 95% intervals{isDA ? '; squares and dotted lines show the observed false discovery rate' : ''}. Each run adds a curve, so methods can be compared. Hover over a point for its value.{/snippet}
      </Figure>
      {/if}
      {#if shown.length}
        <ul class="runs">
          {#each shown as r}
            <li class:sel={current?.id === r.id}>
              <button type="button" class="run-key" onclick={() => { selected = r.id; distPick = null; simPick = null; }}><i style:background={r.color}></i>Run {r.id}: {r.label}</button>
              <span class="run-meta">{r.result ? `${fmtTime(r.seconds)}, ${r.result.stopReason}` : r.error ? 'failed' : 'running'}</span>
              {#if !running}<button type="button" class="x" aria-label={`Remove run ${r.id}`} onclick={() => removeRun(r.id)}>×</button>{/if}
            </li>
          {/each}
        </ul>
      {/if}
      {#if current?.points.length}
        {@const c = current.cfg}
        {@const xc = c.powerType === 'sensitivity' ? (c.analysis === 'da' ? 'Fold change' : statedRun(c) ? 'ω²' : 'Mixing share w') : 'n per group'}
        {@const rowsSorted = [...current.points].sort((a, b) => (a.x ?? a.n) - (b.x ?? b.n))}
        {@const xcell = p => c.powerType === 'sensitivity' ? xInfo(c).fmt(p.x) : `${p.n}${c.ratio !== 1 ? ` + ${p.nB}` : ''}`}
        {#if c.analysis === 'da'}
          <table>
            <caption>Run {current.id}: {current.label}; {current.points[0].spiked} taxa changed per dataset</caption>
            <thead><tr><th>{xc}</th><th>Changed taxa found</th><th>95% interval</th><th>False discovery rate</th><th>At least one found</th><th>Time</th></tr></thead>
            <tbody>
              {#each rowsSorted as p}
                <tr class:reached={p.power >= c.target}>
                  <td>{xcell(p)}</td><td>{pct(p.power)}</td><td>{pct(p.ci[0])} to {pct(p.ci[1])}</td>
                  <td class:warn={p.fdr > 2 * c.alpha}>{pct(p.fdr)}</td><td>{pct(p.anyHit)}</td><td>{fmtTime(p.seconds)}{p.failed ? ` (${p.failed} failed)` : ''}</td>
                </tr>
              {/each}
            </tbody>
          </table>
          {@const worst = Math.max(...current.points.map(p => p.fdr))}
          {#if worst > 2 * c.alpha}
            <p class="caution">The observed false discovery rate reached {pct(worst)}, above the nominal {pct(c.alpha)}. Detections from this method may include many false positives with data like these.</p>
          {/if}
          {#if fdrRuns.length}
            <Figure title="False discoveries against changes found" data={() => fdrRuns.flatMap(r => r.points.map(p => ({ run: r.id, label: r.label, n: p.n, fold_change: p.fc ?? '', share_found: p.power, observed_fdr: p.fdr })))}>
              <ScatterPlot xlabel="Share of changed taxa found (sensitivity)" ylabel="Observed false discovery rate" xfmt={pctFmt} yfmt={pctFmt} xdomain={[0, 1]}
                ydomain={[0, Math.max(0.12, ...fdrRuns.flatMap(r => r.points.map(p => p.fdr))) * 1.1]}
                paths={fdrRuns.map(r => ({ pts: [...r.points].sort((a, b) => (a.x ?? a.n) - (b.x ?? b.n)).map(p => [p.power, p.fdr]), color: r.color }))}
                points={fdrRuns.flatMap(r => r.points.map(p => ({ x: p.power, y: p.fdr, color: r.color, r: 4, label: r.cfg.powerType === 'sensitivity' ? `${p.fc ?? p.x}×` : `${p.n}`, tip: `Run ${r.id}: ${r.label}\n${r.cfg.powerType === 'sensitivity' ? `fold change ${p.fc ?? p.x}` : `n = ${p.n}`}: found ${pct(p.power)}, observed FDR ${pct(p.fdr)}` })))}
                hlines={[{ v: c.alpha, label: `nominal FDR ${pct(c.alpha)}`, color: 'var(--safranin)' }]}
                legend={fdrRuns.map(r => ({ label: `Run ${r.id}`, color: r.color, line: true }))} aria="Observed false discovery rate against sensitivity" />
              {#snippet caption()}Each point is one design ({current.cfg.powerType === 'sensitivity' ? 'labelled with the fold change' : 'labelled with n per group'}). A method should move right as n grows while staying under the dashed nominal false discovery rate; points above it mean the reported discoveries include more false positives than the threshold promises.{/snippet}
            </Figure>
          {/if}
          {#if current.result?.perTaxon?.hits}
            <Figure title="Detection rate by taxon abundance" data={() => current.result.perTaxon.taxa.map((t, i) => ({ taxon: t, mean_relative_abundance: current.result.perTaxon.meanRel[i], times_changed: current.result.perTaxon.times[i], times_detected: current.result.perTaxon.hits[i] })).filter(r => r.times_changed)}>
              <DetectionPlot perTaxon={current.result.perTaxon} color={current.color} />
              {#snippet caption()}How often each taxon was detected when it was changed, at n = {current.result.perTaxon.n}{c.ratio !== 1 ? ` and ${current.result.perTaxon.nB}` : ' per group'}, against its mean relative abundance in {c.levels[0]}. Dark points are the average per tenfold abundance band. Rare taxa need more samples.{/snippet}
            </Figure>
          {/if}
        {:else if c.powerType === 'sequential' && current.points[0]?.seq?.design === 'internal'}
          {@const q = current.points[0].seq}
          <table>
            <caption>Run {current.id}: {current.label}; {current.points[0].reps} trials with and {current.points[0].reps} without the effect</caption>
            <thead><tr><th>Final n per group</th><th>Chosen when the first batch's safeguard ω² is at least</th><th>Trials ending here, with the effect</th><th>Trials ending here, without</th></tr></thead>
            <tbody>
              {#each q.grid as n, i}<tr><td>{n}</td><td>{q.thresholds[i] === null ? (i === q.grid.length - 1 ? 'otherwise' : 'never (target not reached)') : num(q.thresholds[i], 4)}{i === q.grid.length - 1 && q.thresholds[i] !== null ? ', or otherwise' : ''}</td><td>{pct(q.h1.share[i])}</td><td>{pct(q.h0.share[i])}</td></tr>{/each}
              <tr class="reached"><td>Expected n per group</td><td></td><td>{q.h1.meanN.toFixed(1)}</td><td>{q.h0.meanN.toFixed(1)}</td></tr>
              <tr><td>Power and false-positive rate</td><td>α = {c.alpha}</td><td>{pct(q.h1.reject)}</td><td>{(100 * q.h0.reject).toFixed(1)}%</td></tr>
              <tr><td>Fixed design at {current.points[0].n}</td><td>α = {c.alpha}</td><td>{pct(q.h1.fixed)}</td><td>{(100 * q.h0.fixed).toFixed(1)}%</td></tr>
            </tbody>
          </table>
          <p class="note">The first-batch thresholds come from the planning map: the stated-effect power at {q.W.length} values of ω² for each n ({q.mapReps} simulated studies each), linear in ω² between them. A first batch whose safeguard ω² is 0 or less, or below every threshold, leads to the largest n.</p>
        {:else if c.powerType === 'sequential' && current.points[0]?.seq}
          {@const q = current.points[0].seq}
          <table>
            <caption>Run {current.id}: {current.label}; {current.points[0].reps} trials with and {current.points[0].reps} without the effect</caption>
            <thead><tr><th>Look at n per group</th><th>Nominal level</th><th>Stopped by this look, with the effect (power)</th><th>Stopped by this look, without (α)</th></tr></thead>
            <tbody>
              {#each q.looks as n, i}<tr><td>{n}</td><td>{fmtNominal(q.nominal)}</td><td>{pct(q.h1.byLook[i])}</td><td>{(100 * q.h0.byLook[i]).toFixed(1)}%</td></tr>{/each}
              <tr class="reached"><td>Expected n per group</td><td></td><td>{q.h1.meanN.toFixed(1)}</td><td>{q.h0.meanN.toFixed(1)}</td></tr>
              <tr><td>Fixed design at {current.points[0].n}</td><td>{c.alpha}</td><td>{pct(q.h1.fixed)}</td><td>{(100 * q.h0.fixed).toFixed(1)}%</td></tr>
            </tbody>
          </table>
          <Figure title="Share of trials stopped by each look" data={() => q.looks.map((n, i) => ({ n_per_group: n, nominal_level: q.nominal, stopped_with_effect: q.h1.byLook[i], stopped_without_effect: q.h0.byLook[i] }))}>
            <PowerChart runs={[{ id: 'h1', label: 'with the planned effect (power)', color: current.color, points: q.looks.map((n, i) => ({ n, x: n, power: q.h1.byLook[i], ci: [q.h1.byLook[i], q.h1.byLook[i]] })) },
              { id: 'h0', label: 'without an effect (α)', color: 'var(--muted)', points: q.looks.map((n, i) => ({ n, x: n, power: q.h0.byLook[i], ci: [q.h0.byLook[i], q.h0.byLook[i]] })) }]}
              target={c.target} metric="Trials stopped (cumulative)" xlabel="Look at n per group" />
            {#snippet caption()}Cumulative share of simulated trials that stopped with a significant result by each look (Pocock nominal level {fmtNominal(q.nominal)}), with the planned effect and without one. The last value with the effect is the power of the sequential design; without an effect it is its type I error, which should stay near α = {c.alpha}.{/snippet}
          </Figure>
        {:else if statedRun(c)}
          <table>
            <caption>Run {current.id}: {current.label}</caption>
            <thead><tr><th>{xc}</th><th>Design</th><th>Power</th><th>95% interval</th>{#if current.points.some(p => p.band)}<th>80% range of pilot ω²</th>{/if}<th>ω² (fold change)</th><th>Critical F</th><th>Time</th></tr></thead>
            <tbody>
              {#each rowsSorted as p}
                <tr class:reached={p.power >= c.target}>
                  <td>{xcell(p)}</td><td>{p.src === 'resample' ? 'resampled pilot' : p.noEffect ? 'no effect: power = α' : 'stated effect'}</td><td>{pct(p.power)}</td><td>{p.noEffect ? '' : `${pct(p.ci[0])} to ${pct(p.ci[1])}`}</td>
                  {#if current.points.some(q => q.band)}<td>{p.band ? `${pct(p.band[0])} to ${pct(p.band[1])}` : ''}</td>{/if}
                  <td>{p.src === 'stated' && p.omega2 != null ? `${num(p.omega2, 4)}${p.fc ? ` (${num(p.fc, 2)}×)` : ''}` : `${num(p.meanW2, 4)} observed`}</td><td>{num(p.crit, 2)}</td><td>{fmtTime(p.seconds)}</td>
                </tr>
              {/each}
            </tbody>
          </table>
        {:else}
          <table>
            <caption>Run {current.id}: {current.label}</caption>
            <thead><tr><th>{xc}</th><th>Power</th><th>95% interval</th><th>ω² (f)</th><th>Critical F</th><th>Mean F</th><th>Time</th></tr></thead>
            <tbody>
              {#each rowsSorted as p}
                <tr class:reached={p.power >= c.target}>
                  <td>{xcell(p)}</td><td>{pct(p.power)}</td><td>{pct(p.ci[0])} to {pct(p.ci[1])}</td><td>{num(p.meanW2, 4)} ({num(cohenF(p.meanW2), 2)})</td><td>{num(p.crit, 2)}</td><td>{num(p.meanF, 2)}</td><td>{fmtTime(p.seconds)}</td>
                </tr>
              {/each}
            </tbody>
          </table>
        {/if}
      {/if}

      {#if neededRows.length >= 2}
        <Figure title="Sample size needed, by run" data={() => neededRows.map(r => ({ run: r.id, label: r.label, target: r.target, n_needed: r.reached ? r.n : '', largest_n_tested: r.max }))}>
          <NeededChart rows={neededRows} target={current?.cfg.target ?? cfg.target} refId={neededRef} xlabel={`${current?.cfg.subject ? 'Subjects' : current?.cfg.ratio !== 1 ? `Samples in ${current?.cfg.levels[0] ?? 'the reference group'}` : 'Samples per group'} to ${isDA ? 'find the target share of changes' : 'reach the target power'}`} />
          {#snippet caption()}The smallest n reaching the target in each a priori run (arrows: not reached by the largest n tested). Run the same comparison with different simulators to see how much they disagree{neededRef ? `; Run ${neededRef} (in bold) is the reference: resampling was unbiased in our benchmarks for n up to about half the smallest pilot group, and the stated-effect design beyond it came within a few points of the observed power` : '; add a "Resampling, then stated effect" run as the reference'}.{/snippet}
        </Figure>
      {/if}

      {#if current?.points.length && current.cfg.analysis !== 'da'}
        {@const c = current.cfg}
        {@const rowsSorted = [...current.points].sort((a, b) => (a.x ?? a.n) - (b.x ?? b.n))}
        {@const xcell = p => c.powerType === 'sensitivity' ? xInfo(c).fmt(p.x) : `${p.n}${c.ratio !== 1 ? ` + ${p.nB}` : ''}`}
        {@const fp = rowsSorted.find(p => (p.x ?? p.n) === distPick) || focusOf(current)}
        {#if fp?.dist?.F?.length}
          <Figure title="Test statistic under H0 and H1" data={() => [...fp.dist.nullF.map(f => ({ distribution: 'H0 (permutations)', pseudo_F: f })), ...fp.dist.F.map(f => ({ distribution: 'H1 (simulated)', pseudo_F: f }))]}>
            {#snippet controls()}
              {#if rowsSorted.length > 1}<label>{c.powerType === 'sensitivity' ? xInfo(c).label : 'Sample size'} <select value={fp.x ?? fp.n} onchange={e => distPick = +e.currentTarget.value}>{#each rowsSorted as p}<option value={p.x ?? p.n}>{xcell(p)}</option>{/each}</select></label>{/if}
            {/snippet}
            <FDistPlot nullF={fp.dist.nullF} altF={fp.dist.F} crit={fp.crit} alpha={c.alpha} power={fp.power} df={fp.df} dfr={fp.dfr} />
            {#snippet caption()}Distributions of the test statistic at {c.powerType === 'sensitivity' ? `${xInfo(c).fmt(fp.x)} of the pilot effect, n = ${fp.n}` : `n = ${fp.n}${c.ratio !== 1 ? ` and ${fp.nB}` : ' per group'}`}: pseudo-F with no group difference (permutations of the simulated datasets) and under the simulated effect, with the permutation critical value. The shaded areas are α and β = 1 − power (the simulation counterpart of the central and noncentral distributions of a classical power analysis).{/snippet}
          </Figure>
        {/if}
        {#if exFor.length && exShown && c.method !== 'resample'}
          {@const exSel = exFor.length > 1}
          {@const treeDist = DISTANCES[c.dist].tree}
          {#if simPcoa}
            <Figure title="Simulated data against the pilot" data={() => simPcoa.x.map((x, i) => ({ source: simPcoa.hollow[i] ? 'simulated' : 'pilot', group: c.levels[simPcoa.group[i]], PCoA1: x, PCoA2: simPcoa.y[i] }))}>
              {#snippet controls()}
                {#if exSel}<label>Simulated dataset at {c.powerType === 'sensitivity' ? xInfo(c).label.toLowerCase() : 'sample size'} <select value={exShown.x} onchange={e => simPick = +e.currentTarget.value}>{#each exFor as e}<option value={e.x}>{c.powerType === 'sensitivity' ? xInfo(c).fmt(e.x) : `n = ${e.n}${e.nB !== e.n ? ` + ${e.nB}` : ''}`}</option>{/each}</select></label>{/if}
              {/snippet}
              <PcoaPlot x={simPcoa.x} y={simPcoa.y} group={simPcoa.group} hollow={simPcoa.hollow} labels={c.levels} colors={GROUP_COLORS} explained={simPcoa.explained} extraLegend={[{ label: 'pilot', hollow: false }, { label: 'simulated', hollow: true }]} aria="PCoA of pilot and simulated samples" />
              {#snippet caption()}Pilot samples (filled, solid ellipses) and one simulated dataset from this run (open circles, dashed ellipses){c.powerType === 'sensitivity' ? '' : ` at n = ${exShown.n}${exShown.nB !== exShown.n ? ` and ${exShown.nB}` : ' per group'}`}, ordinated together ({treeDist && !simUF ? 'Bray–Curtis, since the tree could not be matched to the taxa' : DISTANCES[c.dist].label}). A good simulator spreads its samples like the pilot. Simulated groups that are tighter or further apart than the pilot groups mean the simulator makes the difference easier to detect than it is.{/snippet}
            </Figure>
          {/if}
          {#if simDist}
            <Figure title="Distances within and between groups" data={() => simDist.flatMap(p => p.groups.map(g => { const s = [...g.values].sort((a, b) => a - b), q = f => s[Math.floor(f * (s.length - 1))]; return { panel: p.title, set: g.label, pairs: s.length, q25: q(0.25), median: q(0.5), q75: q(0.75) }; }))}>
              <BoxPlot panels={simDist} sharedY mode="violin" ylabel={`${treeDist && !simUF ? 'Bray–Curtis' : DISTANCES[c.dist].label} distance`} panelHeight={240} minPanel={280} points={false} aria="Distances within and between groups, pilot and simulated" />
              {#snippet caption()}Distances between samples of the same group (coloured) and between the reference group and each other group (grey), in the pilot and in the simulated dataset shown above. PERMANOVA power grows with the gap between the between-group and within-group distances; if the simulated gap is wider than the pilot's, the simulator overstates power. A difference in the within-group spread between groups is what PERMDISP detects.{/snippet}
            </Figure>
          {/if}
        {/if}
      {/if}


      {#if isDA && ds && levels.length >= 2}
        {@const hasDet = current?.cfg.analysis === 'da' && !!current?.result?.perTaxon?.hits}
        <Figure title="Pilot abundance of selected taxa" data={() => daPanels.flatMap((p, pi) => { const r = daStats?.byTaxon.get(daTaxaIdx[pi]); return p.groups.flatMap(g => g.values.map((v, i) => ({ taxon: p.title, sample: g.ids[i], group: g.label, relative_abundance: v,
            ...(daStats ? { p: r?.p, q: r?.q } : {}) }))); })}>
          {#snippet controls()}
            <label>Taxa <select value={daSetEff} onchange={e => daSet = e.currentTarget.value}>
              {#if hasDet}<option value="least">least often detected in the run</option>{/if}
              <option value="abundant">most abundant</option>
              <option value="diff">largest pilot differences</option>
            </select></label>
            <label>How many <select bind:value={daCount}>{#each [3, 6, 9, 12] as k}<option value={k}>{k}</option>{/each}</select></label>
            <label><input type="checkbox" bind:checked={daLog} /> Log scale</label>
            <label><input type="checkbox" bind:checked={daTests} /> Show test results</label>
          {/snippet}
          <BoxPlot panels={daShown} log={daLog} ylabel="Relative abundance" fmt={relFmt} panelHeight={200} minPanel={190} aria="Relative abundance of selected taxa by group" />
          {#snippet caption()}Relative abundance in the pilot samples of {daSetEff === 'least' ? `the ${daCount} changed taxa this run detected least often (changed in at least 3 datasets)` : daSetEff === 'diff' ? `the ${daCount} taxa with the smallest Wilcoxon p-values between ${levels[0]} and ${volcano?.other ?? levels[1]} (next figure)` : `the ${daCount} most abundant taxa`}, by group. {daSetEff === 'least' ? 'Taxa that are rare, often absent or highly variable need more samples before a change is detected.' : ''}{daLog ? ' Zeros are drawn on the line marked 0.' : ''}{#if !hasDet} After a differential-abundance run you can also show the changed taxa it detected least often.{/if}{#if daStats}{" "}q-values: {daStats.test}, Benjamini–Hochberg adjusted over all {daStats.tested} taxa in at least {Math.round(daCfg.testPrev * 100)}% of samples.{#if daSetEff === 'diff'} These taxa were chosen because they have the smallest p-values, so their q-values are not independent evidence of a difference.{/if}{/if}{/snippet}
        </Figure>
        {#if volcano}
          {@const qcut = daCfg.alpha}
          <Figure title={`Pilot differences: ${volcano.other} vs ${levels[0]}`} data={() => volcano.rows.map(r => ({ taxon: r.name, [`mean_${levels[0]}`]: r.mA, [`mean_${volcano.other}`]: r.mB, log2_fold_change_clr: r.lfc, p: r.p, q: r.q }))}>
            {#snippet controls()}
              {#if levels.length > 2}<label>Compare <select bind:value={volcanoGroup}>{#each levels.slice(1) as l}<option value={l}>{l}</option>{/each}</select> with {levels[0]}</label>{/if}
            {/snippet}
            <ScatterPlot xlabel={`log₂ fold change, CLR (${volcano.other} / ${levels[0]})`} ylabel={`−log₁₀ p (Wilcoxon ${volcano.paired ? 'signed-rank' : 'rank-sum'} on CLR)`}
              points={volcano.rows.map(r => ({ x: r.lfc, y: -Math.log10(Math.max(r.p, 1e-300)), color: r.q < qcut ? (r.lfc > 0 ? 'var(--g2)' : 'var(--g1)') : 'var(--g-off)', r: r.q < qcut ? 3.4 : 2.6, opacity: r.q < qcut ? 0.85 : 0.5,
                tip: `${r.name}\nmean ${levels[0]} ${relFmt(r.mA)}, ${volcano.other} ${relFmt(r.mB)}\nCLR fold change ${(2 ** r.lfc).toFixed(2)}×; p = ${r.p.toPrecision(2)}, q = ${r.q.toPrecision(2)}` }))}
              vlines={[{ v: Math.log2(daFC), dash: '3 4', color: 'var(--muted)' }, { v: -Math.log2(daFC), dash: '3 4', color: 'var(--muted)', label: `±${daFC}-fold` }]}
              legend={[{ label: `higher in ${volcano.other}, q < ${qcut}`, color: 'var(--g2)' }, { label: `lower in ${volcano.other}, q < ${qcut}`, color: 'var(--g1)' }, { label: 'not significant', color: 'var(--g-off)' }]} aria="Volcano plot of pilot differences" />
            {#snippet caption()}Differences between the pilot groups ({volcano.paired ? `${volcano.nA} subjects with both levels` : `${volcano.nB} ${volcano.other} vs ${volcano.nA} ${levels[0]} samples`}; {volcano.rows.length} taxa in at least {Math.round(daCfg.testPrev * 100)}% of samples), by the app's Wilcoxon test on CLR values ({volcano.paired ? 'signed-rank on within-subject differences' : 'rank-sum'}) with Benjamini–Hochberg adjustment. The x-axis is the mean CLR difference in log₂ units (a fold change of geometric means, the quantity the test ranks); colours follow its sign. Dotted lines mark ±{daFC}-fold, the {daCfg.daEffect === 'pilot' ? 'minimum pilot fold change used as the effect (the app measures that one on mean relative abundance, so taxa near the lines can fall either side)' : 'fold change being simulated'}{current?.cfg.analysis === 'da' ? ` in Run ${current.id}` : ''}. {daCfg.daEffect === 'pilot' ? 'In a small pilot many of these differences are chance, so a run using them is an upper bound.' : 'This shows how the chosen fold change compares with the differences actually seen in the pilot.'}{/snippet}
          </Figure>
        {/if}
      {/if}
    </Section>

    {@render pilotSection()}

    {#if methodsText}
      <Section title="Methods text">
        <p class="methods">{methodsFull}</p>
        <button type="button" class="secondary" onclick={() => copyText(methodsFull, 'methods')}>{copiedWhat === 'methods' ? 'Copied' : 'Copy text'}</button>
      </Section>
    {/if}

    {#if shown.some(r => r.result && r.points.length)}
      <Section title="Protocol of power analyses" open={false}>
        <pre class="protocol">{allProto}</pre>
        <button type="button" class="secondary" onclick={() => copyText(allProto, 'protocol')}>{copiedWhat === 'protocol' ? 'Copied' : 'Copy protocol'}</button>
      </Section>
    {/if}

    {#if current?.log.length}
      <details class="log"><summary>Run log</summary><pre>{current.log.join('\n')}</pre></details>
    {/if}
  </article>
</main>
{/if}

<footer class="foot">
  <p>Nbiome {VERSION}. Everything runs on this computer; your data is not uploaded.</p>
  <label class="theme-pick">Theme
      <select value={theme.value} onchange={e => setTheme(e.currentTarget.value)}>
        <option value="system">System</option><option value="light">Light</option><option value="white">White</option><option value="dark">Dark</option>
      </select></label>
</footer>

<dialog bind:this={aboutDlg} class="dlg">
  <h2>About the methods</h2>
  <p>Nbiome estimates how many samples per group a study needs, using your pilot data: either for PERMANOVA to detect a difference in community composition, or for a differential abundance test to find the taxa that changed. For each sample size it generates many datasets, tests each one, and reports the share that are significant.</p>
  <h3>How datasets are generated</h3>
  <ul>
    <li><b>Resampling</b> draws real pilot samples without replacement. It makes no model assumptions and was unbiased in our tests, but only up to about half the smallest pilot group.</li>
    <li><b>Stated effect</b> goes beyond the pilot. All simulated groups are drawn from one set of real reference samples (the pooled pilot by default, or a matched public cohort); in each simulated study 10% of the common taxa are raised or lowered by a fold change in the second group (with more groups, in each group but the first, with its own taxa). Covariates stay with their samples and are adjusted for in the test. It was evaluated for two groups without covariates. The fold change is calibrated so that the design has the effect size ω² you plan for. In tests on 7 cohorts, at the true ω², it came within 1 to 6 points of the observed power on average (less accurate at very small n when the effect is very large).</li>
    <li><b>The effect to plan for</b> can be the pilot's ω², lowered by 0.84 jackknife standard errors (the "safeguard", the lower limit of its 60% interval), its point estimate, or a value you state. Power over the pilot's 80% range is shown as a band.</li>
    <li><b>Resampling, then stated effect</b> (the default) resamples up to half the smallest pilot group and uses the stated effect beyond.</li>
    <li><b>Dirichlet-multinomial</b>, <b>SparseDOSSA2</b> and <b>MIDASim</b> fit a model to each pilot group. Each fit absorbs the pilot's chance differences, and the simulation treats them as a real effect, so for PERMANOVA they overstated power by 37 to 65 points on average. They are kept as upper bounds.</li>
  </ul>
  <h3>Sequential designs</h3>
  <p>A group-sequential design tests after every k samples per group and stops at the first significant look, using Pocock's nominal levels so that the overall α stays at the level chosen. An internal pilot instead collects a first batch, re-estimates the sample size from that batch's safeguard ω² and tests once at the end. Nbiome simulates it with the stated-effect design and reports power, the expected sample size with and without an effect, and the type I error. It saves samples when the effect is large, but for weak effects it can lose about half the power of a fixed design.</p>
  <h3>Differential abundance</h3>
  <p>For "Which taxa differ?", group A is the baseline. Each simulated study draws both groups from group A and raises or lowers a random share of its common taxa by the chosen fold change in group B. The test (ANCOM-BC2, MaAsLin 3 or a Wilcoxon test on CLR values) is run on every dataset; power is the average share of changed taxa it finds in the right direction, at the chosen false discovery rate. The observed false discovery rate is reported too, since some methods exceed it.</p>
  <h3>Relation to classical power analysis</h3>
  <p>The settings follow classical power analysis: a priori (required sample size), post hoc (achieved power) and sensitivity (smallest detectable effect) analyses, with α, power, number of groups and allocation ratio. Instead of a formula for the noncentral F distribution, Nbiome simulates datasets from your pilot data, so the report shows the simulated distribution of the pseudo-F against its permutation null, the permutation critical value, and the observed effect size ω² with Cohen's f. The protocol section lists the inputs and outputs of each analysis.</p>
  <h3>Pilot checks</h3>
  <p>PERMDISP tests whether the groups differ in spread. If they do, PERMANOVA power partly reflects that difference.</p>
  <form method="dialog"><button class="secondary">Close</button></form>
</dialog>
<dialog bind:this={citeDlg} class="dlg">
  <h2>Cite</h2>
  <p>A paper describing Nbiome is in preparation. Until it is published, please cite Nbiome by name, version ({VERSION}) and web address.</p>
  <p class="note">Please also cite the simulator you used (SparseDOSSA2 or MIDASim), the differential abundance method (ANCOM-BC2 or MaAsLin 3), and vegan, whose PERMANOVA statistic Nbiome reproduces.</p>
  <form method="dialog"><button class="secondary">Close</button></form>
</dialog>
