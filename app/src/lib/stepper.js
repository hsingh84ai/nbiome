// Up/down arrow keys and spin buttons on number inputs: step from the value shown, by a step that suits the
// parameter, stay inside [min, max], and drop floating-point noise (0.05 + 0.01 shows 0.06, not 0.060000000000000005).
// Native stepping counts from the min attribute (or by 1 when step="any"), so 0.05 with min 1e-12 stepped down to
// 1e-12. Here min/max live in the options, and the step base (the input's default value) is set to the current
// value just before each step.
const decimals = x => {
  const s = String(x);
  if (s.includes('e-')) return +s.split('e-')[1] + ((s.split('e-')[0].split('.')[1] || '').length);
  return (s.split('.')[1] || '').length;
};

export function stepper(node, opts) {
  let o = opts || {};
  let busy = false, before = node.value;
  const setup = () => { node.step = String(o.step ?? 'any'); node.removeAttribute('min'); node.removeAttribute('max'); };
  const remember = () => { before = node.value; if (node.value !== '') node.defaultValue = node.value; };
  const onInput = e => {
    if (busy) return;
    if (e.inputType) { before = node.value; return; }   // typed: leave it alone
    // stepped with an arrow key or a spin button
    const prev = +before, step = +o.step;
    let v = node.valueAsNumber;
    if (!Number.isFinite(v) || !Number.isFinite(prev) || !Number.isFinite(step)) { before = node.value; return; }
    v = +v.toFixed(Math.min(12, Math.max(decimals(step), decimals(before))));
    if (o.int) v = Math.round(v);
    const nice = b => decimals(b) <= Math.max(decimals(step), 2);
    if (o.min != null && v < o.min) v = nice(o.min) ? o.min : prev;   // stop at a round bound, otherwise stay put
    if (o.max != null && v > o.max) v = nice(o.max) ? o.max : prev;
    if (String(v) !== node.value) {
      node.value = String(v);
      busy = true; node.dispatchEvent(new Event('input', { bubbles: true })); busy = false;
    }
    remember();
  };
  setup();
  for (const t of ['keydown', 'pointerdown']) node.addEventListener(t, remember, true);
  node.addEventListener('focus', remember);
  node.addEventListener('input', onInput);
  return {
    update(next) { o = next || {}; setup(); },
    destroy() {
      for (const t of ['keydown', 'pointerdown']) node.removeEventListener(t, remember, true);
      node.removeEventListener('focus', remember); node.removeEventListener('input', onInput);
    },
  };
}

// Step sizes for the classical-test inputs, by parameter key; otherwise from the size of the default value.
const STEP = { alpha: 0.01, power: 0.05, ratio: 0.1, qratio: 0.5, eps: 0.05, rho: 0.05, rho0: 0.05, r2other: 0.05, df: 1, df1: 1, df2: 1 };
export function stepFor(i) {
  if (i.type === 'int') return 1;
  if (STEP[i.key] != null) return STEP[i.key];
  const d = Math.abs(i.default ?? 1);
  return d <= 1 ? 0.05 : d < 10 ? 0.1 : 1;
}
