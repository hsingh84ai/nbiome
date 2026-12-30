// Numerics for classical power analysis (G*Power 3.1 procedures).
// Pure ES module, no dependencies. All CDFs return lower-tail probabilities
// unless `lower === false`, in which case the upper tail is computed directly
// (no 1 - p cancellation where avoidable).
//
// Sources: Cody (1969/1993) for the normal CDF (as in R's pnorm.c); Lanczos /
// Stirling for log-gamma; Lentz continued fractions for incomplete beta and
// gamma (Numerical Recipes), with Temme-style Stirling-difference prefactors
// so that large shape parameters (df ~ 1e5) keep full relative accuracy;
// Loader (2000) saddle-point binomial/Poisson densities; Benton & Krishnamoorthy
// (2003) mode-started Poisson-mixture recursions for noncentral t, F and chi-square.

const LN_SQRT_2PI = 0.918938533204672741780329736406;
const LN_2PI = 1.837877066409345483560659472811;
const M_1_SQRT_2PI = 0.398942280401432677939946059934;
const SQRT_32 = 5.656854249492380195206754896838;
const EPS = 1e-15;
const FPMIN = 1e-300;
const DBL_EPS = 2.220446049250313e-16;

// ---------------------------------------------------------------- utilities

/** log(1+x) - x, accurate for small |x|. */
export function log1pmx(x) {
  if (Math.abs(x) > 0.1) return Math.log1p(x) - x;
  // -x^2/2 + x^3/3 - ...
  let term = x, sum = 0;
  for (let k = 2; k < 60; k++) {
    term *= -x;
    const d = term / k;
    sum += d;
    if (Math.abs(d) < 1e-17 * Math.abs(sum)) break;
  }
  return sum;
}

// --------------------------------------------------------------- log-gamma

const LANCZOS = [
  0.99999999999980993, 676.5203681218851, -1259.1392167224028,
  771.32342877765313, -176.61502916214059, 12.507343278686905,
  -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7,
];

function lanczosLgamma(x) { // x >= 0.5
  x -= 1;
  let a = LANCZOS[0];
  const t = x + 7.5;
  for (let i = 1; i < 9; i++) a += LANCZOS[i] / (x + i);
  return LN_SQRT_2PI + (x + 0.5) * Math.log(t) - t + Math.log(a);
}

function stirlingSeries(x) { // x >= 10
  const x2 = 1 / (x * x);
  return (1 / 12 + x2 * (-1 / 360 + x2 * (1 / 1260 + x2 * (-1 / 1680 + x2 * (1 / 1188 + x2 * (-691 / 360360 + x2 / 156)))))) / x;
}

/** Stirling error: lgamma(x) - [(x - 1/2) ln x - x + ln sqrt(2 pi)]. */
export function stirlerr(x) {
  if (x >= 10) return stirlingSeries(x);
  return lgamma(x) - ((x - 0.5) * Math.log(x) - x + LN_SQRT_2PI);
}

/** log |Gamma(x)|. */
export function lgamma(x) {
  if (x >= 10) return (x - 0.5) * Math.log(x) - x + LN_SQRT_2PI + stirlingSeries(x);
  if (x >= 0.5) return lanczosLgamma(x);
  if (x <= 0 && Number.isInteger(x)) return Infinity;
  // reflection
  return Math.log(Math.PI / Math.abs(Math.sin(Math.PI * x))) - lgamma(1 - x);
}

/** log Beta(a, b), accurate for large arguments. */
export function lbeta(a, b) {
  const lo = Math.min(a, b), hi = Math.max(a, b);
  if (lo >= 10) {
    const s = a + b;
    return LN_SQRT_2PI - 0.5 * Math.log(hi) + (lo - 0.5) * Math.log(lo / s) + hi * Math.log1p(-lo / s)
      + stirlerr(lo) + stirlerr(hi) - stirlerr(s);
  }
  if (hi >= 10) {
    // lgamma(hi) - lgamma(lo+hi) by Stirling difference
    const s = lo + hi;
    const d = -(hi - 0.5) * Math.log1p(lo / hi) - lo * Math.log(s) + lo + stirlerr(hi) - stirlerr(s);
    return lgamma(lo) + d;
  }
  return lgamma(a) + lgamma(b) - lgamma(a + b);
}

// ------------------------------------------------------------------ normal

const PN_A = [2.2352520354606839287, 161.02823106855587881, 1067.6894854603709582, 18154.981253343561249, 0.065682337918207449113];
const PN_B = [47.20258190468824187, 976.09855173777669322, 10260.932208618978205, 45507.789335026729956];
const PN_C = [0.39894151208813466764, 8.8831497943883759412, 93.506656132177855979, 597.27027639480026226, 2494.5375852903726711, 6848.1904505362823326, 11602.651437647350124, 9842.7148383839780218, 1.0765576773720192317e-8];
const PN_D = [22.266688044328115691, 235.38790178262499861, 1519.377599407554805, 6485.558298266760755, 18615.571640885098091, 34900.952721145977266, 38912.003286093271411, 19685.429676859990727];
const PN_P = [0.21589853405795699, 0.1274011611602473639, 0.022235277870649807, 0.001421619193227893466, 2.9112874951168792e-5, 0.02307344176494017303];
const PN_Q = [1.28426009614491121, 0.468238212480865118, 0.0659881378689285515, 0.00378239633202758244, 7.29751555083966205e-5];

/** Standard normal CDF (Cody's algorithm, as in R). */
export function pnorm(x, lower = true) {
  if (Number.isNaN(x)) return NaN;
  if (!lower) x = -x;
  const y = Math.abs(x);
  let cum, ccum;
  if (y <= 0.67448975) {
    const xsq = y > 1.1102230246251565e-16 ? x * x : 0;
    let xnum = PN_A[4] * xsq, xden = xsq;
    for (let i = 0; i < 3; i++) { xnum = (xnum + PN_A[i]) * xsq; xden = (xden + PN_B[i]) * xsq; }
    const temp = x * (xnum + PN_A[3]) / (xden + PN_B[3]);
    return 0.5 + temp;
  } else if (y <= SQRT_32) {
    let xnum = PN_C[8] * y, xden = y;
    for (let i = 0; i < 7; i++) { xnum = (xnum + PN_C[i]) * y; xden = (xden + PN_D[i]) * y; }
    const temp = (xnum + PN_C[7]) / (xden + PN_D[7]);
    const xsq = Math.trunc(y * 16) / 16;
    const del = (y - xsq) * (y + xsq);
    cum = Math.exp(-xsq * xsq * 0.5) * Math.exp(-del * 0.5) * temp;
  } else {
    if (y > 40) return x > 0 ? 1 : 0;
    const xsq0 = 1 / (x * x);
    let xnum = PN_P[5] * xsq0, xden = xsq0;
    for (let i = 0; i < 4; i++) { xnum = (xnum + PN_P[i]) * xsq0; xden = (xden + PN_Q[i]) * xsq0; }
    let temp = xsq0 * (xnum + PN_P[4]) / (xden + PN_Q[4]);
    temp = (M_1_SQRT_2PI - temp) / y;
    const xsq = Math.trunc(x * 16) / 16;
    const del = (x - xsq) * (x + xsq);
    cum = Math.exp(-xsq * xsq * 0.5) * Math.exp(-del * 0.5) * temp;
  }
  ccum = 1 - cum;
  return x > 0 ? ccum : cum;
}

export function dnorm(x, mean = 0, sd = 1) {
  const z = (x - mean) / sd;
  return M_1_SQRT_2PI * Math.exp(-0.5 * z * z) / sd;
}

function qnormLowerHalf(p) { // 0 < p <= 0.5 ; Acklam initial + Halley refinement
  const a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00];
  const b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01];
  const c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00];
  const d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00];
  let x;
  if (p < 0.02425) {
    const q = Math.sqrt(-2 * Math.log(p));
    x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
  } else {
    const q = p - 0.5, r = q * q;
    x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
  }
  for (let it = 0; it < 3; it++) {
    const e = pnorm(x) - p;
    const u = e * Math.sqrt(2 * Math.PI) * Math.exp(0.5 * x * x);
    const dx = u / (1 + 0.5 * x * u);
    x -= dx;
    if (Math.abs(dx) < 1e-16 * Math.abs(x)) break;
  }
  return x;
}

/** Standard normal quantile; with lower=false, p is an upper-tail probability. */
export function qnorm(p, lower = true) {
  if (!(p >= 0 && p <= 1)) return NaN;
  if (!lower) return -qnorm(p, true);
  if (p === 0) return -Infinity;
  if (p === 1) return Infinity;
  if (p === 0.5) return 0;
  return p < 0.5 ? qnormLowerHalf(p) : -qnormLowerHalf(1 - p);
}

// --------------------------------------------------- incomplete gamma (P, Q)

/** log( x^a e^-x / Gamma(a) ) */
function lgammaPrefix(a, x) {
  if (a >= 10) {
    const t = (x - a) / a;
    return a * log1pmx(t) + 0.5 * Math.log(a) - LN_SQRT_2PI - stirlerr(a);
  }
  return a * Math.log(x) - x - lgamma(a);
}

/** Regularized incomplete gamma: returns [P(a,x), Q(a,x)]. */
export function gammaPQ(a, x) {
  if (x <= 0) return [0, 1];
  if (!Number.isFinite(x)) return [1, 0];
  const lp = lgammaPrefix(a, x);
  if (x < a + 1) {
    let term = 1 / a, sum = term;
    for (let n = 1; n < 100000; n++) {
      term *= x / (a + n);
      sum += term;
      if (term < sum * 1e-17) break;
    }
    const P = Math.exp(lp) * sum;
    return [P, 1 - P];
  }
  let b = x + 1 - a, c = 1 / FPMIN, d = 1 / b, h = d;
  for (let i = 1; i < 100000; i++) {
    const an = -i * (i - a);
    b += 2;
    d = an * d + b; if (Math.abs(d) < FPMIN) d = FPMIN;
    c = b + an / c; if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < EPS) break;
  }
  const Q = Math.exp(lp) * h;
  return [1 - Q, Q];
}

// ---------------------------------------------------- incomplete beta

/** log( x^a y^b / B(a,b) ), y = 1 - x supplied for accuracy. */
export function lbetaPrefix(a, b, x, y) {
  const lnx = x < 0.5 ? Math.log(x) : Math.log1p(-y);
  const lny = y < 0.5 ? Math.log(y) : Math.log1p(-x);
  if (a >= 10 && b >= 10) {
    const s = a + b;
    const e = x * b - y * a; // x*s - a
    return a * Math.log1p(e / a) + b * Math.log1p(-e / b) + 0.5 * Math.log(a * b / s) - LN_SQRT_2PI
      - (stirlerr(a) + stirlerr(b) - stirlerr(s));
  }
  return a * lnx + b * lny - lbeta(a, b);
}

function betacf(a, b, x) {
  const qab = a + b, qap = a + 1, qam = a - 1;
  let c = 1, d = 1 - qab * x / qap;
  if (Math.abs(d) < FPMIN) d = FPMIN;
  d = 1 / d;
  let h = d;
  for (let m = 1; m < 200000; m++) {
    const m2 = 2 * m;
    let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d; h *= d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
    d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < EPS) break;
  }
  return h;
}

/** Regularized incomplete beta: returns [I_x(a,b), 1 - I_x(a,b)]; y = 1 - x. */
export function ibeta(x, a, b, y = 1 - x) {
  if (x <= 0) return [0, 1];
  if (y <= 0) return [1, 0];
  if (x > (a + 1) / (a + b + 2)) {
    const r = Math.exp(lbetaPrefix(b, a, y, x)) * betacf(b, a, y) / b;
    return [1 - r, r];
  }
  const r = Math.exp(lbetaPrefix(a, b, x, y)) * betacf(a, b, x) / a;
  return [r, 1 - r];
}

// ---------------------------------------------- saddle-point densities

/** Loader's deviance term x log(x/np) + np - x. */
export function bd0(x, np) {
  if (Math.abs(x - np) < 0.1 * (x + np)) {
    let v = (x - np) / (x + np);
    let s = (x - np) * v;
    let ej = 2 * x * v;
    const v2 = v * v;
    for (let j = 1; j < 1000; j++) {
      ej *= v2;
      const s1 = s + ej / (2 * j + 1);
      if (s1 === s) return s1;
      s = s1;
    }
    return s;
  }
  return x * Math.log(x / np) + np - x;
}

export function ldpois(x, lambda) {
  if (lambda === 0) return x === 0 ? 0 : -Infinity;
  if (x === 0) return -lambda;
  return -stirlerr(x) - bd0(x, lambda) - 0.5 * (LN_2PI + Math.log(x));
}

export function dbinom(x, n, p, q = 1 - p) {
  if (x < 0 || x > n || !Number.isInteger(x)) return 0;
  if (p === 0) return x === 0 ? 1 : 0;
  if (q === 0) return x === n ? 1 : 0;
  let lc;
  if (x === 0) {
    if (n === 0) return 1;
    lc = p < 0.1 ? -bd0(n, n * q) - n * p : n * Math.log(q);
    return Math.exp(lc);
  }
  if (x === n) {
    lc = q < 0.1 ? -bd0(n, n * p) - n * q : n * Math.log(p);
    return Math.exp(lc);
  }
  lc = stirlerr(n) - stirlerr(x) - stirlerr(n - x) - bd0(x, n * p) - bd0(n - x, n * q);
  const lf = LN_2PI + Math.log(x) + Math.log1p(-x / n);
  return Math.exp(lc - 0.5 * lf);
}

/** Binomial CDF P(X <= k) (or P(X > k) when lower=false). */
export function pbinom(k, n, p, lower = true) {
  k = Math.floor(k + 1e-7);
  if (k < 0) return lower ? 0 : 1;
  if (k >= n) return lower ? 1 : 0;
  const [I, J] = ibeta(1 - p, n - k, k + 1, p);
  return lower ? I : J;
}

// ------------------------------------------------------------ central CDFs

export function pt(t, df, lower = true) {
  if (Number.isNaN(t)) return NaN;
  if (!Number.isFinite(t)) return (t > 0) === lower ? 1 : 0;
  if (df > 1e12) return pnorm(t, lower);
  const t2 = t * t;
  const x = df / (df + t2), y = t2 / (df + t2);
  const tail = 0.5 * ibeta(x, df / 2, 0.5, y)[0]; // P(T > |t|)
  if (t > 0) return lower ? 1 - tail : tail;
  return lower ? tail : 1 - tail;
}

export function pchisq(x, df, lower = true) {
  if (x <= 0) return lower ? 0 : 1;
  const [P, Q] = gammaPQ(df / 2, x / 2);
  return lower ? P : Q;
}

export function pf(f, df1, df2, lower = true) {
  if (f <= 0) return lower ? 0 : 1;
  if (!Number.isFinite(f)) return lower ? 1 : 0;
  const den = df1 * f + df2;
  const [I, J] = ibeta(df1 * f / den, df1 / 2, df2 / 2, df2 / den);
  return lower ? I : J;
}

// ---------------------------------------------------------- densities

export function dt(t, df) {
  return Math.exp(lgamma((df + 1) / 2) - lgamma(df / 2) - 0.5 * Math.log(df * Math.PI)
    - (df + 1) / 2 * Math.log1p(t * t / df));
}

export function dchisq(x, df) {
  if (x < 0) return 0;
  if (x === 0) return df < 2 ? Infinity : df === 2 ? 0.5 : 0;
  const a = df / 2;
  // dgamma(x/2, a)/2 = exp(lgammaPrefix(a, x/2)) / x
  return Math.exp(lgammaPrefix(a, x / 2)) / x;
}

export function df_(f, df1, df2) {
  if (f < 0) return 0;
  if (f === 0) return df1 < 2 ? Infinity : df1 === 2 ? 1 : 0;
  const den = df1 * f + df2;
  const x = df1 * f / den, y = df2 / den;
  // beta density in x times dx/df ; beta pdf = exp(prefix)/(x y)
  return Math.exp(lbetaPrefix(df1 / 2, df2 / 2, x, y)) / (x * y) * (df1 * df2 / (den * den));
}
export { df_ as dF };

// --------------------------------------------------- mixture machinery

/**
 * Sum_i w_i * T_i where T_i is a central tail probability that obeys
 * lower_{i+1} = lower_i - g_i, upper_{i+1} = upper_i + g_i, g_{i+1} = g_i * gr(i).
 * Weights: log w at index k given by logw(k), w_{i+1}/w_i = wr(i) (decreasing in i).
 * at(i) -> [lower_i, upper_i, g_i] evaluated directly.
 * Starts at the weight mode `k0` and recurses in both directions (Benton & Krishnamoorthy 2003).
 */
export function mixture(k0, logw, wr, at, gr, lower, maxTerms = 200000) {
  const tol = 1e-17;
  const RESTART = 64;
  // non-finite inputs (e.g. an infinite noncentrality) return NaN at once instead of running maxTerms steps
  if (!Number.isFinite(k0)) return NaN;
  const wk = Math.exp(logw(k0));
  if (!Number.isFinite(wk)) return NaN;
  let [Lk, Uk, gk] = at(k0);
  let done = false;   // a sum cut off at maxTerms has not converged: report NaN, not a wrong value
  let sum = wk * (lower ? Lk : Uk);
  // forward
  {
    let w = wk, L = Lk, U = Uk, g = gk;
    for (let i = k0, n = 0; n < maxTerms; n++) {
      const r = wr(i);
      w *= r;
      if ((n + 1) % RESTART === 0) { [L, U, g] = at(i + 1); }
      else { L -= g; U += g; g *= gr(i); if (L < 0) L = 0; }
      i++;
      const T = lower ? L : U;
      const term = w * T;
      sum += term;
      const rn = wr(i);
      if (rn < 1) {
        const bound = w * rn / (1 - rn) * (lower ? T : 1);
        if (bound <= tol * sum || w === 0) { done = true; break; }
      }
    }
  }
  if (!done) return NaN;
  // backward
  if (k0 > 0) {
    let w = wk, L = Lk, U = Uk, g = gk;
    let n = 0;
    for (let i = k0; i > 0 && n < maxTerms; n++) {
      const r = wr(i - 1);
      w /= r;
      if ((n + 1) % RESTART === 0) { [L, U, g] = at(i - 1); }
      else { g /= gr(i - 1); L += g; U -= g; if (U < 0) U = 0; }
      i--;
      const T = lower ? L : U;
      sum += w * T;
      if (i > 0) {
        const rb = 1 / wr(i - 1);
        if (rb < 1) {
          const bound = w * rb / (1 - rb) * (lower ? 1 : T);
          if (bound <= tol * sum || w === 0) break;
        }
      }
    }
    if (n >= maxTerms) return NaN;
  }
  return sum;
}

function poissonWeights(mu) {
  return {
    k0: Math.floor(mu),
    logw: (k) => ldpois(k, mu),
    wr: (i) => mu / (i + 1),
  };
}

// ------------------------------------------------------ noncentral chi2

export function pchisqNC(x, df, ncp, lower = true) {
  if (!(ncp > 0)) return pchisq(x, df, lower);
  if (x <= 0) return lower ? 0 : 1;
  if (!Number.isFinite(x)) return lower ? 1 : 0;
  const y = x / 2, ly = Math.log(y);
  const W = poissonWeights(ncp / 2);
  const at = (i) => {
    const a = df / 2 + i;
    const [P, Q] = gammaPQ(a, y);
    // g_i = y^a e^-y / Gamma(a+1)
    const g = Math.exp(lgammaPrefix(a + 1, y) - ly);
    return [P, Q, g];
  };
  const gr = (i) => y / (df / 2 + i + 1);
  const r = mixture(W.k0, W.logw, W.wr, at, gr, lower);
  return Math.min(1, Math.max(0, r));
}

export function dchisqNC(x, df, ncp) {
  if (!(ncp > 0)) return dchisq(x, df);
  if (x <= 0) return x === 0 && df <= 2 ? (df < 2 ? Infinity : 0.5 * Math.exp(-ncp / 2)) : 0;
  const mu = ncp / 2, k0 = Math.floor(mu);
  const term = (i) => Math.exp(ldpois(i, mu)) * dchisq(x, df + 2 * i);
  let sum = term(k0);
  let w = Math.exp(ldpois(k0, mu)), d = dchisq(x, df + 2 * k0);
  for (let i = k0; i < k0 + 100000; i++) { // forward
    w *= mu / (i + 1); d *= (x / 2) / (df / 2 + i);
    const t = w * d; sum += t;
    if (i > mu + 5 && t < 1e-16 * sum) break;
  }
  w = Math.exp(ldpois(k0, mu)); d = dchisq(x, df + 2 * k0);
  for (let i = k0; i > 0; i--) {
    w *= i / mu; d *= (df / 2 + i - 1) / (x / 2);
    const t = w * d; sum += t;
    if (t < 1e-16 * sum) break;
  }
  return sum;
}

// --------------------------------------------------------- noncentral F

export function pfNC(f, df1, df2, ncp, lower = true) {
  if (!(ncp > 0)) return pf(f, df1, df2, lower);
  if (f <= 0) return lower ? 0 : 1;
  if (!Number.isFinite(f)) return lower ? 1 : 0;
  if (!Number.isFinite(df2) || df2 > 1e12) return pchisqNC(f * df1, df1, ncp, lower);
  const den = df1 * f + df2;
  const x = df1 * f / den, y = df2 / den;
  const b = df2 / 2;
  const W = poissonWeights(ncp / 2);
  const at = (i) => {
    const a = df1 / 2 + i;
    const [I, J] = ibeta(x, a, b, y);
    const g = Math.exp(lbetaPrefix(a, b, x, y)) / a;
    return [I, J, g];
  };
  const gr = (i) => { const a = df1 / 2 + i; return x * (a + b) / (a + 1); };
  const r = mixture(W.k0, W.logw, W.wr, at, gr, lower);
  return Math.min(1, Math.max(0, r));
}

export function dfNC(f, df1, df2, ncp) {
  if (!(ncp > 0)) return df_(f, df1, df2);
  if (f <= 0) return 0;
  const den = df1 * f + df2;
  const x = df1 * f / den, y = df2 / den, b = df2 / 2;
  const jac = df1 * df2 / (den * den);
  const mu = ncp / 2, k0 = Math.floor(mu);
  const dens = (a) => Math.exp(lbetaPrefix(a, b, x, y)) / (x * y);
  let w = Math.exp(ldpois(k0, mu)), d = dens(df1 / 2 + k0);
  let sum = w * d;
  for (let i = k0; i < k0 + 100000; i++) {
    const a = df1 / 2 + i;
    w *= mu / (i + 1); d *= x * (a + b) / a;
    const t = w * d; sum += t;
    if (i > mu + 5 && t < 1e-16 * sum) break;
  }
  w = Math.exp(ldpois(k0, mu)); d = dens(df1 / 2 + k0);
  for (let i = k0; i > 0; i--) {
    const a = df1 / 2 + i - 1;
    w *= i / mu; d *= a / (x * (a + b));
    const t = w * d; sum += t;
    if (t < 1e-16 * sum) break;
  }
  return sum * jac;
}

// --------------------------------------------------------- noncentral t

// lower CDF for t >= 0 (any sign of delta)
function pntPos(t, df, delta) {
  const t2 = t * t;
  const x = t2 / (t2 + df), y = df / (t2 + df);
  const base = pnorm(-delta);
  if (x === 0) return base;
  const mu = delta * delta / 2;
  const b = df / 2;
  if (mu === 0) return base + 0.5 * ibeta(x, 0.5, b, y)[0];
  const k0 = Math.floor(mu);
  // P-chain: a = i + 1/2, Poisson weights
  const atP = (i) => {
    const a = i + 0.5;
    const [I, J] = ibeta(x, a, b, y);
    return [I, J, Math.exp(lbetaPrefix(a, b, x, y)) / a];
  };
  const grP = (i) => { const a = i + 0.5; return x * (a + b) / (a + 1); };
  const sP = mixture(k0, (k) => ldpois(k, mu), (i) => mu / (i + 1), atP, grP, true);
  // Q-chain: a = i + 1, weights |delta|/sqrt2 * e^-mu mu^i / Gamma(i + 3/2)
  const lad = Math.log(Math.abs(delta)) - 0.5 * Math.LN2;
  const kq = Math.max(0, Math.floor(mu - 0.5));
  const logwQ = (k) => lad - mu + (k === 0 ? 0 : k * Math.log(mu)) - lgamma(k + 1.5);
  const atQ = (i) => {
    const a = i + 1;
    const [I, J] = ibeta(x, a, b, y);
    return [I, J, Math.exp(lbetaPrefix(a, b, x, y)) / a];
  };
  const grQ = (i) => { const a = i + 1; return x * (a + b) / (a + 1); };
  const sQ = mixture(kq, logwQ, (i) => mu / (i + 1.5), atQ, grQ, true);
  return base + 0.5 * (sP + Math.sign(delta) * sQ);
}

/** Noncentral t CDF. */
export function ptNC(t, df, ncp, lower = true) {
  if (!ncp) return pt(t, df, lower);
  if (Number.isNaN(t)) return NaN;
  if (!Number.isFinite(t)) return (t > 0) === lower ? 1 : 0;
  if (df > 1e12) return pnorm(t - ncp, lower);
  let p;
  if (t >= 0) {
    p = pntPos(t, df, ncp);
    p = Math.min(1, Math.max(0, p));
    return lower ? p : Math.max(0, 1 - p);
  }
  // F(t; df, d) = 1 - F(-t; df, -d)
  p = Math.min(1, Math.max(0, pntPos(-t, df, -ncp)));
  return lower ? Math.max(0, 1 - p) : p;
}

/**
 * Noncentral t density by quadrature over S = sqrt(chi2_df / df):
 * f(t) = int s * phi(t s - ncp) * f_S(s) ds  (avoids the CDF-difference cancellation).
 */
export function dtNC(t, df, ncp) {
  if (!ncp) return dt(t, df);
  if (df > 1e8) return dnorm(t, ncp);
  let lo = Math.sqrt(qchisq(1e-15, df) / df), hi = Math.sqrt(qchisq(1e-15, df, false) / df);
  if (t > 0) { lo = Math.max(lo, (ncp - 39) / t); hi = Math.min(hi, (ncp + 39) / t); }
  else if (t < 0) { lo = Math.max(lo, (ncp + 39) / t); hi = Math.min(hi, (ncp - 39) / t); }
  else if (Math.abs(ncp) > 39) return 0;
  if (!(hi > lo)) return 0;
  const h = (s) => s * dnorm(t * s - ncp) * 2 * df * s * dchisq(df * s * s, df);
  return integrate(h, lo, hi, 48);
}

// --------------------------------------------------- root finding

/** Brent's method on [a, b] with f(a), f(b) of opposite sign. */
export function brent(f, a, b, tol = 1e-14, maxIter = 300, fa = f(a), fb = f(b)) {
  if (fa === 0) return a;
  if (fb === 0) return b;
  if (fa * fb > 0) return NaN;
  let c = a, fc = fa, d = b - a, e = d;
  for (let it = 0; it < maxIter; it++) {
    if (fb * fc > 0) { c = a; fc = fa; d = b - a; e = d; }
    if (Math.abs(fc) < Math.abs(fb)) { a = b; b = c; c = a; fa = fb; fb = fc; fc = fa; }
    const tol1 = 2 * DBL_EPS * Math.abs(b) + 0.5 * tol * (1 + Math.abs(b)) * 1e-0;
    const xm = 0.5 * (c - b);
    if (Math.abs(xm) <= tol1 || fb === 0) return b;
    if (Math.abs(e) >= tol1 && Math.abs(fa) > Math.abs(fb)) {
      let p, q, r;
      const s = fb / fa;
      if (a === c) { p = 2 * xm * s; q = 1 - s; }
      else { q = fa / fc; r = fb / fc; p = s * (2 * xm * q * (q - r) - (b - a) * (r - 1)); q = (q - 1) * (r - 1) * (s - 1); }
      if (p > 0) q = -q;
      p = Math.abs(p);
      if (2 * p < Math.min(3 * xm * q - Math.abs(tol1 * q), Math.abs(e * q))) { e = d; d = p / q; }
      else { d = xm; e = d; }
    } else { d = xm; e = d; }
    a = b; fa = fb;
    b += Math.abs(d) > tol1 ? d : (xm > 0 ? tol1 : -tol1);
    fb = f(b);
  }
  return b;
}

/**
 * Invert a monotone increasing function F (e.g. a CDF) or decreasing (survival)
 * for value p, starting from guess x0 with bracket expansion. dom = [lo, hi].
 */
function invertMonotone(F, p, x0, lo, hi, increasing, step) {
  const g = increasing ? (x) => F(x) - p : (x) => p - F(x);
  // g increasing in x; find a < root < b
  let a = x0, b = x0, ga = g(a), gb = ga;
  let s = step;
  if (ga > 0) {
    for (let i = 0; i < 2000 && ga > 0; i++) { b = a; gb = ga; a = Math.max(lo, a - s); s *= 2; ga = g(a); if (a === lo) break; }
  } else {
    for (let i = 0; i < 2000 && gb < 0; i++) { a = b; ga = gb; b = Math.min(hi, b + s); s *= 2; gb = g(b); if (b === hi) break; }
  }
  if (ga > 0 || gb < 0) return ga > 0 ? a : b;
  return brent(g, a, b, 1e-15, 400, ga, gb);
}

/** Quantile of central t; lower=false means p is the upper-tail probability. */
export function qt(p, df, lower = true) {
  if (!(p > 0 && p < 1)) return p === 0 ? (lower ? -Infinity : Infinity) : p === 1 ? (lower ? Infinity : -Infinity) : NaN;
  const z = qnorm(p, lower);
  if (df > 1e12) return z;
  const x0 = z * (1 + (z * z + 1) / (4 * df));
  // solve on the side with the small probability for accuracy
  if (lower) return invertMonotone((x) => pt(x, df, true), p, x0, -Infinity, Infinity, true, 0.5 + Math.abs(x0) * 0.1);
  return invertMonotone((x) => pt(x, df, false), p, x0, -Infinity, Infinity, false, 0.5 + Math.abs(x0) * 0.1);
}

export function qchisq(p, df, lower = true) {
  if (p <= 0) return lower ? 0 : Infinity;
  if (p >= 1) return lower ? Infinity : 0;
  // Wilson-Hilferty start
  const z = qnorm(p, lower), h = 2 / (9 * df);
  let x0 = df * Math.pow(Math.max(1e-3, 1 - h + z * Math.sqrt(h)), 3);
  if (!(x0 > 0)) x0 = df;
  const F = (x) => pchisq(x, df, lower);
  // invert in log space for robustness
  const G = (u) => F(Math.exp(u));
  const u = invertMonotone(G, p, Math.log(x0), -800, 800, lower, 0.25);
  return Math.exp(u);
}

export function qf(p, df1, df2, lower = true) {
  if (p <= 0) return lower ? 0 : Infinity;
  if (p >= 1) return lower ? Infinity : 0;
  let x0 = qchisq(p, df1, lower) / df1;
  if (!(x0 > 0) || !Number.isFinite(x0)) x0 = 1;
  const G = (u) => pf(Math.exp(u), df1, df2, lower);
  const u = invertMonotone(G, p, Math.log(x0), -800, 800, lower, 0.25);
  return Math.exp(u);
}

/** Generic monotone inversion helper (exported for test modules). */
export function invert(F, p, x0, lo, hi, increasing, step = 0.5) {
  return invertMonotone(F, p, x0, lo, hi, increasing, step);
}

/** Smallest integer k in [0, n] with P(X <= k) >= p. */
export function qbinom(p, n, prob) {
  if (p <= 0) return 0;
  if (p >= 1) return n;
  let lo = -1, hi = n; // P(X<=hi) >= p, P(X<=lo) < p
  while (hi - lo > 1) {
    const mid = (lo + hi) >> 1;
    if (pbinom(mid, n, prob) >= p * (1 - 64 * DBL_EPS)) hi = mid; else lo = mid;
  }
  return hi;
}

// --------------------------------------------------- Gauss-Legendre

const GL16 = (() => {
  // nodes / weights for 16-point Gauss-Legendre on [-1, 1] by Newton iteration
  const n = 16, x = new Float64Array(n), w = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    let z = Math.cos(Math.PI * (i + 0.75) / (n + 0.5)), pp = 0;
    for (let it = 0; it < 100; it++) {
      let p1 = 1, p2 = 0;
      for (let j = 0; j < n; j++) { const p3 = p2; p2 = p1; p1 = ((2 * j + 1) * z * p2 - j * p3) / (j + 1); }
      pp = n * (z * p1 - p2) / (z * z - 1);
      const z1 = z; z = z1 - p1 / pp;
      if (Math.abs(z - z1) < 1e-16) break;
    }
    x[i] = z; w[i] = 2 / ((1 - z * z) * pp * pp);
  }
  return { x, w };
})();

/** Composite 16-point Gauss-Legendre integral of f over [a, b] with `panels` panels. */
export function integrate(f, a, b, panels = 16) {
  const h = (b - a) / panels;
  let s = 0;
  for (let p = 0; p < panels; p++) {
    const c = a + (p + 0.5) * h, hh = 0.5 * h;
    for (let i = 0; i < 16; i++) s += GL16.w[i] * f(c + hh * GL16.x[i]);
  }
  return s * 0.5 * h;
}

/** Nodes and weights of the composite 16-point Gauss-Legendre rule on [a, b]. */
export function glNodes(a, b, panels = 16) {
  const h = (b - a) / panels, xs = [], ws = [];
  for (let p = 0; p < panels; p++) {
    const c = a + (p + 0.5) * h, hh = 0.5 * h;
    for (let i = 0; i < 16; i++) { xs.push(c + hh * GL16.x[i]); ws.push(GL16.w[i] * hh); }
  }
  return { xs, ws };
}

// ------------------------------------------------- unified accessors

/**
 * Density / CDF lookup by distribution kind, for plotting.
 * kind: 'z' | 't' | 'F' | 'chi2'; params: { df, df1, df2, ncp, mean, sd }
 */
export function density(kind, x, p = {}) {
  switch (kind) {
    case 'z': return dnorm(x, p.ncp || 0, p.sd || 1);
    case 't': return p.ncp ? dtNC(x, p.df, p.ncp) : dt(x, p.df);
    case 'F': return p.ncp ? dfNC(x, p.df1, p.df2, p.ncp) : df_(x, p.df1, p.df2);
    case 'chi2': return p.ncp ? dchisqNC(x, p.df, p.ncp) : dchisq(x, p.df);
    default: return NaN;
  }
}

export function cdf(kind, x, p = {}, lower = true) {
  switch (kind) {
    case 'z': return pnorm((x - (p.ncp || 0)) / (p.sd || 1), lower);
    case 't': return ptNC(x, p.df, p.ncp || 0, lower);
    case 'F': return pfNC(x, p.df1, p.df2, p.ncp || 0, lower);
    case 'chi2': return pchisqNC(x, p.df, p.ncp || 0, lower);
    default: return NaN;
  }
}
