// Effect-size helpers mirroring G*Power's "Determine =>" dialogs, plus Cohen (1988) conventions.

/** Cohen's conventional small / medium / large values by effect-size index. */
export const cohen = {
  conventions: {
    d: { small: 0.2, medium: 0.5, large: 0.8 },
    dz: { small: 0.2, medium: 0.5, large: 0.8 },
    h: { small: 0.2, medium: 0.5, large: 0.8 },
    r: { small: 0.1, medium: 0.3, large: 0.5 },
    q: { small: 0.1, medium: 0.3, large: 0.5 },
    f: { small: 0.1, medium: 0.25, large: 0.4 },
    f2: { small: 0.02, medium: 0.15, large: 0.35 },
    w: { small: 0.1, medium: 0.3, large: 0.5 },
    g: { small: 0.05, medium: 0.15, large: 0.25 },
  },
};

const sq = (x) => x * x;

// ---------------------------------------------------------------- t tests

/**
 * Cohen's d from two means and SDs. With n1, n2 given (G*Power "n1 != n2"), the
 * pooled SD is n−1 weighted: √(((n1−1)σ1² + (n2−1)σ2²)/(n1+n2−2)); otherwise
 * (G*Power "n1 = n2") σ = √((σ1² + σ2²)/2).
 */
export function dFromMeans(m1, m2, sd1, sd2, n1, n2) {
  const s = n1 && n2 ? Math.sqrt(((n1 - 1) * sq(sd1) + (n2 - 1) * sq(sd2)) / (n1 + n2 - 2)) : Math.sqrt((sq(sd1) + sq(sd2)) / 2);
  return Math.abs(m2 - m1) / s;
}

/** d for the one-sample test: |μ − μ0| / σ. */
export const dOneSample = (mean, mu0, sd) => Math.abs(mean - mu0) / sd;

/** dz for matched pairs from the mean and SD of the differences. */
export const dzFromDiff = (meanDiff, sdDiff) => Math.abs(meanDiff) / sdDiff;

/** dz from two means, two SDs and their correlation: σz = √(σ1² + σ2² − 2ρσ1σ2). */
export function dzFromMeans(m1, m2, sd1, sd2, rho) {
  return Math.abs(m1 - m2) / Math.sqrt(sq(sd1) + sq(sd2) - 2 * rho * sd1 * sd2);
}

/** Point-biserial / Pearson r from d (two groups). a = (n1+n2)²/(n1·n2) = 4 for equal n. */
export function rFromD(d, n1, n2) {
  const a = n1 && n2 ? sq(n1 + n2) / (n1 * n2) : 4;
  return d / Math.sqrt(d * d + a);
}
export function dFromR(r, n1, n2) {
  const a = n1 && n2 ? sq(n1 + n2) / (n1 * n2) : 4;
  return r * Math.sqrt(a) / Math.sqrt(1 - r * r);
}

// ---------------------------------------------------------------- F tests

/**
 * f from k group means and a common within-group SD. Group sizes optional
 * (weights); σm = √(Σ n_i(μ_i − μ̄)² / Σ n_i).
 */
export function fFromMeans(means, sd, ns) {
  const w = ns || means.map(() => 1);
  const W = w.reduce((a, b) => a + b, 0);
  const mbar = means.reduce((a, m, i) => a + w[i] * m, 0) / W;
  const sm = Math.sqrt(means.reduce((a, m, i) => a + w[i] * sq(m - mbar), 0) / W);
  return sm / sd;
}
/** f from (partial) η²: f = √(η²/(1 − η²)). */
export const fFromEta2 = (eta2) => Math.sqrt(eta2 / (1 - eta2));
export const eta2FromF = (f) => (f * f) / (1 + f * f);
/** f from explained variance and error variance: √(σ²_m / σ²_e). */
export const fFromVariances = (varEffect, varError) => Math.sqrt(varEffect / varError);
/** Two-group special case: f = d/2 (equal n). */
export const fFromD = (d) => d / 2;

/** Repeated measures, within factor, f from k means, SD (common), see G*Power 3.0 spec. */
export const fFromMeansRM = (means, sd) => fFromMeans(means, sd);

/** f² from R² (R² deviation from zero): R²/(1 − R²). */
export const f2FromR2 = (R2) => R2 / (1 - R2);
export const R2FromF2 = (f2) => f2 / (1 + f2);
/** f² for R² increase from full and reduced model R²: (R²full − R²red)/(1 − R²full). */
export const f2FromR2Increase = (R2full, R2reduced) => (R2full - R2reduced) / (1 - R2full);
/** f² from a partial R² (= partial η²): pR²/(1 − pR²). */
export const f2FromPartialR2 = (pR2) => pR2 / (1 - pR2);
export const f2FromF = (f) => f * f;

/** MANOVA (Pillai): f²(V) = V/(s − V), s = min(p, k−1). */
export const f2FromPillai = (V, s) => V / (s - V);

/** f² for a single regression coefficient from partial correlation-squared (pR²) or from R² change. */
export const f2SingleCoef = (R2full, R2reduced) => f2FromR2Increase(R2full, R2reduced);

// ---------------------------------------------------------------- χ² tests

/** w for goodness of fit from H0 and H1 cell probabilities: √Σ (p1 − p0)²/p0. */
export function wFromProportions(p0, p1) {
  let s = 0;
  for (let i = 0; i < p0.length; i++) s += sq(p1[i] - p0[i]) / p0[i];
  return Math.sqrt(s);
}
/** w for an r×c contingency table of joint H1 probabilities (independence under H0). */
export function wFromTable(table) {
  const tot = table.flat().reduce((a, b) => a + b, 0);
  const P = table.map((row) => row.map((x) => x / tot));
  const rs = P.map((row) => row.reduce((a, b) => a + b, 0));
  const cs = P[0].map((_, j) => P.reduce((a, row) => a + row[j], 0));
  let s = 0;
  for (let i = 0; i < P.length; i++) for (let j = 0; j < P[0].length; j++) {
    const e = rs[i] * cs[j];
    s += sq(P[i][j] - e) / e;
  }
  return Math.sqrt(s);
}
/** df for an r×c contingency table. */
export const dfTable = (rows, cols) => (rows - 1) * (cols - 1);
/** w from a contingency coefficient C: w = √(C²/(1 − C²)). */
export const wFromC = (C) => Math.sqrt(C * C / (1 - C * C));
/** w from Cramér's V (or φ for 2×2): w = V·√(min(r,c) − 1). */
export const wFromCramersV = (V, rows, cols) => V * Math.sqrt(Math.min(rows, cols) - 1);

// ---------------------------------------------------------------- proportions / correlations

/** Cohen's h = 2·asin√p2 − 2·asin√p1. */
export const hFromProportions = (p1, p2) => 2 * Math.asin(Math.sqrt(p2)) - 2 * Math.asin(Math.sqrt(p1));
/** Odds ratio of p2 relative to p1. */
export const orFromProportions = (p1, p2) => (p2 / (1 - p2)) / (p1 / (1 - p1));
/** p2 from p1 and an odds ratio. */
export const p2FromOR = (p1, or) => { const o = or * p1 / (1 - p1); return o / (1 + o); };
/** Relative risk and difference. */
export const rrFromProportions = (p1, p2) => p2 / p1;
/** Binomial test effect g = p − p0. */
export const gFromProportions = (p0, p) => p - p0;
/** McNemar: odds ratio p12/p21 and discordant proportion p12 + p21 from the 2×2 joint table. */
export function mcnemarFromTable(p11, p12, p21, p22) {
  const tot = p11 + p12 + p21 + p22;
  return { oddsRatio: p12 / p21, propDiscordant: (p12 + p21) / tot };
}

/** Cohen's q = atanh(r1) − atanh(r2). */
export const qFromRs = (r1, r2) => Math.atanh(r1) - Math.atanh(r2);
/** f² = ρ²/(1 − ρ²) for correlations (point-biserial / regression). */
export const f2FromR = (r) => r * r / (1 - r * r);
