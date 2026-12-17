/**
 * Log-space HMM algorithms (SPEC section 3). Pure functions: no React imports.
 * log 0 = -Infinity throughout; no function here returns NaN.
 */
import { type HMM, N_STATES, assertValid } from './model';

export const safeLog = (x: number): number => (x > 0 ? Math.log(x) : -Infinity);

/** log(sum(exp(xs))) computed stably; returns -Infinity when every entry is -Infinity. */
export function logsumexp(xs: number[]): number {
  let m = -Infinity;
  for (const x of xs) if (x > m) m = x;
  if (m === -Infinity) return -Infinity;
  let s = 0;
  for (const x of xs) s += Math.exp(x - m);
  return m + Math.log(s);
}

const logMatrix = (M: number[][]): number[][] => M.map((r) => r.map(safeLog));

// ---------------------------------------------------------------- simulation

/**
 * Maps ANY number (including >= 2^31, negatives, non-integers, NaN) to a valid 32-bit generator state.
 * The old R app called set.seed(as.integer(seed)), which returned NA and crashed for seeds >= 2^31.
 */
export function normalizeSeed(seed: number): number {
  if (!Number.isFinite(seed)) return 42;
  const s = Math.trunc(seed);
  const two32 = 4294967296;
  const lo = ((s % two32) + two32) % two32;
  const hi = Math.floor(Math.abs(s) / two32);
  return (lo ^ Math.imul(hi, 0x9e3779b1)) >>> 0;
}

/** mulberry32 pseudo-random generator: same seed gives the same stream. Returns values in [0, 1). */
export function makeRng(seed: number): () => number {
  let a = normalizeSeed(seed);
  return () => {
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function sampleCategorical(probs: number[], rng: () => number): number {
  const u = rng();
  let c = 0;
  let last = 0;
  for (let i = 0; i < probs.length; i++) {
    if (probs[i] > 0) {
      last = i;
      c += probs[i];
      if (u < c) return i;
    }
  }
  return last; // guards against rounding when u is within 1e-16 of 1
}

export interface Patient {
  states: number[];
  obs: number[];
}

/** SPEC 4.2: z1 ~ pi, z_t ~ A[z_{t-1}], x_t ~ B[z_t]. */
export function simulatePatient(T: number, seed: number, m: HMM): Patient {
  assertValid(m);
  if (!Number.isInteger(T) || T < 1) throw new Error('Sequence length must be an integer >= 1.');
  const rng = makeRng(seed);
  const states: number[] = [];
  const obs: number[] = [];
  for (let t = 0; t < T; t++) {
    states.push(sampleCategorical(t === 0 ? m.pi : m.A[states[t - 1]], rng));
    obs.push(sampleCategorical(m.B[states[t]], rng));
  }
  return { states, obs };
}

// ------------------------------------------------------------------- Viterbi

export interface ViterbiResult {
  /** Most likely hidden path (state indices), or null when no path can produce the observations. */
  path: number[] | null;
  /** delta[t][j] (0-based t), log scale. */
  delta: number[][];
  /** psi[t][j] = best previous state; null at t = 0. */
  psi: (number | null)[][];
  /** log P(best path, x); -Infinity if impossible. */
  logProb: number;
}

/**
 * SPEC 3.1.  delta_1(j) = log pi_j + log B_j(x_1)
 *            delta_t(j) = max_i [delta_{t-1}(i) + log A_ij] + log B_j(x_t)
 * Ties are broken deterministically by the LOWEST state index (strict '>' comparison).
 */
export function viterbi(obs: number[], m: HMM): ViterbiResult {
  assertValid(m);
  const T = obs.length;
  if (T < 1) throw new Error('Need at least one observation.');
  const lp = m.pi.map(safeLog);
  const lA = logMatrix(m.A);
  const lB = logMatrix(m.B);
  const delta: number[][] = [];
  const psi: (number | null)[][] = [];
  delta.push(lp.map((v, j) => v + lB[j][obs[0]]));
  psi.push(Array(N_STATES).fill(null));
  for (let t = 1; t < T; t++) {
    const dRow: number[] = [];
    const pRow: (number | null)[] = [];
    for (let j = 0; j < N_STATES; j++) {
      let best = 0;
      let bestVal = delta[t - 1][0] + lA[0][j];
      for (let i = 1; i < N_STATES; i++) {
        const v = delta[t - 1][i] + lA[i][j];
        if (v > bestVal) {
          bestVal = v;
          best = i;
        }
      }
      pRow.push(best);
      dRow.push(bestVal + lB[j][obs[t]]);
    }
    delta.push(dRow);
    psi.push(pRow);
  }
  const last = delta[T - 1];
  let end = 0;
  for (let j = 1; j < N_STATES; j++) if (last[j] > last[end]) end = j;
  const logProb = last[end];
  if (logProb === -Infinity) return { path: null, delta, psi, logProb };
  const path = new Array<number>(T);
  path[T - 1] = end;
  for (let t = T - 2; t >= 0; t--) path[t] = psi[t + 1][path[t + 1]] as number;
  return { path, delta, psi, logProb };
}

// ------------------------------------------------------------------- Forward

export interface ForwardResult {
  logAlpha: number[][];
  logLik: number; // log P(x); -Infinity if impossible
  lik: number; // P(x) on the natural scale (may underflow to 0 for long sequences)
}

/** SPEC 3.2: log alpha_t(j) = log B_j(x_t) + logsumexp_i [log alpha_{t-1}(i) + log A_ij]. */
export function forward(obs: number[], m: HMM): ForwardResult {
  assertValid(m);
  const T = obs.length;
  if (T < 1) throw new Error('Need at least one observation.');
  const lA = logMatrix(m.A);
  const lB = logMatrix(m.B);
  const logAlpha: number[][] = [m.pi.map((p, j) => safeLog(p) + lB[j][obs[0]])];
  for (let t = 1; t < T; t++) {
    const row: number[] = [];
    for (let j = 0; j < N_STATES; j++) {
      row.push(lB[j][obs[t]] + logsumexp(logAlpha[t - 1].map((a, i) => a + lA[i][j])));
    }
    logAlpha.push(row);
  }
  const logLik = logsumexp(logAlpha[T - 1]);
  return { logAlpha, logLik, lik: Number.isFinite(logLik) ? Math.exp(logLik) : 0 };
}

// ------------------------------------------------- Forward-backward (SPEC 3.3)

export interface PosteriorResult {
  /** gamma[t][i] = P(z_t = i | x_{1:T}); null when the sequence is impossible. */
  gamma: number[][] | null;
  logBeta: number[][];
  /** Per-time argmax of gamma (lowest index on ties); null when impossible. */
  argmax: number[] | null;
}

/**
 * log beta_T(i) = 0;  log beta_t(i) = logsumexp_j [log A_ij + log B_j(x_{t+1}) + log beta_{t+1}(j)]
 * gamma_t(i) = alpha_t(i) beta_t(i) / P(x)
 */
export function posterior(obs: number[], m: HMM, fwd?: ForwardResult): PosteriorResult {
  assertValid(m);
  const T = obs.length;
  const f = fwd ?? forward(obs, m);
  const lA = logMatrix(m.A);
  const lB = logMatrix(m.B);
  const logBeta: number[][] = Array.from({ length: T }, () => Array(N_STATES).fill(0));
  for (let t = T - 2; t >= 0; t--) {
    for (let i = 0; i < N_STATES; i++) {
      logBeta[t][i] = logsumexp(lA[i].map((a, j) => a + lB[j][obs[t + 1]] + logBeta[t + 1][j]));
    }
  }
  if (!Number.isFinite(f.logLik)) return { gamma: null, logBeta, argmax: null };
  const gamma = f.logAlpha.map((row, t) => row.map((a, i) => Math.exp(a + logBeta[t][i] - f.logLik)));
  const argmax = gamma.map((row) => {
    let b = 0;
    for (let i = 1; i < N_STATES; i++) if (row[i] > row[b]) b = i;
    return b;
  });
  return { gamma, logBeta, argmax };
}
