import { describe, it, expect } from 'vitest';
import { DEFAULT_HMM, type HMM, validateHmm, normalizeRows } from './model';
import { forward, logsumexp, makeRng, posterior, safeLog, simulatePatient, viterbi } from './algorithms';

// ---- helpers --------------------------------------------------------------
function randomHmm(rng: () => number): HMM {
  const row = (n: number) => {
    const raw: number[] = [];
    for (let i = 0; i < n; i++) raw.push(rng() < 0.25 ? 0 : rng() + 0.05);
    if (raw.reduce((sum, value) => sum + value, 0) === 0) raw[0] = 1;
    const s = raw.reduce((a, b) => a + b, 0);
    return raw.map((x) => x / s);
  };
  return { pi: row(3), A: [row(3), row(3), row(3)], B: [row(2), row(2), row(2)] };
}

function allPaths(T: number): number[][] {
  const out: number[][] = [];
  const total = 3 ** T;
  for (let k = 0; k < total; k++) {
    const p: number[] = [];
    let r = k;
    for (let t = 0; t < T; t++) {
      p.push(r % 3);
      r = Math.floor(r / 3);
    }
    out.push(p);
  }
  return out;
}

function jointLog(path: number[], obs: number[], m: HMM): number {
  let s = safeLog(m.pi[path[0]]) + safeLog(m.B[path[0]][obs[0]]);
  for (let t = 1; t < path.length; t++) {
    s += safeLog(m.A[path[t - 1]][path[t]]) + safeLog(m.B[path[t]][obs[t]]);
  }
  return s;
}

const close = (a: number, b: number, tol = 1e-9) => (a === b ? true : Math.abs(a - b) < tol);

// ---- brute force ----------------------------------------------------------
describe('brute-force validation', () => {
  it('Viterbi, forward and posterior match enumeration of all 3^T paths', () => {
    const rng = makeRng(2026);
    for (let trial = 0; trial < 150; trial++) {
      const m = randomHmm(rng);
      const T = 1 + Math.floor(rng() * 6);
      const obs = Array.from({ length: T }, () => (rng() < 0.5 ? 0 : 1));
      const paths = allPaths(T);
      const joints = paths.map((p) => jointLog(p, obs, m));
      const bestJoint = Math.max(...joints);
      const total = logsumexp(joints);

      const v = viterbi(obs, m);
      expect(close(v.logProb, bestJoint)).toBe(true);
      if (bestJoint === -Infinity) expect(v.path).toBeNull();
      else expect(close(jointLog(v.path as number[], obs, m), bestJoint)).toBe(true);

      const f = forward(obs, m);
      expect(close(f.logLik, total)).toBe(true);

      const post = posterior(obs, m, f);
      if (total === -Infinity) {
        expect(post.gamma).toBeNull();
      } else {
        for (let t = 0; t < T; t++) {
          for (let i = 0; i < 3; i++) {
            let mass = 0;
            paths.forEach((p, k) => {
              if (p[t] === i) mass += Math.exp(joints[k] - total);
            });
            expect(close((post.gamma as number[][])[t][i], mass, 1e-9)).toBe(true);
          }
          const rowSum = (post.gamma as number[][])[t].reduce((a, b) => a + b, 0);
          expect(close(rowSum, 1, 1e-9)).toBe(true);
        }
      }
    }
  });
});

// ---- validation -----------------------------------------------------------
describe('parameter validation', () => {
  it('accepts the defaults', () => expect(validateHmm(DEFAULT_HMM)).toEqual([]));
  it('rejects rows that do not sum to 1', () => {
    const m = { ...DEFAULT_HMM, A: [[0.5, 0.2, 0.2], ...DEFAULT_HMM.A.slice(1)] };
    expect(validateHmm(m).length).toBeGreaterThan(0);
  });
  it('rejects negatives, entries above 1, NaN and wrong shapes', () => {
    expect(validateHmm({ ...DEFAULT_HMM, pi: [1.2, -0.2, 0] }).length).toBeGreaterThan(0);
    expect(validateHmm({ ...DEFAULT_HMM, pi: [NaN, 0.5, 0.5] }).length).toBeGreaterThan(0);
    expect(validateHmm({ ...DEFAULT_HMM, B: [[1, 0], [1, 0]] }).length).toBeGreaterThan(0);
    expect(validateHmm({ ...DEFAULT_HMM, pi: [0.5, 0.5] }).length).toBeGreaterThan(0);
  });
  it('normalizeRows produces a valid model', () => {
    const m = normalizeRows({ pi: [2, 1, 1], A: [[1, 1, 1], [0, 0, 0], [0, 0, 5]], B: [[3, 1], [1, 1], [0, 2]] });
    expect(validateHmm(m)).toEqual([]);
  });
});

// ---- zero probabilities / impossible sequences ----------------------------
describe('zero entries and impossible sequences', () => {
  it('default model (absorbing Cancer row, zero entries) never yields NaN', () => {
    for (const obs of [[0], [1], [0, 1, 0, 1, 1, 1, 0], Array(20).fill(1)]) {
      const v = viterbi(obs, DEFAULT_HMM);
      const f = forward(obs, DEFAULT_HMM);
      const p = posterior(obs, DEFAULT_HMM, f);
      expect(v.delta.flat().some(Number.isNaN)).toBe(false);
      expect(f.logAlpha.flat().some(Number.isNaN)).toBe(false);
      expect(p.logBeta.flat().some(Number.isNaN)).toBe(false);
      expect(p.gamma!.flat().some(Number.isNaN)).toBe(false);
    }
  });
  it('an impossible sequence gives -Infinity, null path, null posterior', () => {
    const never: HMM = { ...DEFAULT_HMM, B: [[1, 0], [1, 0], [1, 0]] };
    const obs = [0, 1, 0];
    const f = forward(obs, never);
    const v = viterbi(obs, never);
    const p = posterior(obs, never, f);
    expect(f.logLik).toBe(-Infinity);
    expect(f.lik).toBe(0);
    expect(v.path).toBeNull();
    expect(v.logProb).toBe(-Infinity);
    expect(p.gamma).toBeNull();
    expect(v.delta.flat().some(Number.isNaN)).toBe(false);
  });
});

// ---- simulation -----------------------------------------------------------
describe('simulation', () => {
  it('same seed -> identical output; different seeds differ', () => {
    expect(simulatePatient(15, 7, DEFAULT_HMM)).toEqual(simulatePatient(15, 7, DEFAULT_HMM));
    const outs = new Set(Array.from({ length: 10 }, (_, s) => JSON.stringify(simulatePatient(20, s + 1, DEFAULT_HMM))));
    expect(outs.size).toBeGreaterThan(1);
  });
  it('is progression-only under the default model', () => {
    for (let s = 1; s <= 100; s++) {
      const { states } = simulatePatient(30, s, DEFAULT_HMM);
      for (let t = 1; t < states.length; t++) expect(states[t]).toBeGreaterThanOrEqual(states[t - 1]);
    }
  });
  it('REGRESSION: seeds >= 2^31 (which crashed the R app), huge, negative, fractional and NaN seeds all work', () => {
    for (const seed of [2147483647, 2147483648, 4294967296, 1e15, Number.MAX_SAFE_INTEGER, -5, 3.7, NaN, Infinity]) {
      const a = simulatePatient(10, seed, DEFAULT_HMM);
      expect(a.states).toHaveLength(10);
      expect(simulatePatient(10, seed, DEFAULT_HMM)).toEqual(a);
    }
  });
  it('rejects invalid lengths', () => {
    expect(() => simulatePatient(0, 1, DEFAULT_HMM)).toThrow();
    expect(() => simulatePatient(2.5, 1, DEFAULT_HMM)).toThrow();
  });
});

// ---- edge cases -----------------------------------------------------------
describe('edge cases', () => {
  it('T = 1 works', () => {
    expect(viterbi([1], DEFAULT_HMM).path).toHaveLength(1);
    const f = forward([1], DEFAULT_HMM);
    const direct = DEFAULT_HMM.pi.reduce((s, p, i) => s + p * DEFAULT_HMM.B[i][1], 0);
    expect(close(f.lik, direct)).toBe(true);
    expect(close(posterior([1], DEFAULT_HMM).gamma![0].reduce((a, b) => a + b, 0), 1)).toBe(true);
  });
  it('all-negative, all-positive and T = 500 sequences do not underflow in log space', () => {
    for (const obs of [Array(500).fill(0), Array(500).fill(1), Array.from({ length: 500 }, (_, i) => i % 2)]) {
      const f = forward(obs, DEFAULT_HMM);
      const v = viterbi(obs, DEFAULT_HMM);
      expect(Number.isFinite(f.logLik)).toBe(true);
      expect(Number.isFinite(v.logProb)).toBe(true);
      expect(v.logProb).toBeLessThanOrEqual(f.logLik + 1e-9);
    }
  });
  it('tie-breaking is deterministic: lowest state index wins', () => {
    const uniform: HMM = {
      pi: [1 / 3, 1 / 3, 1 / 3],
      A: [[1 / 3, 1 / 3, 1 / 3], [1 / 3, 1 / 3, 1 / 3], [1 / 3, 1 / 3, 1 / 3]],
      B: [[0.5, 0.5], [0.5, 0.5], [0.5, 0.5]],
    };
    const v = viterbi([0, 1, 1, 0], uniform);
    expect(v.path).toEqual([0, 0, 0, 0]);
    expect(viterbi([0, 1, 1, 0], uniform).path).toEqual(v.path);
  });
  it('Viterbi log-prob never exceeds the forward log-likelihood', () => {
    const rng = makeRng(5);
    for (let k = 0; k < 50; k++) {
      const obs = Array.from({ length: 12 }, () => (rng() < 0.5 ? 0 : 1));
      expect(viterbi(obs, DEFAULT_HMM).logProb).toBeLessThanOrEqual(forward(obs, DEFAULT_HMM).logLik + 1e-9);
    }
  });
  it('gamma at T equals alpha_T / P(x)', () => {
    const obs = [0, 0, 1, 0, 1, 1];
    const f = forward(obs, DEFAULT_HMM);
    const g = posterior(obs, DEFAULT_HMM, f).gamma!;
    f.logAlpha[5].forEach((a, i) => expect(close(g[5][i], Math.exp(a - f.logLik))).toBe(true));
  });
});
