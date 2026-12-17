/** Model definition, defaults and validation (SPEC sections 2 and 3.4). */

export const STATE_NAMES = ['Normal', 'Adenoma', 'Cancer'] as const;
export const N_STATES = 3;
export const N_OBS = 2;

export interface HMM {
  pi: number[]; // length 3
  A: number[][]; // 3 x 3, rows = from
  B: number[][]; // 3 x 2, columns = [negative, positive]
}

export const DEFAULT_HMM: HMM = {
  pi: [0.9, 0.08, 0.02],
  A: [
    [0.92, 0.07, 0.01],
    [0.0, 0.88, 0.12],
    [0.0, 0.0, 1.0],
  ],
  B: [
    [0.95, 0.05],
    [0.65, 0.35],
    [0.15, 0.85],
  ],
};

export const cloneHMM = (m: HMM): HMM => ({
  pi: [...m.pi],
  A: m.A.map((r) => [...r]),
  B: m.B.map((r) => [...r]),
});

/** Returns a list of human-readable problems; empty list means valid (tolerance 1e-9). */
export function validateHmm(m: HMM, tol = 1e-9): string[] {
  const errs: string[] = [];
  const checkVec = (v: number[] | undefined, len: number, label: string) => {
    if (!Array.isArray(v) || v.length !== len) {
      errs.push(`${label} must have ${len} entries.`);
      return;
    }
    if (v.some((x) => typeof x !== 'number' || !Number.isFinite(x) || x < 0 || x > 1)) {
      errs.push(`${label}: every entry must be a number between 0 and 1.`);
      return;
    }
    const s = v.reduce((a, b) => a + b, 0);
    if (Math.abs(s - 1) > tol) errs.push(`${label} must sum to 1 (currently ${s.toFixed(4)}).`);
  };
  checkVec(m.pi, N_STATES, 'Initial distribution π');
  if (!Array.isArray(m.A) || m.A.length !== N_STATES) errs.push('Transition matrix A must be 3 × 3.');
  else m.A.forEach((r, i) => checkVec(r, N_STATES, `A, row "${STATE_NAMES[i]}"`));
  if (!Array.isArray(m.B) || m.B.length !== N_STATES) errs.push('Emission matrix B must be 3 × 2.');
  else m.B.forEach((r, i) => checkVec(r, N_OBS, `B, row "${STATE_NAMES[i]}"`));
  return errs;
}

export function assertValid(m: HMM): void {
  const errs = validateHmm(m);
  if (errs.length) throw new Error(errs.join(' '));
}

/** Rescales every row so it sums to 1 (negatives and non-numbers become 0; all-zero rows become uniform). */
export function normalizeRows(m: HMM): HMM {
  const norm = (row: number[]) => {
    const r = row.map((x) => (Number.isFinite(x) && x > 0 ? x : 0));
    const s = r.reduce((a, b) => a + b, 0);
    return s > 0 ? r.map((x) => x / s) : r.map(() => 1 / r.length);
  };
  return { pi: norm(m.pi), A: m.A.map(norm), B: m.B.map(norm) };
}
