/** Number formatting helpers that never print NaN. */
export const fmt = (x: number | null | undefined, digits = 3): string => {
  if (x === null || x === undefined || Number.isNaN(x)) return '—';
  if (x === -Infinity) return '−∞';
  if (x === Infinity) return '∞';
  return x.toFixed(digits).replace('-', '−');
};

export const fmtSci = (x: number): string => (x === 0 ? '0' : x.toExponential(3));
export const pct = (x: number): string => `${(100 * x).toFixed(1)}%`;
