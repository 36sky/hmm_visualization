import { useMemo, useState } from 'react';
import { DEFAULT_HMM, STATE_NAMES, normalizeRows, validateHmm, type HMM } from './hmm/model';

type Draft = { pi: string[]; A: string[][]; B: string[][] };
const toDraft = (m: HMM): Draft => ({
  pi: m.pi.map(String),
  A: m.A.map((r) => r.map(String)),
  B: m.B.map((r) => r.map(String)),
});
const num = (s: string) => (s.trim() === '' ? NaN : Number(s));
const toModel = (d: Draft): HMM => ({ pi: d.pi.map(num), A: d.A.map((r) => r.map(num)), B: d.B.map((r) => r.map(num)) });
const sameModel = (a: HMM, b: HMM) => JSON.stringify(a) === JSON.stringify(b);

interface Props {
  model: HMM;
  onApply: (m: HMM) => void;
}

/** Draft-then-apply editor: inference only ever sees a validated model. Remount (via key) to sync with the parent. */
export function ParamEditor({ model, onApply }: Props) {
  const [draft, setDraft] = useState<Draft>(() => toDraft(model));
  const parsed = useMemo(() => toModel(draft), [draft]);
  const errors = useMemo(() => validateHmm(parsed), [parsed]);
  const dirty = !sameModel(parsed, model);

  const setCell = (kind: 'A' | 'B', i: number, j: number, v: string) =>
    setDraft((d) => ({ ...d, [kind]: d[kind].map((r, ri) => (ri === i ? r.map((c, ci) => (ci === j ? v : c)) : r)) }));
  const setPi = (j: number, v: string) => setDraft((d) => ({ ...d, pi: d.pi.map((c, ci) => (ci === j ? v : c)) }));

  const sumOf = (row: number[]) => {
    const s = row.reduce((a, b) => a + b, 0);
    return { text: Number.isFinite(s) ? s.toFixed(3) : '—', ok: Number.isFinite(s) && Math.abs(s - 1) <= 1e-9 };
  };
  const cell = (value: string, onChange: (v: string) => void, label: string) => (
    <input className="pcell" type="number" min={0} max={1} step={0.01} value={value} aria-label={label}
      onChange={(e) => onChange(e.target.value)} />
  );

  return (
    <div className="params">
      <p className="small muted">
        Edit any entry, then press <b>Apply</b>. Zeros are allowed (they mean "impossible"). Every row must sum to 1.
        Applying new parameters simulates a fresh patient from the same seed.
      </p>
      <div className="param-grid">
        <div className="param-pi">
          <h4>Initial distribution π</h4>
          <div className="param-table-scroll">
            <table className="tbl param-table">
              <thead><tr>{STATE_NAMES.map((s) => <th key={s}>{s}</th>)}<th>Sum</th></tr></thead>
              <tbody><tr>
                {draft.pi.map((v, j) => <td key={j}>{cell(v, (x) => setPi(j, x), `π ${STATE_NAMES[j]}`)}</td>)}
                <td className={sumOf(parsed.pi).ok ? 'ok' : 'bad'}>{sumOf(parsed.pi).text}</td>
              </tr></tbody>
            </table>
          </div>
        </div>
        <div className="param-a">
          <h4>Transition matrix A (row = from)</h4>
          <div className="param-table-scroll">
            <table className="tbl param-table">
              <thead><tr><th></th>{STATE_NAMES.map((s) => <th key={s}>→ {s}</th>)}<th>Sum</th></tr></thead>
              <tbody>{draft.A.map((row, i) => (
                <tr key={i}>
                  <th>{STATE_NAMES[i]}</th>
                  {row.map((v, j) => <td key={j}>{cell(v, (x) => setCell('A', i, j, x), `A ${STATE_NAMES[i]} to ${STATE_NAMES[j]}`)}</td>)}
                  <td className={sumOf(parsed.A[i]).ok ? 'ok' : 'bad'}>{sumOf(parsed.A[i]).text}</td>
                </tr>
              ))}</tbody>
            </table>
          </div>
        </div>
        <div className="param-b">
          <h4>Emission matrix B</h4>
          <div className="param-table-scroll">
            <table className="tbl param-table">
              <thead><tr><th></th><th>P(−)</th><th>P(+)</th><th>Sum</th></tr></thead>
              <tbody>{draft.B.map((row, i) => (
                <tr key={i}>
                  <th>{STATE_NAMES[i]}</th>
                  {row.map((v, j) => <td key={j}>{cell(v, (x) => setCell('B', i, j, x), `B ${STATE_NAMES[i]} ${j ? 'positive' : 'negative'}`)}</td>)}
                  <td className={sumOf(parsed.B[i]).ok ? 'ok' : 'bad'}>{sumOf(parsed.B[i]).text}</td>
                </tr>
              ))}</tbody>
            </table>
          </div>
        </div>
      </div>
      {errors.length > 0 && (
        <ul className="alert alert-danger" role="alert">{errors.map((e) => <li key={e}>{e}</li>)}</ul>
      )}
      <div className="btn-row">
        <button className="btn primary" disabled={errors.length > 0 || !dirty} onClick={() => onApply(parsed)}>Apply parameters</button>
        <button className="btn" onClick={() => setDraft(toDraft(normalizeRows(parsed)))}>Normalize rows</button>
        <button className="btn" disabled={!dirty && sameModel(model, DEFAULT_HMM)} onClick={() => { setDraft(toDraft(DEFAULT_HMM)); onApply(DEFAULT_HMM); }}>Restore defaults</button>
      </div>
    </div>
  );
}
