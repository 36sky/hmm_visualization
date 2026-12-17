import { STATE_NAMES } from './hmm/model';
import { fmt } from './format';

// Okabe-Ito colour-blind-safe palette. States are also told apart by letter and row position.
export const STATE_COLORS = ['#009E73', '#E69F00', '#D55E00'];
export const COLORS = { viterbi: '#0072B2', neg: '#56B4E9', pos: '#CC79A7', grid: '#d5dae1', ink: '#1d2733', mute: '#6b7785' };
const LETTER = ['N', 'A', 'C'];

const svgStyle = (w: number) => ({ width: '100%', minWidth: w, height: 'auto', display: 'block' } as const);

function Cross({ x, y, r, color }: { x: number; y: number; r: number; color: string }) {
  return (
    <g stroke={color} strokeWidth={2.2} strokeLinecap="round">
      <line x1={x - r} y1={y - r} x2={x + r} y2={y + r} />
      <line x1={x - r} y1={y + r} x2={x + r} y2={y - r} />
    </g>
  );
}

// ------------------------------------------------------------------ timeline
interface TimelineProps {
  obs: number[];
  states: number[];
  path: number[] | null;
  reveal: boolean;
  onToggle: (t: number) => void;
}

export function Timeline({ obs, states, path, reveal, onToggle }: TimelineProps) {
  const T = obs.length;
  const step = 54;
  const left = 100;
  const W = left + T * step + 10;
  const H = 262;
  const x = (t: number) => left + t * step + step / 2;
  const rowY = (s: number) => 34 + (2 - s) * 42; // Cancer on top, Normal at the bottom of the state block
  const obsY = 196;
  const line = (arr: number[]) => arr.map((s, t) => `${x(t)},${rowY(s)}`).join(' ');
  return (
    <figure className="figure">
      <div className="scroll">
        <svg viewBox={`0 0 ${W} ${H}`} style={svgStyle(W)} role="img"
          aria-label={`Timeline of ${T} time steps showing screening results${reveal ? ', the true hidden states' : ''}${path ? ' and the Viterbi inferred path' : ''}.`}>
          {[0, 1, 2].map((s) => (
            <g key={s}>
              <line x1={left} x2={W - 6} y1={rowY(s)} y2={rowY(s)} stroke={COLORS.grid} strokeDasharray="3 4" />
              <text x={left - 12} y={rowY(s) + 4} textAnchor="end" fontSize={13} fill={COLORS.ink}>{STATE_NAMES[s]}</text>
            </g>
          ))}
          <text x={left - 12} y={obsY + 4} textAnchor="end" fontSize={13} fill={COLORS.ink}>Screening</text>
          <line x1={left} x2={W - 6} y1={obsY} y2={obsY} stroke={COLORS.grid} strokeDasharray="3 4" />

          {reveal ? (
            <>
              <polyline points={line(states)} fill="none" stroke={COLORS.mute} strokeWidth={1.5} opacity={0.6} />
              {states.map((s, t) => (
                <g key={t}>
                  <circle cx={x(t)} cy={rowY(s)} r={11} fill="#fff" stroke={STATE_COLORS[s]} strokeWidth={2.6} />
                  <text x={x(t)} y={rowY(s) + 4} textAnchor="middle" fontSize={11} fontWeight={700} fill={COLORS.ink}>{LETTER[s]}</text>
                </g>
              ))}
            </>
          ) : (
            <text x={left + (T * step) / 2} y={rowY(1) - 28} textAnchor="middle" fontSize={13} fill={COLORS.mute}>
              True hidden states are hidden. Turn them on in the sidebar to compare.
            </text>
          )}

          {path && (
            <>
              <polyline points={line(path)} fill="none" stroke={COLORS.viterbi} strokeWidth={2} strokeDasharray="5 4" />
              {path.map((s, t) => <Cross key={t} x={x(t)} y={rowY(s)} r={5} color={COLORS.viterbi} />)}
            </>
          )}

          {obs.map((o, t) => (
            <g key={t} role="button" tabIndex={0} style={{ cursor: 'pointer' }}
              aria-label={`Time step ${t + 1}: ${o ? 'positive' : 'negative'}. Press to flip.`}
              onClick={() => onToggle(t)}
              onKeyDown={(e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); onToggle(t); } }}>
              <rect x={x(t) - 15} y={obsY - 15} width={30} height={30} rx={4} fill={o ? COLORS.pos : COLORS.neg} stroke={COLORS.ink} strokeWidth={1} />
              <text x={x(t)} y={obsY + 6} textAnchor="middle" fontSize={18} fontWeight={700} fill={COLORS.ink}>{o ? '+' : '−'}</text>
            </g>
          ))}
          {obs.map((_, t) => (
            <text key={t} x={x(t)} y={H - 18} textAnchor="middle" fontSize={12} fill={COLORS.mute}>{t + 1}</text>
          ))}
          <text x={left + (T * step) / 2} y={H - 2} textAnchor="middle" fontSize={12} fill={COLORS.mute}>time step t</text>
        </svg>
      </div>
      <figcaption className="caption">
        <b>○</b> true hidden state (letter = N / A / C) &nbsp; <span style={{ color: COLORS.viterbi }}><b>✕</b></span> Viterbi inferred state &nbsp; ■ screening result, + positive / − negative. Click a square to flip it.
      </figcaption>
    </figure>
  );
}

// ------------------------------------------------------------------- trellis
interface TrellisProps {
  delta: number[][];
  psi: (number | null)[][];
  path: number[] | null;
  sel?: { t: number; j: number };
}

export function Trellis({ delta, psi, path, sel }: TrellisProps) {
  const T = delta.length;
  const step = 70;
  const left = 80;
  const W = left + T * step;
  const H = 250;
  const x = (t: number) => left + t * step + step / 2 - 20;
  const y = (s: number) => 55 + s * 65; // Normal on top, as in the SPEC sketch
  const edges: { t: number; j: number; i: number; opt: boolean }[] = [];
  for (let t = 1; t < T; t++) {
    for (let j = 0; j < 3; j++) {
      const i = psi[t][j];
      if (i !== null && Number.isFinite(delta[t][j])) {
        edges.push({ t, j, i, opt: !!path && path[t] === j && path[t - 1] === i });
      }
    }
  }
  return (
    <figure className="figure">
      <div className="scroll">
        <svg viewBox={`0 0 ${W} ${H}`} style={svgStyle(W)} role="img"
          aria-label="Viterbi trellis. Rows are the three states, columns are time steps. Each node shows its delta value; blue edges mark the optimal path.">
          {[0, 1, 2].map((s) => (
            <text key={s} x={left - 14} y={y(s) + 4} textAnchor="end" fontSize={13} fill={COLORS.ink}>{STATE_NAMES[s]}</text>
          ))}
          {edges.filter((e) => !e.opt).map((e) => (
            <line key={`g${e.t}${e.j}`} x1={x(e.t - 1)} y1={y(e.i)} x2={x(e.t)} y2={y(e.j)} stroke="#c3c9d1" strokeWidth={1.3} />
          ))}
          {edges.filter((e) => e.opt).map((e) => (
            <line key={`b${e.t}${e.j}`} x1={x(e.t - 1)} y1={y(e.i)} x2={x(e.t)} y2={y(e.j)} stroke={COLORS.viterbi} strokeWidth={4} strokeLinecap="round" />
          ))}
          {delta.map((row, t) => row.map((d, s) => {
            const opt = !!path && path[t] === s;
            const dead = !Number.isFinite(d);
            return (
              <g key={`${t}-${s}`}>
                {sel && sel.t === t && sel.j === s && <circle cx={x(t)} cy={y(s)} r={16} fill="none" stroke={COLORS.ink} strokeDasharray="3 3" />}
                <circle cx={x(t)} cy={y(s)} r={opt ? 9 : 6} fill={dead ? '#fff' : opt ? COLORS.viterbi : '#7b8794'} stroke={dead ? '#9aa5b1' : 'none'} />
                <text x={x(t)} y={y(s) - 15} textAnchor="middle" fontSize={11} fill={dead ? '#9aa5b1' : COLORS.ink}>{fmt(d, 2)}</text>
              </g>
            );
          }))}
          {delta.map((_, t) => (
            <text key={t} x={x(t)} y={H - 8} textAnchor="middle" fontSize={12} fill={COLORS.mute}>t={t + 1}</text>
          ))}
        </svg>
      </div>
      <figcaption className="caption">Blue nodes and thick edges trace the optimal path; grey edges are the best back-pointer for every other node. Empty circles (−∞) cannot be reached. The dashed ring marks the cell chosen in the calculation table.</figcaption>
    </figure>
  );
}

// ----------------------------------------------------------------- posterior
interface PosteriorProps {
  gamma: number[][];
  argmax: number[];
  path: number[] | null;
}

export function PosteriorChart({ gamma, argmax, path }: PosteriorProps) {
  const T = gamma.length;
  const step = 54;
  const left = 100;
  const W = left + T * step + 10;
  const barH = 130;
  const top = 14;
  const H = 262;
  const x = (t: number) => left + t * step + step / 2;
  return (
    <figure className="figure">
      <div className="scroll">
        <svg viewBox={`0 0 ${W} ${H}`} style={svgStyle(W)} role="img"
          aria-label="Stacked bars of the posterior probability of each hidden state at every time step, with the Viterbi state and the most probable marginal state listed underneath.">
          {[0, 0.5, 1].map((g) => (
            <g key={g}>
              <line x1={left} x2={W - 6} y1={top + barH * (1 - g)} y2={top + barH * (1 - g)} stroke={COLORS.grid} strokeDasharray="3 4" />
              <text x={left - 10} y={top + barH * (1 - g) + 4} textAnchor="end" fontSize={11} fill={COLORS.mute}>{g.toFixed(1)}</text>
            </g>
          ))}
          {gamma.map((row, t) => {
            let acc = 0;
            return [0, 1, 2].map((s) => {
              const h = row[s] * barH;
              const yy = top + barH - (acc + h);
              acc += h;
              return (
                <rect key={`${t}-${s}`} x={x(t) - 17} y={yy} width={34} height={h} fill={STATE_COLORS[s]} stroke="#fff" strokeWidth={h > 0.5 ? 0.8 : 0}>
                  <title>{`t=${t + 1}, ${STATE_NAMES[s]}: ${(row[s] * 100).toFixed(1)}%`}</title>
                </rect>
              );
            });
          })}
          <text x={left - 10} y={top + barH + 34} textAnchor="end" fontSize={12} fill={COLORS.ink}>Viterbi</text>
          <text x={left - 10} y={top + barH + 62} textAnchor="end" fontSize={12} fill={COLORS.ink}>argmax γ</text>
          {gamma.map((_, t) => {
            const differs = !!path && path[t] !== argmax[t];
            return (
              <g key={t}>
                {path && <text x={x(t)} y={top + barH + 38} textAnchor="middle" fontSize={13} fontWeight={700} fill={COLORS.viterbi}>{LETTER[path[t]]}</text>}
                <text x={x(t)} y={top + barH + 66} textAnchor="middle" fontSize={13} fontWeight={700} fill={COLORS.ink}>{LETTER[argmax[t]]}</text>
                {differs && <rect x={x(t) - 14} y={top + barH + 20} width={28} height={54} rx={4} fill="none" stroke={COLORS.pos} strokeWidth={2.2} />}
                <text x={x(t)} y={H - 6} textAnchor="middle" fontSize={12} fill={COLORS.mute}>{t + 1}</text>
              </g>
            );
          })}
        </svg>
      </div>
      <figcaption className="caption">
        Bar colours: <span style={{ color: STATE_COLORS[0] }}><b>■</b></span> Normal, <span style={{ color: STATE_COLORS[1] }}><b>■</b></span> Adenoma, <span style={{ color: STATE_COLORS[2] }}><b>■</b></span> Cancer. A pink box marks a time step where the Viterbi state differs from the individually most probable state.
      </figcaption>
    </figure>
  );
}
