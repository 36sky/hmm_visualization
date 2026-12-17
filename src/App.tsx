import { useMemo, useState, type ReactNode } from 'react';
import { DEFAULT_HMM, STATE_NAMES, type HMM } from './hmm/model';
import { forward, posterior, safeLog, simulatePatient, viterbi, type ViterbiResult } from './hmm/algorithms';
import { PosteriorChart, Timeline, Trellis } from './Charts';
import { ParamEditor } from './ParamEditor';
import { fmt, fmtSci, pct } from './format';

const REPO_URL = 'https://github.com/36sky/hmm_visualization';
const LETTER = ['N', 'A', 'C'];
const sign = (o: number) => (o ? '+' : '−');

// ------------------------------------------------------------------ helpers
function Eq({ children }: { children: ReactNode }) {
  return <div className="eq">{children}</div>;
}

/** Three-layer explanation (SPEC 4.3): intuition, formal definition, live worked example. */
function Layered({ title, intuition, formal, worked }: { title?: string; intuition: ReactNode; formal: ReactNode; worked: ReactNode }) {
  const [tab, setTab] = useState(0);
  const names = ['Intuition', 'Formal definition', 'Worked example (live)'];
  const body = [intuition, formal, worked][tab];
  return (
    <div className="layered">
      {title && <h4>{title}</h4>}
      <div className="tabs" role="tablist">
        {names.map((n, i) => (
          <button key={n} role="tab" aria-selected={tab === i} className={tab === i ? 'tab active' : 'tab'} onClick={() => setTab(i)}>{n}</button>
        ))}
      </div>
      <div className="tabbody" role="tabpanel">{body}</div>
    </div>
  );
}

function Section({ id, title, children }: { id: string; title: string; children: ReactNode }) {
  return (
    <section id={id} className="card">
      <h2>{title}</h2>
      {children}
    </section>
  );
}

function ViterbiCalc({ vit, model, obs, t, j }: { vit: ViterbiResult; model: HMM; obs: number[]; t: number; j: number }) {
  const lB = safeLog(model.B[j][obs[t - 1]]);
  const emit = `log B(${sign(obs[t - 1])} | ${STATE_NAMES[j]}) = ${fmt(lB)}`;
  if (t === 1) {
    const lp = safeLog(model.pi[j]);
    return (
      <>
        <table className="tbl">
          <thead><tr><th>Term</th><th>Value</th></tr></thead>
          <tbody>
            <tr><td>log π<sub>{STATE_NAMES[j]}</sub></td><td>{fmt(lp)}</td></tr>
            <tr><td>{emit}</td><td>{fmt(lB)}</td></tr>
          </tbody>
        </table>
        <p className="calc-sum"><b>δ(1, {STATE_NAMES[j]}) = {fmt(lp)} + {fmt(lB)} = {fmt(vit.delta[0][j])}</b></p>
      </>
    );
  }
  const prev = vit.delta[t - 2];
  const rows = [0, 1, 2].map((i) => {
    const la = safeLog(model.A[i][j]);
    return { i, prev: prev[i], la, sum: prev[i] + la };
  });
  const winner = vit.psi[t - 1][j];
  const best = rows[winner as number].sum;
  return (
    <>
      <table className="tbl">
        <thead><tr><th>Previous state</th><th>δ(t−1, i)</th><th>log A<sub>ij</sub></th><th>Sum</th><th></th></tr></thead>
        <tbody>
          {rows.map((r) => (
            <tr key={r.i} className={r.i === winner && Number.isFinite(r.sum) ? 'win' : ''}>
              <td>{STATE_NAMES[r.i]}</td><td>{fmt(r.prev, 2)}</td><td>{fmt(r.la, 2)}</td><td>{fmt(r.sum, 2)}</td>
              <td>{r.i === winner && Number.isFinite(r.sum) ? '◀ max' : ''}</td>
            </tr>
          ))}
        </tbody>
      </table>
      <p className="calc-sum">
        <b>δ({t}, {STATE_NAMES[j]}) = {fmt(best, 2)} + ({fmt(lB, 2)}) = {fmt(vit.delta[t - 1][j], 2)}</b>
        {!Number.isFinite(best) && <> (this state cannot be reached at this step)</>}
      </p>
    </>
  );
}

// ---------------------------------------------------------------------- app
export default function App() {
  const [seedText, setSeedText] = useState('42');
  const [T, setT] = useState(10);
  const [model, setModel] = useState<HMM>(DEFAULT_HMM);
  const [reveal, setReveal] = useState(true);
  const [calcT, setCalcT] = useState(4);
  const [calcJ, setCalcJ] = useState(1);
  const [edit, setEdit] = useState<{ key: string; obs: number[] } | null>(null);

  // Any number is a valid seed (the old R app crashed for seeds >= 2^31).
  const seedParsed = seedText.trim() === '' ? NaN : Number(seedText);
  const seedOk = Number.isFinite(seedParsed);
  const seed = seedOk ? Math.trunc(seedParsed) : 42;

  const simKey = `${seed}|${T}|${JSON.stringify(model)}`;
  const sim = useMemo(() => simulatePatient(T, seed, model), [T, seed, model]);
  const obs = edit && edit.key === simKey ? edit.obs : sim.obs;
  const edited = obs.some((v, i) => v !== sim.obs[i]);
  const toggle = (t: number) => {
    const next = [...obs];
    next[t] = 1 - next[t];
    setEdit({ key: simKey, obs: next });
  };

  const vit = useMemo(() => viterbi(obs, model), [obs, model]);
  const fwd = useMemo(() => forward(obs, model), [obs, model]);
  const post = useMemo(() => posterior(obs, model, fwd), [obs, model, fwd]);

  const states = sim.states;
  const tSel = Math.min(Math.max(calcT, 1), T);
  const impossible = vit.path === null;
  const exS = reveal ? states[0] : 0;

  const resetAll = () => {
    setSeedText('42'); setT(10); setModel(DEFAULT_HMM); setReveal(true); setCalcT(4); setCalcJ(1); setEdit(null);
  };

  const disagreements = post.argmax && vit.path ? vit.path.map((s, t) => (s !== post.argmax![t] ? t : -1)).filter((t) => t >= 0) : [];
  const share = Number.isFinite(fwd.logLik) && Number.isFinite(vit.logProb) ? Math.exp(vit.logProb - fwd.logLik) : null;
  const p1pos = model.pi.reduce((s, p, i) => s + p * model.B[i][1], 0);
  const firstChange = states.findIndex((s, t) => t > 0 && s !== states[t - 1]);

  return (
    <div className="layout">
      {/* ------------------------------------------------------------ sidebar */}
      <aside className="sidebar">
        <h3>Simulation controls</h3>
        <label className="field">Random seed
          <input type="number" value={seedText} onChange={(e) => setSeedText(e.target.value)} aria-describedby="seedhint" />
        </label>
        <p id="seedhint" className={seedOk ? 'small muted' : 'small bad'}>
          {seedOk ? 'Any whole number works. The same seed always gives the same patient.' : 'Enter a number. Using seed 42 until then.'}
        </p>
        <label className="field">Sequence length T: <b>{T}</b>
          <input type="range" min={1} max={30} value={T} onChange={(e) => setT(Number(e.target.value))} />
        </label>
        <button className="btn primary wide" onClick={() => setSeedText(String(Math.floor(Math.random() * 1e9)))}>Simulate new patient</button>
        <button className="btn wide" disabled={!edited} onClick={() => setEdit(null)}>Undo observation edits</button>
        <button className="btn wide" onClick={resetAll}>Reset to defaults</button>
        <label className="check">
          <input type="checkbox" checked={reveal} onChange={(e) => setReveal(e.target.checked)} /> Reveal true hidden states
        </label>
        <p className="small muted">Teaching toggle: real clinicians never see the true hidden state.</p>
        <nav className="jump">
          <h4>Jump to</h4>
          <a href="#sec-overview">1. Model overview</a>
          <a href="#sec-timeline">2. Timeline and observations</a>
          <a href="#sec-viterbi">3. Viterbi algorithm</a>
          <a href="#sec-forward">4. Forward algorithm</a>
          <a href="#sec-posterior">5. Posterior decoding</a>
          <a href="#sec-compare">6. Viterbi vs. forward</a>
          <a href="#sec-assumptions">7. Assumptions and limitations</a>
        </nav>
      </aside>

      <main className="main">
        <header>
          <h1>HMM Visualizer for Colorectal Cancer Transition</h1>
          <p className="lead">An Interactive Hidden Markov Model for Simulated Colorectal Cancer Screening and Disease Progression</p>
          <div className="alert alert-warn"><b>Educational tool only.</b> All data are synthetic and all probabilities are hypothetical. Nothing in this app is a clinical conclusion, diagnosis, or medical advice.</div>
        </header>

        {/* ------------------------------------------------------- 1 overview */}
        <Section id="sec-overview" title="1. Model overview">
          <div className="diagram" aria-label="State diagram">
            <span className="node" style={{ borderColor: '#009E73' }}>Normal</span>
            <span className="arrow">—({model.A[0][1]})→</span>
            <span className="node" style={{ borderColor: '#E69F00' }}>Adenoma</span>
            <span className="arrow">—({model.A[1][2]})→</span>
            <span className="node" style={{ borderColor: '#D55E00' }}>Cancer</span>
            <div className="small muted full">
              Direct Normal → Cancer: {model.A[0][2]} &nbsp;|&nbsp; Self-loops: Normal {model.A[0][0]}, Adenoma {model.A[1][1]}, Cancer {model.A[2][2]} (absorbing when 1)
            </div>
          </div>
          <details className="params-box">
            <summary>Model parameters π, A, B (editable)</summary>
            <ParamEditor key={JSON.stringify(model)} model={model} onApply={setModel} />
          </details>

          <Layered
            title="Hidden states vs. observed results, and why we need inference"
            intuition={<p>A patient's true state (Normal, Adenoma, or Cancer) is <b>hidden</b>. All a clinician sees is a screening result, positive or negative, at each visit. Tests are imperfect: healthy people sometimes test positive and people with disease sometimes test negative. So a single result is not proof. We need a model that combines the whole pattern of results over time to infer what is most likely happening underneath.</p>}
            formal={<><p>Let z<sub>t</sub> ∈ {'{0, 1, 2}'} be the hidden state and x<sub>t</sub> ∈ {'{0, 1}'} the screening result at step t, with θ = (π, A, B).</p>
              <Eq>π<sub>i</sub> = P(z₁ = i)    A<sub>ij</sub> = P(z<sub>t+1</sub> = j | z<sub>t</sub> = i)    B<sub>j</sub>(x) = P(x<sub>t</sub> = x | z<sub>t</sub> = j)</Eq>
              <Eq>P(z₁:<sub>T</sub>, x₁:<sub>T</sub>) = π<sub>z₁</sub> B<sub>z₁</sub>(x₁) ∏<sub>t=2..T</sub> A<sub>z(t−1) z(t)</sub> B<sub>z(t)</sub>(x<sub>t</sub>)</Eq></>}
            worked={<><p>Screening results for this patient: <b>{obs.map(sign).join(' ')}</b> ({obs.filter((o) => o).length} positive out of {T}).</p>
              <p>True hidden states: <b>{reveal ? states.map((s) => LETTER[s]).join(' ') : 'hidden (turn on "Reveal true hidden states")'}</b>.</p>
              <p>Before any data, P(x₁ = +) = Σ<sub>i</sub> π<sub>i</sub> B<sub>i</sub>(+) = {fmt(p1pos, 4)}. A positive first result is therefore {p1pos < 0.5 ? 'less' : 'more'} likely than not under this model, yet it can come from any of the three states.</p></>}
          />
          <Layered
            title="Transition probabilities"
            intuition={<p>Transitions describe how the disease can move from one step to the next. In the default model a person can stay put, move one stage forward, or (rarely) jump from Normal straight to Cancer. They never move backward, and Cancer is absorbing: once there, always there.</p>}
            formal={<Eq>A<sub>ij</sub> = P(z<sub>t+1</sub> = j | z<sub>t</sub> = i),    each row sums to 1</Eq>}
            worked={<p>{reveal ? 'This patient starts in' : 'Example starting from'} <b>{STATE_NAMES[exS]}</b>. Next step: stay with probability {model.A[exS][exS]}; move to Adenoma with probability {model.A[exS][1]}; move to Cancer with probability {model.A[exS][2]}.
              {reveal && (firstChange >= 0 ? <> The first real change in this patient is {STATE_NAMES[states[firstChange - 1]]} → {STATE_NAMES[states[firstChange]]} at step {firstChange + 1}, which had probability A = {model.A[states[firstChange - 1]][states[firstChange]]}.</> : <> This patient never changes state within {T} steps.</>)}</p>}
          />
          <Layered
            title="Emission probabilities"
            intuition={<p>Emissions describe what the test tends to show in each true state. Imperfect tests mean every state can produce either result, just with different odds.</p>}
            formal={<Eq>B<sub>j</sub>(x) = P(x<sub>t</sub> = x | z<sub>t</sub> = j),    each row sums to 1</Eq>}
            worked={<p>In {STATE_NAMES[exS]}, P(positive) = {model.B[exS][1]} and P(negative) = {model.B[exS][0]}. The first screening result for this patient was <b>{sign(obs[0])}</b>, which has probability B = {model.B[exS][obs[0]]} in that state.</p>}
          />
        </Section>

        {/* ------------------------------------------------------- 2 timeline */}
        <Section id="sec-timeline" title="2. Synthetic patient timeline and editable observations">
          <p className="small muted">The timeline always shows the simulated patient's screening results (squares) and, when revealed, the true hidden states (circles). The Viterbi inferred path is overlaid as blue crosses.</p>
          <Timeline obs={obs} states={states} path={vit.path} reveal={reveal} onToggle={toggle} />
          <h4>Edit observations</h4>
          <p className="small muted">Click a time step to flip it between negative (−) and positive (+). Every result below updates.{edited && <b> You have edited this patient's results.</b>}</p>
          <div className="obs-row">
            {obs.map((o, t) => (
              <button key={t} className={o ? 'obs pos' : 'obs'} onClick={() => toggle(t)} aria-label={`Time step ${t + 1}: ${o ? 'positive' : 'negative'}. Press to flip.`}>
                <span className="small">t{t + 1}</span><b>{sign(o)}</b>
              </button>
            ))}
          </div>
        </Section>

        {/* -------------------------------------------------------- 3 viterbi */}
        <Section id="sec-viterbi" title="3. Viterbi algorithm: most likely hidden path">
          {impossible && <div className="alert alert-danger" role="alert">No hidden-state path can produce this sequence under the current model.</div>}
          <div className="two-col">
            <div>
              <h4>Viterbi trellis (δ values and winning back-pointers)</h4>
              <Trellis delta={vit.delta} psi={vit.psi} path={vit.path} sel={{ t: tSel - 1, j: calcJ }} />
            </div>
            <div>
              <h4>Step-by-step calculation</h4>
              <div className="selects">
                <label className="field">Time step t
                  <select value={tSel} onChange={(e) => setCalcT(Number(e.target.value))}>
                    {Array.from({ length: T }, (_, i) => <option key={i} value={i + 1}>{i + 1}</option>)}
                  </select>
                </label>
                <label className="field">State j
                  <select value={calcJ} onChange={(e) => setCalcJ(Number(e.target.value))}>
                    {STATE_NAMES.map((n, i) => <option key={n} value={i}>{n}</option>)}
                  </select>
                </label>
              </div>
              <ViterbiCalc vit={vit} model={model} obs={obs} t={tSel} j={calcJ} />
            </div>
          </div>
          <Layered
            intuition={<p>Viterbi finds the single most probable sequence of hidden states that could have produced the screening results. Rather than checking all 3<sup>T</sup> possible paths, it moves through time keeping only the best way to arrive at each state, then walks backward from the end to recover the winning path.</p>}
            formal={<><p>All computation is in log space (log 0 = −∞) so long sequences do not underflow.</p>
              <Eq>δ₁(j) = log π<sub>j</sub> + log B<sub>j</sub>(x₁)</Eq>
              <Eq>δ<sub>t</sub>(j) = max<sub>i</sub> [ δ<sub>t−1</sub>(i) + log A<sub>ij</sub> ] + log B<sub>j</sub>(x<sub>t</sub>)</Eq>
              <Eq>ψ<sub>t</sub>(j) = argmax<sub>i</sub> [ δ<sub>t−1</sub>(i) + log A<sub>ij</sub> ]</Eq>
              <p>Backtrack from ẑ<sub>T</sub> = argmax<sub>j</sub> δ<sub>T</sub>(j) using ẑ<sub>t</sub> = ψ<sub>t+1</sub>(ẑ<sub>t+1</sub>). Ties go to the lowest state index.</p></>}
            worked={impossible ? <p>No valid path exists for the current observations.</p> : <>
              <p>Observations: <b>{obs.map(sign).join(' ')}</b></p>
              <p>Initialization (t = 1): δ(1, Normal) = {fmt(vit.delta[0][0])}, δ(1, Adenoma) = {fmt(vit.delta[0][1])}, δ(1, Cancer) = {fmt(vit.delta[0][2])}</p>
              <p>Winning path: <b>{vit.path!.map((s) => STATE_NAMES[s]).join(' → ')}</b></p>
              <p>Best joint log-probability log P(path, x) = <b>{fmt(vit.logProb, 4)}</b></p></>}
          />
        </Section>

        {/* ------------------------------------------------------- 4 forward */}
        <Section id="sec-forward" title="4. Forward algorithm: sequence likelihood">
          <div className="metrics">
            <div className="metric"><span className="small">Log-likelihood log P(x)</span><b>{fmt(fwd.logLik, 4)}</b></div>
            <div className="metric"><span className="small">Likelihood P(x)</span><b>{fmtSci(fwd.lik)}</b></div>
          </div>
          <h4>Forward log α values (first 3 time steps)</h4>
          <table className="tbl">
            <thead><tr><th>Time step</th>{STATE_NAMES.map((n) => <th key={n}>{n}</th>)}</tr></thead>
            <tbody>{fwd.logAlpha.slice(0, 3).map((row, t) => (
              <tr key={t}><td>t = {t + 1}</td>{row.map((v, j) => <td key={j}>{fmt(v)}</td>)}</tr>
            ))}</tbody>
          </table>
          <Layered
            intuition={<p>The forward algorithm answers: how plausible is this exact sequence of screening results under the model, adding up every hidden trajectory that could have produced it? A low likelihood means these results would be surprising under the model.</p>}
            formal={<><Eq>log α₁(j) = log π<sub>j</sub> + log B<sub>j</sub>(x₁)</Eq>
              <Eq>log α<sub>t</sub>(j) = log B<sub>j</sub>(x<sub>t</sub>) + logsumexp<sub>i</sub> [ log α<sub>t−1</sub>(i) + log A<sub>ij</sub> ]</Eq>
              <Eq>log P(x₁:<sub>T</sub>) = logsumexp<sub>j</sub> log α<sub>T</sub>(j)</Eq></>}
            worked={<>
              <p><b>t = 1 (x₁ = {sign(obs[0])}):</b> log α₁ = ({fwd.logAlpha[0].map((v) => fmt(v)).join(', ')})</p>
              {T >= 2 && <p><b>t = 2 (x₂ = {sign(obs[1])}):</b> log α₂ = ({fwd.logAlpha[1].map((v) => fmt(v)).join(', ')})</p>}
              <p><b>Total:</b> logsumexp(log α<sub>{T}</sub>) = {fmt(fwd.logLik, 4)}, so P(x) = {fmtSci(fwd.lik)}</p></>}
          />
        </Section>

        {/* ------------------------------------------------------ 5 posterior */}
        <Section id="sec-posterior" title="5. Posterior decoding: how sure are we about each time step?">
          {post.gamma && post.argmax ? (
            <>
              <PosteriorChart gamma={post.gamma} argmax={post.argmax} path={vit.path} />
              <p>
                {disagreements.length === 0
                  ? 'For this sequence, the Viterbi state matches the most probable individual state at every time step.'
                  : `The Viterbi state differs from the most probable individual state at ${disagreements.length === 1 ? 'time step' : 'time steps'} ${disagreements.map((t) => t + 1).join(', ')}.`}
              </p>
            </>
          ) : <div className="alert alert-danger" role="alert">No hidden-state path can produce this sequence under the current model, so posterior probabilities are undefined.</div>}
          <Layered
            intuition={<p>Viterbi gives one best story for the whole sequence and says nothing about how confident it is. Posterior decoding instead asks, for each time step separately, how likely each state is given <i>all</i> of the screening results, past and future. Tall single-colour bars mean high confidence; mixed bars show real uncertainty. The two methods can disagree because Viterbi picks the best <i>path</i> jointly while the posterior picks the best state at <i>each time point</i> separately.</p>}
            formal={<><Eq>log β<sub>T</sub>(i) = 0</Eq>
              <Eq>log β<sub>t</sub>(i) = logsumexp<sub>j</sub> [ log A<sub>ij</sub> + log B<sub>j</sub>(x<sub>t+1</sub>) + log β<sub>t+1</sub>(j) ]</Eq>
              <Eq>γ<sub>t</sub>(i) = P(z<sub>t</sub> = i | x₁:<sub>T</sub>) = α<sub>t</sub>(i) β<sub>t</sub>(i) / P(x₁:<sub>T</sub>)</Eq></>}
            worked={post.gamma ? <>
              <p>At t = 1: P(Normal) = {pct(post.gamma[0][0])}, P(Adenoma) = {pct(post.gamma[0][1])}, P(Cancer) = {pct(post.gamma[0][2])}.</p>
              <p>At t = {T}: P(Normal) = {pct(post.gamma[T - 1][0])}, P(Adenoma) = {pct(post.gamma[T - 1][1])}, P(Cancer) = {pct(post.gamma[T - 1][2])}.</p>
              <p>Each time step's three probabilities sum to 100%.</p></> : <p>Not defined for an impossible sequence.</p>}
          />
        </Section>

        {/* ------------------------------------------------------- 6 compare */}
        <Section id="sec-compare" title="6. Viterbi vs. forward algorithm">
          <div className="two-col">
            <div className="panel"><h4>Viterbi: best single path</h4><p>Takes the <b>max</b> at each step to find the one most likely hidden trajectory. Its log-probability is the joint probability of that path and the observations.</p></div>
            <div className="panel"><h4>Forward: total probability over all paths</h4><p>Takes the <b>sum</b> (logsumexp) at each step, pooling probability over every possible trajectory. It is always at least as large as the Viterbi path probability.</p></div>
          </div>
          <p className="live">
            For this patient: log P(best path, x) = <b>{fmt(vit.logProb, 3)}</b> and log P(x) = <b>{fmt(fwd.logLik, 3)}</b>.
            {share !== null && <> The single best path accounts for about <b>{pct(share)}</b> of the total probability of these results; the rest is spread over other paths.</>}
          </p>
        </Section>

        {/* ---------------------------------------------------- 7 assumptions */}
        <Section id="sec-assumptions" title="7. Model assumptions and limitations">
          <ul className="plain">
            <li><b>Progression-only:</b> with the default parameters the model allows only Normal → Adenoma → Cancer, with no regression or recovery. (Editing A can change this.)</li>
            <li><b>No treatment:</b> polypectomy, surgery and other interventions are not modeled.</li>
            <li><b>Abstract time steps:</b> t = 1, 2, … are not months or years.</li>
            <li><b>Hypothetical probabilities:</b> every default value is illustrative, not calibrated to any real screening test.</li>
            <li><b>Markov and conditional independence:</b> the next state depends only on the current state, and each result depends only on the current hidden state.</li>
            <li><b>Homogeneous transitions:</b> the same A applies at every step; age, sex and risk factors are not included.</li>
            <li><b>Not clinical conclusions:</b> Viterbi paths, likelihoods and posteriors are outputs of a toy model, not diagnoses or medical advice.</li>
          </ul>
        </Section>

        <footer className="footer">
          <a href={REPO_URL} target="_blank" rel="noreferrer">GitHub repository</a> · AI usage is described in AI_USAGE.md · Educational use only · Synthetic data
        </footer>
      </main>
    </div>
  );
}
