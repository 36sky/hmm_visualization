# SPEC.md — HMM Visualizer for Colorectal Cancer Transition

**Subtitle:** An Interactive Hidden Markov Model for Simulated Colorectal Cancer Screening and Disease Progression

**Audience for this file:** the project author and contributors implementing the app in small, tested increments.
**Human owner:** course project author.
**Implementation:** React/Vite single-page application. See Section 10 for local development and release workflow.

> **Educational tool only.** All data are synthetic and all probabilities are hypothetical. Nothing in this app is a clinical conclusion, diagnosis, or medical advice.

---

## 1. Goals and Scope

### 1.1 Purpose
Build a public, interactive web app that teaches **hidden Markov models (HMMs)** using a synthetic colorectal cancer screening scenario. A user sees a patient whose true disease state is hidden and whose only visible data are screening results. The app shows how HMM inference recovers information about the hidden states.

### 1.2 Target audience (decision Q22 = A)
Students who know basic probability and introductory statistics but are **new to HMMs**. Teach HMM concepts from first principles while keeping graduate-level statistical computing rigor.

### 1.3 In scope for the MVP
- Three hidden states, binary screening observations, abstract time steps.
- **Viterbi algorithm**: single most likely hidden-state path.
- **Forward algorithm**: likelihood of the whole observed sequence.
- Reproducible synthetic patient simulation (seeded).
- Editable observation sequence.
- Layered explanations (intuition, then equations, then worked numbers).
- A **Model Assumptions and Limitations** section (decision Q25 = A).
- Automated algorithm tests, README, AI_USAGE.md, and a public static-site deployment.

### 1.4 Explicitly out of scope for the MVP
- Real patient data, treatment or regression states, user accounts, databases, and parameter learning (Baum-Welch).
- Saving experiments across sessions or server-side persistence.

---

## 2. Model Definition

### 2.1 Hidden states
| Index | State | Meaning |
|---|---|---|
| 0 | Normal | No relevant lesion |
| 1 | Adenoma | Precancerous polyp |
| 2 | Cancer | Colorectal cancer (absorbing) |

### 2.2 Observations
Binary screening result at each time step: `0 = negative`, `1 = positive`.

### 2.3 Parameters (default values; hypothetical)
> These defaults are implemented in `src/hmm/model.ts`. Keep the code and this table in sync.

Initial distribution:

$$\pi = (0.90,\ 0.08,\ 0.02)$$

Transition matrix $A$ (rows = from, columns = to; **progression-only**, so no backward transitions):

| From \ To | Normal | Adenoma | Cancer |
|---|---|---|---|
| Normal | 0.92 | 0.07 | 0.01 |
| Adenoma | 0.00 | 0.88 | 0.12 |
| Cancer | 0.00 | 0.00 | 1.00 |

Emission probabilities $B$:

| State | P(negative) | P(positive) |
|---|---|---|
| Normal | 0.95 | 0.05 |
| Adenoma | 0.65 | 0.35 |
| Cancer | 0.15 | 0.85 |

Default sequence length: $T = 10$ time steps (abstract, not tied to calendar time).

### 2.4 Notation
Hidden state at time $t$: $z_t \in \{0,1,2\}$. Observation: $x_t \in \{0,1\}$. Parameters $\theta = (\pi, A, B)$.

$$\pi_i = P(z_1 = i), \qquad A_{ij} = P(z_{t+1}=j \mid z_t=i), \qquad B_j(x) = P(x_t = x \mid z_t = j)$$

Joint probability of a path and observations:

$$P(z_{1:T}, x_{1:T}) = \pi_{z_1} B_{z_1}(x_1) \prod_{t=2}^{T} A_{z_{t-1} z_t} B_{z_t}(x_t)$$

---

## 3. Algorithms

All inference must run in **log space** to avoid underflow. Define $\log 0 = -\infty$; never emit NaN.

### 3.1 Viterbi (MVP)
Finds $\arg\max_{z_{1:T}} P(z_{1:T} \mid x_{1:T}, \theta)$.

$$\delta_1(j) = \log \pi_j + \log B_j(x_1)$$

$$\delta_t(j) = \max_i \left[ \delta_{t-1}(i) + \log A_{ij} \right] + \log B_j(x_t)$$

$$\psi_t(j) = \arg\max_i \left[ \delta_{t-1}(i) + \log A_{ij} \right]$$

Backtrack from $\hat z_T = \arg\max_j \delta_T(j)$ using $\hat z_{t} = \psi_{t+1}(\hat z_{t+1})$.

The function returns the path, the full $\delta$ matrix, the full $\psi$ matrix, and the best log-probability.

### 3.2 Forward algorithm (MVP)
Computes the sequence likelihood $P(x_{1:T} \mid \theta)$.

$$\log\alpha_1(j) = \log \pi_j + \log B_j(x_1)$$

$$\log\alpha_t(j) = \log B_j(x_t) + \operatorname{logsumexp}_i \left[ \log\alpha_{t-1}(i) + \log A_{ij} \right]$$

$$\log P(x_{1:T}) = \operatorname{logsumexp}_j \log\alpha_T(j)$$

Return the $\log\alpha$ matrix and the total log-likelihood, plus the likelihood on the natural scale for display (scientific notation when small).

### 3.3 Forward-backward (implemented)
Posterior state probabilities at each time point:

$$\gamma_t(i) = P(z_t = i \mid x_{1:T}, \theta) = \frac{\alpha_t(i)\,\beta_t(i)}{P(x_{1:T})}$$

with backward recursion

$$\log\beta_T(i) = 0, \qquad \log\beta_t(i) = \operatorname{logsumexp}_j \left[ \log A_{ij} + \log B_j(x_{t+1}) + \log\beta_{t+1}(j) \right]$$

The app must explain why these marginals measure **uncertainty about each individual state** and why the per-time argmax of $\gamma_t$ can differ from the Viterbi path (Viterbi maximizes the whole path jointly; marginals maximize each time point separately).

### 3.4 Edge cases (required behavior)
- **Impossible sequence** (likelihood is exactly 0, e.g., user-edited parameters make it unreachable): forward returns `-inf`; Viterbi returns `None` path with a clear UI message "No hidden-state path can produce this sequence under the current model." No crashes, no NaN.
- **Zero entries** in $\pi$, $A$, or $B$ are valid and handled through $-\infty$ log values.
- **Tie-breaking** in Viterbi `argmax`: choose the lowest state index; document this.
- **Validation:** $\pi$ sums to 1; each row of $A$ and $B$ sums to 1 (tolerance 1e-9); entries in $[0,1]$.
- **Sequence length** $T \ge 1$; $T=1$ must work.

---

## 4. Application Requirements (MVP)

**Stack:** TypeScript, React 18, Vite, and Vitest. The app is a client-side single-page application with no runtime server or Python dependency. Charts are rendered as accessible SVG components; styling is in CSS.

### 4.1 Page sections (top to bottom)
1. **Header:** title, subtitle, non-clinical disclaimer banner.
2. **Simulation controls:** random seed, sequence length (default 10), "Simulate new patient", "Undo observation edits", and "Reset to defaults" controls.
3. **Model overview:** state diagram plus the $\pi$, $A$, $B$ parameter editor. Parameter edits are validated before applying.
4. **Synthetic patient timeline:** responsive SVG chart of true hidden states and observed screening results over time.
5. **Editable observations:** a row of per-time-step controls (negative/positive) the user can toggle; all downstream results update.
6. **Viterbi section:** inferred path overlaid on the timeline, trellis visualization, selectable calculation table, layered explanation.
7. **Forward likelihood section:** log-likelihood, likelihood, forward values for up to the first three steps, live worked numerical example.
8. **Viterbi vs. forward comparison:** concise explanation of "best single path" versus "total probability over all paths".
9. **Posterior decoding section:** per-time-step posterior probabilities, marginal argmax comparison, and layered explanation.
10. **Model Assumptions and Limitations** (see 4.4).
11. **Footer:** link to GitHub repository, AI usage note.

### 4.2 Simulation
- Sample $z_1 \sim \pi$, then $z_t \sim A_{z_{t-1},\cdot}$, then $x_t \sim B_{z_t}$.
- Use a deterministic seeded pseudo-random generator implemented in TypeScript; same seed and parameters must give identical output across reloads in the supported browser runtime.
- The true hidden path is shown only in a clearly labeled "Reveal true states" view (toggle, default on for teaching; label that real clinicians never see it).

### 4.3 Layered explanations
Each concept (hidden vs. observed, transitions, emissions, Viterbi, forward algorithm, posterior decoding) uses three layers, presented in this order with accessible React tabs:
1. **Intuition** (plain language, no equations).
2. **Formal definition** (mathematical notation rendered accessibly in the React UI).
3. **Worked example** with numbers from the **currently displayed** synthetic patient, computed live (not hard-coded).

Required concepts: hidden states vs. observed screening results; why inference is needed; transition probabilities; emission probabilities; Viterbi; forward likelihood; posterior decoding; and how Viterbi differs from the forward algorithm.

### 4.4 Model Assumptions and Limitations section (required)
Must state, in plain language:
- The **default model** is progression-only: Normal to Adenoma to Cancer, with no regression or recovery. Users can change parameters in the editor, so this limitation applies to the defaults rather than every possible edited model.
- **Treatment** (polypectomy, surgery) is not modeled.
- Time steps are **abstract**, not months or years.
- Screening probabilities are **hypothetical**, not calibrated to any real test.
- Markov assumption (next state depends only on current state) and conditional independence of observations given states.
- Homogeneous transitions (same $A$ at every step); no age, sex, or risk factors.
- Viterbi paths and likelihoods are **model outputs, not clinical conclusions**.

## 4.5 Visualizations
- **Timeline:** responsive SVG with state rows, observed results, optional true-state reveal, and the inferred Viterbi path overlaid in a distinct style. Observation markers are keyboard-accessible controls.
- **Viterbi trellis:** 3 states (rows) by $T$ time steps (columns); nodes show $\delta$ values; edges show winning back-pointers; the optimal path is highlighted.
- **Posterior chart:** stacked per-time-step probabilities $\gamma_t(i)$, with Viterbi and marginal-argmax labels and disagreements highlighted.
- **Calculation table:** for a user-selected time step $t$ and state $j$, show each candidate $\delta_{t-1}(i) + \log A_{ij}$, the max, the emission term, and the result.
- Colors use a color-blind-safe palette; state names/letters and chart positions supplement color.

---

## 5. Page Design Mockups

These are structural wireframes for layout guidance, not pixel-exact designs.

### 5.1 Full page layout

```text
+----------------------------------------------------------------------------------+
| HMM Visualizer for Colorectal Cancer Transition                                  |
| An Interactive Hidden Markov Model for Simulated Colorectal Cancer Screening...  |
| [!] Synthetic data only. Not medical advice or a clinical conclusion.            |
+-------------------+--------------------------------------------------------------+
| CONTROLS          | 1. MODEL OVERVIEW                                            |
|                   |   (Normal) --0.07--> (Adenoma) --0.12--> (Cancer)            |
| Seed:  [ 42    ]  |     |  \__0.01_______________________________/  (absorbing)  |
| Length:[ 10 ] -+  |   pi / A / B parameter editor                                |
|                   +--------------------------------------------------------------+
| [Simulate patient]| 2. TIMELINE AND EDITABLE OBSERVATIONS                        |
| [Undo edits     ] |   True state :  N  N  N  A  A  A  A  C  C  C                 |
|                   |   Screening  :  -  -  -  -  +  -  +  +  +  +                 |
| [x] Reveal true   |   t          :  1  2  3  4  5  6  7  8  9  10                |
|     states        +--------------------------------------------------------------+
| Jump to:          |   t1 [-]  t2 [-]  t3 [-]  t4 [-]  t5 [+]  ...  t10 [+]       |
|  - Overview       +--------------------------------------------------------------+
|  - Timeline       | 3. VITERBI: MOST LIKELY HIDDEN PATH                          |
|  - Viterbi        |   [trellis plot]    [calculation table]                      |
|  - Forward        |   > Intuition   > Formal definition   > Worked example       |
|  - Assumptions    +--------------------------------------------------------------+
|                   | 4. FORWARD ALGORITHM: SEQUENCE LIKELIHOOD                    |
|                   |   log P(x) = -7.31      P(x) = 6.7e-4                        |
|                   |   > Intuition   > Formal definition   > Worked example       |
|                   +--------------------------------------------------------------+
|                   | 5. POSTERIOR DECODING (state probabilities at each step)      |
|                   +--------------------------------------------------------------+
|                   | 6. VITERBI vs FORWARD (side-by-side explanation)             |
|                   +--------------------------------------------------------------+
|                   | 7. MODEL ASSUMPTIONS AND LIMITATIONS                         |
+-------------------+--------------------------------------------------------------+
| Footer: GitHub repo | AI_USAGE.md | Educational use only                         |
+----------------------------------------------------------------------------------+
```

### 5.2 Timeline chart detail

```text
State
Cancer  |                              o  o  o        o = true state
Adenoma |              o  o  o  o                     x = Viterbi inferred
Normal  |  o  o  o  o                                 
        +--------------------------------------------
Screen  |  -  -  -  -  +  -  +  +  +  +             (+ positive / - negative)
        +--------------------------------------------
           1  2  3  4  5  6  7  8  9  10   time step

Legend: [o true hidden state] [x Viterbi path] [+/-] screening result
```

### 5.3 Viterbi trellis and calculation table

```text
          t=1       t=2       t=3       t=4    ...   t=T
Normal   (d=-3.0)--(d=-3.1)--(d=-3.2)--(d=-3.3)
              \         \
Adenoma  (d=-5.1)  (d=-4.9)--(d=-4.8)--(d=-4.7)      Highlighted edges =
                        \         \                   optimal back-pointers
Cancer   (d=-7.9)  (d=-7.6)  (d=-6.9)--(d=-6.0)

Select: time step t = [ 4 ]   state j = [ Adenoma ]

+---------------+--------------+--------+-------------+----------------+
| Previous state| d(t-1,i)     | log A  | Sum         | Winner         |
+---------------+--------------+--------+-------------+----------------+
| Normal        | -3.20        | -2.66  | -5.86       |                |
| Adenoma       | -4.80        | -0.13  | -4.93       |  <== max       |
| Cancer        | -inf         | -inf   | -inf        |                |
+---------------+--------------+--------+-------------+----------------+
 d(4, Adenoma) = max(...) + log B_Adenoma(x_4) = -4.93 + (-0.43) = -5.36
```

(Numbers in these sketches are illustrative; the real app computes them live.)

### 5.4 Data flow

```mermaid
flowchart LR
    P[Parameters pi, A, B] --> S[Simulate patient<br/>seeded RNG]
    S --> O[Observation sequence]
    E[User edits observations] --> O
    O --> V[Viterbi]
    O --> F[Forward algorithm]
    V --> VP[Inferred path<br/>trellis and table]
    F --> LL[Log-likelihood]
        VP --> UI[React application]
    LL --> UI
    S --> T[True hidden path] --> UI
        O --> FB[Forward-backward<br/>posteriors]
        FB --> UI
```

---

## 6. Repository Structure

```text
hmm_visualization/
├── index.html                  # Vite HTML entry point
├── package.json                # npm scripts and dependencies
├── package-lock.json           # reproducible npm dependency graph
├── tsconfig.json
├── vite.config.ts
├── src/
│   ├── main.tsx                # React bootstrap
│   ├── App.tsx                 # app state, controls, sections, explanations
│   ├── Charts.tsx              # accessible SVG timeline, trellis, posterior chart
│   ├── ParamEditor.tsx         # validated editable HMM parameters
│   ├── format.ts               # numeric display helpers
│   ├── styles.css
│   └── hmm/
│       ├── model.ts            # types, defaults, validation
│       ├── algorithms.ts       # seeded simulation and inference algorithms
│       └── algorithms.test.ts  # Vitest algorithm and edge-case tests
├── README.md
├── AI_USAGE.md
└── SPEC.md
```

Keep the HMM algorithms independent of React components so they remain unit-testable.

---

## 7. Testing Requirements

Use Vitest (`npm test`). Required automated tests:

1. **Brute-force validation (critical):** for small $T$ (1 to 6) enumerate all $3^T$ paths. Assert the Viterbi path and its log-probability match the brute-force argmax, and assert the forward log-likelihood equals the log of the summed joint probability over all paths (tolerance 1e-9). Run over many random valid parameter sets and observation sequences.
2. **Parameter validation:** rows sum to 1, rejects negatives, rejects wrong shapes.
3. **Zero-probability handling:** absorbing Cancer row, zero entries in $A$, no NaN anywhere in outputs.
4. **Impossible sequence:** forward gives `-inf`; Viterbi reports no valid path.
5. **Simulation reproducibility:** same seed gives identical states and observations; different seeds differ; progression-only constraint (no state decreases) holds.
6. **Edge cases:** $T=1$, all-negative sequence, all-positive sequence, long sequence ($T=500$) with no underflow.
7. **Tie-breaking** is deterministic.
8. **Posterior decoding:** each row of $\gamma_t$ sums to 1; $\gamma$ matches brute-force marginals; $\gamma_T$ is consistent with $\alpha_T / P(x)$.
9. **UI smoke test:** verify the React app mounts and key controls/sections render in a browser or component test.
10. **Production build:** `npm run build` completes without TypeScript errors.

---

## 8. MVP Acceptance Criteria

The MVP is done when **all** of the following are true:

- [ ] App runs locally with `npm run dev`, passes `npm test` and `npm run build`, and is deployed to a static web host.
- [ ] Public GitHub repository contains the code, SPEC.md, README.md, and AI_USAGE.md.
- [ ] Seeded simulation is reproducible; the user can generate a new patient and change sequence length from 1 to 30.
- [ ] User can edit observations and all results update.
- [ ] Viterbi path, trellis, and calculation table are displayed and correct.
- [ ] Forward log-likelihood and likelihood are displayed and correct.
- [ ] Per-time-step posterior probabilities and their comparison with the Viterbi path are displayed and correct.
- [ ] Layered explanations (intuition, formal, worked example) exist for every required concept, with worked numbers computed from the current patient.
- [ ] Assumptions and Limitations section is present and complete (Section 4.4).
- [ ] Non-clinical disclaimer is visible on the page.
- [ ] All Vitest tests pass locally; CI passes if configured.
- [ ] A React UI smoke test verifies the page mounts and key controls work.
- [ ] Brute-force validation passes.
- [ ] No NaN or crash for impossible sequences or zero-probability entries.
- [ ] Project title "HMM Visualizer for Colorectal Cancer Transition" appears in the app heading, README, and this spec.

---

## 9. Future Enhancements (after the current MVP is verified)

Priority order:
1. **Interactive forward walkthrough:** step through $\alpha_t$ one time step at a time.
2. **Experiment export:** download parameters, seed, observations, and results as JSON/CSV.
3. **UI automation:** add browser-level tests for observation editing, parameter validation, and reveal-state behavior.
4. **Deployment automation:** configure CI to test and publish the static Vite build.

---

## 10. Development and Release Workflow

1. Install the Node.js LTS release and run `npm ci` for a clean install from the lockfile (or `npm install` when intentionally updating dependencies).
2. Run `npm test` and `npm run build` before each release.
3. Review the app in a browser at the Vite development URL, including keyboard controls, small screens, impossible sequences, and edited model parameters.
4. Deploy the generated `dist/` directory to a static host. Configure Vite's `base` path if the host serves the app from a subpath.
5. Keep `SPEC.md`, README.md, and AI_USAGE.md aligned with the shipped implementation.

Implement in small increments and commit after each passing test group.

---

## 11. Documentation Deliverables

- **README.md:** project title and subtitle, what the app teaches, live demo link, screenshots, local setup and run commands, test commands, model description, limitations, disclaimer.
- **AI_USAGE.md:** honest account of which parts were AI-assisted (spec drafting, code generation, tests, explanations), how outputs were verified (brute-force tests, manual review), and what the author personally reviewed and changed.

---

## 12. Non-Functional Requirements

- Responsive enough for laptop screens; readable on tablet.
- Page loads and updates in under about 2 seconds at default settings.
- Pinned dependency versions in `package-lock.json`; use `npm ci` for clean installs in CI.
- TypeScript types and JSDoc comments on public algorithm functions; comments cite the equations in Section 3 where useful.
- Accessible: color-blind-safe palette, text labels in addition to color, alt text or captions for figures.
