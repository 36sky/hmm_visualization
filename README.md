# HMM Visualizer for Colorectal Cancer Transition

An interactive, browser-based teaching app for hidden Markov models (HMMs), using a wholly synthetic colorectal-cancer screening example. It is intended for students learning probability and introductory statistics—not for clinical use.

- **Live app:** https://36sky.github.io/hmm_visualization/
- **Repository:** https://github.com/36sky/hmm_visualization
- **Technical specification:** [SPEC.md](https://github.com/36sky/hmm_visualization/blob/main/SPEC.md)
- **AI usage disclosure:** [AI_USAGE.md](AI_USAGE.md)
- **License:** [MIT](LICENSE)

## What it does

The app simulates a sequence of hidden disease states and imperfect binary screening results, then lets learners inspect how HMM inference works. It includes:

- A seeded synthetic-patient simulator and adjustable sequence length (1–30 steps).
- Editable screening observations, with results recalculated immediately.
- An editable, validated initial distribution, transition matrix, and emission matrix.
- Log-space Viterbi decoding, including the trellis, back-pointers, and a selectable worked calculation.
- The forward algorithm and observed-sequence likelihood.
- Forward-backward posterior probabilities, shown over time and compared with the Viterbi path.
- Layered explanations, with intuition, mathematical definitions, and live examples.
- A toggle to reveal or hide the simulated true state path.

Every probability and patient trajectory is hypothetical and generated for teaching. The app is not a diagnosis, clinical decision tool, or medical advice.

## Try the app

Open the [live app](https://36sky.github.io/hmm_visualization/) in a modern browser. No sign-in or local installation is required.

1. Start with the default seed (`42`) and length (`10`). The same seed and model reproduce the same synthetic patient.
2. Use **Reveal true hidden states** to compare the simulated states with the screening results and inferred path. The true path is available only because this is a simulation; clinicians do not observe it in real cases.
3. Click an observation marker or its time-step button to flip negative/positive. The Viterbi path, likelihood, and posterior display update from the edited observations.
4. Open **Model parameters π, A, B** to inspect or edit probabilities. Apply is enabled only when the distribution and every matrix row are valid. **Normalize rows** rescales the draft rows; **Restore defaults** restores the starting model.
5. Explore the Viterbi trellis and choose a time and state for the calculation table. Compare the Viterbi best path with the forward total likelihood and posterior probabilities.

## Statistical methods

The model has three hidden states—Normal, Adenoma, Cancer—and two observations—negative and positive. Its parameters are the initial distribution $\pi$, transition matrix $A$, and emission matrix $B$. The default transition model permits progression and self-transitions but no regression; the parameter editor can change that assumption.

Inference uses log probabilities, with $\log 0 = -\infty$:

- **Viterbi** uses a max recursion and back-pointers to find one most probable complete hidden-state path.
- **Forward** uses log-sum-exp to add the probability of every possible hidden path and compute the observation-sequence likelihood.
- **Forward-backward** combines forward and backward recursions to compute $P(z_t=i \mid x_{1:T})$ for each state at each time step. These marginal state probabilities can disagree with the globally best Viterbi path.

The simulator uses a deterministic Mulberry32 pseudo-random number generator implemented in TypeScript. This makes the same seed and parameters reproducible in the app; it is not intended for cryptographic use.

### References

- L. R. Rabiner (1989). “A Tutorial on Hidden Markov Models and Selected Applications in Speech Recognition.” *Proceedings of the IEEE*, 77(2), 257–286. [doi:10.1109/5.18626](https://doi.org/10.1109/5.18626).
- A. J. Viterbi (1967). “Error Bounds for Convolutional Codes and an Asymptotically Optimum Decoding Algorithm.” *IEEE Transactions on Information Theory*, 13(2), 260–269. [doi:10.1109/TIT.1967.1054010](https://doi.org/10.1109/TIT.1967.1054010).

## How correctness was checked

The Vitest suite includes brute-force enumeration for randomized small HMMs: for 150 trials with sequence lengths from 1 to 6, it enumerates all $3^T$ hidden paths and compares the Viterbi result, forward likelihood, and posterior marginals against direct calculations. Additional tests cover parameter validation, zero probabilities, impossible observation sequences, deterministic simulation, tie-breaking, $T=1$, and long sequences. The GitHub Actions workflow runs tests and a TypeScript/Vite production build before deploying.

These tests verify implementation behavior against mathematical calculations; they do not validate the hypothetical model as a representation of real disease or screening.

## Run locally

Requirements: Node.js 20 or newer and npm. From a fresh clone:

```sh
git clone https://github.com/36sky/hmm_visualization.git
cd hmm_visualization
npm ci
npm run dev
```

Open the local URL printed by Vite (typically `http://localhost:5173`). To run checks and create a production build:

```sh
npm test
npm run build
npm run preview
```

The production files are written to `dist/`. GitHub Pages deployment is automated by [`.github/workflows/deploy.yml`](.github/workflows/deploy.yml).

## Assumptions and limitations

- Time steps are abstract; they do not represent months or years.
- Screening probabilities are illustrative and are not calibrated to a real test.
- There is no treatment, recovery, age, sex, or risk-factor modeling.
- The Markov assumption says the next state depends only on the current state; observations are conditionally independent given their states.
- Transition probabilities are homogeneous over time.
- The progression-only description applies to the default transition matrix. Users can edit the matrix, including introducing transitions that violate it.
- Viterbi paths, likelihoods, and posteriors are model outputs—not clinical conclusions.

## Credits and repository notes

The React application and its tests are maintained in this repository. No external patient data are used; simulated observations are generated from the model. The project uses React, React DOM, TypeScript, Vite, and Vitest; exact dependency versions are recorded in [package.json](package.json) and [package-lock.json](package-lock.json). The repository also retains the prior R/Shiny export under `app.R` and `docs/`; the deployed application is built from the React/Vite root, and those legacy files are not part of the current React runtime. Third-party files bundled in the legacy export retain their own licenses and notices.

There is no separate benchmark or real-data report. The mathematical method, test approach, and limitations are summarized here and specified in [SPEC.md](https://github.com/36sky/hmm_visualization/blob/main/SPEC.md).
