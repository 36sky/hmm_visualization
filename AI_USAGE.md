# AI usage disclosure

AI coding assistance was used during development of this project. In particular, Claude Sonnet 5.5 helped create the initial SPEC.md through a grilling session, and Claude Sonnet 5.5 and GitHub CoPilot helped adapt the original project specification into an RShiny app and then to the React/TypeScript implementation, review and debug TypeScript and HMM code, refine the GitHub Pages deployment workflow, and improve the parameter-table layout and project documentation.

The app's patient trajectories and screening observations are generated synthetically from the stated hypothetical model; no real patient data were supplied or used. AI assistance did not establish that the model is clinically valid, and the app makes no clinical claims.

Correctness work included running the Vitest suite and production build. The brute-force tests independently enumerate all hidden-state paths for small randomized models and compare Viterbi, forward-likelihood, and posterior results with direct calculations. The app was also reviewed in a browser, including the responsive parameter editor. These checks support implementation correctness for the tested cases; they do not prove that every behavior is bug-free or that the assumptions represent real disease.

The repository owner should review the final code, explanations, attribution, and this disclosure before submission and ensure that the description reflects their own review and contributions accurately.
