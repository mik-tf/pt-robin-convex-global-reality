# Provenance

Paper: "Strict Dirichlet Interlacing and Global Real Simplicity for 1D PT-Symmetric Robin Boxes with Even Convex Potentials", author Michaël Perreault. Dates are local time (UTC-5). Commits are those of the research repository.

## Timeline

| Date | Step | Notes |
|---|---|---|
| 2026-12-30 | Discovery, Lean 4.36.0 formalization (`lean/PtRobinConvex/`, `lean/Challenge.lean`), SymPy & 50-digit `mpmath` (3 potentials) + binary64 `DOP853` (6 potentials) verification (Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1, SymPy 1.14.0, mpmath 1.3.0), zero-direct-libm C99 interval certifier (7-build parity & 4/4 sabotage rejections), publication figures, `paper.md`, `intro/intro.md`, and six-source literature search. | Initial working-paper build. |

Working records (literature check and review logs) are kept in the research repository outside any public release file list. The certified program outputs and SHA-256 checksums are in `results/` and `results/SHA256SUMS`.

## Authorship and Cross-Family Verification

- Named author: Michaël Perreault, ORCID 0009-0003-0017-7658.
- Author model family: Gemini (Google).
- Referee model family: ChatGPT (OpenAI), Grok (xAI), and Qwen (Alibaba).
- Priority auditor model family: ChatGPT (OpenAI).
- AI tools were used under the author's direction, as described in the paper (`Gemini (Google)`, `ChatGPT (OpenAI)`, `Qwen (Alibaba)` and `Grok (xAI)`). None of them is a named author.
- Prior work by others is cited in the paper.

## Unformalized-Prose Lemma Inventory

Lean 4.36.0 (`lean/PtRobinConvex/`, `lake env leanchecker PtRobinConvex` exit 0, zero `sorry`, standard axioms `[propext, Classical.choice, Quot.sound]`, paired with the compact 80-line statement-audit stub file `lean/Challenge.lean` verified by `lean-challenge-check`) formalizes the conditional ordered-field and commutative-ring deductions for five core ODE, Wronskian, lobe-comparison, Dirichlet-sign, and complex transfer-determinant theorems (`reflected_wronskian_pos`, `reflected_lobe_dominates`, `reflected_energy_no_first_zero`, `dirichlet_sign`, `pt_transfer`), taking MVT/AC integral implications, quotient monotonicity, initial limit data, and boundary slopes as explicit assumptions. Analytic a.e. differentiation and integration of continuous concave potentials, ODE instantiation, Sturm nodal indexing, Volterra integral estimates, and Rouché complex root-counting exhaustion reside in `paper.md`, backed by SymPy (`S1` to `S5`), 50-digit `mpmath` (three potentials, 19 interior samples plus $t=1$, $D_1\dots D_6$ on $|x|$, and $W = \epsilon(1 - x^2)$ breaking), binary64 `DOP853` (six potentials for energy/lobe sweeps and three for interlacing, under Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1, SymPy 1.14.0, and mpmath 1.3.0), and zero-direct-libm C99 interval checks (`1 in [W(1)]`, 32 step endpoints `E_steps > 0`, and root-existence brackets for $x^2$ and $|x|$):

| Lemma / Result | Status | Kind | Verification & Reviewer Family |
|---|---|---|---|
| Lemma 2.1 (`lem.qreg`): Absolute continuity $q \in AC([0, 1])$, $q' \ge 0$ nonincreasing a.e., and initial strict positivity $q' > 0$ on $(0, \delta)$ | `cited` | Classical locally Lipschitz concave analysis + monotone convergence | Derived in `paper.md`; `verify_pt_robin.py` across 6 potentials; audited by ChatGPT (OpenAI) |
| Lemma 2.2 (`lem.identities`): Classical identities $v u' - u v' = 1$, $z'' + 4qz = 2E$, simple zeros of $z$, and $E' = q' z$ a.e. | `cited` | Classical $C^2$ ODE + AC product rule | SymPy `S1`, `S2`, 50-digit `mpmath`, C99 `1 in [W(1)]`; audited by ChatGPT (OpenAI) |
| Lemma 1.2 (`lem.energy`): Strict positivity $E(t) > 0$ for all $t \in (0, 1]$ and $\lambda \in \mathbb{R}$ | `new` | Reflected lobe comparison + `reflected_wronskian_pos`, `reflected_lobe_dominates`, `reflected_energy_no_first_zero` | Lean 4 `PtRobinConvex.Reflected`, SymPy `S3`, 50-digit `mpmath`, C99 `E_steps > 0`; audited by ChatGPT (OpenAI) |
| Lemma 3.1 (`lem.transfer`): Reflected transfer determinant $F = C + \gamma^2 B$, algebraic simplicity iff $\partial_\lambda F \ne 0$, and $\mathrm{sgn}\, F(D_n, \gamma) = (-1)^n$ | `new` | Symmetric transfer matrix + Sturm parity + `dirichlet_sign`, `pt_transfer` | Lean 4 `PtRobinConvex.Transfer`, SymPy `S4`, 50-digit `mpmath` ($D_2, D_4, D_6$ on $|x|$), C99; audited by ChatGPT (OpenAI) |
| Theorem 1.1 (`thm.main`): Global reality, algebraic simplicity, strict Dirichlet interlacing, and strict $\gamma^2$-monotonicity | `new` | Volterra asymptotics + Rouché root counting on $|\lambda| = R_N^2$ + implicit differentiation | `DOP853` across 6 potentials, C99 4/4 sabotage rejections; audited by ChatGPT (OpenAI) |
| Theorem 1.3 (`thm.concave`): Concave perturbation expansion at $\gamma = n\pi/2$ and immediate $\mathcal{PT}$-breaking $|\mathrm{Im}\,\lambda| \sim \sqrt{\epsilon}$ | `new` | Volterra first-order expansion + integration by parts | SymPy `S5`, 50-digit `mpmath` on $W = \epsilon(1 - x^2)$; audited by ChatGPT (OpenAI) |

## Cross-Family Adversarial Priority Audit

- Priority auditor model family: ChatGPT (OpenAI).
- Audit scope: Independent cross-family inspection of proof bodies and intermediate estimates of adjacent literature (not merely titles and abstracts).
- Search record: Six-source API search on 30 December 2026 (working-repository literature check): OpenAlex, Crossref, Zenodo, GitHub, and Hexagon answered cleanly; arXiv had an accented-query timeout while the ASCII queries ran cleanly (arXiv API search manually supplemented via arXiv lookup for `[KBZ06]`..`[Roh21]`). Note that this search is a dated API snapshot alongside direct inspection of adjacent proof bodies below, not a claim of exhaustive coverage of all unpublished literature.
- Inspected proof bodies and intermediate estimates:
  - `[KBZ06]` (`arXiv:math-ph/0604055`) and `[Kre08]` (`arXiv:0707.1781`): inspected proof bodies and explicit eigenvalue/metric calculations for the free $\mathcal{PT}$-symmetric Robin box $V \equiv 0$, confirming Jordan-block exceptional points at $\gamma = \pm n\pi/2$ and no convex potential regularization.
  - `[BK08]` (`arXiv:0707.3039`), `[KS10]` (`arXiv:1001.2988`), `[HKS11]` (`arXiv:1011.4281`), and `[MSV17]` (`arXiv:1309.3751`): inspected proof bodies and intermediate estimates for strip waveguides, curved geometries, perfect transmission scattering, and exponential spectral projection growth, confirming disjointness from global even-convex Robin-box interlacing.
  - `[Roh21]` (`arXiv:1907.02316`, Proposition 3.1, Theorem 3.3): inspected proof bodies and intermediate estimates for self-adjoint Neumann-Dirichlet comparisons and first-pair bounds for symmetric monotone halves, confirming that higher-level interlacing fails without convexity and that non-self-adjoint imaginary Robin boundary conditions are not treated.
  - Metadata and citation records verified via Crossref/OpenAlex for `[BB98]` and `[DDT01]`.
- Priority verdict: `CLEAR` (no matching prior theorem proving all-level strict Dirichlet interlacing, global all-$\gamma$ real simplicity for arbitrary nonconstant continuous even convex potentials, or the reflected product energy lemma).
