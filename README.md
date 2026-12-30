# Strict Dirichlet Interlacing and Global Real Simplicity for 1D PT-Symmetric Robin Boxes with Even Convex Potentials

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-30.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25798715.svg)](https://doi.org/10.5281/zenodo.25798715)

For the 1D PT-symmetric Robin Schrodinger operator $-u'' + V(x)u = \lambda u$ on $[-1, 1]$ with $u'(\pm 1) = i\gamma u(\pm 1)$ ($\gamma \in \mathbb{R}$) and any continuous nonconstant even convex real potential $V$, we prove that every eigenvalue is strictly real and algebraically simple for all $\gamma \in \mathbb{R}$, strictly interlacing the Dirichlet spectrum $\lambda_1(\gamma) < D_1 < \lambda_2(\gamma) < D_2 < \cdots$, and strictly increasing in $\gamma^2$, including at resonant zero-Fourier-coefficient modes such as $V(x) = |x|$ at even $n$. Conversely, any continuous nonconstant even concave perturbation $V = \epsilon W$ breaks PT symmetry immediately at $\gamma = \pi/2$ for sufficiently small $\epsilon > 0$ with leading imaginary splitting $|\mathrm{Im}\,\lambda| \sim \frac{\pi}{2}\sqrt{2\epsilon \int_0^1 W(x)\cos(\pi x)\,dx}$.

## Contents

- `pt-robin-convex-global-reality.pdf` and `paper.md`: the research paper.
- `intro/`: companion plain-language introduction (`intro.md`, `intro.pdf`, and `intro/figures/`).
- `figures/`: publication figures and `figures/make_figures.py`.
- `code/`: standalone zero-direct-libm C99 interval certifier (`code/iv_pt_robin.h`, `code/cert_pt_robin.c`, `code/replay_c99.py`) and SymPy, 50-digit `mpmath` (3 potentials, 19 interior samples plus `t = 1` via `k/20` at `lam = 15`, `D1..D6` on `|x|`, and `W = eps(1 - x^2)`), and binary64 `DOP853` (6 potentials for energy/lobe sweeps, 3 for interlacing) verifier (`code/verify_pt_robin.py`).
- `lean/`: standalone zero-sorry Lean 4.36.0 core formalization (`lean/PtRobinConvex/`) and compact statement audit file (`lean/Challenge.lean`, `lean/AxiomsCheck.lean`).
- `results/`: verified outputs and `results/SHA256SUMS`.
- `verify.sh`: end-to-end verification script.
- `PROVENANCE.md`: timeline, lemma inventory, and cross-family verification record.

## Verification

On x86-64 Linux with `gcc`, `objdump`, `readelf`, `ldd`, Python 3.12.3 (`numpy 2.5.5`, `scipy 1.18.1`, `sympy 1.14.0`, `mpmath 1.3.0`), and Lean 4.36.0:

```bash
bash verify.sh --fast
bash verify.sh
cd lean && lake build && lake env leanchecker PtRobinConvex && lake env lean AxiomsCheck.lean
```

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
