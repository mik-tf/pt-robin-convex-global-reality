---
title: "Why Convex Wells Make PT-Symmetric Quantum Boxes Immune to Eigenvalue Collisions"
author: "Michaël Perreault"
description: "A plain-English introduction explaining why adding any continuous nonconstant even convex potential to a 1D PT-symmetric Robin box locks lambda_1 below D_1 and every higher branch lambda_n (n >= 2) strictly between consecutive Dirichlet barriers D_{n-1} and D_n for all boundary couplings."
date: "2026-12-30"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Real spectra in PT-symmetric Robin boxes"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Non-Hermitian quantum systems that balance parity and time reversal (PT symmetry) usually keep real energy levels only up to a critical boundary coupling, beyond which two real levels collide and split into complex conjugates. For a one-dimensional quantum particle in a box $[-1, 1]$ with imaginary Robin wall couplings $u'(\pm 1) = i\gamma u(\pm 1)$, the flat zero-potential box keeps all energies real but suffers Jordan-block collisions whenever $\gamma = n\pi/2$. We explain how adding any continuous, nonconstant, even, convex potential $V(x)$ separates every level permanently: every eigenvalue remains strictly real, simple, and strictly increasing in $\gamma^2$ for all real $\gamma$, with $\lambda_1(\gamma) < D_1$ and every higher branch $\lambda_n(\gamma)$ ($n \ge 2$) locked strictly between consecutive Dirichlet barriers $D_{n-1} < \lambda_n(\gamma) < D_n$, whereas turning on a small perturbation $V = \epsilon W$ of any continuous, nonconstant, even concave potential breaks PT symmetry immediately at $\gamma = \pi/2$ for sufficiently small $\epsilon > 0$. This companion essay accompanies the research paper *Strict Dirichlet Interlacing and Global Real Simplicity for 1D PT-Symmetric Robin Boxes with Even Convex Potentials*.

**Keywords.** PT symmetry, Robin boundary conditions, convex potential, Dirichlet interlacing, Sturm-Liouville theory, Lean 4.

*Version 1.0.1, 2026-12-30. DOI: [10.5281/zenodo.25798715](https://doi.org/10.5281/zenodo.25798715). Companion introduction. This work is licensed under CC BY 4.0.*

# When complex walls meet a quantum box {#sec.intro}

In standard quantum mechanics, energy levels are real because the Hamiltonian is Hermitian. Bender and Boettcher [BB98] showed that non-Hermitian operators invariant under combined spatial reflection $\mathcal{P}$ ($x \mapsto -x$) and time reversal $\mathcal{T}$ (complex conjugation) can still possess purely real spectra, provided the coupling parameter stays below a critical threshold where PT symmetry spontaneously breaks.

A classic solvable laboratory for this phenomenon is a particle on the interval $[-1, 1]$ satisfying imaginary Robin boundary conditions $u'(-1) = i\gamma u(-1)$ and $u'(1) = i\gamma u(1)$ with real $\gamma$, studied for a flat potential $V \equiv 0$ by Krejčiřík, Bíla, and Znojil [KBZ06] and Krejčiřík [Kre08]. Because $i\gamma$ flips sign under complex conjugation and the wall normal reverses under $x \mapsto -x$, the box is PT-symmetric for every real $\gamma$. In the flat box $V \equiv 0$, one eigenvalue moves along $\gamma^2$ while the rest sit frozen at $(n\pi/2)^2$; whenever $\gamma$ hits $\pm n\pi/2$, two levels collide in a $2 \times 2$ Jordan block.

# How convexity locks every energy relative to Dirichlet walls {#sec.convex}

What happens if we add a symmetric potential $V(x) = V(-x)$ inside the box? One might expect small perturbations with vanishing Fourier coefficients (such as $V(x) = |x|$ at even frequencies, where $\int_0^1 |x|\cos(n\pi x)\,dx = 0$) to permit level crossings or complex splitting at high coupling. Remarkably, whenever $V$ is continuous, nonconstant, even, and convex (curving upward like $x^2$, $|x|$, or $20(|x| - 0.5)_+$), collisions become mathematically impossible at every energy and every real $\gamma$.

Figure 1 illustrates this sharp geometric contrast: a convex well traps $\lambda_1(\gamma)$ strictly below $D_1$ and every higher eigenvalue branch $\lambda_n(\gamma)$ ($n \ge 2$) strictly between consecutive Dirichlet eigenvalues $D_{n-1}$ and $D_n$ (where the wave function vanishes at the walls), while a continuous, nonconstant, even concave perturbation $V = \epsilon W$ immediately forces a complex conjugate split at $\gamma = \pi/2$ for sufficiently small $\epsilon > 0$.

![Convex well stability versus concave barrier breaking and strict Dirichlet interlacing. Panel (a) contrasts the convex well $V(x) = x^2$ (whose spectrum remains purely real for all real $\gamma$) with the concave barrier $W(x) = 1 - x^2$ (whose ground-state pair splits into complex conjugates as soon as a small positive multiple $\epsilon W$ is turned on at $\gamma = \pi/2$). Panel (b) displays the first three real eigenvalue branches $\lambda_1(\gamma), \lambda_2(\gamma), \lambda_3(\gamma)$ for $V(x) = |x|$ satisfying $\lambda_1(\gamma) < D_1 < \lambda_2(\gamma) < D_2 < \lambda_3(\gamma) < D_3$ and strictly increasing in $\gamma^2$.](figures/fig1_pt_robin_overview.pdf)

<!-- audio-description
Two-panel overview figure. Panel (a) plots V(x) = x^2 in solid blue and W(x) = 1 - x^2 in dashed red on [-1, 1], highlighting the upward convex bowl versus downward concave dome. Panel (b) plots the first three real eigenvalues lambda_1, lambda_2, lambda_3 of the PT-Robin box with V(x) = |x| for gamma in [0, 5.5], showing lambda_1 < D_1 = 2.76 < lambda_2 < D_2 = 10.37 < lambda_3 < D_3 = 22.69 strictly increasing in gamma^2 without touching or crossing any Dirichlet barrier.
-->

```{=latex}
\needspace{4\baselineskip}
```

The proof works in three elementary steps. First, shifting to $t = x + 1 \in [0, 1]$ from the left wall to the box center, a pair of fundamental solutions $(u, v)$ produces a reflected product energy $E(t) = u'(t)v'(t) + (\lambda - V(t-1))u(t)v(t)$. Comparing adjacent positive and negative lobes of $z = uv$ across a zero shows that any positive lobe strictly dominates the following negative lobe, forcing $E(t) > 0$ on $(0, 1]$ for all real $\lambda$. Second, propagating $(1, i\gamma)$ across the symmetric box gives the exact characteristic determinant $F(\lambda, \gamma) = C(\lambda) + \gamma^2 B(\lambda)$, where $B(D_n) = 0$ and the positivity of $E(1)$ locks the sign of $C(D_n)$ to $(-1)^n$ at every Dirichlet level $D_n$, regardless of $\gamma$ and even when Fourier coefficients vanish. Third, complex root counting (Rouché's theorem) shows that the real roots trapped in $(-\infty, D_1), (D_1, D_2), (D_2, D_3), \dots$ account for all eigenvalues with multiplicity, proving global reality, algebraic simplicity, and strict increase in $\gamma^2$.

# Why reversing curvature breaks PT symmetry immediately {#sec.concave}

Reversing the sign of curvature destroys reality at the first resonance without implying that convexity is strictly necessary in general. If one turns on a small perturbation $V = \epsilon W$ of any continuous, nonconstant, even concave potential $W$ (curving downward like $W(x) = 1 - x^2$) at $\gamma = \pi/2$, the characteristic equation acquires a negative constant shift proportional to $\epsilon \int_0^1 W(x)\cos(\pi x)\,dx$. Integrating by parts shows this integral is strictly positive for every continuous, nonconstant, even concave $W$, immediately splitting the colliding free levels off the real axis for sufficiently small $\epsilon > 0$ with $|\mathrm{Im}\,\lambda| \sim \frac{\pi}{2}\sqrt{2\epsilon \int_0^1 W(x)\cos(\pi x)\,dx}$.

# How the results were verified {#sec.verify}

The theorems are proved analytically in the accompanying research paper and supported by three complementary verification layers: a standalone zero-sorry Lean 4.36.0 library covering five core algebraic and comparison theorems (paired with a compact statement-audit file); SymPy symbolic identities, 50-digit mpmath checks (on three potentials at $\lambda = 15$ across 19 interior samples plus $t = 1$, Dirichlet modes $D_1\dots D_6$ on $|x|$, and $W = \epsilon(1 - x^2)$ breaking), and binary64 DOP853 sweeps across six convex potentials (with interlacing on three); and a directed-rounding C99 interval certifier for $V(x) = x^2$ and $|x|$ with zero direct ELF dependencies on libm across GCC 13.3.0, GCC 15.2.0, and Clang 21.1.8 (loading libm only transitively via sanitizer runtimes in the two UBSan+ASan builds) alongside four negative-control sabotage tests.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to David Krejčiřík, Hynek Bíla, and Miloslav Znojil, whose exact analysis of the free $\mathcal{PT}$-symmetric Robin box in *Closed formula for the metric in the Hilbert space of a PT-symmetric model* [KBZ06] motivated the convex-potential classification on which this paper is built.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Qwen (Alibaba) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The complete proofs, Lean 4 formalization summary, and certified numerical enclosures are presented in the accompanying research paper *Strict Dirichlet Interlacing and Global Real Simplicity for 1D PT-Symmetric Robin Boxes with Even Convex Potentials*.

# References {#sec.references .unnumbered}

**[BB98]** C. M. Bender and S. Boettcher, *Real Spectra in Non-Hermitian Hamiltonians Having PT Symmetry*, Phys. Rev. Lett. **80** (1998), 5243-5246, doi:10.1103/PhysRevLett.80.5243.

**[KBZ06]** D. Krejčiřík, H. Bíla, and M. Znojil, *Closed formula for the metric in the Hilbert space of a PT-symmetric model*, J. Phys. A **39** (2006), 10143-10153, arXiv:math-ph/0604055, doi:10.1088/0305-4470/39/32/S15.

**[Kre08]** D. Krejčiřík, *Calculation of the metric in the Hilbert space of a PT-symmetric model via the spectral theorem*, J. Phys. A **41** (2008), 244012, arXiv:0707.1781, doi:10.1088/1751-8113/41/24/244012.

**[Roh21]** J. Rohleder, *Inequalities between Neumann and Dirichlet eigenvalues of Schrödinger operators*, J. Spectr. Theory **11** (2021), 915-933, arXiv:1907.02316, doi:10.4171/jst/361.
