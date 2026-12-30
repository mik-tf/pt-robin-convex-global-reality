---
title: "Strict Dirichlet Interlacing and Global Real Simplicity for 1D PT-Symmetric Robin Boxes with Even Convex Potentials"
description: "For any continuous nonconstant even convex potential on [-1, 1], every eigenvalue of the 1D PT-symmetric Robin operator u'(+-1) = i gamma u(+-1) is strictly real, algebraically simple, strictly increasing in gamma^2, and strictly interlacing the Dirichlet spectrum for all real gamma."
author: "Michaël Perreault"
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
header_title: "PT-symmetric Robin boxes with convex potentials"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem\let\c@lemma\c@theorem\let\thelemma\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We consider the one-dimensional $\mathcal{PT}$-symmetric Robin Schrödinger operator $H_\gamma u = -u'' + V(x)u$ on $[-1, 1]$ with complex boundary conditions $u'(\pm 1) = i\gamma u(\pm 1)$ ($\gamma \in \mathbb{R}$) and any continuous, nonconstant, even, convex real potential $V \in C([-1, 1])$. We prove that for every $\gamma \in \mathbb{R}$, the entire spectrum $\{\lambda_n(\gamma)\}_{n=1}^\infty$ of $H_\gamma$ is strictly real, algebraically simple (with no Jordan blocks or exceptional points), strictly increasing in $\gamma^2$, and strictly interlacing the Dirichlet eigenvalues $D_1 < D_2 < D_3 < \cdots$ of $-u'' + V u = \lambda u$ on $[-1, 1]$: $\lambda_1(\gamma) < D_1 < \lambda_2(\gamma) < D_2 < \cdots$, with $\lim_{\gamma^2 \to \infty} \lambda_n(\gamma) = D_n$ for all $n \ge 1$. Immunity to $\mathcal{PT}$-symmetry breaking persists even at resonant zero-Fourier-coefficient modes such as $V(x) = |x|$ at even $n$. The proof relies on a reflected product comparison showing that the half-interval energy functional $E(t) = u'(t)v'(t) + (\lambda - V(t-1)) u(t)v(t)$ of the shifted fundamental pair $(u, v)$ is strictly positive on $(0, 1]$ for all $\lambda \in \mathbb{R}$, locking the sign $(-1)^n F(D_n, \gamma) > 0$ of the exact transfer determinant $F(\lambda, \gamma) = C(\lambda) + \gamma^2 B(\lambda)$, followed by Volterra asymptotics and Rouché root-counting exhaustion. Conversely, convexity is sharp: for $V = \epsilon W$ with any continuous, nonconstant, even concave $W$, $\mathcal{PT}$ symmetry breaks immediately at $\gamma = \pi/2$ for sufficiently small $\epsilon > 0$ into a complex conjugate pair with $|\mathrm{Im}\,\lambda| \sim \frac{\pi}{2}\sqrt{2\epsilon \int_0^1 W(x)\cos(\pi x)\,dx}$. Five core ODE, Wronskian, and transfer theorems are formalized without sorry in standalone Lean 4.36.0 (paired with a compact statement-audit file), alongside SymPy identities, 50-digit mpmath checks on three convex potentials, binary64 DOP853 sweeps across six convex potentials (and interlacing on three), and a zero-direct-libm directed-rounding C99 interval certifier.

**Keywords.** PT symmetry, Robin boundary conditions, convex potential, Dirichlet interlacing, exceptional points, Sturm-Liouville theory, Lean 4.

**MSC 2020.** 34L15 (primary); 34B24, 47B99, 81Q12 (secondary).

*Version 1.0.1, 2026-12-30. DOI: [10.5281/zenodo.25798715](https://doi.org/10.5281/zenodo.25798715). Preprint. This work is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

## PT-symmetric Robin boxes and exceptional-point immunity {#sec.question}

Non-Hermitian Schrödinger operators invariant under combined parity $\mathcal{P}$ and time-reversal $\mathcal{T}$ symmetries, introduced by Bender and Boettcher [BB98] and rigorously analyzed in spectral theory [DDT01], typically display real spectra only up to a critical coupling threshold where eigenvalues collide in Jordan blocks and split into complex conjugate pairs. One of the cleanest solvable models of boundary-driven $\mathcal{PT}$ symmetry is the one-dimensional Laplacian on a bounded interval $[-1, 1]$ with imaginary Robin boundary conditions
$$-u'' + V(x)u = \lambda u \quad \text{on } (-1, 1), \qquad u'(-1) = i\gamma u(-1), \quad u'(1) = i\gamma u(1), \tag{1.1}$$
where $\gamma \in \mathbb{R}$ and $V \in C([-1, 1])$ is real and even ($V(-x) = V(x)$). Because $(\mathcal{PT} u)(x) := \overline{u(-x)}$ satisfies $(\mathcal{PT} u)'(\pm 1) = -\overline{u'(\mp 1)} = i\gamma (\mathcal{PT} u)(\pm 1)$, the closed operator $H_\gamma$ on $L^2(-1, 1)$ with domain $\mathcal{D}(H_\gamma) = \{ u \in H^2(-1, 1) : u'(\pm 1) = i\gamma u(\pm 1) \}$ is $\mathcal{PT}$-symmetric and satisfies $H_\gamma^* = H_{-\gamma} = \mathcal{P} H_\gamma \mathcal{P}$.

In the free box $V \equiv 0$, Krejčiřík, Bíla, and Znojil [KBZ06] and Krejčiřík [Kre08] showed that the eigenvalues of (1.1) are $\{\gamma^2\} \cup \{ (n\pi/2)^2 : n \ge 1 \}$: every eigenvalue stays real for all $\gamma \in \mathbb{R}$, yet the variable branch $\gamma^2$ collides with the fixed Dirichlet-Neumann resonance $(n\pi/2)^2$ at $\gamma = \pm n\pi/2$, forming a $2 \times 2$ Jordan block (an exceptional point where similarity to a self-adjoint operator breaks down). Subsequent developments studied strip waveguides [BK08], curved manifolds [KS10], perfect transmission scattering [HKS11], and exponential blow-up of spectral projections [MSV17]. On the real self-adjoint side ($\gamma = 0$ versus Dirichlet), Rohleder [Roh21, Prop. 3.1, Thm. 3.3] obtained perturbative comparisons and first-pair bounds for symmetric potentials monotone on each half-interval, while general symmetric single-well or non-convex potentials can fail higher-level interlacing or lose reality under imaginary Robin coupling.

A natural question arises: which structural class of even real potentials $V$ completely prevents eigenvalue collisions in (1.1) for all $\gamma \in \mathbb{R}$, guaranteeing global spectral reality, algebraic simplicity, and monotone separation from the Dirichlet spectrum?

## Main theorems {#sec.theorems}

Let $D_1 < D_2 < D_3 < \cdots$ denote the Dirichlet eigenvalues of $-u'' + V(x)u = \lambda u$ on $[-1, 1]$ with $u(\pm 1) = 0$. Our main result establishes that nonconstant even convexity on $[-1, 1]$ enforces complete immunity to $\mathcal{PT}$-symmetry breaking at every spectral level and every real coupling $\gamma \in \mathbb{R}$.

```{=latex}
\begin{theorem}[Global real simplicity and strict Dirichlet interlacing]\label{thm.main}
Let $V \in C([-1, 1])$ be real, even ($V(-x) = V(x)$), convex, and nonconstant. For every $\gamma \in \mathbb{R}$, let $H_\gamma$ be the closed operator $-u'' + V(x)u$ on $L^2(-1, 1)$ with domain $\{ u \in H^2(-1, 1) : u'(-1) = i\gamma u(-1),\; u'(1) = i\gamma u(1) \}$. Then:
\begin{enumerate}[label=(\arabic*)]
\item \textbf{All-$\gamma$ reality, simplicity, and interlacing.} For every $\gamma \in \mathbb{R}$, the entire spectrum $\{\lambda_n(\gamma)\}_{n=1}^\infty$ of $H_\gamma$ consists of strictly real, algebraically simple eigenvalues (no Jordan blocks or exceptional points), strictly interlacing the Dirichlet spectrum:
\[
\lambda_1(\gamma) < D_1 < \lambda_2(\gamma) < D_2 < \lambda_3(\gamma) < D_3 < \cdots.
\]
In particular, at $\gamma = 0$ the Neumann eigenvalues $N_n := \lambda_n(0)$ satisfy $N_1 < D_1 < N_2 < D_2 < \cdots$.
\item \textbf{Strict $\gamma^2$-monotonicity.} Each eigenvalue branch $\lambda_n(\gamma)$ is smooth and strictly increasing in $\gamma^2$ on $[0, \infty)$, satisfying $\lim_{\gamma^2 \to \infty} \lambda_n(\gamma) = D_n$ for every $n \ge 1$. This holds even at resonant zero-Fourier-coefficient modes where $\int_0^1 V(x)\cos(n\pi x)\,dx = 0$ (such as $V(x) = |x|$ at every even $n$).
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-main
label: PROVED
certificate: [results/sympy_exact.txt, results/c99_cert_O2.txt]
-->

The engine behind Theorem 1.1 is an unconditional positivity lemma for the reflected half-interval energy functional of the shifted fundamental pair. Shift $t := x + 1 \in [0, 2]$, so the left wall is $t = 0$ and the box center is $t = 1$, and put $q(t) := \lambda - V(t - 1)$.

```{=latex}
\begin{lemma}[Strict positivity of the half-interval energy functional]\label{lem.energy}
Let $V \in C([-1, 1])$ be real, even, convex, and nonconstant, and fix $\lambda \in \mathbb{R}$. Let $u, v \in C^2([0, 1])$ solve $y'' = -q(t)y$ on $[0, 1]$ with $(u(0), u'(0)) = (0, 1)$ and $(v(0), v'(0)) = (1, 0)$, where $q(t) = \lambda - V(t - 1)$. Define $E(t) := u'(t)v'(t) + q(t) u(t) v(t)$. Then $E(t) > 0$ for every $t \in (0, 1]$ and every $\lambda \in \mathbb{R}$.
\end{lemma}
```

<!-- statement
id: lem-energy
label: PROVED
certificate: [results/sympy_exact.txt, results/c99_cert_O2.txt]
-->

Finally, we show that convexity cannot be relaxed to concavity: any continuous, nonconstant, even concave potential $W$ breaks $\mathcal{PT}$ symmetry immediately at the first free resonance $\gamma = \pi/2$ for sufficiently small $\epsilon > 0$.

```{=latex}
\begin{theorem}[Sharpness and immediate concave PT-breaking]\label{thm.concave}
Let $W \in C([-1, 1])$ be real and even, and consider $V = \epsilon W$ ($\epsilon > 0$) near the free resonance $\gamma = k = n\pi/2$ ($n \ge 1$) with $\lambda = k^2 + d$. The characteristic determinant $F(\lambda, \gamma)$ of (1.1) satisfies
\[
\begin{aligned}
(-1)^n F\!\left(\left(\frac{n\pi}{2}\right)^2 + d,\; \frac{n\pi}{2}\right)
&= -\frac{d^2}{(n\pi/2)^2} + 2\epsilon (-1)^n \int_0^1 W(x)\cos(n\pi x)\,dx \\
&\quad + O(|d|^3 + |\epsilon d| + \epsilon^2).
\end{aligned}
\]
Consequently, if $W$ is nonconstant, even, and concave on $[-1, 1]$, then $\int_0^1 W(x)\cos(\pi x)\,dx > 0$ and for every sufficiently small $\epsilon > 0$ the operator $H_{\pi/2}$ develops a complex conjugate pair of eigenvalues with leading imaginary splitting
\[
|\mathrm{Im}\,\lambda_\pm(\epsilon)| = \frac{\pi}{2}\sqrt{2\epsilon \int_0^1 W(x)\cos(\pi x)\,dx} + O(\epsilon).
\]
\end{theorem}
```

<!-- statement
id: thm-concave
label: PROVED
certificate: results/sympy_exact.txt
-->

Figure 1 illustrates the lobe-comparison geometry underlying Lemma 1.2 and the resulting interlacing branches $\lambda_n(\gamma)$ for the non-smooth corner potential $V(x) = |x|$ (whose even cosine Fourier coefficients $\int_0^1 |x|\cos(n\pi x)\,dx$ vanish for every even $n \ge 2$).

![Reflected lobe comparison and strict Dirichlet interlacing for $V(x) = |x|$. Panel (a) shows the fundamental product $4z(t) = 4u(t)v(t)$ and energy functional $E(t) = u'(t)v'(t) + q(t)u(t)v(t) > 0$ at $\lambda = 15$ on $t = x + 1 \in \lbrack 0, 1 \rbrack$, where the first positive lobe $\lbrack d, a \rbrack$ strictly dominates the reflected negative lobe $\lbrack a, b \rbrack$. Panel (b) plots the first four real eigenvalue branches $\lambda_1(\gamma), \dots, \lambda_4(\gamma)$ for $\gamma \in \lbrack 0, 6 \rbrack$, increasing strictly in $\gamma^2$ and remaining strictly separated by the horizontal Dirichlet levels $D_1, \dots, D_4$ (including the zero-Fourier-coefficient modes $D_2 \approx 10.37$ and $D_4 \approx 39.98$).](figures/fig1_lobe_energy_and_interlacing.pdf)

<!-- audio-description
Two-panel figure for V(x) = |x|. Panel (a) plots 4z(t) = 4u(t)v(t) and E(t) = u'v' + q uv against t in [0, 1] at lambda = 15: 4z oscillates with a wide positive lobe [0, a] followed by a narrower negative lobe [a, b], while the dashed green curve E(t) stays strictly positive on (0, 1]. Panel (b) plots the first four real eigenvalues lambda_1 to lambda_4 vs gamma in [0, 6], rising smoothly and monotonically toward horizontal dotted Dirichlet lines D_1 = 2.76, D_2 = 10.37, D_3 = 22.69, and D_4 = 39.98 without ever touching or crossing them.
-->

A six-source literature search (arXiv, OpenAlex, Crossref, Zenodo, GitHub, and Hexagon) and inspection of the proof bodies and intermediate estimates in [KBZ06, Kre08, BK08, KS10, HKS11, MSV17, Roh21] confirm that while [KBZ06, Kre08] solve the free problem $V \equiv 0$, [BK08, KS10, MSV17] treat waveguides, curved geometries, and spectral projections, and [Roh21] proves perturbative and first-pair bounds for symmetric monotone halves, no matching proof establishes all-level strict Dirichlet interlacing or global all-$\gamma$ real simplicity for arbitrary nonconstant continuous even convex potentials.

The remainder of the paper is organized as follows. Section 2 proves Lemma 1.2 via reflected product comparison. Section 3 derives the reflected transfer determinant, proves Dirichlet-point sign alternation, and establishes Theorem 1.1 via Volterra asymptotics and Rouché exhaustion. Section 4 proves Theorem 1.3 via Volterra perturbation at $\gamma = n\pi/2$. Section 5 documents the Lean 4.36.0 formalization, SymPy/50-digit mpmath checks, and zero-direct-libm C99 interval certification.

# Reflected Product Comparison and Positivity of $E$ {#sec.energy}

## Convexity, regularity, and initial positivity {#sec.energy.reg}

Fix $\lambda \in \mathbb{R}$ and shift coordinates to $t = x + 1 \in [0, 2]$, so $t = 0$ is the left boundary $x = -1$, $t = 1$ is the symmetry center $x = 0$, and $t = 2$ is the right boundary $x = 1$. On $[0, 1]$, set
$$q(t) := \lambda - V(t - 1). \tag{2.1}$$

```{=latex}
\begin{lemma}[Convex-potential regularity on the left half]\label{lem.qreg}
Let $V \in C([-1, 1])$ be real, even, convex, and nonconstant. Then $q(t) = \lambda - V(t-1)$ is continuous, concave, and nondecreasing on $[0, 1]$ with $q(1) > q(0)$, is absolutely continuous on $[0, 1]$ (even if $V'(-1^+) = -\infty$), and has a nonincreasing, nonnegative a.e. derivative $q' \in L^1(0, 1)$ that is strictly positive a.e. on $(0, \delta)$ for some $\delta \in (0, 1]$.
\end{lemma}
\begin{proof}
Because $V$ is even and convex on $[-1, 1]$, for any $x \in [0, 1]$ convexity gives $V(0) = V(\frac{1}{2}x + \frac{1}{2}(-x)) \le \frac{1}{2}(V(x) + V(-x)) = V(x)$, and for $0 \le x_1 < x_2 \le 1$, monotonicity of difference quotients yields $V(x_1) \le V(x_2)$. Because $V$ is nonconstant, $V(1) = V(-1) > V(0)$. Hence $V(t - 1)$ is continuous, convex, and nonincreasing on $[0, 1]$ with $V(-1) > V(0)$, so $q(t) = \lambda - V(t - 1)$ is continuous, concave, and nondecreasing on $[0, 1]$ with $q(1) > q(0)$.

Any concave function on $[0, 1]$ is locally Lipschitz on $(0, 1)$, so $q$ is differentiable a.e. on $(0, 1)$, its derivative $q'$ is nonincreasing and nonnegative wherever it exists, and for every $0 < a < b \le 1$ we have $q(b) - q(a) = \int_a^b q'(s)\,ds$. Since $q' \ge 0$ a.e. and $q$ is continuous at $0$, monotone convergence gives
\[
\int_0^b q'(s)\,ds = \lim_{a \to 0^+} \int_a^b q'(s)\,ds = \lim_{a \to 0^+} (q(b) - q(a)) = q(b) - q(0),
\]
proving that $q' \in L^1(0, 1)$ and $q \in AC([0, 1])$. Finally, if $q'(s) = 0$ on a set of positive measure approaching $0$, monotonicity of $q' \ge 0$ would force $q' = 0$ a.e. on $(0, 1)$, giving $q(1) = q(0)$, a contradiction. Hence there exists $\delta \in (0, 1]$ such that $q'(s) > 0$ a.e. on $(0, \delta)$.
\end{proof}
```

<!-- statement
id: lem-qreg
label: PROVED
-->

Let $u, v \in C^2([0, 1])$ be the unique classical solutions of $y'' = -q(t)y$ on $[0, 1]$ satisfying $(u(0), u'(0)) = (0, 1)$ and $(v(0), v'(0)) = (1, 0)$. Define the Wronskian $W_0(t) := v(t)u'(t) - u(t)v'(t)$, the product $z(t) := u(t)v(t)$, and the energy functional $E(t) := u'(t)v'(t) + q(t)u(t)v(t)$.

```{=latex}
\begin{lemma}[Fundamental identities for $z$ and $E$]\label{lem.identities}
For all $t \in [0, 1]$, we have $v(t)u'(t) - u(t)v'(t) = 1$, $z \in C^2([0, 1])$ satisfies $z''(t) + 4 q(t) z(t) = 2 E(t)$, every zero $t_0 \in [0, 1]$ of $z$ is simple with $|z'(t_0)| = 1$ (so $z$ has finitely many zeros in $[0, 1]$), and $E \in AC([0, 1])$ satisfies $E(0) = 0$ and $E'(t) = q'(t)z(t)$ a.e. on $(0, 1)$. Moreover, $E(t) > 0$ for all sufficiently small $t > 0$.
\end{lemma}
\begin{proof}
Differentiating $W_0 = vu' - uv'$ gives $W_0' = v u'' - u v'' = -q vu + q uv = 0$, so $W_0(t) = W_0(0) = 1$. Next, $z'' = u'' v + 2 u' v' + u v'' = -2 q u v + 2(E - q u v) = 2 E - 4 q z$. At any zero $t_0$ of $z = uv$: if $u(t_0) = 0$, then $v(t_0)u'(t_0) = 1$, so $z'(t_0) = u'(t_0)v(t_0) = 1$; if $v(t_0) = 0$, then $-u(t_0)v'(t_0) = 1$, so $z'(t_0) = u(t_0)v'(t_0) = -1$. Thus zeros of $z$ are simple and isolated, hence finite in number on compact $[0, 1]$.

Because $u', v' \in C^1([0, 1])$ and $q \in AC([0, 1])$ by Lemma \ref{lem.qreg}, the product $E = u' v' + q z$ belongs to $AC([0, 1])$ with $E(0) = 1 \cdot 0 + q(0) \cdot 0 = 0$ and
\[
E'(t) = u'' v' + u' v'' + q' u v + q(u' v + u v') = -q u v' - q u' v + q' z + q(u' v + u v') = q'(t) z(t) \quad \text{a.e.}
\]
Since $z(0) = 0$ and $z'(0) = 1$, there is $t_1 \in (0, \delta]$ such that $z(s) > 0$ for all $s \in (0, t_1]$. By Lemma \ref{lem.qreg}, $q'(s) > 0$ a.e. on $(0, t_1]$, so $E(t) = \int_0^t q'(s)z(s)\,ds > 0$ for all $t \in (0, t_1]$.
\end{proof}
```

<!-- statement
id: lem-identities
label: PROVED
certificate: results/sympy_exact.txt
-->

## Reflected lobe comparison and proof of Lemma 1.2 {#sec.energy.proof}

We now prove Lemma \ref{lem.energy} ($E(t) > 0$ for all $t \in (0, 1]$ and all $\lambda \in \mathbb{R}$).

```{=latex}
\begin{proof}[Proof of Lemma \ref{lem.energy}]
Suppose for contradiction that $E$ vanishes somewhere in $(0, 1]$. By continuity of $E$ and Lemma \ref{lem.identities}, the set $\{ t \in (0, 1] : E(t) = 0 \}$ has a positive minimum $b \in (t_1, 1]$, so $E(t) > 0$ for all $t \in (0, b)$ and $E(b) = 0$.

By Lemma \ref{lem.identities}, $z$ has only finitely many zeros in $[0, 1]$, so there exists $t_* \in (0, b)$ such that $z$ has no zeros on $(t_*, b)$ and thus maintains constant strict sign on $(t_*, b)$ (regardless of whether $z(b) < 0$ or $z(b) = 0$). Could $z > 0$ on $(t_*, b)$? If so, since $E \in AC([0, 1])$ and $E' = q' z \ge 0$ a.e. on $(t_*, b)$, integrating gives $E(b) = E(t_*) + \int_{t_*}^b q'(s) z(s)\,ds \ge E(t_*) > 0$, contradicting $E(b) = 0$. Hence $z < 0$ on $(t_*, b)$. Set $a := \sup \{ t \in [0, b) : z(t) = 0 \}$. Since $z(0) = 0$ and $z(t) > 0$ on $(0, t_1]$ with $t_1 < b$, we have $a \in [t_1, b)$, $z(a) = 0$, $z < 0$ on $(a, b)$ (covering both interior zeros and a truncated final lobe or $z(b) = 0$ at $b = 1$), and Lemma \ref{lem.identities} yields $z'(a) = -1$. Next set $d := \sup \{ t \in [0, a) : z(t) = 0 \}$ (note $d = 0$ if $a$ is the first positive zero of $z$). Because $z(a) = 0$ and $z'(a) = -1$, we have $z > 0$ immediately to the left of $a$, hence $z > 0$ on $(d, a)$ with $0 \le d < a < b \le 1$.

Set $L := \min(a - d, b - a) > 0$, and reflect both functions across $a$:
\[
p(s) := z(a - s), \qquad m(s) := -z(a + s), \qquad s \in [0, L].
\]
Then $p, m \in C^2([0, L])$ satisfy $p(0) = m(0) = 0$, $p'(0) = -z'(a) = 1$, $m'(0) = -z'(a) = 1$, $p(s) > 0$ and $m(s) > 0$ for all $s \in (0, L)$, $p(L) \ge 0$, and $m(L) \ge 0$. Define $e_L(s) := E(a - s)$, $e_R(s) := E(a + s)$, $q_L(s) := q(a - s)$, and $q_R(s) := q(a + s)$ on $[0, L]$. Since $a - s \in (d, a) \subset (0, b)$ and $a + s \in (a, b)$ for $s \in (0, L)$, we have $e_L(s) > 0$ and $e_R(s) > 0$ on $(0, L)$, and $q_L(s) \le q_R(s)$ because $q$ is nondecreasing. By Lemma \ref{lem.identities},
\[
p''(s) = z''(a - s) = 2 e_L(s) - 4 q_L(s) p(s), \qquad m''(s) = -z''(a + s) = -2 e_R(s) - 4 q_R(s) m(s).
\]
Consider the reflected Wronskian $W(s) := p'(s)m(s) - p(s)m'(s)$. Then $W(0) = 0$ and on $(0, L)$,
\[
\begin{aligned}
W'(s) &= p''(s)m(s) - p(s)m''(s) \\
&= 2 e_L(s) m(s) + 2 e_R(s) p(s) + 4\bigl(q_R(s) - q_L(s)\bigr)p(s)m(s) > 0.
\end{aligned}
\]
Hence $W(s) > 0$ for all $s \in (0, L]$ (formalized as \texttt{reflected\_wronskian\_pos}). On $(0, L)$, $(p/m)' = W/m^2 > 0$, while $\lim_{s \to 0^+} p(s)/m(s) = p'(0)/m'(0) = 1$, so $p(s) > m(s)$ on $(0, L)$. Moreover $p(L) > 0$: if $p(L) = 0$, then $W(L) = -p(L)m'(L) + p'(L)m(L) = p'(L)m(L) > 0$ and $m(L) \ge 0$ would force $m(L) > 0$ and $p'(L) > 0$, contradicting $p > 0$ on $(0, L)$ (formalized as \texttt{reflected\_lobe\_dominates}).

Because $p(L) = z(a - L) > 0$, the positive lobe $(d, a)$ cannot end at $a - L$, so $a - L > d$, which forces $L = b - a < a - d$. Because $E \in AC([0, 1])$ and the reflections $s \mapsto a \pm s$ preserve Lebesgue null sets, $e_L, e_R \in AC([0, L])$ satisfy $e_L(0) = e_R(0) = E(a)$, $e_L'(s) = -q'(a - s)p(s)$ a.e., and $e_R'(s) = -q'(a + s)m(s)$ a.e. on $(0, L)$. By Lemma \ref{lem.qreg}, taking a nonincreasing representative of $q'$ agreeing a.e. with $q'$ gives $0 \le q'(a + s) \le q'(a - s)$ a.e. on $(0, L)$, and since $p(s) > m(s) > 0$,
\[
\begin{aligned}
(e_R - e_L)'(s) &= q'(a - s)p(s) - q'(a + s)m(s) \\
&= \bigl(q'(a - s) - q'(a + s)\bigr)p(s) + q'(a + s)\bigl(p(s) - m(s)\bigr) \ge 0 \quad \text{a.e.}
\end{aligned}
\]
Integrating from $0$ to $L = b - a$ gives $E(b) = e_R(L) \ge e_L(L) = E(2a - b)$ (formalized as \texttt{reflected\_energy\_no\_first\_zero}). Because $b - a < a - d$, we have $0 \le d < 2a - b < a < b$, so $E(2a - b) > 0$ and therefore $E(b) > 0$, contradicting $E(b) = 0$. Thus $E(t) > 0$ for all $t \in (0, 1]$ and all $\lambda \in \mathbb{R}$.
\end{proof}
```

# Transfer Determinant, Dirichlet Interlacing, and Global Simplicity {#sec.interlacing}

## Full-interval transfer matrix and Dirichlet-point sign alternation {#sec.interlacing.transfer}

For any $\lambda \in \mathbb{C}$, let $M_1(\lambda) := \begin{pmatrix} v(1) & u(1) \\ v'(1) & u'(1) \end{pmatrix}$ be the half-interval transfer matrix of $y'' + (\lambda - V(t-1))y = 0$ from $t = 0$ to $t = 1$, where $u, v$ solve the initial value problems of Lemma \ref{lem.energy}. By Lemma \ref{lem.identities}, $\det M_1(\lambda) = v(1)u'(1) - u(1)v'(1) = 1$ for all $\lambda \in \mathbb{C}$, and $M_1(\lambda)$ is an entire matrix-valued function of $\lambda$.

```{=latex}
\begin{lemma}[Reflected transfer determinant and Dirichlet signs]\label{lem.transfer}
Let $V \in C([-1, 1])$ be real, even, convex, and nonconstant.
\begin{enumerate}[label=(\arabic*)]
\item For every $\lambda \in \mathbb{C}$ and $\gamma \in \mathbb{R}$, $\lambda$ is an eigenvalue of $H_\gamma$ if and only if $F(\lambda, \gamma) = 0$, where
\[
F(\lambda, \gamma) := C(\lambda) + \gamma^2 B(\lambda), \qquad B(\lambda) := 2 u(1) u'(1), \qquad C(\lambda) := 2 v(1) v'(1).
\]
Furthermore, an eigenvalue $\lambda_0$ of $H_\gamma$ is algebraically simple if and only if $\partial_\lambda F(\lambda_0, \gamma) \ne 0$.
\item Let $D_1 < D_2 < D_3 < \cdots$ be the Dirichlet eigenvalues of $-y'' + V y = \lambda y$ on $[-1, 1]$. For every $n \ge 1$ and every $\gamma \in \mathbb{R}$, $B(D_n) = 0$ and $\mathrm{sgn}\, F(D_n, \gamma) = \mathrm{sgn}\, C(D_n) = (-1)^n$. Moreover, $F(\lambda, \gamma) > 0$ for all $\lambda < \min_{[-1, 1]} V = V(0)$ and all $\gamma \in \mathbb{R}$.
\end{enumerate}
\end{lemma}
\begin{proof}
(1) A function $y$ solving $-y'' + V(t-1)y = \lambda y$ on $[0, 2]$ satisfies $y'(0) = i\gamma y(0)$ if and only if it is a scalar multiple of the solution with $(y(0), y'(0)) = (1, i\gamma)$, so $(y(1), y'(1))^T = M_1(\lambda)(1, i\gamma)^T$. On the right half $[1, 2]$, evenness $V(1 - t) = V(t - 1)$ implies that $t \mapsto y(2 - t)$ satisfies the same ODE, so $Z(s) := (y(2 - s), -y'(2 - s))^T$ satisfies $Z(1) = J (y(1), y'(1))^T = M_1(\lambda) Z(0) = M_1(\lambda) J (y(2), y'(2))^T$, where $J = \mathrm{diag}(1, -1)$. Hence $(y(2), y'(2))^T = T(\lambda) (1, i\gamma)^T$ with
\[
T(\lambda) = J M_1(\lambda)^{-1} J M_1(\lambda)
= \begin{pmatrix} u'(1) & u(1) \\ v'(1) & v(1) \end{pmatrix} \begin{pmatrix} v(1) & u(1) \\ v'(1) & u'(1) \end{pmatrix}
= \begin{pmatrix} v u' + u v' & 2 u u' \\ 2 v v' & v u' + u v' \end{pmatrix}_{t=1}.
\]
Evaluating $F(\lambda, \gamma) := y'(2) - i\gamma y(2)$ yields $2v(1)v'(1) + i\gamma(vu' + uv') - i\gamma(vu' + uv') - (i\gamma)^2 (2u(1)u'(1)) = C(\lambda) + \gamma^2 B(\lambda)$ (formalized as \texttt{pt\_transfer}).

Because $H_\gamma$ is a regular separated boundary value problem on $[-1, 1]$, its resolvent is compact. At any eigenvalue $\lambda_0$, the geometric eigenspace is one-dimensional, spanned by $y(\cdot; \lambda_0)$. Differentiating $-(y_\lambda)'' + V(t-1)y_\lambda = \lambda y_\lambda$ with respect to $\lambda$ at $\lambda_0$ gives $(-d^2/dt^2 + V(t-1) - \lambda_0)\partial_\lambda y = y$ with $\partial_\lambda y(0) = \partial_\lambda y'(0) = 0$ and $(\partial_\lambda y)'(2) - i\gamma \partial_\lambda y(2) = \partial_\lambda F(\lambda_0, \gamma)$. Any solution $w$ of $(H_\gamma - \lambda_0)w = y$ satisfies $w'(0) - i\gamma w(0) = 0$ and hence differs from $\partial_\lambda y$ by a scalar multiple $c y$, giving $w'(2) - i\gamma w(2) = \partial_\lambda F(\lambda_0, \gamma)$. Therefore, if $\partial_\lambda F(\lambda_0, \gamma) \ne 0$, no $w \in \mathcal{D}(H_\gamma)$ satisfies $(H_\gamma - \lambda_0)w = y$, so $\lambda_0$ is algebraically simple; conversely, if $\partial_\lambda F(\lambda_0, \gamma) = 0$, then $\partial_\lambda y$ itself satisfies both boundary conditions and thus belongs to $\mathcal{D}(H_\gamma)$ as a generalized eigenvector satisfying $(H_\gamma - \lambda_0)\partial_\lambda y = y \ne 0$.

(2) Because $V$ is even, Dirichlet eigenfunctions on $[-1, 1]$ ($u(0) = 0$ at the left wall $t = 0$) alternate by parity at the center $t = 1$: for odd $n = 1, 3, 5, \dots$, the eigenfunction is even about $x = 0$, so $u'(1) = 0$; for even $n = 2, 4, 6, \dots$, it is odd about $x = 0$, so $u(1) = 0$. In either case $B(D_n) = 2 u(1) u'(1) = 0$, so $F(D_n, \gamma) = C(D_n) = 2 v(1) v'(1)$ independently of $\gamma$. At $\lambda = D_n$, Lemma \ref{lem.energy} gives $E(1) = u'(1)v'(1) + q(1)u(1)v(1) > 0$, while Lemma \ref{lem.identities} gives $v(1)u'(1) - u(1)v'(1) = 1$, and Rayleigh-quotient positivity for nonconstant $V$ gives $D_n \ge D_1 > \min_{[-1, 1]} V = V(0)$, so $q(1) = D_n - V(0) > 0$. Applying \texttt{dirichlet\_sign}:
\begin{itemize}
\item For even $n$: $u(1) = 0$ forces $v(1)u'(1) = 1$ and $u'(1)v'(1) = E(1) > 0$, so $C(D_n) = 2 E(1) / u'(1)^2 > 0$.
\item For odd $n$: $u'(1) = 0$ forces $u(1)v'(1) = -1$ and $q(1)u(1)v(1) = E(1) > 0$, so $C(D_n) = -2 E(1) / (q(1)u(1)^2) < 0$.
\end{itemize}
Thus $\mathrm{sgn}\, F(D_n, \gamma) = (-1)^n$ for every $n \ge 1$ and $\gamma \in \mathbb{R}$. Finally, if $\lambda < V(0) = \min V$, then $q(t) < 0$ on $[0, 1]$, so $u'' = -q u > 0$ and $v'' = -q v > 0$ on $(0, 1]$ imply $u(1) > 0$, $u'(1) > 1$, $v(1) > 1$, and $v'(1) > 0$, giving $B(\lambda) > 0$, $C(\lambda) > 0$, and $F(\lambda, \gamma) > 0$.
\end{proof}
```

Thus the reflected transfer determinant $F(\lambda, \gamma)$ alternates sign strictly across every Dirichlet eigenvalue independently of $\gamma$, setting up the Rouché root-counting argument in the next subsection.

<!-- statement
id: lem-transfer
label: PROVED
certificate: [results/sympy_exact.txt, results/c99_cert_O2.txt]
-->

## Volterra asymptotics, Rouché exhaustion, and proof of Theorem 1.1 {#sec.interlacing.proof}

We now complete the proof of Theorem \ref{thm.main}.

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm.main}]
Fix $\gamma \in \mathbb{R}$. By Lemma \ref{lem.transfer}(2), $F(\lambda, \gamma) > 0$ for $\lambda < V(0)$ and $\mathrm{sgn}\, F(D_n, \gamma) = (-1)^n$ for all $n \ge 1$. By the intermediate value theorem, $F(\cdot, \gamma)$ has at least one real root in $(-\infty, D_1)$ and at least one real root in each open Dirichlet gap $(D_n, D_{n+1})$ for $n \ge 1$.

To exclude non-real roots and higher multiplicities, write $\lambda = k^2$ ($k \in \mathbb{C}$) and recast $y'' + k^2 y = V(t - 1)y$ on $[0, 1]$ in Volterra integral form:
\[
\begin{aligned}
v(t) &= \cos(kt) + \int_0^t \frac{\sin k(t - s)}{k} V(s - 1) v(s)\,ds, \\
u(t) &= \frac{\sin(kt)}{k} + \int_0^t \frac{\sin k(t - s)}{k} V(s - 1) u(s)\,ds.
\end{aligned}
\]
Put $M_V := \max_{[-1, 1]} |V|$. Using $|\sin(k\tau)/k| \le c_1 e^{|\mathrm{Im}\,k|\tau} / (1 + |k|)$ and $|\cos(k\tau)| \le e^{|\mathrm{Im}\,k|\tau}$ uniformly for $|k| \ge 1$ and $\tau \in [0, 1]$, standard Picard iteration on $[0, 1]$ yields a constant $K_V > 0$ depending only on $M_V$ such that for $|k| \ge 1$ and $t \in [0, 1]$,
\[
|v(t) - \cos(kt)| \le \frac{K_V e^{t|\mathrm{Im}\,k|}}{|k|}, \quad |v'(t) + k\sin(kt)| \le K_V e^{t|\mathrm{Im}\,k|},
\]
\[
\left|u(t) - \frac{\sin(kt)}{k}\right| \le \frac{K_V e^{t|\mathrm{Im}\,k|}}{|k|^2}, \quad |u'(t) - \cos(kt)| \le \frac{K_V e^{t|\mathrm{Im}\,k|}}{|k|}.
\]
Consequently, $C(k^2) = 2v(1)v'(1) = -k\sin(2k) + O(e^{2|\mathrm{Im}\,k|})$ and $B(k^2) = 2u(1)u'(1) = \frac{\sin(2k)}{k} + O(e^{2|\mathrm{Im}\,k|}/|k|^2)$, so for fixed $\gamma \in \mathbb{R}$,
\[
F(k^2, \gamma) = -k \sin(2k) + O_\gamma(e^{2|\mathrm{Im}\,k|}) \qquad (|k| \to \infty).
\]
Choose radii $R_N := (N + \frac{1}{2})\frac{\pi}{2}$ for integers $N \ge 1$. On the circle $|k| = R_N$: if $|\mathrm{Im}\,k| \ge 1$, then $|\sin(2k)| \ge \sinh(2|\mathrm{Im}\,k|) \ge \frac{1 - e^{-4}}{2} e^{2|\mathrm{Im}\,k|}$; if $|\mathrm{Im}\,k| < 1$, then $2|\mathrm{Re}\,k| = 2\sqrt{R_N^2 - (\mathrm{Im}\,k)^2} = (N + \frac{1}{2})\pi + O(1/N)$, which stays uniformly bounded away from $\pi\mathbb{Z}$ for large $N$, so $|\sin(2k)| \ge |\sin(2\mathrm{Re}\,k)| \ge \frac{1}{2}$ while $e^{2|\mathrm{Im}\,k|} \le e^2$. Thus there is a uniform constant $c_0 > 0$ such that $|\sin(2k)| \ge c_0 e^{2|\mathrm{Im}\,k|}$ on $|k| = R_N$ for all large $N$. It follows that $|F(k^2, \gamma) - (-k\sin(2k))| < |k\sin(2k)|$ on $|\lambda| = R_N^2$ for all sufficiently large $N$.

Note that $g_0(\lambda) := -k\sin(2k)$ is an entire function of $\lambda = k^2$ (since $k\sin(2k) = 2k^2 \prod_{m=1}^\infty (1 - 4k^2/(m\pi)^2)$) whose zeros inside $|\lambda| < R_N^2$ are precisely the simple zero $\lambda = 0$ and the $N$ simple zeros $\lambda = (m\pi/2)^2$ ($1 \le m \le N$), giving exactly $N + 1$ zeros counted with multiplicity. By Rouché's theorem, $F(\lambda, \gamma)$ also has exactly $N + 1$ zeros counted with multiplicity inside $|\lambda| < R_N^2$. Meanwhile, minimax perturbation by bounded $V$ gives $D_n = (n\pi/2)^2 + O(1)$, so $D_N < R_N^2 < D_{N+1}$ and $R_N^2 > |V(0)|$ for large $N$. At $\lambda = R_N^2$, the Volterra estimate gives $\mathrm{sgn}\, F(R_N^2, \gamma) = \mathrm{sgn}(-R_N \sin((N + \frac{1}{2})\pi)) = (-1)^{N+1}$, opposite to $\mathrm{sgn}\, F(D_N, \gamma) = (-1)^N$, forcing an $(N+1)$-st distinct real zero of $F(\cdot, \gamma)$ in $(D_N, R_N^2)$ alongside the $N$ distinct real zeros in $(-\infty, D_1)$ and $(D_1, D_2), \dots, (D_{N-1}, D_N)$. Since $N + 1$ distinct real zeros exhaust the Rouché count of $N + 1$, every zero of $F(\cdot, \gamma)$ inside $|\lambda| < R_N^2$ is real, algebraically simple ($\partial_\lambda F \ne 0$ by Lemma \ref{lem.transfer}(1)), and unique in its Dirichlet interval. Letting $N \to \infty$ proves Theorem \ref{thm.main}(1).

For Theorem \ref{thm.main}(2), since $\lambda_n(\gamma)$ is simple ($\partial_\lambda F(\lambda_n(\gamma), \gamma) \ne 0$), the implicit function theorem shows that $\lambda_n$ is a smooth function of $s := \gamma^2 \ge 0$ with derivative $d\lambda_n/ds = -B(\lambda_n)/\partial_\lambda F(\lambda_n, \gamma)$. Because $F(-\infty, \gamma) > 0$ and $\mathrm{sgn}\, F(D_n, \gamma) = (-1)^n$ with a unique simple root $\lambda_n(\gamma)$ in $(-\infty, D_1)$ ($n = 1$) or $(D_{n-1}, D_n)$ ($n \ge 2$), we have $\mathrm{sgn}\, \partial_\lambda F(\lambda_n(\gamma), \gamma) = (-1)^n$ for every $n \ge 1$. On the other hand, differentiating $-u'' + V(t-1)u = \lambda u$ with respect to $\lambda$ gives $\dot{u}'' + q \dot{u} = -u$ with $\dot{u}(0) = \dot{u}'(0) = 0$, whence $(u'\dot{u} - u\dot{u}')' = u^2$ and
\[
u'(1)\dot{u}(1) - u(1)\dot{u}'(1) = \int_0^1 u(t)^2\,dt > 0.
\]
Hence at each Dirichlet level $D_m$ (where $u'(1) = 0$ for odd $m$ and $u(1) = 0$ for even $m$), $B'(D_m) = 2(u'(1)\dot{u}(1) + u(1)\dot{u}'(1)) = (-1)^m \cdot 2\int_0^1 u(t)^2\,dt \ne 0$. Because $B$ vanishes only at $\{D_m\}_{m=1}^\infty$ and $B(\lambda) > 0$ for $\lambda < V(0)$, $B$ alternates sign across each $D_m$: $B > 0$ on $(-\infty, D_1)$ and $\mathrm{sgn}\, B(\lambda) = (-1)^{n-1}$ on $(D_{n-1}, D_n)$ for all $n \ge 2$. Therefore $-B(\lambda_n)/\partial_\lambda F(\lambda_n, \gamma) > 0$ for every $n \ge 1$ and $\gamma \in \mathbb{R}$, proving strict monotonicity in $\gamma^2$. Finally, as $\gamma^2 \to \infty$, $\lambda_n(\gamma)$ increases monotonically in $[\lambda_n(0), D_n)$ to a limit $\lambda_n^* \le D_n$ satisfying $B(\lambda_n^*) = \lim_{\gamma^2 \to \infty} (-C(\lambda_n(\gamma))/\gamma^2) = 0$; since $D_n$ is the sole zero of $B$ in $[\lambda_n(0), D_n]$, we conclude $\lim_{\gamma^2 \to \infty} \lambda_n(\gamma) = D_n$.
\end{proof}
```

Note that if $V$ is constant ($V \equiv c$), then $E(t) \equiv 0$, $B(\lambda) = \frac{\sin(2k)}{k}$, and $C(\lambda) = -k\sin(2k)$ with $k = \sqrt{\lambda - c}$, recovering the Jordan-block collisions at $\gamma = \pm n\pi/2$ ($\lambda = c + (n\pi/2)^2$). Nonconstancy and convexity are therefore both essential.

# Sharpness via Concave PT-Breaking {#sec.concave}

We now prove Theorem \ref{thm.concave}, demonstrating that reversing the convexity sign of $V$ destroys reality immediately at $\gamma = \pi/2$.

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm.concave}]
Let $V = \epsilon W$ with $W \in C([-1, 1])$ even, fix $n \ge 1$, put $k := n\pi/2$, and set $\lambda = k^2 + d$ near $k^2$. Solving $y'' + k^2 y = (\epsilon W(t-1) - d) y$ on $[0, 1]$ by one Volterra iteration around the free pair $v_0(t) = \cos(kt)$, $u_0(t) = \sin(kt)/k$ gives
\[
\delta v(1) = \int_0^1 \frac{\sin k(1-s)}{k} \bigl(\epsilon W(s-1) - d\bigr)\cos(ks)\,ds + O((|\epsilon|+|d|)^2),
\]
\[
\delta v'(1) = \int_0^1 \cos k(1-s) \bigl(\epsilon W(s-1) - d\bigr)\cos(ks)\,ds + O((|\epsilon|+|d|)^2),
\]
and analogously for $\delta u(1), \delta u'(1)$ with $\cos(ks)$ replaced by $\sin(ks)/k$. At $\gamma = k$, $F = 2(v_0 + \delta v)(v_0' + \delta v') + k^2 \cdot 2(u_0 + \delta u)(u_0' + \delta u')$. Because $u_0(1) = \sin(n\pi/2)/k$, $u_0'(1) = \cos(n\pi/2)$, $v_0(1) = \cos(n\pi/2)$, and $v_0'(1) = -k\sin(n\pi/2)$, notice that for odd $n$ ($v_0(1) = u_0'(1) = 0$, $v_0'(1) = -k (-1)^{(n-1)/2}$, $u_0(1) = (-1)^{(n-1)/2}/k$) and for even $n$ ($v_0'(1) = u_0(1) = 0$, $v_0(1) = (-1)^{n/2}$, $u_0'(1) = (-1)^{n/2}$), setting $r := \sqrt{k^2 + d}$, the exact free determinant is $F_{\mathrm{free}}(k^2 + d, k) = -d \sin(2r)/r = (-1)^{n+1} d^2/k^2 + O(d^3)$. For the $O(\epsilon)$ linear perturbation at $d = 0$, combining the four integrals via $\sin k(1-s)\cos(ks) + \cos k(1-s)\sin(ks) = \sin k$ and trigonometric sum-to-product identities at $2k = n\pi$ gives the exact first-variation kernel $2\cos(2k(1-s))$:
\[
\begin{aligned}
\bigl(2 v_0'(1) \delta v(1) &+ 2 v_0(1) \delta v'(1) + 2 k^2 u_0'(1) \delta u(1) + 2 k^2 u_0(1) \delta u'(1)\bigr)\Big|_{d=0} \\
&= 2\epsilon \int_0^1 W(s - 1) \cos\bigl(n\pi(1 - s)\bigr)\,ds + O(\epsilon^2).
\end{aligned}
\]
Substituting $x = 1 - s \in [0, 1]$ and using evenness $W(-x) = W(x)$ yields the expansion
\[
(-1)^n F\!\left(k^2 + d,\; k\right)
= -\frac{d^2}{k^2} + 2\epsilon (-1)^n \int_0^1 W(x)\cos(n\pi x)\,dx + O(|d|^3 + |\epsilon d| + \epsilon^2).
\]
Now assume $W$ is nonconstant, even, and concave on $[-1, 1]$. Then $W$ is nonincreasing and concave on $[0, 1]$ with $W(1) < W(0)$ and $W' \le 0$ a.e. (strictly negative on a set of positive measure in $(0, 1)$). Integrating by parts at $n = 1$ ($k = \pi/2$) gives
\[
\int_0^1 W(x)\cos(\pi x)\,dx = -\frac{1}{\pi} \int_0^1 W'(x)\sin(\pi x)\,dx > 0,
\]
since $\sin(\pi x) > 0$ on $(0, 1)$. Thus the signed $\epsilon$-coefficient at $n = 1$ is $-2\epsilon \int_0^1 W(x)\cos(\pi x)\,dx < 0$. Rescaling $d = \sqrt{\epsilon}\,\eta$ reduces $(-1) F((\pi/2)^2 + d, \pi/2) = 0$ to $-\eta^2/(\pi/2)^2 - 2\int_0^1 W(x)\cos(\pi x)\,dx + O(\sqrt{\epsilon}) = 0$, which by the implicit function theorem has two simple complex conjugate roots $\eta_\pm = \pm i \frac{\pi}{2} \sqrt{2 \int_0^1 W(x)\cos(\pi x)\,dx} + O(\sqrt{\epsilon})$ for all sufficiently small $\epsilon > 0$.
\end{proof}
```

Figure 2 displays this sharp convex-versus-concave dichotomy at $\gamma = \pi/2$ and illustrates how $F(\lambda, \gamma) = C(\lambda) + \gamma^2 B(\lambda)$ pivots cleanly through $(D_2, C(D_2))$ for $V(x) = |x|$ despite the vanishing cosine Fourier coefficient $\int_0^1 |x|\cos(2\pi x)\,dx = 0$.

![Convex immunity versus concave PT-breaking and zero-Fourier pivot behavior. Panel (a) compares $\max |\mathrm{Im}\,\lambda|$ among the six lowest finite-difference eigenvalues ($N = 220$) at $\gamma = \pi/2$ as a function of $\epsilon \in \lbrack 0, 0.05 \rbrack$: convex $V = \epsilon x^2$ maintains $\mathrm{Im}\,\lambda \equiv 0$, whereas concave $W = \epsilon(1 - x^2)$ breaks immediately along the dashed leading curve $\sqrt{\epsilon}$. Panel (b) plots $F(\lambda, \gamma) = C(\lambda) + \gamma^2 B(\lambda)$ for $V(x) = |x|$ on $\lambda \in \lbrack 2.4, 11.6 \rbrack$ around the zero-Fourier Dirichlet level $D_2 \approx 10.37$, showing all four curves pivoting through the fixed positive point $(D_2, C(D_2)) \approx (10.37, 0.0075)$ while their simple roots $\lambda_2(\gamma)$ advance monotonically toward $D_2$.](figures/fig2_convex_vs_concave_breaking.pdf)

<!-- audio-description
Two-panel figure. Panel (a) plots max |Im lambda| among the six lowest finite-difference eigenvalues at gamma = pi/2 against epsilon in [0, 0.05]: the blue curve for convex V = eps x^2 stays identically at zero, while the red curve for concave W = eps(1 - x^2) rises immediately along the dashed square-root(eps) curve up to 0.2236 at eps = 0.05. Panel (b) plots F(lambda, gamma) for V(x) = |x| on [2.4, 11.6] near D_2 = 10.37 for gamma = 0, pi/2, pi, and 4: all four curves cross cleanly through the fixed red pivot dot at (10.37, +0.0075) while all four roots lambda_2(gamma) in (D_1, D_2) advance monotonically rightward toward D_2.
-->

These numerical observations match the analytic breaking threshold and pivot sign proved in Theorem 1.3 and Lemma 3.1.

# Formal Verification and Numerical Certification {#sec.verif}

## Standalone Lean 4.36.0 library and `Challenge.lean` audit {#sec.verif.lean}

The directory lean/ contains a standalone, zero-Mathlib Lean 4.36.0 library (module PtRobinConvex, built using only Lean's built-in ordered-field and commutative-ring typeclasses under Lean.Grind) verifying the conditional algebraic and comparison core of Theorems \ref{thm.main}, Lemma \ref{lem.energy}, and Lemma \ref{lem.transfer}. Running lake build, lake env lean AxiomsCheck.lean, and lake env leanchecker PtRobinConvex on Harbor exits with status 0, zero sorry in PtRobinConvex, and only the standard axioms propext, Classical.choice, and Quot.sound (archived in results/lean_check.txt). Separately, lean/Challenge.lean is a compact 80-line statement-audit file declaring the five theorem signatures with sorry stubs outside the PtRobinConvex import graph and importing only Init; compiler-checked signature equivalence against PtRobinConvex is verified via lean-challenge-check. The five Lean theorems formalize conditional ordered-field and commutative-ring deductions in which derivative functions act as abstract symbols and the hypotheses supply Wronskian growth from positive derivatives, quotient monotonicity, initial limit control, boundary slopes, and integral monotonicity (pointwise assumptions correspond to taking a nonincreasing representative agreeing a.e. with $q'$). Table \ref{tab:lean} summarizes these five formalized theorems; concrete real-analysis calculus ($AC([0, 1])$, ODE instantiation, Sturm nodal indexing, Volterra estimates, and Rouché counting) resides in Sections \ref{sec.energy}--\ref{sec.concave}.

```{=latex}
\needspace{14\baselineskip}
```

| Theorem name | Module | Mathematical role verified in Lean 4 |
|:------------------------------------------|:------------------|:--------------------------------------|
| reflected\_wronskian\_pos | Reflected.lean | Wronskian positivity $p'm - pm' > 0$ on $(0, L]$ |
| reflected\_lobe\_dominates | Reflected.lean | Reflected dominance $p > m$ on $(0, L)$ and $p(L) > 0$ |
| reflected\_energy\_no\_first\_zero | Reflected.lean | Concave energy bound $e_R(L) \ge e_L(L) > 0$ excluding first zero |
| dirichlet\_sign | Transfer.lean | Exact sign $2vv' > 0$ ($u=0$) and $2vv' < 0$ ($u'=0$) |
| pt\_transfer | Transfer.lean | Unimodularity $\det T = 1$ and $F = 2vv' + \gamma^2(2uu')$ over $\mathbb{C}$ |

: Audited Lean 4.36.0 theorems in PtRobinConvex and lean/Challenge.lean. \label{tab:lean}

Every Lean signature in Table \ref{tab:lean} is compiler-matched against the compact statement-audit file lean/Challenge.lean.

## SymPy, 50-digit mpmath, DOP853, and zero-direct-libm C99 checks {#sec.verif.num}

All symbolic identities S1 to S5 (Wronskian invariance, product ODE $z'' + 4qz = 2E$, reflected Wronskian derivative, transfer matrix determinant $F = C + \gamma^2 B$, and free-resonance Taylor expansion plus the first-variation potential kernel $2\cos(2k(1-s))$) are verified to exact zero residual in SymPy (code/verify_pt_robin.py, archived in results/sympy_exact.txt). In addition, independent 50-digit mpmath integrations at $\lambda = 15$ (checking $W(1)$ to $|W - 1| \le 10^{-45}$ against threshold $10^{-40}$ and 19 interior samples plus $t = 1$ via $t_k = k/20$ for $k = 1, \dots, 20$ across three potentials $x^2$, $|x|$, and $20(|x|-0.5)_+$, plus $D_1\dots D_6$ on $|x|$ and $W = \epsilon(1 - x^2)$ breaking at $\gamma = \pi/2$) and binary64 DOP853 integrations across all six even convex potentials ($x^2$, $20x^4$, $10\cosh(2x)$, $|x|$, $20(|x|-0.5)_+$, and $200(|x|-0.7)_+$, achieving $|W - 1| < 10^{-12}$ throughout) check $E(t) > 0$ on sample grids, strict lobe inequalities $L_- < L_+$ and $p > m$ on the first complete negative lobe per case (within $10^{-11}$ floating-point slack, with $\min(E_+ - E_-) > -10^{-12}$), and strict interlacing across $\gamma \in \{0, \pi/2, \pi, 5\}$ on three potentials ($x^2$, $|x|$, and $20(|x|-0.5)_+$) under Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1, SymPy 1.14.0, and mpmath 1.3.0 (results/mpmath_crosscheck.txt and results/boundary_scan.txt).

To supplement the analytic proof with machine-checked binary64 interval arithmetic on $V(x) = x^2$ and $V(x) = |x|$, code/cert_pt_robin.c and code/iv_pt_robin.h implement a degree-16 Taylor-Picard interval integrator (32 steps on $[0, 1]$) under x86-64 SSE MXCSR RC = +infinity directed rounding, compiled with strict flags (-std=c99 -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -mno-80387 -fno-builtin -fno-math-errno). Disassembly and ELF audits confirm FMA = 0, hwsqrt = 0, x87 = 0, and zero direct ELF dependencies on libm (readelf -d) across all seven builds: GCC 13.3.0 (-O0, -O2, UBSan+ASan), GCC 15.2.0 (-O0, -O2, UBSan+ASan), and Clang 21.1.8 (-O2), with ldd also confirming zero transitive libm linkage on the five non-sanitizer builds (the two UBSan+ASan binaries load libm only transitively via sanitizer runtimes), all seven builds producing byte-identical stdout (results/c99_cert_O2.txt). The certifier checks containment $1 \in [W(1)]$, checks $[E(t_k)] > 0$ at all 32 step endpoints $t_k = k/32$ (since $E(0) = 0$ by continuity), establishes root existence inside opposite-sign Dirichlet and Robin brackets (with mode indexing from $0 \le V \le 1$ and variational bounds, and uniqueness from Theorem \ref{thm.main}), and rejects four paired negative-control sabotage mutants (flipped potential concavity, inverted $(-1)^n C(D_n)$ sign, dropped $\gamma^2 B$ transfer term, and MXCSR RC = -infinity rounding fault) against the passing unsabotaged control (4/4 pass). Table \ref{tab:c99} records representative certified Dirichlet and $C(D_n)$ enclosures together with 5-decimal approximate Robin eigenvalues.

| Potential $V(x)$ | $n$ | $D_n$ enclosure | $C(D_n)$ enclosure | $\approx \lambda_n(0)$ | $\approx \lambda_n(5)$ |
|:---|:---:|:---|:---|:---:|:---:|
| $x^2$ | 1 | $[2.59691966, 2.59691967]$ | $[-0.3984246, -0.3984245]$ | $0.32494$ | $2.55663$ |
| $x^2$ | 2 | $[10.1511640, 10.1511641]$ | $[0.1061930, 0.1061931]$ | $3.00000$ | $10.08681$ |
| $x^2$ | 3 | $[22.5176515, 22.5176516]$ | $[-0.0462353, -0.0462350]$ | $10.26007$ | $22.24560$ |
| $x^2$ | 4 | $[39.7993930, 39.7993931]$ | $[0.0256933, 0.0257740]$ | $22.56451$ | $26.19215$ |
| $|x|$ | 1 | $[2.76268225, 2.76268226]$ | $[-0.3976667, -0.3976665]$ | $0.49167$ | $2.72281$ |
| $|x|$ | $2^*$ | $[10.3685071, 10.3685072]$ | $[0.0075074, 0.0075075]$ | $3.16793$ | $10.36388$ |
| $|x|$ | 3 | $[22.6851141, 22.6851142]$ | $[-0.0446032, -0.0446030]$ | $10.37620$ | $22.41136$ |
| $|x|$ | $4^*$ | $[39.9787447, 39.9787448]$ | $[0.0004681, 0.0004884]$ | $22.73018$ | $26.25223$ |

: Outward-rounded decimal enclosures of $D_n$ and $C(D_n)$ containing the archived IEEE-754 hexadecimal brackets in results/c99_cert_O2.txt, alongside 5-decimal approximate Robin eigenvalues $\approx \lambda_n(0), \lambda_n(5)$ (exact hex brackets archived in the receipt). Asterisk ($2^*, 4^*$) denotes resonant zero-Fourier-coefficient modes of $|x|$ where $\int_0^1 |x|\cos(n\pi x)\,dx = 0$. \label{tab:c99}

All tabulated intervals satisfy outward directed-rounding containment and strict Dirichlet interlacing across every tested coupling.

# Concluding remarks {#sec.conclusions}

We have proved that for every continuous, nonconstant, even, convex real potential $V$ on $[-1, 1]$, the one-dimensional $\mathcal{PT}$-symmetric Robin Schrödinger operator $H_\gamma$ exhibits complete immunity to $\mathcal{PT}$-symmetry breaking across all $\gamma \in \mathbb{R}$: its entire spectrum is strictly real and algebraically simple, strictly increasing in $\gamma^2$, and strictly interlacing the Dirichlet spectrum $D_1 < D_2 < \cdots$, even at resonant modes with vanishing cosine Fourier coefficients. Convexity is sharp, as any continuous, nonconstant, even concave perturbation $V = \epsilon W$ breaks $\mathcal{PT}$ symmetry immediately at $\gamma = \pi/2$ for sufficiently small $\epsilon > 0$. The results apply to one-dimensional even convex potentials on bounded intervals under symmetric imaginary Robin boundary conditions $u'(\pm 1) = i\gamma u(\pm 1)$.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/pt-robin-convex-global-reality (DOI: 10.5281/zenodo.25798715). Directory lean contains the standalone zero-sorry Lean 4.36.0 library PtRobinConvex together with AxiomsCheck.lean (kernel output archived in results/lean_check.txt) and the compact statement-audit stub file Challenge.lean. Directory code contains the SymPy, boundary-scan, 50-digit mpmath (three potentials), and binary64 DOP853 (six potentials for energy/lobe checks and three for interlacing) verification suite (verify_pt_robin.py, verified under Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1, SymPy 1.14.0, and mpmath 1.3.0) together with the zero-direct-libm C99 interval certifier (iv_pt_robin.h, cert_pt_robin.c, and replay_c99.py), whose receipts are archived in results/sympy_exact.txt, results/boundary_scan.txt, results/mpmath_crosscheck.txt, and results/c99_cert_O2.txt. Directory figures contains make_figures.py, and executing bash verify.sh replays the checks and verifies results/SHA256SUMS.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to David Krejčiřík, Hynek Bíla, and Miloslav Znojil, whose exact analysis of the free $\mathcal{PT}$-symmetric Robin box in *Closed formula for the metric in the Hilbert space of a PT-symmetric model* [KBZ06] motivated this study of convex potential regularization, and to Jonathan Rohleder for the symmetric Neumann-Dirichlet eigenvalue comparisons in [Roh21].

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Qwen (Alibaba) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, Lean 4 formalization, C99 verification, figures, literature search and drafting.

# References {#sec.references .unnumbered}

**[BB98]** C. M. Bender and S. Boettcher, *Real Spectra in Non-Hermitian Hamiltonians Having PT Symmetry*, Phys. Rev. Lett. **80** (1998), 5243-5246, doi:10.1103/PhysRevLett.80.5243.

**[BK08]** D. Borisov and D. Krejčiřík, *PT-Symmetric Waveguides*, Integral Equations Operator Theory **62** (2008), 489-515, arXiv:0707.3039, doi:10.1007/s00020-008-1634-1.

**[DDT01]** P. Dorey, C. Dunning, and R. Tateo, *Spectral equivalences, Bethe ansatz equations, and reality properties in PT-symmetric quantum mechanics*, J. Phys. A **34** (2001), 5679-5704, doi:10.1088/0305-4470/34/28/305.

**[HKS11]** H. Hernandez-Coronado, D. Krejčiřík, and P. Siegl, *Perfect transmission scattering as a PT-symmetric spectral problem*, Phys. Lett. A **375** (2011), 2149-2152, arXiv:1011.4281, doi:10.1016/j.physleta.2011.04.021.

**[KBZ06]** D. Krejčiřík, H. Bíla, and M. Znojil, *Closed formula for the metric in the Hilbert space of a PT-symmetric model*, J. Phys. A **39** (2006), 10143-10153, arXiv:math-ph/0604055, doi:10.1088/0305-4470/39/32/S15.

**[Kre08]** D. Krejčiřík, *Calculation of the metric in the Hilbert space of a PT-symmetric model via the spectral theorem*, J. Phys. A **41** (2008), 244012, arXiv:0707.1781, doi:10.1088/1751-8113/41/24/244012.

**[KS10]** D. Krejčiřík and P. Siegl, *PT-symmetric models in curved manifolds*, J. Phys. A **43** (2010), 485204, arXiv:1001.2988, doi:10.1088/1751-8113/43/48/485204.

**[MSV17]** B. Mityagin, P. Siegl, and J. Viola, *Differential operators admitting various rates of spectral projection growth*, J. Funct. Anal. **272** (2017), 3129-3175, arXiv:1309.3751, doi:10.1016/j.jfa.2016.12.007.

**[Roh21]** J. Rohleder, *Inequalities between Neumann and Dirichlet eigenvalues of Schrödinger operators*, J. Spectr. Theory **11** (2021), 915-933, arXiv:1907.02316, doi:10.4171/jst/361.
