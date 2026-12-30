#!/usr/bin/env python3
"""Generate publication-grade vector PDF/PNG figures for W12-B6:
Strict Dirichlet Interlacing and Global Real Simplicity for 1D PT-Symmetric
Robin Boxes with Even Convex Potentials.

Outputs:
  figures/fig1_lobe_energy_and_interlacing.pdf (and .png)
  figures/fig2_convex_vs_concave_breaking.pdf (and .png)
  intro/figures/fig1_pt_robin_overview.pdf (and .png)
"""
import math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.linalg import eigh, eig
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = Path(__file__).resolve().parent
INTRO_FIG_DIR = ROOT / "intro" / "figures"
INTRO_FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.labelsize": 10.0,
    "axes.titlesize": 10.0,
    "legend.fontsize": 7.8,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def solve_uv_half(Vs, lam, dense=False):
    def rhs(t, y):
        q = lam - Vs(t)
        return [y[1], -q * y[0], y[3], -q * y[2]]
    return solve_ivp(rhs, [0.0, 1.0], [0.0, 1.0, 1.0, 0.0],
                     method="DOP853", rtol=1e-9, atol=1e-11,
                     dense_output=dense)


def F_char(Vs, lam, gamma):
    sol = solve_uv_half(Vs, lam, dense=False)
    u, up, v, vp = sol.y[:, -1]
    B = 2.0 * u * up
    C = 2.0 * v * vp
    return C + (gamma ** 2) * B, B, C


def dirichlet_eigs(Vs, n_max=5):
    N_fd = 250
    h = 1.0 / N_fd
    t_grid = np.linspace(0.0, 1.0, N_fd + 1)
    V_vec = np.array([Vs(t) for t in t_grid])
    H_odd = np.diag(2.0 / h ** 2 + V_vec[1:-1]) + np.diag([-1.0 / h ** 2] * (N_fd - 2), 1) + np.diag([-1.0 / h ** 2] * (N_fd - 2), -1)
    ev_odd = eigh(H_odd, eigvals_only=True, subset_by_index=[0, n_max])
    K = np.zeros((N_fd, N_fd))
    M = np.zeros((N_fd, N_fd))
    for i in range(N_fd):
        if i == 0:
            K[0, 0] += 1.0 / h + (h / 3.0) * Vs(0.5 * h)
            M[0, 0] += h / 3.0
        else:
            xm = 0.5 * (t_grid[i] + t_grid[i + 1])
            K[i - 1:i + 1, i - 1:i + 1] += (1.0 / h) * np.array([[1.0, -1.0], [-1.0, 1.0]]) + (h / 6.0) * Vs(xm) * np.array([[2.0, 1.0], [1.0, 2.0]])
            M[i - 1:i + 1, i - 1:i + 1] += (h / 6.0) * np.array([[2.0, 1.0], [1.0, 2.0]])
    ev_even = eigh(K, M, eigvals_only=True, subset_by_index=[0, n_max])
    eigs_D = []
    for guess in ev_even[:n_max]:
        r = brentq(lambda l: solve_ivp(lambda t, y: [y[1], -(l - Vs(t)) * y[0]], [0, 1], [0.0, 1.0], method="DOP853", rtol=1e-11, atol=1e-13).y[1, -1], guess - 0.8, guess + 0.8)
        eigs_D.append(r)
    for guess in ev_odd[:n_max]:
        r = brentq(lambda l: solve_ivp(lambda t, y: [y[1], -(l - Vs(t)) * y[0]], [0, 1], [0.0, 1.0], method="DOP853", rtol=1e-11, atol=1e-13).y[0, -1], guess - 0.8, guess + 0.8)
        eigs_D.append(r)
    eigs_D.sort()
    return eigs_D[:n_max]


def pt_robin_fd(V_func, gamma, N=260):
    x = np.linspace(-1.0, 1.0, N + 1)
    h = 2.0 / N
    H = np.zeros((N + 1, N + 1), dtype=np.complex128)
    for j in range(1, N):
        H[j, j - 1] = -1.0 / h ** 2
        H[j, j] = 2.0 / h ** 2 + V_func(x[j])
        H[j, j + 1] = -1.0 / h ** 2
    H[0, 0] = 2.0 / h ** 2 + (2.0 / h) * 1j * gamma + V_func(x[0])
    H[0, 1] = -2.0 / h ** 2
    H[N, N - 1] = -2.0 / h ** 2
    H[N, N] = 2.0 / h ** 2 - (2.0 / h) * 1j * gamma + V_func(x[N])
    return sorted(eig(H, right=False), key=lambda z: z.real)[:6]


def make_fig1():
    Vs_abs = lambda t: abs(t - 1.0)
    lam = 15.0
    sol = solve_uv_half(Vs_abs, lam, dense=True)
    ts = np.linspace(0.0, 1.0, 1000)
    u, up, v, vp = sol.sol(ts)
    q = lam - np.abs(ts - 1.0)
    z = u * v
    E = up * vp + q * z

    # Locate first positive and negative lobes of z
    idx = np.where(z[:-1] * z[1:] <= 0)[0]
    zeros = [0.0]
    for i in idx:
        if ts[i] > 1e-3:
            r = brentq(lambda t: sol.sol(t)[0] * sol.sol(t)[2], ts[i], ts[i + 1])
            if abs(r - zeros[-1]) > 1e-3:
                zeros.append(r)
    d_pt, a_pt, b_pt = zeros[0], zeros[1], zeros[2]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=200)

    # Panel (a): z(t) and E(t) on [0, 1]
    ax1.axhline(0.0, color="#7f8c8d", lw=0.7, ls="-")
    mask_pos = (ts >= d_pt) & (ts <= a_pt)
    mask_neg = (ts >= a_pt) & (ts <= b_pt)
    ax1.fill_between(ts[mask_pos], 0.0, 4.0 * z[mask_pos], color="#2874a6", alpha=0.14, label=r"Positive lobe $[d, a]$ ($4z$)")
    ax1.fill_between(ts[mask_neg], 0.0, 4.0 * z[mask_neg], color="#b03a2e", alpha=0.14, label=r"Negative lobe $[a, b]$ ($4z$)")
    ax1.plot(ts, 4.0 * z, color="#1b4f72", lw=1.7, label=r"$4z(t) = 4u(t)v(t)$")
    ax1.plot(ts, E, color="#196f3d", lw=1.9, ls="--", label=r"$E(t) = u'v' + q u v > 0$")
    ax1.plot([d_pt, a_pt, b_pt], [0.0, 0.0, 0.0], "o", color="#1b4f72", ms=4.5, zorder=5)
    ax1.annotate(r"$d=0$", xy=(d_pt, 0.0), xytext=(0.025, 0.08), fontsize=8.5)
    ax1.annotate(r"$a$", xy=(a_pt, 0.0), xytext=(a_pt - 0.02, 0.12), fontsize=8.5)
    ax1.annotate(r"$b$", xy=(b_pt, 0.0), xytext=(b_pt + 0.015, 0.10), fontsize=8.5)
    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(-0.68, 0.88)
    ax1.set_xlabel(r"Shifted coordinate $t = x + 1 \in [0, 1]$")
    ax1.set_ylabel(r"Amplitude ($4z(t)$ and $E(t)$)")
    ax1.set_title(r"(a) Reflected lobes and $E(t) > 0$ for $V(x)=|x|$, $\lambda=15$")
    ax1.grid(alpha=0.25, lw=0.5)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92)

    # Panel (b): Strict Dirichlet interlacing & gamma monotonicity on V(x) = |x|
    Ds = dirichlet_eigs(Vs_abs, n_max=4)
    gammas = np.linspace(0.0, 6.0, 45)
    branches = [[] for _ in range(4)]
    for g in gammas:
        r0 = brentq(lambda l: F_char(Vs_abs, l, g)[0], -2.0, Ds[0] - 1e-6)
        branches[0].append(r0)
        for j in range(3):
            rj = brentq(lambda l: F_char(Vs_abs, l, g)[0], Ds[j] + 1e-6, Ds[j + 1] - 1e-6)
            branches[j + 1].append(rj)

    cols = ["#1b4f72", "#b03a2e", "#196f3d", "#8e44ad"]
    for j in range(4):
        ax2.axhline(Ds[j], color=cols[j], ls=":", lw=1.1, alpha=0.85)
        ax2.plot(gammas, branches[j], color=cols[j], lw=1.8, label=rf"$\lambda_{j+1}(\gamma) < D_{j+1} = {Ds[j]:.2f}$")
    ax2.axvline(math.pi / 2, color="#7f8c8d", ls="-.", lw=0.8, alpha=0.7)
    ax2.text(math.pi / 2 + 0.1, 42.5, r"$\gamma = \pi/2$", fontsize=8.0, color="#555555")
    ax2.set_xlim(0.0, 6.0)
    ax2.set_ylim(-0.5, 45.5)
    ax2.set_xlabel(r"PT-Robin boundary parameter $\gamma$")
    ax2.set_ylabel(r"Real eigenvalue $\lambda_n(\gamma)$")
    ax2.set_title(r"(b) Strict interlacing and $\gamma^2$-monotonicity ($V(x)=|x|$)")
    ax2.grid(alpha=0.25, lw=0.5)
    ax2.legend(loc="center right", frameon=True, framealpha=0.92)

    fig.tight_layout(pad=1.1)
    fig.savefig(FIG_DIR / "fig1_lobe_energy_and_interlacing.pdf", bbox_inches="tight", pad_inches=0.06)
    fig.savefig(FIG_DIR / "fig1_lobe_energy_and_interlacing.png", bbox_inches="tight", pad_inches=0.06, dpi=200)
    plt.close(fig)


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=200)

    # Panel (a): Convex V = eps x^2 vs Concave W = eps(1 - x^2) at gamma = pi/2
    eps_grid = np.linspace(0.0, 0.05, 41)
    im_conc = []
    im_conv = []
    for eps in eps_grid:
        if eps == 0.0:
            im_conc.append(0.0)
            im_conv.append(0.0)
        else:
            ev_w = pt_robin_fd(lambda x, e=eps: e * (1.0 - x ** 2), math.pi / 2, N=220)
            ev_v = pt_robin_fd(lambda x, e=eps: e * (x ** 2), math.pi / 2, N=220)
            im_conc.append(max(abs(z.imag) for z in ev_w))
            im_conv.append(max(abs(z.imag) for z in ev_v))

    ax1.plot(eps_grid, np.sqrt(eps_grid), color="#7f8c8d", ls="--", lw=1.4, label=r"Leading asymptotics $\sqrt{\varepsilon}$")
    ax1.plot(eps_grid, im_conc, "o-", color="#b03a2e", lw=1.6, ms=3.4, label=r"Concave $W = \varepsilon(1-x^2)$ ($\mathrm{Im}\,\lambda$)")
    ax1.plot(eps_grid, im_conv, "s-", color="#1b4f72", lw=1.6, ms=3.2, label=r"Convex $V = \varepsilon x^2$ ($\mathrm{Im}\,\lambda \equiv 0$)")
    ax1.set_xlim(0.0, 0.05)
    ax1.set_ylim(-0.012, 0.25)
    ax1.set_xlabel(r"Amplitude $\varepsilon \geq 0$ at $\gamma = \pi/2$")
    ax1.set_ylabel(r"Maximal imaginary part $\max |\mathrm{Im}\,\lambda|$")
    ax1.set_title(r"(a) Sharp convex immunity vs concave PT-breaking")
    ax1.grid(alpha=0.25, lw=0.5)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel (b): Characteristic determinant F(lam, gamma) near zero-Fourier mode D_2 on V=|x|
    Vs_abs = lambda t: abs(t - 1.0)
    Ds = dirichlet_eigs(Vs_abs, n_max=3)
    D2 = Ds[1]
    _, _, C_D2 = F_char(Vs_abs, D2, 0.0)
    lam_grid = np.linspace(2.4, D2 + 1.2, 130)
    bc_grid = [F_char(Vs_abs, float(l), 0.0)[1:] for l in lam_grid]
    g_styles = [
        (0.0, "#1b4f72", "-",  r"$\gamma = 0$ (Neumann)"),
        (math.pi / 2, "#196f3d", "--", r"$\gamma = \pi/2$"),
        (math.pi, "#d35400", "-.", r"$\gamma = \pi$"),
        (4.0, "#8e44ad", ":",  r"$\gamma = 4$"),
    ]
    ax2.axhline(0.0, color="#7f8c8d", lw=0.7)
    ax2.axvline(D2, color="#333333", ls="--", lw=0.9, alpha=0.7)
    for g, col, ls, lab in g_styles:
        F_vals = [C + (g ** 2) * B for B, C in bc_grid]
        ax2.plot(lam_grid, F_vals, color=col, ls=ls, lw=1.7, label=lab)
    ax2.plot([D2], [C_D2], "o", color="#b03a2e", ms=6.0, zorder=6, label=rf"Fixed pivot $(D_2, C(D_2)) = ({D2:.2f}, {C_D2:.4f})$")
    ax2.set_xlim(2.4, D2 + 1.2)
    ax2.set_ylim(-9.2, 3.3)
    ax2.set_xlabel(r"Spectral parameter $\lambda$")
    ax2.set_ylabel(r"Characteristic determinant $F(\lambda, \gamma)$")
    ax2.set_title(r"(b) Transfer determinant $F = C + \gamma^2 B$ near zero-Fourier $D_2$")
    ax2.grid(alpha=0.25, lw=0.5)
    ax2.legend(loc="lower center", ncol=2, frameon=True, framealpha=0.95)

    fig.tight_layout(pad=1.1)
    fig.savefig(FIG_DIR / "fig2_convex_vs_concave_breaking.pdf", bbox_inches="tight", pad_inches=0.06)
    fig.savefig(FIG_DIR / "fig2_convex_vs_concave_breaking.png", bbox_inches="tight", pad_inches=0.06, dpi=200)
    plt.close(fig)


def make_intro_fig():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.1), dpi=200)

    # Panel (a): Potential shape & spectrum in complex plane at gamma = pi/2
    x = np.linspace(-1.0, 1.0, 200)
    ax1.plot(x, x ** 2, color="#1b4f72", lw=2.0, label=r"Convex well $V(x) = x^2$ (all $\lambda_n \in \mathbb{R}$)")
    ax1.plot(x, 1.0 - x ** 2, color="#b03a2e", lw=2.0, ls="--", label=r"Concave barrier $W(x) = 1 - x^2$ (PT-breaks at $\gamma=\pi/2$)")
    ax1.fill_between(x, 0.0, x ** 2, color="#1b4f72", alpha=0.10)
    ax1.fill_between(x, 0.0, 1.0 - x ** 2, color="#b03a2e", alpha=0.08)
    ax1.set_xlim(-1.0, 1.0)
    ax1.set_ylim(-0.05, 1.32)
    ax1.set_xlabel(r"Box coordinate $x \in [-1, 1]$")
    ax1.set_ylabel(r"Potential profile")
    ax1.set_title(r"(a) Convex well vs concave barrier geometry")
    ax1.grid(alpha=0.25, lw=0.5)
    ax1.legend(loc="upper center", frameon=True, framealpha=0.92)

    # Panel (b): Interlacing ladder for V(x) = |x|
    Vs_abs = lambda t: abs(t - 1.0)
    Ds = dirichlet_eigs(Vs_abs, n_max=3)
    gammas = np.linspace(0.0, 5.5, 45)
    branches = [[] for _ in range(3)]
    for g in gammas:
        branches[0].append(brentq(lambda l: F_char(Vs_abs, l, g)[0], -2.0, Ds[0] - 1e-6))
        branches[1].append(brentq(lambda l: F_char(Vs_abs, l, g)[0], Ds[0] + 1e-6, Ds[1] - 1e-6))
        branches[2].append(brentq(lambda l: F_char(Vs_abs, l, g)[0], Ds[1] + 1e-6, Ds[2] - 1e-6))
    cols = ["#1b4f72", "#b03a2e", "#196f3d"]
    for j in range(3):
        ax2.axhline(Ds[j], color=cols[j], ls=":", lw=1.2)
        ax2.plot(gammas, branches[j], color=cols[j], lw=1.9, label=rf"$\lambda_{j+1}(\gamma) < D_{j+1} = {Ds[j]:.2f}$")
    ax2.set_xlim(0.0, 5.5)
    ax2.set_ylim(-0.3, 24.5)
    ax2.set_xlabel(r"Complex Robin coupling $\gamma$")
    ax2.set_ylabel(r"Real energy $\lambda_n(\gamma)$")
    ax2.set_title(r"(b) Real eigenvalues locked between Dirichlet walls ($V=|x|$)")
    ax2.grid(alpha=0.25, lw=0.5)
    ax2.legend(loc="center right", frameon=True, framealpha=0.92)

    fig.tight_layout(pad=1.1)
    fig.savefig(INTRO_FIG_DIR / "fig1_pt_robin_overview.pdf", bbox_inches="tight", pad_inches=0.06)
    fig.savefig(INTRO_FIG_DIR / "fig1_pt_robin_overview.png", bbox_inches="tight", pad_inches=0.06, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_intro_fig()
    print("FIGURES GENERATED SUCCESSFULLY")
