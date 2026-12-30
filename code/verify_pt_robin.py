#!/usr/bin/env python3
"""
Independent symbolic, boundary-scan, and 50-digit mpmath + DOP853 verification
for W12-B6: Strict Dirichlet Interlacing and Global Real Simplicity for 1D
PT-Symmetric Robin Boxes with Even Convex Potentials.

Modes:
  --sympy-only     Verify exact symbolic ODE, Wronskian, transfer, and Taylor identities.
  --boundary-scan  Scan theorem/lemma hypothesis boundaries & sharp concave contrast.
  (default)        Full 50-digit mpmath + DOP853 verification suite.
"""
import argparse
import math
import sys
import sympy as sp


_NUM_CACHE = None


def _load_num():
    global _NUM_CACHE
    if _NUM_CACHE is None:
        import numpy as np
        import mpmath as mp
        from scipy.integrate import solve_ivp
        from scipy.optimize import brentq
        from scipy.linalg import eigh, eig
        _NUM_CACHE = (np, mp, solve_ivp, brentq, eigh, eig)
    return _NUM_CACHE


def run_sympy_exact():
    print("=== SYMPY EXACT IDENTITIES S1-S5 (PT-ROBIN CONVEX) ===")
    t, s, lam, gamma, eps, d, k = sp.symbols("t s lam gamma eps d k", real=True)
    u = sp.Function("u")(t)
    v = sp.Function("v")(t)
    q = sp.Function("q")(t)

    # S1: Wronskian invariance under y'' = -q*y
    W = v * sp.diff(u, t) - u * sp.diff(v, t)
    dW = sp.diff(W, t).subs({sp.diff(u, t, 2): -q * u, sp.diff(v, t, 2): -q * v})
    assert sp.simplify(dW) == 0, f"S1 failed: {dW}"
    print("S1 [Wronskian invariance (v u' - u v')' = 0]: PASS (residual 0)")

    # S2: Product ODE z = u*v, E = u'*v' + q*u*v
    z = u * v
    E = sp.diff(u, t) * sp.diff(v, t) + q * u * v
    dE = sp.diff(E, t).subs({sp.diff(u, t, 2): -q * u, sp.diff(v, t, 2): -q * v})
    assert sp.simplify(dE - sp.diff(q, t) * z) == 0, f"S2a failed: {dE}"
    ddz = sp.diff(z, t, 2).subs({sp.diff(u, t, 2): -q * u, sp.diff(v, t, 2): -q * v})
    assert sp.simplify(ddz + 4 * q * z - 2 * E) == 0, f"S2b failed: {ddz}"
    print("S2 [Product ODE E' = q' z and z'' + 4 q z = 2 E]: PASS (residual 0)")

    # S3: Reflected lobe Wronskian derivative
    p, m, eL, eR, qL, qR = sp.symbols("p m eL eR qL qR", real=True)
    ddp = 2 * eL - 4 * qL * p
    ddm = -2 * eR - 4 * qR * m
    W_ref_deriv = sp.expand(ddp * m - p * ddm)
    expected_ref = sp.expand(2 * eL * m + 2 * eR * p + 4 * (qR - qL) * p * m)
    assert sp.simplify(W_ref_deriv - expected_ref) == 0, "S3 failed"
    print("S3 [Reflected Wronskian (p'm - pm')' = 2 eL m + 2 eR p + 4 (qR - qL) pm]: PASS (residual 0)")

    # S4: Reflected transfer matrix & characteristic determinant F = C + gamma^2 B
    u1, du1, v1, dv1 = sp.symbols("u1 du1 v1 dv1")
    M1 = sp.Matrix([[v1, u1], [dv1, du1]])
    J = sp.Matrix([[1, 0], [0, -1]])
    # Under det(M1) = v1*du1 - u1*dv1 = 1, M1^{-1} = [[du1, -u1], [-dv1, v1]]
    M1_inv = sp.Matrix([[du1, -u1], [-dv1, v1]])
    T = J * M1_inv * J * M1
    T_exp = sp.Matrix([[v1 * du1 + u1 * dv1, 2 * u1 * du1], [2 * v1 * dv1, v1 * du1 + u1 * dv1]])
    assert sp.simplify(T - T_exp) == sp.zeros(2, 2), f"S4a failed: {T}"
    det_T = sp.factor(T_exp.det())
    assert sp.simplify(det_T - (v1 * du1 - u1 * dv1) ** 2) == 0, "S4b failed"
    y0 = sp.Matrix([1, sp.I * gamma])
    y2 = T_exp * y0
    F_expr = sp.simplify(y2[1] - sp.I * gamma * y2[0])
    assert sp.simplify(F_expr - (2 * v1 * dv1 + gamma ** 2 * (2 * u1 * du1))) == 0, f"S4c failed: {F_expr}"
    print("S4 [Transfer matrix T = J M1^{-1} J M1, det T = 1, F = 2vv' + gamma^2 (2uu')]: PASS (residual 0)")

    # S5: Free resonance perturbation + O(eps) potential-variation kernel at gamma = k = n*pi/2
    n_int = sp.Symbol("n", integer=True, positive=True)
    kn = n_int * sp.pi / 2
    kappa = sp.sqrt(kn ** 2 + d)
    B_free = 2 * (sp.sin(kappa) / kappa) * sp.cos(kappa)
    C_free = 2 * sp.cos(kappa) * (-kappa * sp.sin(kappa))
    F_free = sp.simplify(C_free + kn ** 2 * B_free)
    F_free_exact = sp.simplify(-d * sp.sin(2 * kappa) / kappa)
    assert sp.simplify(F_free - F_free_exact) == 0, f"S5 free identity failed: {F_free}"
    ser_free = sp.series(F_free_exact, d, 0, 3)
    # Since sin(2*sqrt(kn^2+d)) = sin(n*pi + d/kn + O(d^2)) = (-1)^n * (+d/kn) + O(d^2),
    # multiplying by -d/kappa gives (-1)^(n+1) * d^2 / kn^2 + O(d^3).
    for nv in (1, 2, 3):
        ser_n = sp.simplify(ser_free.subs(n_int, nv).removeO())
        expected_n = ((-1) ** (nv + 1)) * (d ** 2) / ((nv * sp.pi / 2) ** 2)
        assert sp.simplify(ser_n - expected_n) == 0, f"S5 failed at n={nv}: {ser_n}"
    # Verify O(eps) potential-variation Green kernel collapses to 2*cos(2*k*(1-s))
    G = sp.sin(k * (1 - s)) / k
    Gt = sp.cos(k * (1 - s))
    u0s = sp.sin(k * s) / k
    v0s = sp.cos(k * s)
    u0_1 = sp.sin(k) / k
    du0_1 = sp.cos(k)
    v0_1 = sp.cos(k)
    dv0_1 = -k * sp.sin(k)
    kern = sp.simplify(2 * dv0_1 * (G * v0s) + 2 * v0_1 * (Gt * v0s) + 2 * k ** 2 * du0_1 * (G * u0s) + 2 * k ** 2 * u0_1 * (Gt * u0s))
    assert sp.simplify(kern - 2 * sp.cos(2 * k * (1 - s))) == 0, f"S5 kernel failed: {kern}"
    print("S5 [Free-resonance -d sin(2r)/r & O(eps) kernel 2 cos(2k(1-s))]: PASS (residual 0)")
    print("SYMPY_EXACT: ALL 5 IDENTITIES PASS")


def solve_uv_half(V_shifted, lam):
    _, _, solve_ivp, _, _, _ = _load_num()
    def rhs(t, y):
        q = lam - V_shifted(t)
        return [y[1], -q * y[0], y[3], -q * y[2]]
    return solve_ivp(rhs, [0.0, 1.0], [0.0, 1.0, 1.0, 0.0],
                     method="DOP853", rtol=1e-11, atol=1e-13,
                     dense_output=True, max_step=0.01)


def dirichlet_eigs(Vs, n_max=6):
    np, _, solve_ivp, brentq, eigh, _ = _load_num()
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
        eigs_D.append((r, "even_mode"))
    for guess in ev_odd[:n_max]:
        r = brentq(lambda l: solve_ivp(lambda t, y: [y[1], -(l - Vs(t)) * y[0]], [0, 1], [0.0, 1.0], method="DOP853", rtol=1e-11, atol=1e-13).y[0, -1], guess - 0.8, guess + 0.8)
        eigs_D.append((r, "odd_mode"))
    eigs_D.sort(key=lambda x: x[0])
    return eigs_D[:n_max]


def F_char(Vs, lam, gamma):
    sol = solve_uv_half(Vs, lam)
    u, up, v, vp = sol.sol(1.0)
    B = 2.0 * u * up
    C = 2.0 * v * vp
    return C + (gamma ** 2) * B, B, C


def pt_robin_fd(V_func, gamma, N=300):
    np, _, _, _, _, eig = _load_num()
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
    return sorted(eig(H, right=False), key=lambda z: z.real)[:8]


def run_boundary_scan():
    np, _, _, _, _, _ = _load_num()
    print("=== HYPOTHESIS BOUNDARY SCAN (W12-B6) ===")
    # 1. Constant potential boundary V = 0: E(t) == 0 and genuine Jordan block (F = 0, dF/dlam = 0, d2F != 0)
    k1 = math.pi / 2
    lam1 = k1 ** 2
    sol_const = solve_uv_half(lambda t: 0.0, lam1)
    ts = np.linspace(0.0, 1.0, 201)
    u, up, v, vp = sol_const.sol(ts)
    E_const = up * vp + lam1 * u * v
    max_abs_E = float(np.max(np.abs(E_const)))
    F0, B0, C0 = F_char(lambda t: 0.0, lam1, k1)
    h_fd = 1e-4
    Fp = F_char(lambda t: 0.0, lam1 + h_fd, k1)[0]
    Fm = F_char(lambda t: 0.0, lam1 - h_fd, k1)[0]
    dF_dlam = (Fp - Fm) / (2.0 * h_fd)
    d2F_dlam2 = (Fp - 2.0 * F0 + Fm) / (h_fd ** 2)
    evs_const = pt_robin_fd(lambda x: 0.0, k1, N=300)
    gap_const = abs(evs_const[0] - evs_const[1])
    assert max_abs_E < 1e-12 and abs(F0) < 1e-12 and abs(B0) < 1e-10 and abs(C0) < 1e-10
    assert abs(dF_dlam) < 1e-8 and abs(d2F_dlam2 - 2.0 / lam1) < 1e-5 and gap_const < 0.02
    print(f"Boundary 1 [Constant V=0 at k=pi/2]: max|E|<1e-12, |F|<1e-12, F_lam={dF_dlam:.2e}, F_ll={d2F_dlam2:.4f}, FD_pair_gap={gap_const:.4f} (Jordan collision confirmed)")

    # 2. Concave perturbation W = eps*(1 - x^2): immediate PT-breaking at gamma = pi/2
    for eps in [0.001, 0.01, 0.05]:
        evs = pt_robin_fd(lambda x, e=eps: e * (1.0 - x ** 2), math.pi / 2.0, N=300)
        max_im = max(abs(z.imag) for z in evs)
        pred = math.sqrt(eps)
        rel_err = abs(max_im - pred) / pred
        assert max_im > 0.5 * pred and rel_err < 1e-3
        print(f"Boundary 2 [Concave W=eps*(1-x^2), eps={eps:.3f}, gamma=pi/2]: Im(lam)={max_im:.6f} vs sqrt(eps)={pred:.6f} (rel_err={rel_err:.2e}, PT-broken)")

    # 3. Nonconvex symmetric barrier V = 30*(1 - x^2): E(t) turns negative!
    sol_nc = solve_uv_half(lambda t: 30.0 * (1.0 - (t - 1.0) ** 2), 35.0)
    u, up, v, vp = sol_nc.sol(ts[1:])
    q = np.array([35.0 - 30.0 * (1.0 - (t - 1.0) ** 2) for t in ts[1:]])
    min_E_nc = float(np.min(up * vp + q * u * v))
    assert min_E_nc < -0.5
    print(f"Boundary 3 [Nonconvex barrier V=30(1-x^2), lam=35]: min E(t) = {min_E_nc:.4f} < 0 (convexity essential for Lemma E>0)")

    # 4. Resonant non-smooth convex corner V = |x| at even Dirichlet modes D2, D4, D6
    Ds_abs = dirichlet_eigs(lambda t: abs(t - 1.0), n_max=6)
    for n_idx in (2, 4, 6):
        Dn = Ds_abs[n_idx - 1][0]
        _, B, C = F_char(lambda t: abs(t - 1.0), Dn, 0.0)
        assert abs(B) < 1e-9 and C > 1e-6
        print(f"Boundary 4 [Corner V=|x| zero-Fourier mode n={n_idx}, D_{n_idx}={Dn:.6f}]: B={B:+.2e}, C={C:+.6e} > 0 (collision avoided)")

    # 5. Piecewise-flat convex hinge V = 200*(|x|-0.7)_+ (flat core on [-0.7, 0.7])
    sol_hinge = solve_uv_half(lambda t: 200.0 * max(0.0, abs(t - 1.0) - 0.7), 15.0)
    u, up, v, vp = sol_hinge.sol(ts[1:])
    q = np.array([15.0 - 200.0 * max(0.0, abs(t - 1.0) - 0.7) for t in ts[1:]])
    min_E_hinge = float(np.min(up * vp + q * u * v))
    assert min_E_hinge > 0.0
    print(f"Boundary 5 [Flat-core hinge V=200(|x|-0.7)_+, lam=15]: min E(t) = {min_E_hinge:.4e} > 0 (strict positivity holds)")
    print("BOUNDARY_SCAN: PASS")


def mp50_solve_half(V_mp, lam_mp, t_end=None):
    """50-digit mpmath Taylor-ODE integration for [u, u', v, v'] on [0, t_end]."""
    _, mp, _, _, _, _ = _load_num()
    if t_end is None:
        t_end = mp.mpf("1")
    mp.mp.dps = 55
    ode = lambda t, y: [y[1], -(lam_mp - V_mp(t)) * y[0], y[3], -(lam_mp - V_mp(t)) * y[2]]
    sol = mp.odefun(ode, mp.mpf("0"), [mp.mpf("0"), mp.mpf("1"), mp.mpf("1"), mp.mpf("0")], tol=mp.mpf("1e-45"))
    return sol(t_end), sol


def run_mpmath_full():
    np, mp, _, brentq, _, _ = _load_num()
    print("=== 50-DIGIT MPMATH + DOP853 FULL VERIFICATION (W12-B6) ===")
    mp.mp.dps = 55

    # Part A: 50-digit mpmath check of E(t) > 0, Wronskian, and B/C on x^2, |x|, and 20(|x|-0.5)_+
    cases_mp = [
        ("x^2", lambda t: (t - 1) ** 2, mp.mpf("15")),
        ("|x|", lambda t: abs(t - 1), mp.mpf("15")),
        ("20*(|x|-0.5)_+", lambda t: 20 * max(mp.mpf("0"), abs(t - 1) - mp.mpf("0.5")), mp.mpf("15")),
    ]
    for name, V_mp, lam_mp in cases_mp:
        if name == "20*(|x|-0.5)_+":
            # Integrate piecewise at corner t = 0.5 for full 50-digit accuracy!
            ode = lambda t, y: [y[1], -(lam_mp - V_mp(t)) * y[0], y[3], -(lam_mp - V_mp(t)) * y[2]]
            s1 = mp.odefun(ode, mp.mpf("0"), [mp.mpf("0"), mp.mpf("1"), mp.mpf("1"), mp.mpf("0")], tol=mp.mpf("1e-45"))
            y_mid = s1(mp.mpf("0.5"))
            s2 = mp.odefun(ode, mp.mpf("0.5"), y_mid, tol=mp.mpf("1e-45"))
            Es = []
            for k in range(1, 11):
                tk = mp.mpf(k) / 20
                uk, duk, vk, dvk = s1(tk)
                Es.append(duk * dvk + (lam_mp - V_mp(tk)) * uk * vk)
            for k in range(11, 21):
                tk = mp.mpf(k) / 20
                uk, duk, vk, dvk = s2(tk)
                Es.append(duk * dvk + (lam_mp - V_mp(tk)) * uk * vk)
            u1, du1, v1, dv1 = s2(mp.mpf("1"))
            min_E_mp = min(Es)
        else:
            (u1, du1, v1, dv1), sol = mp50_solve_half(V_mp, lam_mp)
            Es = []
            for k in range(1, 21):
                tk = mp.mpf(k) / 20
                uk, duk, vk, dvk = sol(tk)
                Es.append(duk * dvk + (lam_mp - V_mp(tk)) * uk * vk)
            min_E_mp = min(Es)
        W_err = abs(v1 * du1 - u1 * dv1 - 1)
        assert W_err < mp.mpf("1e-40") and min_E_mp > 0
        print(f"  [mpmath-50] {name:16s} lam=15: |W-1|={mp.nstr(W_err, 4)}, minE={mp.nstr(min_E_mp, 8)} > 0")

    # Part B: 50-digit mpmath Dirichlet modes D1..D6 on V(x) = |x| (exact linear on [0,1])
    V_abs_mp = lambda t: 1 - t
    print("  [mpmath-50] V(x) = |x| Dirichlet spectrum & zero-Fourier modes:")
    Ds_float = dirichlet_eigs(lambda t: abs(t - 1.0), n_max=6)
    for n_idx, (Dn_g, kind) in enumerate(Ds_float, start=1):
        def target_D(l, k=n_idx):
            (u1, du1, _, _), _ = mp50_solve_half(V_abs_mp, l)
            return du1 if (k % 2 == 1) else u1
        Dn_50 = mp.findroot(target_D, (mp.mpf(Dn_g) - mp.mpf("1e-5"), mp.mpf(Dn_g) + mp.mpf("1e-5")), solver="anderson", tol=mp.mpf("1e-42"))
        (u1, du1, v1, dv1), _ = mp50_solve_half(V_abs_mp, Dn_50)
        B_50 = 2 * u1 * du1
        C_50 = 2 * v1 * dv1
        assert abs(B_50) < mp.mpf("1e-38") and ((-1) ** n_idx) * C_50 > 0
        print(f"    D_{n_idx} = {mp.nstr(Dn_50, 18)} ({kind}): |B|={mp.nstr(abs(B_50), 3)}, C={mp.nstr(C_50, 10)}")

    # Part C: Full DOP853 sweep across 6 potentials for reflected lobe comparison & interlacing
    b6_potentials = [
        ("x^2", lambda t: (t - 1.0) ** 2),
        ("20*x^4", lambda t: 20.0 * (t - 1.0) ** 4),
        ("10*cosh(2x)", lambda t: 10.0 * np.cosh(2.0 * (t - 1.0))),
        ("|x|", lambda t: abs(t - 1.0)),
        ("20*(|x|-0.5)_+", lambda t: 20.0 * max(0.0, abs(t - 1.0) - 0.5)),
        ("200*(|x|-0.7)_+", lambda t: 200.0 * max(0.0, abs(t - 1.0) - 0.7)),
    ]
    ts_fine = np.linspace(1e-4, 1.0, 2001)
    print("  [DOP853] Reflected lobe comparison across 6 potentials x 3 energies:")
    for name, Vs in b6_potentials:
        for lam in [2.0, 15.0, 60.0]:
            sol = solve_uv_half(Vs, lam)
            u, up, v, vp = sol.sol(ts_fine)
            q = np.array([lam - Vs(t) for t in ts_fine])
            W_err = np.max(np.abs(v * up - u * vp - 1.0))
            E = up * vp + q * u * v
            z = u * v
            min_E = float(np.min(E))
            sign_idx = np.where(z[:-1] * z[1:] <= 0)[0]
            zeros = [0.0]
            for idx in sign_idx:
                if ts_fine[idx] > 1e-3:
                    t0 = brentq(lambda t: sol.sol(t)[0] * sol.sol(t)[2], ts_fine[idx], ts_fine[idx + 1])
                    if abs(t0 - zeros[-1]) > 1e-4:
                        zeros.append(t0)
            lobe_msg = "no_neg_lobe"
            for j in range(1, len(zeros) - 1):
                d, a, b = zeros[j - 1], zeros[j], zeros[j + 1]
                sm = sol.sol(0.5 * (a + b))
                if sm[0] * sm[2] < 0:
                    len_pos = a - d
                    len_neg = b - a
                    ss = np.linspace(1e-4, len_neg - 1e-4, 50)
                    sp_val = sol.sol(a - ss)
                    sm_val = sol.sol(a + ss)
                    p = sp_val[0] * sp_val[2]
                    m = -sm_val[0] * sm_val[2]
                    Ep = sp_val[1] * sp_val[3] + np.array([lam - Vs(a - s) for s in ss]) * sp_val[0] * sp_val[2]
                    Em = sm_val[1] * sm_val[3] + np.array([lam - Vs(a + s) for s in ss]) * sm_val[0] * sm_val[2]
                    assert len_neg < len_pos and np.all(p > m - 1e-11) and np.all(Em >= Ep - 1e-11)
                    assert np.min(Em - Ep) > -1e-12
                    lobe_msg = f"L-={len_neg:.4f}<L+={len_pos:.4f}, min(p-m)={np.min(p-m):+.2e}, min(E+-E-)>-1e-12"
                    break
            assert W_err < 1e-12 and min_E > 0
            print(f"    {name:16s} lam={lam:4.0f}: |W-1|<1e-12, minE={min_E:.4e}, {lobe_msg}")

    # Part D: Strict interlacing and gamma^2-monotonicity across gamma in {0, pi/2, pi, 5}
    print("  [DOP853] Strict interlacing & gamma^2-monotonicity:")
    for name, Vs in [("x^2", lambda t: (t - 1.0) ** 2), ("|x|", lambda t: abs(t - 1.0)), ("20*(|x|-0.5)_+", lambda t: 20.0 * max(0.0, abs(t - 1.0) - 0.5))]:
        Ds = [d[0] for d in dirichlet_eigs(Vs, n_max=6)]
        prev_roots = None
        for g in [0.0, math.pi / 2, math.pi, 5.0]:
            roots = [brentq(lambda l: F_char(Vs, l, g)[0], -5.0, Ds[0])]
            for j in range(len(Ds) - 1):
                roots.append(brentq(lambda l: F_char(Vs, l, g)[0], Ds[j], Ds[j + 1]))
            assert roots[0] < Ds[0]
            for j in range(len(Ds) - 1):
                assert Ds[j] < roots[j + 1] < Ds[j + 1]
            if prev_roots is not None:
                assert all(r > pr for r, pr in zip(roots, prev_roots))
            prev_roots = roots
            print(f"    {name:16s} gamma={g:6.4f}: roots={[round(x, 6) for x in roots]}")

    # Part E: 50-digit mpmath verification of concave PT-breaking W = eps*(1-x^2) at gamma = pi/2
    print("  [mpmath-50] Concave PT-breaking W = eps*(1 - x^2) at gamma = pi/2:")
    gam_mp = mp.pi / 2
    for eps_str in ["0.001", "0.01", "0.05"]:
        eps_mp = mp.mpf(eps_str)
        V_conc = lambda t, e=eps_mp: e * (1 - (t - 1) ** 2)
        def F_mp(lam_c):
            (u1, du1, v1, dv1), _ = mp50_solve_half(V_conc, lam_c)
            return 2 * v1 * dv1 + (gam_mp ** 2) * (2 * u1 * du1)
        guess = (mp.pi / 2) ** 2 + eps_mp * (1 - 4 / (mp.pi ** 2)) + mp.mpc(0, 1) * mp.sqrt(eps_mp)
        root_c = mp.findroot(F_mp, guess, tol=mp.mpf("1e-35"))
        im_pred = mp.sqrt(eps_mp)
        rel_err = abs(abs(mp.im(root_c)) - im_pred) / im_pred
        assert rel_err < mp.mpf("5e-4")
        print(f"    eps={eps_str}: lam={mp.nstr(mp.re(root_c), 10)} + {mp.nstr(abs(mp.im(root_c)), 10)}i (sqrt(eps)={mp.nstr(im_pred, 10)}, rel_err={mp.nstr(rel_err, 3)})")

    print("MPMATH_CROSSCHECK: ALL VERIFICATIONS PASS")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sympy-only", action="store_true")
    ap.add_argument("--boundary-scan", action="store_true")
    args = ap.parse_args()
    if args.sympy_only:
        run_sympy_exact()
    elif args.boundary_scan:
        run_boundary_scan()
    else:
        run_sympy_exact()
        run_boundary_scan()
        run_mpmath_full()


if __name__ == "__main__":
    main()
