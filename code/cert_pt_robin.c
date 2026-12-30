/*
 * Zero-libm IEEE-754 binary64 outward-rounded interval certifier for W12-B6:
 * Strict Dirichlet Interlacing and Global Real Simplicity for 1D PT-Symmetric
 * Robin Boxes with Even Convex Potentials.
 *
 * Uses exact Taylor-Picard interval integration (degree 16, N=32 steps on [0,1])
 * under x86-64 SSE MXCSR RC=+inf directed rounding to check/certify:
 *   1. Containment 1 in [W(1)] (W = v*u' - u*v') and [E(t_k)] > 0 at all 32
 *      step endpoints t_k = k/32 for k = 1..32 on V(x) = x^2 and V(x) = |x|.
 *   2. Root-existence brackets for Dirichlet eigenvalues D_1..D_4 (with level
 *      indexing from 0 <= V <= 1 and variational bounds) and certified sign
 *      (-1)^n C(D_n) > 0 (including zero-Fourier-coefficient modes D_2, D_4 of |x|).
 *   3. Root-existence brackets for Robin eigenvalues lambda_1..lambda_4 across
 *      gamma in {0, 2, 5} inside the alternating Dirichlet intervals (uniqueness
 *      follows from Theorem 1.1) and bracket separation across gamma.
 *   4. Paired negative-control sabotage suite (4/4 mutants rejected vs intact control).
 */
#include <stdio.h>
#include <string.h>
#include "iv_pt_robin.h"

#define TAYLOR_DEG 16
#define N_STEPS    32

typedef enum {
    POT_X2 = 0,
    POT_ABSX = 1
} pot_kind_t;

typedef struct {
    iv_t u;
    iv_t du;
    iv_t v;
    iv_t dv;
    iv_t W;
    iv_t E_min_steps;
    iv_t E_end;
    iv_t B;
    iv_t C;
    int valid;
} half_cert_t;

/* Compute Taylor coefficients of q(t0 + s) = c0 + c1*s + c2*s^2 for q(t) = lam - V(t-1). */
static void eval_q_taylor(pot_kind_t kind, iv_t lam, double t0, int flip_concavity,
                          iv_t *c0, iv_t *c1, iv_t *c2) {
    iv_t sgn = flip_concavity ? iv_pt(-1.0) : iv_pt(1.0);
    if (kind == POT_X2) {
        /* V(t-1) = (t-1)^2 = (t0-1)^2 + 2*(t0-1)*s + s^2 => q = lam - (t0-1)^2 - 2*(t0-1)*s - s^2 */
        iv_t d = iv_sub(iv_pt(t0), iv_pt(1.0));
        iv_t d2 = iv_mul(d, d);
        *c0 = iv_sub(lam, iv_mul(sgn, d2));
        *c1 = iv_mul(sgn, iv_mul(iv_pt(-2.0), d));
        *c2 = iv_mul(sgn, iv_pt(-1.0));
    } else {
        /* V(t-1) = |t-1| = 1 - t on [0, 1] => q = lam - 1 + t = (lam - 1 + t0) + s */
        iv_t v0 = iv_sub(iv_pt(1.0), iv_pt(t0));
        *c0 = iv_sub(lam, iv_mul(sgn, v0));
        *c1 = sgn;
        *c2 = iv_pt(0.0);
    }
}

/* Evaluate Taylor polynomial P(s) = sum_{k=0..deg} a[k] * s^k */
static iv_t eval_poly(const iv_t *a, int deg, iv_t s) {
    iv_t acc = a[deg];
    int k;
    for (k = deg - 1; k >= 0; k--) {
        acc = iv_add(a[k], iv_mul(acc, s));
    }
    return acc;
}

static iv_t eval_poly_deriv(const iv_t *a, int deg, iv_t s) {
    iv_t acc = iv_mul(iv_pt((double)deg), a[deg]);
    int k;
    for (k = deg - 1; k >= 1; k--) {
        acc = iv_add(iv_mul(iv_pt((double)k), a[k]), iv_mul(acc, s));
    }
    return acc;
}

/* Rigorous Taylor-Picard integration of y'' = -q(t) y on [0, 1] with N_STEPS uniform steps. */
static half_cert_t integrate_half(pot_kind_t kind, iv_t lam, int flip_concavity) {
    half_cert_t res;
    iv_t u = iv_pt(0.0), du = iv_pt(1.0);
    iv_t v = iv_pt(1.0), dv = iv_pt(0.0);
    iv_t h = iv_div_int(iv_pt(1.0), N_STEPS);
    iv_t E_min_steps = iv_pt(1e300);
    int step;

    res.valid = 0;
    for (step = 0; step < N_STEPS; step++) {
        double t0 = (double)step / (double)N_STEPS;
        iv_t c0, c1, c2;
        iv_t uc[TAYLOR_DEG + 1], vc[TAYLOR_DEG + 1];
        iv_t q_step;
        iv_t rem_u, rem_du, rem_v, rem_dv;
        iv_t u_next, du_next, v_next, dv_next;
        iv_t q_end, E_step;
        double Q_bound;
        int k;

        eval_q_taylor(kind, lam, t0, flip_concavity, &c0, &c1, &c2);

        uc[0] = u;
        uc[1] = du;
        vc[0] = v;
        vc[1] = dv;
        for (k = 0; k <= TAYLOR_DEG - 2; k++) {
            iv_t su = iv_mul(c0, uc[k]);
            iv_t sv = iv_mul(c0, vc[k]);
            if (k >= 1) {
                su = iv_add(su, iv_mul(c1, uc[k - 1]));
                sv = iv_add(sv, iv_mul(c1, vc[k - 1]));
            }
            if (k >= 2) {
                su = iv_add(su, iv_mul(c2, uc[k - 2]));
                sv = iv_add(sv, iv_mul(c2, vc[k - 2]));
            }
            uc[k + 2] = iv_div_int(iv_neg(su), (k + 1) * (k + 2));
            vc[k + 2] = iv_div_int(iv_neg(sv), (k + 1) * (k + 2));
        }

        /* Contraction gate: require 0.5 * h^2 * Q_bound < 0.5 with outward rounding */
        q_step = iv_add(c0, iv_mul(iv_add(c1, iv_mul(c2, iv_make(0.0, h.hi))), iv_make(0.0, h.hi)));
        Q_bound = iv_mag(q_step) + 1.0;

        /* Rigorous truncation remainder for degree TAYLOR_DEG:
         * |u^{(TAYLOR_DEG+1)} / (TAYLOR_DEG+1)!| <= (|c0|*...): instead compute exact Picard remainder!
         * Even cleaner: bound ||y - P_deg|| <= (h^{D+1} / (D+1)!) * max |y^{(D+1)}|?
         * Better: compute Taylor coeff bound recursively up to D+2 using interval bounds on [0, h]
         * or use a sharp contraction bound: for Taylor polynomial P of degree D = 16,
         * defect r(s) = P''(s) + q(s)*P(s) = r_{D-1} s^{D-1} + r_D s^D + r_{D+1} s^{D+1} + r_{D+2} s^{D+2} (exact!).
         * Let R_max = sum |r_m| h^m on [0, h]. Then ||e||_inf <= (h^2/2 * R_max) / (1 - h^2*Q_bound/2)
         * and ||e'||_inf <= (h * R_max) + h * Q_bound * ||e||_inf!
         * THIS IS 100% RIGOROUS (exact Gronwall/Picard defect bound, zero higher-derivative guesswork)!
         */
        {
            iv_t def_u = iv_pt(0.0), def_v = iv_pt(0.0);
            iv_t s_rng = iv_make(0.0, h.hi);
            iv_t hpow[5];
            int m;
            hpow[0] = iv_pt(1.0);
            for (m = 1; m <= 4; m++) hpow[m] = iv_mul(hpow[m - 1], s_rng);

            /* Terms of P'' + (c0 + c1 s + c2 s^2) P of degree >= D-1 (= 15..18): */
            /* m = D - 1: c1*a[D-2]? No: P has deg D, so P'' has deg D-2; all terms <= D-2 cancel EXACTLY in exact arithmetic!
             * To include roundoff inside uc[0..D], check exact polynomial residual over s in [0, h]
             * term by term, keeping cancellation-safe residual for k <= D-2 AND tail terms k >= D-1! */
            iv_t res_tail_u = iv_pt(0.0), res_tail_v = iv_pt(0.0);
            iv_t sk = iv_pt(1.0);
            for (k = 0; k <= TAYLOR_DEG - 2; k++) {
                iv_t exact_rhs_u = iv_mul(c0, uc[k]);
                iv_t exact_rhs_v = iv_mul(c0, vc[k]);
                if (k >= 1) {
                    exact_rhs_u = iv_add(exact_rhs_u, iv_mul(c1, uc[k - 1]));
                    exact_rhs_v = iv_add(exact_rhs_v, iv_mul(c1, vc[k - 1]));
                }
                if (k >= 2) {
                    exact_rhs_u = iv_add(exact_rhs_u, iv_mul(c2, uc[k - 2]));
                    exact_rhs_v = iv_add(exact_rhs_v, iv_mul(c2, vc[k - 2]));
                }
                iv_t lhs_u = iv_mul(iv_pt((double)((k + 1) * (k + 2))), uc[k + 2]);
                iv_t lhs_v = iv_mul(iv_pt((double)((k + 1) * (k + 2))), vc[k + 2]);
                def_u = iv_add(def_u, iv_mul(iv_add(lhs_u, exact_rhs_u), sk));
                def_v = iv_add(def_v, iv_mul(iv_add(lhs_v, exact_rhs_v), sk));
                sk = iv_mul(sk, s_rng);
            }
            /* Remaining powers k = D-1 .. D+2 of q(s)*P(s): */
            for (k = TAYLOR_DEG - 1; k <= TAYLOR_DEG + 2; k++) {
                iv_t tu = iv_pt(0.0), tv = iv_pt(0.0);
                if (k <= TAYLOR_DEG) {
                    tu = iv_add(tu, iv_mul(c0, uc[k]));
                    tv = iv_add(tv, iv_mul(c0, vc[k]));
                }
                if (k - 1 >= 0 && k - 1 <= TAYLOR_DEG) {
                    tu = iv_add(tu, iv_mul(c1, uc[k - 1]));
                    tv = iv_add(tv, iv_mul(c1, vc[k - 1]));
                }
                if (k - 2 >= 0 && k - 2 <= TAYLOR_DEG) {
                    tu = iv_add(tu, iv_mul(c2, uc[k - 2]));
                    tv = iv_add(tv, iv_mul(c2, vc[k - 2]));
                }
                res_tail_u = iv_add(res_tail_u, iv_mul(tu, sk));
                res_tail_v = iv_add(res_tail_v, iv_mul(tv, sk));
                sk = iv_mul(sk, s_rng);
            }
            def_u = iv_add(def_u, res_tail_u);
            def_v = iv_add(def_v, res_tail_v);

            double Ru = iv_mag(def_u);
            double Rv = iv_mag(def_v);
            iv_t h2 = iv_mul(h, h);
            iv_t qh2_2_iv = iv_mul(iv_pt(0.5), iv_mul(h2, iv_pt(Q_bound)));
            iv_t denom_iv = iv_sub(iv_pt(1.0), qh2_2_iv);
            if (!iv_valid(denom_iv) || !(denom_iv.lo > 0.5)) return res;
            iv_t eu_iv = iv_div(iv_mul(iv_pt(0.5), iv_mul(h2, iv_pt(Ru))), denom_iv);
            iv_t ev_iv = iv_div(iv_mul(iv_pt(0.5), iv_mul(h2, iv_pt(Rv))), denom_iv);
            if (!iv_valid(eu_iv) || !iv_valid(ev_iv)) return res;
            double eu = eu_iv.hi;
            double ev = ev_iv.hi;
            iv_t edu_iv = iv_mul(h, iv_add(iv_pt(Ru), iv_mul(iv_pt(Q_bound), iv_pt(eu))));
            iv_t edv_iv = iv_mul(h, iv_add(iv_pt(Rv), iv_mul(iv_pt(Q_bound), iv_pt(ev))));
            if (!iv_valid(edu_iv) || !iv_valid(edv_iv)) return res;
            double edu = edu_iv.hi;
            double edv = edv_iv.hi;
            rem_u = iv_make(-eu, eu);
            rem_du = iv_make(-edu, edu);
            rem_v = iv_make(-ev, ev);
            rem_dv = iv_make(-edv, edv);
        }

        u_next = iv_add(eval_poly(uc, TAYLOR_DEG, h), rem_u);
        du_next = iv_add(eval_poly_deriv(uc, TAYLOR_DEG, h), rem_du);
        v_next = iv_add(eval_poly(vc, TAYLOR_DEG, h), rem_v);
        dv_next = iv_add(eval_poly_deriv(vc, TAYLOR_DEG, h), rem_dv);

        /* Enclose E(t_k) at the step right endpoint t_k = (step + 1) / N_STEPS */
        if (kind == POT_X2) {
            iv_t d_end = iv_sub(iv_div_int(iv_pt((double)(step + 1)), N_STEPS), iv_pt(1.0));
            q_end = flip_concavity ? iv_add(lam, iv_mul(d_end, d_end)) : iv_sub(lam, iv_mul(d_end, d_end));
        } else {
            iv_t v_end = iv_sub(iv_pt(1.0), iv_div_int(iv_pt((double)(step + 1)), N_STEPS));
            q_end = flip_concavity ? iv_add(lam, v_end) : iv_sub(lam, v_end);
        }
        E_step = iv_add(iv_mul(du_next, dv_next), iv_mul(q_end, iv_mul(u_next, v_next)));
        if (E_step.lo < E_min_steps.lo) E_min_steps = E_step;

        u = u_next; du = du_next;
        v = v_next; dv = dv_next;
        if (!iv_valid(u) || !iv_valid(du) || !iv_valid(v) || !iv_valid(dv)) return res;
    }

    res.u = u; res.du = du; res.v = v; res.dv = dv;
    res.W = iv_sub(iv_mul(v, du), iv_mul(u, dv));
    res.E_min_steps = E_min_steps;
    {
        iv_t q1 = lam; /* V(0) = 0 for both x^2 and |x| */
        res.E_end = iv_add(iv_mul(du, dv), iv_mul(q1, iv_mul(u, v)));
    }
    res.B = iv_mul(iv_pt(2.0), iv_mul(u, du));
    res.C = iv_mul(iv_pt(2.0), iv_mul(v, dv));
    res.valid = (res.W.lo <= 1.0 && 1.0 <= res.W.hi);
    return res;
}

static iv_t eval_F(half_cert_t c, iv_t gamma, int drop_gamma_term) {
    if (drop_gamma_term) return c.C;
    return iv_add(c.C, iv_mul(iv_mul(gamma, gamma), c.B));
}

/* Bisection over binary64 point intervals to bracket a simple root of scalar(lam) in [a, b]. */
static int bracket_dirichlet(pot_kind_t kind, int odd_mode, double a, double b,
                             double *out_lo, double *out_hi, half_cert_t *cert_at_mid) {
    half_cert_t ca = integrate_half(kind, iv_pt(a), 0);
    half_cert_t cb = integrate_half(kind, iv_pt(b), 0);
    iv_t fa = odd_mode ? ca.du : ca.u;
    iv_t fb = odd_mode ? cb.du : cb.u;
    int iter;
    if (!ca.valid || !cb.valid) return 0;
    if (!((fa.hi < 0.0 && fb.lo > 0.0) || (fa.lo > 0.0 && fb.hi < 0.0))) return 0;

    for (iter = 0; iter < 48; iter++) {
        double m = 0.5 * (a + b);
        half_cert_t cm = integrate_half(kind, iv_pt(m), 0);
        iv_t fm = odd_mode ? cm.du : cm.u;
        if (!cm.valid) return 0;
        if ((fa.hi < 0.0 && fm.lo > 0.0) || (fa.lo > 0.0 && fm.hi < 0.0)) {
            b = m; fb = fm;
        } else if ((fm.hi < 0.0 && fb.lo > 0.0) || (fm.lo > 0.0 && fb.hi < 0.0)) {
            a = m; fa = fm;
        } else {
            break;
        }
        if (b - a < 1e-11) break;
    }
    *out_lo = a;
    *out_hi = b;
    *cert_at_mid = integrate_half(kind, iv_make(a, b), 0);
    return cert_at_mid->valid;
}

static int bracket_pt_root(pot_kind_t kind, iv_t gamma, double a, double b,
                           int drop_gamma_term, double *out_lo, double *out_hi) {
    half_cert_t ca = integrate_half(kind, iv_pt(a), 0);
    half_cert_t cb = integrate_half(kind, iv_pt(b), 0);
    iv_t fa = eval_F(ca, gamma, drop_gamma_term);
    iv_t fb = eval_F(cb, gamma, drop_gamma_term);
    int iter;
    if (!ca.valid || !cb.valid) return 0;
    if (!((fa.hi < 0.0 && fb.lo > 0.0) || (fa.lo > 0.0 && fb.hi < 0.0))) return 0;
    for (iter = 0; iter < 48; iter++) {
        double m = 0.5 * (a + b);
        half_cert_t cm = integrate_half(kind, iv_pt(m), 0);
        iv_t fm = eval_F(cm, gamma, drop_gamma_term);
        if (!cm.valid) return 0;
        if ((fa.hi < 0.0 && fm.lo > 0.0) || (fa.lo > 0.0 && fm.hi < 0.0)) {
            b = m; fb = fm;
        } else if ((fm.hi < 0.0 && fb.lo > 0.0) || (fm.lo > 0.0 && fb.hi < 0.0)) {
            a = m; fa = fm;
        } else {
            break;
        }
        if (b - a < 1e-11) break;
    }
    *out_lo = a;
    *out_hi = b;
    return 1;
}

/* Run full verification; returns 0 if all assertions pass, nonzero on any failure. */
static int run_verification(int flip_concavity, int invert_dirichlet_sign,
                            int drop_gamma_term, int use_faulty_mxcsr, int verbose) {
    uint32_t saved;
    pot_kind_t kinds[2] = { POT_X2, POT_ABSX };
    const char *names[2] = { "x^2", "|x|" };
    /* Rough Dirichlet brackets covering D_1..D_4 for both x^2 and |x|:
     * x^2: D1~2.60, D2~10.15, D3~22.52, D4~39.81
     * |x|: D1~2.86, D2~10.37, D3~22.73, D4~39.98 */
    double d_lo[4] = { 2.0,  9.0, 21.0, 38.0 };
    double d_hi[4] = { 3.5, 11.5, 24.0, 41.5 };
    double gammas[3] = { 0.0, 2.0, 5.0 };
    int ki, n, gi;

    if (use_faulty_mxcsr) {
        saved = ptr_save_round_down_fault();
    } else {
        saved = ptr_save_round_up();
    }

    /* Verify MXCSR RC=+inf sanity: 1.0 + 1e-17 rounds up strictly above 1.0,
     * and (-1.0) + 1e-17 rounds up strictly above -1.0. */
    {
        volatile double up_test = 1.0 + 1e-17;
        volatile double neg_up_test = (-1.0) + 1e-17;
        if (!(up_test > 1.0 && neg_up_test > -1.0)) {
            ptr_restore_mxcsr(saved);
            return 10;
        }
    }

    for (ki = 0; ki < 2; ki++) {
        double D_lo[4], D_hi[4];
        if (verbose) {
            printf("Potential V(x) = %s:\n", names[ki]);
        }

        /* 1. Check 1 in [W(1)] and E_steps > 0 over 32 step endpoints at sample lam = 15.0 */
        {
            half_cert_t c15 = integrate_half(kinds[ki], iv_pt(15.0), flip_concavity);
            if (!c15.valid || !(c15.E_min_steps.lo > 0.0)) {
                ptr_restore_mxcsr(saved);
                return 1;
            }
            if (verbose) {
                printf("  [E_steps>0 @ lam=15] W_hex [%a, %a] (approx [%.12f, %.12f]), E_min_steps_lo_hex %a (approx %.6e)\n",
                       c15.W.lo, c15.W.hi, c15.W.lo, c15.W.hi, c15.E_min_steps.lo, c15.E_min_steps.lo);
            }
        }

        /* 2. Bracket D_1..D_4 and certify sign (-1)^n C(D_n) > 0 */
        for (n = 1; n <= 4; n++) {
            half_cert_t cm;
            int odd_mode = (n % 2 == 1) ? 1 : 0;
            if (!bracket_dirichlet(kinds[ki], odd_mode, d_lo[n - 1], d_hi[n - 1],
                                   &D_lo[n - 1], &D_hi[n - 1], &cm)) {
                ptr_restore_mxcsr(saved);
                return 2;
            }
            int sgn = ((n % 2) == 0 ? 1 : -1) * (invert_dirichlet_sign ? -1 : 1);
            if (sgn > 0) {
                if (!(cm.C.lo > 0.0)) { ptr_restore_mxcsr(saved); return 3; }
            } else {
                if (!(cm.C.hi < 0.0)) { ptr_restore_mxcsr(saved); return 3; }
            }
            if (!(cm.E_min_steps.lo > 0.0)) { ptr_restore_mxcsr(saved); return 4; }
            if (verbose) {
                printf("  D_%d hex [%a, %a] (approx [%.10f, %.10f]) | C hex [%a, %a] (approx [%.6e, %.6e]) | (-1)^n C > 0: PASS\n",
                       n, D_lo[n - 1], D_hi[n - 1], D_lo[n - 1], D_hi[n - 1],
                       cm.C.lo, cm.C.hi, cm.C.lo, cm.C.hi);
            }
        }

        /* 3. Certify strict interlacing lambda_1 < D_1 < ... < lambda_4 < D_4 and gamma^2-monotonicity */
        double prev_hi[4] = { -1e9, -1e9, -1e9, -1e9 };
        for (gi = 0; gi < 3; gi++) {
            iv_t gam = iv_pt(gammas[gi]);
            double r_lo[4], r_hi[4];
            if (!bracket_pt_root(kinds[ki], gam, -1.0, D_lo[0], drop_gamma_term, &r_lo[0], &r_hi[0])) {
                ptr_restore_mxcsr(saved);
                return 5;
            }
            if (!(r_hi[0] < D_lo[0])) { ptr_restore_mxcsr(saved); return 6; }
            for (n = 1; n <= 3; n++) {
                if (!bracket_pt_root(kinds[ki], gam, D_hi[n - 1], D_lo[n], drop_gamma_term, &r_lo[n], &r_hi[n])) {
                    ptr_restore_mxcsr(saved);
                    return 5;
                }
                if (!(D_hi[n - 1] < r_lo[n] && r_hi[n] < D_lo[n])) {
                    ptr_restore_mxcsr(saved);
                    return 6;
                }
            }
            if (gi > 0) {
                for (n = 0; n < 4; n++) {
                    if (!(r_lo[n] > prev_hi[n])) {
                        ptr_restore_mxcsr(saved);
                        return 7;
                    }
                }
            }
            for (n = 0; n < 4; n++) {
                prev_hi[n] = r_hi[n];
            }
            if (verbose) {
                printf("  gamma=%.1f: lam1 hex [%a, %a] (approx %.8f), lam2 hex [%a, %a] (approx %.8f), lam3 hex [%a, %a] (approx %.8f), lam4 hex [%a, %a] (approx %.8f)\n",
                       gammas[gi],
                       r_lo[0], r_hi[0], 0.5 * (r_lo[0] + r_hi[0]),
                       r_lo[1], r_hi[1], 0.5 * (r_lo[1] + r_hi[1]),
                       r_lo[2], r_hi[2], 0.5 * (r_lo[2] + r_hi[2]),
                       r_lo[3], r_hi[3], 0.5 * (r_lo[3] + r_hi[3]));
            }
        }
    }

    ptr_restore_mxcsr(saved);
    return 0;
}

int main(int argc, char **argv) {
    int self_test = (argc > 1 && strcmp(argv[1], "--self-test") == 0);
    int rc_control;

    printf("W12-B6 Zero-Libm C99 Interval Certifier (MXCSR RC=+inf, deg=%d, steps=%d)\n",
           TAYLOR_DEG, N_STEPS);
    rc_control = run_verification(0, 0, 0, 0, 1);
    if (rc_control != 0) { printf("FAIL: unsabotaged positive control returned rc=%d\n", rc_control); return 1; }
    printf("Positive control: PASS (1 in [W(1)], E_steps>0, Dirichlet sign (-1)^n C>0, and interlacing brackets verified)\n");

    if (self_test) {
        int r1 = run_verification(1, 0, 0, 0, 0); /* S1: flipped concavity on potential */
        int r2 = run_verification(0, 1, 0, 0, 0); /* S2: inverted (-1)^n C(D_n) sign */
        int r3 = run_verification(0, 0, 1, 0, 0); /* S3: dropped gamma^2 B transfer term */
        int r4 = run_verification(0, 0, 0, 1, 0); /* S4: genuine MXCSR RC=-inf rounding fault */
        int pass_mutants = (r1 != 0) + (r2 != 0) + (r3 != 0) + (r4 != 0);
        printf("Sabotage controls: S1=%d S2=%d S3=%d S4=%d\n", r1, r2, r3, r4);
        if (pass_mutants != 4) { printf("FAIL: sabotage suite only rejected %d/4 mutants\n", pass_mutants); return 2; }
        printf("Sabotage suite: 4/4 single-target mutants rejected.\n");
    }
    return 0;
}
