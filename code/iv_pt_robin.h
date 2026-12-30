#ifndef IV_PT_ROBIN_H
#define IV_PT_ROBIN_H

#include <stdint.h>

/* Zero-libm x86-64 SSE MXCSR outward-rounded IEEE-754 binary64 interval arithmetic.
 * Zero <math.h>, zero <fenv.h>, zero libm (-lm), zero FMA, zero hwsqrt, zero x87.
 */

static inline uint32_t ptr_get_mxcsr(void) {
    uint32_t m = 0u;
    __asm__ volatile ("stmxcsr %0" : "=m"(m) : : "memory");
    return m;
}

static inline void ptr_set_mxcsr(uint32_t m) {
    __asm__ volatile ("ldmxcsr %0" : : "m"(m) : "memory");
}

static __attribute__((noinline)) uint32_t ptr_save_round_up(void) {
    uint32_t saved = ptr_get_mxcsr();
    uint32_t m = (saved & ~(0x6000u | 0x8000u | 0x0040u)) | 0x4000u;
    ptr_set_mxcsr(m);
    return saved;
}

static __attribute__((noinline)) uint32_t ptr_save_round_down_fault(void) {
    uint32_t saved = ptr_get_mxcsr();
    uint32_t m = (saved & ~(0x6000u | 0x8000u | 0x0040u)) | 0x2000u;
    ptr_set_mxcsr(m);
    return saved;
}

static __attribute__((noinline)) void ptr_restore_mxcsr(uint32_t saved) {
    ptr_set_mxcsr(saved);
}

typedef struct {
    double lo;
    double hi;
} iv_t;

static inline int ptr_isfinite(double x) {
    return (x == x) && ((x - x) == 0.0);
}

static inline int iv_valid(iv_t a) {
    return ptr_isfinite(a.lo) && ptr_isfinite(a.hi) && (a.lo <= a.hi);
}

static inline iv_t iv_invalid(void) {
    iv_t r;
    r.lo = 1.0;
    r.hi = -1.0;
    return r;
}

static inline iv_t iv_pt(double x) {
    iv_t r;
    if (!ptr_isfinite(x)) return iv_invalid();
    r.lo = x;
    r.hi = x;
    return r;
}

static inline iv_t iv_make(double lo, double hi) {
    iv_t r;
    r.lo = lo;
    r.hi = hi;
    return r;
}

static inline iv_t iv_neg(iv_t a) {
    iv_t r;
    if (!iv_valid(a)) return iv_invalid();
    r.lo = -a.hi;
    r.hi = -a.lo;
    return r;
}

static inline iv_t iv_add(iv_t a, iv_t b) {
    iv_t r;
    volatile double nlo, hi;
    if (!iv_valid(a) || !iv_valid(b)) return iv_invalid();
    nlo = (-a.lo) + (-b.lo);
    hi  = a.hi + b.hi;
    r.lo = -nlo;
    r.hi = hi;
    if (!iv_valid(r)) return iv_invalid();
    return r;
}

static inline iv_t iv_sub(iv_t a, iv_t b) {
    return iv_add(a, iv_neg(b));
}

static inline iv_t iv_mul(iv_t a, iv_t b) {
    volatile double p0, p1, p2, p3, np0, np1, np2, np3;
    double p[4], np[4];
    double max_hi, max_nlo;
    iv_t out;
    int i;
    if (!iv_valid(a) || !iv_valid(b)) return iv_invalid();
    p0 = a.lo * b.lo;
    p1 = a.lo * b.hi;
    p2 = a.hi * b.lo;
    p3 = a.hi * b.hi;
    np0 = (-a.lo) * b.lo;
    np1 = (-a.lo) * b.hi;
    np2 = (-a.hi) * b.lo;
    np3 = (-a.hi) * b.hi;
    p[0] = p0; p[1] = p1; p[2] = p2; p[3] = p3;
    np[0] = np0; np[1] = np1; np[2] = np2; np[3] = np3;
    max_hi = p[0];
    max_nlo = np[0];
    for (i = 1; i < 4; i++) {
        if (p[i] > max_hi) max_hi = p[i];
        if (np[i] > max_nlo) max_nlo = np[i];
    }
    out = iv_make(-max_nlo, max_hi);
    if (!iv_valid(out)) return iv_invalid();
    return out;
}

static inline iv_t iv_div(iv_t a, iv_t b) {
    volatile double blo_inv, nbhi_inv;
    iv_t binv;
    if (!iv_valid(a) || !iv_valid(b)) return iv_invalid();
    if (b.lo <= 0.0 && b.hi >= 0.0) return iv_invalid();
    nbhi_inv = (-1.0) / b.hi;
    blo_inv = 1.0 / b.lo;
    binv = iv_make(-nbhi_inv, blo_inv);
    if (!iv_valid(binv)) return iv_invalid();
    return iv_mul(a, binv);
}

static inline iv_t iv_div_int(iv_t a, int d) {
    return iv_div(a, iv_pt((double)d));
}

static inline iv_t iv_hull(iv_t a, iv_t b) {
    if (!iv_valid(a)) return b;
    if (!iv_valid(b)) return a;
    return iv_make(a.lo < b.lo ? a.lo : b.lo, a.hi > b.hi ? a.hi : b.hi);
}

static inline iv_t iv_abs_bound(iv_t a) {
    double alo = a.lo < 0.0 ? -a.lo : a.lo;
    double ahi = a.hi < 0.0 ? -a.hi : a.hi;
    double m = alo > ahi ? alo : ahi;
    return iv_make(-m, m);
}

static inline double iv_mag(iv_t a) {
    double alo = a.lo < 0.0 ? -a.lo : a.lo;
    double ahi = a.hi < 0.0 ? -a.hi : a.hi;
    return alo > ahi ? alo : ahi;
}

#endif /* IV_PT_ROBIN_H */
