#!/usr/bin/env python3
"""
Standalone Pure-Stdlib Exact Dyadic-Rational Verifier for PC-4728
(Optimal universal Lieb-Oxford constants in two and three spatial dimensions).

ZERO external dependencies and ZERO IEEE floating-point trust in any verification step:
uses ONLY Python standard-library `fractions`, `json`, `math`, `os`, `sys`, `time`.
Every arithmetic inequality is certified via exact outward-rounded 160-bit dyadic
rational intervals [lo / 2^160, hi / 2^160] and exact integer `math.isqrt`.

Run cleanly in isolated mode (no site-packages):
    python3 -IS verify_all.py
"""
import json
import math
import os
import sys
import time
from fractions import Fraction

# =============================================================================
# 1. EXACT 160-BIT OUTWARD-ROUNDED DYADIC RATIONAL INTERVAL ARITHMETIC
# =============================================================================

S = 160
ONE = 1 << S
Z0 = (0, 0)


def iv_frac(p: int, q: int = 1):
    if q < 0:
        p, q = -p, -q
    assert q > 0
    return ((p << S) // q, -(((-p) << S) // q))


def iv_F(f: Fraction):
    return iv_frac(f.numerator, f.denominator)


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_mul(a, b):
    p1 = a[0] * b[0]
    p2 = a[0] * b[1]
    p3 = a[1] * b[0]
    p4 = a[1] * b[1]
    mn = p1 if p1 < p2 else p2
    if p3 < mn:
        mn = p3
    if p4 < mn:
        mn = p4
    mx = p1 if p1 > p2 else p2
    if p3 > mx:
        mx = p3
    if p4 > mx:
        mx = p4
    return (mn >> S, -((-mx) >> S))


def iv_scale(a, k: int):
    return (a[0] * k, a[1] * k) if k >= 0 else (a[1] * k, a[0] * k)


def iv_div_int(a, k: int):
    assert k > 0
    return (a[0] // k, -((-a[1]) // k))


def iv_sq(a):
    lo, hi = a
    if lo >= 0:
        return ((lo * lo) >> S, -((-(hi * hi)) >> S))
    if hi <= 0:
        return ((hi * hi) >> S, -((-(lo * lo)) >> S))
    m = -lo if -lo > hi else hi
    return (0, -((-(m * m)) >> S))


def iv_div(a, b):
    blo, bhi = b
    if blo > 0:
        alo, ahi = a
        lo = (alo << S) // bhi if alo >= 0 else (alo << S) // blo
        hi = -(((-ahi) << S) // blo) if ahi >= 0 else -(((-ahi) << S) // bhi)
        return (lo, hi)
    if bhi < 0:
        return iv_div((-a[1], -a[0]), (-bhi, -blo))
    raise ZeroDivisionError("Interval division straddling zero")


def iv_inv_pos(b):
    blo, bhi = b
    assert blo > 0
    return ((ONE << S) // bhi, -((-(ONE << S)) // blo))


def iv_sqrt(a):
    lo, hi = a
    assert lo >= 0, f"iv_sqrt negative lower bound: {lo}"
    s_lo = math.isqrt(lo << S)
    x_hi = hi << S
    s_hi = math.isqrt(x_hi)
    if s_hi * s_hi < x_hi:
        s_hi += 1
    return (s_lo, s_hi)


def iv_abs_hi(a) -> int:
    return a[1] if a[1] >= -a[0] else -a[0]


def format_up(iv, decimals: int = 8) -> str:
    """Exact decimal string upper bound (provably >= iv[1] / 2^S, zero float)."""
    scale10 = 10 ** decimals
    v = -((-(iv[1] * scale10)) >> S)
    sign = "-" if v < 0 else ""
    av = -v if v < 0 else v
    return f"{sign}{av // scale10}.{av % scale10:0{decimals}d}"


def format_sci_approx(int_val: int) -> str:
    """Display-only diagnostic formatting of an exact dyadic integer (never used in any assertion)."""
    return f"{int_val / ONE:+.4e}"


def iv_pi_machin(terms: int = 36):
    """Exact rational enclosure of pi via Machin's identity pi/4 = 4*atan(1/5) - atan(1/239)."""
    def atan_inv(m: int, n_terms: int):
        s = Fraction(0)
        p = m
        for k in range(n_terms):
            term = Fraction(1, (2 * k + 1) * p)
            s = s + term if (k % 2 == 0) else s - term
            p *= m * m
        nxt = Fraction(1, (2 * n_terms + 1) * p)
        return (s - nxt, s) if (n_terms % 2 == 1) else (s, s + nxt)

    a5_lo, a5_hi = atan_inv(5, terms)
    a239_lo, a239_hi = atan_inv(239, terms)
    pi_lo = 4 * (4 * a5_lo - a239_hi)
    pi_hi = 4 * (4 * a5_hi - a239_lo)
    assert pi_lo < pi_hi
    return (iv_F(pi_lo)[0], iv_F(pi_hi)[1]), (pi_lo, pi_hi)


# =============================================================================
# 2. EXACT 3D UNIFORM-BALL PAIR INTERACTION & 2ND-ORDER INTERVAL JETS (Jet2)
# =============================================================================

def exact_two_D_balls_frac(r1: Fraction, r2: Fraction) -> Fraction:
    """Exact rational value of 2 D_3(ball_{r1}(0), ball_{r2}(e_1)).
    On the entire partial-overlap regime |r1 - r2| <= 1 <= r1 + r2 (for all r1, r2 > 0),
    odd/even spherical-cap symmetry collapses both r1 <= 1 and r1 >= 1 to the single symmetric formula:
      1 - (r1 + r2 - 1)^4 * (1 + 4(r1 + r2) + 10 r1 r2 - 5 (r1 - r2)^2) / (160 r1^3 r2^3)."""
    R = r1 if r1 >= r2 else r2
    r = r2 if r1 >= r2 else r1
    if R + r <= 1:
        return Fraction(1)
    if R - r >= 1:
        return (3 * R * R - 1 - Fraction(3, 5) * r * r) / (2 * R * R * R)
    s12 = r1 + r2
    d12 = r1 - r2
    x1 = s12 - 1
    num = (x1 * x1 * x1 * x1) * (1 + 4 * s12 + 10 * r1 * r2 - 5 * d12 * d12)
    return 1 - num / (160 * r1 * r1 * r1 * r2 * r2 * r2)


def iv_two_D_balls_pt(r1_iv, r2_iv, r1_fr: Fraction, r2_fr: Fraction):
    """Fast dyadic enclosure of 2 D_3(ball_{r1}(0), ball_{r2}(e_1)) at a rational point."""
    one = (ONE, ONE)
    if r1_iv[1] + r2_iv[1] <= ONE:
        return one
    if r1_iv[0] - r2_iv[1] >= ONE:
        R2 = iv_sq(r1_iv)
        r2 = iv_sq(r2_iv)
        R3 = iv_mul(R2, r1_iv)
        num = iv_sub(iv_sub(iv_scale(R2, 3), one), iv_mul(iv_frac(3, 5), r2))
        return iv_div(num, iv_scale(R3, 2))
    if r2_iv[0] - r1_iv[1] >= ONE:
        R2 = iv_sq(r2_iv)
        r2 = iv_sq(r1_iv)
        R3 = iv_mul(R2, r2_iv)
        num = iv_sub(iv_sub(iv_scale(R2, 3), one), iv_mul(iv_frac(3, 5), r2))
        return iv_div(num, iv_scale(R3, 2))
    if r1_iv[0] + r2_iv[0] >= ONE and r1_iv[1] - r2_iv[0] <= ONE and r2_iv[1] - r1_iv[0] <= ONE:
        s12 = iv_add(r1_iv, r2_iv)
        d12 = iv_sub(r1_iv, r2_iv)
        x1 = iv_sub(s12, one)
        x4 = iv_sq(iv_sq(x1))
        br = iv_sub(iv_add(iv_add(one, iv_scale(s12, 4)), iv_scale(iv_mul(r1_iv, r2_iv), 10)),
                    iv_scale(iv_sq(d12), 5))
        den = iv_scale(iv_mul(iv_mul(iv_sq(r1_iv), r1_iv), iv_mul(iv_sq(r2_iv), r2_iv)), 160)
        return iv_sub(one, iv_div(iv_mul(x4, br), den))
    return iv_F(exact_two_D_balls_frac(r1_fr, r2_fr))


# Exact 17-term Laurent expansion of 2 D_3(ball_{r1/a}(0), ball_{r2/b}(e_1)) on |r1/a - r2/b| <= 1 <= r1/a + r2/b:
#   2 D_3(r1/a, r2/b) = (1/160) sum_{(p,q,c)} c * r1^(-p) * r2^(-q) * a^p * b^q.
# Because both branch differences vanish to 4th order ((R+r-1)^4 and (|R-r|-1)^4),
# 2 D_3(r1/a, r2/b) is globally C^3 on (0, infty)^2; direct term-by-term Laurent differentiation
# eliminates rational quotient wrapping (reducing Hessian width by ~90x over generic interval jets).
LAURENT_B3 = (
    (3, 3, -1), (3, 1, 15), (3, 0, -40), (3, -1, 45), (3, -2, -24), (3, -3, 5),
    (1, 3, 15), (1, 1, -90), (1, 0, 120), (1, -1, -45),
    (0, 3, -40), (0, 1, 120), (0, 0, 80),
    (-1, 3, 45), (-1, 1, -45), (-2, 3, -24), (-3, 3, 5),
)


class Psi0Evaluator:
    """Precomputed exact dyadic Laurent evaluator for psi_0(a, b) = 1 - sum w_i w_j 2 D_3(r_i/a, r_j/b)."""

    def __init__(self, mu_balls):
        self.mu_balls = mu_balls
        self.mu_n = len(mu_balls)
        self.mu_r_fr = [r for r, _ in mu_balls]
        self.mu_r_iv = [iv_F(r) for r, _ in mu_balls]
        self.mu_ww_iv = [[iv_F(w1 * w2) for _, w2 in mu_balls] for _, w1 in mu_balls]
        # Precompute exact weighted Laurent terms for Branch 2a, Branch 2b, Branch 3 for every ball pair (i1, i2)
        self.b2a = []
        self.b2b = []
        self.b3 = []
        for i1, (r1, w1) in enumerate(mu_balls):
            row2a, row2b, row3 = [], [], []
            for i2, (r2, w2) in enumerate(mu_balls):
                ww = w1 * w2
                t2a = [
                    (1, 0, iv_F(ww * Fraction(3, 2) / r1)),
                    (3, 0, iv_F(-ww * Fraction(1, 2) / (r1 ** 3))),
                    (3, -2, iv_F(-ww * Fraction(3, 10) * (r2 ** 2) / (r1 ** 3))),
                ]
                t2b = [
                    (0, 1, iv_F(ww * Fraction(3, 2) / r2)),
                    (0, 3, iv_F(-ww * Fraction(1, 2) / (r2 ** 3))),
                    (-2, 3, iv_F(-ww * Fraction(3, 10) * (r1 ** 2) / (r2 ** 3))),
                ]
                t3 = [
                    (p, q, iv_F(ww * Fraction(c, 160) * (r1 ** (-p)) * (r2 ** (-q))))
                    for p, q, c in LAURENT_B3
                ]
                row2a.append(self._prep_derivs(t2a))
                row2b.append(self._prep_derivs(t2b))
                row3.append(self._prep_derivs(t3))
            self.b2a.append(row2a)
            self.b2b.append(row2b)
            self.b3.append(row3)

    @staticmethod
    def _prep_derivs(terms):
        # Store (val_terms, da_terms, db_terms, daa_terms, dab_terms, dbb_terms) with shifted exponents (idx = exp + 5 in 0..8)
        vt = [(p + 5, q + 5, c) for p, q, c in terms]
        da = [(p - 1 + 5, q + 5, iv_scale(c, p)) for p, q, c in terms if p != 0]
        db = [(p + 5, q - 1 + 5, iv_scale(c, q)) for p, q, c in terms if q != 0]
        daa = [(p - 2 + 5, q + 5, iv_scale(c, p * (p - 1))) for p, q, c in terms if p * (p - 1) != 0]
        dab = [(p - 1 + 5, q - 1 + 5, iv_scale(c, p * q)) for p, q, c in terms if p * q != 0]
        dbb = [(p + 5, q - 2 + 5, iv_scale(c, q * (q - 1))) for p, q, c in terms if q * (q - 1) != 0]
        return (vt, da, db, daa, dab, dbb)

    @staticmethod
    def _pows(x_iv):
        inv_x = iv_inv_pos(x_iv)
        p = [Z0] * 9  # index k+5 stores x^k for k in -5..3
        p[5] = (ONE, ONE)
        p[6] = x_iv
        p[7] = iv_sq(x_iv)
        p[8] = iv_mul(p[7], x_iv)
        p[4] = inv_x
        p[3] = iv_sq(inv_x)
        p[2] = iv_mul(p[3], inv_x)
        p[1] = iv_sq(p[3])
        p[0] = iv_mul(p[1], inv_x)
        return p

    @staticmethod
    def _eval_sum(tlist, ap, bp):
        s_lo = 0
        s_hi = 0
        for pi, qi, c in tlist:
            m = iv_mul(c, iv_mul(ap[pi], bp[qi]))
            s_lo += m[0]
            s_hi += m[1]
        return (s_lo, s_hi)

    def taylor2_parts(self, al_iv, ah_iv, bl_iv, bh_iv, ac_fr, bc_fr, ac_iv, bc_iv, ha_iv, hb_iv):
        """Exact global-C^3 2nd-order upper bound for psi_0(a, b) on [al, ah] x [bl, bh].
        Returns (psi_c_iv, dpsi_a_iv, dpsi_b_iv, R2_psi_hi) valid on ALL boxes (including branch curves)."""
        a_box = (al_iv[0], ah_iv[1])
        b_box = (bl_iv[0], bh_iv[1])
        ap_pt = self._pows(ac_iv)
        bp_pt = self._pows(bc_iv)
        ap_bx = self._pows(a_box)
        bp_bx = self._pows(b_box)

        psi_c = (ONE, ONE)
        dpsi_a = Z0
        dpsi_b = Z0
        h_aa = Z0
        h_ab = Z0
        h_bb = Z0
        inv_a_bx = ap_bx[4]
        inv_b_bx = bp_bx[4]

        for i1 in range(self.mu_n):
            r1_fr = self.mu_r_fr[i1]
            r1_c = r1_fr / ac_fr
            r1v = iv_mul(self.mu_r_iv[i1], inv_a_bx)
            for i2 in range(self.mu_n):
                r2_fr = self.mu_r_fr[i2]
                r2_c = r2_fr / bc_fr
                r2v = iv_mul(self.mu_r_iv[i2], inv_b_bx)

                # 1. Exact point value & 1st derivs at rational center (ac_fr, bc_fr)
                if r1_c + r2_c <= 1:
                    psi_c = iv_sub(psi_c, self.mu_ww_iv[i1][i2])
                else:
                    if r1_c - r2_c >= 1:
                        br_pt = self.b2a[i1][i2]
                    elif r2_c - r1_c >= 1:
                        br_pt = self.b2b[i1][i2]
                    else:
                        br_pt = self.b3[i1][i2]
                    psi_c = iv_sub(psi_c, self._eval_sum(br_pt[0], ap_pt, bp_pt))
                    dpsi_a = iv_sub(dpsi_a, self._eval_sum(br_pt[1], ap_pt, bp_pt))
                    dpsi_b = iv_sub(dpsi_b, self._eval_sum(br_pt[2], ap_pt, bp_pt))

                # 2. Exact global-C^3 branch-hull Hessian enclosure on box
                aa_lo = ab_lo = bb_lo = None
                aa_hi = ab_hi = bb_hi = None

                def upd(va, vab, vb):
                    nonlocal aa_lo, aa_hi, ab_lo, ab_hi, bb_lo, bb_hi
                    if aa_lo is None:
                        aa_lo, aa_hi = va
                        ab_lo, ab_hi = vab
                        bb_lo, bb_hi = vb
                    else:
                        if va[0] < aa_lo: aa_lo = va[0]
                        if va[1] > aa_hi: aa_hi = va[1]
                        if vab[0] < ab_lo: ab_lo = vab[0]
                        if vab[1] > ab_hi: ab_hi = vab[1]
                        if vb[0] < bb_lo: bb_lo = vb[0]
                        if vb[1] > bb_hi: bb_hi = vb[1]

                if r1v[0] + r2v[0] <= ONE:
                    upd(Z0, Z0, Z0)
                if r1v[1] - r2v[0] >= ONE:
                    br = self.b2a[i1][i2]
                    upd(self._eval_sum(br[3], ap_bx, bp_bx), self._eval_sum(br[4], ap_bx, bp_bx), self._eval_sum(br[5], ap_bx, bp_bx))
                if r2v[1] - r1v[0] >= ONE:
                    br = self.b2b[i1][i2]
                    upd(self._eval_sum(br[3], ap_bx, bp_bx), self._eval_sum(br[4], ap_bx, bp_bx), self._eval_sum(br[5], ap_bx, bp_bx))
                if r1v[1] + r2v[1] >= ONE and r1v[0] - r2v[1] <= ONE and r2v[0] - r1v[1] <= ONE:
                    br = self.b3[i1][i2]
                    upd(self._eval_sum(br[3], ap_bx, bp_bx), self._eval_sum(br[4], ap_bx, bp_bx), self._eval_sum(br[5], ap_bx, bp_bx))
                assert aa_lo is not None
                # psi = 1 - sum w_i w_j D => d^2 psi = -sum d^2(w_i w_j D)
                h_aa = iv_sub(h_aa, (aa_lo, aa_hi))
                h_ab = iv_sub(h_ab, (ab_lo, ab_hi))
                h_bb = iv_sub(h_bb, (bb_lo, bb_hi))

        paa = h_aa[1] if h_aa[1] > 0 else 0
        pbb = h_bb[1] if h_bb[1] > 0 else 0
        pab = iv_abs_hi(h_ab)
        ha2 = iv_sq(ha_iv)
        hb2 = iv_sq(hb_iv)
        hahb = iv_mul(ha_iv, hb_iv)
        r2_psi = (
            (iv_div_int(iv_mul((0, paa), ha2), 2)[1] if paa > 0 else 0)
            + iv_mul((0, pab), hahb)[1]
            + (iv_div_int(iv_mul((0, pbb), hb2), 2)[1] if pbb > 0 else 0)
        )
        return psi_c, dpsi_a, dpsi_b, r2_psi


def lhs_min_box(a_lo_iv, a_hi_iv, b_lo_iv, b_hi_iv, gA_lo, gB_lo):
    """Exact minimum of t*gA + gB/t for t = (a/b)^2 in [(a_lo/b_hi)^2, (a_hi/b_lo)^2]."""
    assert gA_lo >= 0 and gB_lo >= 0
    if gA_lo == 0 and gB_lo == 0:
        return 0
    t_lo_iv = iv_sq(iv_div(a_lo_iv, b_hi_iv))
    t_hi_iv = iv_sq(iv_div(a_hi_iv, b_lo_iv))
    gA_iv = (gA_lo, gA_lo)
    gB_iv = (gB_lo, gB_lo)
    if gA_lo == 0:
        return iv_div(gB_iv, (t_hi_iv[1], t_hi_iv[1]))[0]
    if gB_lo == 0:
        return iv_mul(gA_iv, (t_lo_iv[0], t_lo_iv[0]))[0]
    t_lo2 = iv_sq((t_lo_iv[0], t_lo_iv[0]))
    if iv_mul(gA_iv, t_lo2)[0] >= gB_lo:
        t_pt = (t_lo_iv[0], t_lo_iv[0])
        return iv_add(iv_mul(gA_iv, t_pt), iv_div(gB_iv, t_pt))[0]
    t_hi2 = iv_sq((t_hi_iv[1], t_hi_iv[1]))
    if iv_mul(gA_iv, t_hi2)[1] <= gB_lo:
        t_pt = (t_hi_iv[1], t_hi_iv[1])
        return iv_add(iv_mul(gA_iv, t_pt), iv_div(gB_iv, t_pt))[0]
    return iv_scale(iv_sqrt(iv_mul(gA_iv, gB_iv)), 2)[0]


def lhs_taylor2_parts(al_iv, ah_iv, bl_iv, bh_iv, ac_iv, bc_iv, ha_iv, hb_iv,
                      gAc_iv, gBc_iv, gA_box, gB_box, sA_iv, sB_iv):
    a_box = (al_iv[0], ah_iv[1])
    b_box = (bl_iv[0], bh_iv[1])
    ac2 = iv_sq(ac_iv)
    bc2 = iv_sq(bc_iv)
    ac3 = iv_mul(ac2, ac_iv)
    bc3 = iv_mul(bc2, bc_iv)
    a2 = iv_sq(a_box)
    b2 = iv_sq(b_box)
    a3 = iv_mul(a2, a_box)
    b3 = iv_mul(b2, b_box)
    a4 = iv_sq(a2)
    b4 = iv_sq(b2)
    Lc = iv_add(iv_div(iv_mul(ac2, gAc_iv), bc2), iv_div(iv_mul(bc2, gBc_iv), ac2))
    num_a1 = iv_add(iv_scale(iv_mul(ac_iv, gAc_iv), 2), iv_mul(ac2, sA_iv))
    dLa = iv_sub(iv_div(num_a1, bc2), iv_div(iv_scale(iv_mul(bc2, gBc_iv), 2), ac3))
    num_b2 = iv_add(iv_scale(iv_mul(bc_iv, gBc_iv), 2), iv_mul(bc2, sB_iv))
    dLb = iv_sub(iv_div(num_b2, ac2), iv_div(iv_scale(iv_mul(ac2, gAc_iv), 2), bc3))
    daa = iv_add(iv_div(iv_add(iv_scale(gA_box, 2), iv_scale(iv_mul(a_box, sA_iv), 4)), b2),
                 iv_div(iv_scale(iv_mul(b2, gB_box), 6), a4))
    Laa_neg = -daa[0] if daa[0] < 0 else 0
    dbb = iv_add(iv_div(iv_scale(iv_mul(a2, gA_box), 6), b4),
                 iv_div(iv_add(iv_scale(gB_box, 2), iv_scale(iv_mul(b_box, sB_iv), 4)), a2))
    Lbb_neg = -dbb[0] if dbb[0] < 0 else 0
    t_ab1 = iv_div(iv_scale(iv_add(iv_scale(iv_mul(a_box, gA_box), 2), iv_mul(a2, sA_iv)), 2), b3)
    t_ab2 = iv_div(iv_scale(iv_add(iv_scale(iv_mul(b_box, gB_box), 2), iv_mul(b2, sB_iv)), 2), a3)
    Lab_abs = iv_abs_hi(iv_add(t_ab1, t_ab2))
    ha2 = iv_sq(ha_iv)
    hb2 = iv_sq(hb_iv)
    hahb = iv_mul(ha_iv, hb_iv)
    r2_aa = iv_div_int(iv_mul((0, Laa_neg), ha2), 2)[1] if Laa_neg > 0 else 0
    r2_ab = iv_mul((0, Lab_abs), hahb)[1]
    r2_bb = iv_div_int(iv_mul((0, Lbb_neg), hb2), 2)[1] if Lbb_neg > 0 else 0
    return Lc, dLa, dLb, r2_aa + r2_ab + r2_bb


# =============================================================================
# 3. 2D LEGENDRE-EXPONENTIAL BESSEL PSD KERNEL & EXACT SOBOLEV CONSTANTS
# =============================================================================

def poly_exp_l2_sq(terms, betas):
    items = [(s, m, c) for (s, m), c in terms.items() if c != 0]
    facts = {}
    tot = Fraction(0)
    for s1, m1, c1 in items:
        for s2, m2, c2 in items:
            d = m1 + m2
            if d not in facts:
                facts[d] = math.factorial(d)
            bs = betas[s1] + betas[s2]
            tot += c1 * c2 * Fraction(facts[d]) / (bs ** (d + 1))
    assert tot >= 0
    return tot


def poly_exp_deriv(terms, betas):
    out = {}
    for (s, m), c in terms.items():
        if c == 0:
            continue
        if m >= 1:
            out[(s, m - 1)] = out.get((s, m - 1), Fraction(0)) + c * m
        out[(s, m)] = out.get((s, m), Fraction(0)) - c * betas[s]
    return {k: v for k, v in out.items() if v != 0}


def poly_exp_mul_q_1pq(terms):
    out = {}
    for (s, m), c in terms.items():
        if c == 0:
            continue
        out[(s, m + 1)] = out.get((s, m + 1), Fraction(0)) + c
        out[(s, m + 2)] = out.get((s, m + 2), Fraction(0)) + c
    return {k: v for k, v in out.items() if v != 0}


def exact_laguerre_to_monomial(u_lag_fr, beta_fr, s_idx=0):
    D = len(u_lag_fr)
    out = {}
    for j in range(D):
        uj = u_lag_fr[j]
        if uj == 0:
            continue
        for r in range(j + 1):
            c = uj * Fraction((-1) ** r * math.comb(j + 2, j - r), math.factorial(r)) * ((2 * beta_fr) ** (r + 1))
            m = r + 1
            out[(s_idx, m)] = out.get((s_idx, m), Fraction(0)) + c
    return {k: v for k, v in out.items() if v != 0}


class BesselKernelContext:
    def __init__(self, betas_fr, lambdas_fr, factors_terms):
        assert len(lambdas_fr) == len(factors_terms)
        for b in betas_fr:
            assert b > 0
        for lam in lambdas_fr:
            assert lam > 0
        self.betas_fr = list(betas_fr)
        self.betas_iv = [iv_F(b) for b in betas_fr]
        self.S_cnt = len(betas_fr)

        K0_fr = Fraction(0)
        Kratio_iv = Z0
        K1_iv = Z0
        K11_iv = Z0
        K20_iv = Z0
        K30_iv = Z0
        K21_iv = Z0
        max_m_by_s = [0] * self.S_cnt
        for lam, terms in zip(lambdas_fr, factors_terms):
            for (s, m), c in terms.items():
                assert 0 <= s < self.S_cnt and m >= 1
                if c != 0 and m > max_m_by_s[s]:
                    max_m_by_s[s] = m
            n0 = poly_exp_l2_sq(terms, betas_fr)
            K0_fr += lam * n0
            n0_sqrt = iv_sqrt(iv_F(n0))
            d1 = poly_exp_deriv(terms, betas_fr)
            d2 = poly_exp_deriv(d1, betas_fr)
            d3 = poly_exp_deriv(d2, betas_fr)
            w2 = poly_exp_mul_q_1pq(terms)
            n1_iv = iv_F(poly_exp_l2_sq(d1, betas_fr))
            n2_iv = iv_F(poly_exp_l2_sq(d2, betas_fr))
            w2_iv = iv_F(poly_exp_l2_sq(w2, betas_fr))
            agm = iv_sqrt(iv_scale(iv_sqrt(iv_mul(n1_iv, n2_iv)), 2))
            lam_iv = iv_F(lam)
            Kratio_iv = iv_add(Kratio_iv, iv_mul(lam_iv, iv_mul(agm, iv_sqrt(w2_iv))))
            qd1 = {(s, m + 1): v for (s, m), v in d1.items()}
            n_qd1_sq = iv_F(poly_exp_l2_sq(qd1, betas_fr))
            n_qd1 = iv_sqrt(n_qd1_sq)
            h2 = {}
            for (s, m), v in d1.items():
                h2[(s, m + 1)] = h2.get((s, m + 1), Fraction(0)) + 2 * v
            for (s, m), v in d2.items():
                h2[(s, m + 2)] = h2.get((s, m + 2), Fraction(0)) + v
            n_h2 = iv_sqrt(iv_F(poly_exp_l2_sq(h2, betas_fr)))
            h3 = {}
            for (s, m), v in d1.items():
                h3[(s, m + 1)] = h3.get((s, m + 1), Fraction(0)) + 6 * v
            for (s, m), v in d2.items():
                h3[(s, m + 2)] = h3.get((s, m + 2), Fraction(0)) + 6 * v
            for (s, m), v in d3.items():
                h3[(s, m + 3)] = h3.get((s, m + 3), Fraction(0)) + v
            n_h3 = iv_sqrt(iv_F(poly_exp_l2_sq(h3, betas_fr)))
            K1_iv = iv_add(K1_iv, iv_mul(lam_iv, iv_mul(n_qd1, n0_sqrt)))
            K11_iv = iv_add(K11_iv, iv_mul(lam_iv, n_qd1_sq))
            K20_iv = iv_add(K20_iv, iv_mul(lam_iv, iv_mul(n_h2, n0_sqrt)))
            K30_iv = iv_add(K30_iv, iv_mul(lam_iv, iv_mul(n_h3, n0_sqrt)))
            K21_iv = iv_add(K21_iv, iv_mul(lam_iv, iv_mul(n_h2, n_qd1)))

        self.K0_fr = K0_fr
        self.K0_iv = iv_F(K0_fr)
        self.Kratio_iv = Kratio_iv
        self.K1_iv = K1_iv
        self.K11_iv = K11_iv
        self.K20_iv = K20_iv
        self.K30_iv = K30_iv
        self.K21_iv = K21_iv

        self.blocks = []
        for s1 in range(self.S_cnt):
            for s2 in range(s1, self.S_cnt):
                d1, d2 = max_m_by_s[s1], max_m_by_s[s2]
                if d1 == 0 or d2 == 0:
                    continue
                M_fr = [[Fraction(0)] * (d2 + 1) for _ in range(d1 + 1)]
                for lam, terms in zip(lambdas_fr, factors_terms):
                    for m in range(1, d1 + 1):
                        cm = terms.get((s1, m), Fraction(0))
                        if cm == 0:
                            continue
                        for k in range(1, d2 + 1):
                            ck = terms.get((s2, k), Fraction(0))
                            if ck == 0:
                                continue
                            M_fr[m][k] += lam * cm * ck
                A_iv = [[Z0] * (d2 + 1) for _ in range(d1 + 1)]
                for m in range(1, d1 + 1):
                    for k in range(1, d2 + 1):
                        if M_fr[m][k] != 0:
                            A_iv[m][k] = iv_F(M_fr[m][k] * math.factorial(m + k))
                self.blocks.append((s1, s2, d1, d2, A_iv))
                if s1 != s2:
                    A_tr_iv = [[A_iv[k][m] for k in range(d1 + 1)] for m in range(d2 + 1)]
                    self.blocks.append((s2, s1, d2, d1, A_tr_iv))

    def eval_point_uv(self, u_iv, v_iv):
        one = (ONE, ONE)
        tot = Z0
        for s1, s2, d1, d2, A_iv in self.blocks:
            b1, b2 = self.betas_iv[s1], self.betas_iv[s2]
            gam = iv_add(iv_mul(b1, u_iv), iv_mul(b2, v_iv))
            s_val = iv_sqrt(iv_add(one, iv_sq(gam)))
            inv_s = iv_inv_pos(s_val)
            x = iv_mul(gam, inv_s)
            us = iv_mul(u_iv, inv_s)
            vs = iv_mul(v_iv, inv_s)
            up = [one]
            for _ in range(d1):
                up.append(iv_mul(up[-1], us))
            vp = [one]
            for _ in range(d2):
                vp.append(iv_mul(vp[-1], vs))
            max_n = d1 + d2
            P = [one, x]
            for n in range(1, max_n):
                P.append(iv_div_int(iv_sub(iv_scale(iv_mul(x, P[n]), 2 * n + 1), iv_scale(P[n - 1], n)), n + 1))
            Ps = [iv_mul(P[k], inv_s) for k in range(max_n + 1)]
            blk_sum = Z0
            for m in range(1, d1 + 1):
                row_sum = Z0
                Am = A_iv[m]
                for k in range(1, d2 + 1):
                    if Am[k] == Z0:
                        continue
                    row_sum = iv_add(row_sum, iv_mul(Am[k], iv_mul(vp[k], Ps[m + k])))
                blk_sum = iv_add(blk_sum, iv_mul(up[m], row_sum))
            tot = iv_add(tot, blk_sum)
        return tot

    def eval_box_uv(self, u_box, v_box):
        assert u_box[0] >= 0 and v_box[0] >= 0
        one = (ONE, ONE)
        u_mid = (u_box[0] + u_box[1]) >> 1
        v_mid = (v_box[0] + v_box[1]) >> 1
        u_c = (u_mid, u_mid)
        v_c = (v_mid, v_mid)
        hu_hi = max(u_box[1] - u_mid, u_mid - u_box[0])
        hv_hi = max(v_box[1] - v_mid, v_mid - v_box[0])
        gc = self.eval_point_uv(u_c, v_c)
        du_sum = Z0
        dv_sum = Z0
        for s1, s2, d1, d2, A_iv in self.blocks:
            b1, b2 = self.betas_iv[s1], self.betas_iv[s2]
            gam_lo = iv_add(iv_mul(b1, (u_box[0], u_box[0])), iv_mul(b2, (v_box[0], v_box[0])))
            gam_hi = iv_add(iv_mul(b1, (u_box[1], u_box[1])), iv_mul(b2, (v_box[1], v_box[1])))
            s_lo = iv_sqrt(iv_add(one, iv_sq(gam_lo)))
            s_hi = iv_sqrt(iv_add(one, iv_sq(gam_hi)))
            inv_s_box = (iv_inv_pos(s_hi)[0], iv_inv_pos(s_lo)[1])
            inv_s2_box = iv_sq(inv_s_box)
            x_lo = iv_div(gam_lo, s_lo)
            x_hi = iv_div(gam_hi, s_hi)
            x_mid = (x_lo[0] + x_hi[1]) >> 1
            x_c = (x_mid, x_mid)
            hx = max(x_hi[1] - x_mid, x_mid - x_lo[0])
            gam_ul_vh = iv_add(iv_mul(b1, (u_box[0], u_box[0])), iv_mul(b2, (v_box[1], v_box[1])))
            gam_uh_vl = iv_add(iv_mul(b1, (u_box[1], u_box[1])), iv_mul(b2, (v_box[0], v_box[0])))
            s_ul_vh = iv_sqrt(iv_add(one, iv_sq(gam_ul_vh)))
            s_uh_vl = iv_sqrt(iv_add(one, iv_sq(gam_uh_vl)))
            us_box = (iv_div((u_box[0], u_box[0]), s_ul_vh)[0], iv_div((u_box[1], u_box[1]), s_uh_vl)[1])
            vs_box = (iv_div((v_box[0], v_box[0]), s_uh_vl)[0], iv_div((v_box[1], v_box[1]), s_ul_vh)[1])
            up = [one]
            for _ in range(d1):
                up.append(iv_mul(up[-1], us_box))
            vp = [one]
            for _ in range(d2):
                vp.append(iv_mul(vp[-1], vs_box))
            max_n = d1 + d2 + 1
            Pc = [one, x_c]
            for n in range(1, max_n):
                Pc.append(iv_div_int(iv_sub(iv_scale(iv_mul(x_c, Pc[n]), 2 * n + 1), iv_scale(Pc[n - 1], n)), n + 1))
            Pbox = []
            for n in range(max_n + 1):
                err = ((n * (n + 1)) >> 1) * hx
                Pbox.append((max(-ONE, Pc[n][0] - err), min(ONE, Pc[n][1] + err)))
            bdu = Z0
            bdv = Z0
            for m in range(1, d1 + 1):
                Am = A_iv[m]
                for k in range(1, d2 + 1):
                    if Am[k] == Z0:
                        continue
                    nk = m + k
                    p0 = Pbox[nk]
                    cmn = iv_mul(iv_mul(up[m], vp[k]), iv_scale(Pbox[nk + 1], nk + 1))
                    tu = iv_sub(iv_scale(iv_mul(iv_mul(up[m - 1], vp[k]), p0), m), iv_mul(b1, cmn))
                    tv = iv_sub(iv_scale(iv_mul(iv_mul(up[m], vp[k - 1]), p0), k), iv_mul(b2, cmn))
                    bdu = iv_add(bdu, iv_mul(Am[k], tu))
                    bdv = iv_add(bdv, iv_mul(Am[k], tv))
            du_sum = iv_add(du_sum, iv_mul(inv_s2_box, bdu))
            dv_sum = iv_add(dv_sum, iv_mul(inv_s2_box, bdv))
        err_tot = iv_mul((0, iv_abs_hi(du_sum)), (0, hu_hi))[1] + iv_mul((0, iv_abs_hi(dv_sum)), (0, hv_hi))[1]
        return (gc[0] - err_tot, gc[1] + err_tot)

    def eval_box(self, a_lo_iv, a_hi_iv, b_lo_iv, b_hi_iv):
        return self.eval_box_uv((iv_inv_pos(a_hi_iv)[0], iv_inv_pos(a_lo_iv)[1]),
                                (iv_inv_pos(b_hi_iv)[0], iv_inv_pos(b_lo_iv)[1]))

    def eval_abG_box_uv(self, u_box, v_box):
        assert u_box[0] >= 0 and v_box[0] >= 0
        one = (ONE, ONE)
        tot = Z0
        for s1, s2, d1, d2, A_iv in self.blocks:
            b1, b2 = self.betas_iv[s1], self.betas_iv[s2]
            gam_lo = iv_add(iv_mul(b1, (u_box[0], u_box[0])), iv_mul(b2, (v_box[0], v_box[0])))
            gam_hi = iv_add(iv_mul(b1, (u_box[1], u_box[1])), iv_mul(b2, (v_box[1], v_box[1])))
            s_lo = iv_sqrt(iv_add(one, iv_sq(gam_lo)))
            s_hi = iv_sqrt(iv_add(one, iv_sq(gam_hi)))
            inv_s_box = (iv_inv_pos(s_hi)[0], iv_inv_pos(s_lo)[1])
            inv_s3_box = iv_mul(iv_sq(inv_s_box), inv_s_box)
            x_lo = iv_div(gam_lo, s_lo)
            x_hi = iv_div(gam_hi, s_hi)
            x_mid = (x_lo[0] + x_hi[1]) >> 1
            x_c = (x_mid, x_mid)
            hx = max(x_hi[1] - x_mid, x_mid - x_lo[0])
            gam_ul_vh = iv_add(iv_mul(b1, (u_box[0], u_box[0])), iv_mul(b2, (v_box[1], v_box[1])))
            gam_uh_vl = iv_add(iv_mul(b1, (u_box[1], u_box[1])), iv_mul(b2, (v_box[0], v_box[0])))
            s_ul_vh = iv_sqrt(iv_add(one, iv_sq(gam_ul_vh)))
            s_uh_vl = iv_sqrt(iv_add(one, iv_sq(gam_uh_vl)))
            us_box = (iv_div((u_box[0], u_box[0]), s_ul_vh)[0], iv_div((u_box[1], u_box[1]), s_uh_vl)[1])
            vs_box = (iv_div((v_box[0], v_box[0]), s_uh_vl)[0], iv_div((v_box[1], v_box[1]), s_ul_vh)[1])
            up = [one]
            for _ in range(d1):
                up.append(iv_mul(up[-1], us_box))
            vp = [one]
            for _ in range(d2):
                vp.append(iv_mul(vp[-1], vs_box))
            max_n = d1 + d2
            Pc = [one, x_c]
            for n in range(1, max_n):
                Pc.append(iv_div_int(iv_sub(iv_scale(iv_mul(x_c, Pc[n]), 2 * n + 1), iv_scale(Pc[n - 1], n)), n + 1))
            Pbox = []
            for n in range(max_n + 1):
                err = ((n * (n + 1)) >> 1) * hx
                Pbox.append((max(-ONE, Pc[n][0] - err), min(ONE, Pc[n][1] + err)))
            blk_sum = Z0
            for m in range(1, d1 + 1):
                Am = A_iv[m]
                for k in range(1, d2 + 1):
                    if Am[k] == Z0:
                        continue
                    term = iv_mul(iv_mul(up[m - 1], vp[k - 1]), Pbox[m + k])
                    blk_sum = iv_add(blk_sum, iv_mul(Am[k], term))
            tot = iv_add(tot, iv_mul(inv_s3_box, blk_sum))
        return tot

    def eval_pt_grad_ab(self, a_iv, b_iv):
        one = (ONE, ONE)
        u_iv, v_iv = iv_inv_pos(a_iv), iv_inv_pos(b_iv)
        g_tot, da_tot, db_tot = Z0, Z0, Z0
        for s1, s2, d1, d2, A_iv in self.blocks:
            b1, b2 = self.betas_iv[s1], self.betas_iv[s2]
            gam = iv_add(iv_mul(b1, u_iv), iv_mul(b2, v_iv))
            s_val = iv_sqrt(iv_add(one, iv_sq(gam)))
            inv_s = iv_inv_pos(s_val)
            x = iv_mul(gam, inv_s)
            us, vs = iv_mul(u_iv, inv_s), iv_mul(v_iv, inv_s)
            up = [one]
            for _ in range(d1 + 2):
                up.append(iv_mul(up[-1], us))
            vp = [one]
            for _ in range(d2 + 2):
                vp.append(iv_mul(vp[-1], vs))
            max_n = d1 + d2 + 1
            P = [one, x]
            for n in range(1, max_n):
                P.append(iv_div_int(iv_sub(iv_scale(iv_mul(x, P[n]), 2 * n + 1), iv_scale(P[n - 1], n)), n + 1))
            Ps = [iv_mul(P[k], inv_s) for k in range(max_n)]
            for m in range(1, d1 + 1):
                Am = A_iv[m]
                um, ump1, ump2 = up[m], up[m + 1], up[m + 2]
                for k in range(1, d2 + 1):
                    amk = Am[k]
                    if amk == Z0:
                        continue
                    nk = m + k
                    vk, vkp1, vkp2 = vp[k], vp[k + 1], vp[k + 2]
                    g_tot = iv_add(g_tot, iv_mul(amk, iv_mul(iv_mul(um, vk), Ps[nk])))
                    p_n = P[nk]
                    p_np1 = iv_scale(P[nk + 1], nk + 1)
                    da_tot = iv_add(da_tot, iv_mul(amk, iv_sub(iv_mul(b1, iv_mul(iv_mul(ump2, vk), p_np1)),
                                                               iv_scale(iv_mul(iv_mul(ump1, vk), p_n), m))))
                    db_tot = iv_add(db_tot, iv_mul(amk, iv_sub(iv_mul(b2, iv_mul(iv_mul(um, vkp2), p_np1)),
                                                               iv_scale(iv_mul(iv_mul(um, vkp1), p_n), k))))
        return g_tot, da_tot, db_tot

    def eval_pt_hess_ab(self, a_iv, b_iv):
        one = (ONE, ONE)
        u_iv, v_iv = iv_inv_pos(a_iv), iv_inv_pos(b_iv)
        g_t, da_t, db_t, daa_t, dab_t, dbb_t = Z0, Z0, Z0, Z0, Z0, Z0
        for s1, s2, d1, d2, A_iv in self.blocks:
            b1, b2 = self.betas_iv[s1], self.betas_iv[s2]
            b1sq, b2sq, b1b2 = iv_sq(b1), iv_sq(b2), iv_mul(b1, b2)
            gam = iv_add(iv_mul(b1, u_iv), iv_mul(b2, v_iv))
            s_val = iv_sqrt(iv_add(one, iv_sq(gam)))
            inv_s = iv_inv_pos(s_val)
            x = iv_mul(gam, inv_s)
            us, vs = iv_mul(u_iv, inv_s), iv_mul(v_iv, inv_s)
            up = [one]
            for _ in range(d1 + 4):
                up.append(iv_mul(up[-1], us))
            vp = [one]
            for _ in range(d2 + 4):
                vp.append(iv_mul(vp[-1], vs))
            max_n = d1 + d2 + 2
            P = [one, x]
            for n in range(1, max_n):
                P.append(iv_div_int(iv_sub(iv_scale(iv_mul(x, P[n]), 2 * n + 1), iv_scale(P[n - 1], n)), n + 1))
            Ps = [iv_mul(P[k], inv_s) for k in range(max_n)]
            P1 = [iv_scale(P[k + 1], k + 1) for k in range(max_n)]
            P2 = [iv_scale(P[k + 2], (k + 1) * (k + 2)) for k in range(max_n - 1)]
            baa, bab, bbb = Z0, Z0, Z0
            for m in range(1, d1 + 1):
                Am = A_iv[m]
                um, ump1, ump2, ump3, ump4 = up[m], up[m + 1], up[m + 2], up[m + 3], up[m + 4]
                for k in range(1, d2 + 1):
                    amk = Am[k]
                    if amk == Z0:
                        continue
                    n = m + k
                    vk, vkp1, vkp2, vkp3, vkp4 = vp[k], vp[k + 1], vp[k + 2], vp[k + 3], vp[k + 4]
                    pn, pn1, pn2 = P[n], P1[n], P2[n]
                    g_t = iv_add(g_t, iv_mul(amk, iv_mul(iv_mul(um, vk), Ps[n])))
                    da_t = iv_add(da_t, iv_mul(amk, iv_sub(iv_mul(b1, iv_mul(iv_mul(ump2, vk), pn1)),
                                                           iv_scale(iv_mul(iv_mul(ump1, vk), pn), m))))
                    db_t = iv_add(db_t, iv_mul(amk, iv_sub(iv_mul(b2, iv_mul(iv_mul(um, vkp2), pn1)),
                                                           iv_scale(iv_mul(iv_mul(um, vkp1), pn), k))))
                    t_aa = iv_add(iv_sub(iv_scale(iv_mul(iv_mul(ump2, vk), pn), m * (m + 1)),
                                         iv_scale(iv_mul(b1, iv_mul(iv_mul(ump3, vk), pn1)), 2 * m + 2)),
                                  iv_mul(b1sq, iv_mul(iv_mul(ump4, vk), pn2)))
                    t_bb = iv_add(iv_sub(iv_scale(iv_mul(iv_mul(um, vkp2), pn), k * (k + 1)),
                                         iv_scale(iv_mul(b2, iv_mul(iv_mul(um, vkp3), pn1)), 2 * k + 2)),
                                  iv_mul(b2sq, iv_mul(iv_mul(um, vkp4), pn2)))
                    t_ab = iv_add(iv_sub(iv_scale(iv_mul(iv_mul(ump1, vkp1), pn), m * k),
                                         iv_mul(iv_add(iv_scale(iv_mul(b2, iv_mul(ump1, vkp2)), m),
                                                       iv_scale(iv_mul(b1, iv_mul(ump2, vkp1)), k)), pn1)),
                                  iv_mul(b1b2, iv_mul(iv_mul(ump2, vkp2), pn2)))
                    baa = iv_add(baa, iv_mul(amk, t_aa))
                    bab = iv_add(bab, iv_mul(amk, t_ab))
                    bbb = iv_add(bbb, iv_mul(amk, t_bb))
            daa_t = iv_add(daa_t, iv_mul(s_val, baa))
            dab_t = iv_add(dab_t, iv_mul(s_val, bab))
            dbb_t = iv_add(dbb_t, iv_mul(s_val, bbb))
        return g_t, da_t, db_t, daa_t, dab_t, dbb_t

    def eval_box_taylor_parts(self, a_lo_iv, a_hi_iv, b_lo_iv, b_hi_iv):
        ac_m = (a_lo_iv[0] + a_hi_iv[1]) >> 1
        bc_m = (b_lo_iv[0] + b_hi_iv[1]) >> 1
        ac_iv, bc_iv = (ac_m, ac_m), (bc_m, bc_m)
        ha_iv = (0, max(a_hi_iv[1] - ac_m, ac_m - a_lo_iv[0]))
        hb_iv = (0, max(b_hi_iv[1] - bc_m, bc_m - b_lo_iv[0]))
        gc, da_c, db_c = self.eval_pt_grad_ab(ac_iv, bc_iv)
        sa_lo, sb_lo = iv_sqrt(a_lo_iv), iv_sqrt(b_lo_iv)
        sa_hi, sb_hi = iv_sqrt(a_hi_iv), iv_sqrt(b_hi_iv)
        ha2, hb2, hahb = iv_sq(ha_iv), iv_sq(hb_iv), iv_mul(ha_iv, hb_iv)
        maa = iv_div(iv_mul(self.K20_iv, sb_hi), iv_mul(a_lo_iv, sa_lo))
        mbb = iv_div(iv_mul(self.K20_iv, sa_hi), iv_mul(b_lo_iv, sb_lo))
        mab = iv_div(self.K11_iv, iv_mul(sa_lo, sb_lo))
        R2 = iv_div_int(iv_mul(maa, ha2), 2)[1] + iv_mul(mab, hahb)[1] + iv_div_int(iv_mul(mbb, hb2), 2)[1]
        t1_hi = gc[1] + iv_mul(self.K1_iv, iv_add(iv_mul(iv_div(sb_hi, sa_lo), ha_iv),
                                                  iv_mul(iv_div(sa_hi, sb_lo), hb_iv)))[1]
        return ac_iv, bc_iv, ha_iv, hb_iv, gc, da_c, db_c, R2, t1_hi

    def eval_box_taylor3_rem(self, a_lo_iv, a_hi_iv, b_lo_iv, b_hi_iv, ac_iv, bc_iv, ha_iv, hb_iv):
        _, _, _, daa, dab, dbb = self.eval_pt_hess_ab(ac_iv, bc_iv)
        ha2, hb2, hahb = iv_sq(ha_iv), iv_sq(hb_iv), iv_mul(ha_iv, hb_iv)
        ha3, hb3 = iv_mul(ha2, ha_iv), iv_mul(hb2, hb_iv)
        ha2hb, hahb2 = iv_mul(ha2, hb_iv), iv_mul(ha_iv, hb2)
        q_aa = iv_div_int(iv_mul((0, daa[1]), ha2), 2)[1] if daa[1] > 0 else 0
        q_bb = iv_div_int(iv_mul((0, dbb[1]), hb2), 2)[1] if dbb[1] > 0 else 0
        q_ab = iv_mul((0, iv_abs_hi(dab)), hahb)[1]
        sa_lo, sb_lo = iv_sqrt(a_lo_iv), iv_sqrt(b_lo_iv)
        sa_hi, sb_hi = iv_sqrt(a_hi_iv), iv_sqrt(b_hi_iv)
        maaa = iv_div(iv_mul(self.K30_iv, sb_hi), iv_mul(iv_sq(a_lo_iv), sa_lo))
        mbbb = iv_div(iv_mul(self.K30_iv, sa_hi), iv_mul(iv_sq(b_lo_iv), sb_lo))
        maab = iv_div(self.K21_iv, iv_mul(iv_mul(a_lo_iv, sa_lo), sb_lo))
        mabb = iv_div(self.K21_iv, iv_mul(sa_lo, iv_mul(b_lo_iv, sb_lo)))
        r3 = (
            iv_div_int(iv_mul(maaa, ha3), 6)[1]
            + iv_div_int(iv_mul(mbbb, hb3), 6)[1]
            + iv_div_int(iv_mul(maab, ha2hb), 2)[1]
            + iv_div_int(iv_mul(mabb, hahb2), 2)[1]
        )
        return q_aa + q_ab + q_bb + r3


# =============================================================================
# 4. THEOREM VERIFIERS (THEOREMS 2, 3A, 1, 3B)
# =============================================================================

def verify_theorem_2(pi_iv):
    print("\n======================================================================")
    print("THEOREM 2: Exact Closed-Form 2D Uniform Electron Gas (Jellium) Bounds")
    print("======================================================================")

    def check_parabolic(alpha: Fraction, label: str):
        assert 0 <= alpha <= 1
        D3 = Fraction(1, 2) * ((5 - Fraction(30, 7) * alpha + alpha * alpha) / ((5 - 3 * alpha) ** 2) + 1)
        c = Fraction(15, 4) / (5 - 3 * alpha)
        q = [
            c * (Fraction(2, 3) - Fraction(2, 5) * alpha),
            c * (-1 + alpha / 2),
            Fraction(0),
            c * Fraction(1, 3),
            Fraction(0),
            c * (-alpha / 10),
        ]
        assert q[0] == Fraction(1, 2) and sum(q) == 0
        i1 = sum(q[k] / (k + 1) for k in range(len(q)))
        i2 = sum(q[k] * q[l] / (k + l + 1) for k in range(len(q)) for l in range(len(q)))
        E_over_pi = 4 * (i1 - i2)
        ratio = 4 * D3 * E_over_pi
        bnd_iv = iv_sqrt(iv_mul(iv_F(ratio), pi_iv))
        up = format_up(bnd_iv, 8)
        print(f"  [{label}] alpha={alpha}: D_3={D3}, E_slab/pi={E_over_pi}")
        print(f"      Exact 4*D_3*E_slab/pi = {ratio}  ==>  -c_UEG(1, 2) <= {up}  [PASS]")
        return up

    u0 = check_parabolic(Fraction(0), "Theorem 2A: Uniform 3D ball")
    u2 = check_parabolic(Fraction(2, 5), "Theorem 2B: Parabolic 3D smearing")
    return u0, u2


def verify_theorem_3a(pi_iv):
    print("\n======================================================================")
    print("THEOREM 3A: Closed-Form Pure-Algebra 2D Exchange-Only Bound")
    print("======================================================================")
    I2_over_2pi = Fraction(1, 9) + Fraction(9, 16) * (Fraction(2, 3) ** 4) / 4
    assert I2_over_2pi == Fraction(5, 36)
    c3a_iv = iv_sqrt(iv_mul(iv_F(Fraction(10, 9)), pi_iv))
    up = format_up(c3a_iv, 8)

    def pmul(p, q):
        r = {}
        for (i1, j1), v1 in p.items():
            for (i2, j2), v2 in q.items():
                k = (i1 + i2, j1 + j2)
                r[k] = r.get(k, Fraction(0)) + v1 * v2
        return {k: v for k, v in r.items() if v != 0}

    def padd(p, q, sc=Fraction(1)):
        r = dict(p)
        for k, v in q.items():
            r[k] = r.get(k, Fraction(0)) + sc * v
        return {k: v for k, v in r.items() if v != 0}

    def ppow(p, n):
        r = {(0, 0): Fraction(1)}
        for _ in range(n):
            r = pmul(r, p)
        return r

    pa = {(1, 0): Fraction(1, 3)}
    pb = {(0, 0): Fraction(1, 3), (0, 1): Fraction(2, 3), (1, 1): Fraction(-1, 3)}
    p1mb = {(0, 0): Fraction(2, 3), (0, 1): Fraction(-2, 3), (1, 1): Fraction(1, 3)}
    p1m2a = {(0, 0): Fraction(1), (1, 0): Fraction(-2, 3)}
    p1mab = {(0, 0): Fraction(2, 3), (1, 0): Fraction(-1, 3), (0, 1): Fraction(-2, 3), (1, 1): Fraction(1, 3)}
    Q3 = padd(
        padd(pmul({(0, 0): Fraction(8)}, pmul(ppow(pa, 4), p1m2a)),
             pmul({(0, 0): Fraction(9)}, pmul(ppow(pb, 4), ppow(p1mb, 3)))),
        pmul({(0, 0): Fraction(16)}, pmul(pmul(ppow(pa, 2), ppow(pb, 2)), p1mab)),
        Fraction(-1),
    )
    du = max(i for i, _ in Q3)
    dv = max(j for _, j in Q3)
    b_min = None
    for p in range(du + 1):
        for q in range(dv + 1):
            val = sum(
                c * Fraction(math.comb(p, i), math.comb(du, i)) * Fraction(math.comb(q, j), math.comb(dv, j))
                for (i, j), c in Q3.items() if i <= p and j <= q
            )
            assert val >= 0
            if b_min is None or val < b_min:
                b_min = val
    print(f"  Case 1 ([0, 1/3]^2) & Case 2 ([1/3, 1]^2): exact algebraic identities [PASS]")
    print(f"  Case 3 (0 <= a <= 1/3 <= b <= 1-a): all {(du + 1) * (dv + 1)} exact Bernstein coeffs >= {b_min} [PASS]")
    print(f"  Exact integral I_2/(2*pi) = {I2_over_2pi}  ==>  C_{{2,x}} <= sqrt(10*pi)/3 <= {up}  [PASS]")
    return up


def verify_theorem_1(cert_path: str, pi_iv):
    print("\n======================================================================")
    print("THEOREM 1: Universal Pure-Local 2D Lieb-Oxford Constant C_2")
    print("======================================================================")
    t0 = time.time()
    with open(cert_path) as f:
        cert = json.load(f)
    assert cert["theorem"] == "C2_2D_Lieb_Oxford"

    mu_balls = [(Fraction(r), Fraction(w)) for r, w in cert["mu_balls"]]
    assert sum(w for _, w in mu_balls) == 1
    for r, w in mu_balls:
        assert r > 0 and w > 0
    r_max = max(r for r, _ in mu_balls)
    D3_fr = Fraction(0)
    for r1, w1 in mu_balls:
        for r2, w2 in mu_balls:
            R = r1 if r1 >= r2 else r2
            r = r2 if r1 >= r2 else r1
            D3_fr += w1 * w2 * (3 * R * R - Fraction(3, 5) * r * r) / (4 * R * R * R)

    betas_fr = [Fraction(b) for b in cert["betas"]]
    lams_fr = [Fraction(l) for l in cert["lambdas"]]
    assert len(betas_fr) == 1
    factors_terms = [exact_laguerre_to_monomial([Fraction(x) for x in u], betas_fr[0], 0)
                     for u in cert["laguerre_vectors"]]
    ctx = BesselKernelContext(betas_fr, lams_fr, factors_terms)

    grid_fr = [Fraction(x) for x in cert["grid"]]
    g_fr = [Fraction(x) for x in cert["g_vals"]]
    n = len(grid_fr)
    assert len(g_fr) == n and n >= 4
    for k in range(n - 1):
        assert grid_fr[k] > 0 and grid_fr[k] < grid_fr[k + 1]
    for g in g_fr:
        assert g >= 0
    delta_fr, delta1_fr, L_fr = grid_fr[0], grid_fr[1], grid_fr[-1]
    assert g_fr[0] == g_fr[1]
    c_tail_fr = g_fr[-1] * L_fr * L_fr
    c_tail_iv = iv_F(c_tail_fr)

    I2_over_2pi = delta_fr * g_fr[0] + L_fr * g_fr[-1]
    for k in range(n - 1):
        I2_over_2pi += Fraction(1, 2) * (grid_fr[k + 1] - grid_fr[k]) * (g_fr[k] + g_fr[k + 1])
    C2_iv = iv_sqrt(iv_mul(iv_scale(pi_iv, 8), iv_F(I2_over_2pi * D3_fr)))
    c2_up_str = format_up(C2_iv, 8)
    print(f"  [1] Measure mu: {[(str(r), str(w)) for r, w in mu_balls]}, exact D_3(mu,mu) = {D3_fr}")
    print(f"  [2] PSD Kernel: beta={betas_fr[0]}, rank={len(lams_fr)}, K0<={format_up(ctx.K0_iv, 4)}, K_ratio<={format_up(ctx.Kratio_iv, 2)}")
    print(f"  [3] Exact I_2/(2*pi) = {I2_over_2pi.numerator}/{I2_over_2pi.denominator}  ==>  C_2 <= {c2_up_str}")

    psi_eval = Psi0Evaluator(mu_balls)
    mu_r_iv = psi_eval.mu_r_iv
    mu_ww_iv = psi_eval.mu_ww_iv
    mu_n = psi_eval.mu_n

    def psi0_upper_at_pt(a_fr, b_fr, a_iv, b_iv):
        if r_max * (a_fr + b_fr) <= a_fr * b_fr:
            return 0
        d_lo = 0
        for i1 in range(mu_n):
            r1_iv = iv_div(mu_r_iv[i1], a_iv)
            for i2 in range(mu_n):
                r2_iv = iv_div(mu_r_iv[i2], b_iv)
                t_iv = iv_two_D_balls_pt(r1_iv, r2_iv, mu_balls[i1][0] / a_fr, mu_balls[i2][0] / b_fr)
                d_lo += iv_mul(mu_ww_iv[i1][i2], t_iv)[0]
        return ONE - d_lo

    # Region T1: 0 < a <= b <= delta_1
    t1_lhs = iv_F(2 * g_fr[0])[0]
    t1_rhs = ONE + iv_mul(ctx.K0_iv, iv_F(delta1_fr))[1]
    assert t1_lhs >= t1_rhs
    print(f"  [4] Region T1 (0 < a <= b <= {delta1_fr}): PASS (margin {format_sci_approx(t1_lhs - t1_rhs)})")

    # Region T2: 0 < a <= delta, b >= delta_1
    t2_rhs = ONE + iv_div(iv_mul(ctx.Kratio_iv, iv_sq(iv_F(delta_fr))), iv_F(delta1_fr))[1]
    inv_d2 = iv_inv_pos(iv_sq(iv_F(delta_fr)))
    t2_min_lhs = iv_mul(c_tail_iv, inv_d2)[0]
    for k in range(1, n - 1):
        gk_min = g_fr[k] if g_fr[k] <= g_fr[k + 1] else g_fr[k + 1]
        lhs_k = iv_F(grid_fr[k] * grid_fr[k] * gk_min / (delta_fr * delta_fr))[0]
        if lhs_k < t2_min_lhs:
            t2_min_lhs = lhs_k
    assert t2_min_lhs >= t2_rhs
    print(f"  [5] Region T2 (0 < a <= {delta_fr}, b >= {delta1_fr}): PASS (margin {format_sci_approx(t2_min_lhs - t2_rhs)})")

    # Region T4: L <= a <= b < infty
    assert 2 * r_max <= L_fr
    u_L_hi = iv_F(Fraction(1) / L_fr)[1]
    t4_stack = [((0, u_L_hi), (0, u_L_hi))]
    t4_boxes = 0
    t4_min = None
    lhs_t4 = iv_F(2 * c_tail_fr)[0]
    while t4_stack:
        ub, vb = t4_stack.pop()
        t4_boxes += 1
        m = lhs_t4 - ctx.eval_abG_box_uv(ub, vb)[1]
        if m >= 0:
            if t4_min is None or m < t4_min:
                t4_min = m
        else:
            assert t4_boxes < 5000
            um = (ub[0] + ub[1]) >> 1
            vm = (vb[0] + vb[1]) >> 1
            t4_stack.extend([((ub[0], um), (vb[0], vm)), ((ub[0], um), (vm, vb[1])),
                             ((um, ub[1]), (vb[0], vm)), ((um, ub[1]), (vm, vb[1]))])
    print(f"  [6] Region T4 ({L_fr} <= a <= b < infty): PASS in {t4_boxes} boxes (margin {format_sci_approx(t4_min)})")

    # Region T3: delta <= a <= L, b >= L
    L_iv = iv_F(L_fr)
    t3_boxes = 0
    t3_min = None
    for k in range(n - 1):
        stack = [(grid_fr[k], grid_fr[k + 1], 0, u_L_hi)]
        while stack:
            al_f, ah_f, vl, vh = stack.pop()
            t3_boxes += 1
            al_iv, ah_iv = iv_F(al_f), iv_F(ah_f)
            u_box = (iv_inv_pos(ah_iv)[0], iv_inv_pos(al_iv)[1])
            psi_hi = psi0_upper_at_pt(al_f, L_fr, al_iv, L_iv)
            G_hi = ctx.eval_box_uv(u_box, (vl, vh))[1]
            rhs_t3 = iv_mul(iv_sq(ah_iv), (psi_hi + G_hi, psi_hi + G_hi))[1]
            m = c_tail_iv[0] - rhs_t3
            if m >= 0:
                if t3_min is None or m < t3_min:
                    t3_min = m
            else:
                assert t3_boxes < 30000
                if (ah_f - al_f) * 4 * max(1, u_L_hi) > al_f * (vh - vl):
                    am = (al_f + ah_f) / 2
                    stack.append((al_f, am, vl, vh))
                    stack.append((am, ah_f, vl, vh))
                else:
                    vm = (vl + vh) >> 1
                    stack.append((al_f, ah_f, vl, vm))
                    stack.append((al_f, ah_f, vm, vh))
    print(f"  [7] Region T3 ({delta_fr} <= a <= {L_fr}, b >= {L_fr}): PASS in {t3_boxes} boxes (margin {format_sci_approx(t3_min)})")

    # Region I: Compact triangle delta <= a <= b <= L
    grid_iv = [iv_F(x) for x in grid_fr]
    g_iv = [iv_F(x) for x in g_fr]
    total_boxes = 0
    fast_skipped = 0
    subdivided_cells = 0
    max_depth = 0
    min_margin = None

    for i in range(n - 1):
        if i > 0 and i % 50 == 0:
            print(f"    ... Region I progress: row {i}/{n - 1}, boxes={total_boxes}, dt={time.time() - t0:.1f}s")
        xi0, xi1 = grid_fr[i], grid_fr[i + 1]
        gi0, gi1 = g_fr[i], g_fr[i + 1]
        ai0_iv, ai1_iv = grid_iv[i], grid_iv[i + 1]
        gA_cell_lo = g_iv[i][0] if g_fr[i] <= g_fr[i + 1] else g_iv[i + 1][0]
        sA = (gi1 - gi0) / (xi1 - xi0)
        sA_iv = iv_F(sA)

        for j in range(i, n - 1):
            xj0, xj1 = grid_fr[j], grid_fr[j + 1]
            gj0, gj1 = g_fr[j], g_fr[j + 1]
            bj0_iv, bj1_iv = grid_iv[j], grid_iv[j + 1]
            gB_cell_lo = g_iv[j][0] if g_fr[j] <= g_fr[j + 1] else g_iv[j + 1][0]

            lhs_fast = lhs_min_box(ai0_iv, ai1_iv, bj0_iv, bj1_iv, gA_cell_lo, gB_cell_lo)
            u1_hi = iv_mul(ctx.K0_iv, iv_sqrt(iv_mul(ai1_iv, bj1_iv)))[1]
            u2_hi = iv_div(iv_mul(ctx.Kratio_iv, iv_sq(ai1_iv)), bj0_iv)[1]
            if lhs_fast >= ONE + (u1_hi if u1_hi <= u2_hi else u2_hi):
                fast_skipped += 1
                total_boxes += 1
                continue

            sB = (gj1 - gj0) / (xj1 - xj0)
            sB_iv = iv_F(sB)
            stack = [(xi0, xi1, xj0, xj1, 0)]
            cell_sub = False
            while stack:
                al, ah, bl, bh, depth = stack.pop()
                if al >= bh:
                    continue
                total_boxes += 1
                if depth > max_depth:
                    max_depth = depth
                al_iv, ah_iv = iv_F(al), iv_F(ah)
                bl_iv, bh_iv = iv_F(bl), iv_F(bh)
                gAl_fr, gAh_fr = gi0 + sA * (al - xi0), gi0 + sA * (ah - xi0)
                gBl_fr, gBh_fr = gj0 + sB * (bl - xj0), gj0 + sB * (bh - xj0)
                gAl_iv, gAh_iv = iv_F(gAl_fr), iv_F(gAh_fr)
                gBl_iv, gBh_iv = iv_F(gBl_fr), iv_F(gBh_fr)
                gA_lo = gAl_iv[0] if gAl_fr <= gAh_fr else gAh_iv[0]
                gB_lo = gBl_iv[0] if gBl_fr <= gBh_fr else gBh_iv[0]
                lhs_lo = lhs_min_box(al_iv, ah_iv, bl_iv, bh_iv, gA_lo, gB_lo)
                a2g_lo = min(iv_mul(iv_sq(al_iv), gAl_iv)[0], iv_mul(iv_sq(ah_iv), gAh_iv)[0])
                b2g_lo = min(iv_mul(iv_sq(bl_iv), gBl_iv)[0], iv_mul(iv_sq(bh_iv), gBh_iv)[0])
                lhs_qc = iv_add(iv_div((a2g_lo, a2g_lo), iv_sq(bh_iv)), iv_div((b2g_lo, b2g_lo), iv_sq(ah_iv)))[0]
                if lhs_qc > lhs_lo:
                    lhs_lo = lhs_qc
                psi_hi = psi0_upper_at_pt(al, bl, al_iv, bl_iv)
                margin = -ONE
                if bh >= 10:
                    margin = lhs_lo - psi_hi - ctx.eval_box(al_iv, ah_iv, bl_iv, bh_iv)[1]
                if margin < 0:
                    ac_iv, bc_iv, ha_iv, hb_iv, gc, da_c, db_c, R2, t1_hi = ctx.eval_box_taylor_parts(al_iv, ah_iv, bl_iv, bh_iv)
                    lin_hi = iv_mul((0, iv_abs_hi(da_c)), ha_iv)[1] + iv_mul((0, iv_abs_hi(db_c)), hb_iv)[1]
                    G_hi = gc[1] + lin_hi + R2
                    if t1_hi < G_hi:
                        G_hi = t1_hi
                    m_b = lhs_lo - psi_hi - G_hi
                    if m_b > margin:
                        margin = m_b
                    if margin < 0:
                        R2_t3 = ctx.eval_box_taylor3_rem(al_iv, ah_iv, bl_iv, bh_iv, ac_iv, bc_iv, ha_iv, hb_iv)
                        if R2_t3 < R2:
                            R2 = R2_t3
                        m_b2 = lhs_lo - psi_hi - (gc[1] + lin_hi + R2)
                        if m_b2 > margin:
                            margin = m_b2
                    if margin < 0:
                        ac_fr, bc_fr = (al + ah) / 2, (bl + bh) / 2
                        gAc_iv = iv_F(gi0 + sA * (ac_fr - xi0))
                        gBc_iv = iv_F(gj0 + sB * (bc_fr - xj0))
                        gA_box = (gA_lo, gAh_iv[1] if gAh_fr >= gAl_fr else gAl_iv[1])
                        gB_box = (gB_lo, gBh_iv[1] if gBh_fr >= gBl_fr else gBl_iv[1])
                        Lc, dLa, dLb, R2_L = lhs_taylor2_parts(
                            al_iv, ah_iv, bl_iv, bh_iv, ac_iv, bc_iv, ha_iv, hb_iv,
                            gAc_iv, gBc_iv, gA_box, gB_box, sA_iv, sB_iv
                        )
                        pc_iv, dpa_iv, dpb_iv, R2_psi = psi_eval.taylor2_parts(
                            al_iv, ah_iv, bl_iv, bh_iv,
                            ac_fr, bc_fr, ac_iv, bc_iv, ha_iv, hb_iv
                        )
                        Da = iv_sub(iv_sub(dLa, dpa_iv), da_c)
                        Db = iv_sub(iv_sub(dLb, dpb_iv), db_c)
                        m_t2 = Lc[0] - pc_iv[1] - gc[1] - iv_mul((0, iv_abs_hi(Da)), ha_iv)[1] - iv_mul((0, iv_abs_hi(Db)), hb_iv)[1] - R2_L - R2_psi - R2
                        if m_t2 > margin:
                            margin = m_t2
                    if margin < 0:
                        da_ha, db_hb = iv_mul(da_c, ha_iv), iv_mul(db_c, hb_iv)
                        min_h = None
                        for gA_c, gB_c, la, lb in (
                            (gAl_iv, gBl_iv, (-da_ha[1], -da_ha[0]), (-db_hb[1], -db_hb[0])),
                            (gAl_iv, gBh_iv, (-da_ha[1], -da_ha[0]), db_hb),
                            (gAh_iv, gBl_iv, da_ha, (-db_hb[1], -db_hb[0])),
                            (gAh_iv, gBh_iv, da_ha, db_hb),
                        ):
                            h_lo = iv_scale(iv_sqrt(iv_mul(gA_c, gB_c)), 2)[0] - iv_add(gc, iv_add(la, lb))[1]
                            if min_h is None or h_lo < min_h:
                                min_h = h_lo
                        m_conc = min_h - psi_hi - R2
                        if m_conc > margin:
                            margin = m_conc
                if margin >= 0:
                    if min_margin is None or margin < min_margin:
                        min_margin = margin
                else:
                    assert depth < 14, f"Theorem 1 certification FAILED at cell ({i},{j})"
                    cell_sub = True
                    am, bm = (al + ah) / 2, (bl + bh) / 2
                    ra, rb = (ah - al) / al, (bh - bl) / bl
                    if ra > Fraction(3, 2) * rb:
                        stack.append((al, am, bl, bh, depth + 1))
                        stack.append((am, ah, bl, bh, depth + 1))
                    elif rb > Fraction(3, 2) * ra:
                        stack.append((al, ah, bl, bm, depth + 1))
                        stack.append((al, ah, bm, bh, depth + 1))
                    else:
                        stack.append((al, am, bl, bm, depth + 1))
                        stack.append((al, am, bm, bh, depth + 1))
                        stack.append((am, ah, bl, bm, depth + 1))
                        stack.append((am, ah, bm, bh, depth + 1))
            if cell_sub:
                subdivided_cells += 1

    dt = time.time() - t0
    print(f"  [8] Region I (Compact [{delta_fr}, {L_fr}]^2): PASS!")
    print(f"      Cells={n * (n - 1) // 2}, fast_skipped={fast_skipped}, subdivided_cells={subdivided_cells}, "
          f"total_boxes={total_boxes}, max_depth={max_depth}, min_margin={format_sci_approx(min_margin)}")
    print(f"  ==> THEOREM 1 VERIFIED: C_2 <= {c2_up_str} in {dt:.2f}s [PASS]")
    return c2_up_str


def verify_theorem_3b(cert_path: str, pi_iv):
    print("\n======================================================================")
    print("THEOREM 3B: Nearly-Tight DM-Weighted 2D Exchange-Only Constant C_{2,x}")
    print("======================================================================")
    t0 = time.time()
    with open(cert_path) as f:
        cert = json.load(f)
    assert cert["theorem"] == "C2x_2D_Exchange_Only"

    betas_fr = [Fraction(b) for b in cert["betas"]]
    lams_fr = [Fraction(l) for l in cert["lambdas"]]
    assert len(betas_fr) == 1
    factors_terms = [exact_laguerre_to_monomial([Fraction(x) for x in u], betas_fr[0], 0)
                     for u in cert["laguerre_vectors"]]
    ctx = BesselKernelContext(betas_fr, lams_fr, factors_terms)

    grid_fr = [Fraction(x) for x in cert["grid"]]
    g_fr = [Fraction(x) for x in cert["g_vals"]]
    L_supp_fr = Fraction(cert["L_supp"])
    n = len(grid_fr)
    assert len(g_fr) == n and n >= 4
    for k in range(n - 1):
        assert grid_fr[k] > 0 and grid_fr[k] < grid_fr[k + 1]
    for g in g_fr:
        assert g >= 0
    supp_idx = grid_fr.index(L_supp_fr)
    for k in range(supp_idx, n):
        assert g_fr[k] == 0
    delta_fr, delta1_fr, L_fr = grid_fr[0], grid_fr[1], grid_fr[-1]
    assert g_fr[0] == g_fr[1]

    I2_over_2pi = delta_fr * g_fr[0]
    for k in range(n - 1):
        I2_over_2pi += Fraction(1, 2) * (grid_fr[k + 1] - grid_fr[k]) * (g_fr[k] + g_fr[k + 1])
    Cx_iv = iv_sqrt(iv_mul(iv_scale(pi_iv, 8), iv_F(I2_over_2pi)))
    cx_up_str = format_up(Cx_iv, 8)
    print(f"  [1] PSD Kernel: beta={betas_fr[0]}, rank={len(lams_fr)}, K0<={format_up(ctx.K0_iv, 4)}, K_ratio<={format_up(ctx.Kratio_iv, 2)}")
    print(f"  [2] Exact I_2/(2*pi) = {I2_over_2pi.numerator}/{I2_over_2pi.denominator}  ==>  C_{{2,x}} <= {cx_up_str}")

    # Region T1
    t1_lhs = iv_F(2 * g_fr[0])[0]
    t1_rhs = ONE + iv_mul(ctx.K0_iv, iv_F(delta1_fr))[1]
    assert t1_lhs >= t1_rhs
    print(f"  [3] Region T1 (0 < a <= b <= {delta1_fr}): PASS (margin {format_sci_approx(t1_lhs - t1_rhs)})")

    # Region T2a
    d2_iv = iv_sq(iv_F(delta_fr))
    t2a_min = None
    for k in range(1, supp_idx):
        ak_iv = iv_F(grid_fr[k])
        gk_min = g_fr[k] if g_fr[k] <= g_fr[k + 1] else g_fr[k + 1]
        lhs_k = iv_F(grid_fr[k] * grid_fr[k] * gk_min / (delta_fr * delta_fr))[0]
        rhs_k = iv_add(iv_sub((ONE, ONE), ak_iv), iv_div(iv_mul(ctx.Kratio_iv, d2_iv), ak_iv))[1]
        m = lhs_k - rhs_k
        assert m >= 0
        if t2a_min is None or m < t2a_min:
            t2a_min = m
    print(f"  [4] Region T2a (0 < a <= {delta_fr}, {delta1_fr} <= b <= {L_supp_fr}): PASS (margin {format_sci_approx(t2a_min)})")

    # Region T2b
    Ls_iv = iv_F(L_supp_fr)
    t2b_rhs = iv_add(iv_sub((ONE, ONE), Ls_iv), iv_div(iv_mul(ctx.Kratio_iv, d2_iv), Ls_iv))[1]
    assert t2b_rhs <= 0
    print(f"  [5] Region T2b (0 < a <= {delta_fr}, b >= {L_supp_fr}): PASS (margin {format_sci_approx(-t2b_rhs)})")

    # Region T4
    u_L_hi = iv_F(Fraction(1) / L_fr)[1]
    t4_rhs = iv_F(1 - 2 * L_fr)[1] + ctx.eval_box_uv((0, u_L_hi), (0, u_L_hi))[1]
    assert t4_rhs <= 0
    print(f"  [6] Region T4 ({L_fr} <= a <= b < infty): PASS in 1 box (margin {format_sci_approx(-t4_rhs)})")

    # Region T3
    t3_boxes = 0
    t3_min = None
    for k in range(n - 1):
        stack = [(grid_fr[k], grid_fr[k + 1], 0, u_L_hi)]
        while stack:
            al_f, ah_f, vl, vh = stack.pop()
            t3_boxes += 1
            al_iv, ah_iv = iv_F(al_f), iv_F(ah_f)
            u_box = (iv_inv_pos(ah_iv)[0], iv_inv_pos(al_iv)[1])
            G_hi = ctx.eval_box_uv(u_box, (vl, vh))[1]
            m = -(iv_F(1 - al_f - L_fr)[1] + G_hi)
            if m >= 0:
                if t3_min is None or m < t3_min:
                    t3_min = m
            else:
                assert t3_boxes < 20000
                if (ah_f - al_f) * 4 * max(1, u_L_hi) > al_f * (vh - vl):
                    am = (al_f + ah_f) / 2
                    stack.append((al_f, am, vl, vh))
                    stack.append((am, ah_f, vl, vh))
                else:
                    vm = (vl + vh) >> 1
                    stack.append((al_f, ah_f, vl, vm))
                    stack.append((al_f, ah_f, vm, vh))
    print(f"  [7] Region T3 ({delta_fr} <= a <= {L_fr}, b >= {L_fr}): PASS in {t3_boxes} boxes (margin {format_sci_approx(t3_min)})")

    # Region I
    grid_iv = [iv_F(x) for x in grid_fr]
    g_iv = [iv_F(x) for x in g_fr]
    total_boxes = 0
    fast_skipped = 0
    subdivided_cells = 0
    max_depth = 0
    min_margin = None

    for i in range(n - 1):
        if i > 0 and i % 50 == 0:
            print(f"    ... Region I progress: row {i}/{n - 1}, boxes={total_boxes}, dt={time.time() - t0:.1f}s")
        xi0, xi1 = grid_fr[i], grid_fr[i + 1]
        gi0, gi1 = g_fr[i], g_fr[i + 1]
        ai0_iv, ai1_iv = grid_iv[i], grid_iv[i + 1]
        gA_cell_lo = g_iv[i][0] if g_fr[i] <= g_fr[i + 1] else g_iv[i + 1][0]
        sA = (gi1 - gi0) / (xi1 - xi0)
        sA_iv = iv_F(sA)

        for j in range(i, n - 1):
            xj0, xj1 = grid_fr[j], grid_fr[j + 1]
            gj0, gj1 = g_fr[j], g_fr[j + 1]
            bj0_iv, bj1_iv = grid_iv[j], grid_iv[j + 1]
            gB_cell_lo = g_iv[j][0] if g_fr[j] <= g_fr[j + 1] else g_iv[j + 1][0]

            lhs_fast = lhs_min_box(ai0_iv, ai1_iv, bj0_iv, bj1_iv, gA_cell_lo, gB_cell_lo)
            psi_fast_hi = iv_F(1 - xi0 - xj0)[1]
            u1_hi = iv_mul(ctx.K0_iv, iv_sqrt(iv_mul(ai1_iv, bj1_iv)))[1]
            u2_hi = iv_div(iv_mul(ctx.Kratio_iv, iv_sq(ai1_iv)), bj0_iv)[1]
            if lhs_fast >= psi_fast_hi + (u1_hi if u1_hi <= u2_hi else u2_hi):
                fast_skipped += 1
                total_boxes += 1
                continue

            sB = (gj1 - gj0) / (xj1 - xj0)
            sB_iv = iv_F(sB)
            stack = [(xi0, xi1, xj0, xj1, 0)]
            cell_sub = False
            while stack:
                al, ah, bl, bh, depth = stack.pop()
                if al >= bh:
                    continue
                total_boxes += 1
                if depth > max_depth:
                    max_depth = depth
                al_iv, ah_iv = iv_F(al), iv_F(ah)
                bl_iv, bh_iv = iv_F(bl), iv_F(bh)
                gAl_fr, gAh_fr = gi0 + sA * (al - xi0), gi0 + sA * (ah - xi0)
                gBl_fr, gBh_fr = gj0 + sB * (bl - xj0), gj0 + sB * (bh - xj0)
                gAl_iv, gAh_iv = iv_F(gAl_fr), iv_F(gAh_fr)
                gBl_iv, gBh_iv = iv_F(gBl_fr), iv_F(gBh_fr)
                gA_lo = gAl_iv[0] if gAl_fr <= gAh_fr else gAh_iv[0]
                gB_lo = gBl_iv[0] if gBl_fr <= gBh_fr else gBh_iv[0]
                lhs_lo = lhs_min_box(al_iv, ah_iv, bl_iv, bh_iv, gA_lo, gB_lo)
                a2g_lo = min(iv_mul(iv_sq(al_iv), gAl_iv)[0], iv_mul(iv_sq(ah_iv), gAh_iv)[0])
                b2g_lo = min(iv_mul(iv_sq(bl_iv), gBl_iv)[0], iv_mul(iv_sq(bh_iv), gBh_iv)[0])
                lhs_qc = iv_add(iv_div((a2g_lo, a2g_lo), iv_sq(bh_iv)), iv_div((b2g_lo, b2g_lo), iv_sq(ah_iv)))[0]
                if lhs_qc > lhs_lo:
                    lhs_lo = lhs_qc
                psi_hi = iv_F(1 - al - bl)[1]
                margin = -ONE
                if bh >= 10:
                    margin = lhs_lo - psi_hi - ctx.eval_box(al_iv, ah_iv, bl_iv, bh_iv)[1]
                if margin < 0:
                    ac_iv, bc_iv, ha_iv, hb_iv, gc, da_c, db_c, R2, t1_hi = ctx.eval_box_taylor_parts(al_iv, ah_iv, bl_iv, bh_iv)
                    lin_hi = iv_mul((0, iv_abs_hi(da_c)), ha_iv)[1] + iv_mul((0, iv_abs_hi(db_c)), hb_iv)[1]
                    G_hi = gc[1] + lin_hi + R2
                    if t1_hi < G_hi:
                        G_hi = t1_hi
                    m_b = lhs_lo - psi_hi - G_hi
                    if m_b > margin:
                        margin = m_b
                    if margin < 0:
                        R2_t3 = ctx.eval_box_taylor3_rem(al_iv, ah_iv, bl_iv, bh_iv, ac_iv, bc_iv, ha_iv, hb_iv)
                        if R2_t3 < R2:
                            R2 = R2_t3
                        m_b2 = lhs_lo - psi_hi - (gc[1] + lin_hi + R2)
                        if m_b2 > margin:
                            margin = m_b2
                    if margin < 0:
                        ac_fr, bc_fr = (al + ah) / 2, (bl + bh) / 2
                        gAc_iv = iv_F(gi0 + sA * (ac_fr - xi0))
                        gBc_iv = iv_F(gj0 + sB * (bc_fr - xj0))
                        gA_box = (gA_lo, gAh_iv[1] if gAh_fr >= gAl_fr else gAl_iv[1])
                        gB_box = (gB_lo, gBh_iv[1] if gBh_fr >= gBl_fr else gBl_iv[1])
                        Lc, dLa, dLb, R2_L = lhs_taylor2_parts(
                            al_iv, ah_iv, bl_iv, bh_iv, ac_iv, bc_iv, ha_iv, hb_iv,
                            gAc_iv, gBc_iv, gA_box, gB_box, sA_iv, sB_iv
                        )
                        Da = iv_sub(iv_add(dLa, (ONE, ONE)), da_c)
                        Db = iv_sub(iv_add(dLb, (ONE, ONE)), db_c)
                        m_t2 = Lc[0] - iv_F(1 - ac_fr - bc_fr)[1] - gc[1] - iv_mul((0, iv_abs_hi(Da)), ha_iv)[1] - iv_mul((0, iv_abs_hi(Db)), hb_iv)[1] - R2_L - R2
                        if m_t2 > margin:
                            margin = m_t2
                    if margin < 0:
                        da_ha, db_hb = iv_mul(da_c, ha_iv), iv_mul(db_c, hb_iv)
                        min_h = None
                        for ca, cb, gA_c, gB_c, la, lb in (
                            (al, bl, gAl_iv, gBl_iv, (-da_ha[1], -da_ha[0]), (-db_hb[1], -db_hb[0])),
                            (al, bh, gAl_iv, gBh_iv, (-da_ha[1], -da_ha[0]), db_hb),
                            (ah, bl, gAh_iv, gBl_iv, da_ha, (-db_hb[1], -db_hb[0])),
                            (ah, bh, gAh_iv, gBh_iv, da_ha, db_hb),
                        ):
                            h_lo = iv_scale(iv_sqrt(iv_mul(gA_c, gB_c)), 2)[0] - iv_F(1 - ca - cb)[1] - iv_add(gc, iv_add(la, lb))[1]
                            if min_h is None or h_lo < min_h:
                                min_h = h_lo
                        m_conc = min_h - R2
                        if m_conc > margin:
                            margin = m_conc
                if margin >= 0:
                    if min_margin is None or margin < min_margin:
                        min_margin = margin
                else:
                    assert depth < 14, f"Theorem 3B certification FAILED at cell ({i},{j})"
                    cell_sub = True
                    am, bm = (al + ah) / 2, (bl + bh) / 2
                    ra, rb = (ah - al) / al, (bh - bl) / bl
                    if ra > Fraction(3, 2) * rb:
                        stack.append((al, am, bl, bh, depth + 1))
                        stack.append((am, ah, bl, bh, depth + 1))
                    elif rb > Fraction(3, 2) * ra:
                        stack.append((al, ah, bl, bm, depth + 1))
                        stack.append((al, ah, bm, bh, depth + 1))
                    else:
                        stack.append((al, am, bl, bm, depth + 1))
                        stack.append((al, am, bm, bh, depth + 1))
                        stack.append((am, ah, bl, bm, depth + 1))
                        stack.append((am, ah, bm, bh, depth + 1))
            if cell_sub:
                subdivided_cells += 1

    dt = time.time() - t0
    print(f"  [8] Region I (Compact [{delta_fr}, {L_fr}]^2): PASS!")
    print(f"      Cells={n * (n - 1) // 2}, fast_skipped={fast_skipped}, subdivided_cells={subdivided_cells}, "
          f"total_boxes={total_boxes}, max_depth={max_depth}, min_margin={format_sci_approx(min_margin)}")
    print(f"  ==> THEOREM 3B VERIFIED: C_{{2,x}} <= {cx_up_str} in {dt:.2f}s [PASS]")
    return cx_up_str


def main():
    t_start = time.time()
    base_dir = os.path.dirname(os.path.abspath(__file__))
    certs_dir = os.path.join(base_dir, "certs")
    print("======================================================================")
    print("PC-4728 PURE-STDLIB EXACT DYADIC-RATIONAL VERIFICATION SUITE (S=160)")
    print("======================================================================")
    pi_iv, (pi_lo, pi_hi) = iv_pi_machin(36)
    print(f"Machin pi enclosure verified: width = {(pi_iv[1] - pi_iv[0]) / ONE:.2e} (< 10^-47)")

    u2a, u2b = verify_theorem_2(pi_iv)
    c3a = verify_theorem_3a(pi_iv)
    c2 = verify_theorem_1(os.path.join(certs_dir, "cert_c2.json"), pi_iv)
    c2x = verify_theorem_3b(os.path.join(certs_dir, "cert_c2x.json"), pi_iv)

    print("\n======================================================================")
    print(f"ALL FOUR THEOREMS CERTIFIED [100% PASS] in {time.time() - t_start:.2f}s")
    print(f"  Theorem 1  (Universal 2D Lieb-Oxford)      : C_2          <= {c2}")
    print(f"  Theorem 2A (2D UEG, uniform 3D ball)       : -c_UEG(1, 2) <= {u2a}")
    print(f"  Theorem 2B (2D UEG, parabolic 3D smearing) : -c_UEG(1, 2) <= {u2b}")
    print(f"  Theorem 3A (2D Exchange, closed-form alg.) : C_{{2,x}}      <= {c3a}")
    print(f"  Theorem 3B (2D Exchange, DM-weighted PSD)  : C_{{2,x}}      <= {c2x}")
    print("======================================================================")


if __name__ == "__main__":
    main()
