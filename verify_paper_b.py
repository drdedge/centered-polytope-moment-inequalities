#!/usr/bin/env python3
"""Pure-Python 3.12 stdlib exact rational verification suite for Paper B.

Author: David S. Edgeley, Independent Researcher (d.s.edgeley@gmail.com, ORCID: 0009-0005-9120-0802)

Zero external dependencies (uses ONLY Python 3.12 standard library: fractions, functools,
itertools, hashlib, json, math, pathlib, sys, time — ZERO numpy/scipy/solver imports).

Verifies:
  Part 1: Exact rational polynomial, Mobius-chart, SOS, all-n series, 2D
          convex-envelope certificates, and Theorem 2.1 exact parameter optima
          brackets (mu <= 10/27, A1 <= 52/25, A4a <= 193/125).
  Part 2: Exact rational T8 witnesses:
            - (V=24, F=23) layered triangular witness (witness_t8_24_23.json)
              with exact Fraction exhaustive cross-product evaluation
              (T8_unc = T8_cross = 4.4302876006637466... <= 9)
            - (V=19, F=34) irregular triangulated control (witness_t8_19_34.json,
              T8_unc = 4.2773241242500035... <= 9)
  Part 3: Exact dual bounds AND primal vertex-cone bounds (sharp V3 lower
          constant 1/5, exact entrywise apex-re-coning matrix identity with
          zero residual on tetrahedra, V1, V2, V2z<=9, V4, P6/V7>=9/64) across
          12 exact rational 3D control polytopes and both T8 witnesses.
  Part 4: Exact optimality sequence (n = 4, 8, 16, 32) proving sharpness of
          Sigma_P <= (3/5) M^{(V)} and v_h v_h^T <= 9 M^{(V)}, backed by full
          3D convex hull integration for n = 4 and n = 8.

Run from repository root:
    OPENBLAS_NUM_THREADS=1 python3 -IBS verify_paper_b.py
"""
from __future__ import annotations

from fractions import Fraction as F
from functools import cmp_to_key
from itertools import combinations, product
import hashlib
import json
import math
from pathlib import Path
import sys
import time

if not __debug__:
    raise RuntimeError("Run without -O so all assertions execute.")

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

HERE = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# Pure-Stdlib Exact Rational Vector, Polynomial & Bareiss PSD Helpers
# ---------------------------------------------------------------------------
def dot(a: tuple[F, F, F], b: tuple[F, F, F]) -> F:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def sub(a: tuple[F, F, F], b: tuple[F, F, F]) -> tuple[F, F, F]:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def cross(a: tuple[F, F, F], b: tuple[F, F, F]) -> tuple[F, F, F]:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def det3(a: tuple[F, F, F], b: tuple[F, F, F], c: tuple[F, F, F]) -> F:
    return dot(a, cross(b, c))


def mean_pts(pts) -> tuple[F, F, F]:
    k = F(len(pts))
    return (
        sum((p[0] for p in pts), F(0)) / k,
        sum((p[1] for p in pts), F(0)) / k,
        sum((p[2] for p in pts), F(0)) / k,
    )


def scale_pt(v: tuple[F, F, F], s: F) -> tuple[F, F, F]:
    return (v[0] * s, v[1] * s, v[2] * s)


def poly_mul(p: list[F], q: list[F]) -> list[F]:
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def poly_add(p: list[F], q: list[F]) -> list[F]:
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else F(0)) + (q[i] if i < len(q) else F(0)) for i in range(n)]


def poly_scale(p: list[F], s: F) -> list[F]:
    return [x * s for x in p]


def poly_sub(p: list[F], q: list[F]) -> list[F]:
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else F(0)) - (q[i] if i < len(q) else F(0)) for i in range(n)]


def poly_deriv(p: list[F]) -> list[F]:
    return [F(i) * p[i] for i in range(1, len(p))]


def poly_eval(p: list[F], x: F) -> F:
    acc = F(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def mobius_poly_coeffs(coeffs: list[F], a: F, b: F | None) -> list[F]:
    """Ascending coefficients of `(1+t)^deg P((a+b*t)/(1+t))` or `P(a+t)` if `b is None`."""
    deg = len(coeffs) - 1
    out = [F(0)] * (deg + 1)
    if b is None:
        for k, ck in enumerate(coeffs):
            for j in range(k + 1):
                out[j] += ck * math.comb(k, j) * (a ** (k - j))
        return out
    for k, ck in enumerate(coeffs):
        p1 = [math.comb(k, i) * (a ** (k - i)) * (b ** i) for i in range(k + 1)]
        p2 = [F(math.comb(deg - k, j)) for j in range(deg - k + 1)]
        for i, v1 in enumerate(p1):
            for j, v2 in enumerate(p2):
                out[i + j] += ck * v1 * v2
    return out


def exact_bareiss_psd(M: list[list[F]]) -> tuple[bool, float]:
    """100% exact fraction-free Bareiss PSD check with complete diagonal pivoting."""
    n = len(M)
    d_lcm = 1
    for i in range(n):
        row = M[i]
        for j in range(i, n):
            den = row[j].denominator
            if den != 1:
                d_lcm = math.lcm(d_lcm, den)
    A = [[int(M[i][j] * d_lcm) for j in range(n)] for i in range(n)]
    prev = 1
    for k in range(n):
        best_i = k
        best_v = A[k][k]
        for i in range(k, n):
            v = A[i][i]
            if v < 0:
                return False, -1.0
            if v > best_v:
                best_v = v
                best_i = i
        if best_v == 0:
            for i in range(k, n):
                Ai = A[i]
                for j in range(i, n):
                    if Ai[j] != 0:
                        return False, -1.0
            return True, 0.0
        if best_i != k:
            A[k], A[best_i] = A[best_i], A[k]
            for row in A:
                row[k], row[best_i] = row[best_i], row[k]
        piv = A[k][k]
        if k == n - 1:
            break
        Ak = A[k]
        if prev == 1:
            for i in range(k + 1, n):
                Ai = A[i]
                Aki = Ak[i]
                for j in range(i, n):
                    val = piv * Ai[j] - Aki * Ak[j]
                    Ai[j] = A[j][i] = val
        else:
            for i in range(k + 1, n):
                Ai = A[i]
                Aki = Ak[i]
                for j in range(i, n):
                    q, r = divmod(piv * Ai[j] - Aki * Ak[j], prev)
                    assert r == 0, "Non-exact Bareiss division!"
                    Ai[j] = A[j][i] = q
        prev = piv
    return True, 1.0


def solve_3x3(M: list[list[F]], b: tuple[F, F, F]) -> tuple[F, F, F]:
    c0 = (M[0][0], M[1][0], M[2][0])
    c1 = (M[0][1], M[1][1], M[2][1])
    c2 = (M[0][2], M[1][2], M[2][2])
    d = det3(c0, c1, c2)
    assert d != 0, "Singular 3x3 system"
    return (det3(b, c1, c2) / d, det3(c0, b, c2) / d, det3(c0, c1, b) / d)


def quad_form(v: tuple[F, F, F], M: list[list[F]]) -> F:
    return sum((v[i] * M[i][j] * v[j] for i in range(3) for j in range(3)), F(0))


def float_max_gen_eig(M: list[list[F]], S: list[list[F]]) -> float:
    Mf = [[float(x) for x in r] for r in M]
    Sf = [[float(x) for x in r] for r in S]
    det_s = (
        Sf[0][0] * (Sf[1][1] * Sf[2][2] - Sf[1][2] * Sf[2][1])
        - Sf[0][1] * (Sf[1][0] * Sf[2][2] - Sf[1][2] * Sf[2][0])
        + Sf[0][2] * (Sf[1][0] * Sf[2][1] - Sf[1][1] * Sf[2][0])
    )
    inv_s = [[0.0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            r1, r2 = (i + 1) % 3, (i + 2) % 3
            c1, c2 = (j + 1) % 3, (j + 2) % 3
            inv_s[j][i] = (Sf[r1][c1] * Sf[r2][c2] - Sf[r1][c2] * Sf[r2][c1]) / det_s
    Af = [[sum(inv_s[i][k] * Mf[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    tr = Af[0][0] + Af[1][1] + Af[2][2]
    c1 = (
        Af[0][0] * Af[1][1] - Af[0][1] * Af[1][0]
        + Af[0][0] * Af[2][2] - Af[0][2] * Af[2][0]
        + Af[1][1] * Af[2][2] - Af[1][2] * Af[2][1]
    )
    det_a = (
        Af[0][0] * (Af[1][1] * Af[2][2] - Af[1][2] * Af[2][1])
        - Af[0][1] * (Af[1][0] * Af[2][2] - Af[1][2] * Af[2][0])
        + Af[0][2] * (Af[1][0] * Af[2][1] - Af[1][1] * Af[2][0])
    )
    p = c1 - tr * tr / 3.0
    q = -2.0 * (tr ** 3) / 27.0 + c1 * tr / 3.0 - det_a
    if p >= -1e-18:
        return tr / 3.0
    rp = 2.0 * math.sqrt(-p / 3.0)
    ang = math.acos(max(-1.0, min(1.0, (3.0 * q) / (p * rp)))) / 3.0
    return max(tr / 3.0 + rp * math.cos(ang - 2.0 * math.pi * k / 3.0) for k in range(3))


# ---------------------------------------------------------------------------
# Part 1: Exact Rational Algebraic, Mobius, Series & Convex-Envelope Proofs
# ---------------------------------------------------------------------------
def verify_t2_truncated_exponential() -> None:
    """Certify R(exp(t), t) >= 0 by exact Taylor coefficients and a geometric tail."""
    # Row k contains the coefficients in t multiplying x^k in R(x,t).
    rows = [
        (108,),
        (-1080, 0, -108),
        (4779, -288, 500, -192, -54, -32, -12, 0, -1),
        (-12312, 2016, -840, 960, 216, 96, 24),
        (20412, -6048, 588, -1920, -324, -96, -12),
        (-22680, 10080, -280, 1920, 216, 32),
        (17010, -10080, 588, -960, -54),
        (-8424, 6048, -840, 192),
        (2592, -2016, 500),
        (-432, 288, -108),
        (27,),
    ]
    terms = [(k, j, c) for k, row in enumerate(rows) for j, c in enumerate(row) if c]
    # The two polynomials have bidegree at most (10,8). Agreement on this
    # interpolation grid proves the table agrees identically with the formula.
    for x in range(11):
        y = x - 1
        for t in range(9):
            exact = (108*y**8*(y**2 - x*t**2)
                     - x**2*(y-t)**4*(9*y**2 + 2*y*t + t**2)**2)
            assert sum(c*x**k*t**j for k, j, c in terms) == exact

    for n in range(1000):
        coefficient = sum(c*math.perm(n, j)*k**(n-j) for k, j, c in terms if j <= n)
        assert (coefficient == 0) if n < 14 else (coefficient > 0)
    # For n >= 1000 the k=10 term exceeds the sum of all other magnitudes.
    other_mass = sum(abs(c) for k, j, c in terms if k < 10)
    assert other_mass == 138358
    assert 27*10**1000 > other_mass*1000**8*9**1000
    assert 9*1001**8 < 10*1000**8


def verify_part1_analytic_certificates() -> None:
    print("=== PART 1: EXACT RATIONAL 1D / ANALYTIC PAPER B CERTIFICATES ===")

    # 1A. First-Moment Cap (mu_{hk} <= 10/27 <=> W_h(f) <= (10/9) E_P[f])
    lhs_mu = [10 * c for c in poly_mul([F(1), F(1), F(1)], [F(3), F(2), F(1)])]
    rhs_mu = [27 * c for c in [F(1), F(2), F(3), F(0), F(0)]]
    P_mu = [a - b for a, b in zip(lhs_mu, rhs_mu)]
    assert P_mu == [F(3), F(-4), F(-21), F(30), F(10)]
    for a, b in [(F(0), F(1, 3)), (F(1, 3), F(1, 2)), (F(1, 2), None)]:
        cs = mobius_poly_coeffs(P_mu, a, b)
        assert all(c > 0 for c in cs), f"mu 10/27 failed on [{a}, {b}]: {cs}"
    # Also verify exact shifted expansion P_mu(1/2 + t) = 1/8 + 5/2 t + 39 t^2 + 50 t^3 + 10 t^4
    assert mobius_poly_coeffs(P_mu, F(1, 2), None) == [F(1, 8), F(5, 2), F(39), F(50), F(10)]
    print("  [PASS] First-moment cap mu <= 10/27 (3-chart Mobius > 0 on [0, inf) + exact shift at r=1/2)")

    # 1B. A1 Signed-Square Wall (52/25): 4-chart Mobius positivity on [0, inf)
    lhs_a1 = [26 * c for c in poly_mul([F(1), F(1), F(1)], [F(1), F(4), F(10), F(4), F(1)])]
    rhs_a1 = [25 * c for c in poly_mul([F(1), F(2), F(3)], [F(1), F(3), F(6)])] + [F(0), F(0)]
    P_a1 = [a - b for a, b in zip(lhs_a1, rhs_a1)]
    assert P_a1 == [F(1), F(5), F(15), F(-57), F(-60), F(130), F(26)]
    for a, b in [(F(0), F(1, 2)), (F(1, 2), F(3, 4)), (F(3, 4), F(1)), (F(1), None)]:
        cs = mobius_poly_coeffs(P_a1, a, b)
        assert all(c > 0 for c in cs)
    r_a1 = F(581574512410, 10**12)
    phi_a1 = 2 * (3 * r_a1**2 + 2 * r_a1 + 1) * (6 * r_a1**2 + 3 * r_a1 + 1) / (
        (r_a1**2 + r_a1 + 1) * (r_a1**4 + 4 * r_a1**3 + 10 * r_a1**2 + 4 * r_a1 + 1)
    )
    assert F(27, 13) < phi_a1 < F(52, 25)
    print(f"  [PASS] A1 52/25 4-chart exact Mobius > 0 on [0, inf) (Phi(0.5815745)={float(phi_a1):.12f} < 52/25={float(F(52,25)):.2f})")

    # 1C. A4a Nonnegative-Product Wall (193/125): 6-chart Mobius positivity on [0, inf)
    lhs_a4 = [386 * c for c in poly_mul([F(1), F(1), F(1)], [F(6), F(3), F(1)])]
    rhs_a4 = [1875 * c for c in [F(1), F(2), F(3), F(0), F(0)]]
    Q_a4 = [a - b for a, b in zip(lhs_a4, rhs_a4)]
    assert Q_a4 == [F(441), F(-276), F(-1765), F(1544), F(386)]
    for a, b in [(F(0), F(1, 2)), (F(1, 2), F(2, 3)), (F(2, 3), F(7, 10)), (F(7, 10), F(3, 4)), (F(3, 4), F(1)), (F(1), None)]:
        cs = mobius_poly_coeffs(Q_a4, a, b)
        assert all(c > 0 for c in cs)
    r_a4 = F(691413979782, 10**12)
    phi_a4 = 15 * (1 + 2 * r_a4 + 3 * r_a4**2) / (2 * (1 + r_a4 + r_a4**2) * (6 + 3 * r_a4 + r_a4**2))
    assert phi_a4 < F(193, 125)
    print(f"  [PASS] A4a 193/125 6-chart exact Mobius > 0 on [0, inf) (Phi(0.6914140)={float(phi_a4):.12f} < 193/125={float(F(193,125)):.3f})")

    # 1D. A1 signed-square bound 27/13 on the frustum slice r >= 47/80.
    r_s = F(47, 80)
    lhs_c = [27 * c for c in poly_mul([F(1), F(1), F(1)], [F(1), F(4), F(10), F(4), F(1)])]
    rhs_c = [26 * c for c in poly_mul([F(1), F(2), F(3)], [F(1), F(3), F(6)])] + [F(0), F(0)]
    P_27_13 = [a - b for a, b in zip(lhs_c, rhs_c)]
    assert P_27_13 == [F(1), F(5), F(15), F(-60), F(-63), F(135), F(27)]
    sh_27_13 = mobius_poly_coeffs(P_27_13, r_s, None)
    assert all(c > 0 for c in sh_27_13)
    print(f"  [PASS] A1 signed-square 27/13 frustum slice r >= 47/80 P(47/80+t) > 0 (min_coeff={float(min(sh_27_13)):.6f})")

    # 1E. A3, 2*SU - 8*H + X >= 0, and T9 (A3-Env) + 5/5 LP Non-Redundancy
    p1, p2, p3 = [F(1), F(1), F(1)], [F(1), F(2), F(3)], [F(1), F(3), F(6)]
    p1_2 = poly_mul(p1, p1)
    p1_3 = poly_mul(p1_2, p1)
    p2_2 = poly_mul(p2, p2)
    p2_3 = poly_mul(p2_2, p2)
    p12 = poly_mul(p1_2, p2_2)
    SU_num = poly_add(poly_scale(poly_mul(p1_3, p3), F(8)), poly_scale(p12, F(-2)))
    H_num = poly_scale(p2_3, F(3))
    X_num = poly_scale(p12, F(12))

    # A3 = 12*SU - 10*H - 3*X == 6*(r-1)^2 * (1 + 8r + 36r^2 + 72r^3 + 81r^4 + 48r^5 + 6r^6)
    P_a3_main = poly_add(poly_add(poly_scale(SU_num, F(12)), poly_scale(H_num, F(-10))), poly_scale(X_num, F(-3)))
    a3_sos_factor = poly_mul([F(1), F(-2), F(1)], [F(1), F(8), F(36), F(72), F(81), F(48), F(6)])
    assert P_a3_main == poly_scale(a3_sos_factor, F(6))

    # Sharp cone-tangent cut 2*SU - 8*H + X == 24 r^4 (3 + 14r + 24r^2 + 24r^3 + 7r^4) >= 0
    P_2su = poly_add(poly_add(poly_scale(SU_num, F(2)), poly_scale(H_num, F(-8))), X_num)
    assert P_2su == [F(0), F(0), F(0), F(0), F(72), F(336), F(576), F(576), F(168)]
    assert all(c >= 0 for c in P_2su)
    P_bad_3su = poly_add(poly_add(poly_scale(SU_num, F(3)), poly_scale(H_num, F(-10))), X_num)
    assert sum(c * (F(1, 10) ** d) for d, c in enumerate(P_bad_3su)) < 0

    # T9 3 legacy supporting cuts: 6-chart Mobius nonnegativity
    charts_a3 = [(F(0), F(1, 4)), (F(1, 4), F(1, 2)), (F(1, 2), F(1)), (F(1), F(2)), (F(2), F(4)), (F(4), None)]
    for cu, ch, cx in ((72, 45, 20), (18, 27, 2), (200, 400, -1)):
        P_t9 = poly_add(poly_add(poly_scale(SU_num, F(cu)), poly_scale(H_num, F(-ch))), poly_scale(X_num, F(-cx)))
        for a, b in charts_a3:
            assert all(c >= 0 for c in mobius_poly_coeffs(P_t9, a, b))

    # Exact 5/5 LP-polytope non-redundancy audit on (H, SU) polygon
    h_su_cuts = [
        ("T9_1", F(72), F(-45), F(-20)),
        ("A3", F(12), F(-10), F(-3)),
        ("T9_2", F(18), F(-27), F(-2)),
        ("T9_3", F(200), F(-400), F(1)),
        ("2SU8H", F(2), F(-8), F(1)),
        ("SUlo", F(18), F(0), F(-5)),
        ("SUhi", F(-2), F(0), F(1)),
        ("Hlo", F(0), F(1), F(0)),
        ("Hhi", F(0), F(-4), F(1)),
    ]
    for drop_name in ("T9_1", "A3", "T9_2", "T9_3", "2SU8H"):
        rem = [c for c in h_su_cuts if c[0] != drop_name]
        tgt = next(c for c in h_su_cuts if c[0] == drop_name)
        min_v = None
        for i in range(len(rem)):
            for j in range(i + 1, len(rem)):
                _, a1, b1, c1 = rem[i]
                _, a2, b2, c2 = rem[j]
                det = a1 * b2 - a2 * b1
                if det == 0:
                    continue
                su_v = (-c1 * b2 + c2 * b1) / det
                h_v = (-a1 * c2 + a2 * c1) / det
                if all(a * su_v + b * h_v + c >= 0 for _, a, b, c in rem):
                    vt = tgt[1] * su_v + tgt[2] * h_v + tgt[3]
                    if min_v is None or vt < min_v:
                        min_v = vt
        assert min_v is not None and min_v < 0
    print("  [PASS] A3 (exact SOS), 2SU-8H+X = 24r^4(3+14r+24r^2+24r^3+7r^4) >= 0, T9 6-chart Mobius, & 5/5 LP non-redundancy")

    # 1F. D4-Global+ & D4-GE+ Exact 2D Concave-Variance Envelopes
    def u_max_true(H_v: F, mu_v: F) -> F:
        if H_v == 0:
            return F(0)
        s_bar = mu_v / H_v
        if s_bar <= F(4, 3):
            return F(3, 8) * mu_v * mu_v / H_v
        if s_bar <= F(8, 3):
            return mu_v - F(2, 3) * H_v
        return F(3, 8) * mu_v * mu_v / H_v - mu_v + F(2) * H_v

    assert 90 - 360 * F(0) + 187 * F(0) - 340 * F(0) == 90 > 0
    for H_v, mu_v in [(F(1, 4), F(0)), (F(1, 4), F(10, 27)), (F(5, 54), F(10, 27))]:
        assert 90 - 360 * H_v + 187 * mu_v - 340 * u_max_true(H_v, mu_v) == 0
    assert 10 - 40 * F(0) + 33 * F(0) - 60 * F(0) == 10 > 0
    for H_v, mu_v in [(F(1, 4), F(0)), (F(1, 4), F(10, 27)), (F(5, 36), F(10, 27))]:
        assert 10 - 40 * H_v + 33 * mu_v - 60 * u_max_true(H_v, mu_v) == 0
    # At the excluded relaxed vertex (5/54, 10/27), the GE plane fails.
    H_v, mu_v = F(5, 54), F(10, 27)
    assert 3 * mu_v > 8 * H_v
    assert 10 - 40 * H_v + 33 * mu_v - 60 * u_max_true(H_v, mu_v) == F(-100, 27)
    assert u_max_true(F(1, 4), F(10, 27)) == F(11, 54) < (20 - 80 * F(1, 4) + 47 * F(10, 27)) / 81
    assert u_max_true(F(5, 36), F(10, 27)) == F(5, 18) < (40 - 160 * F(5, 36) + 141 * F(10, 27)) / 243
    print("  [PASS] D4-Global+ (90,-360,187,-340) & D4-GE+ (10,-40,33,-60) exact 2D concave-variance vertices")

    # 1G. T2 (4/3), Log-Concave Product (2/3) & Box Inequality Series (T3 proved in Paper B via Fradelizi)
    verify_t2_truncated_exponential()
    def poch(n: int, p: int) -> int:
        r = 1
        for i in range(p):
            r *= (n - i)
        return r

    for n in range(0, 31):
        a_n = (
            3 * (4**n)
            + (-10 * (3**n) - 6 * poch(n, 1) * (3 ** (n - 1) if n >= 1 else 0)
               + 3 * poch(n, 2) * (3 ** (n - 2) if n >= 2 else 0)
               - 2 * poch(n, 3) * (3 ** (n - 3) if n >= 3 else 0))
            + (12 * (2**n) + 12 * poch(n, 1) * (2 ** (n - 1) if n >= 1 else 0))
            + (-6 - 6 * poch(n, 1) - 3 * poch(n, 2))
            + (1 if n == 0 else 0)
        )
        b_n = (
            (4**n)
            + (-6 * (3**n) + 6 * poch(n, 1) * (3 ** (n - 1) if n >= 1 else 0)
               - 3 * poch(n, 2) * (3 ** (n - 2) if n >= 2 else 0))
            + (12 * (2**n) - 12 * poch(n, 1) * (2 ** (n - 1) if n >= 1 else 0))
            + (-10 + 6 * poch(n, 1) + 3 * poch(n, 2) + 2 * poch(n, 3))
            + (3 if n == 0 else 0)
        )
        assert (a_n == 0 and b_n == 0) if n <= 7 else (a_n > 0 and b_n > 0)
    Q_31 = F(20) + F(12) * 31 + F(4) * (31**2) + F(2, 27) * (31**3)
    assert Q_31 < (F(4, 3) ** 31) and (F(32, 31) ** 3) < F(4, 3)
    for n in range(0, 6):
        c_2n = (
            (F(2, math.factorial(2 * n - 1)) if n >= 1 else F(0))
            - F(8, math.factorial(2 * n))
            + (F(8) if n == 0 else F(2) if n == 1 else F(0))
        )
        assert (c_2n == 0) if n <= 2 else (c_2n == F(4 * n - 8, math.factorial(2 * n)) and c_2n > 0)
    assert [F(1), F(-3), F(12), F(-64)] == poly_mul([F(1), F(-4)], [F(1), F(1), F(16)])

    # Log-concave product: 4 + t^2 + t*sinh(t) - 4*cosh(t) -> coeff of t^{2n} = (2n - 4)/(2n)! for n >= 3
    for n in range(0, 16):
        prod_2n = (
            (F(4) if n == 0 else F(1) if n == 1 else F(0))
            + (F(1, math.factorial(2 * n - 1)) if n >= 1 else F(0))
            - F(4, math.factorial(2 * n))
        )
        assert (prod_2n == 0) if n <= 2 else (prod_2n == F(2 * n - 4, math.factorial(2 * n)) and prod_2n > 0)

    # Box inequality: 4 E[fg] >= E[f^2] + E[g^2], degree x=2n >= 6 coefficient
    for n in range(3, 31):
        x = 2 * n
        box_coeff = F(4**n * (x * x - 13 * x + 16), 8) + F(x * (x - 1) * (x - 2) * (x - 5), 2) + 4 * x * (x - 1) + 6 * x - 8
        if n in (3, 4):
            assert box_coeff == 0
        elif n == 5:
            assert box_coeff == 420
        else:
            assert box_coeff > 0
    print("  [PASS] T2 (4/3) centered truncated-exponential certificate, product, and box all-n series")

    # 1H. Substitute the row sum and the transition identity. The direct
    # entry cancels and each remaining term belongs to A or B. Check one
    # representative of each: these polynomials are affine in each variable,
    # so equality on the binary interpolation grid is a polynomial identity.
    for direct, a, b, c, d in product((0, 1), repeat=5):
        row_sum = direct + a + c
        mass36 = 9 * direct + 27 * (a * b + c * d)
        partial_slack = 10 * row_sum - direct - mass36 + 10 * (b - a)
        assert partial_slack == (10 - 27 * a) * b + (10 - 27 * d) * c
        full_slack = 9 * direct + 10 * (b + d) - mass36
        assert full_slack == (10 - 27 * a) * b + (10 - 27 * c) * d
        if direct == 0:
            diagonal_slack = 5 * row_sum - F(mass36, 2) + 5 * (b - a)
            assert 2 * diagonal_slack == partial_slack
    print("  [PASS] T6 off-diagonal and diagonal subset slack polynomial identities")

    # 1I. Exact Theorem 2.1 1D optima brackets and rational frustum witness mu(7/15) = 65475/176993
    # mu(r) = (1 + 2r + 3r^2) / ((1 + r + r^2)(3 + 2r + r^2))
    num_mu = [F(1), F(2), F(3)]
    den_mu = poly_mul([F(1), F(1), F(1)], [F(3), F(2), F(1)])
    mu_7_15 = poly_eval(num_mu, F(7, 15)) / poly_eval(den_mu, F(7, 15))
    assert mu_7_15 == F(65475, 176993) and mu_7_15 > F(369929, 10**6)
    dnum_mu = poly_sub(poly_mul(poly_deriv(num_mu), den_mu), poly_mul(num_mu, poly_deriv(den_mu)))
    mu_lo_r, mu_hi_r = F(467973335, 10**9), F(467973336, 10**9)
    assert poly_eval(dnum_mu, mu_lo_r) > 0 > poly_eval(dnum_mu, mu_hi_r)
    assert F(369930192234, 10**12) < poly_eval(num_mu, mu_lo_r) / poly_eval(den_mu, mu_lo_r) < F(10, 27)

    # A1(r) = 2(1 + 2r + 3r^2)(1 + 3r + 6r^2) / ((1 + r + r^2)(1 + 4r + 10r^2 + 4r^3 + r^4))
    num_a1 = poly_scale(poly_mul([F(1), F(2), F(3)], [F(1), F(3), F(6)]), F(2))
    den_a1 = poly_mul([F(1), F(1), F(1)], [F(1), F(4), F(10), F(4), F(1)])
    dnum_a1 = poly_sub(poly_mul(poly_deriv(num_a1), den_a1), poly_mul(num_a1, poly_deriv(den_a1)))
    a1_lo_r, a1_hi_r = F(581574512, 10**9), F(581574513, 10**9)
    assert poly_eval(dnum_a1, a1_lo_r) > 0 > poly_eval(dnum_a1, a1_hi_r)
    assert F(2076931944013, 10**12) < poly_eval(num_a1, a1_lo_r) / poly_eval(den_a1, a1_lo_r) < F(52, 25)

    # A4a(r) = 15(1 + 2r + 3r^2) / (2(1 + r + r^2)(6 + 3r + r^2))
    num_a4 = poly_scale([F(1), F(2), F(3)], F(15))
    den_a4 = poly_scale(poly_mul([F(1), F(1), F(1)], [F(6), F(3), F(1)]), F(2))
    dnum_a4 = poly_sub(poly_mul(poly_deriv(num_a4), den_a4), poly_mul(num_a4, poly_deriv(den_a4)))
    a4_lo_r, a4_hi_r = F(691413979, 10**9), F(691413980, 10**9)
    assert poly_eval(dnum_a4, a4_lo_r) > 0 > poly_eval(dnum_a4, a4_hi_r)
    assert F(1542930101091, 10**12) < poly_eval(num_a4, a4_lo_r) / poly_eval(den_a4, a4_lo_r) < F(193, 125)
    for numerator in (dnum_mu, dnum_a1, dnum_a4):
        signs = [c > 0 for c in numerator if c]
        assert signs[0] and not signs[-1]
        assert sum(x != y for x, y in zip(signs, signs[1:])) == 1
    print("  [PASS] Theorem 2.1 unique positive critical points and exact optimum brackets & mu(7/15)=65475/176993")


# ---------------------------------------------------------------------------
# Self-Contained Exact Rational 3D Convex Hull, Dual & Primal Moments
# ---------------------------------------------------------------------------
def _canon_plane(v0, v1, v2, p_in):
    n = cross(sub(v1, v0), sub(v2, v0))
    rhs = dot(n, v0)
    if rhs - dot(n, p_in) < 0:
        n = (-n[0], -n[1], -n[2])
        rhs = -rhs
    dl = math.lcm(n[0].denominator, n[1].denominator, n[2].denominator, rhs.denominator)
    vals = [int(n[0] * dl), int(n[1] * dl), int(n[2] * dl), int(rhs * dl)]
    g = math.gcd(*vals) or 1
    return tuple(x // g for x in vals), (n, rhs)


def _order_polygon_ccw(fverts, out_n):
    c = mean_pts(fverts)
    e1 = sub(fverts[0], c)
    e2 = cross(out_n, e1)
    coords = {v: (dot(sub(v, c), e1), dot(sub(v, c), e2)) for v in fverts}

    def compare(p, q):
        x, y = coords[p]
        u, v = coords[q]
        half_p = y > 0 or (y == 0 and x < 0)
        half_q = v > 0 or (v == 0 and u < 0)
        if half_p != half_q:
            return 1 if half_p else -1
        turn = x * v - y * u
        return (turn < 0) - (turn > 0)

    s = sorted(fverts, key=cmp_to_key(compare))
    for i in range(1, len(s) - 1):
        assert dot(cross(sub(s[i], s[0]), sub(s[i + 1], s[0])), out_n) > 0, "Polygon orientation mismatch"
    return s


def compute_exact_polytope_invariants(verts_raw: list[tuple[F, F, F]], *, compute_full_moments: bool = True) -> dict:
    """Exact rational incremental 3D convex hull + centroid + dual & primal moments."""
    pts_all = [tuple(F(x) for x in v) for v in verts_raw]
    seed = None
    for i0, i1, i2, i3 in combinations(range(len(pts_all)), 4):
        if det3(sub(pts_all[i1], pts_all[i0]), sub(pts_all[i2], pts_all[i0]), sub(pts_all[i3], pts_all[i0])) != 0:
            seed = (i0, i1, i2, i3)
            break
    assert seed is not None, "Degenerate coplanar input points"
    i0, i1, i2, i3 = seed
    p_in = mean_pts((pts_all[i0], pts_all[i1], pts_all[i2], pts_all[i3]))

    def _orient(a: int, b: int, c: int) -> tuple[int, int, int]:
        nrm = cross(sub(pts_all[b], pts_all[a]), sub(pts_all[c], pts_all[a]))
        return (a, c, b) if dot(nrm, sub(p_in, pts_all[a])) > 0 else (a, b, c)

    faces = {_orient(i0, i1, i2), _orient(i0, i1, i3), _orient(i0, i2, i3), _orient(i1, i2, i3)}
    s_set = set(seed)
    for idx in range(len(pts_all)):
        if idx in s_set:
            continue
        p = pts_all[idx]
        vis = [
            f for f in faces
            if dot(cross(sub(pts_all[f[1]], pts_all[f[0]]), sub(pts_all[f[2]], pts_all[f[0]])), sub(p, pts_all[f[0]])) > 0
        ]
        if not vis:
            continue
        ve = {(a, b) for a, b, c in vis} | {(b, c) for a, b, c in vis} | {(c, a) for a, b, c in vis}
        hor = [(u, v) for (u, v) in ve if (v, u) not in ve]
        for f in vis:
            faces.remove(f)
        for u, v in hor:
            faces.add(_orient(u, v, idx))

    used_idx = sorted({v for f in faces for v in f})
    pts = [pts_all[i] for i in used_idx]

    pgroups = {}
    for a, b, c in faces:
        key, _ = _canon_plane(pts_all[a], pts_all[b], pts_all[c], p_in)
        pgroups.setdefault(key, []).append((a, b, c))

    normals_sh = []
    for (nx, ny, nz, rhs), _ in pgroups.items():
        nrm = (F(nx), F(ny), F(nz))
        d_in = F(rhs) - dot(nrm, p_in)
        normals_sh.append(scale_pt(nrm, F(1) / d_in))

    pts_sh = [sub(p, p_in) for p in pts]
    verts_map = {}
    for vp in pts_sh:
        sl = [1 - dot(n, vp) for n in normals_sh]
        assert min(sl) >= 0
        verts_map[vp] = {fi for fi, s in enumerate(sl) if s == 0}

    m = len(normals_sh)
    polys_raw = []
    masses = [F(0)] * m
    mom = [[F(0)] * 3 for _ in range(m)]
    for i in range(m):
        fv = [v for v, act in verts_map.items() if i in act]
        poly = _order_polygon_ccw(fv, normals_sh[i])
        polys_raw.append(poly)
        v0 = poly[0]
        for t in range(1, len(poly) - 1):
            v1, v2 = poly[t], poly[t + 1]
            dv6 = det3(v0, v1, v2)
            assert dv6 > 0
            masses[i] += dv6 / 6
            ct = mean_pts((v0, v1, v2))
            for ax in range(3):
                mom[i][ax] += (dv6 / 6) * ct[ax]

    vol = sum(masses, F(0))
    ctr = tuple(sum((mom[i][ax] for i in range(m)), F(0)) * F(3, 4) / vol for ax in range(3))
    slacks_c = [1 - dot(n, ctr) for n in normals_sh]
    assert min(slacks_c) > 0
    A = [scale_pt(n, F(1) / sc) for n, sc in zip(normals_sh, slacks_c)]
    H = [ms * sc / vol for ms, sc in zip(masses, slacks_c)]
    assert sum(H) == 1
    assert all(sum((H[i] * A[i][ax] for i in range(m)), F(0)) == 0 for ax in range(3))

    polys = [[sub(v, ctr) for v in poly] for poly in polys_raw]
    verts_c = [sub(v, ctr) for v in pts_sh]
    n_pts = len(verts_c)
    v_idx_map = {v: i for i, v in enumerate(verts_c)}

    W_v = [F(0)] * n_pts
    Sigma_P = [[F(0)] * 3 for _ in range(3)]
    Mk_list = [[[F(0)] * 3 for _ in range(3)] for _ in range(m)]
    tri_s2 = []
    tri_info = []

    for k in range(m):
        poly = polys[k]
        v0 = poly[0]
        for t in range(1, len(poly) - 1):
            v1, v2 = poly[t], poly[t + 1]
            wt = det3(v0, v1, v2) / (6 * vol)
            assert wt > 0
            sv = (v0[0] + v1[0] + v2[0], v0[1] + v1[1] + v2[1], v0[2] + v1[2] + v2[2])
            s2_t = [
                [(sv[a1] * sv[a2] + v0[a1] * v0[a2] + v1[a1] * v1[a2] + v2[a1] * v2[a2]) / 12 for a2 in range(3)]
                for a1 in range(3)
            ]
            tri_s2.append((wt, s2_t))
            tri_info.append((k, wt, sv))
            for a1 in range(3):
                for a2 in range(3):
                    Sigma_P[a1][a2] += wt * s2_t[a1][a2] * F(3, 5)
                    Mk_list[k][a1][a2] += 3 * wt * s2_t[a1][a2]
            for vx in (v0, v1, v2):
                W_v[v_idx_map[vx]] += wt / 3

    assert sum(W_v) == 1
    assert all(sum((W_v[i] * verts_c[i][ax] for i in range(n_pts)), F(0)) == 0 for ax in range(3))

    M_vert = [
        [sum((W_v[k] * verts_c[k][a1] * verts_c[k][a2] for k in range(n_pts)), F(0)) for a2 in range(3)]
        for a1 in range(3)
    ]
    M_H = [
        [sum((H[k] * A[k][a1] * A[k][a2] for k in range(m)), F(0)) for a2 in range(3)]
        for a1 in range(3)
    ]

    out = {
        "V": n_pts,
        "F": m,
        "vol": vol,
        "ctr_orig": (p_in[0] + ctr[0], p_in[1] + ctr[1], p_in[2] + ctr[2]),
        "A": A,
        "H": H,
        "polys": polys,
        "verts": verts_c,
        "W_v": W_v,
        "Sigma_P": Sigma_P,
        "M_vert": M_vert,
        "M_H": M_H,
        "Mk_list": Mk_list,
        "tri_s2": tri_s2,
        "tri_info": tri_info,
    }

    if compute_full_moments:
        mu = [[F(0)] * m for _ in range(m)]
        U = [[F(0)] * m for _ in range(m)]
        M = [[[F(0)] * m for _ in range(m)] for _ in range(m)]
        for k in range(m):
            poly = polys[k]
            v0 = poly[0]
            tot_w = F(0)
            s1 = [F(0)] * m
            s2 = [F(0)] * m
            sm = [[F(0)] * m for _ in range(m)]
            for t in range(1, len(poly) - 1):
                v1, v2 = poly[t], poly[t + 1]
                w = dot(cross(sub(v1, v0), sub(v2, v0)), A[k])
                assert w > 0
                tot_w += w
                sv = [[1 - dot(A[h], v) for v in (v0, v1, v2)] for h in range(m)]
                for h in range(m):
                    a0, a1, a2 = sv[h]
                    s1[h] += w * (a0 + a1 + a2) / 3
                    s2[h] += w * (a0 * a0 + a1 * a1 + a2 * a2 + a0 * a1 + a1 * a2 + a2 * a0) / 6
                    for l in range(h, m):
                        b0, b1, b2 = sv[l]
                        val = (2 * (a0 * b0 + a1 * b1 + a2 * b2) + a0 * (b1 + b2) + a1 * (b0 + b2) + a2 * (b0 + b1)) / 12
                        sm[h][l] += w * val
                        if l != h:
                            sm[l][h] += w * val
            for h in range(m):
                mu[h][k] = H[k] * s1[h] / tot_w
                U[h][k] = H[k] * s2[h] / (4 * tot_w)
                for l in range(m):
                    M[h][l][k] = H[k] * sm[h][l] / (4 * tot_w)
        out["mu"] = mu
        out["U"] = U
        out["M"] = M

    return out


def exact_cross_energy(normals, inertia):
    """Evaluate every nonzero pair direction with integer comparisons."""
    normal_den = [math.lcm(*(x.denominator for x in row)) for row in normals]
    scaled_normals = [tuple(int(x * den) for x in row)
                      for row, den in zip(normals, normal_den)]
    inertia_den = math.lcm(*(x.denominator for row in inertia for x in row))
    scaled_inertia = [tuple(int(x * inertia_den) for x in row) for row in inertia]

    best_num, best_den = 0, 1
    for u, v in combinations(scaled_normals, 2):
        w = cross(u, v)
        if not any(w):
            continue
        den = sum(w_i * dot(row, w) for w_i, row in zip(w, scaled_inertia))
        assert den > 0
        peak_num, peak_den = 0, 1
        for normal, scale in zip(scaled_normals, normal_den):
            value = abs(dot(w, normal))
            if value * peak_den > peak_num * scale:
                peak_num, peak_den = value, scale
        numerator = peak_num ** 2
        denominator = peak_den ** 2 * den
        if numerator * best_den > best_num * denominator:
            best_num, best_den = numerator, denominator
    return F(inertia_den * best_num, best_den)


def verify_dual_paper_b_on_polytope(
    name: str,
    pdata: dict,
    *,
    check_a1_gram: bool = True,
) -> dict:
    """Verify all dual Paper B facet-moment, LYZ T10, T8, and CW<=3/2 checks on `pdata`."""
    m = pdata["F"]
    A = pdata["A"]
    H = pdata["H"]
    Sigma_P = pdata["Sigma_P"]
    M_H = pdata["M_H"]
    Mk_list = pdata["Mk_list"]

    # 1. Cone cap H_k <= 1/4 and sum H_k = 1, sum H_k a_k = 0
    assert sum(H) == 1 and all(F(0) < hk <= F(1, 4) for hk in H), f"{name}: H_k out of (0, 1/4]"

    # 2. T10: Exact 6x6 Loewner LMI [[15 Sigma_P, I_3], [I_3, M_H]] >= 0
    LMI6 = [[F(0)] * 6 for _ in range(6)]
    for i in range(3):
        LMI6[i][i + 3] = LMI6[i + 3][i] = F(1)
        for j in range(3):
            LMI6[i][j] = 15 * Sigma_P[i][j]
            LMI6[i + 3][j + 3] = M_H[i][j]
    assert exact_bareiss_psd(LMI6)[0], f"{name}: T10 6x6 LMI failed"

    # 3. T8_unc <= 9 and T8_cross <= 9
    t8_unc = max(dot(A[j], solve_3x3(M_H, A[j])) for j in range(m))
    assert t8_unc <= 9, f"{name}: T8_unc={float(t8_unc)} > 9"

    t8_cross = exact_cross_energy(A, M_H)
    assert t8_cross <= 9, f"{name}: T8_cross={float(t8_cross)} > 9"

    # 4. Centered Wall <= 3/2 check (3/2 Sigma_P - M_k >= 0)
    cw_le_3_2 = all(
        exact_bareiss_psd([[F(3, 2) * Sigma_P[a1][a2] - Mk_list[k][a1][a2] for a2 in range(3)] for a1 in range(3)])[0]
        for k in range(m)
    )
    assert cw_le_3_2, f"{name}: CW <= 3/2 failed!"
    cw_est = max(float_max_gen_eig(Mk_list[k], Sigma_P) for k in range(m))

    if "mu" in pdata:
        mu = pdata["mu"]
        U = pdata["U"]
        M = pdata["M"]

        # 5. mu_{hk} <= 10/27 and S^2 + S = 12 H 1^T
        for h in range(m):
            assert mu[h][h] == 0 and sum(mu[h]) == 1
            for k in range(m):
                assert F(0) <= mu[h][k] <= F(10, 27), f"{name}: mu[{h}][{k}]={mu[h][k]} > 10/27"
                assert sum(9 * mu[r][k] * mu[h][r] for r in range(m)) + 3 * mu[h][k] == 12 * H[k]

        # 6. T10 scalar trace: sum_k H_k SU[k] >= 1/3
        assert sum(H[k] * sum(U[k]) for k in range(m)) >= F(1, 3)

        # 7. A3 and T9 (4 cuts incl. 2*SU - 8*H + 1 >= 0)
        for h in range(m):
            su_h = sum(U[h])
            hh = H[h]
            assert 12 * su_h - 10 * hh - 3 >= 0, f"{name}: A3 failed at h={h}"
            assert 72 * su_h - 45 * hh - 20 >= 0, f"{name}: T9_1 failed at h={h}"
            assert 18 * su_h - 27 * hh - 2 >= 0, f"{name}: T9_2 failed at h={h}"
            assert 200 * su_h - 400 * hh + 1 >= 0, f"{name}: T9_3 failed at h={h}"
            assert 2 * su_h - 8 * hh + 1 >= 0, f"{name}: 2SU-8H+1 failed at h={h}"

        # 8. D4-Global+ and D4-GE+
        for h in range(m):
            for k in range(m):
                if h == k:
                    continue
                assert 90 - 360 * H[k] + 187 * mu[h][k] - 340 * U[h][k] >= 0
                if 3 * mu[h][k] <= 8 * H[k]:
                    assert 10 - 40 * H[k] + 33 * mu[h][k] - 60 * U[h][k] >= 0

        # 9. T6 full bounds and minimum slack over arbitrary subsets.
        for h in range(m):
            assert sum(H[r] * mu[r][h] for r in range(m)) == H[h]
            assert sum(mu[r][h] for r in range(m)) >= 4 * H[h]
            for k in range(m):
                pairs = [(mu[h][r], mu[r][k]) for r in range(m) if r not in (h, k)]
                # A minimizing subset includes precisely the negative
                # differences, with either choice allowed at a tie.
                change = sum(min(b - a, 0) for a, b in pairs)
                if k == h:
                    assert 5 - 18 * H[h] + 5 * change >= 0
                else:
                    assert 10 - mu[h][k] - 36 * H[k] + 10 * change >= 0
                    assert 9 * mu[h][k] + 10 * sum(b for a, b in pairs) >= 36 * H[k]

        # 10. A4a (193/125): 3 H_k E_{Fk}[s_i s_j] <= (193/125) E_P[s_i s_j]
        for i in range(m):
            for j in range(i, m):
                sigma_m_ij = sum(M[i][j])
                ep_ij = F(2, 5) + F(12, 5) * sigma_m_ij
                for k in range(m):
                    fk_ij = 4 * M[i][j][k]
                    assert 3 * fk_ij <= F(193, 125) * ep_ij, f"{name}: A4a failed at ({i},{j},{k})"

        # 11. A1 (52/25) matrix PSD: 156 sum_r B_r + 104 J - 375 B_k >= 0
        if check_a1_gram:
            d_b = m + 1
            B_list = []
            for k in range(m):
                Bk = [[F(0)] * d_b for _ in range(d_b)]
                Bk[0][0] = H[k]
                for i in range(m):
                    Bk[0][i + 1] = Bk[i + 1][0] = mu[i][k]
                    for j in range(i, m):
                        Bk[i + 1][j + 1] = Bk[j + 1][i + 1] = 4 * M[i][j][k]
                B_list.append(Bk)
            sum_B = [[sum(B_list[r][a][b] for r in range(m)) for b in range(d_b)] for a in range(d_b)]
            for k in range(m):
                mat_a1 = [
                    [156 * sum_B[a][b] + 104 - 375 * B_list[k][a][b] for b in range(d_b)]
                    for a in range(d_b)
                ]
                assert exact_bareiss_psd(mat_a1)[0], f"{name}: A1 52/25 matrix PSD failed at k={k}"

    return {"t8_unc": t8_unc, "t8_cross": t8_cross, "cw_est": cw_est, "cw_le_3_2": cw_le_3_2}


def verify_primal_ace_v_on_polytope(name: str, pdata: dict) -> dict:
    """Verify all primal ACE-V bounds (V1, V2, V2z, V3, V4, P6/V7 >= 9/64) on `pdata`."""
    V = pdata["V"]
    W_v = pdata["W_v"]
    verts = pdata["verts"]
    Sigma_P = pdata["Sigma_P"]
    M_vert = pdata["M_vert"]

    # V1: W_i <= 1/4
    assert max(W_v) <= F(1, 4), f"{name}: V1 failed max W={max(W_v)}"

    # V2: 15 Sigma_P - v_h v_h^T >= 0, V2z: 9 M_vert - v_h v_h^T >= 0, V4: v_h^T M_vert v_h >= 1/9 ||v_h||^4
    v2z_max = 0.0
    for h in range(V):
        vh = verts[h]
        m_v2 = [[15 * Sigma_P[a][b] - vh[a] * vh[b] for b in range(3)] for a in range(3)]
        m_vz = [[9 * M_vert[a][b] - vh[a] * vh[b] for b in range(3)] for a in range(3)]
        assert exact_bareiss_psd(m_v2)[0], f"{name}: V2 failed at h={h}"
        assert exact_bareiss_psd(m_vz)[0], f"{name}: V2z failed at h={h}"
        lh = quad_form(vh, M_vert)
        nh2 = dot(vh, vh)
        assert lh >= F(1, 9) * nh2 * nh2, f"{name}: V4 failed at h={h}"
        v2z_val = float(dot(vh, solve_3x3(M_vert, vh)))
        if v2z_val > v2z_max:
            v2z_max = v2z_val

    # V3 (sharp): 1/5 M_vert <= Sigma_P <= 3/5 M_vert, proved by exact apex-re-coning identity:
    # 20 Sigma_P - 4 M_vert == sum_{i, t} W_i w_t(v_i) (v_i + s_t)(v_i + s_t)^T
    assert exact_bareiss_psd([[5 * Sigma_P[a][b] - M_vert[a][b] for b in range(3)] for a in range(3)])[0], f"{name}: V3 sharp lower (1/5) failed"
    assert exact_bareiss_psd([[3 * M_vert[a][b] - 5 * Sigma_P[a][b] for b in range(3)] for a in range(3)])[0], f"{name}: V3 upper failed"

    A_fac = pdata["A"]
    m_fac = pdata["F"]
    slacks_vi = [[1 - dot(A_fac[k], verts[i]) for k in range(m_fac)] for i in range(V)]
    assert all(s >= 0 for row in slacks_vi for s in row), f"{name}: negative slack at vertex"
    lhs_box = [[20 * Sigma_P[a][b] - 4 * M_vert[a][b] for b in range(3)] for a in range(3)]
    rhs_box = [[F(0)] * 3 for _ in range(3)]
    for i in range(V):
        wi = W_v[i]
        vi = verts[i]
        si = slacks_vi[i]
        for k, wt, sv in pdata["tri_info"]:
            wt_vi = wt * si[k]
            if wt_vi == 0:
                continue
            coeff = wi * wt_vi
            cx, cy, cz = vi[0] + sv[0], vi[1] + sv[1], vi[2] + sv[2]
            rhs_box[0][0] += coeff * cx * cx
            rhs_box[0][1] += coeff * cx * cy
            rhs_box[0][2] += coeff * cx * cz
            rhs_box[1][1] += coeff * cy * cy
            rhs_box[1][2] += coeff * cy * cz
            rhs_box[2][2] += coeff * cz * cz
    rhs_box[1][0] = rhs_box[0][1]
    rhs_box[2][0] = rhs_box[0][2]
    rhs_box[2][1] = rhs_box[1][2]
    for a in range(3):
        for b in range(3):
            assert lhs_box[a][b] == rhs_box[a][b], f"{name}: boxed primal identity mismatch at ({a},{b})"
            if V == 4:
                assert lhs_box[a][b] == 0, f"{name}: tetrahedron 20 Sigma_P - 4 M_vert not zero"

    # V4_tet: 3/2 Sigma_P - 3 w_t S2_t >= 0
    for wt, s2_t in pdata["tri_s2"]:
        m_tet = [[F(3, 2) * Sigma_P[a][b] - 3 * wt * s2_t[a][b] for b in range(3)] for a in range(3)]
        assert exact_bareiss_psd(m_tet)[0], f"{name}: V4_tet failed"

    # P6 / V7: sum_{v_k . v_h >= 0} W_k >= 9/64 and sum_{v_k . v_h < 0} W_k >= 9/64 for every vertex axis h
    p6_min = F(1)
    for h in range(V):
        vh = verts[h]
        w_pos = sum((W_v[k] for k in range(V) if dot(vh, verts[k]) >= 0), F(0))
        w_neg = sum((W_v[k] for k in range(V) if dot(vh, verts[k]) < 0), F(0))
        assert w_pos >= F(9, 64) and w_neg >= F(9, 64), f"{name}: P6/V7 failed at h={h}: w+={w_pos}, w-={w_neg}"
        p6_min = min(p6_min, w_pos, w_neg)

    return {"max_W": max(W_v), "v2z_max": v2z_max, "p6_min": p6_min}


# ---------------------------------------------------------------------------
# Part 2: Exact Rational T8 Witnesses: Layered (24, 23) & Irregular (19, 34)
# ---------------------------------------------------------------------------
def verify_part2_t8_witnesses() -> None:
    print("\n=== PART 2: EXACT RATIONAL T8 WITNESSES (24, 23) AND CONTROL (19, 34) ===")
    w24_path = HERE / "witness_t8_24_23.json"
    doc24 = json.loads(w24_path.read_text(encoding="utf-8"))
    verts24 = [tuple(F(x) for x in row) for row in doc24["rational_verts"]]
    pdata24 = compute_exact_polytope_invariants(verts24, compute_full_moments=False)
    assert pdata24["V"] == 24 and pdata24["F"] == 23
    assert pdata24["vol"] == F(doc24["exact_volume"])
    assert pdata24["ctr_orig"] == tuple(F(x) for x in doc24["exact_centroid"])
    assert sum(1 for poly in pdata24["polys"] if len(poly) == 3) == 2
    assert sum(1 for poly in pdata24["polys"] if len(poly) == 4) == 21

    dual24 = verify_dual_paper_b_on_polytope("T8_layered_24_23", pdata24, check_a1_gram=False)
    primal24 = verify_primal_ace_v_on_polytope("T8_layered_24_23", pdata24)
    expected_R = F(doc24["exact_t8_unc"])
    assert dual24["t8_unc"] == expected_R and dual24["t8_cross"] == expected_R
    assert F(4430287600663746, 10**15) < expected_R < F(4430287600663747, 10**15)
    assert dual24["cw_le_3_2"]
    print(
        f"  [PASS] witness_t8_24_23.json (V={pdata24['V']}, F={pdata24['F']}): "
        f"T8_unc=T8_cross={float(expected_R):.15f} <= 9 (exhaustive exact cross-product match) | "
        f"ACE-V maxW={float(primal24['max_W']):.6f}<=1/4, P6_min={float(primal24['p6_min']):.6f}>=9/64"
    )

    wpath = HERE / "witness_t8_19_34.json"
    doc = json.loads(wpath.read_text(encoding="utf-8"))
    verts = [tuple(F(x) for x in row) for row in doc["rational_verts"]]
    pdata = compute_exact_polytope_invariants(verts, compute_full_moments=True)
    assert pdata["V"] == 19 and pdata["F"] == 34

    dual = verify_dual_paper_b_on_polytope("T8_irregular_19_34", pdata, check_a1_gram=False)
    primal = verify_primal_ace_v_on_polytope("T8_irregular_19_34", pdata)

    t8_unc = dual["t8_unc"]
    t8_cross = dual["t8_cross"]
    bits = f"{abs(t8_unc.numerator).bit_length()}b/{t8_unc.denominator.bit_length()}b"
    assert bits == doc["exact_t8_unc_bits"], f"Expected bits {doc['exact_t8_unc_bits']}, got {bits}"
    assert F(4277324124250003, 10**15) < t8_unc < F(4277324124250004, 10**15)
    assert F(4269579122406454, 10**15) < t8_cross < F(4269579122406455, 10**15)
    assert dual["cw_le_3_2"] and dual["cw_est"] < 1.5

    print(
        f"  [PASS] witness_t8_19_34.json (V={pdata['V']}, F={pdata['F']}): "
        f"T8_unc={float(t8_unc):.15f} ({bits}) <= 9 | "
        f"T8_cross={float(t8_cross):.12f} <= 9 (exhaustive exact cross-product maximum) | "
        f"CW_est={dual['cw_est']:.6f} <= 3/2 | "
        f"ACE-V maxW={float(primal['max_W']):.6f}<=1/4, P6_min={float(primal['p6_min']):.6f}>=9/64"
    )



# ---------------------------------------------------------------------------
# Part 3: 12 Exact Rational Control Polytopes (Dual Paper B + Primal ACE-V)
# ---------------------------------------------------------------------------
def build_control_polytopes() -> list[tuple[str, list[tuple[F, F, F]]]]:
    r58 = F(58, 100)
    frustum_r058 = [
        (F(sx), F(sy), F(-1)) for sx in (-1, 1) for sy in (-1, 1)
    ] + [
        (sx * r58, sy * r58, F(1)) for sx in (-1, 1) for sy in (-1, 1)
    ]
    return [
        ("RegularTet", [(F(1), F(1), F(1)), (F(1), F(-1), F(-1)), (F(-1), F(1), F(-1)), (F(-1), F(-1), F(1))]),
        ("IrregularTet", [(F(0), F(0), F(5)), (F(3), F(0), F(-1)), (F(-2), F(3), F(-1)), (F(-1), F(-4), F(-2))]),
        ("TriBipyramid", [(F(0), F(0), F(3)), (F(0), F(0), F(-1)), (F(2), F(0), F(0)), (F(-1), F(2), F(0)), (F(-1), F(-2), F(0))]),
        ("SquarePyramid", [(F(0), F(0), F(3)), (F(1), F(1), F(-1)), (F(1), F(-1), F(-1)), (F(-1), F(1), F(-1)), (F(-1), F(-1), F(-1))]),
        ("Octahedron", [(F(1), F(0), F(0)), (F(-1), F(0), F(0)), (F(0), F(1), F(0)), (F(0), F(-1), F(0)), (F(0), F(0), F(1)), (F(0), F(0), F(-1))]),
        ("TriPrism", [(F(2), F(0), F(1)), (F(-1), F(2), F(1)), (F(-1), F(-2), F(1)), (F(2), F(0), F(-1)), (F(-1), F(2), F(-1)), (F(-1), F(-2), F(-1))]),
        ("Frustum_r058", frustum_r058),
        ("PentPyramid", [
            (F(0), F(0), F(3)),
            (F(1), F(0), F(-1)), (F(31, 100), F(95, 100), F(-1)),
            (F(-81, 100), F(59, 100), F(-1)), (F(-81, 100), F(-59, 100), F(-1)),
            (F(31, 100), F(-95, 100), F(-1)),
        ]),
        ("PentBipyramid", [
            (F(0), F(0), F(3)), (F(0), F(0), F(-2)),
            (F(1), F(0), F(0)), (F(31, 100), F(95, 100), F(0)),
            (F(-81, 100), F(59, 100), F(0)), (F(-81, 100), F(-59, 100), F(0)),
            (F(31, 100), F(-95, 100), F(0)),
        ]),
        ("Cube", [(F(x), F(y), F(z)) for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)]),
        ("TruncatedTet", [
            (F(sa * base[0]), F(sb * base[1]), F(sc * base[2]))
            for base in ((3, 1, 1), (1, 3, 1), (1, 1, 3))
            for sa in (-1, 1) for sb in (-1, 1) for sc in (-1, 1)
            if sa * sb * sc == 1
        ]),
        ("Icosahedron_Rat", [
            pt
            for s1 in (-1, 1) for s2 in (-1, 1)
            for pt in ((F(0), F(s1 * 5), F(s2 * 8)), (F(s2 * 8), F(0), F(s1 * 5)), (F(s1 * 5), F(s2 * 8), F(0)))
        ]),
    ]


def verify_part3_control_polytopes() -> None:
    print("\n=== PART 3: 12 EXACT RATIONAL CONTROL POLYTOPES (DUAL PAPER B + PRIMAL ACE-V) ===")
    controls = build_control_polytopes()
    for name, verts in controls:
        pdata = compute_exact_polytope_invariants(verts, compute_full_moments=True)
        dual = verify_dual_paper_b_on_polytope(name, pdata, check_a1_gram=(pdata["F"] <= 10))
        primal = verify_primal_ace_v_on_polytope(name, pdata)
        print(
            f"  [PASS] {name:16s} V={pdata['V']:2d} F={pdata['F']:2d} | "
            f"T8={float(dual['t8_unc']):.4f}<=9 | CW={dual['cw_est']:.4f}<=3/2 | "
            f"maxW={float(primal['max_W']):.4f}<=1/4 | P6_min={float(primal['p6_min']):.4f}>=9/64"
        )


def verify_part4_primal_sharpness_sequence() -> None:
    print("\n=== PART 4: PRIMAL SANDWICH (3/5) & VERTEX QUOTIENT (9) SHARPNESS SEQUENCE ===")
    expected_quotients = {
        4: F(272484726, 37957507),
        8: F(454707504600, 55405517909),
        16: F(21298417701120032, 2463059557893431),
        32: F(340428895375339663488, 38526438818531993623),
    }
    base = [(1, 0), (0, 1), (-1, -1)]
    prev_q = F(0)
    prev_ratio = F(0)
    for n in (4, 8, 16, 32):
        z = [F(i, n) for i in range(n + 1)]
        r = [1 - zi + zi * (1 - zi) / n for zi in z]
        for i in range(len(z) - 2):
            assert (r[i + 1] - r[i]) > (r[i + 2] - r[i + 1])
        I_n = F(0)
        M1 = F(0)
        M2 = F(0)
        dz = F(1, n)
        for i in range(n):
            r0, r1 = r[i], r[i + 1]
            I_n += dz * (r0 * r0 + r0 * r1 + r1 * r1) / 3
            M1 += dz * (z[i] * (r0 * r0 + r0 * r1 + r1 * r1) / 3 + dz * (r0 * r0 + 2 * r0 * r1 + 3 * r1 * r1) / 12)
            M2 += dz * (
                z[i] ** 2 * (r0 * r0 + r0 * r1 + r1 * r1) / 3
                + 2 * z[i] * dz * (r0 * r0 + 2 * r0 * r1 + 3 * r1 * r1) / 12
                + dz**2 * (r0 * r0 + 3 * r0 * r1 + 6 * r1 * r1) / 30
            )
        cn = M1 / I_n
        var_n = M2 / I_n - cn * cn
        H_base = cn / (3 * I_n)
        Mzz = F(5, 3) * var_n + (1 - H_base) / (6 * n * n)
        q_val = (1 - cn) ** 2 / Mzz
        ratio = var_n / Mzz
        assert q_val == expected_quotients[n]
        assert prev_q < q_val < 9
        assert prev_ratio < ratio < F(3, 5)
        prev_q = q_val
        prev_ratio = ratio

        hull_note = ""
        if n in (4, 8):
            pts = []
            for zi, ri in zip(z, r):
                if ri == 0:
                    pts.append((F(0), F(0), zi))
                else:
                    for ux, uy in base:
                        pts.append((ri * ux, ri * uy, zi))
            pdn = compute_exact_polytope_invariants(pts, compute_full_moments=False)
            assert pdn["V"] == 3 * n + 1 and pdn["F"] == 3 * n + 1
            verify_primal_ace_v_on_polytope(f"PrimalSeq_n{n}", pdn)
            # Apex vertex has maximal centered z-coordinate (1 - cn)
            apex_v = max(pdn["verts"], key=lambda v: v[2])
            assert apex_v == (F(0), F(0), 1 - cn)
            assert pdn["M_vert"][2][2] == Mzz and pdn["Sigma_P"][2][2] == var_n
            assert dot(apex_v, solve_3x3(pdn["M_vert"], apex_v)) == q_val
            hull_note = f" (3D hull V={pdn['V']}, F={pdn['F']} exact match)"
        print(
            f"  [PASS] n={n:2d}: apex_V2z={float(q_val):.6f}->9 | "
            f"Sigma_zz/M_zz={float(ratio):.6f}->3/5{hull_note}"
        )


def main() -> None:
    t0 = time.perf_counter()
    verify_part1_analytic_certificates()
    verify_part2_t8_witnesses()
    verify_part3_control_polytopes()
    verify_part4_primal_sharpness_sequence()
    w24_sha = hashlib.sha256((HERE / "witness_t8_24_23.json").read_bytes()).hexdigest()
    w19_sha = hashlib.sha256((HERE / "witness_t8_19_34.json").read_bytes()).hexdigest()
    print(f"\nwitness_t8_24_23.json sha256: {w24_sha}")
    print(f"witness_t8_19_34.json sha256: {w19_sha}")
    print(
        f"ALL PAPER B EXACT RATIONAL VERIFICATIONS PASSED 100% in {time.perf_counter() - t0:.2f}s "
        f"(PYTHON {sys.version.split()[0]} STDLIB)!"
    )


if __name__ == "__main__":
    main()

