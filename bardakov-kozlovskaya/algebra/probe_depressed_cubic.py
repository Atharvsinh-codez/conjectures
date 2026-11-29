"""
Exact symbolic verification of Theorems 3.1, 3.2, 3.3, and 3.4:
  - Theorem 3.1: Depressed-Cubic Resultant (m = 1..6, both 3 nmid m and m = 3K).
  - Theorem 3.2: Half-Size Lucas-Chebyshev Resultant P_{2m}(1+q-p, q, p) = Res_u(L_{2m}(u)+u^{2m}-q, u^{2m}-p) (m = 1..6).
  - Theorem 3.3: Boundary c = 0 formula Q_0^{(2m)}(e1, e2) = (e1^2 - 4 e2)^m (m = 1..6).
  - Theorem 3.4: Exact trigonometric derivative identities and sign alternation of h_a(theta) and h_b(theta) (m = 1..12).
  - Intermediate peeling layer sign law for n = 4..24.
All checks use explicit nonzero-exit validation (active under `python -O`).
"""

from __future__ import annotations
import math
import mpmath as mp
import sympy as sp


def _check(cond: bool, msg: str = "") -> None:
    if not cond:
        raise SystemExit(f"VERIFICATION FAILED: {msg}" if msg else "VERIFICATION FAILED")


def poly_mul_xy(A, B):
    out = [0] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        if a:
            for j, b in enumerate(B):
                if b:
                    out[i + j] += a * b
    return out


def compute_p_n_fast(n: int):
    P = [None]
    for r in range(1, n + 1):
        P.append([n * math.comb(n * r, n * j) for j in range(r + 1)])
    E = [[1]]
    for d in range(1, n + 1):
        acc = [0] * (d + 1)
        for r in range(1, d + 1):
            prod = poly_mul_xy(P[r], E[d - r])
            if (r - 1) % 2 == 0:
                for idx, v in enumerate(prod):
                    acc[idx] += v
            else:
                for idx, v in enumerate(prod):
                    acc[idx] -= v
        for v in acc:
            _check(v % d == 0, f"Exact division failed at n={n}, d={d}")
        E.append([v // d for v in acc])

    def xy_to_sp(poly_xy):
        d = len(poly_xy) - 1
        rem = list(poly_xy)
        res = [0] * (d // 2 + 1)
        for b in range(d // 2 + 1):
            c = rem[b]
            res[b] = c
            if c:
                for r in range(d - 2 * b + 1):
                    rem[b + r] -= c * math.comb(d - 2 * b, r)
        _check(all(x == 0 for x in rem), f"Non-symmetric xy remainder at n={n}")
        return res

    F = [[(-1 if d % 2 else 1) * v for v in xy_to_sp(E[d])] for d in range(n, -1, -1)]
    coeffs = {}
    m = n
    c = 0
    bad_layers = 0
    while m >= 0:
        for k in range(m + 1):
            for b, val in enumerate(F[k]):
                want_pos = (((b + c) * (k + c + 1) + (k + c)) % 2) == 0
                if val == 0 or (val > 0) != want_pos:
                    bad_layers += 1
        row0 = list(F[0])
        for b, val in enumerate(row0):
            coeffs[(m - 2 * b, b, c)] = val
        for b, val in enumerate(row0):
            if not val:
                continue
            a = m - 2 * b
            for j in range(b + 1):
                bp = b - j
                vj = val * math.comb(b, j)
                for i in range(a + 1):
                    F[i + j][bp] -= vj * math.comb(a, i)
        if m < 3:
            break
        m_new = m - 3
        F = [[F[k + 1][bp + 1] for bp in range((m_new - k) // 2 + 1)] for k in range(m_new + 1)]
        m = m_new
        c += 1
    return coeffs, bad_layers


def main():
    print("=== 1. Intermediate peeling layer sign law (n = 4..24) ===")
    saved = {2: {(2, 0, 0): 1, (0, 1, 0): -4}}
    for n in range(4, 26, 2):
        coeffs, bad = compute_p_n_fast(n)
        saved[n] = coeffs
        _check(bad == 0, f"Peeling layer sign violation at n={n}: bad={bad}")
        if n <= 16 or n == 24:
            print(f"  n={n:2d}: bad_layers = {bad} PASS")

    print("\n=== 2. Exact SymPy check of Theorem 3.1 (Depressed-Cubic Resultant, m = 1..6) ===")
    u, U, e1, e2, eta, p, q = sp.symbols("u U e1 e2 eta p q")
    for m in range(1, 7):
        n = 2 * m
        coeffs = saved[n]
        P_target = sp.expand(sum(v * e1**a * e2**b * (eta**m) ** c for (a, b, c), v in coeffs.items()))
        Pi_u = sum(sp.Rational(2 * m, m - r) * sp.binomial(m - r, 2 * r) * u ** (m - 3 * r) * eta**r for r in range(m // 3 + 1))
        Sig_u = sum((-1) ** j * sp.Rational(m, m - j) * sp.binomial(2 * m - 2 * j, j) * u ** (2 * m - 3 * j) * eta**j for j in range((2 * m) // 3 + 1))
        if m % 3 != 0:
            res = sp.expand(sp.resultant(Pi_u - e1, Sig_u - e2, u))
            ok = sp.expand(res - P_target) == 0
            _check(ok, f"Theorem 3.1 failed at m={m}")
            print(f"  m={m} (n={n}, 3 nmid m): Res_u(Pi - e1, Sig - e2) == P_{n}(e1, e2, eta^{m}) PASS")
        else:
            K = m // 3
            Pi_U = sum(sp.Rational(2 * m, m - r) * sp.binomial(m - r, 2 * r) * U ** (K - r) * eta**r for r in range(K + 1))
            Sig_U = sum((-1) ** j * sp.Rational(m, m - j) * sp.binomial(2 * m - 2 * j, j) * U ** (2 * K - j) * eta**j for j in range(2 * K + 1))
            R_K = sp.expand(sp.resultant(Pi_U - e1, Sig_U - e2, U))
            R_poly = sp.Poly(R_K, eta)
            A0 = sum(c_ * eta**d_ for (d_,), c_ in R_poly.terms() if d_ % 3 == 0)
            A1 = sum(c_ * eta**d_ for (d_,), c_ in R_poly.terms() if d_ % 3 == 1)
            A2 = sum(c_ * eta**d_ for (d_,), c_ in R_poly.terms() if d_ % 3 == 2)
            prod3 = sp.expand(A0**3 + A1**3 + A2**3 - 3 * A0 * A1 * A2)
            ok = sp.expand(prod3 - P_target) == 0
            _check(ok, f"Theorem 3.1 (m=3K) failed at m={m}")
            print(f"  m={m} (n={n}, K={K}): prod_{{w^3=1}} R_K(e1, e2, w*eta) == P_{n}(e1, e2, eta^{m}) PASS")

    print("\n=== 3. Exact SymPy check of Theorem 3.2 (Half-Size Lucas-Chebyshev Resultant, m = 1..6) & Theorem 3.3 (c=0) ===")
    t = sp.Symbol("t")
    for m in range(1, 7):
        n = 2 * m
        coeffs = saved[n]
        # Theorem 3.3 check:
        for b in range(m + 1):
            _check(coeffs[(n - 2 * b, b, 0)] == ((-4) ** b) * math.comb(m, b), f"Theorem 3.3 failed at m={m}, b={b}")
        # Theorem 3.2 identity L_{2m}(t(1-t)) == t^{2m} + (1-t)^{2m} and Resultant check:
        L_2m = sum((-1) ** r * sp.Rational(n, n - r) * sp.binomial(n - r, r) * u**r for r in range(m + 1))
        _check(sp.expand(L_2m.subs(u, t * (1 - t)) - (t**n + (1 - t) ** n)) == 0, f"L_{n}(t(1-t)) identity failed")
        lhs = sp.expand(sum(v * (1 + q - p) ** a * q**b * p**c for (a, b, c), v in coeffs.items()))
        rhs = sp.expand(sp.resultant(L_2m + u**n - q, u**n - p, u))
        _check(sp.expand(lhs - rhs) == 0, f"Theorem 3.2 failed at m={m}")
        print(f"  m={m} (n={n}): Theorem 3.2 Lucas-Chebyshev resultant & Theorem 3.3 c=0 identity PASS")

    print("\n=== 4. Exact SymPy + 50-dps check of Theorem 3.4 (a=0 and b=0 critical-point sign alternation, m = 1..12) ===")
    th = sp.Symbol("th", real=True)
    m_sym = sp.Symbol("m", integer=True, positive=True)
    da = sp.trigsimp(
        sp.powsimp(
            sp.expand(
                (sp.diff(2 * sp.cos(2 * m_sym * th) / (2 * sp.cos(th)) ** (2 * m_sym), th)
                 - (-8 * m_sym * sp.sin((2 * m_sym - 1) * th) / (2 * sp.cos(th)) ** (2 * m_sym + 1)))
                * (2 * sp.cos(th)) ** (2 * m_sym + 1)
            ),
            force=True,
        )
    )
    db = sp.trigsimp(
        sp.powsimp(
            sp.expand(
                (sp.diff(2 * (2 * sp.cos(th)) ** (2 * m_sym) * sp.cos(2 * m_sym * th) + 1, th)
                 - (-8 * m_sym * (2 * sp.cos(th)) ** (2 * m_sym - 1) * sp.sin((2 * m_sym + 1) * th)))
                / (2 * sp.cos(th)) ** (2 * m_sym - 1)
            ),
            force=True,
        )
    )
    _check(da == 0 and db == 0, f"Theorem 3.4 trig derivative identity failed: da={da}, db={db}")
    mp.mp.dps = 50
    for m in range(1, 13):
        r_min = m - m // 3
        for r in range(r_min, m):
            th_r = r * mp.pi / (2 * m - 1)
            ha = 2 * mp.cos(2 * m * th_r) / (2 * mp.cos(th_r)) ** (2 * m) + 1
            exp_sgn = 1 if r % 2 == 0 else -1
            _check((1 if ha > 0 else -1) == exp_sgn, f"h_a sign alternation failed at m={m}, r={r}")
        for r in range(0, (2 * m) // 3 + 1):
            th_r = r * mp.pi / (2 * m + 1)
            hb = 2 * (2 * mp.cos(th_r)) ** (2 * m) * mp.cos(2 * m * th_r) + 1
            exp_sgn = 1 if r % 2 == 0 else -1
            _check((1 if hb > 0 else -1) == exp_sgn, f"h_b sign alternation failed at m={m}, r={r}")
    print("  Theorem 3.4 trig derivatives & critical-point sign alternation (m = 1..12) PASS")
    print("\nALL THEOREM 3.1-3.4 EXACT SYMBOLIC & BOUNDARY CHECKS PASSED.")


if __name__ == "__main__":
    main()
