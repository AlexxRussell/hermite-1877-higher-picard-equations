"""Check 9:
1. Fixed truncation for L^{1/5} commutator check on generic B' point (n=5, (-2,0,2,4,6),
   (a,p,c,e)=(1,1,1,0), g2=4, g3=1): verify P^5==L and Q_5==L first, then find all
   commuting operators of order <= 10!
2. Check whether n=5, (-2,0,2,3,7) (B*=20) splits (linear elimination of b4, b5)!
"""
import signal
import sympy as s

signal.alarm(120)


def test_Bprime_comm():
    print("=== 1. Fixed B' commutator check (n=5, (-2,0,2,4,6), a=p=c=1, e=0, g2=4, g3=1) ===")
    W, Wp = s.symbols('W Wp')

    def red(expr):
        if expr == 0:
            return s.Integer(0)
        expr = s.expand(expr)
        num, den = s.cancel(expr).as_numer_denom()
        assert not den.has(Wp)
        if den == 1:
            return s.rem(num, Wp**2 - (4 * W**3 - 4 * W - 1), Wp)
        return s.cancel(s.rem(num, Wp**2 - (4 * W**3 - 4 * W - 1), Wp) / den)

    def D(f):
        return red(Wp * s.diff(f, W) + (6 * W**2 - 2) * s.diff(f, Wp))

    def W_k(k):
        res = W
        for _ in range(k - 2):
            res = D(res)
        return red(res * ((-1) ** (k - 2)) / s.factorial(k - 1))

    av, pv, cv, ev, g2v = s.Integer(1), s.Integer(1), s.Integer(1), s.Integer(0), s.Integer(4)
    qv = -6 * av - s.Rational(3, 2) * pv
    uv = -av * pv * (4 * av + pv) / 300
    vv = -qv * (pv + qv) / 45
    yv = (6*av**2 + 9*av*pv + 4*av*qv + 3*pv**2 + 3*pv*qv + qv**2) / 45
    bv = -(12*av**2 + 4*av*pv + pv**2) / 180
    dv = (4*av**3*pv + av**2*pv**2 - 600*av*cv + 4500*g2v) / 1500
    L = {
        5: s.Integer(1),
        3: bv - 15 * W_k(2),
        2: cv + av * W_k(2) + 45 * W_k(3),
        1: dv + yv * W_k(2) + pv * W_k(3) - 45 * W_k(4),
        0: ev + uv * W_k(2) + vv * W_k(3) + qv * W_k(4),
    }

    def mul_pdo(A, B, min_ord):
        res = {}
        for i, ai in A.items():
            if ai == 0:
                continue
            for j, bj in B.items():
                if bj == 0 or i + j < min_ord:
                    continue
                cur_bj = bj
                binom = s.Integer(1)
                for k in range(0, i + j - min_ord + 1):
                    if k > 0:
                        binom = binom * (i - k + 1) / k
                        cur_bj = D(cur_bj)
                    if cur_bj == 0:
                        break
                    r = i + j - k
                    res[r] = res.get(r, 0) + binom * ai * cur_bj
        return {r: red(v) for r, v in res.items() if red(v) != 0}

    def add_pdo(A, B, sgn=1):
        out = {}
        for k in set(A.keys()) | set(B.keys()):
            v = red(A.get(k, 0) + sgn * B.get(k, 0))
            if v != 0:
                out[k] = v
        return out

    # Need P = D + p_{-1} D^{-1} + ... + p_{-M} D^{-M}.
    # For P^m down to D^0: leading term of P is D, so (m-1) copies of D can pair with p_{-(m-1)} -> D^0.
    # For m <= 8, need p_j down to j = -7 (and to verify P^5 = L down to D^{-3}, need 4*1 + j >= -3 => j >= -7).
    max_m = 8
    min_p = -(max_m - 1)  # -7
    P = {1: s.Integer(1)}
    for j in range(0, min_p - 1, -1):
        # Need P^5 at order 4 + j; intermediate P^r needs order >= (4 + j) - (5 - r) = r - 1 + j
        t = P
        for r in range(2, 6):
            t = mul_pdo(t, P, r - 1 + j)
        dc = red(L.get(4 + j, 0) - t.get(4 + j, 0))
        if dc != 0:
            P[j] = red(dc / 5)
    # Verify P^5 == L down to D^{-3}
    t = P
    for r in range(2, 6):
        t = mul_pdo(t, P, r - 8)  # at r=5, min_ord = -3
    assert not add_pdo(t, L, -1), f"P^5 != L: {add_pdo(t, L, -1)}"
    print("  VERIFIED: P^5 == L down to D^{-3}!", flush=True)

    # Compute P^m down to D^{-(max_m - m)} so that P^{max_m} is exact down to D^0!
    Pm = {0: s.Integer(1)}
    comm_vecs = []
    mon_set = set()
    for m in range(1, max_m + 1):
        Pm = mul_pdo(Pm, P, -(max_m - m))
        Qm = {k: v for k, v in Pm.items() if k >= 0}
        if m == 5:
            assert not add_pdo(Qm, L, -1), "Q_5 != L!"
        Cm = add_pdo(mul_pdo(Qm, L, 0), mul_pdo(L, Qm, 0), -1)
        print(f"  m={m}: [Q_m, L]==0? {len(Cm)==0}  (nonzero orders: {sorted(Cm.keys())})", flush=True)
        vec = {}
        for ok, expr in Cm.items():
            pe = s.Poly(s.expand(expr), W, Wp)
            for mon, cf in pe.terms():
                vec[(ok, mon)] = cf
                mon_set.add((ok, mon))
        comm_vecs.append((m, vec))

    # Check nullspace of C_1 .. C_8! (Note C_5 = 0 gives trivial L; any other vector gives commuting Q of order != 5!)
    # Also note Q_m = (P^m)_+ for m=4,6,7,8: does ANY linear comb with L commute?
    # Note: keep only columns with m != 5 (and also keep columns in order 1..8)
    mon_list = sorted(mon_set)
    idx = {k: i for i, k in enumerate(mon_list)}
    M = s.zeros(len(mon_list), len(comm_vecs))
    for col, (m, vec) in enumerate(comm_vecs):
        for key, cf in vec.items():
            M[idx[key], col] = cf
    ns = M.nullspace()
    print(f"  Nullspace dim for orders 1..{max_m}: {len(ns)}")
    for v in ns:
        print("   ", [(i + 1, v[i]) for i in range(len(comm_vecs)) if v[i] != 0])
    # Note: for order 6, 7, 8, what about shifting Q_m by const * L (already in C_5=0) or lower Q_j (already in span of C_1..C_{m-1})!
    # Wait: what is the coeff of D^{m-1} in Q_m? It's 0 (since p_0=0); const * D^{m-5} L is m*L*... wait Q_m has leading coeff 1, so ALL commuting Q of order <= max_m lie in this nullspace!
    # Wait: what if rank-1 spectral curve has g=3 and semigroup <5, 6, 7, ...> or <5, 7, 8, ...> or <5, 8, 9, ...>?
    # If not found in <=8, check if C_m is small!


def test_n5_20237():
    print("\n=== 2. n=5, (-2,0,2,3,7) split check ===")
    from check1_low_orders import build_operator
    G, H = s.symbols('g2 g3')
    roots = (-2, 0, 2, 3, 7)
    _, b_vars, x_vars, F = build_operator(roots)
    x32, x42, x43, x52, x53, x54 = x_vars
    b2, b3, b4, b5 = b_vars
    sub = {}
    for k, var in [((2, 3), x32), ((0, 2), x53), ((0, 3), x52), ((-2, 0), x42)]:
        ex = s.expand(F[k].subs(sub, simultaneous=True))
        sub[var] = s.factor(-ex.subs(var, 0) / ex.coeff(var))
    # Eliminate b4 from F(-2,2) and F(3,7)
    f_b4_1 = s.expand(F[(-2, 2)].subs(sub, simultaneous=True))
    f_b4_2 = s.expand(F[(3, 7)].subs(sub, simultaneous=True))
    eq1 = s.factor(f_b4_2 / f_b4_2.coeff(b4) - f_b4_1 / f_b4_1.coeff(b4))
    print(f"  Eliminated b4 (F(3,7)-F(-2,2)): {eq1}")
    sub[b4] = s.cancel(-f_b4_1.subs(b4, 0) / f_b4_1.coeff(b4))
    # Eliminate b5 from F(-2,3) and F(2,7)
    f_b5_1 = s.expand(F[(-2, 3)].subs(sub, simultaneous=True))
    f_b5_2 = s.expand(F[(2, 7)].subs(sub, simultaneous=True))
    eq2 = s.factor(f_b5_2 / f_b5_2.coeff(b5) - f_b5_1 / f_b5_1.coeff(b5))
    print(f"  Eliminated b5 (F(2,7)-F(-2,3)): {eq2}")
    print(f"  GCD(eq1, eq2) = {s.factor(s.gcd(s.numer(eq1), s.numer(eq2)))}")
    # Check remaining F(-2,7) and F(0,7) after sub[b4] and sub[b5]!
    sub[b5] = s.cancel(-f_b5_1.subs(b5, 0) / f_b5_1.coeff(b5))
    print(f"  F(-2,7) factored: {[(s.Poly(fp, x43, x54).total_degree(), m) for fp, m in s.factor_list(s.numer(s.cancel(F[(-2,7)].subs(sub, simultaneous=True))))[1]]}")
    print(f"  F(0,7)  factored: {[(s.Poly(fp, x43, x54).total_degree(), m) for fp, m in s.factor_list(s.numer(s.cancel(F[(0,7)].subs(sub, simultaneous=True))))[1]]}")
    # Notice eq1 and eq2 are polynomials in (b2, b3, x43, x54)! Check degree in b2, b3!
    n1 = s.expand(s.numer(eq1))
    n2 = s.expand(s.numer(eq2))
    print(f"  eq1 deg_b2={s.Poly(n1,b2).degree() if n1.has(b2) else 0}, deg_b3={s.Poly(n1,b3).degree() if n1.has(b3) else 0}")
    print(f"  eq2 deg_b2={s.Poly(n2,b2).degree() if n2.has(b2) else 0}, deg_b3={s.Poly(n2,b3).degree() if n2.has(b3) else 0}")


if __name__ == '__main__':
    test_Bprime_comm()
    test_n5_20237()
