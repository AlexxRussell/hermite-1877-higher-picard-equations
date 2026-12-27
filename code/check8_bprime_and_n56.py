"""Check 8:
1. n=5, (-2,0,2,4,6), generic point on B' ((a,p,c,e)=(1,1,1,0), g2=4, g3=1):
   Check commuting operator orders <= 12 via L^{1/5}!
2. n=5 other m=2 rows: (-2,1,2,3,6), (-2,0,2,3,7), (-2,0,1,4,7): quick fibre factorization check!
3. n=6 (-2,0,2,3,5,7): quick structure check of first-band obstructions (and does it split?).
"""
import signal
import sympy as s
from math import prod
from functools import lru_cache
from itertools import product

signal.alarm(180)


def test_Bprime_commutator():
    print("=== 1. Commutator orders <= 12 for generic B' point (n=5, (-2,0,2,4,6), a=p=c=1, e=0, g2=4, g3=1) ===")
    W, Wp = s.symbols('W Wp')

    def red(expr):
        if expr == 0:
            return s.Integer(0)
        expr = s.expand(expr)
        num, den = s.cancel(expr).as_numer_denom()
        assert not den.has(Wp), f"den has Wp: {den}"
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

    # Generic B' point: a=1, p=1, c=1, e=0, g2=4, g3=1
    av, pv, cv, ev, g2v = s.Integer(1), s.Integer(1), s.Integer(1), s.Integer(0), s.Integer(4)
    qv = -6 * av - s.Rational(3, 2) * pv
    uv = -av * pv * (4 * av + pv) / 300
    vv = -qv * (pv + qv) / 45
    yv = (6*av**2 + 9*av*pv + 4*av*qv + 3*pv**2 + 3*pv*qv + qv**2) / 45
    bv = -(12*av**2 + 4*av*pv + pv**2) / 180
    dv = (4*av**3*pv + av**2*pv**2 - 600*av*cv + 4500*g2v) / 1500
    print(f"  Point: b={bv}, c={cv}, d={dv}, e={ev}, a={av}, y={yv}, p={pv}, u={uv}, v={vv}, q={qv}")

    # Test with simpler scale? No, exact QQ polynomials in W, Wp are super fast!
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

    # Compute P = L^{1/5} down to D^{-6} (enough for Q_m up to m = 10, since P^{10} only needs p_{-8} for D^0; actually for m=8 needs p_{-6}!)
    min_o = -7
    P = {1: s.Integer(1)}
    for j in range(0, min_o - 1, -1):
        t = P
        for _ in range(4):
            t = mul_pdo(t, P, 4 + j)
        dc = red(L.get(4 + j, 0) - t.get(4 + j, 0))
        if dc != 0:
            P[j] = red(dc / 5)
    print("  P = L^{1/5} computed down to D^{-7}!")

    # Compute Q_m = (P^m)_+ and [Q_m, L] for m = 1..9 (note m=4, 6, 7, 8, 9: rank 1 g=3 has gaps {1,2,3} or {1,2,4} so orders 4, 6, 7, 8!)
    Pm = {0: s.Integer(1)}
    comm_vecs = []
    mon_set = set()
    for m in range(1, 10):
        Pm = mul_pdo(Pm, P, 0)
        Qm = {k: v for k, v in Pm.items() if k >= 0}
        Cm = add_pdo(mul_pdo(Qm, L, 0), mul_pdo(L, Qm, 0), -1)
        is_z = (len(Cm) == 0)
        print(f"  m={m}: [Q_m, L]==0? {is_z}  (nonzero orders: {sorted(Cm.keys())})", flush=True)
        vec = {}
        for ok, expr in Cm.items():
            pe = s.Poly(s.expand(expr), W, Wp)
            for mon, cf in pe.terms():
                vec[(ok, mon)] = cf
                mon_set.add((ok, mon))
        comm_vecs.append((m, vec))

    mon_list = sorted(mon_set)
    idx = {k: i for i, k in enumerate(mon_list)}
    M = s.zeros(len(mon_list), len(comm_vecs))
    for col, (m, vec) in enumerate(comm_vecs):
        for key, cf in vec.items():
            M[idx[key], col] = cf
    ns = M.nullspace()
    print(f"  Nullspace dim for orders 1..9 (incl. m=5): {len(ns)}")
    for v in ns:
        print("   ", [(i + 1, v[i]) for i in range(len(comm_vecs)) if v[i] != 0])


def test_n6_example():
    """Check n=6, s=(-2,0,2,3,5,7), first few Schur entries and Kostka count."""
    print("\n=== 2. n=6, s=(-2,0,2,3,5,7) ===")
    roots = (-2, 0, 2, 3, 5, 7)
    assert sum(roots) == 6 * 5 // 2
    @lru_cache(None)
    def chains(row):
        if len(row) == 1:
            return int(row == (0,))
        k = len(row) - 1
        return sum(chains(t) for t in product(*(range(x0, x1) for x0, x1 in zip(row, row[1:])))
                   if sum(t) == k * (k - 1) // 2)
    print(f"  B* (Kostka) = {chains(roots)}")
    from check1_low_orders import build_operator
    c_top, b_vars, x_vars, F = build_operator(roots)
    print(f"  top={c_top}, #x_vars={len(x_vars)}, #F={len(F)}")
    for k, v in sorted(F.items()):
        if k[1] - k[0] <= 3 and v != 0:
            print(f"  F{k} = {s.factor(v)}")


def test_n5_split_checks():
    """Check if (-2,0,2,3,7) splits! Eliminate linear vars from F(-2,0), F(0,2), F(0,3), F(2,3) and inspect rest!"""
    print("\n=== 3. n=5, (-2,0,2,3,7) elimination check (B*=20) ===")
    from check1_low_orders import build_operator
    G, H = s.symbols('g2 g3')
    roots = (-2, 0, 2, 3, 7)
    c_top, b_vars, x_vars, F = build_operator(roots)
    # x_vars = [x32, x42, x43, x52, x53, x54]
    x32, x42, x43, x52, x53, x54 = x_vars
    b2, b3, b4, b5 = b_vars
    # Solve the 4 linear eqs: F(2,3) for x32, F(0,2) for x53, F(0,3) for x52, F(-2,0) for x42
    sub = {}
    for k, var in [((2, 3), x32), ((0, 2), x53), ((0, 3), x52), ((-2, 0), x42)]:
        ex = s.expand(F[k].subs(sub, simultaneous=True))
        cf = s.expand(ex.coeff(var))
        assert cf != 0 and cf.is_Number, f"non-num coeff at {k}, {var}: {cf}"
        sub[var] = s.factor(-ex.subs(var, 0) / cf)
        print(f"  {var} = {sub[var]}")
    # Print remaining 6 entries (factored!)
    for k, v in sorted(F.items()):
        if k in ((2, 3), (0, 2), (0, 3), (-2, 0)):
            continue
        rem = s.expand(v.subs(sub, simultaneous=True))
        if rem == 0:
            print(f"  F{k} == 0!")
        else:
            fac = s.factor(rem)
            print(f"  F{k}: deg_b4={s.Poly(rem,b4).degree() if rem.has(b4) else 0}, deg_b5={s.Poly(rem,b5).degree() if rem.has(b5) else 0}, factors={[(s.Poly(fp, x43, x54).total_degree(), m) for fp, m in s.factor_list(rem)[1]]}")
            if k[1] - k[0] <= 5:
                print(f"    expr = {fac}")


if __name__ == '__main__':
    test_Bprime_commutator()
    test_n5_split_checks()
    test_n6_example()
