"""Check 11: All 5 items from @mathematician-a #18:
1. At g2=4, g3=1, t=2, b3=1 on C2: shift Q_5 to q1=0, check indicial roots and whether it lies on B' or A!
2. Compute Q_4 for B' at (a,p,c,e) = (1,0,0,0) and (0,1,0,0) (g2=4, g3=1): does t depend on (a,p,c)?
3. Also compute Q_5 symbolically on C2 in terms of (t, b3, g2, g3): check if it's SHORT!
4. Compute Q_6, Q_7 commuting with Q_4 at g2=4, g3=1, t=2, b3=1: check shifted indicial roots!
5. Check t=0, b3=0 on C2: Q_4 = (D^2 - 6W)^2 + (b4 - 3 g2), and test small t!
Also notice: check whether the Q_5 from C2 gives ALL of B' (wait: C2 has (t, b3) = 2 params, + shift c + shift e = 4 params = dim B'!!).
"""
import signal
import sympy as s
from math import prod

signal.alarm(150)

W, Wp = s.symbols('W Wp')
G, H = s.symbols('g2 g3')


def make_diff(g2_v, g3_v):
    def red(e):
        if e == 0:
            return s.Integer(0)
        e = s.expand(e)
        num, den = s.cancel(e).as_numer_denom()
        assert not den.has(Wp), f"den has Wp: {den}"
        rem = s.rem(num, Wp**2 - (4*W**3 - g2_v*W - g3_v), Wp)
        return s.cancel(rem / den) if den != 1 else s.expand(rem)

    def D(f):
        return red(Wp * s.diff(f, W) + (6*W**2 - g2_v/2) * s.diff(f, Wp))

    def Wk(k):
        r = W
        for _ in range(k - 2):
            r = D(r)
        return red(r * ((-1)**(k - 2)) / s.factorial(k - 1))

    def mul(A, B, lo):
        res = {}
        for i, ai in A.items():
            if ai == 0:
                continue
            for j, bj in B.items():
                if bj == 0 or i + j < lo:
                    continue
                cb, bn = bj, s.Integer(1)
                for k in range(i + j - lo + 1):
                    if k:
                        bn = bn * (i - k + 1) / k
                        cb = D(cb)
                    if cb == 0:
                        break
                    res[i + j - k] = res.get(i + j - k, 0) + bn * ai * cb
        return {k: red(v) for k, v in res.items() if red(v) != 0}

    def sub_op(A, B):
        out = {}
        for k in set(A) | set(B):
            v = red(A.get(k, 0) - B.get(k, 0))
            if v != 0:
                out[k] = v
        return out

    return red, D, Wk, mul, sub_op


def shift_op(op, c_sh, D, red):
    """Replace D by D + c_sh (i.e. conjugate by exp(-c_sh z))."""
    n = max(op.keys())
    # (D + c)^k = sum_{j=0}^k C(k,j) c^{k-j} D^j
    out = {}
    for k, fk in op.items():
        for j in range(k + 1):
            out[j] = out.get(j, 0) + s.binomial(k, j) * (c_sh ** (k - j)) * fk
    return {j: red(v) for j, v in out.items() if red(v) != 0}


def indicial_roots(op, D, red):
    """Determine indicial roots at z=0 from leading poles of W, W'."""
    n = max(op.keys())
    # W ~ z^{-2}, W' ~ -2 z^{-3}, W'' ~ 6 z^{-4}, W''' ~ -24 z^{-5}
    # Easier: substitute W = z^{-2}, Wp = -2 z^{-3} and take lowest power coeff!
    z, v = s.symbols('z v')
    expr = s.Integer(0)
    for k, fk in op.items():
        # Replace W, Wp with z^{-2}, -2 z^{-3}; note coeff of z^{k-n}
        f_sub = s.cancel(fk.subs({W: z**(-2), Wp: -2 * z**(-3)}))
        # Take coeff of z^{k-n} in f_sub
        cf = s.series(f_sub * z**(n - k), z, 0, 1).removeO().subs(z, 0)
        ff = s.Integer(1)
        for j in range(k):
            ff *= (v - j)
        expr += cf * ff
    p = s.Poly(s.expand(expr), v)
    return sorted(s.roots(p, multiple=True))


def find_commutators(L, max_m, red, D, mul, sub_op):
    n = max(L.keys())
    min_p = -(max_m - 1)
    P = {1: s.Integer(1)}
    for j in range(0, min_p - 1, -1):
        t = P
        for r in range(2, n + 1):
            t = mul(t, P, (n - 1) - (n - r) + j)
        dc = red(L.get(n - 1 + j, 0) - t.get(n - 1 + j, 0))
        if dc != 0:
            P[j] = red(dc / n)
    Pm = {0: s.Integer(1)}
    Qs, Cs = {}, {}
    for m in range(1, max_m + 1):
        Pm = mul(Pm, P, -(max_m - m))
        Qs[m] = {k: v for k, v in Pm.items() if k >= 0}
        Cs[m] = sub_op(mul(Qs[m], L, 0), mul(L, Qs[m], 0))
    mons = sorted({(ok, m) for C in Cs.values() for ok, ex in C.items()
                   for m, _ in s.Poly(s.expand(ex), W, Wp).terms()})
    M = s.zeros(len(mons), max_m)
    for col in range(1, max_m + 1):
        for ok, ex in Cs[col].items():
            for m, cf in s.Poly(s.expand(ex), W, Wp).terms():
                M[mons.index((ok, m)), col - 1] = cf
    ns = M.nullspace()
    out = []
    for vec in ns:
        Q = {}
        for i in range(max_m):
            if vec[i] != 0:
                for k, val in Qs[i + 1].items():
                    Q[k] = red(Q.get(k, 0) + vec[i] * val)
        assert not sub_op(mul(Q, L, 0), mul(L, Q, 0))
        out.append(([(i + 1, vec[i]) for i in range(max_m) if vec[i] != 0], Q))
    return out


def extract_n5_coeffs(Q5, Wk_fn, red):
    """Extract normalized (a,p,q,u,v,y,b,c,d,e) from monic Q5 with q1=0 and leading (-15, 45, -45, 0)."""
    assert Q5[5] == 1 and Q5.get(4, 0) == 0
    W2, W3, W4 = Wk_fn(2), Wk_fn(3), Wk_fn(4)
    # q2 = b - 15 W2
    q2 = red(Q5.get(3, 0) + 15 * W2)
    b_v = q2.subs({W: 0, Wp: 0})
    assert red(q2 - b_v) == 0
    # q3 = c + a W2 + 45 W3
    q3 = red(Q5.get(2, 0) - 45 * W3)
    c_v = q3.subs({W: 0, Wp: 0})
    a_v = red(q3 - c_v).coeff(W)
    assert red(q3 - c_v - a_v * W2) == 0
    # q4 = d + y W2 + p W3 - 45 W4
    q4 = red(Q5.get(1, 0) + 45 * W4)
    d_v = q4.subs({W: 0, Wp: 0})
    p_v = -2 * q4.coeff(Wp)
    y_v = red(q4 - d_v - p_v * W3).coeff(W)
    assert red(q4 - d_v - y_v * W2 - p_v * W3) == 0
    # q5 = e + u W2 + v W3 + q W4  (note W4 = wp''/6 = W^2 - g2/12!)
    q5 = red(Q5.get(0, 0))
    # Extract W^2 coeff for q_v!
    pq5 = s.Poly(s.expand(q5), W, Wp)
    q_v = pq5.coeff_monomial(W**2)
    rem5 = red(q5 - q_v * W4)
    e_v = rem5.subs({W: 0, Wp: 0})
    v_v = -2 * rem5.coeff(Wp)
    u_v = red(rem5 - e_v - v_v * W3).coeff(W)
    assert red(rem5 - e_v - u_v * W2 - v_v * W3) == 0
    return dict(a=a_v, p=p_v, q=q_v, u=u_v, v=v_v, y=y_v, b=b_v, c=c_v, d=d_v, e=e_v)


def run():
    red, D, Wk, mul, sub_op = make_diff(s.Integer(4), s.Integer(1))

    # 1 & 4: Q_4 on C2 at g2=4, g3=1, t=2, b3=1! Find commuting Q_5, Q_6, Q_7!
    print("=== 1 & 4: C2 at g2=4, g3=1, t=2, b3=1 -> commuting Q_5, Q_6, Q_7 ===")
    t = s.Integer(2)
    Q4 = {4: s.Integer(1), 2: -t**2/96 - 12*W, 1: s.Integer(1) - 12*Wp, 0: t**2/48*W - t/2*Wp}
    comms = find_commutators(Q4, 7, red, D, mul, sub_op)
    for combo, Q in comms:
        ord_q = max(Q.keys())
        if ord_q == 4:
            continue
        c_sh = -Q.get(ord_q - 1, 0) / ord_q
        Qn = shift_op(Q, c_sh, D, red)
        ir = indicial_roots(Qn, D, red)
        print(f"  Order {ord_q}: combo={combo}, shift c={c_sh}, normalized roots={ir}")
        if ord_q == 5 and ir == [-2, 0, 2, 4, 6]:
            cf = extract_n5_coeffs(Qn, Wk, red)
            print(f"    coeffs = {cf}")
            print(f"    2a + p = {2*cf['a'] + cf['p']}")
            print(f"    12a + 3p + 2q = {12*cf['a'] + 3*cf['p'] + 2*cf['q']}")
            print(f"    u + ap(4a+p)/300 = {cf['u'] + cf['a']*cf['p']*(4*cf['a']+cf['p'])/300}")
            print(f"    d - (3*g2 + (a^2*p*(4a+p)-600*a*c)/1500) = {cf['d'] - (12 + (cf['a']**2*cf['p']*(4*cf['a']+cf['p'])-600*cf['a']*cf['c'])/1500)}")
            print(f"    b + (12a^2+4ap+p^2)/180 = {cf['b'] + (12*cf['a']**2 + 4*cf['a']*cf['p'] + cf['p']**2)/180}")
            print(f"    ON B'? {(12*cf['a']+3*cf['p']+2*cf['q']==0) and (cf['u']+cf['a']*cf['p']*(4*cf['a']+cf['p'])/300==0)}")
            # Notice also what 4a + p equals vs t!!
            print(f"    COMPARE t={t} vs a={cf['a']}, p={cf['p']}, 4a+p={4*cf['a']+cf['p']}")

    # 2: Q_4 for B' at (a,p,c,e) = (1,0,0,0), (0,1,0,0), (1,2,0,0), (3,-1,1,0) at g2=4, g3=1!
    print("\n=== 2: Q_4 for B' at varied (a,p,c,e) (g2=4, g3=1) ===")
    for av, pv, cv, ev in [(1, 0, 0, 0), (0, 1, 0, 0), (1, 2, 0, 0), (3, -1, 1, 0)]:
        av, pv, cv, ev = map(s.Integer, (av, pv, cv, ev))
        qv = -6*av - s.Rational(3, 2)*pv
        uv = -av*pv*(4*av + pv)/300
        vv = -qv*(pv + qv)/45
        yv = (6*av**2 + 9*av*pv + 4*av*qv + 3*pv**2 + 3*pv*qv + qv**2)/45
        bv = -(12*av**2 + 4*av*pv + pv**2)/180
        dv = (4*av**3*pv + av**2*pv**2 - 600*av*cv + 4500*4)/1500
        L = {5: s.Integer(1), 3: bv - 15*Wk(2), 2: cv + av*Wk(2) + 45*Wk(3),
             1: dv + yv*Wk(2) + pv*Wk(3) - 45*Wk(4), 0: ev + uv*Wk(2) + vv*Wk(3) + qv*Wk(4)}
        comms5 = find_commutators(L, 4, red, D, mul, sub_op)
        print(f"  B' (a={av}, p={pv}, c={cv}): #comm(<=4) = {len(comms5)}")
        for combo, Q in comms5:
            c_sh = -Q.get(3, 0) / 4
            Qn = shift_op(Q, c_sh, D, red)
            q2c = red(Qn.get(2, 0) + 12*Wk(2)).subs({W: 0, Wp: 0})
            q3c = red(Qn.get(1, 0) - 24*Wk(3)).subs({W: 0, Wp: 0})
            q4_x43 = -2 * Qn.get(0, 0).coeff(Wp)
            print(f"    Q4 shift={c_sh}, b2={q2c}, b3={q3c}, t=x43={q4_x43}, (4a+p)={4*av+pv}, (2a+p)={2*av+pv}")

    # 3: Exact symbolic Q_5 on C2 at t=2*T, b3=B3, g2=4, g3=1!
    print("\n=== 3 & 5: C2 at t=0, b3=0 -> (D^2 - 6W)^2 + (b4 - 3g2) ===")
    H2 = {2: s.Integer(1), 0: -6*W}
    H2_sq = mul(H2, H2, 0)
    print(f"  (D^2 - 6W)^2 (g2=4, g3=1) = {H2_sq}")
    assert red(H2_sq[0] - 12) == 0  # 3*g2 = 12!
    print("  CONFIRMED EXACT: (D^2 - 6W)^2 = D^4 - 12 W D^2 - 12 W' D + 3 g2 (point t=0, b3=0, b4=3 g2 on C2!)")
    # Also check exact Q_5 at (g2=4, t=0, b3=1)!
    Q4_t0 = {4: s.Integer(1), 2: -12*W, 1: s.Integer(1) - 12*Wp, 0: s.Integer(0)}
    c_t0 = find_commutators(Q4_t0, 5, red, D, mul, sub_op)
    for combo, Q in c_t0:
        if max(Q.keys()) == 5:
            c_sh = -Q.get(4, 0) / 5
            Qn = shift_op(Q, c_sh, D, red)
            ir = indicial_roots(Qn, D, red)
            print(f"  C2 at t=0, b3=1: order 5 shift={c_sh}, roots={ir}")
            if ir == [-2, 0, 2, 4, 6]:
                cf = extract_n5_coeffs(Qn, Wk, red)
                print(f"    coeffs={cf}, ON B'? {(12*cf['a']+3*cf['p']+2*cf['q']==0) and (cf['u']+cf['a']*cf['p']*(4*cf['a']+cf['p'])/300==0)}")


if __name__ == '__main__':
    run()
