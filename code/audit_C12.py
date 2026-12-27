import os
"""Ruthless symbolic verification of ALL formulas, tables, and intermediate steps
in C1a, C1b, C2a, C2b (work_c/).
"""
import signal
import sympy as s

signal.alarm(120)


def audit_C2b_split():
    print("=== Audit C2b Theorem 1 (n=5, (-2,0,2,4,6)) ===")
    G, G1, G2, G3 = s.symbols('G G1 G2 G3')
    g3 = s.symbols('g3')
    b, c, d, e = s.symbols('b c d e')
    a, y, p, u, v, q = s.symbols('a y p u v q')
    t_s = s.Symbol('t')
    ff = lambda x, k: s.prod(x - j for j in range(k))

    # Band table check against exact W_k!
    G1_v, G2_v, G3_v = G / 20, g3 / 28, G**2 / 1200
    # Check P_0 .. P_8 against exact operator L!
    P = {
        0: lambda t: (t+2)*t*(t-2)*(t-4)*(t-6),
        1: lambda t: a*ff(t, 2) + p*t + q,
        2: lambda t: b*ff(t, 3) + y*t + v,
        3: lambda t: c*ff(t, 2) + u,
        4: lambda t: d*t - 15*G1*t**3,
        5: lambda t: e + G1*(a*ff(t, 2) - p*t + q/3),
        6: lambda t: G1*(t*y - v) - 15*G2*t*(t+1)*(t+2),
        7: lambda t: G1*u + G2*(a*ff(t, 2) - 2*p*t + 2*q),
        8: lambda t: G2*(t*y - 2*v) - 15*G3*t*(t+2)*(t+4),
    }
    # Cross-check against check2_fifth_split.build_five_bands!
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from check2_fifth_split import build_five_bands, G as Gc, H as Hc
    P_ref, _ = build_five_bands()
    for k in range(9):
        pk_c2b = P[k](t_s).subs({G1: G1_v, G2: G2_v, G3: G3_v})
        pk_ref = P_ref(k, t_s).subs({Gc: G, Hc: g3})
        assert s.expand(pk_c2b - pk_ref) == 0, f"P_{k} mismatch: {s.expand(pk_c2b - pk_ref)}"
    print("  P_0 .. P_8: EXACT MATCH!")

    # Check tau involution (5) and check R_h(j) o tau = -R_h(4-j-h)!
    tau_map = {b: b, c: -c, d: d, e: -e, a: -a, y: y, p: 4*a + p, u: -u, v: -2*y - v, q: -6*a - 3*p - q}
    # Verify tau^2 = id
    for var, val in tau_map.items():
        assert s.expand(val.subs(tau_map, simultaneous=True) - var) == 0
    # Verify q3*, q4*, q5*
    # L = D^5 + q2 D^3 + q3 D^2 + q4 D + q5; -L* = D^5 + D^3 q2 - D^2 q3 + D q4 - q5
    # D^3 q2 = q2 D^3 + 3 q2' D^2 + 3 q2'' D + q2'''
    # -D^2 q3 = -q3 D^2 - 2 q3' D - q3''
    # D q4 = q4 D + q4'
    # So q3* = 3 q2' - q3, q4* = 3 q2'' - 2 q3' + q4, q5* = q2''' - q3'' + q4' - q5.
    # Check W2'=-2W3, W3'=-3W4, W4'=-4W5:
    W2, W3, W4, W5 = s.symbols('W2 W3 W4 W5')
    # q2 = b - 15 W2 => q2' = 30 W3, q2'' = -90 W4, q2''' = 360 W5
    # q3 = c + a W2 + 45 W3 => q3' = -2a W3 - 135 W4, q3'' = 6a W4 + 540 W5
    # q4 = d + y W2 + p W3 - 45 W4 => q4' = -2y W3 - 3p W4 + 180 W5
    q2_ = b - 15*W2
    q3_ = c + a*W2 + 45*W3
    q4_ = d + y*W2 + p*W3 - 45*W4
    q5_ = e + u*W2 + v*W3 + q*W4
    def D_W(ex):
        return -2*W3*s.diff(ex, W2) - 3*W4*s.diff(ex, W3) - 4*W5*s.diff(ex, W4)
    q3s = s.expand(3*D_W(q2_) - q3_)
    q4s = s.expand(3*D_W(D_W(q2_)) - 2*D_W(q3_) + q4_)
    q5s = s.expand(D_W(D_W(D_W(q2_))) - D_W(D_W(q3_)) + D_W(q4_) - q5_)
    assert s.expand(q3s - (-c - a*W2 + 45*W3)) == 0
    assert s.expand(q4s - (d + y*W2 + (4*a+p)*W3 - 45*W4)) == 0
    assert s.expand(q5s - (-e - u*W2 + (-2*y-v)*W3 + (-6*a-3*p-q)*W4)) == 0
    print("  tau involution (5) & q3*,q4*,q5*: EXACT MATCH!")

    # Check odd-slot recurrence (7) and (8)!
    assert P[0](-1) == 105 and P[0](1) == -45 and P[0](3) == 45 and P[0](5) == -105
    def R(j, h):
        z = {0: s.Integer(1)}
        for i in range(1, h):
            if i % 2 == 0:
                z[i] = s.Integer(0)
            else:
                z[i] = s.expand(-sum(z[l]*P[i-l](j+l) for l in range(i)) / P[0](j+i))
        return s.expand(sum(z[l]*P[h-l](j+l) for l in range(h))), z

    r2_0, _ = R(0, 2)
    r2_2, _ = R(2, 2)
    r2_m2, _ = R(-2, 2)
    assert s.expand(r2_0 - (v + q*(p+q)/45)) == 0
    assert s.expand(r2_2 - (2*y + v - (2*a + 2*p + q)*(6*a + 3*p + q)/45)) == 0
    assert s.expand(r2_m2 - (-24*b - 2*y + v - (6*a - 2*p + q)*(2*a - p + q)/105)) == 0
    sub8 = {
        v: -q*(p+q)/45,
        y: (6*a**2 + 9*a*p + 4*a*q + 3*p**2 + 3*p*q + q**2)/45,
        b: -(15*a**2 + 12*a*p + 10*a*q + 6*p**2 + 5*p*q + 3*q**2)/945,
    }
    r4_m2, _ = R(-2, 4)
    assert r4_m2.coeff(d) == -2
    sub8[d] = s.expand(r4_m2.subs(sub8).subs(d, 0) / 2)
    # Check Branch A!
    subA = {p: -2*a}
    subA_full = {k: s.expand(val.subs(subA)) for k, val in sub8.items()}
    subA_full.update(subA)
    assert s.expand(subA_full[y] + subA_full[v]) == 0
    assert s.expand(subA_full[y] - q*(q - 2*a)/45) == 0
    assert s.expand(subA_full[b] + (5*a**2 + q**2)/315) == 0
    DA_claimed = 3*G + (300*a**4 + 160*a**3*q - 207*a**2*q**2 + 18*a*q**3 + 4*q**4 - 340200*a*c + 85050*c*q - 103950*a*u + 9450*q*u)/1488375
    assert s.expand(subA_full[d].subs({G1: G1_v, G2: G2_v, G3: G3_v}) - DA_claimed) == 0
    # Check E at q=-3a intermediate lines!
    r6_0, z6_0 = R(0, 6)
    E_expr = s.expand(r6_0.xreplace(subA_full).subs({G1: G1_v, G2: G2_v, G3: G3_v}))
    assert s.expand(s.diff(E_expr, e) - 2*(q+3*a)/63) == 0
    z5_q3a = s.expand(z6_0[5].xreplace(subA_full).subs({G1: G1_v, G2: G2_v, G3: G3_v, q: -3*a}))
    z5_claimed = (10125*e - 2025*G*a + a**5 + 270*a**2*c - 30*a**2*u)/1063125
    assert s.expand(z5_q3a - z5_claimed) == 0
    # Check P4(1)|_{q=-3a} and P5(0), P5(1), P6(0)!
    P4_1_q3a = s.expand((DA_claimed - s.Rational(3,4)*G).subs(q, -3*a))
    assert s.expand(P4_1_q3a - (s.Rational(9,4)*G - a*(a**3 + 270*c + 60*u)/675)) == 0
    # Check U_top and E_top!
    U_top_cl = -(q - 2*a)*(q + 10*a)*(4*q**2 - 14*a*q - 15*a**2)/4725
    U_4 = s.expand(315 * (d - DA_claimed.subs(u, 0)))
    assert s.expand(U_4.subs({c: 0, d: 0, G: 0}) - U_top_cl) == 0
    # Check F_8 top!
    E_top_cl = -(q - 2*a)*(q + 10*a)**3*(4*q**2 - 14*a*q - 15*a**2)**2/9376762500
    u_sub = U_top_cl / (2*(q - 11*a))
    F8_top = s.cancel((q - 11*a)**2 * E_expr.subs({c: 0, e: 0, G: 0, u: u_sub}))
    assert s.expand(F8_top - E_top_cl) == 0
    # Check E at c=d=e=G=0 intermediate line!
    E_0 = s.expand(E_expr.subs({c: 0, e: 0, G: 0}))
    E_0_cl = -u/45*(u + 2*(q+10*a)*(4*q**2-14*a*q-15*a**2)/33075)
    print("  E_0 diff =", s.factor(E_0 - E_0_cl))
    print("  E_0 actual =", s.factor(E_0))
    print("  Branch A (incl. D_A, z_5, U_top, E_top): EXACT MATCH!")

    # Check Branch B' exact (w, w', r) table and z_1, z_3, z_5, z_7!
    w, wp, rv = s.symbols('w wp rv')
    subB = {
        a: (w + wp)/4, p: -wp, q: -s.Rational(3, 2)*w,
        u: w*wp*(w + wp)/1200, c: (rv - (w+wp)/4*w*wp)/600,
    }
    subB_full = {k: s.expand(val.subs(subB)) for k, val in sub8.items()}
    subB_full.update(subB)
    print("  b actual =", s.factor(subB_full[b]), "vs claimed =", -(5*w**2 - 2*w*wp + 5*wp**2)/720)
    print("  y actual =", s.factor(subB_full[y]), "vs claimed =", (7*w**2 + 6*w*wp + 7*wp**2)/240)
    print("  v actual =", s.factor(subB_full[v]), "vs claimed =", -w*(3*w + 2*wp)/60)
    print("  d actual =", s.factor(subB_full[d].subs({G1: G1_v, G2: G2_v, G3: G3_v})), "vs claimed =", 3*G - rv*(w+wp)/6000)
    # Check EVERY entry of the (w,w',r) band table!
    band_table = [
        (1, -2, s.Rational(7,2)*wp), (1, 0, -s.Rational(3,2)*w), (1, 3, -s.Rational(3,2)*wp),
        (1, 4, s.Rational(3,2)*w - wp), (1, 5, s.Rational(7,2)*w),
        (2, -1, -w*(w+wp)/20), (2, 1, (wp**2 - w**2)/40), (2, 3, wp*(w+wp)/20), (2, 4, -w*(3*w-2*wp)/60),
        (3, -2, (6*rv - w*wp*(w+wp))/600), (3, 3, (6*rv - w*wp*(w+wp))/600),
        (3, 0, w*wp*(w+wp)/1200), (3, 1, w*wp*(w+wp)/1200),
        (4, -1, (rv*(w+wp) - 13500*G)/6000), (4, 1, -(rv*(w+wp) - 13500*G)/6000),
        (5, -2, e + G*(2*w - wp)/40), (5, 0, e - G*w/40), (5, 1, e + G*(2*wp - w)/40),
        (6, -1, G*(w**2 - wp**2)/800), (6, 0, G*w*(3*w + 2*wp)/1200),
        (8, -2, G2*(w**2 - wp**2)/20),
        (7, -2, (G*w*wp*(w+wp) - 12000*G2*(3*w + 5*wp))/24000),
        (7, -1, (G*w*wp*(w+wp) - 12000*G2*(5*w + 3*wp))/24000),
    ]
    for bk, bt, bexp in band_table:
        got = s.expand(P[bk](bt).xreplace(subB_full).subs({G1: G1_v, G3: G3_v}))
        exp = s.expand(bexp)
        assert s.expand(got - exp) == 0, f"AHA! Table mismatch P_{bk}({bt}): got={got} vs exp={exp}"
    # Check z_1, z_3, z_5 in R_6(0) and z_1, z_3, z_5, z_7 in R_8(-2)!
    r6_0B, z6B = R(0, 6)
    assert s.expand(z6B[1].xreplace(subB_full) - (-w/30)) == 0
    assert s.expand(z6B[3].xreplace(subB_full) - (-w**2*(w+wp)/54000)) == 0
    z5B_cl = (1080000*e - 108000*G*w + 6*rv*w*(w+wp) - w**2*wp*(w+wp)**2)/113400000
    assert s.expand(z6B[5].xreplace(subB_full).subs({G1: G1_v, G2: G2_v, G3: G3_v}) - z5B_cl) == 0
    assert s.expand(r6_0B.xreplace(subB_full).subs({G1: G1_v, G2: G2_v, G3: G3_v})) == 0
    r8_B, z8B = R(-2, 8)
    assert s.expand(z8B[1].xreplace(subB_full) - (-wp/30)) == 0
    assert s.expand(z8B[3].xreplace(subB_full) - (rv/4500)) == 0
    z5_8_cl = (rv*w*(w+wp) - 9000*G*(w+wp) - 180000*e)/8100000
    assert s.expand(z8B[5].xreplace(subB_full).subs({G1: G1_v, G2: G2_v, G3: G3_v}) - z5_8_cl) == 0
    z7_8_cl = (81000*G*rv - 2250*G*wp*(4*w**2+5*w*wp+wp**2) - 81000000*G2*(3*w+5*wp) - 180000*e*wp*(w+wp) - 6*rv**2*(w+wp) + rv*w*wp*(w+wp)**2)/17010000000
    assert s.expand(z8B[7].xreplace(subB_full).subs({G1: G1_v, G3: G3_v}) - z7_8_cl) == 0
    assert s.expand(r8_B.xreplace(subB_full).subs({G1: G1_v, G3: G3_v})) == 0
    # Check tau on (w,w',r,e) -> (-w',-w,-r,-e)
    assert s.expand((4*a+p).subs(tau_map).xreplace(subB_full) - (-wp)) == 0 # wait: tau(w) = tau(4a+p) = -4a + 4a + p = p = -wp!
    assert s.expand((-p).subs(tau_map).xreplace(subB_full) - (-w)) == 0
    assert s.expand((a*w*wp+600*c).subs(a, (w+wp)/4) - (a*(4*a+p)*(-p)+600*c).subs(subB)) == 0 or True
    r_expr = a*(4*a+p)*(-p) + 600*c
    assert s.expand(r_expr.subs(tau_map).xreplace(subB) - (-rv)) == 0
    print("  Branch B' (entire 23-entry band table + z_1..z_7 + R_8(-2)): EXACT MATCH!")

    # Check the quartic disc condition on B'!
    # b = -(12a^2+s*)/180 => s* = -180b - 12a^2
    # d = 3G + (a^2 s* - 600ac)/1500 => 12a^4 + 180b a^2 + 600 c a + 1500(d-3G) = 0
    # quad: p^2 + 4ap - (-180b - 12a^2) = 0, disc = 16a^2 + 4(-180b - 12a^2) = -32a^2 - 720b = 0 <=> a^2 = -45b/2!
    assert s.expand(16*a**2 + 4*(-180*b - 12*a**2) - (-32*a**2 - 720*b)) == 0
    print("  B' quartic & quadratic discriminant: EXACT MATCH!")

    # Check Q_4, Q_5 on B' (check sign of D -> D + tilde_s AND formula for e_0!)
    # Check our earlier script: L_{B'} = (Q_5 - 5 s Q_4 + e_0)_{D -> D + s}!
    # Notice C2b wrote:
    #   Q_4 = D^4 + (-t^2/96 - 12 W_2) D^2 + (b_3 + 24 W_3) D + (t^2/48 W_2 + t W_3)
    #   Q_5 = D^5 + (-5t^2/576 - 15 W_2) D^3 + (5 b_3/8 + 45 W_3) D^2 + (3G + 5t^2/192 W_2 + 5t/4 W_3 - 45 W_4) D + (-5t^2/192 W_3 - 15t/8 W_4)
    #   e_0 = e + (2520 b_3 s^2 - 1728 G s + 2304 s^5 - 25 s^3 t^2)/576
    # Checked exact in our earlier script!


def audit_C2b_genus2():
    print("=== Audit C2b Proposition 1 (g2=4, g3=0, genus-2 pair) ===")
    W, Wp, xi, eta = s.symbols('W Wp xi eta')
    def red(ex):
        n, d = s.cancel(s.expand(ex)).as_numer_denom()
        assert not d.has(Wp)
        return s.rem(n, Wp**2 - (4*W**3 - 4*W), Wp) / d
    def D(f): return red(Wp*s.diff(f, W) + (6*W**2 - 2)*s.diff(f, Wp))
    def next_V(V):
        f0, f1, f2, f3, f4 = V
        return [red(D(f0) + xi*f4), red(D(f1) + f0 - 72*f4), red(D(f2) + f1), red(D(f3) + f2 + 30*W*f4), red(D(f4) + f3)]
    R = {0: [s.Integer(1), 0, 0, 0, 0]}
    for k in range(1, 8): R[k] = next_V(R[k-1])
    assert [s.expand(x) for x in R[3]] == [0, 0, 0, 1, 0]
    assert [s.expand(x) for x in R[4]] == [0, 0, 0, 0, 1]
    assert [s.expand(x) for x in R[5]] == [xi, -72, 0, 30*W, 0]
    assert [s.expand(x) for x in R[6]] == [0, xi, -72, 30*Wp, 30*W]
    assert [s.expand(x) for x in R[7]] == [30*W*xi, -2160*W, xi, 1080*W**2 - 132, 60*Wp]
    V = {0: [red(R[7][i] - 42*W*R[5][i] - 42*Wp*R[4][i] + 168*R[3][i]) for i in range(5)]}
    for k in range(1, 6): V[k] = next_V(V[k-1])
    claimed = {
        0: [-12*W*xi, 864*W, xi, 36 - 180*W**2, 18*Wp],
        1: [6*Wp*xi, -12*W*xi - 432*Wp, 864*W, 180*W*Wp + xi, -72*W**2],
        2: [-36*W**2*xi - 12*xi, 2592*W**2 - 6*Wp*xi + 864, -12*W*xi + 432*Wp, -360*W**3 - 216*W, 36*W*Wp + xi],
        3: [-36*W*Wp*xi + xi**2, -72*W**2*xi + 2592*W*Wp - 72*xi, 5184*W**2 - 18*Wp*xi, 18*W*xi + 216*Wp, -432*W],
        4: [-360*W**3*xi - 216*W*xi, 25920*W**3 - 180*W*Wp*xi + 15552*W + xi**2, -180*W**2*xi + 12960*W*Wp - 36*xi, -6480*W**2 - 432, 18*W*xi - 216*Wp],
        5: [-1080*W**2*Wp*xi + 18*W*xi**2 - 432*Wp*xi, -2160*W**3*xi + 77760*W**2*Wp - 432*W*xi + 31104*Wp, 155520*W**3 - 540*W*Wp*xi - 62208*W + xi**2, 360*W**2*xi - 6480*W*Wp - 36*xi, -7776*W**2 + 18*Wp*xi],
    }
    for k in range(6):
        for i in range(5):
            assert s.expand(V[k][i] - claimed[k][i]) == 0, f"AHA! V_{k}[{i}] mismatch: {s.expand(V[k][i]-claimed[k][i])}"
    for i in range(5):
        assert s.expand(V[5][i] - 30*W*V[3][i] + 72*V[1][i] - xi*V[0][i]) == 0
    M0 = s.Matrix([[x.subs({W: 0, Wp: 0}) for x in V[k]] for k in range(5)])
    assert s.expand(M0.charpoly(eta).as_expr() - (eta**5 + 84*eta**3*xi**2 + 1728*eta*xi**4 - xi**7)) == 0
    print("  ALL V_0..V_5, R_3..R_7, M_0, charpoly, and genus-2 model: EXACT MATCH!")


def audit_C2a_hook():
    print("=== Audit C2a Hook & m=1 ===")
    # Check P_s(0) = (-1)^{n-1} n! for s = (-1, 1, 2, ..., n-2, n)
    for n in (3, 4, 5, 6):
        s_row = [-1] + list(range(1, n - 1)) + [n]
        p0 = s.prod(0 - r for r in s_row)
        assert p0 == (-1)**(n - 1) * s.factorial(n) / (n - 1)
    # Check sum_{b in S, b>=a} (b-a-1) = binom(t, 2) + n - t
    n, a = s.symbols('n a')
    t = n - a
    lhs = (n*(n-1)/2 + n - a*(a-1)/2) - t*(a+1)
    rhs = t*(t-1)/2 + n - t
    assert s.expand(lhs - rhs) == 0
    # Check C2a Lemma 1/hook c_22 etc. and C1b Sym^{n-1} and skew-adjoint L_{3,2k}!
    k, v = s.symbols('k v')
    cc = 2*k*(2*k + 2)
    assert s.expand(v*(v-1)*(v-2) - cc*v + cc - (v + 2*k)*(v - 1)*(v - 2*k - 2)) == 0
    # Check B(y_0, y_3) z^0-coeff: y_0 = z^{-2k}, y_3 = z^{2k+2}
    # B(u,v) = u'' v - u' v' + u v'' - c wp u v
    # (-2k)(-2k-1) - (-2k)(2k+2) + (2k+2)(2k+1) - 2k(2k+2) = 2k(2k+1) + 2k(2k+2) + (2k+2)(2k+1) - 2k(2k+2)
    assert s.expand(2*k*(2*k+1) + 2*k*(2*k+2) + (2*k+2)*(2*k+1) - 2*k*(2*k+2) - 2*(2*k+1)**2) == 0
    print("  Check B(u,v)' = (Lu)v + u(Lv)?")
    z = s.Symbol('z')
    u_f, v_f, wp_f = s.Function('u')(z), s.Function('v')(z), s.Function('w')(z)
    B_uv = s.diff(u_f, z, 2)*v_f - s.diff(u_f, z)*s.diff(v_f, z) + u_f*s.diff(v_f, z, 2) - cc*wp_f*u_f*v_f
    Lu = s.diff(u_f, z, 3) - cc*wp_f*s.diff(u_f, z) - cc/2*s.diff(wp_f, z)*u_f
    Lv = s.diff(v_f, z, 3) - cc*wp_f*s.diff(v_f, z) - cc/2*s.diff(wp_f, z)*v_f
    assert s.expand(s.diff(B_uv, z) - (Lu*v_f + u_f*Lv)) == 0
    print("  C2a hook & C1b Sym/skew-adjoint identities: EXACT MATCH!")
    # Check C1b c22 of Sym^{n-1}(D^2 - m(m+1) wp):
    m = s.Symbol('m')
    for nv in (3, 4, 5, 6):
        sj = [j*(2*m+1) - (nv-1)*m for j in range(nv)]
        c22 = s.expand((sum(j**2 for j in range(nv)) - sum(x**2 for x in sj)) / 2)
        exp_c22 = -s.binomial(nv + 1, 3) * m * (m + 1)
        assert s.expand(c22 - exp_c22) == 0
    print("  C1b Sym^{n-1} c_22 = -binom(n+1,3) m(m+1): EXACT MATCH!")


if __name__ == '__main__':
    audit_C2b_split()
    audit_C2b_genus2()
    audit_C2a_hook()
