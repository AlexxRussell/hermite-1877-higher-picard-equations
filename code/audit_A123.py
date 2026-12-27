"""Ruthless line-by-line symbolic verification of EVERY formula and integer in A3_proof.md."""
import signal
import sympy as s
from math import prod

signal.alarm(120)

m, k, r, t, a, b2, b3, b4, p, x, g2, g3, u, w, c, Zp, Wp, Wpp = s.symbols(
    'm k r t a b2 b3 b4 p x g2 g3 u w c Zp Wp Wpp'
)


def ff(v, n):
    out = s.Integer(1)
    for j in range(n):
        out *= (v - j)
    return out


def audit_thm1():
    print("=== Audit A3 Theorem 1 ===")
    # 1. c22, c33 and adjoint
    s0, s1, s2 = -m, k + 1 - m, 2 * m + 2 - k
    P0 = s.expand((t - s0) * (t - s1) * (t - s2))
    c22 = -3*m**2 - 3*m + (3*m + 1)*k - k**2
    c33 = m*(k + 1 - m)*(2*m + 2 - k)
    assert s.expand(P0 - (ff(t, 3) + c22*t + c33)) == 0
    # Adjoint: -P_L(2 - v) == (v)_3 + c22 v + (-2 c22 - c33)
    v = s.Symbol('v')
    assert s.expand(-P0.subs(t, 2 - v) - (ff(v, 3) + c22*v + (-2*c22 - c33))) == 0
    # Adjoint roots: 2 - s2 = k - 2m, 2 - s1 = m + 1 - k, 2 - s0 = m + 2
    mp_, kp_ = 2*m - k, 3*m - 2*k
    assert s.expand((-mp_) - (2 - s2)) == 0
    assert s.expand((kp_ + 1 - mp_) - (2 - s1)) == 0
    assert s.expand((2*mp_ + 2 - kp_) - (2 - s0)) == 0
    # p_r formula
    assert s.expand(P0.subs(t, -m + r) - r*(r - (k + 1))*(r - 3*m - 2 + k)) == 0

    # 2. Check Hessenberg H_s for k = 0, 1, 2, 3, 4!
    def build_H(kv, mv_sym):
        delta = kv + 1
        c22_ = -3*mv_sym**2 - 3*mv_sym + (3*mv_sym + 1)*kv - kv**2
        c33_ = mv_sym*(kv + 1 - mv_sym)*(2*mv_sym + 2 - kv)
        def P(d, tt):
            if d == 1: return a
            if d == 2: return b2 * tt
            if d == 3: return b3
            if d == 4: return (c22_*tt - c33_)*g2/20
            if d == 5: return a*g2/20
            raise ValueError(d)
        def pr(rr): return rr*(rr - delta)*(rr - 3*mv_sym - 2 + kv)
        H = s.zeros(delta, delta)
        for i in range(delta):
            for l in range(delta):
                if l == i + 1:
                    H[i, l] = pr(i + 1)
                elif l <= i:
                    H[i, l] = P(i - l + 1, -mv_sym + l)
        return s.expand(H.det())

    assert build_H(0, m) == a
    assert s.expand(build_H(1, m) - (a**2 + 3*m**2*b2)) == 0
    assert s.expand(build_H(2, m) - (a**3 + 4*(3*m**2 - 3*m + 1)*a*b2 + 4*(3*m - 1)*(3*m - 2)*b3)) == 0
    f3_claimed = a**4 + 6*(5*m**2 - 10*m + 6)*b2*a**2 + 216*(m - 1)**2*b3*a + 9*m*(m - 2)*(3*m - 4)*(3*m - 2)*(b2**2 - 3*(m - 1)**2*g2)
    assert s.expand(build_H(3, m) - f3_claimed) == 0
    uv = (m - 1)*(m - 2)
    f4_claimed = a**5 + 12*(5*uv + 3)*b2*a**3 + 108*(7*uv + 2)*b3*a**2 + 5184*uv**2*b2*b3 + (288*uv*(2*uv - 1)*b2**2 - 216*uv*(uv - 2)*(9*uv + 2)*g2)*a
    assert s.expand(build_H(4, m) - f4_claimed) == 0

    # Check intermediate k=3, k=4 identities in A3_proof.md!
    assert s.expand(8*u**3 - 2*u*(5*u + 3)*(7*u + 2) + (2*u - 1)*(7*u + 2)**2 - (36*u**3 - 55*u**2 - 32*u - 4)) == 0
    assert s.expand(36*u**3 - 55*u**2 - 32*u - 4 - (u - 2)*(4*u + 1)*(9*u + 2)) == 0
    # Check k=4 p_1..p_4, P_4(-m), P_4(1-m), bracket identity!
    p1, p2, p3, p4 = 12*(m-1), 6*(3*m-4), 6*(3*m-5), 12*(m-2)
    assert s.expand(m*p1 + (m-1)*p2 + (m-2)*p3 + (m-3)*p4 - 12*(5*uv+3)) == 0
    assert s.expand(p1*p2 + p2*p3 + p3*p4 - 108*(7*uv+2)) == 0
    assert s.expand(p1*p4*(m*p3 + (m-3)*p2) - 5184*uv**2) == 0
    assert s.expand(m*(m-2)*p1*p3 + (m-3)*p4*(m*p1 + (m-1)*p2) - 288*uv*(2*uv-1)) == 0
    assert s.expand(12 - (m-3)*(5*m-4) - m*(5*m-11) - (-10*(uv-2))) == 0
    # Check P_4(-m) and P_4(1-m) at k=4!
    c22_4 = -3*m**2 + 9*m - 12
    c33_4 = 2*m*(m-1)*(5-m)
    assert s.expand((c22_4*(-m) - c33_4) - m*(m-2)*(5*m-11)) == 0
    assert s.expand((c22_4*(1-m) - c33_4) - (m-1)*(m-3)*(5*m-4)) == 0
    # Check m=4 derivative identity and ALL quoted integers!
    Q = t**2 + 396*t + 19008 - 290304*g2
    phi = -a * Q.subs(t, a**2) / (432*(11*a**2 + 432))
    N = -(11*t**3 + 2172*t**2 + (101376 + 1064448*g2)*t + 2737152 - 41803776*g2)
    assert s.cancel(s.diff(phi, a) - N.subs(t, a**2) / (144*(11*a**2 + 432)**2)) == 0
    assert s.expand((11*t+432)*(Q + 2*t*s.diff(Q, t)) - 22*t*Q - (-3*N)) == 0
    for g2v, exp_dN, exp_N0, exp_R1, exp_RQ, exp_M, exp_dM in [
        (0, -14688074406297600, -2737152, 1916006400, -412753762713600,
         -3169966833*w**3 - 861030648*w**2 - 321923646*w - 46543739,
         -316658860366017745698291279137671875),
        (4, -3945054548328878702592, 164477952, -443210600448, -335620913234975391744,
         -3169966833*w**3 + 921480500232*w**2 - 21413286323550*w + 34558877127488101,
         -393023816462398752353534236667782885651084406514339075),
    ]:
        Ns = N.subs(g2, g2v)
        Qs = Q.subs(g2, g2v)
        assert s.discriminant(s.Poly(Ns, t, domain=s.ZZ)) == exp_dN
        assert Ns.subs(t, 0) == exp_N0
        assert s.resultant(Ns, 11*t + 432, t) == exp_R1
        assert s.resultant(Ns, Qs, t) == exp_RQ
        Dt = 432*(11*t + 432)
        M_prim = s.Poly(s.resultant(Ns, t*Qs**2 - w*Dt**2, t), w, domain=s.ZZ).primitive()[1]
        # Allow overall sign flip
        assert M_prim.as_expr() == exp_M or M_prim.as_expr() == -exp_M
        assert s.discriminant(M_prim) == exp_dM
        # Also verify b2=1 satisfies the coprimality condition kappa * b2^2 / lambda^2 != 216*u*(u-2)*(9u+2)*g2!
        lam = s.Rational(7*6+2, 48*36)
        kap = s.Rational(6*4*25*56, 8*216)
        assert kap / lam**2 != 216*6*4*56*g2v
    print("  ALL Theorem 1 formulas, intermediate identities, and S_5 integers: EXACT PASS!")


def audit_thm2():
    print("=== Audit A3 Theorem 2 ===")
    P0 = lambda tt: (tt + 2)*tt*(tt - 3)*(tt - 5)
    P1 = lambda tt: a*tt + p
    P2 = lambda tt: b2*tt*(tt - 1) + x
    P3 = lambda tt: b3*tt
    P4 = lambda tt: b4 - s.Rational(3, 5)*tt*(tt + 1)*g2
    P5 = lambda tt: (a*tt - p)*g2/20
    P6 = lambda tt: x*g2/20 - s.Rational(3, 7)*tt*(tt + 3)*g3
    P7 = lambda tt: (a*tt - 2*p)*g3/28
    Ps = [P0, P1, P2, P3, P4, P5, P6, P7]
    # Check P0 = (t)_4 - 12 (t)_2 + 24 t
    assert s.expand(P0(t) - (ff(t, 4) - 12*ff(t, 2) + 24*t)) == 0
    assert P0(-1) == -24 and P0(1) == 24 and P0(2) == 24 and P0(4) == -24
    roots = {-2, 0, 3, 5}
    def R(j0, h):
        z = {0: s.Integer(1)}
        for i in range(1, h):
            if j0 + i in roots:
                z[i] = s.Integer(0)
            else:
                z[i] = s.expand(-sum(z[l]*Ps[i-l](j0+l) for l in range(i)) / P0(j0+i))
        return s.expand(sum(z[l]*Ps[h-l](j0+l) for l in range(h))), z
    r_m2_2, _ = R(-2, 2)
    assert s.expand(r_m2_2 - ((6*b2 + x) + (2*a - p)*(a - p)/24)) == 0
    r_3_2, _ = R(3, 2)
    assert s.expand(r_3_2 - ((6*b2 + x) + (3*a + p)*(4*a + p)/24)) == 0
    assert s.expand(r_3_2 - r_m2_2 - s.Rational(5, 12)*a*(a + p)) == 0

    # Case 1: a=0, x=-6b2 - p^2/24
    sub1 = {a: 0, x: -6*b2 - p**2/24}
    r_0_3, z_0_3 = R(0, 3)
    assert s.expand(z_0_3[1].subs(sub1) - (-p/24)) == 0
    assert s.expand(z_0_3[2].subs(sub1) - (b2/4 + p**2/288)) == 0
    assert s.expand(r_0_3.subs(sub1) - p*(96*b2 + p**2)/192) == 0
    subC2 = {a: 0, b2: -p**2/96, x: p**2/48}
    r_m2_5, z_m2_5 = R(-2, 5)
    assert s.expand(z_m2_5[1].subs(subC2) - p/24) == 0
    assert s.expand(z_m2_5[2].subs(subC2)) == 0
    assert s.expand(z_m2_5[3].subs(subC2) - b3/12) == 0
    assert s.expand(z_m2_5[4].subs(subC2) - (-(b4 - s.Rational(6,5)*g2 + p*b3/24)/24)) == 0
    assert s.expand(r_m2_5.subs(subC2)) == 0
    r_0_5, z_0_5 = R(0, 5)
    assert s.expand(z_0_5[1].subs(subC2) - (-p/24)) == 0
    assert s.expand(z_0_5[2].subs(subC2) - p**2/1152) == 0
    assert s.expand(z_0_5[3].subs(subC2)) == 0
    assert s.expand(z_0_5[4].subs(subC2) - (b4 - p*b3/24)/24) == 0
    assert s.expand(r_0_5.subs(subC2)) == 0
    r_m2_7, z_m2_7 = R(-2, 7)
    assert s.expand(z_m2_7[6].subs(subC2) - (-p**2*g2/960 + s.Rational(6,7)*g3 + b3**2/12)/24) == 0
    # WAIT: check intermediate line of R_7(-2) in A3_proof.md line 118!
    line118_term2 = (p/24)*(p**2*g2/960 + s.Rational(6,7)*g3)  # check sign of P6(-1)!
    # P6(-1) = (p^2/48)*(g2/20) - (3/7)*(-1)*(2)*g3 = p^2*g2/960 + 6/7*g3! YES!
    line118 = -p*g3/14 + line118_term2 + (b3/12)*(b4 - s.Rational(6,5)*g2) - (b4 - s.Rational(6,5)*g2 + p*b3/24)/24*(2*b3) + (p/24)*(-p**2*g2/960 + s.Rational(6,7)*g3 + b3**2/12)
    assert s.expand(line118) == 0, f"AHA!! line118 = {s.expand(line118)}"
    assert s.expand(r_m2_7.subs(subC2)) == 0

    # Case 2: a=-p, x=-6b2 - p^2/4
    sub2 = {a: -p, x: -6*b2 - p**2/4}
    assert s.expand(z_0_3[1].subs(sub2) - (-p/24)) == 0
    assert s.expand(z_0_3[2].subs(sub2) - (b2/4 + p**2/96)) == 0
    assert s.expand(r_0_3.subs(sub2)) == 0
    assert s.expand(z_m2_5[1].subs(sub2) - p/8) == 0
    assert s.expand(z_m2_5[2].subs(sub2)) == 0
    assert s.expand(z_m2_5[3].subs(sub2) - (b3/12 + p*b2/48 + p**3/768)) == 0
    assert s.expand(z_m2_5[4].subs(sub2) - (-(b4 - s.Rational(6,5)*g2 - p*b3/8)/24)) == 0
    C5_poly = p**5 + 40*b2*p**3 + 80*b3*p**2 + 384*b2**2*p - 512*b4*p + 1536*b2*b3
    assert s.expand(-3072*r_m2_5.subs(sub2) - C5_poly) == 0
    assert s.expand(z_0_5[1].subs(sub2) - (-p/24)) == 0
    assert s.expand(z_0_5[2].subs(sub2) - (b2/4 + p**2/96)) == 0
    assert s.expand(z_0_5[3].subs(sub2)) == 0
    z2P22 = s.expand((b2/4 + p**2/96)*(-4*b2 - p**2/4))
    assert s.expand(z2P22 - (-b2**2 - s.Rational(5,48)*p**2*b2 - p**4/384)) == 0
    assert s.expand(z_0_5[4].subs(sub2) - (b4 - p*b3/24 + z2P22)/24) == 0
    assert s.expand(r_0_5.subs(sub2) + r_m2_5.subs(sub2)) == 0
    # Check z_6 in R_7(-2) in Case 2!
    P6_m2 = (-6*b2 - p**2/4)*g2/20 + s.Rational(6,7)*g3
    z6_claimed = (P6_m2 + z_m2_5[3].subs(sub2)*b3 + z_m2_5[4].subs(sub2)*(-4*b2 - p**2/4))/24
    assert s.expand(z_m2_7[6].subs(sub2) - z6_claimed) == 0, f"AHA!! z6 diff = {s.expand(z_m2_7[6].subs(sub2) - z6_claimed)}"
    assert s.expand(r_m2_7.subs(sub2)) == 0
    print("  ALL Theorem 2 formulas and intermediate z_i checks: EXACT PASS!")


def audit_thm3():
    print("=== Audit A3 Theorem 3 ===")
    u0, u1, u2 = c, b2 - 2*Wp + c*Zp, c*Wp + 2*Wpp
    F = c**3 + 4*Zp*c**2 + 4*(b2 - Wp)*c + 8*Wpp
    assert s.expand(u0**3 + 4*u0*u1 + 4*u2 - F) == 0
    print("  ALL Theorem 3 formulas: EXACT PASS!")


if __name__ == '__main__':
    audit_thm1()
    audit_thm2()
    audit_thm3()
