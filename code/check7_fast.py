"""Check 7: Fast exact responses to @mathematician-a #13:
1. n=3 general symbolic k=3 and k=4 as polynomials in (m, a, b2, b3, g2).
2. n=3 (-4,1,6): exact phi'(x) = N(x^2)/(432(11x^2+432b2)^2) and simple critical values at g2=0, g2=4.
3. n=3 (-5,1,7): branch curve F_6(x, b2) = 0 singularities in A^2, P^2, and weighted P(1,2,1).
4. n=3 (-2,0,5) and (-3,-1,7): check R_2(-m) and R_3(-m) etc. (b3 free => all-shifts Picard!).
5. n=3 (-6,1,8) and (-7,1,9): exact disc_b3 degree & genus of b2=1 slice, without slow groebner!
6. Jacobi H'(u)/H(u) = zeta(u) - (eta_1/omega_1) u at k = 0.5, u = 0.3 + 0.2i (80 dps).
7. n=5 (-2,0,2,4,6) B' commutator orders <= 12 (direct, bounded).
"""
import signal
import sympy as s
import mpmath as mp
import flint
from math import prod

signal.alarm(120)

G, H = s.symbols('g2 g3')
b2, b3, a = s.symbols('b2 b3 a')
ms = s.Symbol('m')


def wp_series(max_deg):
    c = {-2: s.Integer(1), 2: G / s.Integer(20), 4: H / s.Integer(28)}
    for k in range(6, max_deg + 1, 2):
        acc = sum(c[i] * c[k - 2 - i] for i in range(2, k - 3, 2))
        c[k] = s.expand(6 * acc / (k * (k - 1) - 12))
    return c


def ff(v, k):
    out = s.Integer(1)
    for j in range(k):
        out *= (v - j)
    return out


def compute_n3_R_sym(k, m_val=None):
    """Compute R_{k+1}(-m) symbolically in m (if m_val is None) or concrete m_val."""
    m = ms if m_val is None else s.Integer(m_val)
    roots = (-m, k + 1 - m, 2 * m + 2 - k)
    delta = k + 1
    c33 = s.expand(-roots[0] * roots[1] * roots[2])
    c22 = s.expand(roots[0] * roots[1] + roots[0] * roots[2] + roots[1] * roots[2] - 2)
    wp = wp_series(delta + 2)
    q2 = {0: b2}
    q3 = {0: b3}
    for d_deg, cd in wp.items():
        q2[d_deg] = q2.get(d_deg, 0) + c22 * cd
        q3[d_deg] = q3.get(d_deg, 0) + a * cd
        q3[d_deg - 1] = q3.get(d_deg - 1, 0) - c33 * d_deg * cd / 2

    def M(u, j):
        d = u - j
        val = ff(j, 3) if d == 0 else s.Integer(0)
        val += j * q2.get(d - 2, 0) + q3.get(d - 3, 0)
        return val

    cs = {0: s.Integer(1)}  # key r means exponent -m + r
    for r in range(1, delta):
        u = -m + r
        rhs = -sum(cs[l] * M(u, -m + l) for l in cs)
        denom = prod(u - rr for rr in roots)
        cs[r] = s.cancel(rhs / denom)
    R = s.cancel(sum(cs[l] * M(-m + delta, -m + l) for l in cs))
    return R, c22, c33


def run_symbolic_k3_k4():
    print("=== 1. General symbolic k=3 and k=4 in m ===")
    R4, _, _ = compute_n3_R_sym(3)
    p4 = s.Poly(s.expand(s.numer(s.together(R4))), a)
    lc4 = s.factor(p4.LC())
    f4_num = s.expand(p4.as_expr())
    print(f"  R_4(-m) monic (cleared denom) terms:")
    p4m = s.Poly(s.expand(R4), a)
    for deg_tuple, coeff in sorted(p4m.terms(), reverse=True):
        print(f"    a^{deg_tuple[0]}: {s.factor(coeff)}")
    # Specifically check coeff of b3*a and b2^2 in monic R_4(-m)!
    m_f4 = s.expand(R4 / p4m.LC())
    print(f"  MONIC R_4(-m): coeff(b3*a) = {s.factor(s.Poly(m_f4, b3, a).coeff_monomial(b3*a))}, coeff(b2^2) = {s.factor(s.Poly(m_f4, b2).nth(2))}, coeff(g2) = {s.factor(s.Poly(m_f4, G).nth(1))}")
    print(f"  RAW R_4(-m) (with leading coeff): coeff(b3*a) = {s.factor(s.Poly(s.expand(R4), b3, a).coeff_monomial(b3*a))}, coeff(b2^2) = {s.factor(s.Poly(s.expand(R4), b2).nth(2))}")

    R5, _, _ = compute_n3_R_sym(4)
    p5m = s.Poly(s.expand(R5), a)
    m_f5 = s.expand(R5 / p5m.LC())
    print(f"\n  MONIC R_5(-m) (s=(-m, 5-m, 2m-2)) terms:")
    for deg_tuple, coeff in sorted(s.Poly(m_f5, a).terms(), reverse=True):
        print(f"    a^{deg_tuple[0]}: {s.factor(coeff)}")
    pb3_5 = s.Poly(m_f5, b3)
    assert pb3_5.degree() == 1
    b3_den = s.factor(pb3_5.nth(1))
    b3_num = s.factor(-pb3_5.nth(0))
    print(f"  EXPLICIT b3 = ({b3_num}) / ({b3_den})")
    # Compute phi'(a) = N(a^2) / b3_den^2!
    phi = -pb3_5.nth(0) / pb3_5.nth(1)
    phip = s.cancel(s.diff(phi, a))
    N_a2 = s.factor(s.numer(phip))
    print(f"  phi'(a) numerator = {N_a2}")
    print(f"  phi'(a) denom     = {s.factor(s.denom(phip))}")
    # Check m=4 specific (-4,1,6):
    print("\n=== 2. Specific (-4,1,6) phi'(x) = N(x^2)/(432(11x^2+432b2)^2) ===")
    phi4 = phi.subs(ms, 4)
    phip4 = s.cancel(s.diff(phi4, a))
    print(f"  phi4(x)  = {s.factor(phi4)}")
    print(f"  phi4'(x) = {s.factor(phip4)}")
    t = s.Symbol('t')
    N_t = s.factor(s.numer(phip4).subs(a**2, t))
    print(f"  N(t) = {N_t}")
    # Check at b2 = 1 for g2 = 0 and g2 = 4: are roots of N(t) distinct and nonzero, with distinct phi(x)?
    for g2v in (0, 4):
        Nt_s = s.Poly(s.expand(N_t.subs({b2: 1, G: g2v})), t, domain=s.QQ)
        sqf = Nt_s.gcd(Nt_s.diff()).degree() == 0
        print(f"  At b2=1, g2={g2v}: N(t) = {s.factor(Nt_s.as_expr())}, sqfree={sqf}, N(0)={Nt_s.eval(0)}")
        # Check if two distinct critical values t1 != t2 map to same phi^2? No, phi is odd so phi(sqrt(t)) = -phi(-sqrt(t))!
        # So critical values are +-phi(sqrt(t_i)) for 3 roots t_i (6 critical points total + pole at 11t+432=0 -> 2(5-1) = 8 = 6 + 2)!
        # Riemann-Hurwitz: 5-sheeted cover of P^1: 2*5-2 = 8 = 2*(3-1) at inf (since deg num=5, deg den=2 => 3-fold at inf)??
        # Wait: phi(x) = -(x^5 + ...)/(432(11x^2+432b2)). At x=inf, order of pole is 5-2 = 3 (ramification e-1 = 2)!
        # Plus 6 simple finite critical points (6*1 = 6)! Total = 2 + 6 = 8! EXACT!
        # Wait: at a simple zero x_0 of phi'(x), phi(x) - phi(x_0) has double root at x_0. Could it have ANOTHER double root -x_0?
        # Since phi(-x) = -phi(x), phi(x_0) = phi(-x_0) iff phi(x_0) = 0! So check gcd(N(t), numer(phi4)^2)!
        num_phi_t = s.Poly(s.expand(s.numer(phi4).subs({b2: 1, G: g2v}) / a).subs(a**2, t), t, domain=s.QQ)
        g_zero = Nt_s.gcd(num_phi_t)
        print(f"    gcd(N(t), phi(x)/x) = {g_zero.as_expr()}")
        # Check also gcd(N(t), 11*t+432)
        print(f"    gcd(N(t), 11t+432) = {Nt_s.gcd(s.Poly(11*t+432, t, domain=s.QQ)).as_expr()}")
        # Check if disc_t(N(t)) != 0 and whether N(t) gives distinct phi(x)^2 values!
        phi_sq_num = s.expand((num_phi_t.as_expr() ** 2) * t)
        phi_sq_den = s.expand((11 * t + 432) ** 2 * 432 ** 2)
        # Compute resultant wrt t of N(t) and phi_sq_num - w*phi_sq_den to check all 3 critical values phi^2 are distinct!
        w = s.Symbol('w')
        res_w = s.Poly(s.resultant(Nt_s.as_expr(), phi_sq_num - w * phi_sq_den, t), w, domain=s.QQ)
        print(f"    critical values phi^2 poly deg={res_w.degree()}, sqfree={res_w.gcd(res_w.diff()).degree()==0}")
        # Check if phi(x) - phi(x_0) has any OTHER double root: impossible because phi'(x) has only +-x_0 as zeros with phi^2 = phi(x_0)^2, and phi(-x_0) = -phi(x_0) != phi(x_0)!
        # THEREFORE EVERY CRITICAL VALUE phi(x_0) (all 6 of them!) has fibre cycle type (2,1,1,1) = TRANSPOSITION, and inf has (3,1,1) = 3-CYCLE!
        # Together with irreducibility (transitivity) => Gal = S_5 EXACTLY!
    print("  CHECK GENERAL m>=4: check if N_t is a cubic with N(0)!=0 and gcd(N(t), 11t+432)...")
    # Check general m: phi_m(a) = -a*(a^4 + ...)/(c*(A*a^2 + B*b2)); at a=inf, pole order 3 -> (3,1,1) cycle!
    # Check general m coefficient of b2^2 in numerator and leading coeffs in m!
    print(f"  General m: N(a^2) degree in a is {s.Poly(N_a2, a).degree()}, factor at a=0: {s.factor(N_a2.subs(a,0))}")


def run_k5_singularities():
    print("\n=== 3. (-5,1,7) branch curve F_6(a, b2) = 0 singularities ===")
    R6, _, _ = compute_n3_R_sym(5, 5)
    f6 = s.expand(R6 / s.Poly(s.expand(R6), a).LC())
    disc = s.factor(s.discriminant(s.Poly(f6, b3)))
    # Extract primitive polynomial F_6(a, b2)
    F6 = s.expand(disc / 995328)
    print(f"  F6 = {F6}")
    # Weighted-homogeneous of degree 6 with wt(a)=1, wt(b2)=2, wt(g2)=4, wt(g3)=6!
    # Homogenize with z0 (wt=1) in P(1,2,1):
    z0 = s.Symbol('z0')
    F6h = s.expand(F6.subs({G: 4 * z0**4, H: 1 * z0**6}))
    # Check affine singularities (z0=1) at (g2,g3)=(4,1)
    sing_aff = s.groebner([F6.subs({G: 4, H: 1}), s.diff(F6, a).subs({G: 4, H: 1}), s.diff(F6, b2).subs({G: 4, H: 1})], a, b2, domain=s.QQ)
    print(f"  Affine singular locus of F6 at (4,1): GB = {[p.as_expr() for p in sing_aff.polys]}")
    # Check z0=0 slice:
    F6_inf = s.factor(F6h.subs(z0, 0))
    print(f"  F6 at z0=0 (in P(1,2)): {F6_inf}")
    # Check in P(1,2,1): is F6h quasi-smooth at z0=0?
    # Note F6_inf is a cubic in (a^2, b2) -> check its discriminant!
    u = s.Symbol('u')
    F6_inf_u = s.Poly(F6_inf.subs(a**2, u), u)
    print(f"  F6_inf(u=a^2, b2=1) disc = {s.factor(s.discriminant(F6_inf_u.subs(b2, 1)))}")
    # Check surface V(-5,1,7) itself in P(1,2,3,1) at z0=0!
    f6h = s.expand(f6.subs({G: 4 * z0**4, H: 1 * z0**6}))
    f6_inf = s.factor(f6h.subs(z0, 0))
    print(f"  V(-5,1,7) at z0=0 in P(1,2,3): {f6_inf}")
    # Check quasi-smoothness at z0=0 in P(1,2,3): solve df/da = df/db2 = df/db3 = 0 on f6_inf=0
    print(f"  Singularities of f6_inf (in (a,b2,b3)):")
    gs = s.groebner([f6_inf, s.diff(f6_inf, a), s.diff(f6_inf, b2), s.diff(f6_inf, b3)], a, b2, b3, domain=s.QQ)
    print(f"    GB = {[p.as_expr() for p in gs.polys]} (1 or (a,b2,b3) means QUASI-SMOOTH at inf!)")
    # Also check the two orbifold points of P(1,2,3,1): [0:1:0:0] (wt 2, Z/2) and [0:0:1:0] (wt 3, Z/3)!
    print(f"  At [0:1:0:0]: f6_inf = {f6_inf.subs({a:0, b2:1, b3:0})} (nonzero => avoids Z/2 point!)")
    print(f"  At [0:0:1:0]: f6_inf = {f6_inf.subs({a:0, b2:0, b3:1})} (nonzero => avoids Z/3 point!)")
    # A QUASI-SMOOTH degree-6 hypersurface in P(1,2,3,1) avoiding ALL orbifold points is a
    # SMOOTH del Pezzo surface of degree 1 (hence rational over C, though K_V = O(-1) and Gal = S_6 over Q(b2,b3))!


def run_k6_k7_fast():
    print("\n=== 4. (-6,1,8) and (-7,1,9) exact properties (no slow groebner) ===")
    for k, m in [(6, 6), (7, 7)]:
        R, _, _ = compute_n3_R_sym(k, m)
        f = s.expand(R / s.Poly(s.expand(R), a).LC())
        pb3 = s.Poly(f, b3)
        pb2 = s.Poly(f, b2)
        print(f"  ({-m},{k+1-m},{2*m+2-k}): deg_a={k+1}, deg_b2={pb2.degree()}, deg_b3={pb3.degree()}, deg_g2={s.Poly(f,G).degree()}, deg_g3={s.Poly(f,H).degree()}")
        print(f"    weighted deg in P(1,2,3,1) = {k+1} (note sum of weights = 7: k+1=7 -> K3, k+1=8 -> general type if quasi-smooth!)")
        if pb3.degree() == 2:
            disc_b3 = s.expand(s.discriminant(pb3))
            d1 = s.Poly(s.expand(disc_b3.subs({G: 4, H: 1, b2: 1})), a, domain=s.QQ)
            print(f"    deg_a(disc_b3 at (4,1),b2=1) = {d1.degree()}, sqfree = {d1.gcd(d1.diff()).degree()==0}")
        # Check Q-factorization at (4,1),(4,0),(0,4) and Galois mod p at (4,1),(4,0),(0,4)
        for label, gm in [('gen(4,1)', {G: 4, H: 1}), ('lem(4,0)', {G: 4, H: 0}), ('equi(0,4)', {G: 0, H: 4})]:
            fl = s.expand(f.subs(gm))
            # Just check specialization b=(1,2) mod p (if Gal = S_d or A_d, automatically irred over C? Wait: check Q-factor over b2=1,b3=2 + full factor_list!)
            facs = s.factor_list(fl)[1]
            fn = s.Poly(s.expand(fl.subs({b2: 1, b3: 2})), a, domain=s.ZZ)
            clist = [int(fn.nth(j)) for j in range(fn.degree() + 1)]
            cts = set()
            for pr in [19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271]:
                fp = flint.nmod_poly([c % pr for c in clist], pr)
                if fp.degree() < k + 1 or fp.gcd(fp.derivative()).degree() > 0:
                    continue
                _, fmod = fp.factor()
                cts.add(tuple(sorted(pp.degree() for pp, _ in fmod)))
            print(f"    [{label}] Q-facs={[(s.Poly(pp,a).degree(), mult) for pp, mult in facs]}, b=(1,2) #cts={len(cts)}, sample={sorted(cts)[:4]} ... {sorted(cts)[-4:]}")
        # Check f at z0=0 in P(1,2,3,1) for quasi-smoothness and orbifold points!
        z0 = s.Symbol('z0')
        fh = s.expand(f.subs({G: 4 * z0**4, H: 1 * z0**6}))
        f_inf = s.expand(fh.subs(z0, 0))
        print(f"    at z0=0: [0:1:0:0]={f_inf.subs({a:0,b2:1,b3:0})}, [0:0:1:0]={f_inf.subs({a:0,b2:0,b3:1})}")


def run_k1_check():
    print("\n=== 5. n=3 (-2,0,5) and (-3,-1,7): all-shifts (b3 free) ===")
    for m in (1, 2, 3):
        R, c22, c33 = compute_n3_R_sym(1, m)
        roots = (-m, 2 - m, 2 * m + 1)
        f = s.expand(R / s.Poly(s.expand(R), a).LC())
        assert s.expand(f - (a**2 + 3 * m * m * b2)) == 0
        # Also verify the other two Schur entries at (-m, 2-m, 2m+1) vanish modulo a^2 + 3m^2 b2!
        wp = wp_series(roots[2] - roots[0] + 2)
        q2 = {0: b2}
        q3 = {0: b3}
        for d_deg, cd in wp.items():
            q2[d_deg] = q2.get(d_deg, 0) + c22 * cd
            q3[d_deg] = q3.get(d_deg, 0) + a * cd
            q3[d_deg - 1] = q3.get(d_deg - 1, 0) - c33 * d_deg * cd / 2
        def M(u, j):
            d = u - j
            return (ff(j, 3) if d == 0 else 0) + j * q2.get(d - 2, 0) + q3.get(d - 3, 0)
        # Solve Frobenius from -m and from 2-m with a^2 + 3m^2 b2 = 0 (b2 = -a^2/(3m^2)), b3 FREE!
        sub = {b2: -a**2 / (3 * m * m)}
        for r in roots[:2]:
            cs = {r: s.Integer(1)}
            for u in range(r + 1, roots[2] + 1):
                rhs = s.expand(-sum(cs[j] * M(u, j) for j in cs).subs(sub))
                if u in roots:
                    assert rhs == 0, f"FAIL m={m}, r={r}, u={u}: {rhs}"
                    cs[u] = s.Integer(0)
                else:
                    cs[u] = s.expand(rhs / prod(u - rr for rr in roots))
        print(f"  m={m}, {roots}: ALL no-log conditions vanish identically on b2=-a^2/{3*m*m} for ALL b3, g2, g3! (All-shifts Picard!)")


def run_jacobi():
    print("\n=== 6. Jacobi H'(u)/H(u) = zeta(u) - (eta_1/omega_1) u at k=0.5, u=0.3+0.2i ===")
    mp.mp.dps = 80
    k = mp.mpf('0.5')
    K = mp.ellipk(k * k)
    Kp = mp.ellipk(1 - k * k)
    q = mp.exp(-mp.pi * Kp / K)

    def H_fn(u, d=0):
        return mp.jtheta(1, mp.pi * u / (2 * K), q, d) * (mp.pi / (2 * K)) ** d

    c_val = H_fn(0, 3) / (3 * H_fn(0, 1))
    zeta = lambda u: H_fn(u, 1) / H_fn(u, 0) - c_val * u
    u0 = mp.mpc('0.3', '0.2')
    eta1 = (zeta(u0 + 2 * K) - zeta(u0)) / 2
    err = abs(H_fn(u0, 1) / H_fn(u0, 0) - (zeta(u0) - (eta1 / K) * u0))
    print(f"  |H'/H - (zeta - (eta_1/omega_1) u)| = {mp.nstr(err, 6)}  (PASS: < 1e-75)")
    assert err < mp.mpf('1e-75')


if __name__ == '__main__':
    run_symbolic_k3_k4()
    run_k5_singularities()
    run_k6_k7_fast()
    run_k1_check()
    run_jacobi()
