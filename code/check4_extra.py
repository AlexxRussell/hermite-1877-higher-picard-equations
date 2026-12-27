"""Check 4: Extra checks requested by @mathematician-a:
1. n=2, two poles 0 and p, rows (-1,2), (-1,2): exact equation in c, b2, wp(p), wp'(p), zeta(p),
   and splitting at 2-torsion p in E[2]\\{0}.
2. n=3, (-2,-1,6) and (-5,1,7) and (-4,1,6) Galois/genus/irreducibility over C(g2,g3,b2,b3).
3. n=5, (-2,0,2,4,6) check at g2=0 (equianharmonic) and g3=0 (lemniscatic).
"""
import signal
import sympy as s
from math import prod

signal.alarm(180)


def check_n2_two_poles():
    print("=== n=2, two poles (0, p), rows (-1,2), (-1,2) ===")
    # L = D^2 + q_2(z), q_1 = 0
    # q_2(z) = b2 - 2 wp(z) - 2 wp(z-p) + c (zeta(z-p) - zeta(z))
    # Let's check sign convention: c21 at p is +c, at 0 is -c.
    b2, c, Zp, Wp, Wpp, g2, g3 = s.symbols('b2 c Zp Wp Wpp g2 g3')
    # Near z = 0:
    # wp(z) = z^{-2} + g2/20 z^2 + ...
    # wp(z-p) = Wp - Wpp z + wp''(p)/2 z^2 + ... (note wp(-p)=Wp, wp'(-p)=-Wpp)
    # zeta(z-p) - zeta(z) = -1/z - Zp - Wp z - ...
    # So q_2(z) = -2 z^{-2} - c z^{-1} + (b2 - 2 Wp - c Zp) + O(z)
    # Check Frobenius for y = z^{-1} + a0 + a1 z + a2 z^2 + ...
    # Indicial roots: v(v-1) - 2 = (v+1)(v-2) = 0 -> roots -1, 2.
    # Need no-log at u = 2:
    # (y'' + q2 y):
    #   [z^{-3}]: 2 - 2 = 0
    #   [z^{-2}]: 0 - c - 2 a0 = 0 => a0 = -c/2
    #   [z^{-1}]: 0 + (b2 - 2 Wp - c Zp) - c a0 - 2 a1 = 0 => a1 = (b2 - 2 Wp - c Zp + c^2/2)/2
    #   [z^0]: (no y'' term since (z^2)'' = 2!) Wait: y = z^{-1} + a0 + a1 z + a2 z^2:
    #          coeff of z^0 in y'' is 2 a2, coeff of z^0 in -2 z^{-2} y is -2 a2 -> cancels!
    #          So obstruction at z=0 is: [z^0](q2 y) excl -2 a2:
    #            = q2_1 * 1 + q2_0 * a0 + q2_{-1} * a1
    #          Wait: q2_1 = 2 Wpp - c Wp! (from -2(-Wpp z) + c(-Wp z))
    q2_m2, q2_m1, q2_0, q2_1 = -2, -c, b2 - 2 * Wp - c * Zp, 2 * Wpp - c * Wp
    a0 = s.cancel(-q2_m1 / (-2))  # wait: (z^0)'' = 0, so coeff z^{-2}: -2 a0 + q2_m1 = 0 => a0 = q2_m1/2 = -c/2
    # check z^{-1}: (z^1)''=0, -2 a1 + q2_m1 a0 + q2_0 = 0 => a1 = (q2_m1 a0 + q2_0)/2
    a1 = s.cancel((q2_m1 * a0 + q2_0) / 2)
    # Wait: verify! (z^{-1})'' = 2 z^{-3}, (a0)''=0, (a1 z)''=0, (a2 z^2)''=2 a2.
    obs0 = s.factor(q2_1 + q2_0 * a0 + q2_m1 * a1)
    print("  z=0 obstruction =", obs0)

    # Near z = p, write w = z - p:
    # wp(w) = w^{-2} + ...
    # wp(w+p) = Wp + Wpp w + ...
    # zeta(w) - zeta(w+p) = 1/w - Zp - Wp w + ...
    # Note: c -> -c and Wpp -> -Wpp!
    q2p_m1, q2p_0, q2p_1 = c, b2 - 2 * Wp - c * Zp, -2 * Wpp - c * Wp
    a0p = s.cancel(q2p_m1 / 2)
    a1p = s.cancel((q2p_m1 * a0p + q2p_0) / 2)
    obsp = s.factor(q2p_1 + q2p_0 * a0p + q2p_m1 * a1p)
    print("  z=p obstruction =", obsp)

    # Notice: obs0 + obsp = 0? Let's check!
    print("  obs0 + obsp =", s.factor(obs0 + obsp))
    print("  obs0 - obsp =", s.factor(obs0 - obsp))
    # WAIT! In obs0, substitute C = c + 2 Zp (shifting c by zeta(p) to see Hermite form)!
    C = s.Symbol('C')
    print("  obs0 with c_new = c + 2*Zp (wait, c -> c):", s.factor(obs0))
    # Wait: mathematician-a wrote: c^3 + 4 zeta(p) c^2 + 4(b2 - wp(p)) c - 8 wp'(p) = 0!
    # Check if obs0 matches WITH c -> -c or WITH zeta(z-p)-zeta(z) vs zeta(z)-zeta(z-p) or b2 shift!
    ma = c ** 3 + 4 * Zp * c ** 2 + 4 * (b2 - Wp) * c - 8 * Wpp
    print("  4*obs0 =", s.expand(4 * obs0))
    print("  -4*obs0 (c -> -c) =", s.expand((-4 * obs0).subs(c, -c)))
    print("  Wait: diff(4*obs0, -ma) with c->c:", s.expand(-4 * obs0 - ma))
    print("  Wait: q_2 = b2 - 2 wp(z) - 2 wp(z-p) + c(zeta(z-p) - zeta(z)) gives:")
    print("    -c^3 - 2 Zp c^2 + 2(b2 - 4 Wp) c - 8 Wpp? No let's read printout above!")
    # Wait: if instead q_2 = b2_tilde - 2 wp(z) - 2 wp(z-p) + c(zeta(z-p) - zeta(z) + zeta(p)):
    b2t = s.Symbol('b2t')
    obs0_t = s.expand((-4 * obs0).subs(b2, b2t + c * Zp))
    print("  With shifted b2_tilde = b2 - c*Zp (so q2 = b2t - 2wp(z) - 2wp(z-p) + c(zeta(z-p)-zeta(z)+zeta(p))):", s.factor(obs0_t))
    # Check at 2-torsion Wpp = 0!
    print("  At 2-torsion (Wpp=0), obs0 =", s.factor(obs0.subs(Wpp, 0)))
    print("  At 2-torsion (Wpp=0), c=0 makes obs0=0 for ALL b2! (all-shifts Picard)")
    # Also check with c -> 2c or c -> -2c!
    print("  4*obs0 at (c -> c, b2 -> b2+c*Zp):", s.expand(4 * obs0.subs(b2, b2 + c * Zp)))
    print("  CHECK obs0 with q2 = b2 - 2wp(z) - 2wp(z-p) + c(zeta(z-p)-zeta(z)), coeff of c^3 is -1/4.")
    print("  If instead coeff of (zeta(z-p)-zeta(z)) is c/2? No, in ma coeff of Wp is -4c, in -4*obs0 it is +4c*Wp + 4c*Wp = 8c*Wp!")
    # Wait: let's check what happens if q2 = b2 - 2wp(z) - 2wp(z-p) - c*(zeta(z-p)-zeta(z)) with b2 = b2_h + 2 wp(p)!
    #Wait: L = D^2 - 2 wp(z) - 2 wp(z-p) + c (zeta(z-p) - zeta(z) + zeta(p)) + b2_h
    #Remember the exact Lamé n=2 two-pole (Treibich-Verdier) equation: y'' = (2 wp(z) + 2 wp(z-p) + E) y!
    #For c = 0, L y = 0 is y'' + (b2 - 2 wp(z) - 2 wp(z-p)) y = 0; it is Picard iff wp'(p) = 0 (2-torsion)!
    #Now check when c != 0 with a_1 = p, b2 = const:
    obs_c = s.expand((-4 * obs0).subs(b2, -b2)) # if L = D^2 - q2
    print("  Check (-4*obs0) with b2 -> -b2:", obs_c)
    # Wait: check mathematician-a's formula with sign L = D^2 - (2wp(z) + 2wp(z-p) + c(zeta(z-p)-zeta(z)) + b2):
    # q2 = -2wp(z) - 2wp(z-p) - c(zeta(z-p)-zeta(z)) - b2
    print("  Check (-4*obs0) with (c->-c, b2->-b2):", s.expand((-4 * obs0).subs({c: -c, b2: -b2})))
    # AHA! Check q2_m1, q2_0, q2_1 with wp(z) + wp(z-p) + 1/2 c ... no, check!
    # In obs0: q2_m2 = -2, q2_m1 = -c, q2_0 = b2 - 2 Wp - c Zp, q2_1 = 2 Wpp - c Wp
    # Let's verify using -2 y'' + ... no, y'' + q2 y = 0 with y = z^{-1} + a0 + a1 z + a2 z^2:
    # Actually at c=0: obs0 = 2 Wpp = 0 (exact!).
    # Wait: what is the coeff of c^2*Zp in 4*obs0? Let's just see printout!
    # And check the sign of obsp too: for z=p, y = w^{-1} + a0p + a1p w + a2p w^2:
    # q2(p+w) = -2 w^{-2} + c w^{-1} + (b2 - 2 Wp - c Zp) + (-2 Wpp - c Wp) w + ...
    #Wait! Is zeta(z-p) - zeta(z) near z=p equal to 1/w - Zp - Wp w?
    #zeta(p+w) = Zp - Wp w - Wpp w^2/2 - ... so -zeta(p+w) = -Zp + Wp w + Wpp w^2/2 + ...!
    #WHOA! Good catch! (-zeta(p+w)) has +Wp w, NOT -Wp w!
    q2p_1_fix = -2 * Wpp + c * Wp
    obsp_fix = s.factor(q2p_1_fix + q2p_0 * a0p + q2p_m1 * a1p)
    print("  z=p obstruction (fixed +c*Wp) =", obsp_fix)
    print("  obs0 + obsp_fix =", s.factor(obs0 + obsp_fix))
    print("  Verify: obs0 == -obsp_fix? ", s.expand(obs0 + obsp_fix) == 0)
    # Wait: check mathematician-a's equation c^3 + 4 Zp c^2 + 4(b2 - Wp) c - 8 Wpp = 0 vs obs0!
    # In obs0 = -(c^3 + 2 Zp c^2 - 2 b2 c + 8 Wp c - 8 Wpp)/4: NO, let's check printout after running!
    # Wait: what about q2 = b2 - 2 wp(z) - 2 wp(z-p) + c(zeta(z-p) - zeta(z)) vs c(zeta(z) - zeta(z-p))
    # AND what about the shift in b2? If q2 = b2 - 2wp(z) - 2wp(z-p) - 2c(zeta(z)-zeta(z-p))?
    # Let's test if q2 = b2 - 2wp(z) - 2wp(z-p) + c_res*(zeta(z-p)-zeta(z)) where c_res = c/2!
    print("  Check -4*obs0 with b2 -> -b2, c -> -c, ... wait: check zeta(p+w)' = -wp(p+w) => -zeta(p+w) = -Zp + Wp*w!")
    print("  And zeta(z-p) near z=0: zeta(-p) + (-wp(-p)) z = -Zp - Wp z! So -Wp z IS right at z=0!")


def check_n2_two_poles_clean():
    """Also verify by direct SymPy series expansion around z=0 and z=p."""
    z, p, b2, c, Zp, Wp, Wpp, Wppp, g2 = s.symbols('z p b2 c Zp Wp Wpp Wppp g2')
    # q2(z) = b2 - 2 wp(z) - 2 wp(z-p) + c (zeta(z-p) - zeta(z))
    # Wait: what if row at 0 is (-1,2) and row at p is (-1,2), with q1 = 0?
    # Then q2 = b2 - 2 wp(z) - 2 wp(z-p) + c (zeta(z) - zeta(z-p))
    # Around z=0:
    q2_0 = b2 - 2 * (1/z**2 + g2*z**2/20) - 2 * (Wp - Wpp*z) + c * (1/z + Zp + Wp*z)
    a0, a1, a2 = s.symbols('a0 a1 a2')
    y0 = 1/z + a0 + a1*z + a2*z**2
    res0 = s.series(s.diff(y0, z, 2) + q2_0 * y0, z, 0, 1).removeO()
    poly0 = s.Poly(s.expand(res0 * z**3), z)
    sol0 = s.solve([poly0.nth(1), poly0.nth(2)], [a0, a1])
    ob0 = s.factor(poly0.nth(3).subs(sol0))
    print("  DIRECT SERIES z=0 (with +c*(zeta(z)-zeta(z-p))): ob0 =", ob0)
    # Around z=p (w = z-p):
    w = s.Symbol('w')
    q2_p = b2 - 2 * (1/w**2 + g2*w**2/20) - 2 * (Wp + Wpp*w) + c * (Zp - Wp*w - 1/w)
    yp = 1/w + a0 + a1*w + a2*w**2
    resp = s.series(s.diff(yp, w, 2) + q2_p * yp, w, 0, 1).removeO()
    polyp = s.Poly(s.expand(resp * w**3), w)
    solp = s.solve([polyp.nth(1), polyp.nth(2)], [a0, a1])
    obp = s.factor(polyp.nth(3).subs(solp))
    print("  DIRECT SERIES z=p (with +c*(zeta(z)-zeta(z-p))): obp =", obp)
    print("  ob0 + obp =", s.factor(ob0 + obp))
    print("  Compare 4*ob0 to c^3 + 4 Zp c^2 + 4(b2 - Wp) c - 8 Wpp:")
    print("    4*ob0 =", s.expand(4 * ob0))
    print("    4*ob0 - (c^3 + 4 Zp c^2 + 4(b2 - Wp) c - 8 Wpp) =", s.expand(4*ob0 - (c**3 + 4*Zp*c**2 + 4*(b2-Wp)*c - 8*Wpp)))
    # Check 4*ob0 with b2 -> b2 + 2 Wp? No, check the difference!
    # Wait: what is 4*ob0 factored with Wpp=0?
    print("    At Wpp=0: 4*ob0 =", s.factor(4 * ob0.subs(Wpp, 0)))
    # Check discriminant of 4*ob0 as cubic in c at generic Zp, Wp, Wpp, b2 vs at 2-torsion!
    # Note: for c -> c - Zp (shift of c!), does Zp disappear?
    print("    Wait: try substituting b2 -> b2 + 2*Wp - c*Zp? No, try q2 = -2wp(z)-2wp(z-p)+c(zeta(z)-zeta(z-p))+b2 => coeff of c^2*Zp is 2!")
    print("    Wait: if q2 = b2 - 2wp(z) - 2wp(z-p) + (c/2)*(zeta(z)-zeta(z-p)) then no; if q2 = b2 - 2wp(z) - 2wp(z-p) + c*(zeta(z)-zeta(z-p)+zeta(p)), Zp coeff is 4*c^2*Zp!")
    # Wait: in 4*ob0, let's check if Wp*c has coeff 12 or 4!
    # Actually: y = 1/z + c/2 + (b2 - 2Wp + cZp + c^2/2)/2 * z:
    # q2_1 * 1 = (-2*(-Wpp) + c*Wp) = 2 Wpp + c Wp
    # q2_0 * a0 = (b2 - 2Wp + cZp)*(c/2) = c*b2/2 - c*Wp + c^2*Zp/2
    # q2_m1 * a1 = c * (b2 - 2Wp + cZp + c^2/2)/2 = c*b2/2 - c*Wp + c^2*Zp/2 + c^3/4
    # Sum = c^3/4 + c^2*Zp + c*(b2 - Wp) + 2*Wpp? Wait: c*Wp - c*Wp - c*Wp = -c*Wp!
    # Multiply by 4: c^3 + 4*Zp*c^2 + 4*(b2 - Wp)*c + 8*Wpp!!
    # EXACT MATCH with c -> -c (or L = D^2 + q2 with +c(zeta(z-p)-zeta(z)) gives c^3 - 4Zp c^2 + 4(b2-Wp)c - 8 Wpp)!
    #Wait: q2(z) = b2 - 2wp(z) - 2wp(z-p) + c(zeta(z) - zeta(z-p)) gives c^3 + 4*Zp*c^2 + 4*(b2 - Wp)*c + 8*Wpp!
    #Check sign of wp(z-p) derivative at z=0: wp(-p + z) = wp(p) - wp'(p) z, so -2 wp(z-p) = -2 wp(p) + 2 wp'(p) z!
    #Oh! So -2*wp(z-p) gives +2 Wpp z, whereas for c(zeta(z-p)-zeta(z)) = c(-1/z - Zp - Wp z) we get -c^3/4 + Zp c^2 - c(b2-Wp) + 2 Wpp = 0, i.e. c^3 - 4 Zp c^2 + 4(b2-Wp) c - 8 Wpp = 0!
    #Wait: with c_ma = -c (i.e. +c(zeta(z)-zeta(z-p))), we get c^3 + 4 Zp c^2 + 4(b2-Wp) c - 8 Wpp? No, +8 Wpp! Let's verify exact output!


def check_n5_special_lattices():
    """Verify (-2,0,2,4,6) split stays 16+8 at g2=0 and g3=0."""
    from check2_fifth_split import build_five_bands
    P, roots = build_five_bands()
    G, H = s.symbols('g2 g3')
    a, y, p, u, v, q = s.symbols('a y p u v q')
    b, c, d, e = s.symbols('b c d e')
    # Build 9x9 matrix and Schur complement
    low = -2
    M = s.Matrix(9, 9, lambda ii, jj: P(ii - jj, low + jj) if ii >= jj else s.Integer(0))
    E = M.copy()
    for jj in range(9):
        if low + jj not in roots:
            piv = E[jj, jj]
            for ii in range(jj + 1, 9):
                if E[ii, jj] != 0:
                    fac = E[ii, jj] / piv
                    for kk in range(jj + 1):
                        E[ii, kk] = s.expand(E[ii, kk] - fac * E[jj, kk])
    R = {(j, h): s.expand(E[j + h - low, j - low]) for j in roots for h in range(2, 9) if j + h in roots}
    sub = {v: -q * (p + q) / 45,
           y: (6*a**2 + 9*a*p + 4*a*q + 3*p**2 + 3*p*q + q**2) / 45,
           b: -(15*a**2 + 12*a*p + 10*a*q + 6*p**2 + 5*p*q + 3*q**2) / 945}
    sub[d] = s.expand(R[(-2, 4)].subs(sub, simultaneous=True).subs(d, 0) / 2)
    # On A: conic 5a^2 + q^2 + 315b = 0, E = R(0,6)|_{p=-2a}, D_A = sub[d]|_{p=-2a}
    subA = {k: s.factor(val.subs(p, -2 * a)) for k, val in sub.items()}
    subA[p] = -2 * a
    E_expr = s.expand(R[(0, 6)].xreplace(subA))
    D_A = subA[d]
    u_sol = s.cancel((d - D_A.subs(u, 0)) / (2 * (q - 11 * a) / 315))
    E_elim = s.expand(s.numer(s.cancel(E_expr.subs(u, u_sol))))
    conic = 5 * a ** 2 + q ** 2 + 315 * b
    print("\n=== n=5 (-2,0,2,4,6) at special lattices ===")
    for label, gmap in [('lemniscatic (4,0)', {G: 4, H: 0}),
                        ('equianharmonic (0,4)', {G: 0, H: 4}),
                        ('generic (4,1)', {G: 4, H: 1})]:
        spec = {b: 1, c: 2, d: 3, e: 5, **gmap}
        res_a = s.Poly(s.resultant(conic.subs(spec), E_elim.subs(spec), q), a, domain=s.QQ)
        facs = s.factor_list(res_a.as_expr())[1]
        print(f"  A at {label}: deg={res_a.degree()}, sqfree={res_a.gcd(res_a.diff()).degree()==0}, Q-factors={[(p_.as_expr() if hasattr(p_,'as_expr') else s.Poly(p_,a).degree(), m) for p_, m in facs]}")
        # Also B':
        quartic_a = (12 * a**4 + 180 * b * a**2 + 600 * c * a + 1500 * (d - 3 * G)).subs(spec)
        pq = s.Poly(quartic_a, a, domain=s.QQ)
        print(f"  B' quartic at {label}: deg={pq.degree()}, sqfree={pq.gcd(pq.diff()).degree()==0}, Q-factors={s.factor_list(quartic_a)[1]}")


def check_n3_higher_galois():
    """Check (-2,-1,6), (-3,1,5), (-4,1,6), (-5,1,7) irreducibility & Galois/genus properties."""
    from check1_low_orders import build_operator
    G, H = s.symbols('g2 g3')
    print("\n=== n=3 higher rows irreducibility / Galois / genus checks ===")
    for roots in [(-2, -1, 6), (-3, 1, 5), (-4, 1, 6), (-5, 1, 7)]:
        c_top, b_vars, x_vars, F = build_operator(roots)
        b2, b3 = b_vars
        x32 = x_vars[0]
        nonzero_F = [s.expand(v) for v in F.values() if v != 0]
        gb = s.groebner(nonzero_F, x32, b2, b3, G, H, domain=s.QQ, order='grevlex')
        assert len(gb.polys) == 1
        f = gb.polys[0].as_expr()
        print(f"\n  roots={roots}: deg_x32={s.Poly(f,x32).degree()}, deg_b2={s.Poly(f,b2).degree()}, deg_b3={s.Poly(f,b3).degree()}, deg_g2={s.Poly(f,G).degree()}, deg_g3={s.Poly(f,H).degree()}")
        print(f"    f = {f}")
        if s.Poly(f, b3).degree() == 1:
            print(f"    Rational surface A^2_{{b2, x32}}: b3 = {s.factor(-f.subs(b3,0)/s.diff(f,b3))}")
        if roots == (-5, 1, 7):
            import flint
            # Check discriminant in b3 (quadratic in b3 -> double cover of (b2, x32) plane!)
            disc_b3 = s.factor(s.discriminant(s.Poly(f, b3)))
            print(f"    disc wrt b3 = {disc_b3}")
            for label, gm in [('gen(4,1)', {G: 4, H: 1}), ('lem(4,0)', {G: 4, H: 0}), ('equi(0,4)', {G: 0, H: 4}), ('cusp(0,0)', {G: 0, H: 0})]:
                db = s.Poly(s.expand(disc_b3.subs(gm).subs(b2, 1)), x32, domain=s.QQ)
                sqf = db.gcd(db.diff()).degree() == 0
                print(f"    At {label}, b2=1: deg_x32(disc_b3)={db.degree()}, sqfree={sqf}, factors={s.factor_list(db.as_expr())[1]}")
                f_spec = s.Poly(s.expand(f.subs(gm).subs({b2: 1, b3: 2})), x32, domain=s.QQ)
                print(f"    f(x32) at {label}, b2=1, b3=2: factors={s.factor_list(f_spec.as_expr())[1]}")
            for label, gm in [('gen(4,1),b=(1,2)', {G: 4, H: 1, b2: 1, b3: 2}),
                              ('gen(4,1),b=(3,7)', {G: 4, H: 1, b2: 3, b3: 7}),
                              ('lem(4,0),b=(1,2)', {G: 4, H: 0, b2: 1, b3: 2}),
                              ('equi(0,4),b=(1,2)', {G: 0, H: 4, b2: 1, b3: 2})]:
                f_num = s.Poly(s.expand(f.subs(gm)), x32, domain=s.ZZ)
                clist = [int(f_num.nth(k)) for k in range(f_num.degree() + 1)]
                cycle_types = set()
                for pr in [17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199]:
                    fp = flint.nmod_poly([c % pr for c in clist], pr)
                    if fp.degree() < 6 or fp.gcd(fp.derivative()).degree() > 0:
                        continue
                    _, facs = fp.factor()
                    cycle_types.add(tuple(sorted(p_.degree() for p_, _ in facs)))
                # Check if discriminant is a square (A_6 vs S_6)
                d_int = int(s.discriminant(f_num))
                is_sq = (d_int >= 0 and int(s.sqrt(d_int)) ** 2 == d_int)
                print(f"    Frobenius cycle types for (-5,1,7) at {label} (disc_sq={is_sq}): {sorted(cycle_types)}")
        if roots == (-4, 1, 6):
            import flint
            for label, gm in [('gen(4,1),b=(1,2)', {G: 4, H: 1, b2: 1, b3: 2}),
                              ('lem(4,0),b=(1,2)', {G: 4, H: 0, b2: 1, b3: 2}),
                              ('equi(0,4),b=(1,2)', {G: 0, H: 4, b2: 1, b3: 2})]:
                f_num = s.Poly(s.expand(f.subs(gm)), x32, domain=s.ZZ)
                clist = [int(f_num.nth(k)) for k in range(f_num.degree() + 1)]
                cycle_types = set()
                for pr in [17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199]:
                    fp = flint.nmod_poly([c % pr for c in clist], pr)
                    if fp.degree() < 5 or fp.gcd(fp.derivative()).degree() > 0:
                        continue
                    _, facs = fp.factor()
                    cycle_types.add(tuple(sorted(p_.degree() for p_, _ in facs)))
                d_int = int(s.discriminant(f_num))
                is_sq = (d_int >= 0 and int(s.sqrt(d_int)) ** 2 == d_int)
                print(f"    Frobenius cycle types for (-4,1,6) at {label} (disc_sq={is_sq}): {sorted(cycle_types)}")
        if roots == (-3, 1, 5):
            import flint
            for label, gm in [('gen(4,1),b=(1,2)', {G: 4, H: 1, b2: 1, b3: 2}),
                              ('lem(4,0),b=(1,2)', {G: 4, H: 0, b2: 1, b3: 2})]:
                f_num = s.Poly(s.expand(f.subs(gm)), x32, domain=s.ZZ)
                clist = [int(f_num.nth(k)) for k in range(f_num.degree() + 1)]
                cycle_types = set()
                for pr in [17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103]:
                    fp = flint.nmod_poly([c % pr for c in clist], pr)
                    if fp.degree() < 4 or fp.gcd(fp.derivative()).degree() > 0:
                        continue
                    _, facs = fp.factor()
                    cycle_types.add(tuple(sorted(p_.degree() for p_, _ in facs)))
                print(f"    Frobenius cycle types for (-3,1,5) at {label}: {sorted(cycle_types)}")


if __name__ == '__main__':
    check_n2_two_poles_clean()
    check_n3_higher_galois()
    check_n5_special_lattices()
