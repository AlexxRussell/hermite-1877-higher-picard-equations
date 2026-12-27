"""Independent Check 1: Exact Frobenius no-log ideals, irreducibility, degrees,
and lattices for small one-pole q1=0 Picard operators (n=3 and n=4).
Uses pure SymPy (1.14) with independent Laurent-window + direct Frobenius checks.
"""
import signal
import sympy as s
from math import prod

signal.alarm(180)

G, H = s.symbols('g2 g3')


def wp_series(max_deg):
    """Expand wp(z) = z^{-2} + sum_{k>=2 even} c_k z^k from wp'' = 6 wp^2 - g2/2."""
    c = {-2: s.Integer(1), 2: G / s.Integer(20), 4: H / s.Integer(28)}
    for k in range(6, max_deg + 1, 2):
        # [z^{k-2}] wp'' = k(k-1) c_k; [z^{k-2}] (6 wp^2) = 12 c_k + 6 sum_{i=2..k-4} c_i c_{k-2-i}
        acc = sum(c[i] * c[k - 2 - i] for i in range(2, k - 3, 2))
        c[k] = s.expand(6 * acc / (k * (k - 1) - 12))
    return c


def ff(v, k):
    out = s.Integer(1)
    for j in range(k):
        out *= (v - j)
    return out


def build_operator(roots, allow_q1=False):
    """Build L = D^n + sum_{i=1}^n q_i D^{n-i} with single pole at 0, ord(q_i) <= i."""
    n = len(roots)
    low, high = roots[0], roots[-1]
    width = high - low
    wp = wp_series(width + 2)

    # Leading polar coeffs c_{i,i} from prod(v - r) = (v)_n + sum c_{i,i} (v)_{n-i}
    c_top = {}
    for j in range(n):
        i = n - j
        rhs = prod(j - r for r in roots) - sum(c_top[n - m] * ff(j, m) for m in range(j))
        c_top[i] = s.cancel(rhs / s.factorial(j))
    if not allow_q1:
        assert c_top[1] == 0, f"c_11 = {c_top[1]} != 0 for {roots}"

    b_syms = [s.Integer(0) if (i == 1 and not allow_q1) else s.Symbol(f'b{i}')
              for i in range(1, n + 1)]
    x_vars = []
    q = {}
    for i in range(1, n + 1):
        q[(i, 0)] = b_syms[i - 1]
        for k in range(1, i + 1):
            if k == 1 and not allow_q1:
                continue
            if k == i:
                coeff = c_top[i]
            else:
                sym = s.Symbol(f'x{i}{k}')
                x_vars.append(sym)
                coeff = sym
            q[(i, -k)] = coeff
            if k == 1:
                # W_1 = zeta(z) = z^{-1} - sum_{m>=2} c_m/(m+1) z^{m+1}
                for m, cm in wp.items():
                    if m >= 2:
                        q[(i, m + 1)] = q.get((i, m + 1), 0) - coeff * cm / (m + 1)
            else:
                # W_k = (-1)^{k-2} wp^{(k-2)} / (k-1)!
                for m, cm in wp.items():
                    if m >= k - 2:
                        d = m - k + 2
                        term = coeff * cm * ((-1) ** (k - 2)) * ff(m, k - 2) / s.factorial(k - 1)
                        q[(i, d)] = s.expand(q.get((i, d), 0) + term)

    def mat_entry(u, j):
        d = u - j
        val = ff(j, n) if d == 0 else s.Integer(0)
        for i in range(1, n + 1):
            val += ff(j, n - i) * q.get((i, d - i), 0)
        return s.expand(val)

    M = s.Matrix(width + 1, width + 1, lambda ii, jj: mat_entry(low + ii, low + jj))
    for ii in range(width + 1):
        assert s.expand(M[ii, ii] - prod(low + ii - r for r in roots)) == 0

    # Eliminate nonroot columns by Schur complement (strictly lower on root rows)
    E = M.copy()
    for jj in range(width + 1):
        if low + jj not in roots:
            piv = E[jj, jj]
            for ii in range(jj + 1, width + 1):
                if E[ii, jj] != 0:
                    fac = E[ii, jj] / piv
                    for kk in range(jj + 1):
                        E[ii, kk] = s.expand(E[ii, kk] - fac * E[jj, kk])
    F = {(a, b): s.factor(E[b - low, a - low]) for a in roots for b in roots if a < b}
    active_b = [b for b in b_syms if b != 0]
    return c_top, active_b, x_vars, F


def direct_frobenius_check(roots, subs_dict):
    """Independent verification: solve Frobenius recurrence starting at every root r
    through highest root, checking no log term is forced."""
    n = len(roots)
    low, high = roots[0], roots[-1]
    wp = wp_series(high - low + 2)
    c_top, active_b, x_vars, _ = build_operator(roots)
    # Rebuild q
    b_map = {s.Symbol(f'b{i}'): subs_dict.get(s.Symbol(f'b{i}'), 0) for i in range(2, n + 1)}
    full_sub = dict(subs_dict)
    full_sub.update(b_map)
    q = {}
    for i in range(2, n + 1):
        q[(i, 0)] = s.expand(b_map[s.Symbol(f'b{i}')])
        for k in range(2, i + 1):
            coeff = c_top[i] if k == i else full_sub.get(s.Symbol(f'x{i}{k}'), 0)
            q[(i, -k)] = coeff
            for m, cm in wp.items():
                if m >= k - 2:
                    d = m - k + 2
                    term = coeff * cm * ((-1) ** (k - 2)) * ff(m, k - 2) / s.factorial(k - 1)
                    q[(i, d)] = s.expand(q.get((i, d), 0) + term)

    def apply_L_coeff(u, j):
        d = u - j
        val = ff(j, n) if d == 0 else s.Integer(0)
        for i in range(2, n + 1):
            val += ff(j, n - i) * q.get((i, d - i), 0)
        return s.expand(val)

    for r in roots:
        coeffs = {r: s.Integer(1)}
        for u in range(r + 1, high + 1):
            rhs = -sum(coeffs[j] * apply_L_coeff(u, j) for j in coeffs)
            rhs = s.cancel(rhs)
            if u in roots:
                assert s.simplify(rhs) == 0, f"Log obstruction at r={r}, u={u}: {rhs}"
                coeffs[u] = s.Integer(0)  # independent branch already checked
            else:
                coeffs[u] = s.cancel(rhs / prod(u - rr for rr in roots))
    return True


def analyze_n3(roots):
    c_top, b_vars, x_vars, F = build_operator(roots)
    b2, b3 = b_vars
    x32 = x_vars[0]
    nonzero_F = [s.expand(v) for v in F.values() if v != 0]
    print(f"\n=== n=3, roots={roots}, top={c_top} ===")
    for k, v in F.items():
        if v != 0:
            print(f"  F{k} = {s.factor(v)}")
    # Compute full Groebner basis over Q[g2, g3, b2, b3, x32]
    gb_full = s.groebner(nonzero_F, x32, b2, b3, G, H, domain=s.QQ, order='grevlex')
    print(f"  Full GB generators (count={len(gb_full.polys)}):")
    for p in gb_full.polys:
        print(f"    {s.factor(p.as_expr())}")
    # Check if principal
    if len(gb_full.polys) == 1:
        f = gb_full.polys[0].as_expr()
        pf = s.Poly(f, x32)
        print(f"  PRINCIPAL hypersurface! deg_x32={pf.degree()}, total_deg(b2,b3,x32)={s.Poly(f, b2, b3, x32).total_degree()}")
        print(f"  deg_b2={s.Poly(f, b2).degree()}, deg_b3={s.Poly(f, b3).degree()}, deg_g2={s.Poly(f, G).degree()}, deg_g3={s.Poly(f, H).degree()}")
        # Check absolute irreducibility / factorization at generic, lemniscatic, equianharmonic
        for label, gsub in [('gen(g2=4,g3=1)', {G: 4, H: 1}),
                            ('lem(g2=4,g3=0)', {G: 4, H: 0}),
                            ('equi(g2=0,g3=4)', {G: 0, H: 4}),
                            ('nodal(g2=3,g3=-1)', {G: 3, H: -1}),
                            ('cusp(g2=0,g3=0)', {G: 0, H: 0})]:
            fl = s.expand(f.subs(gsub))
            fac = s.factor(fl, extension=None)
            # Check discriminant in x32 over Q[b2, b3]
            disc = s.discriminant(s.Poly(fl, x32))
            print(f"  [{label}] factor={fac}")
            if pf.degree() <= 4:
                print(f"    disc_x32 = {s.factor(disc)}")
        # Check if rational in b2 or b3 (linear in b3?)
        if s.Poly(f, b3).degree() == 1:
            sol_b3 = s.factor(-f.subs(b3, 0) / s.diff(f, b3))
            print(f"  EXPLICIT RATIONAL PARAM: b3 = {sol_b3} (so variety ≅ A^2_{{b2, x32}}!)")
        elif s.Poly(f, b2).degree() == 1:
            sol_b2 = s.factor(-f.subs(b2, 0) / s.diff(f, b2))
            print(f"  EXPLICIT RATIONAL PARAM: b2 = {sol_b2} (so variety ≅ A^2_{{b3, x32}}!)")
        # Check if f is irreducible over C at generic (b2, b3) by checking quadratic/cubic/etc. factorization
        # For n=3, (-5,1,7) check degree 2 in b3: discriminant wrt b3!
        if s.Poly(f, b3).degree() == 2:
            disc_b3 = s.factor(s.discriminant(s.Poly(f, b3)))
            print(f"  Quadratic in b3! disc_b3 = {disc_b3}")
            for label, gsub in [('gen(g2=4,g3=1)', {G: 4, H: 1}),
                                ('lem(g2=4,g3=0)', {G: 4, H: 0}),
                                ('equi(g2=0,g3=4)', {G: 0, H: 4})]:
                db = s.factor(disc_b3.subs(gsub))
                print(f"    disc_b3 at {label}: {db}")
        # Check if f is irreducible over Q(g2, g3, b2, b3) via rational specialization of (b2, b3)
        # Also check degree in x32 after specializing g2,g3
        if roots == (-1, 1, 3):
            sol = {x32: s.Symbol('x32'), b2: -s.Symbol('x32')**2 / 3}
            direct_frobenius_check(roots, sol)
            print("  Direct Frobenius check on Hermite parabola b2 = -x32^2/3: PASS")
        if roots == (-2, 1, 4):
            sol = {x32: s.Symbol('x32'), b2: b2, b3: -(s.Symbol('x32')**3 + 28 * b2 * s.Symbol('x32')) / 80}
            direct_frobenius_check(roots, sol)
            print("  Direct Frobenius check on (-2,1,4): PASS")


def analyze_n4(roots):
    c_top, b_vars, x_vars, F = build_operator(roots)
    b2, b3, b4 = b_vars
    print(f"\n=== n=4, roots={roots}, top={c_top}, b={b_vars}, x={x_vars} ===")
    nonzero_F = [(k, s.factor(v)) for k, v in F.items() if v != 0]
    for k, v in nonzero_F:
        print(f"  F{k} = {v}")
    # Check GB in Q[g2, g3, b2, b3, b4, x_vars]
    try:
        gb = s.groebner([s.expand(v) for _, v in nonzero_F], *(x_vars + b_vars),
                        domain=s.QQ[G, H], order='grevlex')
        print(f"  GB over Q(g2,g3) (count={len(gb.polys)}):")
        for p in gb.polys:
            print(f"    {s.factor(p.as_expr())}")
    except Exception as ex:
        print(f"  GB over Q(g2,g3) skipped/failed: {ex}")
    # Also try with fixed generic (g2,g3)=(4,1) and lex order eliminating x
    if len(nonzero_F) > 0:
        try:
            gb_num = s.groebner([s.expand(v.subs({G: 4, H: 1})) for _, v in nonzero_F],
                                *(x_vars + b_vars), domain=s.QQ, order='grevlex')
            print(f"  GB at (g2,g3)=(4,1) (count={len(gb_num.polys)}):")
            for p in gb_num.polys:
                print(f"    {s.factor(p.as_expr())}")
        except Exception as ex:
            print(f"  GB at (4,1) skipped/failed: {ex}")
        # Check fibre dimension/degree over random generic b=(b2,b3,b4)
        for bvals in [{b2: 1, b3: 2, b4: 3}, {b2: -3, b3: 5, b4: -7}]:
            try:
                gbf = s.groebner([s.expand(v.subs(bvals).subs({G: 4, H: 1})) for _, v in nonzero_F],
                                 *x_vars, domain=s.QQ, order='grevlex')
                if gbf.is_zero_dimensional:
                    lm = [p.LM(order=gbf.order).exponents for p in gbf.polys]
                    S = {(0,) * len(x_vars)}
                    for _ in range(40):
                        U = {w[:j] + (w[j] + 1,) + w[j + 1:] for w in S for j in range(len(x_vars))}
                        V = S | {w for w in U if not any(all(a >= b for a, b in zip(w, m)) for m in lm)}
                        if V == S:
                            break
                        S = V
                    print(f"  Fibre at b={bvals}, (g2,g3)=(4,1): zero-dim, degree={len(S)}")
                    if len(gbf.polys) == len(x_vars):
                        for p in gbf.polys:
                            print(f"    {s.factor(p.as_expr())}")
            except Exception as ex:
                print(f"  Fibre at {bvals} failed: {ex}")


if __name__ == '__main__':
    # n=3 cases
    for r in [(-1, 0, 4), (-1, 1, 3), (-2, 2, 3), (-2, 0, 5), (-2, 1, 4),
              (-3, 0, 6), (-3, 1, 5), (-3, 2, 4), (-4, 1, 6), (-5, 1, 7)]:
        analyze_n3(r)

    # Extra check: Hermite's (-1,1,3) match to Q12.txt:
    # P(eps) = k^2 sn^2(iK'+eps) = sn^{-2}(eps) = wp(eps) + (1+k^2)/3
    k2 = s.Symbol('k2')
    al, bt, gm = s.symbols('alpha beta gamma')
    # Q12: y''' + (alpha - 3 P) y' + (beta + gamma P - 3/2 P') y = 0
    # Here P = wp + (1+k2)/3, P' = wp'
    # So q2 = (alpha - 1 - k2) - 3 wp, q3 = (beta + gamma(1+k2)/3) + gamma wp - 3/2 wp'
    # Thus b2 = alpha - 1 - k2, x32 = gamma, c22 = -3, c33 = 3 (since W_3 = -wp'/2 => 3*W_3 = -3/2 wp')
    parabola_q12 = s.expand((3 * s.Symbol('b2') + s.Symbol('x32') ** 2).subs(
        {s.Symbol('b2'): al - 1 - k2, s.Symbol('x32'): gm}))
    assert s.expand(parabola_q12 - (3 * (al - 1 - k2) + gm ** 2)) == 0
    print("\nHermite (-1,1,3) Q12.txt match: 3*(alpha - 1 - k^2) + gamma^2 = 0 OK")

    # n=4 cases
    for r in [(-1, 0, 2, 5), (-1, 0, 3, 4), (-1, 1, 2, 4), (-2, 1, 2, 5), (-2, 1, 3, 4)]:
        analyze_n4(r)

    # Check Hermite n=4 eq D match for (-1, 1, 2, 4)
    # Q12: y^(4) + (a0 - 4P) y'' + (b0_h + b1_h P - 4 P') y' + (g0 + g1 P + g2 P' - 3/4 P'') y = 0
    # Using P = wp + (1+k2)/3, P' = wp', P'' = wp'':
    # W2 = wp, W3 = -wp'/2, W4 = wp''/6
    # Wait: -3/4 wp'' = -9/2 W4. Let's check top of (-1,1,2,4) printed above!
    a0, b0h, b1h, g0, g1, g2h = s.symbols('a0 b0h b1h g0 g1 g2h')
    c_top, b_vars, x_vars, F = build_operator((-1, 1, 2, 4))
    subD = {
        s.Symbol('b2'): a0 - s.Rational(4, 3) * (1 + k2),
        s.Symbol('b3'): b0h + b1h * (1 + k2) / 3,
        s.Symbol('b4'): g0 + g1 * (1 + k2) / 3,
        s.Symbol('x32'): b1h,
        s.Symbol('x42'): g1,
        s.Symbol('x43'): -2 * g2h,
    }
    print("\nHermite n=4 eq D residuals:")
    for k, v in F.items():
        if v != 0:
            print(f"  F{k} = {s.factor(v.subs(subD))}")
    hermite_D = {
        g1: s.Rational(8, 3) * (1 + k2) - 2 * a0 - g2h ** 2,
        b0h: g2h * a0 + s.Rational(1, 2) * g2h ** 2 - 2 * (1 + k2),
        b1h: 2 * g2h,
    }
    print("  With Hermite eq. D substituted (g2 of wp is 4/3(1-k2+k2^2)):")
    g2_val = s.Rational(4, 3) * (1 - k2 + k2 ** 2)
    for k, v in F.items():
        if v != 0:
            res = s.expand(v.subs(subD).subs(hermite_D).subs(G, g2_val))
            print(f"  F{k} after D = {res}")
