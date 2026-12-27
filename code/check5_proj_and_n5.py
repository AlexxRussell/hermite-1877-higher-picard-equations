"""Check 5:
1. Verify ordinary degree of B' (and A) in P^{10} (with coordinates [1:b:c:d:e:a:y:p:u:v:q])
   vs projection degree onto A^4_{(b,c,d,e)}!
2. Check exact component/degree structure of a few more n=5, m=2 rows:
   (-2, 1, 2, 3, 6), (-2, 0, 2, 3, 7), (-2, 0, 1, 4, 7).
"""
import signal
import sympy as s
from math import prod
from itertools import product

signal.alarm(150)

G, H = s.symbols('g2 g3')


def test_ordinary_deg_Bprime():
    """Intersect B' with 4 generic affine hyperplanes in A^{10} (b,c,d,e,a,y,p,u,v,q)!"""
    a, p, c, e = s.symbols('a p c e')
    q = -6 * a - s.Rational(3, 2) * p
    u = -a * p * (4 * a + p) / 300
    v = -(4 * a + p) * (12 * a + p) / 60
    y = (24 * a**2 + 4 * a * p + p**2) / 60
    b = -(12 * a**2 + 4 * a * p + p**2) / 180
    d = (4 * a**3 * p + a**2 * p**2 - 600 * a * c + 4500 * G) / 1500
    coords = [b, c, d, e, a, y, p, u, v, q]
    # Note: in weighted degree (wt(b)=2, wt(c)=3, wt(d)=4, wt(e)=5, wt(x_{ik})=i-k):
    # Wait: wt(a)=1, wt(p)=1, wt(q)=1, wt(y)=2, wt(v)=2, wt(u)=3, wt(b)=2, wt(c)=3, wt(d)=4, wt(e)=5!
    # Every single coordinate of B' is weighted-homogeneous of degree (2,3,4,5,1,2,1,3,2,1)
    # when wt(g2)=4!
    # Now intersect B' with 4 truly generic affine hyperplanes (ordinary degree in P^{10})!
    import random
    rng = random.Random(42)
    eqs = []
    for _ in range(4):
        expr = rng.randint(-7, 7) + sum(rng.randint(-7, 7) * crd.subs(G, 4) for crd in coords)
        eqs.append(s.expand(expr))
    # Eliminate e and c linearly first!
    sol_e = s.solve(eqs[0], e)[0]
    eqs1 = [s.expand(eq.subs(e, sol_e)) for eq in eqs[1:]]
    # c appears linearly in eqs1: coeff of c is (const + const*a)
    # Clear denom after solving c
    sol_c = s.solve(eqs1[0], c)[0]
    f1 = s.expand(s.numer(s.cancel(eqs1[1].subs(c, sol_c))))
    f2 = s.expand(s.numer(s.cancel(eqs1[2].subs(c, sol_c))))
    print(f"B' generic 4-plane slice: deg(f1)={s.Poly(f1, a, p).total_degree()}, deg(f2)={s.Poly(f2, a, p).total_degree()}")
    res = s.Poly(s.resultant(f1, f2, p), a, domain=s.QQ)
    # Check roots at a where denom of sol_c vanishes:
    den_c = s.Poly(s.denom(s.cancel(sol_c)), a, domain=s.QQ)
    bad = res.gcd(den_c)
    print(f"  Resultant deg_a = {res.degree()}, gcd with denom(c) deg = {bad.degree()}")
    print(f"  Wait! Ordinary degree of B' in P^{{10}} = deg_a(res / bad) = {res.degree() - bad.degree()}? Check sqfree: {res.gcd(res.diff()).degree()==0}")
    # Also check fibre over generic (b,c,d,e) WITH linear perturbations of b,c,d,e (projection from the x-space)
    # Wait: in (b,c,d,e,a,y,p,u,v,q), projection onto (b,c,d,e) has centre {b=c=d=e=0} in P^{10}!
    # Does B' closure meet {b=c=d=e=0} at infinity?
    # Look at highest deg in (a,p,c,e): b ~ -(12a^2+4ap+p^2)/180 (deg 2), c (deg 1), d ~ a^2p(4a+p)/1500 (deg 4), e (deg 1), u ~ -ap(4a+p)/300 (deg 3)!
    # If a -> inf, p = 0, c=0, e=0: d = 3G (finite!), b = -12a^2/180 (deg 2), y = 24a^2/60 (deg 2), v = -48a^2/60 (deg 2), q = -6a -> b != 0!
    # If p -> inf, a = 0, c=0, e=0: b = -p^2/180 (deg 2), d = 3G, u = 0 -> b != 0!
    # If a = 1, p = -4a + eps? Wait: p = -2a +- 2i sqrt(2) a makes b = 0!
    # WHOA!! Check 12 a^2 + 4 a p + p^2 = 0 AND a^2 p (4a + p) = 0:
    #   If p = 0 -> 12 a^2 = 0 -> a = 0.
    #   If p = -4a -> 12 a^2 - 16 a^2 + 16 a^2 = 12 a^2 = 0 -> a = 0!
    #   WAIT: what about d = (a^2 p(4a+p) - 600ac)/1500 = 0, so c = a p(4a+p)/600 (deg 3!), b = 0, e = 0?
    #   No! Homogenizing with t: d = a^2 p(4a+p) - 600 a c t^2; at t=0, d=0 -> a^2 p(4a+p)=0 -> a=0 or p=0 or p=-4a; with b=0 -> a=p=0!
    #   Then c, e remain free, which gives b=d=0, c!=0 or e!=0! Not {b=c=d=e=0}!
    #   So B'_inf does NOT meet {b=c=d=e=0}! Wait why was res.degree() != 8 above? Let's print!


def test_Bprime_proj_center_in_P10():
    """Check whether the curve b=c=d=e=0 meets the closure of B' in P^{10},
    Wait: use homogeneous coords [t:b:c:d:e:a:y:p:u:v:q] and check B' via 4 random planes containing {b=c=d=e=0} vs general planes!"""
    # Actually 4 random linear forms in (b,c,d,e) alone intersect B' in 8 points (projection degree).
    # 4 random linear forms in ALL 10 vars intersect B' in ordinary degree of B' in P^{10}!
    # Wait: if closure(B') meets {b=c=d=e=0} at infinity, then ordinary_deg(B') > 8!
    # Let's check using deg 1 parametrization of (c, e): take a = 0, p = 0, c = 0, e = 0? No, as (a,p,c,e) -> inf:
    # Take p = 0, a = lambda, c = lambda^3, e = 0? No, b = -lambda^2/15 -> b != 0.
    # Take a = 0, p = 0, c = lambda, e = 0 -> c != 0.
    # Wait: WHAT ABOUT the affine coordinates of B' having degree 4, so the closure of B' in P^{10} is NOT disjoint from {b=c=d=e=0} along a curve?
    # Let's check with a 1-parameter limit (a,p,c,e) = (t^alpha, ...)!
    # We'll just see what `res.degree()` prints above!
    a, p, c, e = s.symbols('a p c e')
    b = -(12 * a**2 + 4 * a * p + p**2) / 180
    d = (4 * a**3 * p + a**2 * p**2 - 600 * a * c + 4500 * 4) / 1500
    import random
    rng = random.Random(123)
    eqs = [s.expand(rng.randint(-5, 5) + rng.randint(-5, 5)*b + rng.randint(-5, 5)*c + rng.randint(-5, 5)*d + rng.randint(-5, 5)*e) for _ in range(4)]
    sol_e = s.solve(eqs[0], e)[0]
    eqs1 = [s.expand(eq.subs(e, sol_e)) for eq in eqs[1:]]
    sol_c = s.solve(eqs1[0], c)[0]
    f1 = s.expand(s.numer(s.cancel(eqs1[1].subs(c, sol_c))))
    f2 = s.expand(s.numer(s.cancel(eqs1[2].subs(c, sol_c))))
    res = s.Poly(s.resultant(f1, f2, p), a, domain=s.QQ)
    den_c = s.Poly(s.denom(s.cancel(sol_c)), a, domain=s.QQ)
    print(f"B' projection (b,c,d,e) random 4-plane: deg(res)={res.degree()}, gcd_den={res.gcd(den_c).degree()}, net={res.degree()-res.gcd(den_c).degree()}")


def test_more_n5_m2():
    """Check a few more n=5, m=2 rows using direct Laurent window (g2=4, g3=1, random b)."""
    from check1_low_orders import build_operator
    for roots in [(-2, 1, 2, 3, 6), (-2, 0, 2, 3, 7), (-2, 0, 1, 4, 7)]:
        print(f"\n=== n=5, roots={roots} ===")
        c_top, b_vars, x_vars, F = build_operator(roots)
        print(f"  num x_vars={len(x_vars)}, nonzero F={sum(1 for v in F.values() if v != 0)}")
        # Check fibre degree at generic b=(1,2,3,5), g2=4, g3=1 using flint/sympy?
        bvals = dict(zip(b_vars, [1, 2, 3, 5]))
        gvals = {G: 4, H: 1}
        polys = [s.expand(v.subs(bvals).subs(gvals)) for v in F.values() if v != 0]
        # Count Kostka degree first
        from functools import lru_cache
        @lru_cache(None)
        def chains(row):
            if len(row) == 1:
                return int(row == (0,))
            k = len(row) - 1
            return sum(chains(t) for t in product(*(range(x0, x1) for x0, x1 in zip(row, row[1:])))
                       if sum(t) == k * (k - 1) // 2)
        print(f"  B* (Kostka) = {chains(roots)}")
        # Check the first few simple obstructions (shift 2 or 3) to see if they factor!
        for k, v in sorted(F.items()):
            if k[1] - k[0] <= 3 and v != 0:
                print(f"  F{k} = {s.factor(v)}")


if __name__ == '__main__':
    test_ordinary_deg_Bprime()
    test_Bprime_proj_center_in_P10()
    test_more_n5_m2()
