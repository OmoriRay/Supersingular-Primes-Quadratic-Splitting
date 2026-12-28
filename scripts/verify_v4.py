"""Finite v4 checks using the existing integer enclosures for j and S."""
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, isqrt, lcm, prod

from verify_paper6_qcurve import Balls, norm_product


def primes(n):
    return [p for p in range(2, n+1) if all(p % i for i in range(2, isqrt(p)+1))]


def symbol(a, p):
    r = pow(a, (p-1)//2, p)
    return -1 if r == p-1 else r


def reduced(D):
    for a in range(1, isqrt(-D//3)+1):
        for b in range(1-a, a+1):
            c, rem = divmod(b*b-D, 4*a)
            if not rem and a <= c and (a < c or b >= 0) and gcd(a, b, c) == 1:
                yield a, b, c


def reduce_form(a, b, c):
    D = b*b-4*a*c
    while True:
        b = a-(a-b) % (2*a)
        c = (b*b-D)//(4*a)
        if a <= c:
            return a, abs(b) if a == c else b, c
        a, b, c = c, -b, a


def reverse(form):
    # Restrict to the even-value sublattice and divide the form by two.
    a, b, c = form
    if a % 2 == 0:
        return reduce_form(a//2, b, 2*c)
    k = c % 2
    return reduce_form(2*a, b+2*k*a, (c+k*(a+b))//2)


def pell(n):
    # 0 < 2B < A gives 2B^2 < n. Enumerate without real logarithms.
    for b in range(1, isqrt((n-1)//2)+1):
        a = isqrt(n+2*b*b)
        if a*a-2*b*b == n and gcd(a, b) == 1:
            yield a, b


def mul(x, y):
    a, b = x
    c, d = y
    return a*c+2*b*d, a*d+b*c


def signed_products(q, support, q_power=1):
    (base,) = pell(q)
    roots = []
    for r in support:
        (g,) = pell(r)
        roots.append(mul(g, g))
    for signs in product((-1, 1), repeat=len(roots)):
        v = base if q_power == 1 else mul(base, base)
        for (a, b), sign in zip(roots, signs):
            v = mul(v, (a, sign*b))
        a, b = v
        while 2*abs(b) > a:
            a, b = mul((a, abs(b)), (3, -2))
        assert 0 < 2*abs(b) < a
        yield a, abs(b)


def fricke_rows():
    rows = real = 0
    for support in [(7,), (7, 17)]:
        for q in [p for p in primes(193) if p % 8 == 1 and p > prod(support)]:
            n = q*prod(support)**2
            forms = set(reduced(-8*n))
            assert all(reverse(x) in forms and reverse(x) != x and
                       reverse(reverse(x)) == x for x in forms)
            axis, arc = set(), set()
            for x in forms:
                a, b, c = x
                if reduce_form(a, -b, c) == x:
                    assert b == 0
                    axis.add(x)
                elif reduce_form(a, -b, c) == reverse(x):
                    arc.add(min(x, reverse(x)))
            solutions = set(pell(n))
            assert len(axis) == 2*len(arc) == 2**(1+len(support))
            assert solutions == set(signed_products(q, support))
            assert solutions.isdisjoint(signed_products(q, support, 2))
            marked = set()
            for a, b in solutions:
                x = reduce_form(2*a, 4*b, a)
                assert (4*b)**2-8*a*a == -8*n and a % 2 == 1
                marked.add(min(x, reverse(x)))
            assert marked == arc
            rows += 1
            real += len(axis)//2+len(arc)
    print(f"Fricke rows={rows}, real quotient roots={real}")


def interval_norms(q, t, digits, params):
    # For D=-8qt^2 the imaginary numerator is sqrt(2qt^2).
    n = q*t*t
    balls = Balls(digits)
    balls.root = isqrt(2*n*balls.scale**2), 0, 1
    values = []
    for x in reduced(-8*n):
        if x < reverse(x):
            a, b, _ = x
            den = a if a % 2 == 0 else 2*a
            num = (-b//2+a*(b//2 % 2)) % den
            values.append(balls.fricke_value(1, den, num))
    assert len(values) == 12
    w = [norm_product(balls, (balls.add(balls.times(balls.one, h),
                                        balls.times(z, -k)) for z in values))
         for h, k in params]
    # Independent sign via the primitive Pell solutions only.
    arc = [balls.fricke_value(1, 2*a, -2*b) for a, b in pell(n)]
    assert len(arc) == 2  # t=7, hence even Type 1 contribution
    for (h, k), norm in zip(params, w):
        assert all(abs(y) <= r and abs(k*x-h*balls.scale) > k*r for x, y, r in arc)
        assert (norm < 0) == (sum(k*x > h*balls.scale for x, _, _ in arc) % 2 == 1)
    return w


def hasse_remainder(s, p):
    # Hasse polynomial in B for y^2=x^3+x^2+Bx. Reduce by the
    # quadratic whose two roots are the marked endpoint coefficients.
    m = (p-1)//2
    a = b = 0
    for k in range(m//2, -1, -1):
        c = comb(m, k)*comb(m-k, k)
        a, b = (c-4*b*pow(s+128, -1, p)) % p, (a+b*pow(4, -1, p)) % p
    return a, b


def norms():
    params = [(h, 3) for h in (-380, -160, -94, 1, 380)]
    values = interval_norms(17, 7, 220, params)
    assert values == interval_norms(17, 7, 285, params)
    assert [v < 0 for v in values] == [False, True, True, True, False]
    assert list(pell(17*7**2)) == [(29, 2), (31, 8)]
    for i, p, side in [(1, 383, -1), (2, 103, 1)]:
        h, k = params[i]
        s = h*pow(k, -1, p) % p
        assert (F(h, k)**2+49*F(h, k)-6656).denominator > 1
        assert values[i] % p == 0 and values[i] % (p*p)
        assert symbol(-34, p) == symbol(-2, p) == -1
        assert symbol(17, p) == symbol(14, p) == 1
        assert symbol(s*s-128**2, p) == side
        total, mult = s*s+49*s-6656, (s+272)**3
        assert (total*total-4*mult)*mult*(1728**2-1728*total+mult) % p
        assert hasse_remainder(s, p) == (0, 0)
        assert hasse_remainder(s+1, p) != (0, 0)
    assert values[2] % 47**2 == 0 and values[2] % 47**3
    print("Signed Fricke norms=5 at two precisions, hits=2, even valuation control=1")


def factors(n):
    return [p for p in primes(n) if n % p == 0]


def admissible(a, t):
    return (a % 2 == 1 and gcd(a, t) == 1 and prod(factors(a)) == a and
            all(r % 4 == 1 or any(symbol(l, r) == -1 for l in factors(2*t*a//r))
                for r in factors(a)))


def squarefree_rows():
    assert admissible(15, 1) and admissible(7*5, 1)
    assert not admissible(7*29, 1) and admissible(7*29, 3)
    assert not admissible(45, 1) and not admissible(15, 3)
    assert symbol(-5, 7) == 1 and symbol(5, 7) == -1
    count = 0
    for a, t, q in [(15, 1, 17), (35, 1, 41), (203, 3, 229), (5*13*17, 1, 1109)]:
        assert admissible(a, t) and q > a and q % 4 == 1 and factors(q) == [q]
        r2 = F(q, 32*a*t*t)
        for scale in (1, 2):
            n = 32*scale**2*a*t*t
            # Enumerate the unordered real pairs before marking q.
            actual = sorted(F(n*q, x*x) for x in range(1, isqrt(n*q)+1)
                            if n*q % x == 0 and gcd(x, n*q//x) == 1)
            blocks = [32*scale**2]+factors(a)+[p*p for p in factors(t)]
            predicted, wrong = [], []
            for take in product((0, 1), repeat=len(blocks)):
                v = prod(block for block, on in zip(blocks, take) if on)
                u = r2*v*v/(scale*scale)
                predicted.append(max(u, 1/u))
                other = r2*v*v/(3-scale)**2
                wrong.append(max(other, 1/other))
            assert sorted(predicted) == actual and len(actual) % 2 == 0
            assert sorted(wrong) != actual
            count += len(actual)
    print(f"Composite sign branch pairs={count}, local pass/fail and square factors checked")


def allocations():
    # Multiply integral antidiagonal matrices for v and v0. At common
    # primes the reference contribution must still be subtracted once.
    def val(n, r):
        k = 0
        while n % r == 0:
            n //= r
            k += 1
        return k

    v0 = 3*5*7
    m, f = 137, 8
    trials = rejected = 0
    for v in [11*13, 3*13, 3*5*11, 3*5*7]:
        for b0 in range(1, v0+1):
            if v0 % b0:
                continue
            c0 = -8*m*f*f*v0//b0
            for b in range(1, v+1):
                if v % b:
                    continue
                c = -8*m*f*f*v//b
                x, y = b*c0, c*b0
                assert x*y == (8*m)**2*f**4*v*v0
                for r in set(factors(v)+factors(v0)):
                    pair = val(x, r)-val(c0, r), val(y, r)-val(b0, r)
                    assert min(pair) == 0 and sum(pair) == int(v % r == 0)
                    if v % r == v0 % r == 0:
                        # Wrong diagonal orientation can force a negative exponent.
                        rejected += min(val(x, r)-val(b0, r), val(y, r)-val(c0, r)) < 0
                trials += 1
    assert rejected > 0
    print(f"Shared and disjoint ideal allocations={trials}, reversed local pairs rejected={rejected}")


def separable(poly, p):
    # Test for primes omitted by the discriminant in the sharpness proof.
    a = [c % p for c in poly]
    b = [i*c % p for i, c in enumerate(a)][1:]
    while b:
        if not b[-1]:
            b.pop()
            continue
        while len(a) >= len(b):
            k = a[-1]*pow(b[-1], -1, p)
            for i in range(-len(b), 0):
                a[i] = (a[i]-k*b[i]) % p
            a.pop()
        a, b = b, a
    return len(a) == 1


def height_certificates():
    import verify_paper6_extensions as ball

    used = set()
    for q, repeated, root in [(5, 151, 101), (13, 103, 23), (17, 127, 73)]:
        D = -512*q
        forms = list(reduced(D))
        weight = sum(F(1, a) for a, _, _ in forms)
        assert weight >= 1 and (1, 0, -D//4) in forms
        # Exact integer threshold for H, with a failing one-unit decrement.
        h2 = -D*weight**2
        bound = isqrt((h2.numerator-1)//h2.denominator)+1
        assert (bound-1)**2 < h2 <= bound**2 and -D <= bound**2
        # Reconstruct H_D using the independent j-series enclosure.
        coeff = [ball.ONE]
        for a, b, _ in forms:
            z = ball.times(ball.j_ball(D, a, b), -1)
            c = [ball.mul(u, z) for u in coeff]
            coeff = [c[0]]+[ball.add(u, v) for u, v in zip(c[1:], coeff)]+[coeff[-1]]
        poly = [ball.integer(u) for u in coeff]

        def value(j, mod):
            return sum(c*pow(j, i, mod) for i, c in enumerate(poly)) % mod

        assert not separable(poly, repeated) and not value(root, repeated)
        assert sum(i*c*root**(i-1) for i, c in enumerate(poly) if i) % repeated == 0
        assert sum(not value(root+i*repeated, repeated**2) for i in range(repeated)) != 1
        p = next(p for p in primes(5000) if p > 7 and p not in used and
                 p % 8 == 7 and symbol(p, q) == 1 and value(0, p) and value(1728, p)
                 and separable(poly, p))
        used.add(p)
        j = next(j for j in range(p) if not value(j, p))
        lifts = [a for a in range(1, 2*p*p, 2) if (a-2*j) % p == 0]
        good = [a for a in lifts if value(a*pow(2, -1, p*p), p*p)]
        assert len(good) == p-1 and symbol(D, p) == -1
        # The omitted lift would give valuation at least two.
        bad, = set(lifts)-set(good)
        assert sum(c*bad**i*2**(len(poly)-1-i) for i, c in enumerate(poly)) % p**2 == 0
        k = j*pow(1728-j, -1, p) % p
        assert sum(symbol(x**3+3*k*x+2*k, p) for x in range(p)) == 0
    assert len(used) == 3
    print(f"Height thresholds and simple-root lifts=3, distinct primes={sorted(used)}")


def sieve():
    tests = inversions = 0
    for D in (-7, -20, -56):
        for a, b, c in reduced(D):
            g = {}
            for p in [3, 5, 7, 11, 13]:
                if D % p == 0:
                    continue
                zeros = sum((a*x*x+b*x*y+c*y*y) % p == 0
                            for x, y in product(range(p), repeat=2))
                g[p] = F(zeros, p*p)
                assert zeros == 1+(p-1)*(1+symbol(D, p))
                assert zeros != (p-1)*(1+symbol(D, p))  # missing origin
                tests += 1
            indices = [d for d in range(1, 40)
                       if prod(p for p in g if d % p == 0) == d]

            def density(d):
                return prod(v for p, v in g.items() if d % p == 0)

            H = {d: prod(v/(1-v) for p, v in g.items() if d % p == 0) for d in indices}
            G = sum(H.values())
            sign = {d: (-1)**len(factors(d)) for d in indices}
            lam = {i: sum(sign[d//i]*sign[d]*H[d] for d in indices if d % i == 0)
                   / (G*density(i)) for i in indices}
            assert lam[1] == 1
            inversions += 1
            assert sum(lam[i]*lam[j]*density(lcm(i, j))
                       for i, j in product(indices, repeat=2)) == 1/G
    averages = 0
    for a, f, h in product((1, 15, 35), (1, 8), (3, 5, 15, 35, 105)):
        units = [q for q in range(h) if gcd(q, h) == 1]
        assert sum(prod(1+symbol(-8*a*f*f*q, p) for p in factors(h))
                   for q in units) == len(units)
        averages += 1
    print(f"Sieve densities={tests}, Selberg inversions={inversions}, CRT height means={averages}")


def twist_and_budget():
    # Verify the Euler coefficients by convolution, including powers of two.
    chars = [{1: 1, 3: -1, 5: 1, 7: -1}, {1: 1, 3: -1, 5: -1, 7: 1},
             {1: 1, 3: 1, 5: -1, 7: -1}]
    limit = 512
    coeff = [0]+[1]*limit
    for chi in chars:
        out = [0]*(limit+1)
        for i in range(1, limit+1):
            for j in range(1, limit//i+1):
                out[i*j] += coeff[i]*chi.get(j % 8, 0)
        coeff = out
    for n in range(1, limit+1):
        expected = 1
        m = n
        for p in factors(n):
            e = 0
            while m % p == 0:
                e, m = e+1, m//p
            if p != 2:
                expected *= comb(e+3, 3) if p % 8 == 1 else (0 if e % 2 else e//2+1)
        assert coeff[n] == expected
    signs = [chars[0][(a*a-2*b*b) % 4] for a in (1, 3) for b in range(4)]
    assert signs == [1, -1, 1, -1]*2 and sum(signs) == 0
    split = [p for p in primes(500) if p % 8 in (1, 7)]
    assert [p for p in split if chars[0][p % 8] == 1] == [p for p in primes(500) if p % 8 == 1]
    assert 7 in split and chars[0][7] == -1
    # log 2 > 2/3 by the atanh series; exp(5/3)>5 by a partial sum.
    assert F(1, 320)/F(2, 3) < F(1, 200)
    assert sum(F(5, 3)**i/d for i, d in enumerate((1, 1, 2, 6, 24, 120))) > 5
    assert F(1, 100) > F(1, 10**5)+F(5, 3)/200
    assert F(16, 50) < F(1, 3) and F(16, 48) >= F(1, 3)
    assert F(1, 320)+F(1, 8)+F(1, 3) < F(1, 2)
    assert F(1, 320)+F(1, 8)+F(3, 8) >= F(1, 2)
    print(f"Euler coefficients={limit}, residue twists and strict sampling margins checked")


if __name__ == "__main__":
    fricke_rows()
    norms()
    squarefree_rows()
    allocations()
    height_certificates()
    sieve()
    twist_and_budget()
    print("v4 exact arithmetic and mutation checks PASS")
