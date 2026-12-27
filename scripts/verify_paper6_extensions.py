"""Paper 6 certificates. Python 3.10+ standard library, no floating point."""
from fractions import Fraction
from functools import cache
from math import factorial, gcd, isqrt

if not __debug__:
    raise RuntimeError('Assertions must be enabled.')

SCALE = 10**640
TERMS = 950

# Integer balls and q-series.
# A ball (x,y,r) means |Re(z)*SCALE-x| + |Im(z)*SCALE-y| <= r.
def add(u, v):
    return u[0]+v[0], u[1]+v[1], u[2]+v[2]


def times(u, n):
    return u[0]*n, u[1]*n, u[2]*abs(n)


def divide(u, n):
    return u[0]//n, u[1]//n, u[2]//n+3


def mul(u, v):
    x, y, r = u
    a, b, s = v
    e = (abs(x)+abs(y)+r)*s + (abs(a)+abs(b))*r
    return (x*a-y*b)//SCALE, (x*b+y*a)//SCALE, e//SCALE+3


def atan_inv(n):
    a, k, val = n, 0, 0
    while a <= SCALE:
        val += (-1)**k * (SCALE//((2*k+1)*a))
        a *= n*n
        k += 1
    return val, 0, k+1


PI = add(times(atan_inv(5), 16), times(atan_inv(239), -4))
ONE = (SCALE, 0, 0)


def exp_ball(z):
    w = divide(z, 4096)
    assert 4*(abs(w[0])+abs(w[1])+w[2]) <= SCALE
    t = ONE
    for k in range(300, 0, -1):
        t = add(ONE, divide(mul(t, w), k))
    assert 2*SCALE < 4**301*factorial(301)
    t = add(t, (0, 0, 1))
    for _ in range(12):
        t = mul(t, t)
    return t


def convolution(a, b):
    return [sum(a[k]*b[i-k] for k in range(i+1)) for i in range(len(a))]


def j_series():
    # q*j(q) = E4(q)^3 / (Delta(q)/q). No product formula needed.
    n = TERMS+2
    e4, e6 = [1]+[0]*n, [1]+[0]*n
    for k in range(1, n+1):
        for i in range(k, n+1, k):
            e4[i] += 240*k**3
            e6[i] -= 504*k**5
    coeff = convolution(e4, convolution(e4, e4))
    delta = []
    for x, y in list(zip(coeff, convolution(e6, e6)))[1:]:
        assert (x-y) % 1728 == 0
        delta.append((x-y)//1728)
    assert delta[0] == 1
    # sigma_j(m) <= m^(j+1). From m=20 the majorants decrease
    # at least geometrically by 1/2 for both weights.
    def majorant(power, factor):
        assert 2*21**power < 10*20**power
        return 1+factor*(sum(Fraction(m**power, 10**m) for m in range(1, 20))
                         + 2*Fraction(20**power, 10**20))

    a, b = majorant(4, 240), majorant(6, 504)
    assert a < 2401 and 10*(a**3+b**2) < 1728*10**12
    assert 8*2401**3 < 10**12
    # |Delta/q| < 10^12 at radius 1/10. On radius 1/40 its
    # distance from 1 is < 7/8 by Cauchy and the first 32 terms.
    assert (sum(Fraction(abs(delta[i]), 40**i) for i in range(1, 33))
            + Fraction(2*10**12, 4**33) < Fraction(7, 8))
    coeff.pop()
    for i in range(1, n):
        coeff[i] -= sum(delta[k]*coeff[i-k] for k in range(1, i+1))
    assert coeff[:4] == [1, 744, 196884, 21493760]
    return coeff[1:]


SERIES = j_series()


@cache
def j_ball(D, a, b):
    w = (-isqrt(-D*SCALE*SCALE), -b*SCALE, 1)
    z = divide(mul(PI, w), a)
    q = exp_ball(z)
    # On |q|=1/40, |q*j(q)| < 8*2401^3 < 10^12.
    # On |q|<1/200 the tail after q^TERMS has l1 norm <1/SCALE.
    assert 200*(isqrt(q[0]**2+q[1]**2)+1+q[2]) < SCALE
    assert 10**15*SCALE < 5**(TERMS+1)
    v = (0, 0, 0)
    for c in reversed(SERIES):
        x, y, r = mul(v, q)
        v = x+c*SCALE, y, r
    return add(add(v, exp_ball(times(z, -1))), (0, 0, 1))


def forms(D):
    for a in range(1, isqrt(-D//3)+1):
        for b in range(-a, a+1):
            c, rem = divmod(b*b-D, 4*a)
            if rem or gcd(a, b, c) != 1 or c < a:
                continue
            if b >= 0 or abs(b) < a < c:
                yield a, b


def integer(u):
    x, y, r = u
    n = (x+SCALE//2)//SCALE
    assert abs(y)+abs(x-n*SCALE) <= r and 2*r < SCALE
    return n


def evaluate(coeff, x, modulus=None):
    v = 0
    for c in reversed(coeff):
        v = v*x+c
        if modulus:
            v %= modulus
    return v


@cache
def hilbert(f):
    """Reconstruct H_{-3 f^2} coefficient by coefficient, low degree first."""
    D = -3*f*f
    coeff = [ONE]
    for a, b in forms(D):
        z = times(j_ball(D, a, b), -1)
        coeff = [add(u, mul(z, v)) for u, v in zip(
            [(0, 0, 0)]+coeff, coeff+[(0, 0, 0)])]
    H = tuple(map(integer, coeff))
    assert H[-1] == 1
    return H


def resultant(H, P):
    # Euclidean resultant over Q. H monic, so this is prod_z P(z).
    a, b = list(map(Fraction, H)), list(map(Fraction, P))
    factor = Fraction(1)
    while len(b) > 1:
        m, n = len(a)-1, len(b)-1
        while len(a) >= len(b):
            c = a[-1]/b[-1]
            for i in range(1, len(b)+1):
                a[-i] -= c*b[-i]
            while a and not a[-1]:
                a.pop()
        assert a
        factor *= (-1)**(m*n)*b[-1]**(m-len(a)+1)
        a, b = b, a
    answer = factor*b[0]**(len(a)-1)
    assert answer.denominator == 1
    return answer.numerator


def leg(x, p):
    z = pow(x, (p-1)//2, p)
    return -1 if z == p-1 else z


def prime(p):
    return p > 1 and all(p % j for j in range(2, isqrt(p)+1))


def valuation(w, p):
    assert w
    e = 0
    while not w % p:
        w //= p
        e += 1
    return e


def primitive(coeff):
    g = gcd(*coeff)
    return tuple(c//g for c in coeff)


def shifted(pol, x, b=900):
    # b^n pol((3X-x)/b); all examples have a power-basis generator.
    a = [1]
    for i, c in enumerate(reversed(pol[:-1]), 1):
        a = [3*u-x*v for u, v in zip([0]+a, a+[0])]
        a[0] += c*b**i
    return primitive(a)


def tie(k=654):
    # c=sqrt(2)/k. Quotient by the rational 2-torsion point (c,0)
    # on y^2=(x-1)(x^2-c^2). Pairs are coordinates in Q(sqrt(2)).
    def product(x, y):
        a, b = x
        c, d = y
        return a*c+2*b*d, a*d+b*c

    def power(x, n):
        y = 1, 0
        for _ in range(n):
            y = product(x, y)
        return y

    num = product((16, 0), power((k*k+66, -30*k), 3))
    den = product((4, -2*k), power((k, 1), 4))
    a, b = product(num, (den[0], -den[1]))
    m = den[0]**2-2*den[1]**2
    if m < 0:
        a, b, m = -a, -b, -m
    g = gcd(a, b, m)
    # Original rectangular curve has j > j(2i) = 287496.
    assert 64*(k*k+6)**3 > 287496*2*(k*k-2)**2
    assert integer(j_ball(-16, 1, 0)) == 287496
    return a//g, b//g, m//g


def check_near_tie(a, b, m):
    # Simultaneously bracket the two upper endpoints and their perturbations.
    # A(r/2) and B(r) both have imaginary part r/2 in this range.
    assert b < 0
    delta = Fraction(839, 10**60)
    n = 10**40
    y = isqrt(2*n*n)
    hi = Fraction(a*n-b*(y+1), m*n)
    lo = Fraction(a*n-b*y, m*n)
    small = Fraction(a*n+b*(y+1), m*n)
    large = Fraction(a*n+b*y, m*n)
    assert 4000 < lo < hi < 5000 and -4000 < small < large < -2000

    def compare(r, axis, cut):
        u, v = r.numerator, r.denominator
        x, y0, err = j_ball(-4*u*u, 2*v, -2*v*axis)
        diff = x*cut.denominator-SCALE*cut.numerator
        assert abs(y0) <= err and abs(diff) > err*cut.denominator
        return diff > 0

    left, right = Fraction(2), Fraction(3)
    for _ in range(110):
        mid = (left+right)/2
        if compare(mid, 0, lo):
            right = mid
        else:
            left = mid
    left -= Fraction(1, 10**32)
    right += Fraction(1, 10**32)
    assert right-left < Fraction(1, 10**31)
    assert not compare(left, 0, lo) and compare(right, 0, hi+delta)
    assert compare(left, 1, large+delta) and not compare(right, 1, small)
    # For f=40, r=5/sqrt(12) is below 4/U, but above 1/U.
    assert 25*right**2 < 12*16 and 25*left**2 > 12
    assert 9*25 > 12*right**2
    print("Tie: equal upper endpoints by 2-isogenies; after +839/10^60, "
          "0 < gap < 10^-31. Folded lower endpoint selects q=5.")


def negative_sign(f, P):
    D = -3*f*f
    count = total = 0
    for a, b in forms(D):
        c = (b*b-D)//(4*a)
        if b and abs(b) != a and a != c:
            continue
        total += 1
        z = j_ball(D, a, b)
        v = (0, 0, 0)
        for h in reversed(P):
            v = add(mul(v, z), times(ONE, h))
        x, y, err = v
        assert abs(y) <= err < abs(x)
        count += x < 0
    assert total == 8 and count % 2 == 1
    return count


P0 = 839
J0 = 34
TWO = (-2, 0, 1)
FIVE = (-5, 0, 1)
CUBIC = (-1, -2, 1, 1)
MIXED = (-2, 0, 0, 1)


def witness(name, pol, root, a, b, m, rows):
    # J=(a+b*theta)/m. For shifts m=3. For the tie theta=sqrt(2).
    if m == 3:
        P = shifted(pol, a, b)
    else:
        assert pol == TWO
        P = primitive((a*a-2*b*b, -2*a*m, m*m))
    assert gcd(*P) == 1 and P[-1] > 1  # irreducible by the affine change
    p = P0
    base_roots = [i for i in range(p) if not evaluate(pol, i, p)]
    assert len(base_roots) == (1 if pol == MIXED else len(pol)-1)
    assert root in base_roots and b*m % p
    assert (a+b*root-m*J0) % p == 0
    assert evaluate(P, J0, p) == 0
    assert all(evaluate(P, j, p) for j in (0, 1728))
    assert evaluate([i*c for i, c in enumerate(P)][1:], J0, p)
    report = []
    for f in rows:
        H = hilbert(f)
        assert evaluate(H, J0, p) == 0
        common = [x for x in range(p)
                  if not evaluate(P, x, p) and not evaluate(H, x, p)]
        assert common == [J0]
        W = resultant(H, P)
        assert W < 0 and valuation(W, p) == 1
        count = negative_sign(f, P)
        # Hensel lift the simple root of the generator and check ideal valuation.
        p2 = p*p
        lifts = [u for u in range(root, p2, p) if not evaluate(pol, u, p2)]
        assert len(lifts) == 1
        j2 = (a+b*lifts[0])*pow(m, -1, p2) % p2
        assert not evaluate(P, j2, p2)
        assert evaluate(H, j2, p2) % p == 0 and evaluate(H, j2, p2) != 0
        report.append(f"f={f}: W<0 ({count}/8), v839=1")
    print(f"{name}: (839, theta-{root}), degree 1, " + ", ".join(report))


def point_count(p, j):
    k = j*pow(1728-j, -1, p) % p
    assert p > 3 and k*(k+1) % p
    return 1+sum(1+leg(x**3+3*k*x+2*k, p) for x in range(p))


def local_checks():
    p = P0
    assert prime(p) and p % (8*3*5*7) == 8*3*5*7-1
    assert all(leg(d, p) == -1 for d in (-3, -4, -8, -7, -20, -24))
    assert all(leg(d, p) == 1 for d in (5, 8, 12, 28, 24))
    assert point_count(p, J0) == 840
    # Same j, different conductors. Test the primitive norm restriction.
    assert p < 3*40*56
    norm = 9*40**2*56**2
    assert 13408**2+p*32**2 == 4*norm and gcd(13408, 32, 35) == 1
    print("p=839, j=34, #E(F_p)=840; inert -3,-4,-8,-7,-20,-24; "
          "split 5,8,12,28,24. Collision and primitive norm checked.")


def varying_discriminant():
    # Direct signed resultant for the two-prime construction. This small
    # example uses no exclusion product. The odd divisor v=5 selects B.
    ell, q, f = 5, 13, 8
    d = -8*ell*q
    D = d*f*f
    p = 919
    assert prime(p) and prime(ell) and prime(q)
    assert ell % 4 == q % 4 == 1 and D == -33280
    assert all(leg(-1, r) == 1 for r in (ell, q))
    assert leg(d, p) == -1 and p % 8 == 7
    assert all(leg(r, p) == 1 for r in (2, ell, q))
    assert all(leg(-r, p) == -1 for r in (1, 2, ell, q, ell*q))
    v, count = ONE, 0
    for a, b in forms(D):
        v = mul(v, add(times(j_ball(D, a, b), 2), times(ONE, -1)))
        count += 1
    w = integer(v)
    assert count == 32 and w < 0 and valuation(w, p) == 1
    assert point_count(p, pow(2, -1, p)) == p+1
    assert 10**544 < -w < 10**545
    print("D=-33280, J=1/2: 32 factors, negative norm, v919=1, #E(F_919)=920.")


def scope_checks():
    for modulus in range(2, 257):
        units = [a for a in range(1, modulus) if gcd(a, modulus) == 1]
        forced = {(-a*a) % modulus for a in units}
        assert (len(forced) == 1) == (24 % modulus == 0)
        if modulus == 5:
            assert forced == {1, 4}
        if modulus == 17:
            assert forced - {pow(a, 4, modulus) for a in units}
    # Several exact ties, plus lower/upper coincidences across the two axes.
    for upper_a, upper_b in (((3, 4, 7), (3, 4, 7)), ((8, 12), (2, 8, 12)),
                             ((3, 6), (Fraction(4, 3), 6)), ((), (2, 7))):
        intervals = [(Fraction(4, u), u) for u in upper_a]
        intervals += [(Fraction(1, u), u) for u in upper_b]
        endpoints = [v for pair in intervals for v in pair]
        R = max(v for v in endpoints if endpoints.count(v) % 2)
        lower = max([Fraction(R, 2)]+[v for v in endpoints if v < R])
        r = Fraction(lower+R, 2)
        assert sum(a < r < b for a, b in intervals) % 2
        assert all(sum(a < v < b for a, b in intervals) % 2 == 0
                   for v in (r*k for k in range(2, 100)) if v not in endpoints)


def main():
    for f in (40, 56):
        H = hilbert(f)
        assert len(H) == 25
    scope_checks()
    varying_discriminant()
    local_checks()
    for name, pol, root, shift in (
        ("Q(sqrt(2))", TWO, 810, -646),
        ("Q(sqrt(5))", FIVE, 156, -1024),
        ("Q(2cos(2pi/7))", CUBIC, 714, 1015),
        ("Q(cbrt(2))", MIXED, 160, -2107),
    ):
        witness(name, pol, root, shift, 900, 3, (40, 56))
    witness("Both above 1728", TWO, 29, 20986, 900, 3, (40,))
    a, b, m = tie()
    check_near_tie(a, b, m)
    witness("Exact tie", TWO, 810, a, b, m, (40,))
    n = 10**60
    witness("Near tie", TWO, 810, a*n+839*m, b*n, m*n, (40,))
    print("PASS: 12 signed norms, 8 examples, ideal valuations, "
          "simultaneous splitting and supersingularity.")
    print("Scope: minus-square classes (moduli 2..256 checked). "
          "Degree one is guaranteed in Q(j); extensions can increase it.")
    print("Proof only: all-x exp(c log_2 x / (log_3 x)^2); "
          "subsequence (log x)^(2-eps).")


if __name__ == "__main__":
    main()
