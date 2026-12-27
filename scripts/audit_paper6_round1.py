"""Independent finite checks for Paper 6. Standard Python 3.10+.

No imported witness data or numerical CM rounding. Classical modular polynomials
come from the Laurent series by power sums. Coefficients are low degree first.
The program tests finite cases only.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import gcd, isqrt, prod

if not __debug__:
    raise RuntimeError("Run without -O. All numerical checks require assertions.")


def primes(n):
    sieve = bytearray([1]) * (n + 1)
    for a in range(2, isqrt(n) + 1):
        if sieve[a]:
            sieve[a*a::a] = bytes((n - a*a)//a + 1)
    return [i for i in range(2, n + 1) if sieve[i]]


def symbol(x, p):
    a = pow(x, (p-1)//2, p)
    return -1 if a == p-1 else a


def value(poly, x, m):
    y = 0
    for c in reversed(poly):
        y = (y*x + c) % m
    return y


def product(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def quotient(a, b):
    assert b[-1] == 1
    r = a[:]
    c = [0] * (len(a)-len(b)+1)
    for k in reversed(range(len(c))):
        c[k] = r[k+len(b)-1]
        for j, y in enumerate(b):
            r[k+j] -= c[k]*y
    assert not any(r)
    return c


def truncated(a, b, n, m):
    # Pack small nonnegative residues into disjoint limbs without carries.
    width = ((n+1).bit_length()+2*m.bit_length()+7)//8
    def pack(row):
        return int.from_bytes(b''.join(x.to_bytes(width, 'little') for x in row),
                              'little')
    data = (pack(a)*pack(b)).to_bytes(width*(len(a)+len(b)-1), 'little')
    return [int.from_bytes(data[i:i+width], 'little') % m
            for i in range(0, (n+1)*width, width)]


def j_series(n, m):
    # q*j = E4^3 * product(1-q^m)^(-24).
    e = [1]+[0]*n
    for i in range(1, n+1):
        for k in range(i, n+1, i):
            e[k] += 240*i**3
    # Euler's pentagonal series for product(1-q^i).
    e = [x % m for x in e]
    t = [0]*(n+1)
    for i in range(-isqrt(n), isqrt(n)+1):
        k = i*(3*i-1)//2
        if k <= n:
            t[k] = (-1 if i % 2 else 1) % m
    def mul(a, b):
        return truncated(a, b, n, m)
    den = mul(t, mul(t,t))
    for _ in range(3):
        den = mul(den, den)
    # Double the precision of 1/den at each step.
    inv = [1]
    while len(inv) <= n:
        k = min(2*len(inv)-1, n)
        defect = truncated(den[:k+1], inv, k, m)
        defect[0] -= 2
        inv = truncated(inv, [(-x) % m for x in defect], k, m)
    j = mul(mul(e, mul(e,e)), inv)
    assert j[:3] == [1, 744 % m, 196884 % m]
    return j


@cache
def modular(l, m=0):
    """Phi_l(X,Y) for prime l. Traces over the l small argument branches."""
    n = l*l+l
    if l == 2:
        return [[-157464000000000, 8748000000, -162000, 1],
                [8748000000, 40773375, 1488, 0],
                [-162000, 1488, -1, 0], [1, 0, 0, 0]]
    assert m > 1
    j = j_series(n, m)
    powers = [[1]]
    for _ in range(l+1):
        powers.append(truncated(powers[-1], j, n, m))
    # e[k] is elementary symmetric k in the l branches, exponents 0..l.
    # Only e[l] has a pole, coefficient 1 for odd l and -1 for l=2.
    e = [[1]+[0]*l]
    for k in range(1, l+1):
        row = [0]*(l+1)
        for i in range(1, k+1):
            tr = [l*powers[i][i+h*l] for h in range(l+1)]
            for h, v in enumerate(product(tr, e[k-i])[:l+1]):
                row[h] += (-1)**(i-1)*v
        if k == l:  # Every trace has the exact factor l, even if l | m.
            assert all(a % l == 0 for a in row)
            e.append([a//l % m for a in row])
        else:
            inv = pow(k, -1, m)  # Tests use m a power of a prime >= l.
            e.append([a*inv % m for a in row])
    # Multiply by X-j(l*tau), retain exponents -(l+1)..0, remove j^h.
    principal = [[0]*(l+2) for _ in range(l+2)]
    for k, row in enumerate(e):
        i = l-k
        principal[i+1][0] += (-1)**k * row[0]
        principal[i][0] -= 744*(-1)**k * row[0]
        for h, v in enumerate(row):
            principal[i][l-h] -= (-1)**k*v
    # Constant term of the small-branch polynomial has pole -q^(-1).
    principal[1][1] -= 1
    principal[0][l+1] += 1
    principal[0][1] += 744
    phi = [[0]*(l+2) for _ in range(l+2)]
    for i, row in enumerate(principal):
        for h in reversed(range(l+2)):
            a = phi[i][h] = row[h] % m
            for k in range(h+1):
                row[h-k] -= a*powers[h][k]
        assert all(v % m == 0 for v in row)
    assert all(row == list(col) for row, col in zip(phi, zip(*phi)))
    assert phi[0][-1] == 1 and phi[l][l] == m-1
    return phi


def norm(h, g, modulus=None):
    """Resultant of monic h and g by determinant of multiplication mod h."""
    n = len(h)-1
    assert h[-1] == 1
    work = g[:] + [0]*n
    for i in reversed(range(n, len(work))):
        for k in range(n):
            work[i-n+k] -= work[i]*h[k]
    col = work[:n]
    mat = []
    for _ in range(n):
        if modulus:
            col = [v % modulus for v in col]
        mat.append(col)
        col = [v-col[-1]*w for v, w in zip([0]+col[:-1], h)]
    prev, sign = 1, 1
    for i in range(n-1):
        if not mat[i][i]:
            pivot = next((k for k in range(i+1, n) if mat[k][i]), None)
            if pivot is None:
                return 0
            mat[pivot], mat[i] = mat[i], mat[pivot]
            sign = -sign
        for k in range(i+1, n):
            for m in range(i+1, n):
                a = mat[i][i]*mat[k][m]-mat[k][i]*mat[i][m]
                mat[k][m], r = divmod(a, prev)
                assert not r
        prev = mat[i][i]
    det = sign*mat[-1][-1]
    return det % modulus if modulus else det


def cm_eight():
    # Start at Z[2i]. One ascending and two descending edges at 2.
    phi = modular(2)
    assert phi[0] == [-157464000000000, 8748000000, -162000, 1]
    h2 = [-287496, 1]
    ns = [sum(c*287496**k for k, c in enumerate(row)) for row in phi]
    h4 = quotient(ns, [-1728, 1])
    # For quadratic h4 the norm of a+bY is a^2-h4[1]ab+h4[0]b^2.
    a, b = [], []
    for c0, c1, c2, c3 in phi:
        a.append(c0-c2*h4[0]+c3*h4[1]*h4[0])
        b.append(c1-c2*h4[1]+c3*(h4[1]**2-h4[0]))
    ns = [x-h4[1]*y+h4[0]*z for x,y,z in
          zip(product(a, a), product(a, b), product(b, b))]
    return quotient(ns, product(h2, h2))

def ss_check(p, j):
    assert p in primes(p) and p % 8 == 7 and j % p and (1728-j) % p
    k = j*pow(1728-j, -1, p) % p
    assert sum(symbol(x**3+3*k*x+2*k, p) for x in range(p)) == 0


def check_maps(p, roots, j):
    """Test u=2 phi [i] dual(phi) and the p-conductor specialization.

    phi is the stated chain of three degree-two quotients of y^2=x^3-x.
    x is rational, y is rational or purely imaginary (i^2=-1). Keep both
    Frobenius eigenspaces, including O and the kernel points.
    """
    ss_check(p, j)
    a, b = 0, -1
    chain = []
    for r in roots:
        assert r and (r*r+a*r+b) % p == 0
        A, B = (a+3*r) % p, (3*r*r+2*a*r+b) % p
        a, b = -2*A % p, (A*A-4*B) % p
        chain.append((r, A, B, a, b))
    assert 256*(a*a-3*b)**3*pow(b*b*(a*a-4*b), -1, p) % p == j

    # Points (x,y,h) stand for (x, y*i^h). Canonical h=0 when y=0.
    def pt(x, y, h):
        return x % p, y % p, h if y % p else 0

    def neg(P):
        if P is not None:
            x, y, h = P
            return pt(x, -y, h)

    def pi(P):
        return neg(P) if P is not None and P[2] else P

    def add(P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x, y, h = P
        z, w, k = Q
        assert h == k or not y or not w
        h = h or k
        sign = (-1)**h
        if x == z:
            if (y+w) % p == 0:
                return None
            slope = (3*x*x+2*a*x+b)*pow(2*sign*y, -1, p) % p
        else:
            slope = (w-y)*pow(z-x, -1, p) % p
        X = (sign*slope*slope-a-x-z) % p
        return pt(X, slope*(x-X)-y, h)

    def times(n, P):
        if n < 0:
            return times(-n, neg(P))
        Q = None
        while n:
            if n % 2:
                Q = add(P, Q)
            n //= 2
            P = add(P, P)
        return Q

    def quotient_point(P, r, A, B):
        if P is None or P[0] == r:
            return None
        x, y, h = P
        inv = pow(x-r, -1, p)
        return pt(x-r+A+B*inv, y*(1-B*inv*inv), h)

    def u8(P):
        for r, _, _, c, d in reversed(chain):
            P = quotient_point(P, 0, c, d)
            if P is not None:
                x, y, h = P
                P = pt(x*pow(4, -1, p)+r, y*pow(8, -1, p), h)
        if P is not None:
            x, y, h = P
            assert ((-1)**h*y*y-x**3+x) % p == 0
            P = pt(-x, (-1)**h*y, 1-h)
        for r, A, B, _, _ in chain:
            P = quotient_point(P, r, A, B)
        return add(P, P)

    points = {None}
    for h in (0, 1):
        for x in range(p):
            for y in range(p):
                if ((-1)**h*y*y-x**3-a*x*x-b*x) % p == 0:
                    points.add(pt(x, y, h))
    assert sum(pi(P) == P for P in points) == p+1
    assert sum(pi(P) == neg(P) for P in points) == p+1
    for factor in (1, p):
        def u(P):
            return times(factor, u8(P))
        nontrivial = 0
        D = -4*(8*factor)**2
        for P in points:
            U = u(P)
            assert U in points and pi(pi(P)) == times(-p, P)
            assert pi(U) == neg(u(pi(P)))
            assert u(U) == times(D, P)
            V = pi(u(pi(U)))
            assert V == times(p*D, P)
            nontrivial += (pi(U) != u(pi(P)) and V != times(-p*D, P))
        assert nontrivial > 0
        print(f"maps p={p}, j={j}, f={8*factor}: {len(points)} points,"
              f" {nontrivial} distinguish both wrong signs")


def poly_at(l, x, m):
    return [value(row, x, m) for row in modular(l, m)]


def odd_roots(coeff, p):
    result = set()
    for x in range(p):
        c = coeff
        while not value(c, x, p):
            result.symmetric_difference_update([x])
            a, out = 0, []
            for b in c[:0:-1]:
                a = (a*x+b) % p
                out.append(a)
            c = out[::-1]
    return result


def next_roots(support, l, p):
    # Rational roots with odd multiplicity only. Conjugate nonrational
    # supersingular inputs contribute in pairs. Horizontal edges occur twice
    # globally if l splits in Q(i), and never if it is inert.
    out = set()
    for x in support:
        out ^= odd_roots(poly_at(l, x, p), p)
    return out


def ramification(h, p, j):
    # J=j+p/2 is rational and not integral. Denominator 2 is a p-unit.
    m = p*p
    J = (j+p*pow(2, -1, m)) % m
    assert j in odd_roots(h, p)
    assert value(h, J, m) in range(p, m, p)
    mat = modular(p, m)
    # Kronecker congruence as a polynomial identity, not just at F_p points.
    assert {(i,k): v % p for i,row in enumerate(mat)
            for k,v in enumerate(row) if v % p} == {
                (p+1, 0): 1, (0, p+1): 1, (1, 1): p-1, (p, p): p-1}
    diagonal = value(poly_at(p, j, m), j, m)
    assert diagonal in range(p, m, p)
    w = norm(h, poly_at(p, J, m), m)
    assert w in range(p, m, p)
    print(f"p=q={p}, j={j}: Phi_p(j,j)={diagonal}, H_(8p)(J)={w}"
          f" mod {m}, both valuations 1")


def finite_hits():
    h = cm_eight()
    assert len(h) == 5 and h[-1] == 1
    for p, roots, j in [(47, (1,17,18), 9), (47, (1,17,25), 10),
                        (71, (1,27,5), 48)]:
        ramification(h, p, j)
        check_maps(p, roots, j)

    p, j = 71, 17
    ss_check(p, j)
    m = p**16
    J = (j+p*pow(2, -1, m)) % m
    assert value(h, J, p)
    orders = {}
    for q in primes(13)[1:]:
        # Product Phi_q(J,z) = H_(8q)(J) H_8(J)^(1+(-4/q)).
        w = norm(h, poly_at(q, J, m), m)
        w = w*pow(value(h, J, m), -1-symbol(-4,q), m) % m
        assert w != 0, "valuation unresolved at this precision"
        orders[q] = 0
        while w % p == 0:
            orders[q] += 1
            w //= p
    assert orders == {3: 1, 5: 1, 7: 6, 11: 12, 13: 10}
    hits = [q for q,v in orders.items() if v % 2]
    assert hits == [3, 5]
    print(f"p={p}, j={j}, t=1: valuations {orders}, odd hits: {hits}")
    check_classes(1, hits)

    # At p dividing t, v_p(H_(pF)(J)) equals the multiplicity of j in
    # H_F mod p, by the unramified lift and the diagonal test above.
    j = 48
    factors = [3, 19, 37]
    t = p*prod(factors)
    support = odd_roots(h, p)
    for r in factors:
        support = next_roots(support, r, p)
    hits = [q for q in primes(43)[1:] if q not in factors
            and j in next_roots(support, q, p)]
    assert hits == [5, 29, 43]
    assert all(symbol(r,p) == 1 for r in factors+hits)
    print(f"p={p}, j={j}, t={t} (p|t): odd hits for q<=43, q coprime to 2t: {hits}")
    check_classes(t, hits)

def reduced(D):
    for a in range(1, isqrt(-D//3)+1):
        for b in range(-a, a+1):
            c, r = divmod(b*b-D, 4*a)
            if r or gcd(a,b,c) != 1 or c < a:
                continue
            if b >= 0 or abs(b) < a < c:
                yield a,b,c


def represented(form, z):
    a,b,c = form
    for x in range(-isqrt(2*z//a), isqrt(2*z//a)+1):
        for y in range(-isqrt(2*z//c), isqrt(2*z//c)+1):
            n = a*x*x+b*x*y+c*y*y
            if n <= z:
                yield n,x,y


def split_class(r):
    # In Cl(-71)=C7 label a prime above 2 by 1, up to simultaneous sign.
    # A primitive norm 2^k r determines the unordered pair +/-k above r.
    if r == 2:
        return 1
    assert symbol(-71, r) == 1
    candidates = [k for k in range(4)
                  if any(n == 2**k*r and gcd(x,y) == 1
                         for n,x,y in represented((1,1,18), 2**k*r))]
    assert len(candidates) == 1
    return candidates[0]


def factors(n):
    a = 2
    out = Counter()
    while a*a <= n:
        while n % a == 0:
            out[a] += 1
            n //= a
        a += 1
    if n > 1:
        out[n] += 1
    return out


def tau(n):
    return prod(v+1 for v in factors(n).values())


def check_classes(t, hits):
    p, q0 = 71, hits[0]
    H = 16*(8*t)**4
    forms = list(reduced(-p))
    assert len(forms) == 7 and not any(n == 2 for n,_,_ in represented((1,1,18),2))
    ways = Counter({0: 1})
    for r, a in factors(H*q0*q0).items():
        if r == p:  # unique ramified ideal is principal
            continue
        k = split_class(r)
        out = Counter()
        for b,count in ways.items():
            for i in range(a+1):
                out[(b+(2*i-a)*k) % 7] += count
        ways = out
    assert sum(ways.values()) == 3*tau(H)//(5 if t % p == 0 else 1)
    possible = {(-4*b) % 7 for b in ways}  # inverse of 2 is 4 mod 7
    z = max(hits)
    box = max((1+2*isqrt(2*z//a))*(1+2*isqrt(2*z//c)) for a,_,c in forms)
    assert len(hits) <= 1+sum(ways.values())*box
    for q in hits[1:]:
        k = split_class(q)
        assert {k, -k % 7} & possible
        assert any(n == q for form in forms for n,_,_ in represented(form,q))
        assert p < 4*(8*t)**2*q*q0
        # An independent primitive norm witness, scaled back by t^2.
        # This checks existence, not the identity of a particular product.
        target = 4*16*8**4*q0**2*q**2
        for y in range(1, 1+isqrt(target//p)):
            x = isqrt(target-p*y*y)
            if x*x+p*y*y == target and gcd(gcd(x,y), q*q0) == 1:
                break
        else:
            raise AssertionError((t, q0, q, "no primitive norm"))
        x, y = x*t*t, y*t*t
        assert x*x+p*y*y == 4*H*q0**2*q**2 and (x-y) % 2 == 0
        assert gcd(gcd(x,y),q*q0) == 1
    print(f"  q0={q0}: {sum(ways.values())} norm ideals <= {3*tau(H)},"
          f" {len(possible)} possible prime ideal classes")


def check_boxes():
    nforms = 0
    for p in primes(1024):
        if p % 8 != 7:
            continue
        forms = list(reduced(-p))
        assert len(forms) % 2 == 1
        for a,b,c in forms:
            nforms += 1
            for z in (5, 57, 301):
                inside = 0
                # Wider square than the claimed box, as Q >= (x^2+y^2)/2.
                limit = isqrt(2*z)
                for x in range(-limit,limit+1):
                    for y in range(-limit,limit+1):
                        v = a*x*x+b*x*y+c*y*y
                        if v <= z:
                            assert a*x*x+c*y*y <= 2*v and 4*a*c == p+b*b
                            inside += 1
                assert inside <= (1+2*isqrt(2*z//a))*(1+2*isqrt(2*z//c))
    print(f"boxes: {nforms} reduced forms, 3 cutoffs each")


def boundary_forms(n):
    # The real locus tests need only b=0, b=a and a=c. Solve the
    # discriminant equation for the last case instead of scanning b.
    for a in range(1, isqrt(n//3)+1):
        bs = {0, a}
        if 4*a*a >= n:
            b = isqrt(4*a*a-n)
            if b*b == 4*a*a-n:
                bs.add(b)
        for b in bs:
            c, rem = divmod(n+b*b, 4*a)
            if not rem and a <= c and gcd(a, b, c) == 1:
                yield a, b, c


def real_roots(d, f):
    N = -d*f*f
    actual = []
    boundary = sorted(boundary_forms(N))
    if N < 200000:
        assert boundary == [t for t in reduced(-N)
                            if t[1] in (0, t[0]) or t[0] == t[2]]
    for a,b,c in boundary:
        if b == 0:
            actual.append(('A', Fraction(c,a)))
        elif a == b or a == c:
            u,v = (a,c) if a == b else (2*a+b,a)
            assert u % 4 == 0
            x = u//4
            y = v-x
            actual.append(('B', Fraction(max(x,y), min(x,y))))
    pairs = [(g, Fraction(m, x*x)) for g,m in [('A',N//4),('B',N//16)]
             for x in range(1,isqrt(m)+1) if m % x == 0 and gcd(x,m//x) == 1]
    assert sorted(actual) == sorted(pairs)
    return actual


def check_ties():
    # Work in squared coordinates: upper^2 = c sqrt(2), all cutoffs irrational.
    # This gives actual non-CM parameters on the two real axes.
    for d in (-3,-4,-7,-8,-11,-15):
        for f in (8,24,40,56,88,104):
            real_roots(d,f)
    data = []
    for t in (8, 16, 24, 40):
        for q in (17, 23, 41, 61, 79, 97, 137, 181, 239, 331, 439, 599):
            assert q in primes(q)
            f = 8*t*q
            N = 4*f*f
            roots = [(g,Fraction(m,x*x)) for g,m in [('A',N//4),('B',N//16)]
                     for x in range(1,isqrt(m)+1)
                     if m % x == 0 and gcd(x,m//x) == 1]
            data.append((Fraction(q*q,16*t*t), roots))
    eps = Fraction(1,10**100)
    cases = [((5,8,13),(5,8,13)), ((4,8),(4,8)), ((4,8,32),(2,4,8)),
             ((4,8,32),(4+eps,8-eps,32+eps)), ((3+eps,),(3,)),
             ((3,4),(4,)), ((4,),(2,)), ((3,),(1,))]
    grid = (3,4,5,8,16)
    choices = [s for k in range(4) for s in combinations(grid,k)]
    cases.extend((a,b) for a in choices for b in choices if a or b)
    actual_rows = 0
    for a,b in cases:
        intervals = [(Fraction(8)/v,Fraction(v)) for v in a]
        intervals += [(Fraction(1,2)/v,Fraction(v)) for v in b]
        ends = Counter(x for pair in intervals for x in pair)
        assert all(x < y for x,y in intervals)
        R = max(x for x in ends if ends[x] % 2)
        if (a,b) == ((3,4),(4,)):
            assert R == 3 and R != Fraction(8,4)
        lower = max([R/4]+[x for x in ends if x < R])
        mid = (R+lower)/2
        assert sum(x < mid < y for x,y in intervals) % 2
        for v in range(3, 101, 2):
            u = v*v*mid
            if u not in ends:
                assert sum(x < u < y for x,y in intervals) % 2 == 0
        for r2,roots in data:
            if not 2*lower**2 < r2**2 < 2*R**2:
                continue
            # Recompute each sign from the unlabelled real roots of H_D.
            # For B, all A roots and the B roots with smaller parameter exceed J.
            neg = 0
            for g,s2 in roots:
                if g == 'A':
                    neg += len(b)+sum(8*s2*s2 > c*c for c in a)
                else:
                    neg += sum(s2*s2 < 2*c*c for c in b)
            assert neg % 2 == 1
            actual_rows += 1
    assert actual_rows > 500
    print(f"signs: 36 reduced-form lists, {len(cases)} tuples,"
          f" {actual_rows} direct sign checks (near gaps down to 1e-100)")

def degree_one():
    # P=2(X-9)^2+(X-9)-47 has discriminant 377, two real nonintegral
    # roots and two distinct residues. Exactly one local term is odd.
    h = cm_eight()
    p, m = 47, 47**2
    poly = [106, -35, 2]
    disc = poly[1]**2-8*poly[0]
    assert disc == 377 and isqrt(disc)**2 < disc and disc % p
    roots = [x for x in range(p) if not value(poly,x,p)]
    assert roots == [9,32] and all(x not in (0,1728 % p) for x in roots)
    orders = []
    for x in roots:
        y, = [a for a in range(x,m,p) if not value(poly,a,m)]
        w = norm(h, poly_at(p,y,m),m)
        assert w
        orders.append(int(w % p == 0))
    assert orders == [1,0]
    print(f"degree one: disc(P)={disc}, residues {roots}, orders {orders}")


def log_interval(n):
    # The series for log(2) = 2*atanh(1/3) gives 2/3 < log(2) < 7/10.
    # For the upper bound sum the first term and majorize every later
    # denominator by using 1/3 in place of 1/(2j+1).
    assert n >= 1
    k = n.bit_length()-1
    return Fraction(2*k, 3), Fraction(7*(n-1).bit_length(), 10)


def exclusion(targets, s):
    # Small analogues of the prime pools, then an integer pool. Actual D
    # must satisfy both exclusion cost bounds with C=1 for these inputs.
    assert log_interval(max(targets, default=1))[1] <= s
    assert log_interval(max(1, len(targets)))[1] <= Fraction(s, 1024)
    left, chosen, sizes = set(targets), [], []
    for limit in (3,7,13,23):
        pool = primes(limit)[1:]
        sign = {p: [symbol(r,p) for r in pool] for p in left}
        good = {p for p,values in sign.items() if 2*abs(sum(values)) <= len(pool)}
        assert all(5*sign[p].count(-1) >= len(pool) for p in good)
        max_steps = 6*log_interval(2*max(1, len(good)))[0]
        start = len(chosen)
        while good:
            count = len(good)
            r = max(pool, key=lambda r: sum(symbol(r,p) == -1 for p in good))
            chosen.append(r)
            left = {p for p in left if symbol(r,p) != -1}
            good &= left
            assert 5*len(good) <= 4*count
        assert len(chosen)-start <= max_steps
        sizes.append(len(left))
    while left:
        count = len(left)
        h = max(range(4,4097,2), key=lambda h: sum(symbol(h,p) == -1 for p in left))
        assert tau(h) <= s**3
        chosen.append(h)
        left = {p for p in left if symbol(h,p) != -1}
        assert 3*len(left) <= 2*count
    D = prod(chosen)
    fac = factors(D)
    cost = prod(4*a+1 for a in fac.values())
    assert log_interval(D)[1] <= s*log_interval(s)[0]**2
    assert log_interval(cost)[1] <= Fraction(s, 8)
    assert 2**sum(r != 2 for r in fac) <= cost
    assert all(any(r != 2 and r != p and symbol(r,p) == -1 for r in fac)
               for p in targets)
    print(f"exclusion: |P|={len(targets)}, s={s}, remaining={sizes},"
          f" D={D}, tau(D^4)={cost}")
    return sizes[-1]


def check_exclusion():
    targets = {p for p in primes(100000) if p % 8 == 7}
    difficult = {p for p in targets if all(symbol(r,p) == 1 for r in (3,5,7))}
    exclusion(set(), 256)
    exclusion({7}, 256)
    assert exclusion(difficult, 8192) > 0
    assert exclusion(targets, 9216) > 0


def moving_rows():
    # One B cutoff T^2=3. The strict comparisons also hold for every
    # sufficiently small perturbation of this endpoint.
    examples = 0
    seen = set()
    qs = [q for q in primes(50000) if q % 4 == 1]
    for t in (1, 2, 3, 4):
        for ell in (5, 13):
            lower = 64*ell*t*t
            pool = [q for q in qs if lower < q < 96*ell*t*t]
            assert len(pool) >= 4
            for q in pool[:4]:
                d, f = -8*ell*q, 8*t
                rows = real_roots(d, f)
                assert d not in seen
                seen.add(d)
                assert sum(g == 'A' for g, _ in rows) % 2 == 0
                assert sum(g == 'B' and ratio < 3 for g, ratio in rows) == 1
                assert all(ratio != 3 for g, ratio in rows if g == 'B')
                assert all(symbol(-1, r) == 1 for r in (ell, q))
                examples += 1

    # Height majorant including the two-adic shift, primes in the
    # conductor and ramified primes. Count roots directly modulo 4a.
    tests = 0
    for d in (-8*5*13, -8*5*17, -8*13*17):
        for f in (8, 16, 24, 40, 56, 72):
            for a in range(1, 193):
                roots = sum((b*b-d*f*f) % (4*a) == 0 for b in range(4*a))
                majorant = 2**len(factors(a))*sum(h for h in range(1, f+1)
                                                  if f % h == 0 and a % (h*h) == 0)
                assert roots <= 8*majorant
                tests += 1
    print(f"two-prime discriminants: {examples} signs, {tests} root bounds")


def check_scope():
    for m in range(1,1025):
        units = [x for x in range(m) if gcd(x,m) == 1]
        forced = {-x*x % m for x in units}
        odd = [r for r in factors(m) if r != 2]
        local = {x for x in units if (x+1) % gcd(8,m) == 0
                 and all(symbol(-x,r) == 1 for r in odd)}
        assert forced == local and (len(forced)==1) == (24 % m == 0)
    print("scope: CRT vs negative squares and singleton criterion, M=1..1024")


def main():
    finite_hits()
    degree_one()
    check_boxes()
    check_exclusion()
    check_ties()
    check_scope()
    moving_rows()
    print("PASS: finite checks for signs, reductions, ideals, exclusion and congruences.")


if __name__ == "__main__":
    main()
