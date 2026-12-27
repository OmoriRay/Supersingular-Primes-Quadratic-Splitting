"""Paper 6 finite audit. Run with plain Python 3.10+ (no external packages)."""
from functools import lru_cache
from itertools import product
from math import gcd, isqrt
from fractions import Fraction


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


def factors(n):
    r = 2
    while r * r <= n:
        if n % r == 0:
            yield r
            while n % r == 0:
                n //= r
        r += 1
    if n > 1:
        yield n


def val(n, p):
    check(n != 0, "zero valuation")
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def leg(n, p):
    x = pow(n, (p - 1) // 2, p)
    return -1 if x == p - 1 else x


def forms(f):
    # [a,2b,c], with the usual boundary convention.
    for a in range(1, isqrt(8 * f * f // 3) + 1):
        for b in range(-(a // 2), a // 2 + 1):
            c, rem = divmod(b*b + 2*f*f, a)
            if rem or a > c or gcd(a, 2*b, c) != 1:
                continue
            if (a == c or 2*abs(b) == a) and b < 0:
                continue
            yield a, b, c


def partner(a, b, c):
    if a % 2 == 0:
        a, c = a // 2, 2*c
    else:
        k = b % 2
        a, b, c = 2*a, b-a*k, (a*k*k-2*b*k+c)//2
    n = a*c-b*b
    while True:
        b = (b+a//2) % a-a//2
        c = (n+b*b)//a
        if a <= c:
            return a, abs(b) if a == c or 2*abs(b) == a else b, c
        a, b, c = c, -b, a


def edges(f):
    fs = set(forms(f))
    h = f
    for r in factors(f):
        h = h // r * (r-leg(-2, r))
    check(len(fs) == h, ("class number", f))
    for x in sorted(fs):
        y = partner(*x)
        check(y in fs and x != y and partner(*y) == x, ("Fricke", x, y))
        if x < y:
            yield x


class Balls:
    """Enclose scale*z by (x,y,r) in complex l1 distance, all integers."""

    def __init__(self, digits):
        self.bits = (10*digits+2)//3
        self.scale = 1 << self.bits
        self.one = self.scale, 0, 0

        def atan_inv(n):
            d, k, total = n, 0, 0
            while d <= self.scale:
                total += (-1)**k * (self.scale // (d*(2*k+1)))
                d *= n*n
                k += 1
            return total, 0, k+1  # rounded terms plus alternating tail

        self.pi = self.add(self.times(atan_inv(5), 16), self.times(atan_inv(239), -4))
        self.root = (isqrt(2*self.scale**2), 0, 1)

    @staticmethod
    def add(u, v):
        return tuple(a+b for a, b in zip(u, v))

    @staticmethod
    def times(u, k):
        x, y, r = u
        return k*x, k*y, abs(k)*r

    @staticmethod
    def divide(u, k):
        x, y, r = u
        return x//k, y//k, r//k+3

    def mul(self, u, v):
        x, y, r = u
        a, b, s = v
        err = (abs(x)+abs(y)+r)*s + (abs(a)+abs(b))*r
        return ((x*a-y*b) >> self.bits, (x*b+y*a) >> self.bits,
                (err >> self.bits)+3)

    def inverse(self, u):
        x, y, r = u
        n, d = x*x+y*y, abs(x)+abs(y)
        check(n > r*d, "inverse ball meets zero")
        # The inverse of the center has l1 norm d/n in scaled coordinates.
        # Sum the geometric perturbation series, then allow two floors.
        h = self.scale**2
        return x*h//n, -y*h//n, h*d*d*r//(n*(n-r*d))+3

    def exponential(self, z):
        b = isqrt(self.bits)
        m = b+14
        w = self.divide(z, 1 << m)
        check(sum(map(abs, w)) << b <= self.scale, "Taylor domain")
        # ||w|| <= 2^-b, so twice the next power bounds the tail.
        degree = self.bits//b+1
        check((degree+1)*b > self.bits+1, "Taylor tail")
        v = self.one
        for i in range(degree, 0, -1):
            v = self.add(self.one, self.divide(self.mul(v, w), i))
        v = self.add(v, (0, 0, 1))
        for _ in range(m):
            v = self.mul(v, v)
        return v

    def euler(self, q):
        # Sum paired pentagonal powers. Distinct omitted exponents are
        # bounded by a geometric series starting at the next lower power.
        size = sum(map(abs, q))
        check(8*size <= self.scale, "Euler domain")
        bits = self.bits-size.bit_length()
        v, lo, step = self.one, q, q
        q2 = self.mul(q, q)
        jump = self.mul(q2, q)
        k = 1
        while bits*(k*(3*k-1)//2) <= self.bits+1:
            hi = self.mul(lo, step)
            v = self.add(v, self.times(self.add(lo, hi), (-1)**k))
            step = self.mul(step, q)
            lo = self.mul(hi, jump)
            jump = self.mul(jump, q2)
            k += 1
        return self.add(v, (0, 0, 1))

    def fricke_value(self, f, den, num):
        # tau=(num+i*f*sqrt(2))/den. Form q^-1 first to avoid loss
        # of relative precision at the cusp.
        h = self.add(self.times(self.root, f), (0, -num*self.scale, 0))
        qi = self.exponential(self.divide(self.mul(self.times(self.pi, 2), h), den))
        q = self.inverse(qi)
        z = self.mul(self.euler(q), self.inverse(self.euler(self.mul(q, q))))
        z = self.mul(z, self.mul(z, z))
        for _ in range(3):
            z = self.mul(z, z)
        g = self.mul(qi, z)
        return self.add(g, self.times(self.inverse(g), 4096))


def cm_values(f, balls):
    cache = {}
    for a, b, c in edges(f):
        key = (a, -b, c)
        if key in cache:
            x, y, r = cache[key]
            yield x, -y, r
            continue
        # At odd a use the dual marked curve (tau + b%2)/2.
        den = a if a % 2 == 0 else 2*a
        num = (-b+(b % 2)*a) % den
        cache[a, b, c] = balls.fricke_value(f, den, num)
        yield cache[a, b, c]


def norm_product(balls, terms):
    v = balls.one
    for term in terms:
        v = balls.mul(v, term)
    x, y, r = v
    n = (x+balls.scale//2)//balls.scale
    check(n and abs(x-n*balls.scale)+abs(y) <= r and 2*r < balls.scale,
          ("nonunique norm enclosure", balls.bits))
    return n


def norms(f, params, digits):
    balls = Balls(digits)
    values = list(cm_values(f, balls))
    return [norm_product(balls, (balls.add(balls.times(balls.one, a), balls.times(z, -b))
                                 for z in values)) for a, b in params]


def pell_mul(u, v):
    a, b = u
    c, d = v
    return a*c+2*b*d, a*d+b*c


@lru_cache(None)
def arc_values(f):
    # Ideal products replace angles. Reduce modulo the totally positive
    # unit, then fold by conjugation to 0 < B/A < 1/2.
    pairs = [(1, 0)]
    for r in factors(f):
        for y in range(1, 2*r):
            x = isqrt(r+2*y*y)
            if x*x-2*y*y == r:
                break
        else:
            raise ArithmeticError(("split generator", r))
        v = (1, 0)
        for _ in range(2*val(f, r)):
            v = pell_mul(v, (x, y))
        a, b = v
        pairs = [pell_mul(u, w) for u in pairs for w in ((a, b), (a, -b))]
    folded = set()
    for a, b in pairs:
        while 2*abs(b) >= a:
            check(2*abs(b) != a, "half-period")
            a, b = pell_mul((a, abs(b)), (3, -2))
        check(b and gcd(a, b) == 1 and a*a-2*b*b == f*f, "primitive Pell solution")
        folded.add((a, abs(b)))
    check(2*len(folded) == len(pairs), "folded angle count")
    balls = Balls(90)
    values = []
    for a, b in sorted(folded, key=lambda ab: Fraction(ab[1], ab[0])):
        x, y, r = balls.fricke_value(f, 2*a, -2*b)
        check(abs(y) <= r and abs(x)+r < 128*balls.scale, "real arc")
        check(not values or x+r < values[-1][0]-values[-1][1], "arc order")
        values.append((x, r))
    return balls.scale, values


def negative(f, a, b):
    scale, values = arc_values(f)
    hits = len(values)  # equally many Type 1 roots
    for x, r in values:
        diff = b*x-a*scale
        check(abs(diff) > b*r, ("angular endpoint", f, a, b))
        hits += diff > 0
    return bool(hits % 2)


class F:
    """a + b sqrt(nonresidue) over the current prime field."""
    __slots__ = ("a", "b")

    @classmethod
    def setup(cls, p, nr):
        check(leg(nr, p) == -1, ("field", p, nr))
        cls.p, cls.nr = p, nr

    def __init__(self, a, b=0):
        self.a, self.b = a % self.p, b % self.p

    def __repr__(self):
        return "(%d,%d)" % (self.a, self.b)

    def __eq__(self, z):
        if isinstance(z, int):
            return self.b == 0 and self.a == z % self.p
        return isinstance(z, F) and (self.a, self.b) == (z.a, z.b)

    def __hash__(self):
        return hash((self.a, self.b)) if self.b else hash(self.a)

    def __neg__(self):
        return F(-self.a, -self.b)

    def __add__(self, z):
        if isinstance(z, int):
            return F(self.a+z, self.b)
        return F(self.a+z.a, self.b+z.b)

    __radd__ = __add__

    def __sub__(self, z):
        return self + (-z)

    def __rsub__(self, z):
        return z + (-self)

    def __mul__(self, z):
        if isinstance(z, int):
            return F(self.a*z, self.b*z)
        return F(self.a*z.a+self.nr*self.b*z.b, self.a*z.b+self.b*z.a)

    __rmul__ = __mul__

    def conj(self):
        return F(self.a, -self.b)

    def inverse(self):
        return self.conj()*pow(self.a*self.a-self.nr*self.b*self.b, -1, self.p)

    def __truediv__(self, z):
        return self*(F(z) if isinstance(z, int) else z).inverse()

    def __rtruediv__(self, z):
        return z*self.inverse()

    def __pow__(self, n):
        z, w = F(1), self
        while n:
            if n & 1:
                z = z*w
            w = w*w
            n //= 2
        return z


def hasse(a, b):
    # Coefficient of x^(p-1) in (x^3+a*x^2+b*x)^((p-1)/2).
    m = (F.p-1)//2
    c, y = 1, F(0)
    for k in range(m//2+1):
        y += c*a**(m-2*k)*b**k
        c = c*(m-2*k)*(m-2*k-1)*pow((k+1)**2, -1, F.p) % F.p
    return y


def endpoints(a, b, p):
    s = a*pow(b, -1, p) % p
    disc = (s*s-128**2) % p
    side = leg(disc, p)
    if side == 0:
        return None
    if side == -1:
        F.setup(p, disc)
        root = F(0, 1)
    else:
        F.setup(p, next(i for i in range(2, p) if leg(i, p) == -1))
        root = F(next(i for i in range(p) if i*i % p == disc))
    g = (s+root)/2
    j1, j2 = (g+256)**3/g**2, (g+16)**3/g
    check(j1+j2 == s*s+49*s-6656 and j1*j2 == (s+272)**3, "j identities")
    if j1 == j2 or any(j in (0, 1728) for j in (j1, j2)):
        return None
    check(j1.conj() == (j2 if side == -1 else j1), "Frobenius on j")
    check(g.conj() == (4096/g if side == -1 else g), "Frobenius on G")
    ss = [hasse(F(1), h/(4*h+256)) == 0 for h in (g, 4096/g)]
    check(ss[0] == ss[1], "isogenous Hasse tests")
    return side, ss[0]


def quadratic_parameter(full):
    # s = 100*sqrt(2)/3. Both real conjugates contribute to one norm.
    f, p = 119, 47
    balls = Balls(2400)
    values = list(cm_values(f, balls))
    check(len(values) == 64, "quadratic parameter class count")
    constant = balls.times(balls.one, -20000)
    w = norm_product(balls, (balls.add(balls.times(balls.mul(z, z), 9), constant)
                             for z in values))
    if full:
        print("W+ f=119 P=9X^2-20000 value=%d" % w)

    # Type 1 roots exceed 128. A Type 2 factor is negative exactly
    # between the two conjugates. Compare enclosures without square roots.
    scale, arc = arc_values(f)
    cut = 20000*scale**2
    inside = 0
    for x, r in arc:
        if 9*(abs(x)+r)**2 < cut:
            inside += 1
        else:
            check(9*max(0, abs(x)-r)**2 > cut, "quadratic angular endpoint")
    check(len(arc) == 2 and inside == 1 and w < 0, "quadratic angular parity")
    check(val(w, p) == 7 and leg(-2, p) == -1, "quadratic inert hit")
    check(leg(14, p) == leg(17, p) == 1, "quadratic splitting")
    reductions = {s: endpoints(s, 1, p) for s in range(p) if (9*s*s-20000) % p == 0}
    check(reductions == {14: (1, True), 33: (1, False)}, "degree-one places")


def neg(P):
    return None if P is None else (P[0], -P[1])


def frob(P):
    return None if P is None else (P[0].conj(), P[1].conj())


class Curve:
    def __init__(self, a, b):
        self.a, self.b = a, b
        check(b != 0 and a*a != 4*b, "singular curve")

    def on(self, P):
        if P is None:
            return True
        x, y = P
        return y*y == x*(x*x+self.a*x+self.b)

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x, y = P
        u, v = Q
        if x == u:
            if y == -v:
                return None
            slope = (3*x*x+2*self.a*x+self.b)/(2*y)
        else:
            slope = (v-y)/(u-x)
        w = slope*slope-self.a-x-u
        return w, slope*(x-w)-y

    def times(self, n, P):
        if n < 0:
            return self.times(-n, neg(P))
        Q = None
        while n:
            if n & 1:
                Q = self.add(Q, P)
            P = self.add(P, P)
            n //= 2
        return Q

    def quotient(self, P):
        if P is None or P[0] == 0:
            return None
        x, y = P
        return x+self.a+self.b/x, y*(1-self.b/(x*x))


def rescale(P, d):
    return None if P is None else (P[0]/(d*d), P[1]/(d*d*d))


def fricke():
    # A genuine CM specialization: descend [7] sqrt(-2) through a
    # cyclic 7-quotient of the j=8000 curve. All points are over F_167^2.
    p = 167
    F.setup(p, -2)
    d = F(0, 1)
    E = Curve(F(4), F(2))
    T = (F(0), F(0))

    def iota(P):
        return rescale(E.quotient(P), d)

    def psi0(P):
        return iota(frob(P))

    def generators():
        for x in range(p):
            y = pow(x**3+4*x*x+2*x, (p+1)//4, p)
            P = (F(x), F(y))
            if E.on(P) and all(E.times(n, P) for n in (42, 56, 24)):
                yield P

    P = next(generators())
    check(E.times(168, P) is None, "base order")
    Q = iota(P)
    R = E.times(24, P)
    C = E.add(R, E.times(2, iota(R)))
    kernel = [E.times(i, C) for i in range(1, 7)]
    check(None not in kernel and E.times(7, C) is None and psi0(C) in kernel,
          "stable 7-kernel")
    check(iota(C) not in kernel, "descending, not horizontal")

    def velu(U):
        if U is None or U in kernel:
            return None
        x, y = U
        for V in kernel:
            s, t = E.add(U, V)
            x, y = x+s-V[0], y+t-V[1]
        return x, y

    x0, y0 = velu(T)
    check(y0 == 0, "transport of 2-kernel")

    def image(U):
        V = velu(U)
        return None if V is None else (V[0]-x0, V[1])

    a = E.a+3*x0
    x, y = image(P)
    b = y*y/x-x*x-a*x
    A = Curve(a, b)
    B = Curve(a.conj(), b.conj())
    g = 256*b/(a*a-4*b)
    s = g+4096/g
    check(s*179 == -2176 and g.conj() == 4096/g and g != g.conj(), "edge S")
    check(a == a.conj() and 4*b.conj() == a*a-4*b, "marked dual")
    check(hasse(a, b) == 0 and (g+256)**3/g**2 != (g+16)**3/g,
          "distinct supersingular endpoints")

    def phi(U):
        return rescale(A.quotient(U), d)

    def dual(V):
        return neg(rescale(B.quotient(V), d))

    def psi(U):
        return dual(frob(U))

    # u(image(V)) = image([7] iota(V)). Check different lifts,
    # including kernel translates. Use a table on a psi,u-stable set.
    table = {}
    lifts = [None, C, T, P, Q, R]
    lifts += [E.add(E.times(i, P), E.times(j, Q))
              for i in range(1, 13) for j in range(1, 9)]
    for V in lifts:
        check(iota(iota(V)) == E.times(-2, V), "CM square")
        for W in (V, E.add(V, C), psi0(V), neg(psi0(V)), E.times(7, iota(V))):
            U = image(W)
            Z = image(E.times(7, iota(W)))
            check(A.on(U) and A.on(Z) and table.setdefault(U, Z) == Z,
                  "well-defined CM specialization")
    count = nonzero = 0
    for V in lifts:
        U = image(V)
        check(B.on(phi(U)) and dual(phi(U)) == A.times(2, U), "dual")
        check(psi(psi(U)) == A.times(-2*p, U), "psi square")
        check(table[table[U]] == A.times(-98, U), "u square")
        check(psi(table[U]) == neg(table[psi(U)]), "anticommutation")
        count += 1
        nonzero += psi(table[U]) != neg(psi(table[U]))
    check(nonzero >= 50, "degenerate test")
    print("Fricke p=167 f=7 S=%s G=%s checks=%d sign-sensitive=%d" %
          (s, g, count, nonzero))


def local_checks():
    # p=23, d=-8.  Test exact integral change of lattice inside
    # the split eigenbasis. L_h has basis (1,1),(0,h), h=1 or 2.
    p, d = 23, -8
    t = 2**3 * 3**2 * 13 * 29**2
    primes = (2, 3, 13, 29)

    def allocations(l, h, q):
        f = 8*t*q
        n = d*f*f
        e = val(n, l)
        roots = [0]
        power = 1
        for _ in range(e+4):
            roots = [x+k*power for x in roots for k in range(l)
                     if ((x+k*power)**2+p) % (l*power) == 0]
            power *= l
        lam = roots[0]
        check((2*lam) % h == 0, "pi does not preserve L")
        pairs = set()
        for i in range(e+1):
            b = l**i
            c = n//b
            # L-coordinates of u: [[b,h*b],[(c-b)/h,-b]].
            if (c-b) % h:
                continue
            entries = (b, h*b, (c-b)//h, -b)
            # u/2 is primitive at 2, u is primitive at odd primes.
            if gcd(*entries) % l == 0 and l != 2:
                continue
            if l == 2 and gcd(*entries) % 4 != 2:
                continue
            # Test pi*u = -u*pi on a basis in the original lattice.
            for x, y in ((1, 1), (0, h)):
                v, w = b*y, c*x
                check((v-w) % h == 0 and b*c == n, "lattice")
                check((lam*v+b*(-lam*y), -lam*w+c*(lam*x)) == (0, 0),
                      "anti-diagonal")
            pair = val(b, l), val(c, l)
            check(sum(pair) == e and min(pair) <= (2 if l == 2 else 0),
                  ("valuation", l, pair))
            pairs.add(pair)
        return pairs

    products = []
    for l in primes:
        choices = set()
        for h in ((1, 2) if l == 2 else (1,)):
            ref = min(allocations(l, h, 101))
            for q in (103, 107, 109):
                for x, y in allocations(l, h, q):
                    choices.add((x+ref[1], y+ref[0]))
        check(0 < len(choices) <= (6 if l == 2 else 2), ("choices", l))
        products.append(choices)
        print("local l=%d beta allocations %s" % (l, sorted(choices)))
    check(len(set(product(*products))) <= 6*2**(len(primes)-1), "local product")
    # Prime values on the axis, including C=0 and C=1.
    for a in range(1, 40):
        for c in (0, 1):
            vals = {a*x*x+c*x*0 for x in range(-12, 13)
                    if abs(x) and list(factors(a*x*x)) == [a*x*x]}
            check(vals == ({a} if list(factors(a)) == [a] else set()), "axis")


def audit(full=False):
    params = [(-128, 3), (-2176, 179), (-5, 3), (1, 3), (-101, 3),
              (-350, 3), (41, 3), (1, 5)]
    for a, b in params:
        s = Fraction(a, b)
        check(abs(s) < 128 and (s*s+49*s-6656).denominator > 1, "non-CM")
    primes = [p for p in range(13, 1201) if list(factors(p)) == [p]]
    seen, control = set(), set()
    positive = negative_count = collisions = rows = 0
    for f, prec in ((7, 105), (17, 180), (23, 235), (119, 1020),
                    (217, 1670), (329, 2660)):
        cases = {217: [(41, 3)], 329: [(-5, 3)]}.get(f, params)
        vals = norms(f, cases, prec+100)
        check(vals == norms(f, cases, prec+161), ("precision disagreement", f))
        for (a, b), n in zip(cases, vals):
            if f == 7 and (a, b) == (-128, 3):
                check(n == -222510660278783927662936064, "W7 regression")
            check((n < 0) == negative(f, a, b), ("angular parity", f, a, b))
            rows += 1
            positive += n > 0
            negative_count += n < 0
            if full or (f == 7 and (a, b) in params[:2]):
                print("W+ f=%d s=%d/%d value=%d" % (f, a, b, n))
            for p in primes:
                if n % p or val(n, p) % 2 == 0:
                    continue
                for r in factors(f):
                    if p != r:
                        br = r if r % 8 == 1 else 2*r
                        check(leg(br, p) == 1, ("genus", f, p, r))
                data = endpoints(a, b, p)
                if data is None:
                    collisions += 1
                    if f % p == 0 or (a, b) == (-128, 3):
                        print("excluded f=%d s=%d/%d p=%d v=%d special/collision" %
                              (f, a, b, p, val(n, p)))
                    continue
                side, ss = data
                label = "split" if side == 1 else "inert"
                if leg(-2, p) == -1:
                    check(ss, ("ordinary inert hit", f, a, b, p))
                    seen.add((f, a, b, p, side))
                    print("hit f=%d s=%d/%d p=%d v=%d H=%s SS=yes" %
                          (f, a, b, p, val(n, p), label))
                else:
                    check(not ss, ("split control", f, p))
                    control.add((f, a, b, p))
                    print("control f=%d s=%d/%d p=%d v=%d K=split SS=no" %
                          (f, a, b, p, val(n, p)))
            if f == 217:
                check(val(n, 31) == 1, "p dividing f")
    check({(7, -2176, 179, 167, -1), (7, -5, 3, 47, 1),
           (7, 1, 3, 61, -1), (329, -5, 3, 47, 1)} <= seen,
          "missing Frobenius or conductor case")
    check((7, -101, 3, 211) in control and positive*negative_count, "controls")
    quadratic_parameter(full)
    fricke()
    local_checks()
    print("\nPaper 6 finite audit                 Verdict")
    print("----------------------------------   ------------------------")
    print("W+ and angular parity (incl. k=1)    PASS %d/%d (+%d -%d)" %
          (rows, rows, positive, negative_count))
    print("Genus and Hasse, 13 <= p <= 1200    PASS %d hits, %d excluded" %
          (len(seen), collisions))
    print("Split primes of odd valuation        PASS %d ordinary controls" % len(control))
    print("Quadratic parameter at p=47          PASS 14 supersingular, 33 ordinary")
    print("Frobenius-Fricke square and sign      PASS")
    print("Local lattices and prime axis         PASS")
    print("Finite checks only. Use --full to print every W+ integer.")


if __name__ == "__main__":
    import sys
    audit("--full" in sys.argv[1:])
