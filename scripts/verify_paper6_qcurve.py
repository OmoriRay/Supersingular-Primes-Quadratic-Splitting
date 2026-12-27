"""Paper 6 finite audit. Run with plain Python 3.10+ (no external packages)."""
from functools import lru_cache
from itertools import product
from math import cos, exp, gcd, isqrt, log, pi, sin, sqrt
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


@lru_cache(None)
def fixed_pi(shift):
    # Machin, alternating series, with 64 guard bits.
    def atan_inv(q):
        term = (1 << (shift+64))//q
        total, k = 0, 1
        while term:
            total += (term//k if k % 4 == 1 else -(term//k))
            term //= q*q
            k += 2
        return total
    return (16*atan_inv(5)-4*atan_inv(239)) >> 64


def cm_values(f, digits):
    # Fixed-point complex arithmetic. Euler's pentagonal series for eta.
    # q = exp(-h+i*v), G = exp(h-i*v)*(P(q)/P(q^2))^24.
    shift = 10*digits//3
    scale = 1 << shift
    one = (scale, 0)

    def mul(z, w):
        a, b = z
        c, d = w
        return (a*c-b*d) >> shift, (a*d+b*c) >> shift

    def div(z, w):
        a, b = z
        c, d = w
        n = c*c+d*d
        return (a*c+b*d)*scale//n, (b*c-a*d)*scale//n

    def phase(v):
        z = (scale, 0)
        # Scale the argument down by 2^m before Taylor expansion.
        m = isqrt(shift)
        x = v >> m
        a, b = z
        for k in range(1, 3*digits):
            a, b = -((b*x >> shift)//k), (a*x >> shift)//k
            if abs(a)+abs(b) <= 2:
                break
            z = z[0]+a, z[1]+b
        check(abs(a)+abs(b) <= 2, "phase tail")
        for _ in range(m):
            z = mul(z, z)
        return z

    def real_exp(h):
        m = isqrt(shift)
        x = h >> m
        term = total = scale
        for k in range(1, shift):
            term = (term*x >> shift)//k
            if not term:
                break
            total += term
        check(not term, "exp tail")
        for _ in range(m):
            total = total*total >> shift
        return total

    def euler(q):
        # Increment from pentagonal exponent k(3k-1)/2 to the next.
        a, b = one
        lo = step = q
        q2 = mul(q, q)
        jump = mul(q2, q)
        sign = -1
        while max(map(abs, lo)) > 3:
            hi = mul(lo, step)
            a += sign*(lo[0]+hi[0])
            b += sign*(lo[1]+hi[1])
            step = mul(step, q)
            lo = mul(hi, jump)
            jump = mul(jump, q2)
            sign = -sign
        return a, b

    tau = 2*fixed_pi(shift)
    rt = isqrt(2*scale*scale)
    exps, cache = {}, {}
    for a, b, c in edges(f):
        key = (a, -b, c)
        if key in cache:
            re, im = cache[key]
            yield re, -im
            continue
        # For a odd pass to the dual marked curve (tau + b%2)/2.
        den = a if a % 2 == 0 else 2*a
        h = (tau*f*rt//den) >> shift
        v = tau*((-b+(b % 2)*a) % den)//den
        check(27*scale < 10*h and h < 3000*scale, "CM domain")
        u = phase(v)
        if den not in exps:
            exps[den] = real_exp(h)
        eh = exps[den]
        q = tuple((x << shift)//eh for x in u)
        z = div(euler(q), euler(mul(q, q)))
        z = mul(z, mul(z, z))
        for _ in range(3):
            z = mul(z, z)
        g = mul((u[0]*eh >> shift, -u[1]*eh >> shift), z)
        inv = div((4096*scale, 0), g)
        cache[a, b, c] = g[0]+inv[0], g[1]+inv[1]
        yield cache[a, b, c]


def norms(f, params, digits):
    scale = 1 << (10*digits//3)
    values = list(cm_values(f, digits))
    ans = []
    for a, b in params:
        x, y, err = scale, 0, 0
        # Absolute error radii in fixed-point units (audit report).
        unit = 10**26 << isqrt(10*digits//3)
        for re, im in values:
            u, v = a*scale-b*re, -b*im
            radius = b*unit*((abs(re)+abs(im))//scale+257)
            bound = (isqrt(x*x+y*y)+1)*radius
            bound += err*(isqrt(u*u+v*v)+1+radius)
            err = bound//scale+3
            x, y = (x*u-y*v)//scale, (x*v+y*u)//scale
        check(4*err < scale, ("rounding bound", f, a, b, digits))
        n = (x+scale//2)//scale
        check(n and max(abs(x-n*scale), abs(y))*10**20 < scale,
              ("increase precision", f, a, b, digits, len(str(abs(n)))))
        ans.append(n)
    return ans


def theta(r):
    # Choose a totally positive generator of norm r in Q(sqrt(2)).
    for y in range(1, 2*r):
        x = isqrt(r+2*y*y)
        if x*x-2*y*y == r:
            return log((x+y*sqrt(2))**2/r)/(2*log(3+2*sqrt(2))) % 1
    raise ArithmeticError(r)


def arc(angle):
    z = abs((angle+0.5) % 1-0.5)
    v = (3+2*sqrt(2))**(2*z)
    x = (v-1)/(v+1)/sqrt(2)
    h = 2*pi*sqrt(0.5-x*x)
    q = exp(-h)*complex(cos(2*pi*x), -sin(2*pi*x))
    g = 1/q
    for n in range(1, 21):
        g /= (1+q**n)**24
    check(abs(abs(g)-64) < 1e-9, "arc modulus")
    return (g+4096/g).real


def negative(f, s):
    rr = list(factors(f))
    angles = [2*val(f, r)*theta(r) for r in rr]
    hits = 1 << (len(rr)-1)  # Type 1, odd for one prime only.
    for signs in product((-1, 1), repeat=len(rr)-1):
        a = angles[-1]+sum(x*y for x, y in zip(signs, angles))
        z = arc(a)
        check(abs(z-s) > 1e-7, ("angular endpoint", f, s))
        hits += z > s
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
        vals = norms(f, cases, prec)
        check(vals == norms(f, cases, prec+61), ("precision disagreement", f))
        for (a, b), n in zip(cases, vals):
            if f == 7 and (a, b) == (-128, 3):
                check(n == -222510660278783927662936064, "W7 regression")
            check((n < 0) == negative(f, a/b), ("angular parity", f, a, b))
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
    fricke()
    local_checks()
    print("\nPaper 6 finite audit                 Verdict")
    print("----------------------------------   ------------------------")
    print("W+ and angular parity (incl. k=1)    PASS %d/%d (+%d -%d)" %
          (rows, rows, positive, negative_count))
    print("Genus and Hasse, 13 <= p <= 1200    PASS %d hits, %d excluded" %
          (len(seen), collisions))
    print("Odd valuation alone implies inert    FALSE (%d split controls)" % len(control))
    print("Frobenius-Fricke square and sign      PASS")
    print("Local lattices and prime axis         PASS")
    print("Finite checks only. Use --full to print every W+ integer.")


if __name__ == "__main__":
    import sys
    audit("--full" in sys.argv[1:])
