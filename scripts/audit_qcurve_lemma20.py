"""Independent finite checks for Paper 6, joint selection and Frobenius scalars."""

from collections import Counter
from itertools import product
from math import comb, isqrt, prod
from fractions import Fraction


def primes(limit):
    return [p for p in range(3, limit + 1, 2)
            if all(p % d for d in range(3, isqrt(p) + 1, 2))]


def symbol(a, p):
    v = pow(a, (p - 1) // 2, p)
    return -1 if v == p - 1 else v


def frobenius(p):
    # Work in F_p[w], w^2 = d. Count points independently of the Hasse test.
    d = next(a for a in range(2, p) if symbol(a, p) == -1)
    field = list(product(range(p), repeat=2))
    zero, one = (0, 0), (1, 0)

    def add(x, y):
        return ((x[0] + y[0]) % p, (x[1] + y[1]) % p)

    def scale(c, x):
        return (c * x[0] % p, c * x[1] % p)

    def mul(x, y):
        return ((x[0]*y[0] + d*x[1]*y[1]) % p, (x[0]*y[1] + x[1]*y[0]) % p)

    def power(x, n):
        y = one
        while n:
            if n & 1:
                y = mul(y, x)
            x, n = mul(x, x), n // 2
        return y

    def norm(x):
        return (x[0]**2 - d*x[1]**2) % p

    def hasse(a, b):
        h = (p - 1) // 2
        result = zero
        for i in range((h + 1) // 2, 2*h // 3 + 1):
            j = 2*h - 3*i
            term = mul(power(a, j), power(b, h-i-j))
            result = add(result, scale(comb(h, i)*comb(h-i, j), term))
        return result

    chi = [symbol(a, p) for a in range(p)]
    cubes = [power(x, 3) for x in field]

    def trace(a, b):
        return -sum(chi[norm(add(add(c, mul(a, x)), b))]
                    for x, c in zip(field, cubes))

    twist = next(x for x in field if chi[norm(x)] == -1)
    generic = outside = 0
    special = set()
    for j in field:
        if j == zero or j == (1728 % p, 0):
            # All sextic or quartic twists, including the exceptional traces.
            e = 6 if j == zero else 4
            reps = {}
            for x in field[1:]:
                reps.setdefault(power(x, (p*p-1)//e), x)
            assert len(reps) == e
            for x in reps.values():
                a, b = (zero, x) if e == 6 else (x, zero)
                if hasse(a, b) == zero:
                    special.add(trace(a, b))
            continue
        k = mul(j, power(add((1728 % p, 0), scale(-1, j)), p*p-2))
        a, b = scale(3, k), scale(2, k)
        if hasse(a, b) != zero:
            continue
        t = trace(a, b)
        assert abs(t) == 2*p
        assert trace(mul(a, power(twist, 2)), mul(b, power(twist, 3))) == -t
        generic += 1
        outside += int(j[1] != 0)
    assert generic == p // 12
    assert (0 in special) == (p % 4 == 3)
    assert ({p, -p} <= special) == (p % 3 == 2)
    if p == 5:
        assert d == 2 and trace(zero, (1, 1)) == 5
    if p == 7:
        assert d == 3 and trace((1, 1), zero) == 0
    return generic, outside


def norm_checks():
    ps = [p for p in primes(199) if p % 8 in (5, 7)]
    for p in ps:
        # Each parity-restricted coordinate runs once through F_p.
        count = sum(symbol(a*a-2*b*b, p) == -1
                    for a in range(1, 2*p, 2) for b in range(2, 2*p+1, 2))
        assert 2*count == ((p-1)**2 if p % 8 == 7 else p*p-1)
        if p >= 13:
            assert 3*count > p*p
        for x in (4*p+1, 9*p-1, 16*p):
            aa = Counter(a % p for a in range(x | 1, 2*x+1, 2))
            bb = Counter(b % p for b in range(2, x//2+1, 2))
            chi = [symbol(v, p) for v in range(p)]
            bad = sum(na*nb for a, na in aa.items() for b, nb in bb.items()
                      if chi[(a*a-2*b*b) % p] == -1)
            m, k = aa.total(), bb.total()
            assert 4*abs(bad*p*p - count*m*k) <= p**3*(m+k)
    cases = 0
    x = 113
    for a in range(x, 2*x+1, 2):
        for b in range(2, x//2+1, 2):
            n = a*a-2*b*b
            assert x*x <= 2*n < 8*x*x and n % 8 == 1
            m, factors = n, []
            for r in range(3, isqrt(n)+1, 2):
                while m % r == 0:
                    m //= r
                    factors.append(r)
            if m > 1:
                factors.append(m)
            assert sum(r % 8 == 7 for r in factors) % 2 == 0
            assert all(v % 2 == 0 for r, v in Counter(factors).items()
                       if r % 8 in (3, 5))
            marked = [r if r % 8 == 1 else 2*r for r in factors if r % 8 in (1, 7)]
            for p in ps:
                if symbol(n, p) == -1:
                    assert n % p and prod(symbol(z, p) for z in marked) == -1
                    cases += 1
    return len(ps), cases


def arcs():
    # Representatives have 0 <= b/a < 2/3. Cross-check by zeta_L coefficients.
    cap = 32768
    ideals = [0]*(cap+1)
    angles = []
    for a in range(1, isqrt(9*cap)+1):
        for b in range((2*a+2)//3):
            n = a*a-2*b*b
            if n <= cap:
                ideals[n] += 1
                angles.append((n, Fraction(b, a)))
    expected = [0]*(cap+1)
    for d in range(1, cap+1, 2):
        sign = 1 if d % 8 in (1, 7) else -1
        for n in range(d, cap+1, d):
            expected[n] += sign
    assert ideals == expected
    worst = 0
    for i in range(15):
        m = 2**i
        values = sorted(t for n, t in angles if m <= n <= 2*m)
        # Order by b/a. Multiplication by epsilon gives the next turn.
        doubled = values + [(2+3*t)/(3+4*t) for t in values]
        # Multiplication by h+sqrt(2) advances an exact arc of width
        # atanh(sqrt(2)/h)/log(epsilon) > 1/(2h).
        for h in (4, 100, m+2, 10**10):
            right = 0
            for left, t in enumerate(values):
                end = (1+h*t)/(h+2*t)
                while right < left+len(values) and doubled[right] <= end:
                    right += 1
                denom = Fraction(m, 2*h)+isqrt(m)+1
                worst = max(worst, (right-left)/denom)
        # The positive rational ray already contributes order sqrt(m).
        assert sum(t == 0 for t in values) == isqrt(2*m)-isqrt(m-1)
    assert worst < 40
    return len(angles), worst


def angular_boxes():
    # Rational coordinates on the generator region. Slope and n/N
    # are monotone smooth coordinates for angle and log(n/N).
    counts = []
    for t in (4, 6, 8, 10, 12):
        n = t**4
        boxes = Counter()
        for a in range(1, isqrt(18*n)+1):
            for b in range((2*a+2)//3):
                norm = a*a-2*b*b
                if n < norm <= 2*n:
                    boxes[t*b//a, (t*(norm-n)-1)//n] += 1
        peak = max(boxes.values())
        assert peak*t*t <= 20*n
        assert sum(boxes.values()) >= n//2
        counts.append(peak)
    for e in range(200):
        assert (e+1)**2 <= comb(e+3, 3)
    return counts


def assignments():
    # The signs in the relation may differ from the actual divisibility sides.
    x = 31
    box = list(product(range(x, 2*x+1, 2), range(2, x//2+1, 2)))
    rs = (7, 17, 23)
    roots = {r: next(i for i in range(r) if i*i % r == 2) for r in rs}
    masks = Counter(sum(1 << i for i, r in enumerate(rs) if (a*a-2*b*b) % r == 0)
                    for a, b in box)
    event = sum(c*d for i, c in masks.items() for j, d in masks.items() if i | j == 7)
    bound = 0
    for choices in product(range(4), repeat=len(rs)):
        counts = []
        for h in range(2):
            tests = [(r, (-1)**v * roots[r]) for r, v in zip(rs, choices) if v//2 == h]
            size = prod(r for r, _ in tests)
            count = sum(all((a+b*s) % r == 0 for r, s in tests) for a, b in box)
            assert count*size <= 16*x*x
            counts.append(count)
        bound += prod(counts)
    assert 0 < event <= bound
    return event, bound, len(box)**2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable the audit assertions")
    results = [frobenius(p) for p in primes(61) if p >= 5]
    generic, outside = map(sum, zip(*results))
    assert outside > 0
    print(f"[VERIFIED] Frobenius p=5..61, generic SS j={generic}, nonrational={outside}, "
          f"twists tested={2*generic}, exceptional traces checked")
    print("[VERIFIED] selection density primes, negative symbols:", norm_checks())
    print("[VERIFIED] selection joint event, assignment sum, sample pairs:", assignments())
    print("[VERIFIED] angular ideal count, rational upper bound on normalized count:", arcs())
    print("[VERIFIED] slope and norm box occupancies:", angular_boxes())
    print("PASS: finite checks only.")
