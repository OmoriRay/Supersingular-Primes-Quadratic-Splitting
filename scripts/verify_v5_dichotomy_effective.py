"""Finite arithmetic checks for the v5 proof. Python standard library only.

Run without arguments. No network, source checkout, or precomputed tables needed.
These tests check examples and identities, not asymptotic theorems or zero regions.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt, log, pi, prod, sqrt


def require(ok, detail):
    if not ok:
        raise AssertionError(detail)


def prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n % i for i in range(3, isqrt(n) + 1, 2))


def next_prime(n, modulus=1):
    n += (1 - n) % modulus
    while not prime(n):
        n += modulus
    return n


def primes(n):
    return [p for p in range(2, n + 1) if prime(p)]


def symbol(a, p):
    if p == 2:
        return 0 if a % 2 == 0 else (1 if a % 8 in (1, 7) else -1)
    v = pow(a, p // 2, p)
    return -1 if v == p - 1 else v


def subsets(items):
    for k in range(len(items) + 1):
        yield from combinations(items, k)


def squarefree(n):
    return n > 0 and all(n % (d * d) for d in range(2, isqrt(n) + 1))


def witness():
    targets = primes(19)[1:]
    r = next(r for r in range(25, 1000000, 8)
             if all(symbol(r, p) == -1 for p in targets) and prime(r))
    require(r == 1553 and r % 8 == 1, ("CRT witness", r))
    # The local split calculation must also work for p == 5 mod 8.
    splits = 0
    for p in primes(500)[2:]:
        if symbol(-2, p) != -1:
            continue
        for l in (7, 17, 23, 31, 41, 73, r):
            b = l if l % 8 == 1 else 2 * l
            if l != p and symbol(b, p) == 1:
                for m in (1, 2):
                    require(symbol(-m * p, l) == 1, ("split", p, l, m))
                    splits += 1
    print(f"PASS one auxiliary prime R={r}, {len(targets)} targets, {splits} split tests")
    return r


def check_reference_allocations():
    # The largest prime of one row can be in the other row's a.
    rows = [(5, 13, 17), (5, 17, 41), (5, 13, 41), (13, 17, 41)]
    support = (5, 13, 17, 41)
    patterns = set()
    checks = 0
    for ref, row in product(rows, repeat=2):
        for s0 in product((0, 1), repeat=len(ref)):
            base = dict(zip(ref, s0))
            for s in product((0, 1), repeat=len(row)):
                current = dict(zip(row, s))
                bnorm = vnorm = beta_norm = 1
                for l in support:
                    i0, i = base.get(l, 0), current.get(l, 0)
                    j0, j = int(l in ref) - i0, int(l in row) - i
                    diag = (i + j0, j + i0)
                    remainder = (diag[0] - j0, diag[1] - i0)
                    require(remainder == (i, j), ("reference subtraction", l))
                    if l in ref and l in row:
                        patterns.add(diag)
                    bnorm *= l ** (j0 + i0)
                    vnorm *= l ** sum(remainder)
                    beta_norm *= l ** sum(diag)
                require((bnorm, vnorm, beta_norm) ==
                        (prod(ref), prod(row), prod(ref) * prod(row)), "ideal norms")
                checks += 1
    require(patterns == {(2, 0), (1, 1), (0, 2)}, "missing shared factor pattern")
    for n in range(1, 31):
        pairs = [(i, 2*n-i) for i in range(2*n+1) if min(i, 2*n-i) == 0]
        require(len(pairs) == 2, ("fixed conductor exponent", n))
    require(not squarefree(5 * 13 * 13), "q dividing a is inadmissible")
    print(f"PASS {checks} reference allocations, including shared primes and reversed roles")


def real_amplification():
    # One synthetic A-branch interval (1,4). Compare the entire divisor list
    # with its r-divisible sublist, using integer squared inequalities.
    t = 6
    r = next_prime(100000, 8)
    a1, a2 = next_prime(5*r, 4), next_prime(6*r, 4)
    a = a1 * a2
    den = 32 * a * t * t
    q = next_prime((10 * den) // r, 4)
    require(max(r, a1, a2) < q < a, "largest prime but smaller than a")
    require(9 * den < r * q < 12 * den, "sign window")
    require(all(18432*d < r or d > 4*r
                for d in (1, a1, a2, a)), "forbidden divisor window")
    selected = []
    for parts in subsets((512, 9, a1, a2, r)):
        v = prod(parts)
        if den*r*r < r*q*v*v < 16*den*r*r:
            selected.append(v)
    require(selected == [r], ("extra jumps in the sign test", selected))
    require(prod((512, 9, a1, a2, r, q)) == 128*a*r*q*t*t, "unitary product")
    print("PASS real amplification with q < a, full unitary-divisor sign test")


def multiply(x, y):
    a, b = x
    c, d = y
    return a*c + 2*b*d, a*d + b*c


def power(x, n):
    result = (1, 0)
    for _ in range(n):
        result = multiply(result, x)
    return result


def generator(l):
    for b in range(1, isqrt(l) + 1):
        a = isqrt(l + 2*b*b)
        if a*a - 2*b*b == l and 2*b < a:
            return a, b
    raise AssertionError(("positive generator", l))


def folded(x):
    a, b = x
    # Multiplication by epsilon or its inverse gives an exact folded angle.
    while 2*abs(b) > a:
        a, b = multiply((a, b), (3, -2 if b > 0 else 2))
    require(a > 2*abs(b) > 0, ("folded endpoints", a, b))
    return a, abs(b)


def fricke_slopes(factors):
    values = set()
    norm = prod(l**e for l, e in factors)
    for signs in product((-1, 1), repeat=len(factors)-1):
        x = (1, 0)
        for (l, e), sign in zip(factors, (1,) + signs):
            a, b = generator(l)
            x = multiply(x, power((a, sign*b), e))
        a, b = folded(x)
        require(a*a - 2*b*b == norm and gcd(a, b) == 1 and a % 2,
                ("primitive norm", norm, a, b))
        require((4*b)**2 - 4*(2*a)*a == -8*norm, "form discriminant")
        values.add(Fraction(b, a))
    require(len(values) == 2**(len(factors)-1), ("conjugate pair count", factors))
    return values


def check_fricke(r):
    for g, expected in ((-64, 1728), (64, 8000)):
        require((g+256)**3 == expected*g*g and (g+16)**3 == expected*g,
                ("boundary", g))
        require(g + 4096 // g == 2*g, "double root")
    thresholds = (Fraction(1, 7), Fraction(2, 5))
    observed = set()
    checks = 0
    for n in (1, 2, 3, 6):
        for q in (p for p in primes(500) if p % 8 == 1 and p not in (17, 73)):
            for second in (False, True):
                fixed = [(q, 1), (7, 2), (17, 2), (r, 2*n)]
                if second:
                    fixed.append((73, 1))
                slopes = fricke_slopes(fixed)
                count = len(slopes)
                require(not set(thresholds) & slopes, "avoid synthetic endpoint")
                parity = sum(v < h for v in slopes for h in thresholds) % 2
                observed.add((n, second, parity))
                # Assign monotone exact proxy roots in (-128,128) and above 128.
                roots = [128-512*v for v in slopes] + list(range(129, 129+count))
                for outside in ((), (-129,), (-129, -300), (-128,)):
                    test = [128-512*h for h in thresholds] + list(outside)
                    negative = sum(y < z for y in test for z in roots)
                    require(negative % 2 == parity, ("parity", n, q, outside))
                    require(all(sum(y < z for z in roots) == 2*count for y in outside),
                            "outside contributes every real root")
                    checks += 1
    require(len(observed) == 16, ("both parities expected", observed))
    print(f"PASS Fricke exact ideal products, {checks} parity tests, both boundaries")


def check_angular_selection(r):
    # Use actual powers in Z[sqrt(2)] to realize a fixed positive arc and
    # a fixed zero arc. Each test point is given by its totally positive pair.
    def conjugate(x):
        return x[0], -x[1]

    def base(x):
        parity = 0
        for i, j in product((-1, 1), repeat=2):
            for l, sign in ((7, i), (17, j)):
                a, b = generator(l)
                z = power((a, sign*b), 2)
                if l == 7:
                    y = multiply(x, z)
                else:
                    y = multiply(y, z)
            a, b = folded(y)
            parity ^= int(7*b < a) ^ int(5*b < 2*a)
        return parity

    def shifted(x, shift):
        return base(multiply(x, shift)) ^ base(multiply(x, conjugate(shift)))

    q_points = [(p, generator(p)) for p in primes(3000) if p % 8 == 1 and p not in (17, r)]
    n = next(k for k in range(2, 100)
             if {shifted(z, power(generator(r), 2*k)) for _, z in q_points[:10]} == {0, 1})
    shift = power(generator(r), 2*n)
    members = Counter()
    for (p, x), (q, y) in combinations(q_points[:15], 2):
        t1 = shifted(multiply(x, y), shift)
        t2 = shifted(multiply(x, conjugate(y)), shift)
        values = fricke_slopes([(p, 1), (q, 1), (7, 2), (17, 2), (r, 2*n)])
        direct = sum(v < h for v in values for h in (Fraction(1, 7), Fraction(2, 5))) % 2
        require(direct == t1 ^ t2, ("translated arcs", p, q, n))
        members[direct] += 1
    require(members[0] and members[1], "nonconstant translated parity")
    print(f"PASS {sum(members.values())} Fricke angle translations at conductor exponent {n}")


def reduced_forms(disc):
    for a in range(1, isqrt(-disc // 3) + 1):
        for b in range(-a, a+1):
            if (b*b-disc) % (4*a):
                continue
            c = (b*b-disc) // (4*a)
            if a > c or (b < 0 and (abs(b) == a or a == c)):
                continue
            if gcd(gcd(a, b), c) == 1:
                yield a, b, c


def chi(disc, n):
    # On integers > 0 for the three fundamental discriminant families.
    p = -disc
    if p % 2:
        return symbol(n, p)
    if n % 2 == 0:
        return 0
    factor = 8 if p % 8 == 0 else 4
    p //= factor
    sign = -1 if (n % 4 == 3 and p % 4 == 1) else 1
    return sign * symbol(n, p) * (symbol(n, 2) if factor == 8 else 1)


def discriminants(p):
    return (-p if p % 4 == 3 else -4*p, -8*p)


def check_forms():
    forms = cases = 0
    limit = 190
    for p in primes(107)[2:]:
        for d in discriminants(p):
            reduced = list(reduced_forms(d))
            # Periodic cancellation bounds the L(1) tail by |d|/cut.
            period = [chi(d, i) for i in range(1, -d+1)]
            require(sum(period) == 0, ("nonprincipal", d))
            cut = -d*50
            partial = sum(period[(i-1) % (-d)]/i for i in range(1, cut+1))
            require(abs(partial - pi*len(reduced)/sqrt(-d)) <= 1/50 + 1e-10,
                    ("class number and L(1)", d, len(reduced)))
            for a, b, c in reduced:
                forms += 1
                require(3*a*a <= -d <= 4*a*c, ("reduction", a, b, c))
                for l in (3, 5, 7, 11, 13):
                    if l == p:
                        continue
                    actual = sum((a*x*x+b*x*y+c*y*y) % l == 0
                                 for x in range(l) for y in range(l))
                    predicted = 1+(l-1)*(1+chi(d, l))
                    require(actual == predicted, ("local zero count", d, l, actual))
                    cases += 1
                axis = set()
                off_axis = 0
                for x in range(-isqrt(2*limit//a), isqrt(2*limit//a)+1):
                    for y in range(-isqrt(2*limit//c), isqrt(2*limit//c)+1):
                        v = a*x*x+b*x*y+c*y*y
                        require(2*v >= a*x*x+c*y*y, "reduced box")
                        if 0 < v <= limit:
                            if y:
                                off_axis += 1
                            elif squarefree(v):
                                axis.add(v)
                require(len(axis) <= 1 and off_axis*off_axis*p <= (24*limit)**2,
                        ("squarefree box", d, a, b, c))
    # Distinct ideal classes forced by two small split primes.
    examples = 0
    for p in range(58001, 62001, 2):
        if not prime(p):
            continue
        for d in discriminants(p):
            if all(chi(d, l) == 1 for l in (7, 17)):
                bound = isqrt((-d-1)//4)
                ideals = [7**a*17**b for a in range(8) for b in range(8)
                          if 7**a*17**b <= bound]
                require(len(list(reduced_forms(d))) >= len(ideals),
                        ("split ideal lower bound", d, ideals))
                examples += 1
                break
        if examples == 5:
            break
    require(examples == 5, "missing split-prime examples")
    print(f"PASS {forms} reduced forms, {cases} local zero counts, class and box bounds")


def check_sieve_and_page():
    for d in (-23, -52, -88):
        small = [l for l in (3, 5, 7, 11, 13) if d % l]
        g = {l: Fraction(1+(l-1)*(1+chi(d, l)), l*l) for l in small}
        ids = {prod(f): f for f in subsets(small) if prod(f) <= 70}
        density = {i: prod((g[l] for l in f), start=Fraction(1))
                   for i, f in ids.items()}
        h = {i: prod((g[l]/(1-g[l]) for l in f), start=Fraction(1))
             for i, f in ids.items()}
        mu = {i: (-1)**len(f) for i, f in ids.items()}
        total = sum(h.values())
        y = {i: mu[i]*h[i]/total for i in ids}
        lam = {i: sum(mu[j//i]*y[j] for j in ids if j % i == 0)/density[i]
               for i in ids}
        require(lam[1] == 1 and all(abs(lam[i]) <= i*i for i in ids), "weights")
        main = sum(lam[i]*lam[j]*density[i]*density[j]/density[gcd(i, j)]
                   for i, j in product(ids, repeat=2))
        require(main == 1/total, ("Selberg identity", d, main, 1/total))
    for a, b, k in product((-1, 0, 1), (-1, 0, 1), range(1, 9)):
        local = 1+a**k+b**k+(a*b)**k
        require(local == (1+a**k)*(1+b**k) >= 0, "Page positivity")
    require(2*Fraction(100, 122) > 1+Fraction(1, 4), "two-zero contradiction")
    # The 1*chi weights recover exactly 2^omega(a) on split squarefree factors.
    checked = 0
    for p in (7, 23, 31, 47, 71, 79):
        for factors in subsets([3, 5, 7, 11, 13, 17, 19]):
            weight = sum(chi(-p, prod(sub)) for sub in subsets(factors))
            require(weight >= 0, "nonnegative convolution")
            if all(symbol(l, p) == 1 for l in factors):
                require(weight == 2**len(factors), "split weight")
            elif any(symbol(l, p) == -1 for l in factors):
                require(weight == 0, "inert factor")
            checked += 1
    print(f"PASS exact sieve weights, Page local coefficients, {checked} split weights")


def check_short_prime_moment():
    # Test the moment expansion and its coefficient-square bound independently.
    pool = [l for l in primes(83) if l > 41]
    weights = {l: Fraction(41 * symbol(-8, l), l) for l in pool}
    h = 3
    coeff = Counter()
    for terms in product(pool, repeat=h):
        coeff[prod(terms)] += prod(weights[l] for l in terms)
    require(sum(x*x for x in coeff.values()) <= 6 * len(pool)**h, "moment coefficients")
    checks = 0
    for p in primes(251)[2:]:
        raw = sum(Fraction(41, l)*symbol(-8*p, l) for l in pool)
        lifted = sum(v * symbol(n, p) *
                     (-1 if n % 4 == p % 4 == 3 else 1)
                     for n, v in coeff.items())
        require(raw**h == lifted, ("reciprocity and moment", p))
        checks += 1
    print(f"PASS {checks} exact third moments, including zero symbols")


def check_costs():
    # Numerical sanity checks on the convergent dyadic majorants, not estimates
    # of implicit constants and not assertions about the actual primes counted.
    def small(j):
        return log(2*j)/(j*j) + j*2**(-j/4) + 1/(j*j)

    last = float("inf")
    for start in (32, 64, 128, 256, 512):
        cost = sum(small(j) for j in range(start, 10000))
        require(0 < cost < last, ("small-prime majorant", start))
        last = cost
    for exponent in (5001, 10013, 20000):
        # Put V=2^exponent. Normalize by V/log V before summation so
        # that even the full interval up to V^2 fits in floating point.
        start = exponent // 1000
        log_v = exponent * log(2)
        weighted = sum(sqrt(2)*log_v / (((j+1)*log(2))**2)
                       for j in range(start, 2*exponent))
        constant = 1 / (4 * log_v)
        require(weighted + constant < 3000, ("medium dyadic tail", exponent))
    # With V^2 as cutoff the constant term is bounded, at V^7 it diverges.
    for v in (10**6, 10**9, 10**12):
        normalized = [sqrt(v**k)*log(v)/(v*log(v**k)**2) for k in (2, 7)]
        require(normalized[0] < 1 and normalized[1] > 1000, "wrong cutoff")
    print("PASS dyadic loss and cutoff checks")


def main():
    r = witness()
    check_reference_allocations()
    real_amplification()
    check_fricke(r)
    check_angular_selection(r)
    check_forms()
    check_sieve_and_page()
    check_short_prime_moment()
    check_costs()
    print("PASS all finite checks. Asymptotic arguments are in the paper.")


if __name__ == "__main__":
    main()
