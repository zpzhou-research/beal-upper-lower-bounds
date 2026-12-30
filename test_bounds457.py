"""Compare the three local tables in Section 4 with direct Fraction arithmetic."""

from fractions import Fraction as Q
from functools import cache
from math import ceil, gcd, prod

import bounds457 as b

if not __debug__:
    raise SystemExit("Run without -O.")


@cache
def local_cost(ell, p, e, m):
    """The full local cost in Corollary 2.7, with the upper different d*."""
    t = (ell - 1) // 2
    ep, vp = e, 0
    while ep % p == 0:
        ep //= p
        vp += 1
    d = 1 + vp - Q(1, e)
    a = Q(1 + e // (p - 1), e)
    # Consecutive differences of i - p^i/e are 1 - p^i(p-1)/e.
    assert 2**10 > e
    b = max(i - Q(p**i, e) for i in range(11))
    total = Q(0)
    for j in range(1, t + 1):
        shift = Q(j * j * m, 2 * ell)
        top = max(j * d + (j + 1) * a, (j + 1) * (2 if p == 2 else 1))
        total += ceil(top - shift) + shift + (j + 1) * b
    return Q(24 * ell, (ell - 3) * (ell + 4) * t) * total


@cache
def direct_score(ell, p, h, quotient):
    """Return the original score divided by 2, or the full quotient score."""
    selected = p not in (2, ell) and h % ell != 0
    m = h if selected else 0
    if p == 2:
        indices = [2 * ell // gcd(ell, h)]
    elif p == ell:
        indices = [ell - 1, ell * (ell - 1)]
        if h == 0:
            indices.append(ell * ell - 1)
    else:
        e = ell // gcd(ell, h)
        if quotient and h % 2:
            e *= 2
        indices = [e]
    cost = max(local_cost(ell, p, e, m) for e in indices)
    return (m - cost) / (1 if quotient else 2)


def check_tables():
    count = 0
    for forced, ell, last in [(b.DZ, 19, 23), (b.DX, 31, 67)]:
        for q in range(2, max(last, *forced) + 1):
            if any(q % i == 0 for i in range(2, q)):
                continue
            cap = {2: 234, 3: 73, 5: 51, 7: 43, 11: 35, 13: 35}.get(q, 31)
            triples = set()
            for n in range(1, cap + 1):
                if n % 4 == 0:
                    triples.add((n, 0, 0))
                if n % 5 == 0:
                    triples.add((0, n, 0))
                if n % 7 == 0:
                    triples.add((0, 0, n))
            if prod(forced) % q:
                triples.add((0, 0, 0))
            else:
                position = 0 if ell == 31 else 2
                triples = {tr for tr in triples if tr[position] > 0}
            assert triples == set(b.valuations(q, forced)), q
            for triple in triples:
                k = sum(triple) - 4 * int(q == 2)
                cases = [(2 * k, False)]
                if ell == 31:
                    cases.extend((k * (4 if t else 1), True) for t in triple[1:])
                for h, quotient in cases:
                    expected = direct_score(ell, q, h, quotient)
                    assert b.score(q, ell, h, quotient) == expected, (q, h, quotient)
                    if q > last and q not in forced:
                        assert b.score(last, ell, h, quotient) == expected
                    count += 1
    print('PASS valuation sets and direct local coefficient checks:', count)


if __name__ == '__main__':
    check_tables()
