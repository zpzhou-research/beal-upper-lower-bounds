"""Section 4. Bound log(AB) or log(T) for x^4 + y^5 = z^7.

Use Theorem 1.1(i) of the lower-bound paper and the assumptions of
Theorem 4.1 of the report. Only the small tables of valuations are
enumerated here.
"""

from fractions import Fraction as Q
from functools import cache
from math import ceil, gcd, isqrt, prod

from local_terms import check, correction, series

DX = (2, 3, 11, 31)
DZ = (2, 3, 11, 29, 41, 59, 71, 151)
CAP = {2: 234, 3: 73, 5: 51, 7: 43, 11: 35, 13: 35}


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def log_bounds(r):
    """Enclose log(r), r >= 1, by the rational series of Appendix A."""
    check(r >= 1, r)
    j = int(r).bit_length() - 1
    lo, hi = series(Q(r, 2**j))
    a, b = series(2)
    return lo + j * a, hi + j * b


def log_term(coefficient, r):
    lo, hi = log_bounds(r)
    return coefficient * (lo if coefficient < 0 else hi)


def valuations(q, forced):
    """The triple (v_q(A), v_q(B), v_q(C)). At most one entry is positive."""
    if q not in forced:
        yield (0, 0, 0)
    for i, degree in enumerate((4, 5, 7)):
        if q in forced and i != (0 if forced == DX else 2):
            continue
        for value in range(degree, CAP.get(q, 31) + 1, degree):
            yield tuple(value if j == i else 0 for j in range(3))


def indices(q, ell, h, quotient):
    """Ramification indices in the field of definition of the ell-torsion."""
    if q == 2:
        return (2 * ell // gcd(ell, h),)
    if q == ell:
        choices = (ell - 1, ell * (ell - 1))
        return choices if h else choices + (ell**2 - 1,)
    # The two base fields contain the respective 2-torsion.
    level = 2 * ell if quotient else ell
    return (level // gcd(level, h),)


@cache
def score(q, ell, h, quotient=False):
    """f_q for E_0, g_q for the quotient. Here h is the full denominator order."""
    m = h if q not in (2, ell) and h % ell else 0
    # False requests d*(q,e), including at 2. The maximum is outside the sum.
    cost = max(correction(q, ell, e, m, False) for e in indices(q, ell, h, quotient))
    return (m - cost) / (1 if quotient else 2)


def bound(forced, ell, last, target, weights):
    """For even z the target is AB. For even x it is either B or C."""
    u, v, s = weights
    check(min(weights) >= 0, weights)
    check((forced, ell, target) in ((DZ, 19, 'AB'), (DX, 31, 'B'), (DX, 31, 'C')),
          (forced, ell, target))
    if target == 'AB':
        check(v == s == 0, ('only E_0 for even z', weights))
    check(prime(last) and last not in forced and last - 1 > (2 if v else 1) * ell,
          ('tail threshold', last))
    primes = {q for q in range(2, last + 1) if prime(q)} | set(forced)
    R = Q(ell * (ell + 5), (ell - 3) * (ell + 4))
    upper = log_term((3 * u + 6 * v) * R, Q(22, 7)) + log_term(s, 2)
    losses = {}
    for q in sorted(primes):
        residuals = []
        for a, b, c in valuations(q, forced):
            k = a + b + c - (4 if q == 2 else 0)
            f = score(q, ell, 2 * k)
            if target == 'AB':
                residuals.append(a + b - u * f)
            else:
                t = b if target == 'B' else c
                h = 4 * k if t else k
                g = score(q, ell, h, quotient=True)
                residuals.append(t - u * f - v * g - s * (a - t))
        losses[q] = max(residuals)
        upper += log_term(losses[q], q)

    # At all larger unforced primes the allowed states and costs are unchanged.
    check(losses[last] == 0, ('tail', target, losses[last]))
    print('Target', target, 'with ell =', ell, 'and weights', *(str(x) for x in weights))
    print('Nonzero maxima (q, value):', *(f'({q}, {d})' for q, d in losses.items() if d))
    print('Zero tail from', last, 'outside the forced primes.')
    print(f'Upper bound for log({target}) in millionths:', ceil(10**6 * upper))
    return upper


def main():
    check(all(prime(q) for q in DX + DZ), (DX, DZ))
    check(prod(DX) == 2046 and prod(DZ) == 49_637_865_486, (DX, DZ))

    upper = bound(DZ, 19, 23, 'AB', (20, 0, 0))
    check(upper < Q(168892, 1000), 'log(AB)')
    check(upper + log_bounds(2)[1] < Q(169586, 1000), 'log(C)')
    check(7 * log_bounds(prod(DZ))[0] > 172, 'log(D_z^7)')
    print('PASS even z: log(C) < 169.586 and log(C) > 172.')

    for target, numerators, limit in (
        ('B', (28, 38, 24), 123_661_332),
        ('C', (57, 21, 8), 122_173_285),
    ):
        weights = tuple(Q(n, 84) for n in numerators)
        upper = bound(DX, 31, 67, target, weights)
        check(upper < Q(limit, 10**6) < 124, ('log(T)', target))
    print('PASS even x: log(T) < 124 in both orders, contrary to the lower bound.')


if __name__ == '__main__':
    main()
