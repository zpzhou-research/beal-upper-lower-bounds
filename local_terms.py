"""Local coefficients for Appendix A and the shared correction in Section 4.
Adapted from the project's earlier weight checks in audit_weights.py.
The weights are read from the accompanying weights.json.
U, W and L scale local coefficients, weights and logarithms respectively.
"""
from fractions import Fraction as F
from functools import cache
import json
from math import ceil, floor, gcd, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
U, W, L = 10**5, 10**6, 10**6
LEVELS = (11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53)
SQUARE = LEVELS[2:10]
# One-based column numbers in Appendix A. Retain the original vector layout.
# In particular, the square model with valuation 2B+C (29 through 36)
# never contributes to a weighted inequality.
ZERO_COLUMNS = (24, 26, *range(29, 37), 38, 39)
PRIMES = tuple(n for n in range(2, 522) if all(n % d for d in range(2, isqrt(n)+1)))


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


@cache
def series(t):
    t = F(t)
    v = (t - 1)/(t + 1)
    check(0 <= v <= F(1, 3), t)
    lower = 2*sum(v**j/j for j in range(1, 44, 2))
    return lower, lower + 2*v**45/(45*(1-v*v))


@cache
def logs(t):
    # Certify a single integer floor for 10^6 log(t), without floating point.
    t = F(t)
    h = floor(t).bit_length() - 1
    t /= 2**h
    a, b = series(t)
    c, d = series(F(2))
    low, high = floor(L*(a+h*c)), ceil(L*(b+h*d))
    check(high == low+1, ('logarithm requires more terms', t))
    return low, high


def term(n, q):
    return n*logs(q)[int(n >= 0)]


@cache
def divisors(n):
    return tuple(x for x in range(1, n+1) if not n % x)


def indices(q, ell, v, mode):
    # The two E_0 fields have odd auxiliary factors 3 and 1, respectively.
    # For the square model the auxiliary factor is 12.
    h = ell * mode
    if q == ell:
        if not v:
            return (ell-1, ell*(ell-1), ell**2-1)
        if mode == 3 and ell % 3 == 1:
            h = ell
        return tuple((ell-1)*a for a in divisors(h))
    if mode == 12 and q in (2, 3):
        if not v:
            return tuple(2*a for a in divisors(1152 if q == 2 else 288))
        return tuple(2*a for a in divisors(24*ell) if v % ell or a % ell)
    if q == 3 and mode == 3:
        if not v:
            return (2, 6, 8)
        return (2, 6, 2*ell, 6*ell) if v % ell else (2, 6)
    return ((2 if q == 2 else 1)*h//gcd(h, v),)


@cache
def correction(q, ell, e, m, good_two):
    # Direct shifted ceiling in (7). All terms in the sum have denominator 2*ell*e.
    a = (e//(q-1))+1
    # The next increment e - (q-1)q^i is negative for i >= bit_length(e).
    b = max(e*i - q**i for i in range(e.bit_length()+1))
    val, n = 0, e
    while n % q == 0:
        n //= q
        val += 1
    # Use d_2=1 for good E_0 at 2, and the general d* elsewhere.
    d = e if good_two else e-1+val*e
    total = 0
    for j in range(1, (ell+1)//2):
        top = max(j*d+(j+1)*a, (j+1)*e*(1+(q == 2)))
        shift = j*j*m*e
        rounded = ceil(F(2*ell*top-shift, 2*ell*e))
        total += (rounded*e + (j+1)*b)*2*ell + shift
    return F(24*total, (ell**2+ell-12)*(ell-1)*e)


@cache
def score(q, ell, v, mode):
    # v is the power valuation after cancellation and multiplicity,
    # in half-units of the denominator valuation for E_0.
    factor = 1 if mode == 12 else 2
    m = v*factor if q != ell and not (q == 2 and mode == 1) and v % ell else 0
    cost = max(correction(q, ell, e, m, q == 2 and mode != 12 and v == 0)
               for e in indices(q, ell, v, mode))
    return floor((m-cost)*U/factor)


@cache
def core(q, x, y, z):
    H = x+y+z
    v = H-4 if q == 2 else H
    coeff = [score(q, ell, v, mode) for mode in (3, 1) for ell in LEVELS]
    coeff.extend(U*n for n in (H, 2*x-H, 2*y-H, 2*z-H))
    a, b = (max(0, y-6), max(0, z-6)) if q == 2 else (y, z)
    coeff.extend(score(q, ell, v, 12) for v in (2*a+b, a+2*b) for ell in SQUARE)
    return tuple(coeff)


def price(ell, mult):
    return F(mult*ell*(ell+5), ell**2+ell-12)*F(logs(F(22, 7))[1], L)


SEED = [price(ell, 3) for _ in range(2) for ell in LEVELS] + [2115, 0, 0, 0]
COST = SEED + [price(ell, 6) for _ in range(2) for ell in SQUARE] + [F(logs(2)[1], L)]*2 + [0, 0]


def states(q, p, even, limits):
    cap = {2: 234, 3: 73, 5: 51, 7: 43, 11: 35, 13: 35}.get(q, 31)
    check(2*cap*logs(q)[1] < 2115*L, ('initial cap', q))
    if q != 2:
        yield (0, 0, 0)
    for r, degree in enumerate((4, 5, p)):
        if q == 2 and even is not None and r != even:
            continue
        step = 1 if p == 17 and r == 2 else degree
        for v in range(degree, cap+1, step):
            if limits and r == 2 and v*logs(q)[0] >= limits[int(q != 2)]*L:
                continue
            yield tuple(v if t == r else 0 for t in range(3))


def weighted_rows(group):
    """36 rows per group in order (even base, least power, target)."""
    record = json.loads((ROOT / "weights.json").read_text())
    data = record[{11: "=11", 13: "=13", 17: ">=17"}[group]]
    limits = {11: (227, 150), 13: (232, 141), 17: (234, 137)}[group]
    rows = []
    for even in range(3):
        for least in range(3):
            i, j = [r for r in range(3) if r != least]
            weights = data['joint'][f'{even},{least}']
            for k, vector in zip((0, 0, 1, 3), weights, strict=True):
                case = (group, even, least, len(rows) % 4)
                check(len(COST) == len(vector) == 48 and
                      all(type(w) is int and w >= 0 for w in vector), ('weights', case))
                check(all(vector[col-1] == 0 for col in ZERO_COLUMNS),
                      ('nonzero weight in an unused column', case))
                rhs = sum(F(c)*w/W for c, w in zip(COST, vector))
                table = {}
                active = [(n, w) for n, w in enumerate(vector) if w]
                for q in PRIMES:
                    best = {}
                    for a in states(q, group, even, limits):
                        extra = (a[i]-a[j], a[j]-a[i], a[least]-a[i], a[least]-a[j])
                        matrix = core(q, *a) + tuple(U*x for x in extra)
                        loss = sum(matrix[n]*w for n, w in active)
                        deficit = (k*a[1] if q != 2 else 0)*U*W - loss
                        if q == 2:
                            key = a[even] if even else 0
                        elif a[2]:
                            key = a[2]
                        else:
                            # At odd q not dividing z distinguish q|x, q|y and neither.
                            key = -1 if a[0] else -2 if a[1] else 0
                        best[key] = max(best.get(key, deficit), deficit)
                    if q == 521:
                        check(max(best.values()) <= 0, ('tail', q, group, even, least, k))
                    table[q] = best
                rows.append((ceil(rhs*U*W*L), table))
    return rows
