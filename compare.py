"""Section 2. Certify all 126 endpoints with rational logarithm intervals."""
import csv
from fractions import Fraction as F
from functools import cache
from math import isqrt
from pathlib import Path
import sys

from cover import INTERVALS
from local_terms import series, check

# Exponent cap, then 1000*C for p = 11, 13 and p >= 17.
BOUNDS = {(3, 4): (87, 251106, 219591, 216369),
          (3, 5): (264, 280260, 266740, 268570),
          (3, 7): (184, 213499, 194148, 172213),
          (4, 5): (73, 149730, 140550, 136670)}
B37 = dict(zip((23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67),
               (1785, 379, 257, 105, 65, 53, 39, 25, 17, 15, 13), strict=True))


@cache
def logarithm(n):
    j = n.bit_length()-1
    lo, hi = series(F(n, 2**j))
    a, b = series(F(2))
    return lo+j*a, hi+j*b


def endpoint(p, c):
    # The index k stands for the odd integer 2*k+1.
    def allowed(k):
        n = 2*k+1
        lo, hi = logarithm(n)
        check(1000*p*hi < c or 1000*p*lo > c, ('refine logarithm', n))
        return 1000*p*hi < c

    left, right = 0, 1
    while allowed(right):
        left, right = right, 2*right
    while right > left+1:
        mid = (left+right)//2
        if allowed(mid):
            left = mid
        else:
            right = mid
    n = 2*left+1
    check(1000*p*logarithm(n)[1] < c < 1000*p*logarithm(n+2)[0], (p, c, n))
    return n


def least_odd(r, s, p):
    if (r, s) == (3, 4):
        return 10**10+1
    if (r, s) == (3, 5):
        check(p <= 263, p)
        return 2*10**12+1
    if (r, s) == (3, 7):
        if p > 67:
            check(p > 69, p)
            return None  # Excluded by the divisor of the odd part and Theorem 6.1.
        if p <= 19:
            return (10**10 if p in (11, 13) else 10**6)+1
        return B37[p]+2
    return {11: 5001, 13: 1001}.get(p, 227)


def rows():
    found = {}
    counts = {'size': 0, 'valuation': 0, 'search': 0}
    yield ['r', 's', 'p', 'C', 'upper_odd', 'lower_odd_used', 'decision', 'odd_parts_to_search']
    for (r, s), (cap, c11, c13, c17) in BOUNDS.items():
        for p in range(11, cap+1):
            if any(p % d == 0 for d in range(2, isqrt(p)+1)):
                continue
            c = {11: c11, 13: c13}.get(p, c17)
            hi = endpoint(p, c)
            lo = least_odd(r, s, p)
            if (r, s) == (3, 7) and p in B37:
                check(hi == B37[p], (p, hi))
            count = 0
            if lo is None:
                reason = 'valuation'
            elif hi < lo:
                reason = 'size'
            else:
                check((r, s) == (4, 5), (r, s, p))
                reason = 'search'
                count = (hi-lo)//2+1
                found[p] = (lo, hi)
            counts[reason] += 1
            yield [r, s, p, f'{c//1000}.{c%1000:03d}', hi, lo or '', reason, count]
    check(counts == {'size': 98, 'valuation': 23, 'search': 5}, counts)
    check(found == INTERVALS, found)


if __name__ == "__main__":
    result = list(rows())
    if sys.argv[1:] == ['--csv']:
        csv.writer(sys.stdout, lineterminator='\n').writerows(result)
    elif len(sys.argv) == 1:
        path = Path(__file__).with_name('comparison.csv')
        expected = [list(map(str, row)) for row in result]
        check(list(csv.reader(path.read_text().splitlines())) == expected, 'CSV mismatch')
        print('PASS 126 cases across four signatures (98 by size, 23 by valuation, 5 intervals).')
        print(sum(r[-1] for r in result[1:]), 'pairs (p, w) in the five intervals.')
    else:
        sys.exit('usage: python -B compare.py [--csv]')
