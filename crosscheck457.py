"""Check the three contradictions in Section 4 without evaluating logarithms.

Use the same mathematical inputs as Theorem 4.1 of the report.
The saved maxima are used only for comparison. Run with Python 3.10 or later.
"""
from fractions import Fraction as F
from functools import cache
from math import ceil, gcd, isqrt, prod
from pathlib import Path

N = 1000
DZ = (2, 3, 11, 29, 41, 59, 71, 151)
DX = (2, 3, 11, 31)
CAP = {2: 234, 3: 73, 5: 51, 7: 43, 11: 35, 13: 35}


@cache
def correction(q, ell, e, m):
    """C_ell of Corollary 2.7, with one fixed index e for the whole sum."""
    order, unit = 0, e
    while unit % q == 0:
        order += 1
        unit //= q
    d = 1 + order - F(1, e)
    a = F(e // (q - 1) + 1, e)
    # i - q^i/e stops increasing when (q-1)q^i >= e.
    i = 0
    while (q - 1) * q**i < e:
        i += 1
    b = i - F(q**i, e)

    half = (ell - 1) // 2
    total = F(0)
    for j in range(1, half + 1):
        t = max(j*d + (j+1)*a, (j+1)*(2 if q == 2 else 1))
        x = F(j*j*m, 2*ell)
        # ceil(t-x) + x = t + {x-t}, including integral and negative shifts.
        total += t + (x-t) % 1 + (j+1)*b
    return 24*ell*total / ((ell-3)*(ell+4)*half)


def coefficient(q, ell, h, quotient=False):
    """Full local coefficient.  The caller halves it for the original curve."""
    m = h if q not in (2, ell) and h % ell else 0
    if q == ell:
        indices = [ell-1, ell*(ell-1)]
        if h == 0:
            indices.append(ell**2-1)
    elif q == 2:
        indices = [2*ell // gcd(ell, h)]
    else:
        n = 2*ell if quotient else ell
        indices = [n // gcd(n, h)]
    return m - max(correction(q, ell, e, m) for e in indices)


def valuations(q, forced):
    """Give the unique positive coordinate and its order, or the zero triple."""
    if forced is None:
        yield None, 0
    for name, degree in zip("ABC", (4, 5, 7)):
        if forced is None or name == forced:
            for nu in range(degree, CAP.get(q, 31) + 1, degree):
                yield name, nu


def maximum(q, target, ell, weights):
    u, v, s = weights
    if target == "AB":
        forced = "C" if q in DZ else None
    else:
        forced = "A" if q in DX else None
    values = []
    for name, nu in valuations(q, forced):
        k = nu - (4 if q == 2 else 0)
        f = coefficient(q, ell, 2*k) / 2
        if target == "AB":
            ab = nu if name in ("A", "B") else 0
            values.append(ab - u*f)
        else:
            a = nu if name == "A" else 0
            t = nu if name == target else 0
            g = coefficient(q, ell, 4*k if t else k, quotient=True)
            values.append(t - u*f - v*g - s*(a-t))
    return max(values)


def power_bound(ell, weights, maxima):
    """Return numerator and denominator of P without reducing large powers."""
    u, v, s = weights
    R = F(ell*(ell+5), (ell-3)*(ell+4))
    alpha = ceil(N*(3*u + 6*v)*R)
    num = 22**alpha * 2**ceil(N*s)
    den = 7**alpha
    for q, value in maxima.items():
        # Every base exceeds one.  Take the ceiling before changing the sign.
        exponent = ceil(N*value)
        if exponent < 0:
            den *= q**(-exponent)
        else:
            num *= q**exponent
    return num, den


def check(target, ell, tail, weights, expected_count, record):
    forced = DZ if target == "AB" else DX
    # Away from the forced primes, q >= tail implies e < q-1 for all
    # possible indices. Then v_q(e) = 0 and a = -b = 1/e.
    primes = {q for q in range(2, tail+1)
              if all(q % d for d in range(2, isqrt(q)+1))}
    if tail not in primes or tail in forced or tail-1 <= (ell if target == "AB" else 2*ell):
        raise ValueError(f"{target}: invalid tail threshold")
    maxima = {q: maximum(q, target, ell, weights) for q in sorted(primes.union(forced))}
    if maxima[tail] != 0:
        raise ValueError(f"{target}: nonzero tail")
    entries = [f"({q}, {value})" for q, value in maxima.items() if value]
    if len(entries) != expected_count or record != [
        f"Target {target} with ell = {ell} and weights " + " ".join(map(str, weights)),
        "Nonzero maxima (q, value): " + " ".join(entries),
        f"Zero tail from {tail} outside the forced primes.",
    ]:
        raise ValueError(f"{target}: mismatch with records/bounds457.txt")

    num, den = power_bound(ell, weights, maxima)
    if target == "AB":
        left, right = 2**N * num, prod(DZ)**(7*N) * den
        claim = "2^N P < D_z^(7N)"
    else:
        # 163/60 = sum_{j=0}^5 1/j! < exp(1).
        left, right = 60**(124*N) * num, 163**(124*N) * den
        claim = "P < (163/60)^(124N)"
    if left >= right:
        raise ValueError(f"{target}: failed strict power comparison")
    print(f"PASS {target}: {len(entries)} nonzero maxima match, zero tail from {tail}"
          f" outside forced primes, {claim}.")


def main():
    path = Path(__file__).resolve().parent / "records" / "bounds457.txt"
    rows = [line for line in path.read_text(encoding="utf-8").splitlines()
            if line.startswith(("Target ", "Nonzero maxima", "Zero tail"))]
    if len(rows) != 9:
        raise ValueError("Expected three groups of local data")
    print(f"N = {N}. Section 4 power comparisons under the stated hypotheses.")
    check("AB", 19, 23, (20, 0, 0), 13, rows[:3])
    check("B", 31, 67, (F(28, 84), F(38, 84), F(24, 84)), 12, rows[3:6])
    check("C", 31, 67, (F(57, 84), F(21, 84), F(8, 84)), 14, rows[6:])


if __name__ == "__main__":
    main()
