"""Reconstruct all progression lists from the inequalities in the appendix."""
from fractions import Fraction
from functools import cache
from time import monotonic
from math import isqrt
from pathlib import Path
from local_terms import PRIMES, U, W, L, check, weighted_rows, term, logs, series

ROOT = Path(__file__).resolve().parent
INTERVALS = {11: (5001, 815713), 13: (1001, 49589), 17: (227, 3099), 19: (227, 1329), 23: (227, 379)}
SCALE = U*W*L
MAX_H = 282_417  # Verified independently from the local bounds in test_cover.py.


def factor(w):
    factors = {}
    for q in range(3, isqrt(w)+1, 2):
        if q*q > w:
            break
        while w%q == 0:
            factors[q] = factors.get(q, 0) + 1
            w //= q
    if w > 1:
        factors[w] = 1
    return factors


@cache
def patterns(q):
    """At each residue, record the possible divisibilities of x and y."""
    m = 25 if q == 5 else q
    pairs = [set() for _ in range(m)]
    fourth = {(pow(i, 4, m), i%q == 0) for i in range(m)}
    fifth = {(pow(i, 5, m), i%q == 0) for i in range(m)}
    for a, x in fourth:
        for b, y in fifth:
            if not (x and y):
                pairs[(a+b)%m].add(-1 if x else -2 if y else 0)
    return pairs


@cache
def tables(group):
    # For q not dividing w start with the largest deficit for q|x, q|y or neither.
    # An entry of changes[q] can only lower this upper bound.
    rows = weighted_rows(group)
    base = [c for c, t in rows]
    two = [t[2] for c, t in rows]
    changes = {}
    multiples = {}
    for q in PRIMES[1:]:
        column = [t[q] for c, t in rows]
        fixed = {j: [d[j] for d in column] for j in column[0] if j > 0}
        if q == 521:
            multiples[q] = fixed, [0]*36
            continue
        initial = [term(max(d[-2], d[-1], d[0]), q) for d in column]
        base = [c+v for c, v in zip(base, initial)]
        multiples[q] = fixed, initial
        # Store corrections only where testing residues can improve a bound.
        updates = []
        for residue, possible in enumerate(patterns(q)):
            if residue%q == 0:
                updates.append([])
            elif not possible:
                updates.append(None)
            else:
                update = []
                for i, d in enumerate(column):
                    v = term(max(d[j] for j in possible), q)
                    if v < initial[i]:
                        update.append((i, v-initial[i]))
                updates.append(update)
        if any(a is None or a for a in updates):
            changes[q] = updates
    return base, two, multiples, changes


def ceil_div(a, b):
    return -(-a // b)


@cache
def odd_part_limits():
    """Exact floors of exp(h/5000) for 0 <= h <= MAX_H, Appendix A."""
    unit = 10**40
    n = 10002000200013334000026667555580953015887
    # The logarithm bounds certify n rather than relying on its derivation.
    check(series(Fraction(n, unit))[1] < Fraction(1, 5000)
          < series(Fraction(n+1, unit))[0], 'uncertified multiplier')
    # Enclose unit * exp(h/5000) by rounding outwards after each product.
    lower = upper = unit
    limits = [1]
    for h in range(1, MAX_H+1):
        lower = lower*n // unit
        upper = ceil_div(upper*(n+1), unit)
        limit = lower // unit
        check(limit == upper // unit, ('ambiguous odd-part limit', h))
        limits.append(limit)
    return limits


def root(n, r):
    if n < 0 and r == 5:
        return -1-root(-1-n, r)
    if r == 4:
        a = isqrt(isqrt(n))
    else:
        a = 1 << ((n.bit_length()+r-1)//r)
        while a:
            b = ((r-1)*a + n//a**(r-1))//r
            if b >= a:
                break
            a = b
    check(a**r <= n < (a+1)**r, (n, r, a))
    return a


@cache
def residues(Z):
    """For all b>0, classes of x for which v_2(Z-x^4)=5b."""
    roots = [1]
    result = {}
    for j in range(1, 231):
        lifts = [v for r in roots for v in (r, r+2**j)]
        roots = [v for v in lifts if (v**4-Z) % 2**(j+1) == 0]
        if j%5 == 0:
            result[j//5] = [v for v in lifts if v not in roots]
    return result


def paths(z, p, b, T):
    Z = z**p
    scale = 2**b
    lo = -T if T%2 else -T+1
    hi = min(T, root(Z-16, 5)//scale)
    if lo > hi:
        return []
    y_row = (z, 5, scale*lo, 2*scale, (hi-lo)//2+1)
    V = (scale*T)**5
    start = root(max(15, Z-V-1), 4)+1
    last = root(Z+V, 4)
    step = 2**(5*b+1)
    rems = residues(Z)[b] if b else [(Z-1)%2]
    x_rows = []
    for rem in rems:
        x = start + (rem-start)%step
        if x <= last:
            x_rows.append((z, 4, x, step, (last-x)//step+1))
    return x_rows if sum(r[-1] for r in x_rows) <= y_row[-1] else [y_row]


def branch_bound(bounds, two, e, s, z, p, b, value):
    """All four inequalities must hold with the same even base and least power."""
    if z < 0 and s == 1:
        return 0
    start = 12*e + 4*s
    right = []
    for i in range(start, start+4):
        c = bounds[i] + term(two[i][value], 2)
        if c < 0:
            return 0
        right.append(c)
    h = min(ceil_div(1000*right[2], SCALE), ceil_div(1000*right[3], 3*SCALE))
    # 5 log |t| <= h/1000. Never extrapolate past the certified table.
    check(0 <= h <= MAX_H, ('odd-part limit outside table', h))
    limit = odd_part_limits()[h]
    Z = abs(z)**p
    if s != 2:
        limit = min(limit, root(2*Z if s == 0 else Z, 5) // 2**b)
    if s == 2 and (limit * 2**b)**5 < Z:
        return 0
    if s == 0 and 2*(limit * 2**b)**5 < Z:
        return 0
    return limit


def restrict_sign(rhs, changes, z, p):
    """Use the residue of z^p at all odd primes below 521 not dividing z."""
    fixed = rhs.copy()
    for q, updates in changes.items():
        update = updates[pow(z, p, len(updates))]
        if update is None:
            return None
        for i, delta in update:
            fixed[i] += delta
    return fixed


def candidates(w, p):
    base, two, multiples, changes = tables(min(p, 17))
    terms = []
    for q, v in factor(w).items():
        fixed, initial = multiples[min(q, 521)]
        if p*v not in fixed:
            return
        terms.append((fixed[p*v], initial, logs(q)))

    def bound(i):
        # Replace the default at each q|w by the term with third entry p*v_q(w).
        c = base[i]
        for coef, initial, pair in terms:
            c += coef[i]*pair[int(coef[i] >= 0)] - initial[i]
        return c

    # Delay expensive refinements while the sets of allowed triples are larger.
    # One failed inequality suffices for each of the nine cases (e, s).
    # First try the second weight vector in every case.
    if all(bound(i) + term(max(two[i].values()), 2) < 0 for i in range(1, 36, 4)):
        return
    rhs = [bound(i) for i in range(36)]
    for e in range(3):
        groups = range(e*12, e*12+12, 4)
        if all(any(rhs[i] + term(max(two[i].values()), 2) < 0 for i in range(j, j+4))
               for j in groups):
            continue
        for a in (range(1, 234//p+1) if e == 2 else [0]):
            if e == 2 and p*a not in two[12*e]:
                continue
            for z in (-2**a*w, 2**a*w):
                if e == 1 and z % 16 != 1:
                    continue
                signed = restrict_sign(rhs, changes, z, p)
                if signed is None:
                    continue
                for b in (range(1, 47) if e == 1 else [0]):
                    value = p*a + 5*b
                    if value not in two[12*e]:
                        continue
                    top = max(branch_bound(signed, two, e, s, z, p, b, value)
                              for s in range(3))
                    if top:
                        yield from paths(z, p, b, top)


def verify():
    import sys
    start = monotonic()
    for p, (lo, hi) in INTERVALS.items():
        count = (hi-lo)//2 + 1
        rows = []
        for n, w in enumerate(range(lo, hi+1, 2), 1):
            rows.extend(candidates(w, p))
            if n % 25000 == 0:
                print(f"p={p} odd parts={n}/{count} elapsed={monotonic()-start:.0f}s",
                      file = sys.stderr, flush=True)
        path = ROOT / "lists" / f"{p}.txt"
        expected = [tuple(map(int, line.split())) for line in path.read_text().splitlines()]
        if sorted(rows) != sorted(expected):
            from collections import Counter
            missing = Counter(rows) - Counter(expected)
            extra = Counter(expected) - Counter(rows)
            raise ValueError((p, 'missing', next(iter(missing), None), 'extra', next(iter(extra), None)))
        print(f"p={p} odd parts={count} rows={len(rows)} indices={sum(r[-1] for r in rows)} OK",
              flush = True)


if __name__ == '__main__':
    verify()
