"""Cross-check cover.py with direct integer tests. Run from this directory.

No progression lists are read. The test of the exponential range uses
the coefficients from Appendix A. The assumptions underlying the bounds
are stated in Proposition A.1. Python 3.10+, standard library only.
"""
import json
from fractions import Fraction
from math import ceil
import cover as c
import local_terms as lt

if not __debug__:
    raise SystemExit("Run without -O.")


def roots():
    count = 0
    for r in (4, 5):
        values = set(range(0 if r == 4 else -10000, 10001))
        for j in (1, 5, 17, 60, 149, 300, 500):
            for x in (2**j-1, 2**j, 2**j+1):
                for delta in (-1, 0, 1):
                    values.add(x**r + delta)
                    if r == 5:
                        values.add(-x**r + delta)
        for n in values:
            v = c.root(n, r)
            assert v**r <= n < (v+1)**r
            count += 1
    print("Fourth and signed fifth roots:", count, "OK")


def lifting():
    for Z in range(-31, 32, 2):
        rows = c.residues(Z)
        for b in (1, 2, 3):
            m = 2**(5*b+1)
            expected = [x for x in range(m) if (Z-x**4) % m == m//2]
            assert sorted(rows[b]) == expected
    # For m=2^k, k>=6, the fourth-power map on units has kernel of
    # order eight by (Z/m)^* = C_2 x C_(2^(k-2)). Its image is 1 mod 16.
    for Z in (17**11, (-15)**13, 33**23, -1, 3**11):
        for b in range(1, 47):
            m = 2**(5*b+1)
            found = c.residues(Z)[b]
            assert len(found) == len(set(found)) == (8 if Z % 16 == 1 else 0)
            assert all(0 <= x < m and (Z-x**4) % m == m//2 for x in found)
    print("2-adic lifts: direct enumeration through b=3 and cardinality checks through b=46 OK")


def progressions():
    # Brute force both coordinate ranges with inequalities only, without roots.
    # p=1 supplies many small test targets of both signs, including exact powers.
    counts = {0: 0, 4: 0, 5: 0}
    for p in (1, 11, 13, 17, 19, 23):
        radius = 65 if p == 1 else 3
        for z in range(-radius, radius+1):
            if not z:
                continue
            Z = z**p
            for b in range(4 if z % 2 else 1):
                d = 2**b
                for T in range(0, 16):
                    ys = [d*t for t in range(-T, T+1)
                          if t % 2 and Z-(d*t)**5 >= 16]
                    xs, x, bound = [], 2, (T*d)**5
                    while ys and x**4 <= Z + bound:
                        diff = Z-x**4
                        if abs(diff) <= bound and diff % (2*d**5) == d**5:
                            xs.append(x)
                        x += 1
                    g, expected = (4, xs) if len(xs) <= len(ys) else (5, ys)
                    rows = c.paths(z, p, b, T)
                    assert all(w == z and h == g and n > 0 and step > 0
                               for w, h, a, step, n in rows)
                    actual = sorted(a+step*i for _, _, a, step, n in rows for i in range(n))
                    assert actual == expected, (p, z, b, T, expected, rows)
                    counts[g if rows else 0] += 1
    assert min(counts.values()) > 0
    print("Signed progression cases (0 means empty):", counts, "OK")


def weight_columns():
    # Read the vectors directly and recover their common zero positions.
    record = json.loads((lt.ROOT / 'weights.json').read_text())
    vectors = [v for key in ('=11', '=13', '>=17')
               for group in record[key]['joint'].values() for v in group]
    assert len(vectors) == 108 and all(len(v) == 48 for v in vectors)
    columns = tuple(i for i, values in enumerate(zip(*vectors), 1) if not any(values))
    assert columns == lt.ZERO_COLUMNS, columns
    print("Zero columns in all 108 vectors (one-based):", columns)


def local_checks():
    for q in lt.PRIMES[1:-1]:
        m = 25 if q == 5 else q
        expected = [set() for _ in range(m)]
        for x in range(m):
            for y in range(m):
                if x % q or y % q:
                    expected[(x**4+y**5) % m].add(-1 if x % q == 0 else -2 if y % q == 0 else 0)
        assert c.patterns(q) == expected
    vals = {(0, 0, 0)} | {(v, 0, 0) for v in range(4, 32, 4)}
    vals |= {(0, v, 0) for v in range(5, 32, 5)} | {(0, 0, v) for v in range(11, 32)}
    for q in (523, 1009, 65537):
        for a in vals:
            assert lt.core(q, *a) == lt.core(521, *a)
    print("Odd-prime residue tables and sample tail coefficients OK")
    # Discard every sign, fixed-valuation and residue restriction and take
    # the maximum independently at each prime. This bounds every argument
    # h computed in branch_bound. The fourth vector alone bounds the
    # minimum since it has k=3. The large-prime terms are nonpositive.
    H = 0
    for group in (11, 13, 17):
        rows = lt.weighted_rows(group)
        assert len(rows) == 36
        for i, (cost, table) in enumerate(rows):
            assert max(table[521].values()) <= 0
            if i % 4 == 3:
                high = cost + sum(lt.term(max(table[q].values()), q) for q in lt.PRIMES[:-1])
                H = max(H, ceil(Fraction(1000*high, 3*c.SCALE)))
    assert H == c.MAX_H == 282_417
    print("All 108 tail maxima nonpositive. Upper envelope of h:", H)
    return H


def exponential(H):
    # A separate enclosure at each h, independent of the logarithm, the
    # multiplier in cover.py and the enclosures for all previous h.
    limits = c.odd_part_limits()
    assert len(limits) == H+1
    scale = 10**70
    denominator = 5000 * 64
    assert 0 <= H < denominator
    for h, limit in enumerate(limits):
        # Taylor bounds for exp(r), r = h/(5000*64) < 1. Enclose each
        # term at scale 10^70. From term 41 on, ratios are at most 1/42.
        low = high = a = b = scale
        for j in range(1, 41):
            div = denominator*j
            a = a*h // div
            b = (b*h + div-1) // div
            low += a
            high += b
        div = denominator*41
        high += 2*((b*h + div-1) // div)
        for _ in range(6):
            low = low**2 // scale
            high = (high**2 + scale-1) // scale
        assert low // scale == limit == high // scale, h
    print(f"Exact floor(exp(h/5000)) checked independently for all {H+1} inputs OK")


if __name__ == "__main__":
    roots()
    lifting()
    progressions()
    weight_columns()
    exponential(local_checks())
    print("PASS")
