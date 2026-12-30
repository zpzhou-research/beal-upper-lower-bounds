# An approach to Beal's conjecture via upper and lower bounds

Computational supplement to Zhong-Peng Zhou’s report
[hexagon:2612.12161](https://hexagonmath.org/2612.12161).

The programs compare bounds for four families of generalized Fermat equations,
check the five remaining search intervals and verify the numerical bounds for
$(4,5,7)$. The conclusions depend on the [mathematical inputs](#mathematical-inputs)
in Theorem 1.1 of the report.

[Research timeline](RESEARCH_HISTORY.md) · [MIT License](LICENSE)

## Requirements

Run the commands below from the repository root. Use Python 3.10 or later
(standard library only) and a C++17 compiler. Keep assertions enabled.
All data are included. The recorded runs used Python 3.12.16 and g++ 14.2.

On Windows with PowerShell and MinGW-w64, use `-o verify.exe` and `-o tests.exe`
when compiling, then run `.\verify.exe` and `.\tests.exe`, respectively.

## Quick checks for Sections 2 and 4

```sh
python -B compare.py
python -B bounds457.py
python -B crosscheck457.py
```

| Program | What it checks | Expected output |
|---|---|---|
| [compare.py](compare.py) | Recomputes the 126 cases in [comparison.csv](comparison.csv) | [98 exclusions by size, 23 by valuation, 5 intervals](records/comparison.txt) |
| [bounds457.py](bounds457.py) | Computes the three upper bounds for $(4,5,7)$ | [Two `PASS` lines](records/bounds457.txt) for even $z$ and even $x$ |
| [crosscheck457.py](crosscheck457.py) | Independently recomputes the local maxima, compares them with `records/bounds457.txt` and checks the bounds using integer powers | [Three `PASS` lines](records/crosscheck457.txt) |

Use `python -B compare.py --csv` to print the reconstructed table.
The five intervals left by the comparison require the following two checks.

## Reproduce Table 2 in Section 3

For $x^4+y^5=z^p$, write $|z|=2^a w$ with $w$ odd and positive.
Appendix A explains why the progressions constructed below cover all possible
solutions in the five intervals. Section 3 explains how the sieve excludes them.

```sh
python -B cover.py
g++ -O3 -std=c++17 verify.cpp -o verify
./verify
```

1. [cover.py](cover.py) considers both signs of $z$ for every odd $w$ in
   each closed interval. It reconstructs the [lists of progressions](lists/)
   and checks them against the saved files, including multiplicities, without
   overwriting them. Expect [five lines ending in `OK`](records/cover.txt).
2. [verify.cpp](verify.cpp) sieves the saved lists. Expect
   [five lines with `survivors=0`](records/sieve.txt). An `UNRESOLVED` message
   identifies an index that needs further examination.

Both programs must exit successfully. An interrupted run is incomplete.
Progress goes to standard error. The recorded runs took about 81 seconds
to reconstruct the lists and 28 seconds to sieve them on one thread.

| $p$ | Inclusive range of $w$ | Odd parts | Rows | Indices before sieving | Survivors |
|---:|---:|---:|---:|---:|---:|
| [11](lists/11.txt) | 5,001–815,713 | 405,357 | 17,688 | 16,158,149,889,869 | 0 |
| [13](lists/13.txt) | 1,001–49,589 | 24,295 | 2,650 | 1,115,831,096,166 | 0 |
| [17](lists/17.txt) | 227–3,099 | 1,437 | 333 | 269,545,891,455 | 0 |
| [19](lists/19.txt) | 227–1,329 | 552 | 4 | 6 | 0 |
| [23](lists/23.txt) | 227–379 | 77 | 0 | 0 | 0 |
| **Total** | | **431,718** | **20,675** | **17,543,526,877,496** | **0** |

Keep the empty file [lists/23.txt](lists/23.txt). The construction excludes
all 77 odd parts for $p=23$ before the sieve runs.

### A hand check for p = 19

Each row `z g A D N` gives a progression $A+Di$ for $0\le i<N$.
It lists possible values of $|x|$ when $g=4$ and of $y$ when $g=5$.
In either case $z^p-(A+Di)^g$ must be a $(9-g)$-th power.

All [four rows for 19](lists/19.txt) have $g=4$. The first three give one
value each of $z^{19}-x^4$ modulo 31, namely 4, 10 and 9. The last row has
$z=231$ and $|x|=168716246334+2i$ for $i=0,1,2$, giving 2, 24 and 18.
None belongs to the set of fifth powers modulo 31, $\{0,1,5,6,25,26,30\}$.

## Additional tests

```sh
python -B test_bounds457.py
python -B test_cover.py
g++ -O2 -std=c++17 tests.cpp -o tests
./tests
```

- [test_bounds457.py](test_bounds457.py) runs [1,743 checks](records/test_bounds457.txt)
  on valuation triples and local coefficients.
- [test_cover.py](test_cover.py) checks roots, lifts, progression endpoints
  and local bounds. It independently verifies [all 282,418 entries](records/test_cover.txt)
  of the exponential table and ends with `PASS`.
- [tests.cpp](tests.cpp) tests the sieve against 5,000 direct enumerations
  and checks positive controls, boundary cases and the example above.
  Compare all [five lines of output](records/tests.txt).

## Mathematical inputs

Theorem 1.1 assumes the upper bounds in (a) and the height inequalities
with local correction terms and the initial data specified in (b).
The report uses [arXiv:2510.05448v2](https://arxiv.org/abs/2510.05448v2)
for the upper bounds and [hexagon:2612.11369v1](https://hexagonmath.org/2612.11369v1)
for the lower bounds. Only Corollary 1.2 uses the reduction of signatures
in Theorem 1.2(2) of the upper-bound paper.

For $(4,5,7)$, Section 4 uses Proposition 2.6 and equation (7) of Corollary 2.7
of the upper-bound paper. Its Corollary 4.3 requires $p\ge 11$.
The finite search underlying the lower bound for $(4,5,7)$ is part of the
lower-bound paper.

For Appendix A, [local_terms.py](local_terms.py) reads [weights.json](weights.json),
a copy of `data/4.3_quartic_quintic.json` from the
[upper-bound repository](https://github.com/zpzhou-research/iut-diophantine-2).
