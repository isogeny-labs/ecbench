# Prime F4 target-template probe

Run date: 2026-12-03. This is a structural toy experiment, not an asymptotic
claim.

One curve and two-point factor base are fixed. Seven positive targets contain
`k` copies of the second point and `6-k` copies of the first. The private witness
is removed before each native F4 call. The parser discards coefficients and
branch values while retaining active variables, leading monomials, useful-row
schedules, F4 degrees, matrix shapes, and basis sizes.

| copies of point 2 | Fp multiplies | solving degree | max rows | max columns | final basis |
|---:|---:|---:|---:|---:|---:|
| 0 | 47,276,316 | 2 | 1,404 | 1,592 | 10 |
| 1 | 47,635,170 | 3 | 1,404 | 1,592 | 20 |
| 2 | 47,872,835 | 3 | 1,404 | 1,592 | 33 |
| 3 | 48,694,844 | 3 | 1,526 | 1,592 | 28 |
| 4 | 48,133,547 | 3 | 1,404 | 1,592 | 33 |
| 5 | 47,277,380 | 3 | 1,404 | 1,592 | 20 |
| 6 | 46,886,179 | 2 | 1,404 | 1,592 | 10 |

All targets were independently lifted and verified. Their outer event sequence
was identical: 11 systems, 10 native results, 10 branches, one candidate, and
one group lift. Nevertheless, all seven coefficient-free full traces and all
seven root traces were distinct.

## Direct cross-target remake

The 2026-12-04 follow-up invokes the pinned native F4 remake primitive directly:
record the useful-row trace on each target, replay every source trace against
every target system, and reject a prefix as soon as its expected leading
monomials diverge. Self-replays are the positive controls.

| factor-base points | weak compositions | distinct affine target-x systems | compatible self prefixes | compatible off-diagonal prefixes | exact prefix cover |
|---:|---:|---:|---:|---:|---:|
| 2 | 7 | 7 | 7 | 6 | 4 |
| 3 | 28 | 21 | 21 | 0 | 21 |

“Compatible” does not mean trace-only. The remake consumes the recorded useful
rows and then runs ordinary F4 on pending pairs. Every compatible two-point
replay needed another 5 or 6 F4 steps (70 total); every compatible three-point
self-replay needed another 18 to 35 steps (median 30, 586 total). Thus zero
replays in either family completed from the recorded trace alone.

For the three-point family, all 420 off-diagonal prefixes mismatched and the
minimum exact cover was one useful-row prefix per observed target. The full
matrix took substantial native elimination work: rejected replays had median
`6,965,232,983` counted Fp multiplications. This counter is descriptive, not a
speedup ratio: 20 of the 21 fresh three-point solver calls reached their native
wall deadline, whereas the isolated remake calls were allowed to finish their
fallback work.

Reproduce the expanded family with:

```sh
PRIME_F4_FACTOR_BASE_SIZE=3 \
  cargo run --locked --release --bin prime-f4-template-bench
```

This rejects a literal specialized-trace library and, on the three-point sample,
a small library of reusable useful-row prefixes. It does not rule out a symbolic
comprehensive Gröbner basis over a target parameter. Such a construction must
retain the observed specialization branches and prove that template count,
setup, storage, specialization, fallback, and total replay work fit
`r^(1/3+o(1))`.
