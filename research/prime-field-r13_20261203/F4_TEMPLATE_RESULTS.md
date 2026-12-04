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

This rejects naive replay of one specialized F4 trace. It does not rule out a
symbolic comprehensive Gröbner basis over a target parameter. Such a
construction must retain the observed specialization branches and prove its
setup, storage, and total specialization cost remain within `r^(1/3+o(1))`.
