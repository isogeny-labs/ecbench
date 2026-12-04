# Six-summand target-image degree gate

Run date: 2026-12-04. This is an exact finite-field enumeration and a gate for
one representation strategy, not an asymptotic lower bound against all
parametric solvers.

For a factor base with `B` stored points, the signed domain has at most `2B`
points. Six summands have

```text
binomial(2B + 5, 6) = Theta(B^6)
```

unordered signed multisets. The driver enumerates their group sums, discards
infinity, and counts distinct affine target x-coordinates. The monic dense
polynomial whose roots are exactly that image has this count as its degree and
one more stored coefficient.

The fixed ordinary curve is over `F_8388593` with prime subgroup order
`8,389,819`. Every factor-base size uses the same curve and the first `B`
deterministically generated base points.

| B | signed multisets | target-image degree | B² budget | degree / B² |
|---:|---:|---:|---:|---:|
| 2 | 84 | 24 | 4 | 6.00 |
| 3 | 462 | 115 | 9 | 12.78 |
| 4 | 1,716 | 416 | 16 | 26.00 |
| 5 | 5,005 | 1,235 | 25 | 49.40 |
| 6 | 12,376 | 3,160 | 36 | 87.78 |
| 7 | 27,132 | 7,203 | 49 | 147.00 |
| 8 | 54,264 | 14,976 | 64 | 234.00 |
| 9 | 100,947 | 28,857 | 81 | 356.26 |
| 10 | 177,100 | 52,243 | 100 | 522.43 |
| 11 | 296,010 | 90,143 | 121 | 744.98 |
| 12 | 475,020 | 148,222 | 144 | 1,029.32 |

The least-squares slope of `log(degree)` against `log(B)` is `4.963` over this
finite range. Additive collisions and the structured deterministic factor base
make this smaller than the combinatorial exponent six; they do not rescue the
dense representation. All eleven exact degrees exceed `B²`, increasingly so.

At the required `B=r^(1/6)` scale, the usual generic occupancy model gives
`Theta(B^6)=Theta(r)` distinct target values until the field is saturated.
Writing the dense target-image polynomial would therefore require
`Theta(r)` setup and storage, exponent `1` rather than `1/3`.

This rejects only an explicit dense univariate target eliminant. A compressed
factorization, arithmetic circuit, decision diagram, or query-driven symbolic
elimination could avoid writing all coefficients. Such a proposal must still
prove that its representation uses at most `B²` setup/storage and that all `B`
mandatory relation queries use at most `B²` total specialization and fallback
work.
