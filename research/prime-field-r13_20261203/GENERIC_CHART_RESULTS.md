# Generic-chart determinant and exceptional-target gate

## Result

The dominant target-symbolic pivot chart has an exceptionally simple branch
locus in every tested Macaulay slice:

| Degree | Chart rank | Exact determinant | Field roots | Factored storage |
|---:|---:|---:|---:|---:|
| 4 | 1 | `t` | `{0}` | 2 words |
| 5 | 10 | `t^10` | `{0}` | 2 words |
| 6 | 55 | `123 t^60` | `{0}` | 2 words |

The chart therefore covers all 126 nonzero targets in `F_127`. Exceptional
handling needs one zero comparison, not a stable-minor search or a stored
fallback schedule. If target coordinates are sampled uniformly, rejecting zero
and resampling costs an expected `127/126` trials in this toy field.

This is a genuine bounded optimization: the two-word factored branch test fits
the toy `B²=4` setup-and-storage budget. It does not make the full decomposition
solver admissible. The degree-6 coefficient circuit still uses 769 charged
words, and the monomial determinant pattern has no asymptotic proof.

## Method

The Rust probe chooses the numeric RREF pivot columns at `t=1`, constructs the
corresponding square matrix over `F_127[t]`, and computes its formal determinant
with fraction-free Bareiss elimination. Polynomial division is exact; no
evaluation oracle or interpolation is used.

As an independent control, the formal determinant is evaluated at every
`t in F_127` and compared with ordinary numeric Gaussian elimination on the
specialized matrix. All 381 comparisons agree.

| Degree | Polynomial products | Exact divisions | Row swaps | Maximum intermediate degree |
|---:|---:|---:|---:|---:|
| 4 | 0 | 0 | 0 | 0 |
| 5 | 570 | 204 | 0 | 18 |
| 6 | 107,910 | 51,039 | 0 | 117 |

The dense determinant computation is a validation control, not the proposed
online algorithm. Once factored, each branch polynomial is represented by its
nonzero scalar and target exponent, and deciding chart applicability is simply
`t != 0`. Computing `t^60` online is unnecessary.

## Interpretation

The previous stable-square-basis search asked for one minor nonzero at every
field target. This determinant shows that requirement was stronger than needed:
the dominant chart fails only at a target that can be rejected at negligible
toy cost. There is no need to store the 95-column degree-6 universal pool when
relation targets may be resampled.

For an asymptotic algorithm this conclusion needs two missing proofs:

1. the generic-chart determinant must retain a succinct factorization with a
   negligible exceptional set as the factor base and solving degree grow;
2. the chart coefficients themselves must be generated or evaluated within
   `B²` setup/storage and `B` amortized work per relation query.

The experiment establishes neither. In particular, determinant degrees
`1,10,60` grow faster than the tested chart ranks `1,10,55` at the final slice,
and three bounded points do not define an asymptotic law.

## Reproduction

```sh
cd research/prime-field-r13_20261203

for degree in 4 5 6; do
  PRIME_SYMBOLIC_MACAULAY_DEGREE="$degree" \
    cargo run --locked --release --bin prime-symbolic-pivot-probe \
    > "generic-chart-d${degree}.json"
done

cargo test --locked --all-targets
cargo clippy --locked --all-targets -- -D warnings
rustfmt --edition 2021 --check src/bin/*.rs
```

The compact frozen counters are in
[`GENERIC_CHART_SUMMARY.json`](GENERIC_CHART_SUMMARY.json).

## Next optimization

Branch selection is no longer the dominant bounded cost. The next experiment
must evaluate the generic chart without materializing all coefficient rows:
compare query-driven reduction by the precomputed target-independent basis
against the 769-word value-DAG baseline, charging field operations and memory
per target. A successful path must also expose a structural recurrence that can
plausibly scale below the `B²` setup/storage gate.
