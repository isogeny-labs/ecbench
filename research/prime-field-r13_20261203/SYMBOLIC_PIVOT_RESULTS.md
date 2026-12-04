# Target-symbolic Macaulay pivot probe

## Result

Keeping the relation target as an exact indeterminate is substantially more
compact than a library of fully specialized F4 schedules on this toy system,
but the explicit symbolic rows do not fit the required shared-elimination
budget. Across degree-4, degree-5, and degree-6 Macaulay slices, the largest
coefficient degree in the target is only 2, 3, and 4. Explicit pivot storage,
however, grows from 19 to 207 to 1,313 base-field coefficients, versus the toy
`B²=4` setup-and-storage budget.

No specialization rank drop occurs for any of the 127 target values. All pivot
and removed-content polynomials have only `t=0` as a root, but the specialized
residual rank at `t=0` equals the generic rank. The apparent branch is therefore
an artifact of this pivot path, not an intrinsic rank branch.

This identifies the next concrete optimization: store and evaluate shared
symbolic coefficient circuits, and select pivots so removable factors do not
create fallback branches. The measurements do not establish an asymptotic
compression theorem or an admissible `r^(1/3+o(1))` ECDLP algorithm.

## Exact experiment

The Rust probe reconstructs the public six-summand affine `S_3` chain over
`F_127` with curve coefficients `a=33`, `b=77` and the two-element factor-base
x-set `{18,72}`. Its ten variables comprise six leaf x-coordinates and four
chain auxiliaries. Exactly one of the eleven equations depends on the target
parameter `t`.

For each requested Macaulay degree, the probe:

1. generates all exact-degree multiples of the eleven equations;
2. computes an exact row-reduced basis of the target-independent rows;
3. reduces all target-dependent rows by that basis;
4. performs fraction-free elimination over `F_127[t]`, removing polynomial
   row content while recording every removed factor;
5. specializes the reduced input rows independently at every `t in F_127` and
   recomputes their numeric rank.

`columns_materialized` counts the union of monomials actually present in the
generated rows; it is not the number of every possible monomial through the
reported degree.

| Macaulay degree | Materialized columns | Independent rows / rank | Dependent rows / generic rank | Max `deg_t` | Stored coefficients | Polynomial products | Actual rank drops |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 591 | 334 / 334 | 1 / 1 | 2 | 19 | 0 | 0 |
| 5 | 2,221 | 1,360 / 1,350 | 10 / 10 | 3 | 207 | 24 | 0 |
| 6 | 6,776 | 4,510 / 4,415 | 55 / 55 | 4 | 1,313 | 606 | 0 |

At degree 6, five row-content removals are recorded; each is a scalar multiple
of `t^3`. The 55 chosen pivot polynomials and all five content factors vanish
only at `t=0`. The direct specialization census proves that none corresponds to
an actual rank loss.

## Reproduction

```sh
cd research/prime-field-r13_20261203

for degree in 4 5 6; do
  PRIME_SYMBOLIC_MACAULAY_DEGREE="$degree" \
    cargo run --locked --release --bin prime-symbolic-pivot-probe \
    > "symbolic-pivot-d${degree}.json"
done

cargo test --locked --bin prime-symbolic-pivot-probe
cargo clippy --locked --bin prime-symbolic-pivot-probe -- -D warnings
rustfmt --edition 2021 --check src/bin/prime-symbolic-pivot-probe.rs
```

The executable output includes every chosen pivot polynomial, every removed
content factor, all candidate branch roots, and every observed rank drop. The
compact frozen counters are in
[`SYMBOLIC_PIVOT_SUMMARY.json`](SYMBOLIC_PIVOT_SUMMARY.json).

## Claim boundary

This is one bounded Macaulay slice at each of three degrees, not a complete
symbolic F4 computation. It does not measure or prove:

- an asymptotic bound on coefficient-circuit size or branch degree;
- the cost of later critical pairs and symbolic reductions;
- specialization, fallback, or exact curve-point reconstruction;
- relation collection, sparse linear algebra, descent, or total memory.

Consequently the probe neither validates nor refutes the missing asymptotic
point-decomposition algorithm. It narrows the next experiment to circuit-DAG
deduplication of symbolic coefficients, compared against this explicit-row
baseline and charged under the same `B²` setup-and-storage gate.
