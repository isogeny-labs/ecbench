# Structured target-query solver sweep

## Result

Five proposed successors to the target-row normalization cache were tested on
the exhaustive nonzero-target controls. None satisfies the absolute `B` work
and `B^2` storage gates. Two bounded structures remain worth explaining:

- exact interaction caching reuses 8 of 20 eliminations in the `B=2,D=6`
  cell, reducing maximum query work from 597 to 469 field operations;
- the valid multivariate module displacement at `B=3,D=5->6` has rank 9 but
  consists of shifts of one four-element template.

Neither observation is an asymptotic recurrence or a complete point-
decomposition algorithm.

## Exact interaction templates

An interaction key stores the destination and pivot coefficient templates,
their shifts relative to a componentwise-minimum anchor, and the elimination
factor. A cache hit reconstructs the exact shifted output. The implementation
runs ordinary RREF, normalization-cached RREF, and fully cached RREF for every
target and asserts that all three outputs agree.

| B | D | Maximum events | Maximum hits | Distinct templates | Cache field elements | Monomial words | Before | After |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 0 | 0 | 0 | 0 | 0 | 29 | 29 |
| 2 | 5 | 1 | 0 | 1 | 28 | 290 | 57 | 57 |
| 2 | 6 | 20 | 8 | 12 | 447 | 4,590 | 597 | 469 |
| 3 | 4 | 0 | 0 | 0 | 0 | 0 | 24 | 24 |
| 3 | 5 | 0 | 0 | 0 | 0 | 0 | 42 | 42 |
| 3 | 6 | 1 | 0 | 1 | 31 | 320 | 73 | 73 |

Five cells have no possible within-query reuse. The only positive cell saves
128 operations but uses far more than its `B^2=4` memory budget. Cross-target
numeric caching is not counted as an algorithm because it enumerates the target
field; it would require a separate compact symbolic recurrence.

## Low-rank and Schur updates

Let `M(t)` contain the target rows after reduction by the constant RREF and
before target-row RREF. Although `M(t)=M0+tM1+t^2M2`, every nonreference update
`M(t)-M(1)` has full row rank in all six cells.

| B | D | Row dimension N | Full update rank | Rank on the t=1 pivot chart |
|---:|---:|---:|---:|---:|
| 2 | 4 | 1 | 1 for all 125 targets | 1 |
| 2 | 5 | 10 | 10 for all 125 targets | 10 |
| 2 | 6 | 55 | 55 for all 125 targets | 55 for 124; one rank 50 |
| 3 | 4 | 1 | 1 for all 125 targets | 0 |
| 3 | 5 | 10 | 10 for all 125 targets | 1 |
| 3 | 6 | 55 | 55 for all 125 targets | 10 |

This rejects generic full-row-space Woodbury reuse. The `B=3` chart ranks
`0,1,10` reproduce the preceding degree's row counts and are a bounded pattern,
but at degree 6 an explicit rank-10 factorization already needs at least
`2*55*10=1,100` field elements and `55*10=550` applications, versus budgets 9
and 3. Updating the chart inverse alone also does not reconstruct the off-chart
RREF, whose update remains full rank.

## Multivariate module displacement

A naive `rank(A-ZAZ^T)` test is invalid: rows are indexed by homogeneous
multiplier monomials in ten variables, not one ordered shift orbit. The probe
instead measures the cross-degree corrections

```text
Delta_i,k(mu) = NF_{D+1}(x_i mu f_t) - x_i NF_D(mu f_t).
```

It checks the raw shift identity coefficient-for-coefficient and verifies that
every correction reduces to zero in the next constant quotient.

| B | Degrees | Paths | Joint rank | Nonzero paths | Shift templates | Template words | RREF ops |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4->5 | 10 | 0 | 0 | 0 | 0 | 0 |
| 2 | 5->6 | 100 | 5 | 5 | 5 | 40 | 45 |
| 3 | 4->5 | 10 | 1 | 1 | 1 | 4 | 5 |
| 3 | 5->6 | 100 | 9 | 9 | 1 | 4 | 45 |

The `B=3,D=5->6` corrections occur only in one variable family and are shifts
of one four-element row, despite joint rank 9. Template storage fits `B^2`, but
rank and measured work exceed `B`. A successor needs a proof that these shifted
corrections can be applied or precomputed within the full setup/query budgets.

## Shared scalar Krylov recurrences

For the fixed nonzero-target pivot chart, the probe computes
`u^T C(t)^k v`, derives a Berlekamp-Massey recurrence from the first `2N`
terms, and validates it on a held-out `N` terms.

| B | D | Maximum scalar degree | Distinct recurrences | Maximum sequence operations |
|---:|---:|---:|---:|---:|
| 2 | 4 | 1 | 126 | 10 |
| 2 | 5 | 2 | 126 | 1,238 |
| 2 | 6 | 4 | 126 | 42,750 |
| 3 | 4 | 1 | 1 | 10 |
| 3 | 5 | 2 | 126 | 1,180 |
| 3 | 6 | 3 | 126 | 36,518 |

The scalar degrees are small, but the recurrences are target-specific and even
generating the diagnostic sequences is far over budget. A scalar recurrence
does not reconstruct the full RREF; no shared-Krylov solver is claimed.

## Provenance-directed normalization

Initial residual rows admit exact symbolic tags: reduce over `F_127[t]`, remove
their common monomial shift and polynomial content, and fix a scalar. For rows
changed by cross-elimination, syntactic lineage is unsafe because coefficient
cancellation changes supports; exact rational-function equality or numeric
verification is still required.

Eliminating numeric cache keys gives the optimistic lower-bound storage:

```text
B=2: 8, 19, 103 field elements
B=3: 9, 18, 30 field elements
```

This is only a factor-two reduction from storing keys and values and still
misses `B^2` except for equality at `B=3,D=4`. Key construction was excluded
from the field-operation accounting already, so provenance tags do not reduce
the operation totals. This route is classified as constant-factor only unless
it also yields a smaller formula for the normalized outputs.

## Reproduction

```sh
cd research/prime-field-r13_20261203

for B in 2 3; do
  for degree in 4 5 6; do
    PRIME_SYMBOLIC_QUERY_ONLY=1 \
    PRIME_SYMBOLIC_FACTOR_BASE_SIZE="$B" \
    PRIME_SYMBOLIC_MACAULAY_DEGREE="$degree" \
      cargo run --locked --bin prime-symbolic-pivot-probe \
      > "structured-B${B}-D${degree}.json"
  done
  for degree in 4 5; do
    PRIME_STRUCTURED_DISPLACEMENT_ONLY=1 \
    PRIME_SYMBOLIC_FACTOR_BASE_SIZE="$B" \
    PRIME_SYMBOLIC_MACAULAY_DEGREE="$degree" \
      cargo run --locked --bin prime-symbolic-pivot-probe \
      > "displacement-B${B}-D${degree}.json"
  done
done

cargo test --locked --all-targets
cargo clippy --locked --all-targets -- -D warnings
rustfmt --edition 2021 --check src/bin/*.rs
```

Compact counters are frozen in
[`STRUCTURED_QUERY_SUMMARY.json`](STRUCTURED_QUERY_SUMMARY.json).

## Conclusion and next obligation

Generic low-rank updates and scalar Krylov reuse are rejected by the bounded
fully charged controls. Exact interaction caching and provenance tags are
constant-factor improvements with excessive memory. The strongest surviving
structural question is whether the one-template `B=3` module displacement has
a general correction-generator recurrence whose preprocessing and storage are
`O(B^2)` and whose complete query application is `O(B)`.
