# Query-driven `B=2` to `B=3` scaling control

## Result

The three-point query-driven control improves setup-template compression but
does not approach the required per-query work. At `B=3`, setup shift templates
fit the `B²=9` budget at every tested degree, while output RREF templates exceed
it after degree 4 and query work exceeds `B=3` in every slice.

| B | Degree | Target rank | Setup template words | RREF template words | Peak numeric words | Shift-shared query operations |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 1 | 3 | 8 | 9 | 29 |
| 2 | 5 | 10 | 3 | 19 | 90 | 129 |
| 2 | 6 | 55 | 38 | 103 | 505 | 1,044 |
| 3 | 4 | 1 | 0 | 9 | 9 | 24 |
| 3 | 5 | 10 | 4 | 18 | 90 | 122 |
| 3 | 6 | 55 | 4 | 30 | 498 | 593 |

Same-degree comparison favors `B=3` because its cubic leaf equations generate
fewer Macaulay multiples than the quadratic `B=2` equations. It is not a
matched solving-depth comparison. Matching the excess degree `D-B` is more
informative:

| `D-B` | B=2 cell | B=3 cell | Work ratio | B ratio | RREF storage ratio | `B²` ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | D=4: 29 ops, 8 words | D=5: 122 ops, 18 words | 4.21× | 1.5× | 2.25× | 2.25× |
| 3 | D=5: 129 ops, 19 words | D=6: 593 ops, 30 words | 4.60× | 1.5× | 1.58× | 2.25× |

Output-template storage is compatible with quadratic growth in these two cells,
although its constant exceeds the allowed budget. Query work grows much faster
than the permitted linear factor-base budget. This rejects the tested recurrence
as an instantiation of the solver contract; it is not an asymptotic proof.

## Matched fixtures

Both controls use the ordinary curve
`y²=x³+33x+77` over `F_127`, the same six-summand affine chain, and exhaustive
nonzero target specialization. The factor bases are the deterministic planted
fixtures already used by the repository:

- `B=2`: x-coordinates `{18,72}`;
- `B=3`: x-coordinates `{43,71,74}`.

The planted generator is size-dependent, so these bases are not nested. This is
a controlled size comparison on one curve, not a nested-factor-base experiment.

The leaf constraints are constructed exactly as
`prod_(c in factor base) (x-c)`. Unit tests verify the cubic polynomial vanishes
at all three fixture codes and the generated Macaulay row counts match the
combinatorics.

## B=3 details

| Degree | Constant rows / rank | Reachable pivots / elements | Setup shift templates / words | Shared evaluation | Shift-shared reduction | Numeric RREF max | Total max |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 64 / 64 | 0 / 0 | 0 / 0 | 14 | 0 | 10 | 24 |
| 5 | 370 / 370 | 1 / 4 | 1 / 4 | 14 | 8 | 100 | 122 |
| 6 | 1,540 / 1,540 | 10 / 40 | 1 / 4 | 14 | 8 | 571 | 593 |

The setup recurrence is excellent: at degrees 5 and 6 every reachable pivot is
a shift of one four-coefficient cubic row. The dominant cost is elimination
among 10 or 55 target rows, which is not removed by coefficient or shift reuse.

## Reproduction

```sh
cd research/prime-field-r13_20261203

for B in 2 3; do
  for degree in 4 5 6; do
    PRIME_SYMBOLIC_QUERY_ONLY=1 \
    PRIME_SYMBOLIC_FACTOR_BASE_SIZE="$B" \
    PRIME_SYMBOLIC_MACAULAY_DEGREE="$degree" \
      cargo run --locked --bin prime-symbolic-pivot-probe \
      > "query-B${B}-d${degree}.json"
  done
done

cargo test --locked --all-targets
cargo clippy --locked --all-targets -- -D warnings
rustfmt --edition 2021 --check src/bin/*.rs
```

The compact counters are frozen in
[`QUERY_SCALING_SUMMARY.json`](QUERY_SCALING_SUMMARY.json).

## Claim boundary

Only two small factor-base sizes, one curve, and bounded Macaulay slices are
measured. The bases are not nested, and the query-only path does not execute
later F4 critical pairs or point reconstruction. Consequently the observed
ratios neither prove an exponent nor exclude a different structural recurrence.

The next mathematical obligation is stronger than another toy degree: derive a
recurrence for elimination among the target-row shift family whose work is
`O(B^(1+o(1)))`. The measured numeric RREF does not have that property.
