# Target-row normalization cache and elimination trace

## Result

Exact tracing separates numeric target-row RREF into normalization work and
cross-row interaction. A Rust cache now normalizes each distinct
shift-equivalent pre-pivot row once, reconstructs later shifted copies without
field arithmetic, and checks the resulting RREF against ordinary numeric RREF
for every nonzero target.

The optimization is substantial in the bounded controls. Maximum
shift-shared query work changes from `29/129/1,044` to `29/57/597` at `B=2`
and from `24/122/593` to `24/42/73` at `B=3`.

| B | Degree | Rank | Max eliminations | Zero-elimination targets | Normalization templates | Cached normalization ops | Interaction ops | Ordinary ops | Cached ops | Cache field elements |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 1 | 0 | 126 | 1 | 9 | 0 | 29 | 29 | 16 |
| 2 | 5 | 10 | 1 | 1 | 2 | 21 | 16 | 129 | 57 | 38 |
| 2 | 6 | 55 | 20 | 0 | 8 | 111 | 356 | 1,044 | 597 | 206 |
| 3 | 4 | 1 | 0 | 126 | 1 | 10 | 0 | 24 | 24 | 18 |
| 3 | 5 | 10 | 0 | 126 | 2 | 20 | 0 | 122 | 42 | 36 |
| 3 | 6 | 55 | 1 | 1 | 3 | 33 | 18 | 593 | 73 | 60 |

Every cell exhausts all 126 nonzero elements of `F_127`. All specializations
have the expected rank and one pivot signature. For every specialization the
implementation asserts:

```text
ordinary RREF = cached-normalization RREF
ordinary RREF operations = normalization operations + interaction operations
cached RREF operations = cached normalization operations + interaction operations
```

An interaction is one multiply and one add per coefficient touched by a row
elimination. A normalization cache miss costs one inversion plus one multiply
per row coefficient. Cache hits reconstruct monomial shifts with integer work,
which is excluded consistently with the earlier field-operation accounting.
The cache-storage column charges both the pre-normalized key and normalized
value in field elements; monomial keys and allocator overhead are not charged.

## Matched scaling control

Matching `D-B` gives the two available factor-base scaling comparisons:

| `D-B` | B=2 cell | B=3 cell | Cached-work ratio | B ratio |
|---:|---:|---:|---:|---:|
| 2 | D=4: 29 ops | D=5: 42 ops | 1.4483x | 1.5x |
| 3 | D=5: 57 ops | D=6: 73 ops | 1.2807x | 1.5x |

This revives the shift recurrence as a bounded lead: the two matched ratios are
compatible with linear growth in `B`. It does not establish such a recurrence.
There are only two non-nested factor bases, and no matched `B=3,D=7` cell for
the much denser `B=2,D=6` control.

The absolute gate still fails. Cached work is greater than `B` in every cell,
and the explicit cache uses more than `B^2` field elements in every cell.
Later F4 pairs, relation collection, sparse linear algebra, descent, and the
asymptotic setup and memory bounds are not covered.

## Reproduction

```sh
cd research/prime-field-r13_20261203

for B in 2 3; do
  for degree in 4 5 6; do
    PRIME_SYMBOLIC_QUERY_ONLY=1 \
    PRIME_SYMBOLIC_FACTOR_BASE_SIZE="$B" \
    PRIME_SYMBOLIC_MACAULAY_DEGREE="$degree" \
      cargo run --locked --bin prime-symbolic-pivot-probe \
      > "target-row-trace-B${B}-d${degree}.json"
  done
done

cargo test --locked --all-targets
cargo clippy --locked --all-targets -- -D warnings
rustfmt --edition 2021 --check src/bin/*.rs
```

The compact counters are frozen in
[`TARGET_ROW_TRACE_SUMMARY.json`](TARGET_ROW_TRACE_SUMMARY.json).

## Next discriminating experiment

Derive and test a recurrence for the actual interaction templates, not only
normalization. The next matched control is `B=3,D=7` if its Macaulay slice fits
the resource budget; otherwise add a streamed interaction-template census at
`B=2,D=6`. A qualifying result needs `O(B^(1+o(1)))` total work for all target
rows, `O(B^2)` setup and memory, and a proof extending beyond bounded slices.
