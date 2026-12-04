# Query-driven generic-chart evaluation benchmark

## Result

Query-driven specialization exposes genuine structural reuse but still misses
the fully charged solver contract. Evaluating the distinct target coefficients
once costs 14 field operations at every tested Macaulay degree, instead of
naive rowwise costs 22, 220, and 1,210. Reachable constant pivots also repeat as
monomial shifts.

After charging the subsequent reductions and numeric elimination, however, the
maximum shift-shared query costs are 29, 129, and 1,044 field operations. The
toy contract permits `B=2` amortized operations per query. Compressed RREF
templates require 8, 19, and 103 field elements versus the `B²=4` setup and
storage budget.

No admissible `r^(1/3+o(1))` ECDLP algorithm is obtained.

## Method

For each degree, the Rust probe:

1. computes the exact target-independent Macaulay RREF over `F_127`;
2. identifies the constant pivots actually touched by target rows;
3. evaluates each distinct raw target-coefficient polynomial once;
4. specializes every nonzero target, reduces by the constant pivots, and runs
   numeric RREF;
5. checks that all 126 queries have the expected rank and pivot signature;
6. normalizes each row by its common monomial shift and deduplicates templates.

Operation accounting charges one unit per field addition, multiplication, or
inverse. It excludes monomial keys, allocations, comparisons, and control work,
so it is optimistic.

## Setup and storage

| Degree | Constant RREF elements | Reachable pivot elements | Reachable shift templates | Template coefficients | Query RREF templates | RREF template coefficients |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1,094 | 3 | 1 | 3 | 1 | 8 |
| 5 | 5,398 | 30 | 1 | 3 | 2 | 19 |
| 6 | 27,981 | 205 | 11 | 38 | 8 | 103 |

The degree-4 and degree-5 reachable constant pivots are all shifts of one
three-coefficient template, so storing the full RREF is clearly unnecessary.
Degree 6 introduces fill-in: two coefficient patterns and eleven
shift-normalized pivot templates remain. Even after deduplication their 38
coefficients exceed the toy budget, before storing shift rules or monomial
supports.

The reduced query rows themselves use 1, 1, and 6 shift templates with maximum
coefficient payloads 8, 8, and 58. Numeric RREF expands these to the tabled
1, 2, and 8 templates.

## Per-target work

| Degree | Naive evaluation | Shared evaluation | Ordinary constant reduction | Shift-shared reduction | Numeric RREF max | Shift-shared total max |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 22 | 14 | 6 | 6 | 9 | 29 |
| 5 | 220 | 14 | 60 | 6 | 109 | 129 |
| 6 | 1,210 | 14 | 410 | 116 | 914 | 1,044 |

The shift-shared reduction count sums one executed reduction for each distinct
normalized reduced-row template. The benchmark validates the equivalence by
executing every row; the smaller count is a modeled implementation cost, not a
separate shortcut implementation. Numeric RREF is still executed in full and
dominates degree 6.

Peak materialized numeric coefficients are 9, 90, and 505. Even replacing this
materialization by output-template storage leaves 8, 19, and 103 coefficients,
so the storage rejection does not depend on the uncompressed matrix.

## Reproduction

```sh
cd research/prime-field-r13_20261203

for degree in 4 5 6; do
  PRIME_SYMBOLIC_MACAULAY_DEGREE="$degree" \
    cargo run --locked --release --bin prime-symbolic-pivot-probe \
    > "query-driven-d${degree}.json"
done

cargo test --locked --all-targets
cargo clippy --locked --all-targets -- -D warnings
rustfmt --edition 2021 --check src/bin/*.rs
```

The frozen compact counters are in
[`QUERY_DRIVEN_SUMMARY.json`](QUERY_DRIVEN_SUMMARY.json).

## Claim boundary and next experiment

These are fixed-factor-base (`B=2`) degree slices. Growth from degree 4 to 6 is
not an asymptotic factor-base scaling experiment. The benchmark also stops at
one Macaulay slice rather than completing F4 and point reconstruction.

The next discriminating test is to generalize the same recurrence accounting
to `B=3`, where the allowed storage is nine words, and compare matched degrees.
If shift-template counts or RREF work grow faster than `B²` and `B`,
respectively, the structural query-driven lead closes. If they remain bounded,
the recurrence must then be implemented through the later F4 steps.
