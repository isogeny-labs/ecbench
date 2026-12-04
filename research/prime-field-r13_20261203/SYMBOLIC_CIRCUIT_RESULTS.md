# Symbolic coefficient-circuit and pivot-selection probe

## Result

Deduplicating equal target-coefficient polynomials gives a substantial
constant-factor reduction at the larger toy slices, but a directly evaluable
hash-consed Horner circuit does not meet the shared-elimination budget. Its
charged payload is 35, 194, and 769 words at Macaulay degrees 4, 5, and 6,
versus 19, 207, and 1,313 expanded field coefficients. The toy budget is
`B²=4` words.

No field-wide stable square pivot basis was found. Every slice has two numeric
RREF pivot signatures: one for 126 targets and one for the exceptional target.
For every exceptional/generic target pair, exact linear-matroid intersection
finds a full common basis in the union of those signatures. The deterministic
common basis returned for each of all 126 pairs still loses rank at one third
target. This is evidence against the tested pivot rule, not proof that no
stable minor exists.

The admissible `r^(1/3+o(1))` algorithm gate therefore remains closed.

## Coefficient representation

The probe hash-conses every distinct final coefficient polynomial, encodes it
by Horner evaluation, and hash-conses identical constants, additions, and
multiplications. It then evaluates every circuit root at all 127 field values
and checks it against the expanded polynomial.

The compact payload count charges:

- one word for every distinct field constant;
- two child references for every addition or multiplication;
- one root reference for every coefficient occurrence.

It excludes operation tags and row-monomial storage, so it is optimistic. The
`unique expanded` column is a value-deduplication lower baseline that still
requires occurrence-to-value references to reconstruct rows.

| Degree | Explicit coefficients | Occurrences | Distinct polynomials | Unique expanded | DAG nodes | Horner payload words |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 19 | 8 | 7 | 17 | 18 | 35 |
| 5 | 207 | 83 | 18 | 53 | 68 | 194 |
| 6 | 1,313 | 503 | 43 | 139 | 156 | 769 |

Degree 4 becomes larger under the circuit encoding. Degree 5 saves only 13
words. Degree 6 saves 544 words (41.4%), but remains 192 times the toy budget.
The compression is useful engineering evidence, not an exponent change.

## Pivot experiment

For each target value, the reduced symbolic rows are specialized and their
numeric RREF pivot signature is recorded. The probe then performs three tests:

1. test the observed square signatures at every field value;
2. find and greedily prune a universal full-rank column pool;
3. for every pair consisting of the exceptional target and one other target,
   run exact two-linear-matroid intersection on the signature union, then test
   the returned maximum common basis at all 127 targets.

| Degree | Rank | Residual columns | Signature-union columns | Universal pool | Pair rank tests | Stable square basis found |
|---:|---:|---:|---:|---:|---:|:---:|
| 4 | 1 | 8 | 2 | 2 | 503 | no |
| 5 | 10 | 76 | 19 | 19 | 20,560 | no |
| 6 | 55 | 390 | 100 | 95 | 519,530 | no |

The universal pools are inclusion-minimal under the deterministic removal
order, not proven minimum-cardinality pools at degrees 5 and 6. At degree 4,
exhaustive subset enumeration proves the two-column pool is minimum inside the
observed signature union.

For the common basis returned for the pair `(0,1)`, the only failing target is
`45`; its ranks are 0, 1, and 15 at degrees 4, 5, and 6. Other partner targets
were also tested, but the search returns one maximum common basis per pair and
does not enumerate every common basis. Consequently the null result is not a
stable-minor impossibility theorem.

## Reproduction

```sh
cd research/prime-field-r13_20261203

for degree in 4 5 6; do
  PRIME_SYMBOLIC_MACAULAY_DEGREE="$degree" \
    cargo run --locked --release --bin prime-symbolic-pivot-probe \
    > "symbolic-circuit-d${degree}.json"
done

cargo test --locked --all-targets
cargo clippy --locked --all-targets -- -D warnings
rustfmt --edition 2021 --check src/bin/*.rs
```

The degree-6 pair sweep performs 519,530 restricted exact rank tests and is the
slow control. The frozen compact counters are in
[`SYMBOLIC_CIRCUIT_SUMMARY.json`](SYMBOLIC_CIRCUIT_SUMMARY.json).

## Claim boundary and next experiment

This probe covers final coefficient values in three bounded Macaulay slices. It
does not capture recurrence sharing from the complete symbolic elimination,
prove an asymptotic circuit bound, enumerate every stable minor, or charge later
F4, fallback, relation collection, linear algebra, and descent.

The next discriminating representation is therefore not another generic DAG.
It must exploit a structural recurrence or query-driven elimination that can be
bounded by `B²` setup/storage and `B` amortized work per relation query. Without
such a theorem and matched scaling evidence, coefficient deduplication remains
a constant-factor optimization.
