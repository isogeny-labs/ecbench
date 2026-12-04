# Ordinary prime-field ECDLP `r^(1/3)` audit

This directory preserves the Rust-only negative-result audit for a classical,
single-target ECDLP in a prime-order subgroup of an ordinary elliptic curve over
a prime field. The acceptance rule charges preprocessing, relation collection,
sparse linear algebra, descent, and memory. Supersingular transfers,
extension-field descent, multi-target amortization, weak curves, free
point-decomposition oracles, and bounded toy solving-degree observations do not
qualify.

No admissible `r^(1/3+o(1))` algorithm was found. The executable gate identifies
the missing obligation: a proved coordinate-specific six-summand decomposition
solver with at most `r^(1/3+o(1))` setup and memory and
`r^(1/6+o(1))` amortized work per mandatory relation query.

## Programs

```sh
# Machine-readable exponent and candidate gate.
cargo run --locked --release --bin prime-third-gate

# Matched planted positive controls using the pinned Isogeny Labs crypto code.
cargo run --locked --release --bin prime-six-summand-bench

# Target-specialization stability of affine-chain F4 traces.
cargo run --locked --release --bin prime-f4-template-bench

# Expanded 28-composition, three-point cross-replay family.
PRIME_F4_FACTOR_BASE_SIZE=3 \
  cargo run --locked --release --bin prime-f4-template-bench

# Exact dense target-image eliminant degree gate.
cargo run --locked --release --bin prime-target-image-gate

# Exhaustive toy-field target-parameter F4 schedule census.
cargo run --locked --release --bin prime-target-branch-census

# Exact target-symbolic Macaulay pivots (degree 5 by default; accepts 4..=6).
PRIME_SYMBOLIC_MACAULAY_DEGREE=6 \
  cargo run --locked --release --bin prime-symbolic-pivot-probe

# Query-only three-point scaling control.
PRIME_SYMBOLIC_QUERY_ONLY=1 \
PRIME_SYMBOLIC_FACTOR_BASE_SIZE=3 \
PRIME_SYMBOLIC_MACAULAY_DEGREE=6 \
  cargo run --locked --bin prime-symbolic-pivot-probe
```

The programs remove private witnesses before every solver call and independently
replay reported curve decompositions. The planted runs are correctness and
implementation discriminators only; they are not asymptotic evidence.

See [AUDIT.md](AUDIT.md), [SIX_SUMMAND_RESULTS.md](SIX_SUMMAND_RESULTS.md), and
[F4_TEMPLATE_RESULTS.md](F4_TEMPLATE_RESULTS.md) for the derivations, frozen
counters, limitations, and conclusions. The compact cross-replay counters are
also available as
[F4_CROSS_REPLAY_SUMMARY.json](F4_CROSS_REPLAY_SUMMARY.json).
The target-image derivation and counters are in
[TARGET_IMAGE_RESULTS.md](TARGET_IMAGE_RESULTS.md) and
[TARGET_IMAGE_SUMMARY.json](TARGET_IMAGE_SUMMARY.json).
The exhaustive parameter-line census is in
[TARGET_BRANCH_RESULTS.md](TARGET_BRANCH_RESULTS.md) and
[TARGET_BRANCH_SUMMARY.json](TARGET_BRANCH_SUMMARY.json).
The exact target-symbolic pivot measurements are in
[SYMBOLIC_PIVOT_RESULTS.md](SYMBOLIC_PIVOT_RESULTS.md) and
[SYMBOLIC_PIVOT_SUMMARY.json](SYMBOLIC_PIVOT_SUMMARY.json).
The coefficient-circuit and stable-pivot follow-up is in
[SYMBOLIC_CIRCUIT_RESULTS.md](SYMBOLIC_CIRCUIT_RESULTS.md) and
[SYMBOLIC_CIRCUIT_SUMMARY.json](SYMBOLIC_CIRCUIT_SUMMARY.json).
The generic-chart determinant and exceptional-target gate is in
[GENERIC_CHART_RESULTS.md](GENERIC_CHART_RESULTS.md) and
[GENERIC_CHART_SUMMARY.json](GENERIC_CHART_SUMMARY.json).
The query-driven reduction and shift-template benchmark is in
[QUERY_DRIVEN_RESULTS.md](QUERY_DRIVEN_RESULTS.md) and
[QUERY_DRIVEN_SUMMARY.json](QUERY_DRIVEN_SUMMARY.json).
The matched two-point/three-point scaling control is in
[QUERY_SCALING_RESULTS.md](QUERY_SCALING_RESULTS.md) and
[QUERY_SCALING_SUMMARY.json](QUERY_SCALING_SUMMARY.json).
The exact target-row interaction trace and normalization-cache control is in
[TARGET_ROW_TRACE_RESULTS.md](TARGET_ROW_TRACE_RESULTS.md) and
[TARGET_ROW_TRACE_SUMMARY.json](TARGET_ROW_TRACE_SUMMARY.json).
The structured-query follow-up covering interaction caches, module displacement,
Schur updates, scalar Krylov recurrences, and provenance tags is in
[STRUCTURED_QUERY_RESULTS.md](STRUCTURED_QUERY_RESULTS.md) and
[STRUCTURED_QUERY_SUMMARY.json](STRUCTURED_QUERY_SUMMARY.json).

## Checks

```sh
cargo test --locked --all-targets
cargo clippy --locked --all-targets -- -D warnings
rustfmt --edition 2021 --check src/bin/*.rs
```

Direct `rustfmt` is intentional: the pinned crypto checkout contains a missing
optional research-workspace member, so `cargo fmt --all` cannot finish loading
that dependency's workspace metadata.
