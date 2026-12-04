# Exhaustive target-parameter F4 branch census

Run date: 2026-12-04. This is an exhaustive toy-field schedule census, not an
asymptotic branch-count theorem.

The Rust driver reconstructs the six-summand affine-chain system independently
and checks exact equality, after native normalization, with the pinned solver's
public polynomial artifact. It then substitutes every `t in F_127` for the
target x-coordinate and records the root degree-bounded F4 useful-row trace with
identical degree and pair limits.

All 127 runs reached degree 6, avoided the deadline, and left zero critical
pairs above the degree bound. Thus the class differences below are not timeout
or degree-truncation artifacts.

| quantity | result |
|---|---:|
| target parameters | 127 |
| distinct useful-row schedules | 89 |
| singleton schedules | 80 |
| largest schedule class | 29 |
| largest-class coverage | 22.8% |
| `B²` numeric schedule budget at `B=2` | 4 |
| solving degree 2 / 3 / 4 / 5 | 2 / 16 / 107 / 2 targets |
| Fp multiplication min / median / max | 4,222,062 / 46,959,774 / 68,689,423 |

The class-size histogram is 80 classes of size one, seven of size two, one of
size four, and one of size 29. A literal library of coefficient-free numeric
useful-row schedules therefore needs 89 entries on this field, over 22 times the
`B²=4` setup/storage allowance. No single generic numeric schedule covers even a
quarter of the parameter line.

This closes a numeric schedule-library interpretation of target-parametric
reuse. It does not close symbolic elimination: one symbolic schedule can carry
coefficient functions and pivot-denominator conditions instead of enumerating
all numeric traces. That successor must prove the number and degree of its
branch polynomials, coefficient-circuit storage, specialization work, and
ordinary-F4 fallback all fit the `B²` total and `B` amortized-query budgets.
