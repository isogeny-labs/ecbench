# Six-summand prime-field positive controls

Reference run date: 2026-12-03. This is a bounded toy experiment, not evidence
for an asymptotic ECDLP improvement.

For each field size, the driver selects the first two curves whose prime
subgroup bit length is at most one below the requested field size. Selection is
independent of solver behavior. The factor-base size is `round(r^(1/6))`, at
least two. The private planted witness is removed before every solver call.

Matched solvers are native affine chained-`S3` F4, affine prefix root search,
exact signed enumeration, and generic BSGS as a square-root correctness control.
All use the same public curve, generator, target, and factor base per row.

The `work` column is native Fp multiplies for F4, aggregate field/group work for
`root`, complete candidates for enumeration, and search additions for BSGS.

| field bits | r | B | solver | result | work | termination |
|---:|---:|---:|---|---|---:|---|
| 7 | 67 | 2 | F4 | verified | 61,982,720 | positive stop |
| 7 | 67 | 2 | root | verified | 65,489 | found PDP |
| 7 | 67 | 2 | enumerate | verified | 343 | found PDP |
| 7 | 67 | 2 | BSGS | verified | 15 | scalar replayed |
| 7 | 37 | 2 | F4 | verified | 67,929,901 | positive stop |
| 7 | 37 | 2 | root | verified | 4,633 | found PDP |
| 7 | 37 | 2 | enumerate | verified | 32 | found PDP |
| 7 | 37 | 2 | BSGS | verified | 9 | scalar replayed |
| 9 | 487 | 3 | F4 | verified | 2,599,586,805 | positive stop |
| 9 | 487 | 3 | root | verified | 1,886 | found PDP |
| 9 | 487 | 3 | enumerate | verified | 9 | found PDP |
| 9 | 487 | 3 | BSGS | verified | 35 | scalar replayed |
| 9 | 131 | 2 | F4 | verified | 48,438,887 | positive stop |
| 9 | 131 | 2 | root | verified | 43,643 | found PDP |
| 9 | 131 | 2 | enumerate | verified | 171 | found PDP |
| 9 | 131 | 2 | BSGS | verified | 14 | scalar replayed |
| 11 | 659 | 3 | F4 | exhausted | 2,462,414,944 | native deadline |
| 11 | 659 | 3 | root | verified | 58,553 | found PDP |
| 11 | 659 | 3 | enumerate | verified | 261 | found PDP |
| 11 | 659 | 3 | BSGS | verified | 30 | scalar replayed |
| 11 | 1,997 | 4 | F4 | exhausted | 7,380,678,463 | trace cap |
| 11 | 1,997 | 4 | root | verified | 13,891 | found PDP |
| 11 | 1,997 | 4 | enumerate | verified | 83 | found PDP |
| 11 | 1,997 | 4 | BSGS | verified | 57 | scalar replayed |
| 13 | 8,161 | 4 | F4 | exhausted | 7,514,887,266 | trace cap |
| 13 | 8,161 | 4 | root | exhausted | 84,640 | work/trace cap |
| 13 | 8,161 | 4 | enumerate | verified | 43,895 | found PDP |
| 13 | 8,161 | 4 | BSGS | verified | 114 | scalar replayed |
| 13 | 2,713 | 4 | F4 | exhausted | 7,741,050,324 | trace cap |
| 13 | 2,713 | 4 | root | exhausted | 84,043 | work/trace cap |
| 13 | 2,713 | 4 | enumerate | verified | 5,559 | found PDP |
| 13 | 2,713 | 4 | BSGS | verified | 61 | scalar replayed |

Exact enumeration and BSGS verified every case. F4 verified four of eight
positive controls, all at 7 or 9 bits, and exhausted on every 11- and 13-bit
case. Prefix root verified six of eight and exhausted on both 13-bit cases.

A 2026-12-04 release revalidation under concurrent build load again verified
all eight enumeration and BSGS controls. F4 verified three cases and reached
its declared budget on five; the 9-bit, `r=487` case crossed the native wall
deadline instead of completing as in the reference run. Prefix root again
verified six and exhausted two. Consequently the exact F4 pass count near the
deadline is load-sensitive. The reproducible acceptance boundary is that the
controls verify and the candidate solvers either return independently checked
decompositions or report budget exhaustion without claiming nonexistence.

This is not the goal's final held-out-log benchmark: targets are planted
positive controls, BSGS is not Pollard rho, and no relation matrix or descent is
built. Those later phases were not run because the candidate PDP solver failed
the earlier gate.
