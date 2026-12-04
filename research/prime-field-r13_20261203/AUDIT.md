# Ordinary prime-field ECDLP: the `r^(1/3)` gate

Status: **no admissible algorithm found**. This audit does not prove a lower
bound against every coordinate-specific algebraic algorithm. It identifies the
missing algorithmic result that every examined route requires.

## Scope

The target is one discrete logarithm in a prime-order subgroup of an ordinary
elliptic curve over a prime field. The complete cost must be
`r^(1/3+o(1))`, including preprocessing, relation collection, linear algebra,
descent, and memory. Work amortized over many discrete-log targets, special weak
curves, extension-field descent, point-decomposition oracles, and toy
solving-degree observations are not accepted.

## Factor-base obstruction

Let `B=r^beta` be the factor-base size and let a relation contain `m`
summands. Under the usual uniformity model, a random point is decomposable with
probability

```text
p_rel = min(1, B^m/r) = r^(-max(0, 1-m beta)).
```

There are `Theta(B)` unknown logarithms and therefore `Theta(B)` useful
relations. Constant-row-weight sparse Wiedemann/Lanczos costs `Theta(B^2)`
field operations and `Theta(B)` memory.

If point decomposition is made free, balancing relation collection with sparse
linear algebra gives `beta=1/(m+1)` and exponent `2/(m+1)`, apparently reaching
`1/3` at `m=5`. This is not an algorithm: it omits the PDP.

For generic meet in the middle, store the larger half-list and enumerate the
smaller half for every relation target. At the optimal `beta=1/m` the phase
exponents are

```text
setup and memory:        ceil(m/2)/m
all B relation targets: (floor(m/2)+1)/m
sparse linear algebra:   2/m
one-target descent:      floor(m/2)/m
```

The total `(floor(m/2)+1)/m` is strictly greater than `1/2` for every finite
`m`. In the tempting `m=6`, `beta=1/6` cell, linear algebra is `r^(1/3)`, but
setup and memory are `r^(1/2)` and relation collection is `r^(2/3)`.

The generic-group lower bound rules out a solution that merely rearranges group
operations. It does not rule out a new coordinate-specific method.

## Six-summand solver contract

For `m=6`, `B=r^(1/6)`, a qualifying coordinate-specific solver must satisfy

```text
setup:                         at most r^(1/3+o(1))
each decomposition, amortized: at most r^(1/6+o(1))
all B relation queries:        at most r^(1/3+o(1))
one-target descent:            at most r^(1/3+o(1))
memory:                        at most r^(1/3+o(1))
```

The matched implementation encodes the problem as an affine chain of `S3`
equations and checks every candidate in the elliptic-curve group. Exact
enumeration and generic BSGS are positive controls. The first run rejects the
current F4 and prefix-root implementations as candidates; see
[SIX_SUMMAND_RESULTS.md](SIX_SUMMAND_RESULTS.md).

## Shared-elimination gate

At `B=r^(1/6)`, storing every pair sum fits at `B^2=r^(1/3)`. The remaining
problem is three-sum on the pair set:

```text
pair-set three-sum, all targets: B^5 = r^(5/6)
generic 3+3, setup/memory:       B^3 = r^(1/2)
generic 3+3, all targets:        B^4 = r^(2/3)
generic 4+2, setup/memory:       B^4 = r^(2/3)
```

Pair-table reuse alone therefore fails. After at most `B^2` setup and memory,
all `B` queries must take only `B^2` additional work, or `B` amortized work per
query. This requires coordinate-specific compression of target dependence.

An explicit dense target-image eliminant also fails this gate. Six signed
summands have `binomial(2B+5,6)=Theta(B^6)` unordered multisets. Under the usual
generic occupancy model their affine target x-image has `Theta(B^6)=Theta(r)`
values at `B=r^(1/6)`, so its dense vanishing polynomial needs `Theta(r)`
coefficients. Exact 23-bit toy enumeration from `B=2` through `B=12` measured
degrees 24 through 148,222 against `B^2` budgets 4 through 144; see
[TARGET_IMAGE_RESULTS.md](TARGET_IMAGE_RESULTS.md). This rejects the dense
polynomial representation, not compressed or query-driven symbolic
elimination.

Recent 3SUM-indexing improvements do not instantiate this contract: their
improved tradeoff applies in a superlinear-space range, whereas the pair-set
memory budget here is linear in the pair-set size.

## Target-template probe

Seven six-summand targets were solved on one fixed curve and factor base. All
followed the same outer event-kind sequence, but every coefficient-free F4
trace differed. Root basis size ranged from 10 to 33; solving degree changed;
one specialization changed the largest matrix. A specialized target trace
cannot simply be replayed across relation targets. See
[F4_TEMPLATE_RESULTS.md](F4_TEMPLATE_RESULTS.md).

Direct native remake tests sharpen this result. With two factor-base points,
six off-diagonal useful-row prefixes remained compatible and four prefixes
covered the seven-target sample, but every replay still required ordinary F4
fallback steps. With three factor-base points, 28 weak compositions produced 21
distinct affine target-x systems: all 21 self-prefix controls passed, all 420
off-diagonal prefixes mismatched, and the exact cover required 21 prefixes.
Zero replay in either family completed from its recorded trace alone.

An exhaustive parameter-line census independently reconstructed the public
two-point system and ran root F4 for every `t in F_127`. All 127 runs reached
degree 6 without timeout or pairs above the bound, yet produced 89 useful-row
schedules: 80 singleton classes and no class covering more than 29 parameters.
This rejects a literal numeric schedule library under the toy `B²=4` budget;
see [TARGET_BRANCH_RESULTS.md](TARGET_BRANCH_RESULTS.md).

An exact symbolic follow-up keeps the last target coordinate as `t` and first
reduces degree-4 through degree-6 Macaulay slices by all target-independent
rows. The surviving target-dependent ranks are 1, 10, and 55; fraction-free
elimination keeps maximum coefficient degrees at 2, 3, and 4. This is much more
compact than storing 89 complete numeric schedules. However, the explicit
pivot rows store 19, 207, and 1,313 field coefficients, already beyond the toy
`B²=4` budget. The only candidate branch root is `t=0`, and direct
specialization at all 127 field elements shows no rank drop, so it is removable
by an alternative pivot choice. See [SYMBOLIC_PIVOT_RESULTS.md](SYMBOLIC_PIVOT_RESULTS.md).

Hash-consing equal coefficient polynomials is effective: the unique expanded
payloads at degrees 4, 5, and 6 contain 17, 53, and 139 field coefficients.
A directly evaluable shared Horner DAG is less compact after charging operation
edges and coefficient-occurrence roots: 35, 194, and 769 words versus explicit
payloads of 19, 207, and 1,313. Even the optimistic circuit accounting misses
the toy `B²=4` budget.

Pivot compression also remains conditional. Each slice has two numeric pivot
signatures, one covering 126 target values and one covering the exceptional
value. Exact two-specialization matroid intersection finds a full common basis
for every exceptional/generic target pair. Yet sweeping all 126 pairs finds no
returned square basis that remains full rank at every field value; the best
bases each fail at one third specialization. Inclusion-minimal universal column
pools have 2, 19, and 95 columns for ranks 1, 10, and 55. See
[SYMBOLIC_CIRCUIT_RESULTS.md](SYMBOLIC_CIRCUIT_RESULTS.md).

This bounded result supports value deduplication as a constant-factor
optimization, not a branch-free or asymptotic compression theorem. It does not
cover later F4 steps, specialization fallback, relation collection, linear
algebra, or descent. A qualifying construction must prove all of those costs
fit `r^(1/3+o(1))`. No such result was found.

The dominant-chart determinant sharpens the branch conclusion. Exact
fraction-free determinants at degrees 4, 5, and 6 are respectively `t`,
`t^10`, and `123 t^60`. Numeric determinants agree at every field value.
Thus the generic chart covers all 126 nonzero targets and exceptional handling
is one `t=0` test; its factored branch representation needs only a coefficient
and exponent. Rejecting and resampling zero has expected toy overhead `127/126`.
See [GENERIC_CHART_RESULTS.md](GENERIC_CHART_RESULTS.md).

This removes specialization fallback from the bounded generic chart, but does
not reduce its coefficient circuit or prove the monomial determinant pattern
asymptotically. The 769-word degree-6 coefficient payload, later F4 work, and
the fully charged ECDLP costs remain the active barriers.

A query-driven alternative precomputes the target-independent RREF, evaluates
the six distinct target-coefficient polynomials once, and reduces only the
target rows needed for a nonzero query. Shift normalization exposes real reuse:
shared coefficient evaluation costs 14 field operations at every tested degree,
and the reachable constant pivots compress to 1, 1, and 11 shift templates with
3, 3, and 38 field coefficients. The reduced query rows use 1, 1, and 6
templates; their RREFs use 1, 2, and 8.

The online and fill-in costs still fail the gate. Even optimistically sharing
one reduction per shift template, maximum query work is 29, 129, and 1,044
field operations against the toy `B=2` target. RREF template payloads are 8,
19, and 103 field elements against `B²=4`. See
[QUERY_DRIVEN_RESULTS.md](QUERY_DRIVEN_RESULTS.md). These are degree-slice
measurements at fixed `B`, not a factor-base scaling law.

The matched `B=3` control uses the same curve and the repository's deterministic
three-point planted fixture. Its setup shift templates use 0, 4, and 4 field
coefficients at degrees 4, 5, and 6, fitting `B²=9`. Output RREF templates use
9, 18, and 30 coefficients, while query work costs 24, 122, and 593 field
operations against `B=3`.

Matching the factor-base multiplier excess `D-B` gives the informative scaling
comparison. From `(B,D)=(2,4)` to `(3,5)`, query work grows `29→122` (4.21×)
while B grows 1.5×. From `(2,5)` to `(3,6)`, work grows `129→593` (4.60×).
See [QUERY_SCALING_RESULTS.md](QUERY_SCALING_RESULTS.md). This two-size control
rejects the tested linear-work recurrence, but is not an asymptotic lower bound.

That rejection applies to ordinary numeric RREF, not to its internal operation
classes. Exact tracing shows that target-row normalization is highly repetitive.
A Rust cache keyed by the actual shift-normalized row immediately before each
pivot normalization reproduces the ordinary RREF exactly for every nonzero
target. Maximum query work falls to `29/57/597` at `B=2` and `24/42/73` at
`B=3`; the corresponding maximum cross-row elimination counts are `0/1/20`
and `0/0/1`.

At matched `D-B=2,3`, cached work grows `29->42` (1.4483x) and `57->73`
(1.2807x) while `B` grows 1.5x. This is a promising bounded recurrence lead,
not a solver: every absolute work count still exceeds `B`, the explicit caches
use `16..206` field elements and exceed `B^2`, only two non-nested bases are
measured, and later F4 work is absent. See
[TARGET_ROW_TRACE_RESULTS.md](TARGET_ROW_TRACE_RESULTS.md).

The structured follow-up tests five ways to turn that bounded recurrence into a
solver. Exact interaction caching helps only at `B=2,D=6`, where eight repeated
eliminations reduce work `597->469` but require 447 field elements plus 4,590
monomial words. Provenance tags can remove numeric keys only; the optimistic
value storage remains `8/19/103` at `B=2` and `9/18/30` at `B=3`.

Generic low-rank updates fail decisively: `M(t)-M(1)` has full row rank for all
125 nonreference targets in all six cells. The `B=3` fixed pivot chart has
smaller ranks `0,1,10`, but its degree-6 rank-10 factorization already costs at
least 1,100 field elements and 550 applications and does not reconstruct the
full off-chart RREF. Scalar Krylov recurrences have degrees at most 4, yet are
target-specific in every nontrivial cell and cost up to 42,750 operations just
to generate the diagnostic sequences.

The valid displacement test is multivariate and cross-degree, not a flattened
Toeplitz test. At `B=3,D=5->6`, all ambient corrections lie in one four-element
shift-template family, but their joint rank is 9 and measured work is 45,
exceeding `B=3`. This is the strongest surviving bounded structural lead. It
needs a general correction-generator recurrence and a proof that complete query
application, not only template storage, is `O(B^(1+o(1)))`. See
[STRUCTURED_QUERY_RESULTS.md](STRUCTURED_QUERY_RESULTS.md).

## Audited lead ledger

| Lead | Fully charged outcome |
|---|---|
| Semaev small-coordinate base | Conditional on the missing bounded PDP solver. |
| Direct/balanced summation polynomials | Toy degree observations do not establish asymptotic cost. |
| Random factor bases / Gröbner systems | Published prime-field variants remain worse than rho. |
| Exact interaction-template cache | Saves 128 operations only at `B=2,D=6`; excessive cache memory and no exponent change. |
| Full-space Woodbury / Schur updates | Rejected: every nonreference update has full row rank in all six cells. |
| Shared scalar Krylov recurrence | Target-specific and reconstruction is unproved and far over the work budget. |
| Provenance-directed normalization | Exact for initial rows but at most a factor-two key-storage reduction. |
| Multivariate module displacement | One-template `B=3` correction family is a bounded theorem/algorithm lead; rank and work still miss the gate. |
| Affine cosets and large primes | Constants and probabilities; no established exponent change. |
| Secant monodromy + Chebotarev | Can prove relation probabilities, not perform PDP or linear algebra. |
| Same-field genus-2 transfer | Isogeny Labs classifies deployed prime-field rows as boundary. |
| Isogeny walks / endomorphisms | Null or constant-factor results. |
| Pairing transfer | Useful only for excluded small-embedding-degree curves. |
| Trace-zero / GHS / Weil descent | Extension-field route, outside this scope. |

The pinned Isogeny Labs prime-field toy pipeline independently fits exponent
`0.841` (95% CI `[0.646,0.953]`) for MITM and `1.005` (95% CI
`[0.880,1.077]`) for subtraction. These measurements support the rejection but
are not an asymptotic proof.

## Sources

- I. Semaev, [Summation polynomials and the discrete logarithm problem on elliptic curves](https://eprint.iacr.org/2004/031).
- A. Amadori, S. Pintore, M. Sala, [On the discrete logarithm problem for prime-field elliptic curves](https://eprint.iacr.org/2017/609).
- G. McGuire, M. Mueller, [A new index calculus algorithm for the elliptic curve discrete logarithm problem](https://eprint.iacr.org/2017/1262).
- V. Shoup, [Lower Bounds for Discrete Logarithms and Related Problems](https://www.shoup.net/papers/dlbounds1.pdf).
- I. Dinur, A. Golovnev, [Improved Time-Space Tradeoffs for 3SUM-Indexing](https://arxiv.org/abs/2512.04258).

Literature and repository audit date: 2026-12-03.
