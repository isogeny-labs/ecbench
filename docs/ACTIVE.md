# Active goal and items

Owner-pinned work queue. `tools/goal_brief.py` prints this file at the start
of every Claude and Codex session (SessionStart hooks) and for `/goal`
(AGENTS.md, "Goal: what to work on next"). When this file has no unchecked
item, sessions fall back to the newest "Open threads" in `docs/session-logs/`.

Keep it short: one goal, a few ordered items. Sessions add their task here as
the first step of the task (AGENTS.md, "First step of every task"), keep the
line current, and tick it when done; history belongs in the session log or the
PR, not in this file.

## Current goal

_(none pinned — set one with `/goal <text>`)_

## Active items (top = next)
- [ ] Run the Rust tests in CI: `.github/workflows/` invokes `cargo check --locked --bin ecbench` and `cargo build --locked --release --bin ecbench` but never `cargo test`, so the 16 `#[test]` functions under `src/` have no automated gate; measured locally they are 15 passed / 0 failed / 1 ignored in 36.8 s after `tools/bootstrap_crypto.sh` (Claude Code, started 2026-12-12, branch claude/ecbench-cargo-test-in-ci-20261212)

- [x] Structured target-query solver sweep: interaction templates, displacement rank, Schur complements, shared Krylov, and provenance normalization (Codex, started 2026-12-04, branch codex/structured-query-solver-sweep, PR #20)
- [x] Target-row elimination trace and shift recurrence gate (Codex, started 2026-12-04, branch codex/target-row-elimination-trace, PR #19)
- [x] Query-driven B=3 scaling control (Codex, started 2026-12-04, branch codex/query-driven-b3-scaling, PR #18)
- [x] Query-driven generic-chart evaluation benchmark (Codex, started 2026-12-04, branch codex/query-driven-chart-evaluation, PR #17)
- [x] Generic-chart determinant and exceptional-target gate (Codex, started 2026-12-04, branch codex/generic-chart-branch-polynomial, PR #16)
- [x] Symbolic coefficient-circuit compression and pivot selection (Codex, started 2026-12-04, branch codex/symbolic-circuit-compression, PR #15)
- [x] Symbolic target-coefficient pivot-degree probe (Codex, started 2026-12-04, branch codex/symbolic-pivot-degree-probe, PR #14)
- [x] Exhaustive target-parameter F4 branch census (Codex, started 2026-12-04, branch codex/target-parameter-branch-census, PR #13)
- [x] Target-symbolic eliminant-degree feasibility gate (Codex, started 2026-12-04, branch codex/target-symbolic-pivot-gate, PR #12)
- [x] Target-parametric six-summand elimination feasibility gate (Codex, started 2026-12-04, branch codex/target-parametric-elimination, PR #11)
- [x] Prime-field r^(1/3) ECDLP audit and reproducible Rust gates (Codex, started 2026-12-03, branch codex/prime-field-r13-audit, PR #10)
- [x] Standardize the repository CI check contract (Codex, started 2026-11-17, branch codex/standard-ci-check, PR #8)
<!-- One line per task, added as the task's first step with its draft PR:
- [ ] <task> (<runtime>, started YYYY-MM-DD, branch <branch>, PR #<n>) -->
- [x] Licence files and SECURITY.md (disclosure, acceptable use, dual-use) per business action plan F3/F4/F5 (Claude Code, completed 2026-11-22; started 2026-11-22, branch claude/licence-security-policy-20261122, PR #9)

## Blocked / questions for the owner
