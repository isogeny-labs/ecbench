//! `ecbench` — one harness for every ECDLP method.
//!
//! ```text
//! ecbench methods                      what can be measured
//! ecbench panel [--phase N] [--family F]  canonical curve ladder
//! ecbench optimize inventory           registry-wide optimization coverage
//! ecbench optimize audit --development S... --holdout H...
//! ecbench host                         the host capsule and its class id
//! ecbench plan   --spec S              validate a spec, print its workloads and identities
//! ecbench run    --spec S --out D      run a session (pinned, interleaved, sealed records)
//! ecbench verify --dir D [--replay N]  re-derive a session; replay runs exactly
//! ecbench compare --dir D --a X --b Y  paired ratio with a bootstrap interval
//! ecbench compare --dir D1 --dir D2 ... --a X --b Y  pooled over sessions (pairs stay within each)
//! ecbench table  --dir D... [--reference ARM]   the one-unit table AGENTS.md §2 asks for
//! ecbench resources --dir D [--out F]   cold native-work, memory and PMU vectors
//! ecbench fb --curve C --factor-base F a factor base with its points
//! ecbench fbm --curve C --factor-base F --oracle O [--solver S]  seal an FBM1 measurement id
//! ecbench claim build --dir D --ic X --rho Y --workload W   a vs_rho claim, checked
//! ecbench claim attach --base-report R --independent-receipt A   attach a later replay
//! ecbench claim check --report R       the vs_rho checker
//! ecbench db sql PATHS... | sqlite3 ecbench.db
//! ecbench isolab-job --spec S --binary B    an isolab.job/v1 for an independent runner
//! ecbench bound fit --dir D... --arm A --out B.json     a sealed bound: the method's fitted cost
//! ecbench bound check --record B.json      re-derive a committed bound from its sessions
//! ecbench frontier build --bounds DIR --out F.json --markdown FRONTIER.md [--check]
//! ecbench challenge seal --draft C.json --out C.json    validate and seal a challenge
//! ecbench challenge commit --challenge C --candidate '{"id":"..."}' --out commitment.json
//! ecbench challenge spec --challenge C --candidate '{"id":"..."}' --commitment K --beacon HEX --out spec.json
//! ecbench challenge verdict --challenge C --dir D --commitment K --beacon HEX --bounds DIR --replay-all --out V.json
//! ecbench gpu-stage --binary gpu/ecc/bench --out D --mode rho -- --iters 256
//! ecbench gpu-match --binary gpu/ecc/bench --workload W.json --out D
//! ```
//!
//! Bounds, frontiers and challenges are `docs/bounds/README.md`.
//!
//! The standard is `docs/ecbench/README.md`.

#[path = "ecbench/endpoint_pairs.rs"]
mod endpoint_pairs;
#[path = "ecbench/isogeny_eval.rs"]
mod isogeny_eval;
#[cfg(test)]
use crypto_lib::{ct_bignum, ecc};
#[path = "ecbench/pdp3_koblitz.rs"]
mod pdp3_koblitz;
#[path = "ecbench/pdp_split_oracle.rs"]
mod pdp_split_oracle;
#[path = "ecbench/pkm_tower.rs"]
mod pkm_tower;
#[path = "ecbench/retained_chain_study.rs"]
mod retained_chain_study;
#[path = "ecbench/scalar_timing.rs"]
mod scalar_timing;
#[path = "ecbench/structured_s4.rs"]
mod structured_s4;

use std::io::{Read as _, Write as _};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Parser, Subcommand};

use crypto_lib::cryptanalysis::ecbench::{
    audit, bounds, calibration, callgrind, canonical, challenge, claim, compare, db, fbm, frontier,
    full_price, gpu, host, isolab, isolation, methods, optimization, panel, record, resources,
    runner, signals, spec, stats, trend, wordram_price, workload,
};

#[derive(Parser)]
#[command(
    name = "ecbench",
    version,
    about = "One harness for every ECDLP method: rho, BSGS, kangaroo, index calculus"
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Bounded native source/kernel/probe coordinates; quotient not evaluated.
    IsogenyCandidate(isogeny_eval::candidate::Args),
    /// Complete public-input isogeny evaluation in Rust with FLINT primitives.
    IsogenyEvaluate {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long)]
        native_library: PathBuf,
        #[arg(long)]
        native_sha256: String,
        #[arg(long, default_value = "1")]
        twist_scale: String,
        #[arg(long)]
        max_window: usize,
        #[arg(long)]
        block: usize,
        #[arg(long, default_value_t = 0)]
        baby_window: usize,
        #[arg(long, default_value_t = 64)]
        projective_batch: usize,
        #[arg(long, default_value = isolation::DEFAULT_LOCK)]
        lock: String,
    },
    /// Descriptive local timings of the existing counted scalar multiplication.
    ScalarTiming {
        #[arg(long)]
        spec: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long, default_value_t = 64)]
        batch: u64,
        #[arg(long, default_value = isolation::DEFAULT_LOCK)]
        lock: String,
    },
    /// Join distinct endpoint workloads without admitting costs or timings.
    EndpointPairs {
        #[arg(long)]
        dir: PathBuf,
        #[arg(long)]
        source_curve: String,
        #[arg(long)]
        destination_curve: String,
        #[arg(long)]
        arm: String,
        /// Validate an unexecuted plan; refuses existing observations/sessions.
        #[arg(long)]
        plan_only: bool,
    },
    /// Run the frozen retained-chain probe or complete toy relation pipeline.
    /// Counters are raw observations; this command does not admit timings.
    RetainedChainStudy {
        #[arg(long)]
        phase: String,
        /// Must be a new directory; historical evidence is never overwritten.
        #[arg(long)]
        out: PathBuf,
    },
    /// Check pinned diagnostic metadata without launching work.
    DiagnosticPreflight {
        #[arg(long)]
        request: PathBuf,
        #[arg(long)]
        request_sha256: String,
    },
    /// Push, pull and index large files (factor bases, tables) in the object store.
    Store(crypto_lib::store::cli::StoreArgs),
    /// Run the existing CUDA ECC binary as a separately labelled GPU stage.
    GpuStage {
        /// A built gpu/ecc/bench CUDA binary.
        #[arg(long)]
        binary: PathBuf,
        /// A new directory for exact outputs and the receipt.
        #[arg(long)]
        out: PathBuf,
        /// field, mul, rho or bsgs.
        #[arg(long)]
        mode: String,
        /// Watchdog limit for each command, including the device self-test.
        #[arg(long, default_value_t = 600)]
        timeout_seconds: u64,
        /// The shared benchmark lock; a GPU stage is timed work.
        #[arg(long, default_value = isolation::DEFAULT_LOCK)]
        lock: String,
        /// Queue behind another benchmark holding the lock.
        #[arg(long)]
        wait: bool,
        /// Options forwarded to the CUDA binary after `--`.
        #[arg(last = true)]
        gpu_args: Vec<String>,
    },
    /// Run CUDA BSGS on a frozen EC Bench workload and verify its scalar here.
    GpuMatch {
        /// A built gpu/ecc/bench CUDA binary (snapshotted into `--out`).
        #[arg(long)]
        binary: PathBuf,
        /// One workload JSON exported from `ecbench plan --json` or a session.
        #[arg(long)]
        workload: PathBuf,
        /// A new directory for the binary snapshot, raw streams and receipt.
        #[arg(long)]
        out: PathBuf,
        /// Watchdog limit for the GPU solve.
        #[arg(long, default_value_t = 600)]
        timeout_seconds: u64,
        /// The program that samples GPU clocks and power during the solve.
        #[arg(long, default_value = "nvidia-smi")]
        telemetry_binary: PathBuf,
        /// The shared benchmark lock; a GPU solve is timed work.
        #[arg(long, default_value = isolation::DEFAULT_LOCK)]
        lock: String,
        /// Queue behind another benchmark holding the lock.
        #[arg(long)]
        wait: bool,
        /// Optional verified CPU record for an exact workload identity link.
        #[arg(long)]
        cpu_record: Option<PathBuf>,
        /// CUDA BSGS tuning arguments after `--`.
        #[arg(last = true)]
        gpu_args: Vec<String>,
    },
    /// Recheck a GPU receipt, raw streams, workload and scalar without a GPU.
    GpuMatchVerify {
        /// The `--out` directory of a `gpu-match` run.
        #[arg(long)]
        dir: PathBuf,
    },
    /// Check A/A interval coverage and false admissions across quiet and contended sessions.
    Calibrate {
        /// Sessions run on a quiet host (A/A arms whose intervals should cover 1).
        #[arg(long, num_args = 1..)]
        quiet: Vec<PathBuf>,
        /// Sessions run under deliberate contention (whose wall results should not be admitted).
        #[arg(long, num_args = 1..)]
        contended: Vec<PathBuf>,
        /// Write the calibration report here (it is also printed).
        #[arg(long)]
        out: PathBuf,
    },
    /// Price every record of the given session directories in bitop/v1
    /// (docs/units/BITOPS.md): one JSON line per record on stdout.
    Work {
        #[arg(num_args = 1.., required = true)]
        sessions: Vec<PathBuf>,
        /// The unit: `bitop/v1` (the default) or `bitop/v2`, the same
        /// gates plus the declared memory term and the area-time
        /// product (docs/units/BITOPS.md, "bitop/v2: memory").
        #[arg(long)]
        unit: Option<String>,
        /// Only verified, non-warm-up records.
        #[arg(long)]
        counted: bool,
        /// One line per method configuration and curve family instead of
        /// per record: runs, curves, the log2 r range, how many runs are
        /// completely priced, the median ratio to the floor, and the union
        /// of what the incomplete ones miss.
        #[arg(long)]
        summary: bool,
    },
    /// Print the bitop/v1 test vectors (docs/units/bitop-v1.vectors.json),
    /// or with `--unit bitop/v2` the bitop/v2 entry widths
    /// (docs/units/bitop-v2.vectors.json).
    BitopVectors {
        #[arg(long)]
        unit: Option<String>,
    },
    /// Amortise an arm against a rho arm on the same curves, in bitop/v1:
    /// per curve, the mean reusable and per-target gates of each, their
    /// cost for T targets (rho as one walk that keeps its table, Kuhn and
    /// Struik), and the window of target counts in which the arm costs no
    /// more (batch rho grows like sqrt(T), so a win is a window, not a
    /// threshold).
    Amortize {
        #[arg(long, num_args = 1.., required = true)]
        dir: Vec<PathBuf>,
        #[arg(long)]
        arm: String,
        /// The rho arm to amortise against.
        #[arg(long)]
        reference: String,
        /// Search break-even up to 2^this many targets.
        #[arg(long, default_value_t = 40)]
        limit_log2: u32,
    },
    /// List every method with its parameters.
    Methods {
        /// Print JSON instead of a table.
        #[arg(long)]
        json: bool,
    },
    /// List the canonical 20/30/60/80-bit curve ladder and exact cell ids.
    Panel {
        /// Only cells in this phase (1, 2, 3, or 4).
        #[arg(long)]
        phase: Option<u8>,
        /// Show admission for one independently promoted benchmark lane.
        #[arg(long)]
        lane: Option<String>,
        /// Only this family: koblitz, binary, prime, or genus2.
        #[arg(long)]
        family: Option<String>,
        /// Omit blocked cells that have no runnable curve spec.
        #[arg(long)]
        runnable: bool,
        /// Print the selected phase/cell records as JSON.
        #[arg(long)]
        json: bool,
    },
    /// Inventory and audit the registry-wide optimization loop.
    Optimize(OptimizeArgs),
    /// Measure the full-pricing units (src/cryptanalysis/ecbench/full_prices.json) on
    /// this host for Koblitz curves `a:n`, median of `reps` passes each.
    PriceUnits {
        /// Curves as `a:n`, e.g. `0:13 0:19 1:29`.
        #[arg(long, num_args = 1.., required = true)]
        curve: Vec<String>,
        #[arg(long, default_value_t = 9)]
        reps: usize,
    },
    /// Print the fixed word-RAM reference prices
    /// (src/cryptanalysis/ecbench/wordram_price.rs) of the `*_wordram`
    /// methods for Koblitz curves `a:n`; nothing is measured.
    WordramPrices {
        /// Curves as `a:n`, e.g. `0:13 0:19 1:29`.
        #[arg(long, num_args = 1.., required = true)]
        curve: Vec<String>,
    },
    /// Fit how a paired ratio moves across curves (ln ratio against ln r
    /// and ln n) from `compare --save` files; JSON to stdout.
    Trend {
        #[arg(long, num_args = 1.., required = true)]
        compare: Vec<PathBuf>,
        /// Fixed exponent of r in the `model` fit.
        #[arg(long, allow_hyphen_values = true, default_value_t = 1.0 / 6.0)]
        beta: f64,
        /// Fixed exponent of n in the `model` fit.
        #[arg(long, allow_hyphen_values = true, default_value_t = -0.5)]
        gamma: f64,
    },
    /// The frozen replay sentinels (`docs/ecbench/replay-sentinels.json`):
    /// one cheap committed record per method id that a pull request replays
    /// with `verify --replay-seq`.
    Sentinels {
        #[command(subcommand)]
        cmd: SentinelCmd,
    },
    /// Print the host capsule.
    Host {
        /// Print the capsule as JSON.
        #[arg(long)]
        json: bool,
    },
    /// Validate a spec and print what it expands to.
    Plan {
        /// An `ecbench.spec/v2` file, or a frozen v1 file for audit/replay.
        #[arg(long)]
        spec: PathBuf,
        /// Print the whole plan (workloads, arms, every execution) as JSON.
        #[arg(long)]
        json: bool,
        /// Print the session's `plan.json` document, byte for byte as `run`
        /// writes it.
        #[arg(long, conflicts_with = "json")]
        doc: bool,
        /// Expand a committed historical spec as replay does (`spec::plan`):
        /// a pinned field profile still binds, but an unpinned pre-policy
        /// spec is not refused. New runs always use the strict plan.
        #[arg(long)]
        replay: bool,
    },
    /// Run a session.
    Run {
        /// Explicit diagnostic launch provenance (producer activation pending).
        #[arg(long)]
        diagnostic_launch: Option<PathBuf>,
        /// Calibrated weight of AGENTS.md §5a (from `ecbench wcal` or a
        /// perf-ipc reading), recorded in `session.json` (`options.w_cal`)
        /// and read by `band`, `compare`, `challenge` and `bound fit`.
        /// Needs --w-cal-method and --w-cal-host.
        #[arg(long, requires_all = ["w_cal_method", "w_cal_host"])]
        w_cal: Option<f64>,
        /// `perf-ipc` or `best-of-N timing`.
        #[arg(long)]
        w_cal_method: Option<String>,
        /// The host `w_cal` was measured on.
        #[arg(long)]
        w_cal_host: Option<String>,
        /// An `ecbench.spec/v2` file; `plan` shows what it expands to.
        #[arg(long)]
        spec: PathBuf,
        /// Reproduce a frozen v1 spec. New sessions use v2 curve_policy.
        #[arg(long)]
        allow_legacy_spec: bool,
        /// A new directory; `${VAR}` is expanded from the environment.
        #[arg(long)]
        out: String,
        /// auto (a whole core away from CPU 0), inherit (this process's
        /// placement, e.g. isolab's), none (record only, L0), or a list.
        #[arg(long, default_value = "auto")]
        cpus: String,
        /// The shared benchmark lock: one timed session per host at a time.
        #[arg(long, default_value = isolation::DEFAULT_LOCK)]
        lock: String,
        /// Queue behind another benchmark holding the lock.
        #[arg(long)]
        wait: bool,
        /// Record a busy preflight and continue; every run stays below L2.
        #[arg(long)]
        allow_busy: bool,
        /// Seconds the preflight watches the reserved CPUs before starting.
        #[arg(long, default_value_t = 2.0)]
        settle: f64,
        /// Busy fraction of a reserved CPU above which the host is not quiet.
        #[arg(long, default_value_t = 0.10)]
        max_other_cpu: f64,
        /// PSI `some avg10` ceiling, percent, above which the host is not quiet.
        #[arg(long, default_value_t = 5.0)]
        max_psi: f64,
        /// Print only the final summary line.
        #[arg(long)]
        quiet: bool,
    },
    /// The measured child: reads a job on stdin, prints its output.
    #[command(hide = true)]
    Exec,
    /// Export one exact measured-child input from a frozen spec and sequence.
    ProfileInput {
        /// The session's frozen spec.
        #[arg(long)]
        spec: PathBuf,
        /// The execution's sequence number (`seq` in its record).
        #[arg(long)]
        seq: u64,
    },
    /// Replay planned executions of a spec under Callgrind and set each
    /// solve's instructions beside its bitop/v1 work (docs/units/BITOPS.md,
    /// "What the unit leaves out"): one JSON line per sequence number.
    AuditIr {
        #[arg(long)]
        spec: PathBuf,
        #[arg(long, num_args = 1.., required = true)]
        seq: Vec<u64>,
        /// A directory for the inputs, outputs and Callgrind parts.
        #[arg(long)]
        out: PathBuf,
    },
    /// Sum the Callgrind Ir parts inside the solve markers.
    CallgrindIr {
        /// The value supplied to --callgrind-out-file.
        #[arg(long)]
        prefix: PathBuf,
    },
    /// Split one profiled solve into reusable, one-target online and tail Ir.
    CallgrindOnlineIr {
        /// The value supplied to --callgrind-out-file.
        #[arg(long)]
        prefix: PathBuf,
    },
    /// Audit a session from its own files.  Exits 1 when the audit finds a
    /// problem (and 2 when it cannot be run at all), so a failed audit
    /// fails whatever calls it; a receipt is printed either way.
    Verify {
        /// The session directory (`session.json`, `records.jsonl`, …).
        #[arg(long)]
        dir: String,
        /// Re-execute this many measured runs, drawn at random from the
        /// deterministic ones, and require identical counts.
        #[arg(long, default_value_t = 0)]
        replay: usize,
        /// Re-execute every measured deterministic run.
        #[arg(long)]
        replay_all: bool,
        /// The auditor's randomness for the `--replay N` draw (default: a
        /// seed from the operating system's entropy).  Recorded in the
        /// receipt; the same seed on the same session draws the same runs.
        #[arg(long)]
        replay_seed: Option<u64>,
        /// Also re-execute the run with this sequence number (repeatable),
        /// beside any sample.
        #[arg(long = "replay-seq")]
        replay_seq: Vec<u64>,
        /// Accept a session marked `interrupted`: every integrity check
        /// still applies, but not "every planned execution recorded".
        #[arg(long)]
        allow_interrupted: bool,
        /// Write the receipt here (it is also printed).
        #[arg(long)]
        out: Option<PathBuf>,
        /// Accepted for compatibility and ignored: a failed audit always
        /// exits 1.
        #[arg(long, hide = true)]
        exit_code: bool,
    },
    /// Compare arm B against arm A.
    Compare {
        /// The session directory. Repeat it (`--dir A --dir B`, or
        /// `--dir A B`) to pool the pairs of several sessions: pairs stay
        /// within each session, and the ratio is of total cost (`S·√r`)
        /// over them all (`compare::compare_pooled`).
        #[arg(long, required = true, num_args = 1..)]
        dir: Vec<PathBuf>,
        /// The baseline arm's name (the ratio's denominator).
        #[arg(long)]
        a: String,
        /// The candidate arm's name (the ratio's numerator).
        #[arg(long)]
        b: String,
        /// B's session, when it is another one (operations only).
        #[arg(long)]
        b_dir: Option<PathBuf>,
        /// Bootstrap resamples for the intervals.
        #[arg(long, default_value_t = 4000)]
        resamples: usize,
        /// Bootstrap seed; the same seed gives the same intervals.
        #[arg(long, default_value_t = 20261002)]
        seed: u64,
        /// Price each run at this many GAE per unpriced native operation
        /// (AGENTS.md §5a) before pairing; default is the recorded S.
        #[arg(long)]
        weight: Option<f64>,
        /// Save to <dir>/comparisons/<a>__<b>.json (weighted names include their identity).
        #[arg(long)]
        save: bool,
        /// Print the whole comparison as JSON instead of the verdict.
        #[arg(long)]
        json: bool,
        /// Compare a session whose status is not `complete` (recorded in
        /// the comparison, which is then not admissible).
        #[arg(long)]
        allow_interrupted: bool,
        /// Price, in the §5a band and under --weight, the per-step table
        /// inserts the IC table oracles count in `work_native`
        /// (`table_insert_attempts` behind its `counted:` marker), which
        /// `cost.unpriced` never lists. The default since 2026-11-08;
        /// accepted for compatibility.
        #[arg(long, conflicts_with = "no_price_table_work")]
        price_table_work: bool,
        /// The pre-2026-11-08 reading: charge `cost.unpriced` alone and
        /// leave the counted table work listed but unpriced. Reproduces
        /// every comparison saved before that date, `comparison_id` and
        /// plain file name included.
        #[arg(long)]
        no_price_table_work: bool,
        /// Pair each run's recorded bitop/v1 price (`work.bitops_per_sqrt_r`)
        /// instead of its S: `bitop/v1` is the only value. Not with
        /// `--weight` or several `--dir`; the §5a band is not computed.
        #[arg(long)]
        unit: Option<String>,
        #[command(flatten)]
        w_cal: WCalOverride,
    },
    /// The one-unit table: every arm on every curve, mean S, ratio to the
    /// floor and to the reference arm.
    Table {
        #[arg(long, num_args = 1..)]
        dir: Vec<PathBuf>,
        /// The arm every other is divided by (default: the session's
        /// `reference` arm).
        #[arg(long)]
        reference: Option<String>,
    },
    /// The pricing band of AGENTS.md §5a: every arm's unpriced native work,
    /// and any calibration-priced native work, charged alike at each weight
    /// (GAE per native operation); pairs ranked only where the order holds
    /// at every weight.
    Band {
        #[arg(long, num_args = 1..)]
        dir: Vec<PathBuf>,
        /// Comma-separated weights in GAE per native operation.
        #[arg(long, default_value = "0,0.1,1")]
        weights: String,
        /// Also write the report (`ecbench.band/v1`) as JSON here.
        #[arg(long)]
        json: Option<PathBuf>,
        /// Print the pairwise verdicts after the table.
        #[arg(long)]
        ranks: bool,
        /// Price the per-step table inserts the IC table oracles count in
        /// `work_native` (`table_insert_attempts` behind its `counted:`
        /// marker), which `cost.unpriced` never lists, at w per operation
        /// like rho's canonicalisations. The default since 2026-11-08
        /// (AGENTS.md §5a); accepted for compatibility. The record format
        /// is unchanged.
        #[arg(long, conflicts_with = "no_price_table_work")]
        price_table_work: bool,
        /// The pre-2026-11-08 reading: charge `cost.unpriced` alone and
        /// list the counted table work without pricing it. Reproduces the
        /// band files written before that date.
        #[arg(long)]
        no_price_table_work: bool,
        /// Calibrated weight of AGENTS.md §5a (2026-11-12): time of one
        /// native mulmod over time of one group addition on the same curve
        /// and host. Adds the additive `calibrated` block (field-arithmetic
        /// counters ordered at 0, w_cal, 10*w_cal); without it the output
        /// is unchanged. Needs --w-cal-method and --w-cal-host.
        #[arg(long, requires_all = ["w_cal_method", "w_cal_host"])]
        w_cal: Option<f64>,
        /// `perf-ipc` or `best-of-N timing`.
        #[arg(long)]
        w_cal_method: Option<String>,
        /// The host `w_cal` was measured on.
        #[arg(long)]
        w_cal_host: Option<String>,
    },
    /// Measure w_cal (AGENTS.md §5a) by best-of-N timing of a mulmod and a
    /// group addition on y^2 = x^3 + a x + b over F_p; prints JSON labelled
    /// `best-of-N timing`, never perf-ipc.
    Wcal {
        #[arg(long)]
        p: u64,
        #[arg(long, default_value_t = 0)]
        a: u64,
        #[arg(long)]
        b: u64,
        #[arg(long, default_value_t = 15)]
        rounds: usize,
        #[arg(long, default_value_t = 200_000)]
        ops: u64,
        /// Host name to record with the reading.
        #[arg(long)]
        host: String,
        /// Also attach the reading to this session directory as the
        /// sidecar `w_cal.json` (`session.json` is not rewritten).
        #[arg(long)]
        session: Option<PathBuf>,
    },
    /// Resource vectors for all measured attempts; no invented SAT/GAE conversion.
    Resources {
        /// The session directory.
        #[arg(long)]
        dir: PathBuf,
        /// Write the vectors here instead of standard output.
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Build a factor base and write it with its points.
    Fb {
        /// A curve spec, e.g. '{"kind":"koblitz","a":0,"n":31}'.
        #[arg(long)]
        curve: String,
        /// A factor-base plug-in spec, e.g. 'koblitz-orbit:divisor=1'.
        #[arg(long)]
        factor_base: String,
        /// Write the factor base here instead of standard output.
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Seal an FBM1 measurement identity (curve × FB1 × oracle × solver × instrument).
    Fbm {
        /// A curve spec, e.g. '{"kind":"koblitz","a":1,"n":17}'.
        #[arg(long)]
        curve: String,
        /// A factor-base plug-in spec, e.g. 'binary-subspace:dimension=4'.
        #[arg(long)]
        factor_base: String,
        /// Oracle plug-in string, e.g. 'mitm:m=2' or 'descent-algebraic:m=2'.
        #[arg(long)]
        oracle: String,
        /// Solver plug-in string for algebraic oracles (default empty for table oracles).
        #[arg(long, default_value = "")]
        solver: String,
        /// Linear algebra backend (default incremental-gauss).
        #[arg(long, default_value = "incremental-gauss")]
        linalg: String,
        /// Instrument tag (default ecbench.ic_pipeline/v1).
        #[arg(long, default_value = "ecbench.ic_pipeline/v1")]
        instrument: String,
        /// Write the sealed identity here instead of standard output.
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// `vs_rho` claims: one IC run against the strong rho run on one
    /// public target, in the report `docs/ic/boundary_targets.json` defines.
    Claim {
        #[command(subcommand)]
        cmd: ClaimCmd,
    },
    /// The database.
    Db {
        #[command(subcommand)]
        cmd: DbCmd,
    },
    /// An isolab.job/v1 that runs a spec on an independent lab worker.
    IsolabJob {
        /// The spec the worker runs.
        #[arg(long)]
        spec: PathBuf,
        /// Reproduce a frozen v1 spec. New jobs use v2 curve_policy.
        #[arg(long)]
        allow_legacy_spec: bool,
        /// Upload this binary (built for the worker's architecture).
        #[arg(long, conflicts_with_all = ["git_url", "commit"])]
        binary: Option<String>,
        /// Or build from this repository at `--commit` on the worker.
        #[arg(long, requires = "commit")]
        git_url: Option<String>,
        /// The commit `--git-url` is built at.
        #[arg(long)]
        commit: Option<String>,
        /// The isolab worker pool.
        #[arg(long, default_value = "default")]
        pool: String,
        /// Whole cores to reserve on one NUMA node.
        #[arg(long, default_value_t = 2)]
        cpus: u32,
        /// Memory limit for the job.
        #[arg(long)]
        memory_mb: Option<u64>,
        /// Container image to run in (isolab's default when absent).
        #[arg(long)]
        image: Option<String>,
        /// isolab's fidelity policy: strict, standard or best_effort.
        #[arg(long, default_value = "strict")]
        policy: String,
        /// Job time limit; never below what the plan needs (executions ×
        /// the spec's per-run timeout, plus 10 minutes), which 0 selects.
        #[arg(long, default_value_t = 0)]
        timeout_seconds: u64,
    },
    /// Bound records: what a method costs on a domain, fitted across
    /// sizes, sealed and re-derivable (`docs/bounds/README.md`).
    Bound {
        #[command(subcommand)]
        cmd: BoundCmd,
    },
    /// The frontier of every domain's bounds, and its page.
    Frontier {
        #[command(subcommand)]
        cmd: FrontierCmd,
    },
    /// Challenges: the frozen paired spec a candidate runs against an
    /// incumbent, and the verdict that moves (or does not move) the frontier.
    Challenge {
        #[command(subcommand)]
        cmd: ChallengeCmd,
    },
}

/// A `w_cal` override (AGENTS.md §5a, 2026-11-12) for `compare`,
/// `challenge verdict` and `bound fit`: takes precedence over the sessions'
/// own reading (`options.w_cal` or the `w_cal.json` sidecar), is recorded as
/// `source: "override"`, and is refused unless positive and finite.
#[derive(clap::Args, Clone, Debug, Default)]
struct WCalOverride {
    /// Calibrated weight overriding the sessions' own: time of one native
    /// mulmod over time of one group addition on the same curve and host.
    /// Needs --w-cal-method and --w-cal-host.
    #[arg(long, requires_all = ["w_cal_method", "w_cal_host"])]
    w_cal: Option<f64>,
    /// `perf-ipc` or `best-of-N timing`.
    #[arg(long)]
    w_cal_method: Option<String>,
    /// The host `w_cal` was measured on.
    #[arg(long)]
    w_cal_host: Option<String>,
}

impl WCalOverride {
    fn get(self) -> Result<Option<crypto_lib::cryptanalysis::ecbench::band::WCal>, String> {
        wcal_from_flags(self.w_cal, self.w_cal_method, self.w_cal_host)
    }
}

#[derive(clap::Args)]
struct OptimizeArgs {
    #[command(subcommand)]
    action: OptimizeAction,
}

#[derive(Subcommand)]
enum OptimizeAction {
    /// List every registered method, tuning role, and nested solver/engine.
    Inventory {
        /// Print the machine-readable inventory instead of the compact table.
        #[arg(long)]
        json: bool,
    },
    /// Audit adaptive-development and fresh-holdout ecbench specs.
    Audit {
        /// Development specs; every live method/engine belongs here before
        /// `--require-all` admits the campaign.
        #[arg(long, num_args = 1.., required = true)]
        development: Vec<PathBuf>,
        /// Fresh winner-only confirmatory specs. Seeds must be disjoint from
        /// development; holdouts require public targets and L2 isolation.
        #[arg(long, num_args = 1..)]
        holdout: Vec<PathBuf>,
        /// Refuse admission unless development covers the live method registry,
        /// every system solver, every PDP3 engine, and every prime PKM tower
        /// engine.
        #[arg(long)]
        require_all: bool,
    },
}

// Parsed once per process; boxing the fit options would only add noise.
#[allow(clippy::large_enum_variant)]
#[derive(Subcommand)]
enum BoundCmd {
    /// Fit the bound of one arm from one or more sessions of it.
    Fit {
        #[arg(long, num_args = 1..)]
        dir: Vec<PathBuf>,
        #[arg(long)]
        arm: String,
        /// Keep only curves of this tier (toy, medium, crypto).
        #[arg(long)]
        tier: Option<String>,
        /// Keep only these curve slugs.
        #[arg(long)]
        curve: Vec<String>,
        /// Audit receipts of the sessions, cited in the provenance.
        #[arg(long)]
        audit: Vec<PathBuf>,
        #[arg(long)]
        label: Option<String>,
        #[arg(long, default_value = "")]
        notes: String,
        /// Paths in the record are written relative to this directory.
        #[arg(long, default_value = ".")]
        root: PathBuf,
        #[arg(long, default_value_t = bounds::RESAMPLES)]
        resamples: usize,
        #[arg(long, default_value_t = bounds::SEED)]
        seed: u64,
        /// Fit in this unit instead of the records' own: `bitop/v1` or
        /// `bitop/v2` (docs/units/BITOPS.md).
        #[arg(long)]
        unit: Option<String>,
        /// Fit the band-priced cost at this weight in GAE per native
        /// operation (AGENTS.md §5a) instead of the charged cost.
        #[arg(long)]
        weight: Option<f64>,
        /// Fit an arm whose parameters follow a declared per-size rule;
        /// the rule text enters the bound's method identity.
        #[arg(long)]
        param_rule: Option<String>,
        /// Name the static-DH oracle of the domain (an arm that queries
        /// one must; a reference that does not may, to share the domain).
        #[arg(long)]
        oracle: Option<String>,
        /// The fit procedure (`docs/bounds/README.md` §3a).  Version 1
        /// re-derives records fitted before the version-2 refusals; new
        /// bounds are version 2.
        #[arg(long, default_value_t = bounds::FIT_VERSION)]
        fit_version: u32,
        #[command(flatten)]
        w_cal: WCalOverride,
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Re-derive committed bounds from the sessions they name and require
    /// the same ids.
    Check {
        #[arg(long, num_args = 1..)]
        record: Vec<PathBuf>,
        #[arg(long, default_value = ".")]
        root: PathBuf,
    },
}

#[derive(Subcommand)]
enum FrontierCmd {
    /// Build the frontier from bound records (files or directories).
    Build {
        #[arg(long, num_args = 1..)]
        bounds: Vec<PathBuf>,
        /// Dominance axes, comma-separated: ops, memory, uncharged,
        /// field_muls, field_sqrs, field_invs.
        #[arg(long, default_value = "ops,memory")]
        axes: String,
        /// The frontier procedure (1 or 2).  Default: the procedure the
        /// existing --out file names under --check, otherwise 2.
        #[arg(long)]
        procedure: Option<u32>,
        #[arg(long)]
        out: Option<PathBuf>,
        #[arg(long)]
        markdown: Option<PathBuf>,
        /// Write nothing; fail if --out or --markdown is stale.
        #[arg(long)]
        check: bool,
        #[arg(long)]
        json: bool,
    },
}

#[derive(Subcommand)]
#[allow(clippy::large_enum_variant)]
enum ChallengeCmd {
    /// Validate a drafted challenge (its curves build, lie in its domain,
    /// and number enough sizes) and seal it.
    Seal {
        #[arg(long)]
        draft: PathBuf,
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Check committed challenges: seals, domain ids, curves.
    Check {
        #[arg(long, num_args = 1..)]
        file: Vec<PathBuf>,
    },
    /// Commit a candidate to a challenge before its spec exists.  The
    /// epoch is then derived from this commitment and a later public
    /// beacon (`docs/bounds/README.md` §5), never chosen.
    Commit {
        #[arg(long)]
        challenge: PathBuf,
        /// The candidate as a method spec, e.g. '{"id":"rho.plain"}'.
        #[arg(long)]
        candidate: String,
        /// Free text recorded in the commitment.
        #[arg(long, default_value = "")]
        note: String,
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// The spec a committed candidate runs against the challenge: the
    /// epoch derives from the commitment and a beacon, a public value
    /// (a git commit id, a randomness-beacon value) published after the
    /// commitment.  `--legacy-epoch N` writes a version-1 spec instead.
    Spec {
        #[arg(long)]
        challenge: PathBuf,
        /// The candidate as a method spec, e.g. '{"id":"rho.plain"}'.
        #[arg(long)]
        candidate: String,
        #[arg(long, requires = "beacon", conflicts_with = "legacy_epoch")]
        commitment: Option<PathBuf>,
        /// At least 16 lowercase hex digits, public and later than the commitment.
        #[arg(long, requires = "commitment")]
        beacon: Option<String>,
        /// A version-1 epoch, chosen by the candidate.  Verdicts over it
        /// are version 1 only.
        #[arg(long)]
        legacy_epoch: Option<u64>,
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Judge a session run from `challenge spec`: audit, pair, fit, decide.
    Verdict {
        #[arg(long)]
        challenge: PathBuf,
        #[arg(long)]
        dir: PathBuf,
        /// The epoch of a version-1 verdict (`--procedure 1`); procedure 2
        /// derives it from `--commitment` and `--beacon`.
        #[arg(long)]
        epoch: Option<u64>,
        /// The candidate's commitment (`challenge commit`).
        #[arg(long, requires = "beacon")]
        commitment: Option<PathBuf>,
        /// The public value the epoch was derived with.
        #[arg(long, requires = "commitment")]
        beacon: Option<String>,
        /// The verdict procedure: 2 (default) or 1, which re-derives the
        /// two committed version-1 verdicts.
        #[arg(long, default_value_t = challenge::VERDICT_PROCEDURE)]
        procedure: u32,
        #[arg(long, default_value = challenge::CANDIDATE_ARM)]
        candidate: String,
        #[arg(long, default_value = challenge::INCUMBENT_ARM)]
        incumbent: String,
        #[arg(long, default_value = challenge::CONTROL_ARM)]
        control: String,
        /// Runs to replay in the audit.
        #[arg(long, default_value_t = 0)]
        replay: usize,
        /// Replay every measured deterministic run (what acceptance
        /// requires by default).
        #[arg(long)]
        replay_all: bool,
        /// Committed bound records, to compare the incumbent's recorded
        /// figure with what it measured here.
        #[arg(long)]
        bounds: Option<PathBuf>,
        #[arg(long, default_value = ".")]
        root: PathBuf,
        #[arg(long, default_value_t = bounds::RESAMPLES)]
        resamples: usize,
        #[arg(long, default_value_t = bounds::SEED)]
        seed: u64,
        #[arg(long)]
        out: Option<PathBuf>,
        /// Write the candidate's new bound here on an advance or trade.
        #[arg(long)]
        bound_out: Option<PathBuf>,
        /// Write the audit receipt here.
        #[arg(long)]
        audit_out: Option<PathBuf>,
        /// Exit 1 when the verdict is inadmissible.
        #[arg(long)]
        exit_code: bool,
        #[command(flatten)]
        w_cal: WCalOverride,
    },
}

#[derive(Subcommand)]
enum ClaimCmd {
    /// Assemble the claim for one workload and round of a session, and
    /// check it.  Run it with the binary that measured the session.
    Build {
        #[arg(long)]
        dir: PathBuf,
        /// The index-calculus arm.
        #[arg(long)]
        ic: String,
        /// The `rho.signed_frobenius_strong` arm.
        #[arg(long)]
        rho: String,
        /// The ecbench workload id (`W` + 12 hex).
        #[arg(long)]
        workload: String,
        /// The round, counted from 0 with warm-ups included (default: the
        /// first measured round both arms ran).
        #[arg(long)]
        round: Option<u32>,
        /// Rebuild a historical claim from a frozen v1 session.
        #[arg(long)]
        allow_legacy_spec: bool,
        /// An audit receipt (`ecbench verify --replay-all --out`) made on
        /// another host class that reproduced both runs.
        #[arg(long, requires = "pointer")]
        independent_receipt: Option<PathBuf>,
        /// Where that receipt is durably stored.
        #[arg(long, requires = "independent_receipt")]
        pointer: Option<String>,
        /// Write the claim here (it is printed otherwise).
        #[arg(long)]
        out: Option<PathBuf>,
        /// Exit 1 when the checker finds a problem.
        #[arg(long)]
        exit_code: bool,
    },
    /// Attach a later other-host replay to an unchanged claim produced by
    /// the measuring binary. The entire original report is reconstructed
    /// from the frozen session before provenance is added.
    Attach {
        #[arg(long)]
        dir: PathBuf,
        #[arg(long)]
        ic: String,
        #[arg(long)]
        rho: String,
        #[arg(long)]
        workload: String,
        #[arg(long)]
        round: Option<u32>,
        /// Rebuild a historical claim from a frozen v1 session.
        #[arg(long)]
        allow_legacy_spec: bool,
        #[arg(long)]
        base_report: PathBuf,
        #[arg(long)]
        independent_receipt: PathBuf,
        #[arg(long)]
        pointer: String,
        #[arg(long)]
        out: Option<PathBuf>,
        #[arg(long)]
        exit_code: bool,
    },
    /// Check a report against the `vs_rho` schema, as
    /// `boundary_autolab.py claim-check --stage vs_rho` does; exit 1 on
    /// any problem.
    Check {
        #[arg(long)]
        report: PathBuf,
    },
}

#[derive(Subcommand)]
enum DbCmd {
    /// Print the schema.
    Schema,
    /// Print SQL for session directories, comparison files, factor-base dumps and
    /// the store index (`store/index.json`). A `store:NAME` path is fetched first.
    Sql {
        #[arg(required = true)]
        paths: Vec<PathBuf>,
    },
}

fn sixsum_oracle<'i>(
    name: &str,
    _summands: u32,
    instance: &'i crypto_lib::cryptanalysis::ic_boundary::BinaryInstance,
) -> Option<
    Box<
        dyn crypto_lib::cryptanalysis::ic_framework::stages::DecompositionOracle<
                crypto_lib::cryptanalysis::ic_boundary::BinaryGroup<'i>,
            > + 'i,
    >,
> {
    (name == "sixsum-extract").then(|| {
        Box::new(
            crypto_lib::cryptanalysis::koblitz_sixsum_extract::SixSumOracle::new(
                crypto_lib::cryptanalysis::koblitz_sixsum_extract::Kernel::FourSum,
                instance,
            ),
        )
            as Box<
                dyn crypto_lib::cryptanalysis::ic_framework::stages::DecompositionOracle<
                        crypto_lib::cryptanalysis::ic_boundary::BinaryGroup<'i>,
                    > + 'i,
            >
    })
}

/// Every plug-in this binary links: `pdp3_koblitz`'s, then
/// `pdp_split_oracle`'s (the `pdp-split` oracle and the `koblitz-closure`
/// base), then the higher-arity pair-table oracle.  Names do not overlap,
/// so the order only fixes lookup.
fn binary_plugins() -> crypto_lib::cryptanalysis::ecbench::methods::BinaryPlugins {
    crypto_lib::cryptanalysis::ecbench::methods::BinaryPlugins {
        base: |name, instance| {
            (pdp3_koblitz::plugins().base)(name, instance)
                .or_else(|| pdp_split_oracle::base(name, instance))
                .or_else(|| structured_s4::base(name, instance))
        },
        oracle: |name, summands, instance| {
            (pdp3_koblitz::plugins().oracle)(name, summands, instance)
                .or_else(|| pdp_split_oracle::oracle(name, summands, instance))
                .or_else(|| sixsum_oracle(name, summands, instance))
                .or_else(|| structured_s4::oracle(name, summands, instance))
        },
    }
}

pub fn main() -> ExitCode {
    // Oracles this binary links that the library cannot name (see
    // `pdp3_koblitz`); registered before any run, child or replay.
    crypto_lib::cryptanalysis::ecbench::methods::register_binary_plugins(binary_plugins());
    crypto_lib::cryptanalysis::ecbench::methods::register_prime_plugins(pkm_tower::plugins());
    match run(Cli::parse()) {
        Ok(code) => code,
        Err(e) => {
            eprintln!("ecbench: {e}");
            ExitCode::from(2)
        }
    }
}

fn read(p: &Path) -> Result<String, String> {
    std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))
}

fn report_problems(problems: &[String]) {
    if problems.is_empty() {
        eprintln!("vs_rho check: passes");
    } else {
        eprintln!("vs_rho check: {} problem(s)", problems.len());
        for p in problems {
            eprintln!("  - {p}");
        }
    }
}

#[derive(clap::Subcommand, Debug)]
enum SentinelCmd {
    /// Print, as JSON lines, the cheapest replayable records per method
    /// of one hydrated session (records.jsonl and plan.json decompressed).
    Scan {
        #[arg(long)]
        dir: PathBuf,
        /// The session's path in the repository (default: --dir).
        #[arg(long)]
        label: Option<String>,
        /// Records kept per method.
        #[arg(long, default_value_t = 3)]
        keep: usize,
    },
    /// Write the manifest from a session list and `scan` outputs.
    Build {
        /// One committed session directory per line.
        #[arg(long)]
        list: PathBuf,
        /// Files of `scan` output.
        #[arg(long, num_args = 1.., required = true)]
        candidates: Vec<PathBuf>,
        #[arg(long)]
        out: PathBuf,
        /// Sentinels per method id, from distinct sessions.
        #[arg(long, default_value_t = 1)]
        per_method: usize,
        /// A manifest whose `known_failures` are carried over.
        #[arg(long)]
        previous: Option<PathBuf>,
        /// A record that already does not replay, `SESSION:SEQ:REASON`
        /// (repeatable); skipped for the next-cheapest record.
        #[arg(long = "known-failure")]
        known_failure: Vec<String>,
    },
    /// Fail unless the manifest covers every method id of the listed
    /// sessions and names only sessions as committed.
    Check {
        #[arg(long)]
        list: PathBuf,
        #[arg(long, default_value = "docs/ecbench/replay-sentinels.json")]
        manifest: PathBuf,
    },
    /// Print the manifest's sessions and `seq` arguments for the replay
    /// script: `session<TAB>seq,seq,...`, one session per line.
    Plan {
        #[arg(long, default_value = "docs/ecbench/replay-sentinels.json")]
        manifest: PathBuf,
    },
}

fn methods_len(m: &crypto_lib::cryptanalysis::ecbench::sentinels::Manifest) -> usize {
    m.sentinels
        .iter()
        .map(|s| s.method.as_str())
        .collect::<std::collections::BTreeSet<_>>()
        .len()
        + m.unreplayable.len()
}

fn print_json(v: &impl serde::Serialize) -> Result<(), String> {
    println!(
        "{}",
        serde_json::to_string_pretty(v).map_err(|e| e.to_string())?
    );
    Ok(())
}

/// Read the measured-child request without allowing an untrusted stdin stream
/// to allocate past the protocol's fixed input ceiling. Reading one byte past
/// the ceiling distinguishes an exact-size request from an oversized one.
fn read_child_input(reader: impl std::io::Read) -> Result<String, String> {
    let maximum = record::MAX_DIAGNOSTIC_CHILD_BYTES;
    let limit = u64::try_from(
        maximum
            .checked_add(1)
            .ok_or("child input byte bound overflow")?,
    )
    .map_err(|_| "child input byte bound exceeds u64")?;
    let mut bytes = Vec::with_capacity(maximum.min(64 * 1024));
    reader
        .take(limit)
        .read_to_end(&mut bytes)
        .map_err(|error| format!("read child input: {error}"))?;
    if bytes.len() > maximum {
        return Err(format!("child input exceeds {maximum}-byte protocol bound"));
    }
    String::from_utf8(bytes).map_err(|error| format!("child input is not UTF-8: {error}"))
}

fn load_independent(path: &Path, pointer: String) -> Result<claim::Independent, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(claim::Independent {
        receipt: serde_json::from_slice(&bytes).map_err(|e| format!("{}: {e}", path.display()))?,
        receipt_sha256: canonical::sha256_hex(&bytes),
        pointer,
    })
}

fn emit_claim(
    report: serde_json::Value,
    out: Option<PathBuf>,
    exit_code: bool,
) -> Result<ExitCode, String> {
    let problems = claim::check_problems(&claim::check_vs_rho(&report)?);
    let text = serde_json::to_string_pretty(&report).map_err(|e| e.to_string())? + "\n";
    match out {
        Some(o) => {
            std::fs::write(&o, &text).map_err(|e| format!("{}: {e}", o.display()))?;
            eprintln!(
                "claim {} sha256 {}",
                o.display(),
                canonical::sha256_hex(text.as_bytes())
            );
        }
        None => print!("{text}"),
    }
    eprintln!("{}", report["verdict"].as_str().unwrap_or(""));
    report_problems(&problems);
    if exit_code && !problems.is_empty() {
        return Ok(ExitCode::from(1));
    }
    Ok(ExitCode::SUCCESS)
}

/// `compare` with several `--dir`: the pairs of every session pooled.
#[allow(clippy::too_many_arguments)]
fn compare_pooled_cmd(
    dirs: &[PathBuf],
    a: &str,
    b: &str,
    has_b_dir: bool,
    save: bool,
    json: bool,
    opts: &compare::CompareOptions,
    weight: Option<f64>,
) -> Result<ExitCode, String> {
    if has_b_dir {
        return Err(
            "--b-dir takes one session; with several --dir every session holds both arms".into(),
        );
    }
    if save {
        return Err("--save writes into one session; keep a pooled comparison with --json".into());
    }
    let c = compare::compare_pooled(dirs, a, b, opts, weight)?;
    if json {
        print_json(&c)?;
        return Ok(ExitCode::SUCCESS);
    }
    println!("{}", c.verdict);
    if let Some(weight) = c.pricing_weight {
        println!("pricing weight: {weight} GAE per native operation");
    }
    if let Some(band) = &c.band {
        let r: Vec<String> = band
            .weights
            .iter()
            .zip(&band.ratio_b_over_a)
            .map(|(w, r)| match r {
                Some(r) => format!("w={w}: {r:.4}"),
                None => format!("w={w}: n/a"),
            })
            .collect();
        println!(
            "band ({} pairs, total cost): {}; {}",
            band.pairs,
            r.join(", "),
            band.order
        );
    }
    if let Some(cal) = &c.calibrated {
        match &cal.declined {
            Some(why) => println!("calibrated (pooled): declined: {why}"),
            None => println!(
                "calibrated (pooled, {}, w_cal {}..{}): {}; ranked at calibrated price: {}",
                cal.rule,
                cal.w_cal_min.unwrap_or(f64::NAN),
                cal.w_cal_max.unwrap_or(f64::NAN),
                cal.order_at
                    .iter()
                    .map(|(k, v)| format!("{k}: {v}"))
                    .collect::<Vec<_>>()
                    .join(", "),
                cal.ranked_at_calibrated_price
            ),
        }
    }
    for s in &c.sessions {
        println!(
            "  {} {} [{}]: {} pairs, {} workloads, ratio {}",
            s.session_id,
            s.dir,
            s.status,
            s.pairs,
            s.workloads,
            s.ratio_b_over_a
                .map(|r| format!("{r:.4}"))
                .unwrap_or_else(|| "n/a".into())
        );
    }
    println!("comparison id: {}", c.comparison_id);
    Ok(ExitCode::SUCCESS)
}

fn run(cli: Cli) -> Result<ExitCode, String> {
    match cli.cmd {
        Cmd::IsogenyCandidate(args) => isogeny_eval::candidate::run(&args)?,
        Cmd::IsogenyEvaluate {
            input,
            out,
            native_library,
            native_sha256,
            twist_scale,
            max_window,
            block,
            baby_window,
            projective_batch,
            lock,
        } => isogeny_eval::run(
            &input,
            &out,
            &native_library,
            &native_sha256,
            &twist_scale,
            max_window,
            block,
            baby_window,
            projective_batch,
            &lock,
        )?,
        Cmd::ScalarTiming {
            spec,
            out,
            batch,
            lock,
        } => scalar_timing::run(&spec, &out, batch, &lock)?,
        Cmd::EndpointPairs {
            dir,
            source_curve,
            destination_curve,
            arm,
            plan_only,
        } => {
            print_json(&endpoint_pairs::join(
                &dir,
                &source_curve,
                &destination_curve,
                &arm,
                plan_only,
            )?)?;
        }
        Cmd::RetainedChainStudy { phase, out } => retained_chain_study::run(&phase, &out)?,
        Cmd::DiagnosticPreflight {
            request,
            request_sha256,
        } => {
            let path = request.to_str().ok_or("request path must be UTF-8")?;
            print_json(
                &crypto_lib::cryptanalysis::ecbench::diagnostic_file_adapter::check_file(
                    path,
                    &request_sha256,
                )?,
            )?;
        }
        Cmd::Store(args) => crypto_lib::store::cli::run(&args)?,
        Cmd::Work {
            sessions,
            unit,
            counted,
            summary,
        } => {
            use std::io::Write;
            let v2 = match unit.as_deref() {
                None | Some(crypto_lib::cryptanalysis::bitops::UNIT) => false,
                Some(crypto_lib::cryptanalysis::bitops::UNIT_V2) => true,
                Some(u) => return Err(format!("no unit `{u}`; work knows bitop/v1 and bitop/v2")),
            };
            if v2 && summary {
                return Err(
                    "--summary is in bitop/v1 only; price the records in bitop/v2 one by one"
                        .into(),
                );
            }
            let stdout = std::io::stdout();
            let mut out = stdout.lock();
            if summary {
                let groups =
                    crypto_lib::cryptanalysis::ecbench::work::summarise(&sessions, counted)?;
                for g in groups {
                    writeln!(
                        out,
                        "{}",
                        serde_json::to_string(&g).map_err(|e| e.to_string())?
                    )
                    .map_err(|e| e.to_string())?;
                }
                return Ok(ExitCode::SUCCESS);
            }
            for dir in &sessions {
                let records = crypto_lib::cryptanalysis::ecbench::runner::read_records(dir)
                    .map_err(|e| format!("{}: {e}", dir.display()))?;
                for r in records {
                    if counted && !r.counts() {
                        continue;
                    }
                    let line = if v2 {
                        let line = crypto_lib::cryptanalysis::ecbench::work::work_line_v2(&r);
                        serde_json::to_string(&line).map_err(|e| e.to_string())?
                    } else {
                        let line = crypto_lib::cryptanalysis::ecbench::work::work_line(&r);
                        serde_json::to_string(&line).map_err(|e| e.to_string())?
                    };
                    writeln!(out, "{line}").map_err(|e| e.to_string())?;
                }
            }
        }
        Cmd::BitopVectors { unit } => match unit.as_deref() {
            None | Some(crypto_lib::cryptanalysis::bitops::UNIT) => {
                print_json(&crypto_lib::cryptanalysis::bitops::vectors())?
            }
            Some(crypto_lib::cryptanalysis::bitops::UNIT_V2) => {
                print_json(&crypto_lib::cryptanalysis::bitops::vectors_v2())?
            }
            Some(u) => {
                return Err(format!(
                    "no unit `{u}`; the vectors are bitop/v1 and bitop/v2"
                ))
            }
        },
        Cmd::Amortize {
            dir,
            arm,
            reference,
            limit_log2,
        } => {
            use crypto_lib::cryptanalysis::ecbench::work;
            // (curve, arm) -> (reusable, per-target) gates of each verified run.
            let mut by: std::collections::BTreeMap<(String, String), Vec<(f64, f64, bool)>> =
                Default::default();
            let mut log2_r: std::collections::BTreeMap<String, f64> = Default::default();
            let mut skipped_amortized = 0usize;
            for d in &dir {
                for r in crypto_lib::cryptanalysis::ecbench::runner::read_records(d)
                    .map_err(|e| format!("{}: {e}", d.display()))?
                {
                    if !r.counts() || (r.arm != arm && r.arm != reference) {
                        continue;
                    }
                    // A run whose factor-base logs came from a store paid
                    // no collection or linear algebra: its reusable share
                    // is missing, so it cannot enter a reusable +
                    // per-target split.  Counted, never averaged in.
                    if r.log_table_amortized() {
                        skipped_amortized += 1;
                        continue;
                    }
                    let w = match &r.work {
                        Some(w) if !w.reusable_bitops.is_empty() => w.clone(),
                        _ => work::price_record(&r)?,
                    };
                    let f = |s: &str| s.parse::<f64>().unwrap_or(f64::NAN);
                    log2_r.insert(
                        r.workload.curve.slug.clone(),
                        (r.workload.curve.r.to_f64()).log2(),
                    );
                    by.entry((r.workload.curve.slug.clone(), r.arm.clone()))
                        .or_default()
                        .push((f(&w.reusable_bitops), f(&w.per_target_bitops), w.complete));
                }
            }
            if skipped_amortized > 0 {
                eprintln!(
                    "ecbench amortize: skipped {skipped_amortized} record(s) whose factor-base logs came from a store (amortized, not cold)"
                );
            }
            let mean = |v: &[(f64, f64, bool)]| {
                let n = v.len() as f64;
                (
                    v.iter().map(|x| x.0).sum::<f64>() / n,
                    v.iter().map(|x| x.1).sum::<f64>() / n,
                    v.iter().all(|x| x.2),
                )
            };
            let mut rows = Vec::new();
            for (slug, lr) in &log2_r {
                let (Some(a), Some(b)) = (
                    by.get(&(slug.clone(), arm.clone())),
                    by.get(&(slug.clone(), reference.clone())),
                ) else {
                    continue;
                };
                let (ra, pa, ca) = mean(a);
                let (rb, pb, cb) = mean(b);
                let at = |t: u64| {
                    serde_json::json!({
                        "targets": t,
                        "arm_bitops": ra + t as f64 * pa,
                        "rho_bitops": rb + pb * work::batch_rho_factor(t),
                    })
                };
                let at_rows: Vec<serde_json::Value> = [1u64, 16, 256, 4096, 1 << 16, 1 << 20]
                    .into_iter()
                    .map(at)
                    .collect();
                rows.push(serde_json::json!({
                    "curve": slug,
                    "log2_r": lr,
                    "arm": {"runs": a.len(), "reusable_bitops": ra, "per_target_bitops": pa, "complete": ca},
                    "reference": {"runs": b.len(), "reusable_bitops": rb, "per_target_bitops": pb, "complete": cb},
                    "cold_ratio": (ra + pa) / (rb + pb),
                    "per_target_ratio": pa / pb,
                    "break_even_window": work::break_even_window(ra, pa, rb, pb, limit_log2),
                    "at": at_rows,
                }));
            }
            print_json(&serde_json::json!({
                "schema": "ecbench.amortize/v1",
                "unit": crypto_lib::cryptanalysis::bitops::UNIT,
                "arm": arm,
                "reference": reference,
                "model": "arm: reusable once + per_target each; rho: reusable once + per_target * sum_{k<T} C(2k,k)/4^k (Kuhn-Struik, no detection lag)",
                "curves": rows,
            }))?;
        }
        Cmd::Methods { json } => {
            if json {
                let v: Vec<_> = methods::registry()
                    .iter()
                    .map(|m| {
                        serde_json::json!({
                            "id": m.id, "family": m.family, "summary": m.summary, "entry": m.entry,
                            "applies": m.applies,
                            "params": m.params.iter().map(|p| serde_json::json!({
                                "name": p.name, "default": p.default, "help": p.help})).collect::<Vec<_>>(),
                        })
                    })
                    .collect();
                print_json(&v)?;
            } else {
                for m in methods::registry() {
                    println!("{:<22} {:<9} {}", m.id, m.family, m.summary);
                    for p in m.params {
                        println!(
                            "    {:<22} {:<18} {}",
                            p.name,
                            p.default
                                .map(|d| format!("default {d:?}"))
                                .unwrap_or_else(|| "REQUIRED".into()),
                            p.help
                        );
                    }
                }
            }
        }
        Cmd::Panel {
            phase,
            lane,
            family,
            runnable,
            json,
        } => {
            if let Some(value) = &family {
                if !["koblitz", "binary", "prime", "genus2"].contains(&value.as_str()) {
                    return Err(format!(
                        "panel family is koblitz, binary, prime, or genus2, not `{value}`"
                    ));
                }
            }
            let catalog = panel::catalog()?;
            if let Some(number) = phase {
                catalog
                    .phase(number)
                    .ok_or_else(|| format!("canonical panel has no phase {number}"))?;
            }
            if let Some(value) = &lane {
                catalog
                    .lane(value)
                    .ok_or_else(|| format!("canonical panel has no benchmark lane `{value}`"))?;
            }
            let lane_rows = catalog
                .phases
                .iter()
                .filter(|record| phase.is_none_or(|number| record.phase == number))
                .flat_map(|record| {
                    record
                        .lanes
                        .iter()
                        .filter(|entry| lane.as_deref().is_none_or(|value| entry.lane_id == value))
                        .map(move |entry| (record, entry))
                })
                .collect::<Vec<_>>();
            let show_source_cells = lane.as_deref().is_none_or(|value| {
                catalog
                    .lane(value)
                    .is_some_and(|definition| definition.curve_selector == "source_panel_cells")
            });
            let show_destination_cells = lane.as_deref().is_none_or(|value| {
                catalog.lane(value).is_some_and(|definition| {
                    definition.curve_selector == "registered_destination_cells"
                })
            });
            let show_transfer_routes = lane.as_deref().is_none_or(|value| {
                catalog.lane(value).is_some_and(|definition| {
                    definition.curve_selector == "registered_transfer_routes"
                })
            });
            let mut rows = Vec::new();
            let mut destination_rows = Vec::new();
            for record in &catalog.phases {
                if phase.is_some_and(|number| record.phase != number) {
                    continue;
                }
                if show_source_cells {
                    for cell in &record.curves {
                        if family.as_deref().is_some_and(|value| value != cell.family)
                            || (runnable && !cell.runnable())
                        {
                            continue;
                        }
                        rows.push((record, cell));
                    }
                }
                if show_destination_cells {
                    for cell in &record.destination_cells {
                        if family.as_deref().is_some_and(|value| value != cell.family)
                            || (runnable && !cell.runnable())
                        {
                            continue;
                        }
                        destination_rows.push((record, cell));
                    }
                }
            }
            let route_rows = catalog
                .transfer_routes
                .iter()
                .filter(|_| show_transfer_routes)
                .filter(|route| phase.is_none_or(|number| route.phase == number))
                .filter(|route| {
                    family.as_deref().is_none_or(|value| {
                        catalog
                            .cell(&route.source_cell)
                            .is_some_and(|(_, cell)| cell.family == value)
                    })
                })
                .collect::<Vec<_>>();
            if json {
                print_json(&serde_json::json!({
                    "schema": panel::PANEL_SCHEMA,
                    "source": panel::PANEL_SOURCE,
                    "size_metric": catalog.size_metric,
                    "gate_defaults": catalog.gate_defaults,
                    "lanes": lane_rows.iter().map(|(record, entry)| serde_json::json!({
                        "phase": record.phase,
                        "nominal_subgroup_bits": record.nominal_subgroup_bits,
                        "definition": catalog.lane(&entry.lane_id),
                        "admission": entry,
                    })).collect::<Vec<_>>(),
                    "cells": rows.iter().map(|(record, cell)| serde_json::json!({
                        "phase": record.phase,
                        "nominal_subgroup_bits": record.nominal_subgroup_bits,
                        "subgroup_bit_window": record.subgroup_bit_window,
                        "minimum_public_targets_per_curve": record.minimum_public_targets_per_curve,
                        "admission_state": record.admission_state,
                        "cell": cell,
                    })).collect::<Vec<_>>(),
                    "destinations": destination_rows.iter().map(|(record, cell)| serde_json::json!({
                        "phase": record.phase,
                        "nominal_subgroup_bits": record.nominal_subgroup_bits,
                        "subgroup_bit_window": record.subgroup_bit_window,
                        "minimum_public_targets_per_curve": record.minimum_public_targets_per_curve,
                        "admission_state": record.admission_state,
                        "cell": cell,
                    })).collect::<Vec<_>>(),
                    "transfer_routes": route_rows,
                }))?;
            } else {
                println!(
                    "canonical panel: subgroup bits = ceil(log2(r)); source {}",
                    panel::PANEL_SOURCE
                );
                println!("{:<5} {:<34} {:<22} blockers", "phase", "lane", "state");
                for (record, entry) in lane_rows {
                    println!(
                        "{:<5} {:<34} {:<22} {}",
                        record.phase,
                        entry.lane_id,
                        entry.admission_state,
                        if entry.blockers.is_empty() {
                            "-".to_string()
                        } else {
                            entry.blockers.join("; ")
                        }
                    );
                }
                if !rows.is_empty() {
                    println!();
                    println!("source cells");
                    println!(
                        "{:<5} {:<26} {:<8} {:>6} {:>6} {:<45} status",
                        "phase", "cell", "family", "r bits", "field", "identity"
                    );
                    for (record, cell) in rows {
                        let identity = cell
                            .identity
                            .icv1
                            .as_deref()
                            .or(cell.identity.external_name.as_deref())
                            .unwrap_or("-");
                        println!(
                            "{:<5} {:<26} {:<8} {:>6} {:>6} {:<45} {}",
                            record.phase,
                            cell.cell_id,
                            cell.family,
                            cell.size.subgroup_bits,
                            cell.size.field_bits_or_degree,
                            identity,
                            cell.ecbench.status
                        );
                    }
                }
                if !destination_rows.is_empty() {
                    println!();
                    println!("destination cells");
                    println!(
                        "{:<5} {:<26} {:<8} {:>6} {:>6} {:<45} status",
                        "phase", "cell", "family", "r bits", "field", "identity"
                    );
                    for (record, cell) in destination_rows {
                        let identity = cell
                            .identity
                            .icv1
                            .as_deref()
                            .or(cell.identity.external_name.as_deref())
                            .unwrap_or("-");
                        println!(
                            "{:<5} {:<26} {:<8} {:>6} {:>6} {:<45} {}",
                            record.phase,
                            cell.cell_id,
                            cell.family,
                            cell.size.subgroup_bits,
                            cell.size.field_bits_or_degree,
                            identity,
                            cell.ecbench.status
                        );
                    }
                }
                if !route_rows.is_empty() {
                    println!();
                    println!("transfer routes");
                    println!(
                        "{:<5} {:<27} {:<14} {:>6} {:<28} destination methods / controls",
                        "phase", "route", "source", "degree", "source reference"
                    );
                    for route in route_rows {
                        println!(
                            "{:<5} {:<27} {:<14} {:>6} {:<28} {}",
                            route.phase,
                            route.route_id,
                            route.source_cell,
                            route.map_degree,
                            route.source_reference,
                            route
                                .destination_methods
                                .iter()
                                .chain(route.destination_controls.iter())
                                .cloned()
                                .collect::<Vec<_>>()
                                .join(",")
                        );
                    }
                }
            }
        }
        Cmd::Optimize(args) => match args.action {
            OptimizeAction::Inventory { json } => {
                if json {
                    print_json(&optimization::inventory_json()?)?;
                } else {
                    let profiles = optimization::profiles()?;
                    println!(
                        "{:<43} {:<20} {:<21} {:>5}",
                        "method", "search", "claim scope", "knobs"
                    );
                    for p in profiles {
                        let knobs = p
                            .parameters
                            .iter()
                            .filter(|parameter| parameter.role == optimization::ParameterRole::Knob)
                            .count();
                        println!(
                            "{:<43} {:<20?} {:<21?} {:>5}",
                            p.id, p.strategy, p.claim_scope, knobs
                        );
                    }
                    println!(
                        "\nUse `ecbench optimize inventory --json` for parameter roles and nested solvers/engines."
                    );
                }
            }
            OptimizeAction::Audit {
                development,
                holdout,
                require_all,
            } => {
                let report = optimization::audit_campaign(&development, &holdout, require_all)?;
                let admissible = report["admissible"].as_bool().unwrap_or(false);
                print_json(&report)?;
                if !admissible {
                    return Ok(ExitCode::from(1));
                }
            }
        },
        Cmd::PriceUnits { curve, reps } => {
            let mut rows = serde_json::Map::new();
            for c in &curve {
                let (a, n) = c
                    .split_once(':')
                    .ok_or_else(|| format!("curve `{c}` is not a:n"))?;
                let a: u8 = a.parse().map_err(|_| format!("bad a in `{c}`"))?;
                let n: u32 = n.parse().map_err(|_| format!("bad n in `{c}`"))?;
                let cs = workload::CurveSpec::Koblitz { a, n };
                let inst = cs.build()?;
                let slug = inst.facts(&cs).slug;
                let workload::Instance::Binary(bi) = &inst else {
                    return Err(format!("{c}: not a one-word binary instance"));
                };
                eprintln!("measuring {slug}");
                rows.insert(slug, full_price::measure(bi, reps)?);
            }
            print_json(&serde_json::json!({
                "host": host::capture()?.stable,
                "curves": rows,
            }))?;
        }
        Cmd::WordramPrices { curve } => {
            let mut rows = serde_json::Map::new();
            for c in &curve {
                let (a, n) = c
                    .split_once(':')
                    .ok_or_else(|| format!("curve `{c}` is not a:n"))?;
                let a: u8 = a.parse().map_err(|_| format!("bad a in `{c}`"))?;
                let n: u32 = n.parse().map_err(|_| format!("bad n in `{c}`"))?;
                let cs = workload::CurveSpec::Koblitz { a, n };
                let facts = cs.build()?.facts(&cs);
                rows.insert(facts.slug.clone(), wordram_price::describe_curve(&facts)?);
            }
            print_json(&serde_json::json!({ "curves": rows }))?;
        }
        Cmd::Sentinels { cmd } => {
            use crypto_lib::cryptanalysis::ecbench::sentinels;
            match cmd {
                SentinelCmd::Scan { dir, label, keep } => {
                    let label = label.unwrap_or_else(|| dir.display().to_string());
                    for c in sentinels::scan_session(&dir, &label, keep)? {
                        println!("{}", serde_json::to_string(&c).map_err(|e| e.to_string())?);
                    }
                }
                SentinelCmd::Build {
                    list,
                    candidates,
                    out,
                    per_method,
                    previous,
                    known_failure,
                } => {
                    let mut known: Vec<sentinels::KnownFailure> = match previous {
                        Some(p) => {
                            serde_json::from_str::<sentinels::Manifest>(&read(&p)?)
                                .map_err(|e| format!("{}: {e}", p.display()))?
                                .known_failures
                        }
                        None => Vec::new(),
                    };
                    for k in &known_failure {
                        let mut it = k.splitn(3, ':');
                        let (Some(session), Some(seq), Some(reason)) =
                            (it.next(), it.next(), it.next())
                        else {
                            return Err(format!("--known-failure {k}: want SESSION:SEQ:REASON"));
                        };
                        known.push(sentinels::KnownFailure {
                            session: session.to_string(),
                            seq: seq
                                .parse()
                                .map_err(|e| format!("--known-failure {k}: {e}"))?,
                            reason: reason.to_string(),
                        });
                    }
                    let list_text = read(&list)?;
                    let (plans, _, skipped) = sentinels::load_sessions(Path::new("."), &list_text)?;
                    let methods = plans
                        .iter()
                        .flat_map(|p| p.methods.iter().cloned())
                        .collect();
                    let mut cs = Vec::new();
                    for f in &candidates {
                        for line in read(f)?.lines().filter(|l| !l.trim().is_empty()) {
                            cs.push(
                                serde_json::from_str::<sentinels::Candidate>(line)
                                    .map_err(|e| format!("{}: {e}", f.display()))?,
                            );
                        }
                    }
                    let man = sentinels::build(&methods, &cs, per_method, &known);
                    let text =
                        serde_json::to_string_pretty(&man).map_err(|e| e.to_string())? + "\n";
                    std::fs::write(&out, text).map_err(|e| format!("{}: {e}", out.display()))?;
                    eprintln!(
                        "{} sentinels over {} method ids ({} unreplayable); {} sessions without a spec skipped",
                        man.sentinels.len(),
                        methods_len(&man),
                        man.unreplayable.len(),
                        skipped.len()
                    );
                }
                SentinelCmd::Check { list, manifest } => {
                    let man: sentinels::Manifest = serde_json::from_str(&read(&manifest)?)
                        .map_err(|e| format!("{}: {e}", manifest.display()))?;
                    let (plans, ids, skipped) =
                        sentinels::load_sessions(Path::new("."), &read(&list)?)?;
                    let problems = sentinels::check(&man, &plans, &ids);
                    for p in &problems {
                        eprintln!("problem: {p}");
                    }
                    eprintln!(
                        "replay sentinels {}: {} sentinels, {} unreplayable, {} planned sessions, {} without a spec",
                        if problems.is_empty() { "OK" } else { "FAILED" },
                        man.sentinels.len(),
                        man.unreplayable.len(),
                        plans.len(),
                        skipped.len()
                    );
                    if !problems.is_empty() {
                        std::process::exit(1);
                    }
                }
                SentinelCmd::Plan { manifest } => {
                    let man: sentinels::Manifest = serde_json::from_str(&read(&manifest)?)
                        .map_err(|e| format!("{}: {e}", manifest.display()))?;
                    let mut by: std::collections::BTreeMap<&str, Vec<u64>> = Default::default();
                    for s in &man.sentinels {
                        by.entry(&s.session).or_default().push(s.seq);
                    }
                    for (session, mut seqs) in by {
                        seqs.sort_unstable();
                        let seqs: Vec<String> = seqs.iter().map(u64::to_string).collect();
                        println!("{session}\t{}", seqs.join(","));
                    }
                }
            }
        }
        Cmd::Trend {
            compare,
            beta,
            gamma,
        } => {
            let mut docs = Vec::new();
            let mut inputs = Vec::new();
            for p in &compare {
                let text = read(p)?;
                inputs.push(serde_json::json!({
                    "path": p.display().to_string(),
                    "sha256": canonical::sha256_hex(text.as_bytes()),
                }));
                docs.push(
                    serde_json::from_str(&text).map_err(|e| format!("{}: {e}", p.display()))?,
                );
            }
            let pts = trend::points(&docs)?;
            let fits = trend::fits(&pts, beta, gamma);
            print_json(&serde_json::json!({
                "schema": "ecbench.trend/v1",
                "inputs": inputs,
                "points": pts,
                "fits": fits,
            }))?;
        }
        Cmd::Host { json } => {
            host::pin_binary_hash();
            let c = host::capture()?;
            if json {
                print_json(&c)?;
            } else {
                let s = &c.stable;
                println!("env class   {}", c.env_class_id);
                println!(
                    "cpu         {} ({} logical, {:?} cores, {} NUMA nodes)",
                    s.cpu_model.as_deref().unwrap_or("?"),
                    s.logical_cpus,
                    s.physical_cores,
                    s.numa_nodes
                );
                println!("features    {}", s.features.join(" "));
                println!(
                    "os          {} {} {}",
                    s.os,
                    s.arch,
                    s.kernel_release.as_deref().unwrap_or("")
                );
                println!("virtual     {:?}", host::is_virtual(s));
                println!(
                    "binary      {}",
                    c.build.binary_sha256.as_deref().unwrap_or("?")
                );
                println!(
                    "commit      {} (dirty: {:?}, source: {})",
                    c.build.git_commit.as_deref().unwrap_or("?"),
                    c.build.git_dirty,
                    c.build.git_commit_source.as_deref().unwrap_or("?")
                );
                if c.build.runtime_git_commit != c.build.git_commit {
                    println!(
                        "runtime git {} (dirty: {:?}; diagnostic only)",
                        c.build.runtime_git_commit.as_deref().unwrap_or("none"),
                        c.build.runtime_git_dirty
                    );
                }
                if c.build.debug_assertions {
                    println!(
                        "note        debug build: operation counts are valid, wall time is not"
                    );
                }
                if !s.perf_levels.is_empty() {
                    println!(
                        "note        heterogeneous cores {:?}: no affinity control, runs earn L0",
                        s.perf_levels.iter().map(|l| &l.name).collect::<Vec<_>>()
                    );
                }
            }
        }
        Cmd::Plan {
            spec: path,
            json,
            doc,
            replay,
        } => {
            let text = read(&path)?;
            let parsed = spec::Spec::from_json(&text)?;
            let p = if replay {
                spec::plan(parsed)?
            } else {
                spec::plan_for_new_run(parsed)?
            };
            for w in &p.warnings {
                eprintln!("ecbench: warning: {w}");
            }
            if doc {
                print_json(&runner::PlanDoc {
                    schema: "ecbench.plan/v1".into(),
                    spec_id: p.spec_id.clone(),
                    curve_policy: p.spec.curve_policy.clone(),
                    arms: p.arms.clone(),
                    workloads: p.workloads.clone(),
                    executions: p.executions.clone(),
                })?;
            } else if json {
                print_json(&serde_json::json!({
                    "spec_id": p.spec_id, "spec_sha256": p.spec_sha256,
                    "arms": p.arms, "workloads": p.workloads, "executions": p.executions.len(),
                }))?;
            } else {
                println!(
                    "spec {} ({}): {} executions",
                    p.spec_id,
                    p.spec.label,
                    p.executions.len()
                );
                for a in &p.arms {
                    println!(
                        "  arm {:<16} {:<10} {} {} {:?}",
                        a.name,
                        format!("{:?}", a.role).to_lowercase(),
                        a.method.method_id,
                        a.method.id,
                        a.method.params
                    );
                }
                for w in &p.workloads {
                    println!(
                        "  workload {} {} r=2^{:.2} A={} registered={} ec1={}",
                        w.workload_id,
                        w.curve.slug,
                        (w.curve.r.to_f64()).log2(),
                        w.curve.automorphisms_available,
                        w.curve.registered,
                        w.curve.ec1.as_deref().unwrap_or("-")
                    );
                }
                let unregistered: Vec<_> = p
                    .workloads
                    .iter()
                    // A Jacobian (`jcv1-…`) has no ICV1 identity and no
                    // registry entry to make; only elliptic slugs count.
                    .filter(|w| !w.curve.registered && w.curve.slug.starts_with("icv1-"))
                    .map(|w| &w.curve.slug)
                    .collect();
                if !unregistered.is_empty() {
                    println!("note: {} slug(s) are not in docs/curves/registry.json; register before citing them in prose (AGENTS.md §11)", unregistered.len());
                }
            }
        }
        Cmd::Run {
            diagnostic_launch,
            w_cal,
            w_cal_method,
            w_cal_host,
            spec: path,
            allow_legacy_spec,
            out,
            cpus,
            lock,
            wait,
            allow_busy,
            settle,
            max_other_cpu,
            max_psi,
            quiet,
        } => {
            // Hash the running binary before anything slow (planning can
            // take minutes): a rebuild meanwhile cannot null or swap it.
            host::pin_binary_hash();
            let text = read(&path)?;
            let parsed = spec::Spec::from_json(&text)?;
            if !allow_legacy_spec {
                parsed.require_current_curve_policy()?;
            } else if parsed.curve_policy.is_legacy() {
                eprintln!(
                    "ecbench: warning: reproducing a legacy v1 spec; this session is not canonical-panel claim evidence"
                );
            }
            let out = PathBuf::from(isolab::expand_env(&out)?);
            let mut req = isolation::CpuRequest::parse(&cpus)?;
            if req == isolation::CpuRequest::Auto && isolation::topology().cpus.is_empty() {
                eprintln!("ecbench: no CPU topology on this OS; running with --cpus none (every run is recorded at L0, operation counts unaffected)");
                req = isolation::CpuRequest::None;
            }
            let w_cal = wcal_from_flags(w_cal, w_cal_method, w_cal_host)?;
            let opts = runner::RunOptions {
                w_cal,
                diagnostic_launch: diagnostic_launch
                    .as_deref()
                    .map(crypto_lib::cryptanalysis::ecbench::diagnostic_launch::DiagnosticLaunch::load)
                    .transpose()?,
                cpus: req,
                lock_path: lock,
                wait_for_lock: wait,
                allow_busy,
                thresholds: isolation::Thresholds {
                    settle_seconds: settle,
                    max_other_cpu,
                    max_psi,
                    ..Default::default()
                },
                // On Linux each child execs this very binary through
                // /proc/self/exe, so a rebuild mid-session cannot swap it.
                exe: if cfg!(target_os = "linux") {
                    PathBuf::from("/proc/self/exe")
                } else {
                    std::env::current_exe().map_err(|e| e.to_string())?
                },
            };
            let result = runner::run_session(&text, &out, opts, |line| {
                if !quiet {
                    // A closed stderr must not panic a running session.
                    let _ = writeln!(std::io::stderr(), "{line}");
                }
            });
            let s = match result {
                Ok(s) => s,
                Err(e) => {
                    let _ = writeln!(std::io::stderr(), "ecbench: {e}");
                    // 128 + signal, the shell's convention, when interrupted.
                    let code = signals::interrupted().map(|sig| 128 + sig).unwrap_or(2);
                    return Ok(ExitCode::from(code.clamp(1, 255) as u8));
                }
            };
            let _ = writeln!(
                std::io::stderr(),
                "session {} {} -> {} ({} records: {:?})",
                s.session_id,
                s.status,
                out.display(),
                s.records_written,
                s.status_counts
            );
        }
        Cmd::Exec => {
            let stdin = std::io::stdin();
            let input = read_child_input(stdin.lock())?;
            let out = record::child_main(&input);
            println!(
                "{}",
                serde_json::to_string(&out).map_err(|e| e.to_string())?
            );
        }
        Cmd::ProfileInput { spec: path, seq } => {
            print_json(&profile_input(&path, seq)?)?;
        }
        Cmd::AuditIr {
            spec: path,
            seq,
            out,
        } => {
            std::fs::create_dir_all(&out).map_err(|e| format!("{}: {e}", out.display()))?;
            let me = std::env::current_exe().map_err(|e| e.to_string())?;
            for s in seq {
                let line = audit_ir_one(&me, &path, s, &out)?;
                println!(
                    "{}",
                    serde_json::to_string(&line).map_err(|e| e.to_string())?
                );
            }
        }
        Cmd::CallgrindIr { prefix } => {
            print_json(&callgrind::solve_ir(&prefix)?)?;
        }
        Cmd::CallgrindOnlineIr { prefix } => {
            print_json(&callgrind::online_ir(&prefix)?)?;
        }
        Cmd::Verify {
            dir,
            replay,
            replay_all,
            replay_seed,
            replay_seq,
            allow_interrupted,
            out,
            exit_code: _,
        } => {
            let dir = PathBuf::from(isolab::expand_env(&dir)?);
            let rep = audit::audit_opts(
                &dir,
                &audit::AuditOptions {
                    replay: if replay_all {
                        audit::REPLAY_ALL
                    } else {
                        replay
                    },
                    replay_seed,
                    replay_seqs: replay_seq,
                    allow_interrupted,
                },
            )?;
            let text = serde_json::to_string_pretty(&rep).map_err(|e| e.to_string())? + "\n";
            if let Some(o) = out {
                std::fs::write(&o, &text).map_err(|e| format!("{}: {e}", o.display()))?;
                eprintln!("receipt sha256 {}", canonical::sha256_hex(text.as_bytes()));
            }
            print!("{text}");
            for w in &rep.warnings {
                eprintln!("warning: {w}");
            }
            if let Some(seed) = rep.replay_seed {
                eprintln!(
                    "replay seed {seed} ({} eligible runs)",
                    rep.replay_candidates.unwrap_or(0)
                );
            }
            eprintln!(
                "audit {}: {} records, {} verified, {} replays reproduced, {} problems",
                if rep.ok { "OK" } else { "FAILED" },
                rep.records,
                rep.verified_records,
                rep.replays.iter().filter(|r| r.reproduced).count(),
                rep.problems.len()
            );
            for problem in rep.problems.iter().take(20) {
                eprintln!("problem: {problem}");
            }
            if rep.records_bound == Some(false) && rep.interruption.is_some() {
                eprintln!(
                    "warning: interruption {}: records_bound false (no records hash binds \
                     records.jsonl); this session must not be cited as complete",
                    rep.interruption.as_deref().unwrap_or("")
                );
            }
            if rep.exit_status() != 0 {
                return Ok(ExitCode::from(rep.exit_status()));
            }
        }
        Cmd::GpuStage {
            binary,
            out,
            mode,
            timeout_seconds,
            lock,
            wait,
            gpu_args,
        } => {
            let receipt = gpu::run(&gpu::GpuOptions {
                binary,
                out: out.clone(),
                mode,
                args: gpu_args,
                timeout_seconds,
                lock_path: lock,
                wait_for_lock: wait,
            })?;
            print_json(&receipt)?;
            if receipt.status != "stage_completed" {
                eprintln!("GPU stage {}: see {}", receipt.status, out.display());
                return Ok(ExitCode::from(1));
            }
        }
        Cmd::GpuMatch {
            binary,
            workload,
            out,
            timeout_seconds,
            telemetry_binary,
            lock,
            wait,
            cpu_record,
            gpu_args,
        } => {
            let receipt = gpu::run_match(&gpu::GpuMatchOptions {
                binary,
                workload,
                out,
                timeout_seconds,
                telemetry_binary,
                cpu_record,
                args: gpu_args,
                lock_path: lock,
                wait_for_lock: wait,
            })?;
            print_json(&receipt)?;
            if receipt.status != "verified" {
                return Ok(ExitCode::from(1));
            }
        }
        Cmd::GpuMatchVerify { dir } => {
            let issues = gpu::audit_match(&dir)?;
            print_json(&serde_json::json!({
                "schema": "ecbench.gpu_match_audit/v1",
                "valid": issues.is_empty(),
                "issues": issues,
            }))?;
            if !issues.is_empty() {
                return Ok(ExitCode::from(1));
            }
        }
        Cmd::Calibrate {
            quiet,
            contended,
            out,
        } => {
            let report = calibration::evaluate(&quiet, &contended)?;
            let bytes = serde_json::to_vec_pretty(&report).map_err(|e| e.to_string())?;
            std::fs::write(&out, bytes).map_err(|e| e.to_string())?;
            print_json(&report)?;
        }
        Cmd::Compare {
            dir,
            a,
            b,
            b_dir,
            resamples,
            seed,
            weight,
            save,
            json,
            allow_interrupted,
            price_table_work: _,
            no_price_table_work,
            unit,
            w_cal,
        } => {
            let w_cal = w_cal.get()?;
            let bitop = match unit.as_deref() {
                None => false,
                Some("bitop/v1") => true,
                Some(u) => return Err(format!("no unit `{u}`; compare knows bitop/v1")),
            };
            if bitop && dir.len() > 1 {
                return Err("--unit bitop/v1 compares one session (one --dir)".into());
            }
            let opts = compare::CompareOptions {
                resamples,
                seed,
                allow_interrupted,
                pricing: crypto_lib::cryptanalysis::ecbench::band::Pricing {
                    table_work: !no_price_table_work,
                },
                bitop,
                w_cal,
            };
            if dir.len() > 1 {
                return compare_pooled_cmd(
                    &dir,
                    &a,
                    &b,
                    b_dir.is_some(),
                    save,
                    json,
                    &opts,
                    weight,
                );
            }
            let dir = dir.into_iter().next().ok_or("--dir is required")?;
            let c = compare::compare_weighted_with(&dir, &a, b_dir.as_deref(), &b, &opts, weight)?;
            if save {
                let d = dir.join("comparisons");
                std::fs::create_dir_all(&d).map_err(|e| e.to_string())?;
                // The plain `a__b.json` name is pinned to the unweighted
                // pre-2026-11-08 reading, which every comparison saved
                // before that date is; a weighted or table-work-priced
                // comparison (the default since then) carries its id, so a
                // new reading never overwrites an old file.
                let suffix = if c.pricing_weight.is_some()
                    || !c.priced_table_work.is_empty()
                    || c.ops.unit == "bitop/v1"
                {
                    format!("__{}", c.comparison_id)
                } else {
                    String::new()
                };
                let f = d.join(format!("{a}__{b}{suffix}.json"));
                std::fs::write(
                    &f,
                    serde_json::to_string_pretty(&c).map_err(|e| e.to_string())? + "\n",
                )
                .map_err(|e| e.to_string())?;
                eprintln!("saved {}", f.display());
            }
            if json {
                print_json(&c)?;
            } else {
                println!("{}", c.verdict);
                if let Some(weight) = c.pricing_weight {
                    println!("pricing weight: {weight} GAE per native operation");
                }
                if c.priced_table_work.is_empty() {
                    println!(
                        "table work listed, not priced: the pre-2026-11-08 reading (--no-price-table-work)"
                    );
                } else {
                    println!(
                        "table work priced with the unpriced counters (the default since 2026-11-08): {}",
                        c.priced_table_work.join(", ")
                    );
                }
                if let Some(q) = &c.quality {
                    println!(
                        "measurement quality: {} / 100; paired attempts {}, verified {}, admitted {}; levels {:?}; p95 foreign busy {}%, p95 run queue {}%",
                        q.score.map(|n| n.to_string()).unwrap_or_else(|| "unavailable".into()),
                        q.paired_attempts,
                        q.verified_pairs,
                        q.admitted_pairs,
                        q.levels,
                        q.p95_foreign_busy_percent.map(|n| format!("{n:.2}")).unwrap_or_else(|| "unknown".into()),
                        q.p95_run_queue_percent.map(|n| format!("{n:.2}")).unwrap_or_else(|| "unknown".into()),
                    );
                    if !q.notes.is_empty() {
                        println!("quality notes: {}", q.notes.join("; "));
                    }
                }
                for arm in [&c.a, &c.b] {
                    let tail = arm
                        .tail
                        .as_ref()
                        .map(|t| {
                            format!(
                                "max/median S {}, top run {:.0}% of total{}",
                                t.max_over_median
                                    .map(|x| format!("{x:.2}"))
                                    .unwrap_or_else(|| "n/a".into()),
                                100.0 * t.top_run_share,
                                if t.heavy_tail {
                                    " (heavy tail; more runs needed)"
                                } else {
                                    ""
                                }
                            )
                        })
                        .unwrap_or_else(|| "no verified runs".into());
                    let unpriced = if arm.unpriced_counts.is_empty() {
                        "none".to_string()
                    } else {
                        arm.unpriced_counts
                            .iter()
                            .map(|(k, v)| {
                                format!(
                                    "{k}={}",
                                    v.map(|n| n.to_string())
                                        .unwrap_or_else(|| "uncounted".into())
                                )
                            })
                            .collect::<Vec<_>>()
                            .join(", ")
                    };
                    let table_work = if arm.table_work_counts.is_empty() {
                        "none".to_string()
                    } else {
                        arm.table_work_counts
                            .iter()
                            .map(|(k, v)| format!("{k}={v}"))
                            .collect::<Vec<_>>()
                            .join(", ")
                    };
                    println!(
                        "arm {}: verified {}/{} ({} censored); {}; unpriced: {}; table work ({}): {}",
                        arm.arm,
                        arm.verified,
                        arm.measured,
                        arm.censored,
                        tail,
                        unpriced,
                        if c.priced_table_work.is_empty() {
                            "listed, not priced"
                        } else {
                            "priced"
                        },
                        table_work
                    );
                }
                let o = |v: Option<f64>| v.map(|x| format!("{x:.4}")).unwrap_or_else(|| "–".into());
                let ci = |v: Option<(f64, f64)>| {
                    v.map(|(l, h)| format!("[{l:.4}, {h:.4}]"))
                        .unwrap_or_else(|| "–".into())
                };
                println!("| curve | log2 r | workloads | {b} / {a} | 95% interval | interval |");
                println!("|---|---:|---:|---:|---|---|");
                for k in &c.curves {
                    println!(
                        "| {} | {:.2} | {} | {} | {} | {} |",
                        k.slug,
                        k.log2_r,
                        k.workloads,
                        o(k.ratio_b_over_a),
                        ci(k.ci95),
                        k.ci_method
                    );
                }
                println!();
                println!("| workload | curve | log2 r | {a} mean S | {b} mean S | ratio |");
                println!("|---|---|---:|---:|---:|---:|");
                for w in &c.workloads {
                    println!(
                        "| {} | {} | {:.2} | {} | {} | {} |",
                        w.workload_id,
                        w.slug,
                        (w.r.to_f64()).log2(),
                        o(w.a_mean_s),
                        o(w.b_mean_s),
                        o(w.ratio_b_over_a)
                    );
                }
            }
        }
        Cmd::Table { dir, reference } => table(&dir, reference.as_deref())?,
        Cmd::Band {
            dir,
            weights,
            json,
            ranks,
            price_table_work: _,
            no_price_table_work,
            w_cal,
            w_cal_method,
            w_cal_host,
        } => {
            // The flags override; without them the sessions' own w_cal is read.
            let wcal = match wcal_from_flags(w_cal, w_cal_method, w_cal_host)? {
                Some(w) => Some(w),
                None => runner::shared_wcal(&dir)?,
            };
            band_cmd(
                &dir,
                &weights,
                json.as_deref(),
                ranks,
                !no_price_table_work,
                wcal.as_ref(),
            )?
        }
        Cmd::Wcal {
            p,
            a,
            b,
            rounds,
            ops,
            host,
            session,
        } => {
            let m = crypto_lib::cryptanalysis::ecbench::wcal::measure(p, a, b, rounds, ops)?;
            let w = m.to_wcal(&host);
            let doc = serde_json::json!({
                    "schema": "ecbench.wcal/v1",
                    "w_cal": w.w_cal, "method": w.method, "host": w.host,
                    "curve": {"p": p, "a": a, "b": b},
                    "rounds": m.rounds, "ops_per_round": m.ops_per_round,
                    "mul_ns": m.mul_ns, "add_ns": m.add_ns,
                    "mul_spread": m.mul_spread, "add_spread": m.add_spread,
                    "note": "wall-clock minimum of N rounds, same process; not perf-ipc",
            });
            if let Some(d) = session {
                let f = d.join(runner::WCAL_SIDECAR);
                if f.exists() {
                    return Err(format!("{} exists; not overwriting", f.display()));
                }
                std::fs::write(
                    &f,
                    serde_json::to_string_pretty(&doc).map_err(|e| e.to_string())? + "\n",
                )
                .map_err(|e| format!("{}: {e}", f.display()))?;
                eprintln!("attached w_cal to {}", f.display());
            }
            println!("{doc}");
        }
        Cmd::Resources { dir, out } => {
            let report = resources::session(&dir)?;
            if let Some(path) = out {
                std::fs::write(
                    &path,
                    serde_json::to_string_pretty(&report).map_err(|e| e.to_string())? + "\n",
                )
                .map_err(|e| format!("{}: {e}", path.display()))?;
                eprintln!("saved {}", path.display());
            } else {
                print_json(&report)?;
            }
        }
        Cmd::Fb {
            curve,
            factor_base,
            out,
        } => {
            let spec: workload::CurveSpec =
                serde_json::from_str(&curve).map_err(|e| format!("--curve: {e}"))?;
            let dump = methods::dump_factor_base(&spec, &factor_base)?;
            let text = serde_json::to_string_pretty(&dump).map_err(|e| e.to_string())? + "\n";
            match out {
                Some(p) => {
                    std::fs::write(&p, &text).map_err(|e| e.to_string())?;
                    eprintln!(
                        "{} on {}: {} points, {} columns -> {}",
                        dump.factor_base.fb_id,
                        dump.curve.slug,
                        dump.factor_base.signed_points,
                        dump.factor_base.columns,
                        p.display()
                    );
                }
                None => print!("{text}"),
            }
        }
        Cmd::Fbm {
            curve,
            factor_base,
            oracle,
            solver,
            linalg,
            instrument,
            out,
        } => {
            let spec: workload::CurveSpec =
                serde_json::from_str(&curve).map_err(|e| format!("--curve: {e}"))?;
            let dump = methods::dump_factor_base(&spec, &factor_base)?;
            let cfg = fbm::FactorBaseMeasurementConfig {
                schema: fbm::FBM_SCHEMA.into(),
                curve: dump.curve.slug.clone(),
                fb_id: dump.factor_base.fb_id.clone(),
                fb_sha256: dump.factor_base.fb_sha256.clone(),
                family: dump.factor_base.family.clone(),
                fb_params: dump.factor_base.params.clone(),
                oracle,
                solver,
                linalg,
                instrument,
            };
            let sealed = cfg.seal()?;
            let text = serde_json::to_string_pretty(&sealed).map_err(|e| e.to_string())? + "\n";
            match out {
                Some(p) => {
                    std::fs::write(&p, &text).map_err(|e| e.to_string())?;
                    eprintln!(
                        "{} = {} × {} × oracle={} -> {}",
                        sealed.fbm_id,
                        sealed.config.curve,
                        sealed.config.fb_id,
                        sealed.config.oracle,
                        p.display()
                    );
                }
                None => print!("{text}"),
            }
        }
        Cmd::Claim { cmd } => match cmd {
            ClaimCmd::Build {
                dir,
                ic,
                rho,
                workload,
                round,
                allow_legacy_spec,
                independent_receipt,
                pointer,
                out,
                exit_code,
            } => {
                let independent = match (independent_receipt, pointer) {
                    (Some(p), Some(pointer)) => Some(load_independent(&p, pointer)?),
                    _ => None,
                };
                let report = claim::build(
                    &dir,
                    &ic,
                    &rho,
                    &workload,
                    round,
                    independent.as_ref(),
                    allow_legacy_spec,
                )?;
                return emit_claim(report, out, exit_code);
            }
            ClaimCmd::Attach {
                dir,
                ic,
                rho,
                workload,
                round,
                allow_legacy_spec,
                base_report,
                independent_receipt,
                pointer,
                out,
                exit_code,
            } => {
                let original: serde_json::Value = serde_json::from_str(&read(&base_report)?)
                    .map_err(|e| format!("{}: {e}", base_report.display()))?;
                let independent = load_independent(&independent_receipt, pointer)?;
                let report = claim::attach_independent(
                    &dir,
                    &ic,
                    &rho,
                    &workload,
                    round,
                    &original,
                    &independent,
                    allow_legacy_spec,
                )?;
                return emit_claim(report, out, exit_code);
            }
            ClaimCmd::Check { report } => {
                let v: serde_json::Value = serde_json::from_str(&read(&report)?)
                    .map_err(|e| format!("{}: {e}", report.display()))?;
                let check = claim::check_vs_rho(&v)?;
                print_json(&check)?;
                let problems = claim::check_problems(&check);
                report_problems(&problems);
                if !problems.is_empty() {
                    return Ok(ExitCode::from(1));
                }
            }
        },
        Cmd::Db { cmd } => match cmd {
            DbCmd::Schema => print!("{}", db::SCHEMA_SQL),
            DbCmd::Sql { paths } => {
                // `store:NAME` and `sha256:DIGEST` fetch (and verify) the
                // object first, so stored factor-base dumps load as they are.
                let resolved: Vec<PathBuf> = paths
                    .iter()
                    .map(|p| crypto_lib::store::resolve_path(p))
                    .collect::<Result<_, _>>()?;
                let refs: Vec<&Path> = resolved.iter().map(|p| p.as_path()).collect();
                let batch = db::sql_batch(&refs);
                print!("{}", batch.sql);
                // A refused path (tampered, unreadable, not ecbench) loads
                // nothing and does not stop the rest; the exit status says
                // the load was not complete.
                for (path, why) in &batch.refused {
                    eprintln!("db sql: skipped {}: {why}", path.display());
                }
                if !batch.refused.is_empty() {
                    eprintln!(
                        "db sql: {} of {} paths were skipped; the SQL above omits them",
                        batch.refused.len(),
                        refs.len()
                    );
                    return Ok(ExitCode::from(1));
                }
            }
        },
        Cmd::IsolabJob {
            spec: path,
            allow_legacy_spec,
            binary,
            git_url,
            commit,
            pool,
            cpus,
            memory_mb,
            image,
            policy,
            timeout_seconds,
        } => {
            let text = read(&path)?;
            let p = spec::plan_for_new_run(spec::Spec::from_json(&text)?)?;
            let delivery = match (binary, git_url, commit) {
                (Some(b), None, None) => isolab::Delivery::Binary { path: b },
                (None, Some(url), Some(commit)) => isolab::Delivery::Source { url, commit },
                _ => return Err("pass --binary PATH, or --git-url URL --commit SHA".into()),
            };
            let job = isolab::job(
                &p,
                &text,
                &isolab::JobOptions {
                    pool,
                    delivery,
                    cpus,
                    memory_mb,
                    image,
                    timeout_seconds,
                    policy,
                    allow_legacy_spec,
                },
            )?;
            print_json(&job)?;
        }
        Cmd::Bound { cmd } => match cmd {
            BoundCmd::Fit {
                dir,
                arm,
                tier,
                curve,
                audit,
                label,
                notes,
                root,
                resamples,
                seed,
                unit,
                weight,
                param_rule,
                oracle,
                fit_version,
                w_cal,
                out,
            } => {
                let w_cal = w_cal.get()?;
                let b = bounds::bound_from_sessions(&bounds::FitInputs {
                    dirs: &dir,
                    arm: &arm,
                    audits: &audit,
                    label: label.as_deref(),
                    notes: &notes,
                    root: &root,
                    options: bounds::FitOptions {
                        tier,
                        curves: curve,
                        resamples,
                        seed,
                        unit,
                        weight,
                        param_rule,
                        oracle,
                        fit_version,
                        w_cal,
                    },
                    audit_refs: &[],
                })?;
                let mut b = b;
                let text = b.seal()?;
                write_or_print(out.as_deref(), &text)?;
                eprintln!(
                    "{} {} ({}): {} on {} size(s), {} verified runs; ops {:.3}× floor, α {} ; {}",
                    b.bound_id,
                    b.method.id,
                    b.domain.tier,
                    b.level,
                    b.fit.sizes,
                    b.provenance.verified,
                    b.constant.ratio_to_floor.value,
                    b.fit
                        .alpha
                        .map(|a| format!("{a:.3}"))
                        .unwrap_or_else(|| "–".into()),
                    b.admissibility.status
                );
                for r in &b.admissibility.reasons {
                    eprintln!("  - {r}");
                }
            }
            BoundCmd::Check { record, root } => {
                let mut failed = 0;
                for r in &record {
                    match bounds::check(r, &root) {
                        Ok(b) => eprintln!("{}: re-derived {} OK", r.display(), b.bound_id),
                        Err(e) => {
                            failed += 1;
                            eprintln!("{e}");
                        }
                    }
                }
                if failed > 0 {
                    return Ok(ExitCode::from(1));
                }
            }
        },
        Cmd::Frontier { cmd } => match cmd {
            FrontierCmd::Build {
                bounds: paths,
                axes,
                procedure,
                out,
                markdown,
                check,
                json,
            } => {
                let loaded = frontier::load_bounds(&paths)?;
                let axes: Vec<String> = axes
                    .split(',')
                    .map(|s| s.trim().to_string())
                    .filter(|s| !s.is_empty())
                    .collect();
                // A committed frontier re-derives under the procedure its
                // schema names; a new one is built under the current.
                let committed_version = if check {
                    out.as_deref()
                        .and_then(|o| std::fs::read_to_string(o).ok())
                        .and_then(|t| serde_json::from_str::<serde_json::Value>(&t).ok())
                        .and_then(|v| {
                            v.get("schema")
                                .and_then(|x| x.as_str())
                                .and_then(frontier::version_of_schema)
                        })
                } else {
                    None
                };
                let version = procedure.or(committed_version).unwrap_or(2);
                let mut f = frontier::build_version(&loaded, &axes, version)?;
                let text = f.seal()?;
                let records_dir = paths
                    .first()
                    .map(|p| p.display().to_string())
                    .unwrap_or_default();
                let page = frontier::render_markdown(&f, &records_dir);
                if check {
                    let mut stale = Vec::new();
                    if let Some(o) = &out {
                        if read(o)? != text {
                            stale.push(o.display().to_string());
                        }
                    }
                    if let Some(m) = &markdown {
                        if read(m)? != page {
                            stale.push(m.display().to_string());
                        }
                    }
                    if !stale.is_empty() {
                        eprintln!(
                            "stale: {}; rebuild with `ecbench frontier build`",
                            stale.join(", ")
                        );
                        return Ok(ExitCode::from(1));
                    }
                    eprintln!("frontier {} is current", f.frontier_id);
                } else {
                    if let Some(o) = &out {
                        std::fs::write(o, &text).map_err(|e| format!("{}: {e}", o.display()))?;
                    }
                    if let Some(m) = &markdown {
                        std::fs::write(m, &page).map_err(|e| format!("{}: {e}", m.display()))?;
                    }
                    if json || (out.is_none() && markdown.is_none()) {
                        print!("{text}");
                    }
                }
                for d in &f.domains {
                    eprintln!(
                        "{} {} {} {}: {} bound(s), {} on the frontier; ops leader {}{}{}",
                        d.domain.family,
                        d.domain.target_kind,
                        d.domain.tier,
                        d.domain_id,
                        d.entries.len(),
                        d.entries.iter().filter(|e| e.is_frontier).count(),
                        d.ops_leader.as_deref().unwrap_or("–"),
                        if d.ops_tie.is_empty() {
                            String::new()
                        } else {
                            format!(" (none named; tie set of {})", d.ops_tie.len())
                        },
                        if d.unranked.is_empty() {
                            String::new()
                        } else {
                            format!("; {} listed, not ranked", d.unranked.len())
                        }
                    );
                }
                if !f.inadmissible.is_empty() {
                    eprintln!("{} inadmissible bound(s) listed", f.inadmissible.len());
                }
            }
        },
        Cmd::Challenge { cmd } => match cmd {
            ChallengeCmd::Seal { draft, out } => {
                let mut v: serde_json::Value = serde_json::from_str(&read(&draft)?)
                    .map_err(|e| format!("{}: {e}", draft.display()))?;
                let domain: bounds::Domain = serde_json::from_value(
                    v.get("domain").cloned().ok_or("the draft has no domain")?,
                )
                .map_err(|e| format!("domain: {e}"))?;
                v["domain_id"] = serde_json::Value::String(domain.id()?);
                v["challenge_id"] = serde_json::Value::String(String::new());
                v["schema"] = serde_json::Value::String(challenge::CHALLENGE_SCHEMA.into());
                let mut c: challenge::Challenge =
                    serde_json::from_value(v).map_err(|e| format!("{}: {e}", draft.display()))?;
                challenge::validate(&c)?;
                let text = c.seal()?;
                write_or_print(out.as_deref(), &text)?;
                eprintln!(
                    "challenge {} ({}): {} on {} curve(s), incumbent {}",
                    c.challenge_id,
                    c.domain.tier,
                    c.domain.family,
                    c.workloads.curves.len(),
                    c.incumbent.method.id
                );
            }
            ChallengeCmd::Check { file } => {
                let mut failed = 0;
                for f in &file {
                    match challenge::Challenge::read(f)
                        .and_then(|c| challenge::validate(&c).map(|_| c))
                    {
                        Ok(c) => eprintln!(
                            "{}: challenge {} OK ({} {} {}, {} curves, incumbent {})",
                            f.display(),
                            c.challenge_id,
                            c.domain.family,
                            c.domain.target_kind,
                            c.domain.tier,
                            c.workloads.curves.len(),
                            c.incumbent.method.id
                        ),
                        Err(e) => {
                            failed += 1;
                            eprintln!("{e}");
                        }
                    }
                }
                if failed > 0 {
                    return Ok(ExitCode::from(1));
                }
            }
            ChallengeCmd::Commit {
                challenge: path,
                candidate,
                note,
                out,
            } => {
                let c = challenge::Challenge::read(&path)?;
                challenge::validate(&c)?;
                let m: methods::MethodSpec =
                    serde_json::from_str(&candidate).map_err(|e| format!("--candidate: {e}"))?;
                let now_ms = std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .map_err(|e| e.to_string())?
                    .as_millis() as u64;
                let (cm, text) = challenge::commit(&c, &m, &note, now_ms)?;
                write_or_print(out.as_deref(), &text)?;
                eprintln!(
                    "commitment {} of {} to challenge {} at {} ms; commit this file, then take the beacon from a public value published after it",
                    cm.commitment_id, m.id, c.challenge_id, cm.committed_unix_ms
                );
            }
            ChallengeCmd::Spec {
                challenge: path,
                candidate,
                commitment,
                beacon,
                legacy_epoch,
                out,
            } => {
                let c = challenge::Challenge::read(&path)?;
                challenge::validate(&c)?;
                let m: methods::MethodSpec =
                    serde_json::from_str(&candidate).map_err(|e| format!("--candidate: {e}"))?;
                let (s, epoch) = match (commitment, beacon, legacy_epoch) {
                    (Some(cp), Some(b), None) => {
                        let cm = challenge::Commitment::read(&cp)?;
                        let now_ms = std::time::SystemTime::now()
                            .duration_since(std::time::UNIX_EPOCH)
                            .map_err(|e| e.to_string())?
                            .as_millis() as u64;
                        if cm.committed_unix_ms > now_ms {
                            return Err(format!(
                                "commitment {} is dated {} ms, in the future",
                                cm.commitment_id, cm.committed_unix_ms
                            ));
                        }
                        let epoch = challenge::epoch_from(&c, &cm, &b)?;
                        (challenge::spec_for_committed(&c, &m, &cm, &b)?, epoch)
                    }
                    (None, None, Some(e)) => (challenge::spec_for(&c, &m, e), e),
                    _ => {
                        return Err(
                            "pass --commitment FILE --beacon HEX (procedure 2), or --legacy-epoch N (version 1)"
                                .into(),
                        )
                    }
                };
                let p = spec::plan_for_new_run(s.clone())?;
                let text = serde_json::to_string_pretty(&s).map_err(|e| e.to_string())? + "\n";
                write_or_print(out.as_deref(), &text)?;
                eprintln!(
                    "spec {} for challenge {} epoch {epoch}: {} executions, target seed {}",
                    p.spec_id,
                    c.challenge_id,
                    p.executions.len(),
                    s.workloads.target_seed
                );
            }
            ChallengeCmd::Verdict {
                challenge: path,
                dir,
                epoch,
                commitment,
                beacon,
                procedure,
                candidate,
                incumbent,
                control,
                replay,
                replay_all,
                bounds: bdir,
                root,
                resamples,
                seed,
                out,
                bound_out,
                audit_out,
                exit_code,
                w_cal,
            } => {
                let w_cal = w_cal.get()?;
                let c = challenge::Challenge::read(&path)?;
                let cm = commitment
                    .as_deref()
                    .map(challenge::Commitment::read)
                    .transpose()?;
                let epoch = match (procedure, epoch, cm.as_ref(), beacon.as_deref()) {
                    (1, Some(e), _, _) => e,
                    (1, None, _, _) => return Err("procedure 1 needs --epoch".into()),
                    (_, _, Some(cm), Some(b)) => challenge::epoch_from(&c, cm, b)?,
                    _ => {
                        return Err(
                            "procedure 2 derives the epoch: pass --commitment and --beacon".into(),
                        )
                    }
                };
                let o = challenge::verdict(&challenge::VerdictInputs {
                    challenge: &c,
                    dir: &dir,
                    epoch,
                    commitment: cm.as_ref(),
                    beacon: beacon.as_deref(),
                    procedure,
                    candidate_arm: &candidate,
                    incumbent_arm: &incumbent,
                    control_arm: Some(&control),
                    replay: if replay_all {
                        audit::REPLAY_ALL
                    } else {
                        replay
                    },
                    bounds: bdir.as_deref(),
                    root: &root,
                    resamples,
                    seed,
                    w_cal: w_cal.as_ref(),
                })?;
                if let Some(a) = &audit_out {
                    std::fs::write(a, &o.audit_text)
                        .map_err(|e| format!("{}: {e}", a.display()))?;
                }
                write_or_print(out.as_deref(), &o.verdict_text)?;
                if let (Some(b), Some(text)) = (&bound_out, &o.candidate_bound_text) {
                    std::fs::write(b, text).map_err(|e| format!("{}: {e}", b.display()))?;
                    eprintln!(
                        "new bound {} -> {}",
                        o.candidate_bound
                            .as_ref()
                            .map(|x| x.bound_id.as_str())
                            .unwrap_or(""),
                        b.display()
                    );
                } else if bound_out.is_some() {
                    eprintln!("no new bound: the verdict is {}", o.verdict.outcome);
                }
                eprintln!("verdict {}: {}", o.verdict.verdict_id, o.verdict.statement);
                if exit_code && o.verdict.outcome == "inadmissible" {
                    return Ok(ExitCode::from(1));
                }
            }
        },
    }
    Ok(ExitCode::SUCCESS)
}

/// The exact measured-child input of `seq` in the spec at `path`.
fn profile_input(path: &Path, seq: u64) -> Result<record::ChildInput, String> {
    let source = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let p = spec::plan(spec::Spec::from_json(&source)?)?;
    let ex = p
        .executions
        .get(usize::try_from(seq).map_err(|_| "sequence does not fit usize")?)
        .filter(|ex| ex.seq == seq)
        .ok_or_else(|| format!("sequence {seq} is not in the plan"))?;
    let arm = &p.arms[ex.arm];
    let w = &p.workloads[ex.workload];
    let study = ex
        .study
        .as_ref()
        .map(record::PublicStudyExecution::from_parent)
        .transpose()?;
    let fixed_study = study.is_some();
    Ok(record::ChildInput {
        schema: record::CHILD_INPUT_SCHEMA.into(),
        diagnostics: None,
        diagnostic_lifecycle: None,
        study,
        curve: workload::CurveSpec::explicit(p.instance(ex.workload))
            .unwrap_or_else(|| w.curve_spec.clone()),
        target_seed: if fixed_study { 0 } else { w.target_seed },
        target_index: if fixed_study { 0 } else { w.target_index },
        target_kind: if fixed_study {
            workload::TargetKind::Public
        } else {
            w.kind()
        },
        expected_workload_id: w.workload_id.clone(),
        method: methods::MethodSpec {
            id: arm.method.id.clone(),
            params: arm.method.params.clone(),
        },
        expected_method_id: arm.method.method_id.clone(),
        algorithm_seed: ex.algorithm_seed,
    })
}

/// Rebuild the workload described by a profiling child input. Fixed-study
/// inputs are coordinate-only: deriving another public point from their
/// redacted zero seed would profile and price the wrong target.
fn rebuild_profile_workload(input: &record::ChildInput) -> Result<workload::Workload, String> {
    let workload = if let Some(study) = &input.study {
        study.validate()?;
        if input.target_seed != 0
            || input.target_index != 0
            || input.target_kind != workload::TargetKind::Public
        {
            return Err("fixed-study profile input carries target derivation data".into());
        }
        let instance = input.curve.build()?;
        let first = study
            .items
            .first()
            .ok_or("fixed-study profile input has no public target")?;
        let workload = workload::Workload::from_explicit_public_target(
            &input.curve,
            &instance,
            first.target.clone(),
        )?;
        if workload.curve.slug != study.curve_slug {
            return Err("fixed-study profile input curve identity mismatch".into());
        }
        workload
    } else {
        workload::Workload::build(
            &input.curve,
            input.target_seed,
            input.target_index,
            input.target_kind,
        )?
        .0
    };
    if workload.workload_id != input.expected_workload_id {
        return Err(format!(
            "rebuilt profile workload {} is not the planned {}",
            workload.workload_id, input.expected_workload_id
        ));
    }
    Ok(workload)
}

/// One execution under Callgrind, priced.
fn audit_ir_one(
    me: &Path,
    spec_path: &Path,
    seq: u64,
    out: &Path,
) -> Result<serde_json::Value, String> {
    use crypto_lib::cryptanalysis::ecbench::work;
    use std::io::Write;
    let input = profile_input(spec_path, seq)?;
    let input_text = serde_json::to_string(&input).map_err(|e| e.to_string())?;
    std::fs::write(out.join(format!("{seq}.input.json")), &input_text)
        .map_err(|e| e.to_string())?;
    let prefix = out.join(format!("{seq}.callgrind"));
    let mut child = std::process::Command::new("valgrind")
        .args(["--tool=callgrind", "--cache-sim=no", "--branch-sim=no"])
        .arg(format!("--callgrind-out-file={}", prefix.display()))
        .arg(me)
        .arg("exec")
        .env("ECBENCH_CALLGRIND_SOLVE", "1")
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::null())
        .spawn()
        .map_err(|e| format!("valgrind: {e}"))?;
    child
        .stdin
        .take()
        .expect("piped")
        .write_all(input_text.as_bytes())
        .map_err(|e| e.to_string())?;
    let output = child.wait_with_output().map_err(|e| e.to_string())?;
    std::fs::write(out.join(format!("{seq}.output.json")), &output.stdout)
        .map_err(|e| e.to_string())?;
    let child_out: record::ChildOutput =
        serde_json::from_slice(&output.stdout).map_err(|e| format!("child output: {e}"))?;
    let report = child_out
        .report
        .ok_or_else(|| format!("seq {seq}: {}", child_out.error.unwrap_or_default()))?;
    let w = rebuild_profile_workload(&input)?;
    let ir = callgrind::solve_ir(&prefix)?;
    let block = work::price(&work::Priceable {
        method_id: &input.method.id,
        method_params: &input.method.params,
        curve: &w.curve,
        phases: &report.phases,
        counters: &report.counters,
        solver: report.solver.as_ref(),
    })?;
    let bitops: f64 = block.bitops.parse().unwrap_or(f64::NAN);
    Ok(serde_json::json!({
        "schema": "ecbench.audit_ir/v1",
        "seq": seq,
        "method": input.method.id,
        "params": input.method.params,
        "curve": w.curve.slug,
        "family": w.curve.family,
        "log2_r": (w.curve.r.to_f64()).log2(),
        "recovered": report.recovered.map(|x| x.to_string()),
        "solve_ir": ir.solve_ir,
        "bitops": block.bitops,
        "ir_per_kilo_bitop": ir.solve_ir as f64 / bitops * 1000.0,
        "total_gae": report.total_gae,
        "ir_per_gae": ir.solve_ir as f64 / report.total_gae,
        "work": block,
        "ir_parts": ir.parts,
    }))
}

/// The `--w-cal*` flags as a validated [`WCal`], `None` without `--w-cal`.
fn wcal_from_flags(
    w_cal: Option<f64>,
    method: Option<String>,
    host: Option<String>,
) -> Result<Option<crypto_lib::cryptanalysis::ecbench::band::WCal>, String> {
    let Some(w) = w_cal else { return Ok(None) };
    let w = crypto_lib::cryptanalysis::ecbench::band::WCal {
        w_cal: w,
        method: method.unwrap_or_default(),
        host: host.unwrap_or_default(),
    };
    w.validate()?;
    Ok(Some(w))
}

fn write_or_print(out: Option<&Path>, text: &str) -> Result<(), String> {
    match out {
        Some(o) => {
            std::fs::write(o, text).map_err(|e| format!("{}: {e}", o.display()))?;
            eprintln!(
                "wrote {} (sha256 {})",
                o.display(),
                canonical::sha256_hex(text.as_bytes())
            );
        }
        None => print!("{text}"),
    }
    Ok(())
}

/// One row per (session, arm, curve): mean S over verified measured runs
/// with its two-stage bootstrap interval (workloads, then runs), the
/// method's derived expectation, and the ratios to the curve's generic
/// floor and to the reference arm on the same workloads.
///
/// Median `solve_wall_ms` is descriptive host timing (L0 unless isolation
/// says otherwise); it is not an admitted cost unit.  Kept on the table so
/// oracle-time wins vs Gröbner are visible beside S without a second tool.
fn band_cmd(
    dirs: &[PathBuf],
    weights: &str,
    json: Option<&std::path::Path>,
    ranks: bool,
    price_table_work: bool,
    wcal: Option<&crypto_lib::cryptanalysis::ecbench::band::WCal>,
) -> Result<(), String> {
    let weights: Vec<f64> = weights
        .split(',')
        .map(|w| {
            w.trim()
                .parse::<f64>()
                .map_err(|e| format!("weight {w:?}: {e}"))
        })
        .collect::<Result<_, _>>()?;
    let mut recs = Vec::new();
    for d in dirs {
        recs.extend(runner::read_records(d)?);
    }
    let pricing = crypto_lib::cryptanalysis::ecbench::band::Pricing {
        table_work: price_table_work,
    };
    let rep =
        crypto_lib::cryptanalysis::ecbench::band::band_with_wcal(&recs, &weights, pricing, wcal)?;
    print!(
        "{}",
        crypto_lib::cryptanalysis::ecbench::band::markdown(&rep)
    );
    if ranks {
        println!();
        println!("| curve | pair | verdict across the band |");
        println!("|:--|:--|:--|");
        for r in &rep.ranks {
            println!("| {} | {} vs {} | {} |", r.curve, r.a, r.b, r.verdict);
        }
    }
    if let Some(p) = json {
        std::fs::write(
            p,
            serde_json::to_string_pretty(&rep).map_err(|e| e.to_string())?,
        )
        .map_err(|e| format!("{}: {e}", p.display()))?;
    }
    Ok(())
}

fn table(dirs: &[PathBuf], reference: Option<&str>) -> Result<(), String> {
    println!("| session | arm | method | curve | log2 r | verified | mean S | 95% interval | theory S | S / theory | S / floor | S / reference | lower bound | med wall ms | levels | flags |");
    println!("|---|---|---|---|---:|---:|---:|---|---:|---:|---:|---:|---|---:|---|---|");
    for d in dirs {
        let s = runner::read_session(d)?;
        let recs = runner::read_records(d)?;
        let plan: runner::PlanDoc =
            serde_json::from_str(&read(&d.join("plan.json"))?).map_err(|e| e.to_string())?;
        let ref_arm = reference.map(String::from).or_else(|| {
            plan.arms
                .iter()
                .find(|a| a.role == spec::Role::Reference)
                .map(|a| a.name.clone())
        });
        let mut curves: Vec<&str> = plan
            .workloads
            .iter()
            .map(|w| w.curve.slug.as_str())
            .collect();
        curves.dedup();
        for arm in &plan.arms {
            for slug in &curves {
                let mine: Vec<&record::Record> = recs
                    .iter()
                    .filter(|r| !r.warmup && r.arm == arm.name && r.workload.curve.slug == *slug)
                    .collect();
                let ok: Vec<f64> = mine
                    .iter()
                    .filter(|r| r.counts())
                    .filter_map(|r| r.cost.s)
                    .collect();
                let mean = stats::mean(&ok);
                // Strata: this arm's verified S per workload.
                let mut by_w: std::collections::BTreeMap<&str, Vec<f64>> =
                    std::collections::BTreeMap::new();
                for r in mine.iter().filter(|r| r.counts()) {
                    if let Some(v) = r.cost.s {
                        by_w.entry(r.workload.workload_id.as_str())
                            .or_default()
                            .push(v);
                    }
                }
                // The mean S is a ratio of totals (Σ S / n) over workload
                // clusters: the linearised t(K-1) interval, as `compare`
                // forms the ratio's.  One workload: runs are the clusters.
                // Fewer than five workloads is indicative.
                let strata: Vec<Vec<f64>> = by_w.into_values().collect();
                let clusters: Vec<(f64, f64)> = if strata.len() >= 2 {
                    strata
                        .iter()
                        .map(|s| (s.len() as f64, s.iter().sum()))
                        .collect()
                } else {
                    strata.iter().flatten().map(|v| (1.0, *v)).collect()
                };
                let indicative = strata.len() < compare::INDICATIVE_BELOW_WORKLOADS;
                let ci = stats::linearised_ratio(&clusters)
                    .and_then(|l| l.ci95_log().or_else(|| l.ci95()));
                let any = mine.first();
                let floor = any.map(|r| r.boundaries.floor_s).unwrap_or(f64::NAN);
                let theory = any.and_then(|r| {
                    methods::expected_s(&arm.method.id, r.boundaries.automorphisms_available)
                });
                // S / reference over matched (workload, round) pairs, both
                // verified: a ratio of sums, as `compare` forms it.
                let ref_ratio = ref_arm.as_ref().and_then(|ra| {
                    let refs: std::collections::BTreeMap<(&str, u32), f64> = recs
                        .iter()
                        .filter(|r| r.counts() && &r.arm == ra && r.workload.curve.slug == *slug)
                        .filter_map(|r| {
                            Some(((r.workload.workload_id.as_str(), r.round), r.cost.s?))
                        })
                        .collect();
                    let (mut sa, mut sb) = (0.0, 0.0);
                    for r in mine.iter().filter(|r| r.counts()) {
                        if let (Some(v), Some(rv)) = (
                            r.cost.s,
                            refs.get(&(r.workload.workload_id.as_str(), r.round)),
                        ) {
                            sa += rv;
                            sb += v;
                        }
                    }
                    (sa > 0.0).then(|| sb / sa)
                });
                let mut levels: std::collections::BTreeMap<&str, u32> =
                    std::collections::BTreeMap::new();
                for r in &mine {
                    *levels.entry(r.isolation.level.name()).or_insert(0) += 1;
                }
                let o = |v: Option<f64>| v.map(|x| format!("{x:.3}")).unwrap_or_else(|| "–".into());
                let mut walls_ms: Vec<f64> = mine
                    .iter()
                    .filter(|r| r.counts())
                    .filter_map(|r| r.time.solve_wall_ns.map(|ns| ns as f64 / 1e6))
                    .collect();
                walls_ms.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                let med_wall = if walls_ms.is_empty() {
                    None
                } else {
                    Some(walls_ms[walls_ms.len() / 2])
                };
                let mean_cell = format!(
                    "{}{}{}",
                    o(mean),
                    if ok.len() < mine.len() {
                        " (survivors only: unverified runs left out)"
                    } else {
                        ""
                    },
                    match compare::tail_diagnostics(
                        &mine
                            .iter()
                            .filter(|r| r.counts())
                            .filter_map(|r| Some((r.run_id.clone(), r.cost.s?)))
                            .collect::<Vec<_>>()
                    ) {
                        Some(t) if t.heavy_tail => " (heavy tail; more runs needed)",
                        _ => "",
                    }
                );
                // Fixed set-up above a tenth of S, or r below the calibrated
                // range (README §7, "The strong reference"), over the
                // verified runs the mean S is taken from.
                let flags = any
                    .map(|r| {
                        let runs: Vec<(&[methods::PhaseRecord], f64)> = mine
                            .iter()
                            .filter(|r| r.counts())
                            .filter_map(|r| Some((r.phases.as_slice(), r.cost.total_gae?)))
                            .collect();
                        methods::pooled_row_flags(
                            &r.workload.curve.family,
                            (r.workload.curve.r.to_f64()).log2(),
                            &arm.method.family,
                            &runs,
                        )
                    })
                    .unwrap_or_default();
                println!(
                    "| {} | {} | {} | {} | {:.2} | {}/{} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |",
                    s.session_id,
                    arm.name,
                    arm.method.id,
                    slug,
                    any.map(|r| (r.workload.curve.r.to_f64()).log2())
                        .unwrap_or(f64::NAN),
                    ok.len(),
                    mine.len(),
                    mean_cell,
                    ci.map(|(l, h)| format!(
                        "[{l:.3}, {h:.3}]{}",
                        if indicative { " indicative" } else { "" }
                    ))
                    .unwrap_or_else(|| "–".into()),
                    o(theory),
                    o(match (mean, theory) {
                        (Some(m), Some(t)) => Some(m / t),
                        _ => None,
                    }),
                    o(mean.map(|m| m / floor)),
                    o(ref_ratio),
                    if mine.iter().any(|r| r.cost.lower_bound) {
                        "yes"
                    } else {
                        "no"
                    },
                    med_wall
                        .map(|ms| format!("{ms:.3}"))
                        .unwrap_or_else(|| "–".into()),
                    levels
                        .iter()
                        .map(|(k, v)| format!("{k}×{v}"))
                        .collect::<Vec<_>>()
                        .join(" "),
                    if flags.is_empty() {
                        "–".to_string()
                    } else {
                        flags.join("; ")
                    },
                );
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod child_input_bound_tests {
    use super::{read_child_input, rebuild_profile_workload};
    use crypto_lib::cryptanalysis::ecbench::{
        methods::MethodSpec,
        record::{
            ChildInput, PublicStudyExecution, PublicStudyItem, CHILD_INPUT_SCHEMA,
            MAX_DIAGNOSTIC_CHILD_BYTES,
        },
        workload::{CurveSpec, TargetKind, Workload},
    };

    #[test]
    fn accepts_exact_bound_and_rejects_one_byte_more() {
        assert_eq!(
            read_child_input(&vec![b'x'; MAX_DIAGNOSTIC_CHILD_BYTES][..])
                .unwrap()
                .len(),
            MAX_DIAGNOSTIC_CHILD_BYTES
        );
        assert!(
            read_child_input(&vec![b'x'; MAX_DIAGNOSTIC_CHILD_BYTES + 1][..])
                .unwrap_err()
                .contains("exceeds")
        );
    }

    #[test]
    fn rejects_non_utf8_within_the_bound() {
        assert!(read_child_input(&[0xff][..])
            .unwrap_err()
            .contains("not UTF-8"));
    }

    #[test]
    fn fixed_study_profile_rebuild_uses_the_explicit_public_point() {
        let curve = CurveSpec::PrimeExplicit {
            p: 16_777_199,
            a: 16_777_196,
            b: 31,
            group_order: 16_782_299,
            r: 16_782_299,
            gx: 2,
            gy: 5_412_647,
        };
        let instance = curve.build().unwrap();
        let target = ["0x2".to_string(), format!("0x{:x}", 5_412_647u64)];
        let expected =
            Workload::from_explicit_public_target(&curve, &instance, target.clone()).unwrap();
        let study = PublicStudyExecution {
            study: "blocked-bsgs-rho-wall/v1".into(),
            curve_slug: expected.curve.slug.clone(),
            panel: "warmup".into(),
            replicate: 0,
            arm: "bsgs-cold".into(),
            copy: "main".into(),
            schedule_position: 0,
            items: vec![PublicStudyItem {
                item: 0,
                target,
                rho_derived_u64_hex: Some("0000000000000001".into()),
            }],
        };
        let mut input = ChildInput {
            diagnostics: None,
            diagnostic_lifecycle: None,
            study: Some(study),
            schema: CHILD_INPUT_SCHEMA.into(),
            curve,
            target_seed: 0,
            target_index: 0,
            target_kind: TargetKind::Public,
            expected_workload_id: expected.workload_id.clone(),
            method: MethodSpec {
                id: "bsgs.prime_paired_v1".into(),
                params: Default::default(),
            },
            expected_method_id: "not-needed-for-workload-rebuild".into(),
            algorithm_seed: 0,
        };
        assert_eq!(rebuild_profile_workload(&input).unwrap(), expected);

        input.expected_workload_id = "Wtampered".into();
        assert!(rebuild_profile_workload(&input)
            .unwrap_err()
            .contains("not the planned"));
    }
}
