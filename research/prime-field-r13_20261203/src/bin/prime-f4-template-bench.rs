//! Probe target-to-target reuse in the Isogeny Labs prime affine-chain F4 path.

use std::collections::{hash_map::DefaultHasher, BTreeMap, BTreeSet, HashMap};
use std::hash::{Hash, Hasher};
use std::time::Instant;

use crypto_lib::cryptanalysis::f4_fp::{self, F4Options, F4Trace, Poly, TraceStep};
use crypto_lib::ecc::Point;
use crypto_lib::ml_dataset::{
    curves, solvers,
    types::{CaseConfig, CaseData},
};
use serde_json::{json, Value};

struct RootSystem {
    modulus: u64,
    n_vars: usize,
    polynomials: Vec<Poly>,
}

struct RootTrace {
    trace: F4Trace,
    basis_lms: Vec<Vec<u32>>,
}

fn config(factor_base_size: usize) -> CaseConfig {
    CaseConfig {
        family: "prime".into(),
        n: 7,
        m: 6,
        twist: false,
        curve_seed: 1310 ^ 0xc0de_cafe,
        generator_index: 0,
        key_index: 0,
        seed: 1310,
        factor_base_size,
        degree_bound: 10,
        work_limit: 100_000,
        solver: "f4".into(),
    }
}

fn point_json(point: &Point) -> Value {
    match point {
        Point::Infinity => Value::Null,
        Point::Affine { x, y } => json!({"x":x.value.to_string(),"y":y.value.to_string()}),
    }
}

fn public_case(mut case: CaseData) -> CaseData {
    case.private_witness = Value::Null;
    case
}

fn digest(value: &Value) -> String {
    let mut hasher = DefaultHasher::new();
    serde_json::to_string(value).unwrap().hash(&mut hasher);
    format!("{:016x}", hasher.finish())
}

fn basis_lms(basis: &Value) -> Value {
    Value::Array(
        basis
            .as_array()
            .into_iter()
            .flatten()
            .filter_map(|poly| poly.as_array()?.first()?.as_array()?.first().cloned())
            .collect(),
    )
}

fn u32_vector(value: &Value) -> Vec<u32> {
    value
        .as_array()
        .expect("u32 vector")
        .iter()
        .map(|entry| entry.as_u64().expect("u32 entry") as u32)
        .collect()
}

fn parse_root_system(bytes: &[u8]) -> RootSystem {
    let input: Value = serde_json::from_slice(bytes).expect("prime F4 input JSON");
    let polynomials = input["polynomials"]
        .as_array()
        .expect("polynomial array")
        .iter()
        .map(|polynomial| {
            polynomial
                .as_array()
                .expect("term array")
                .iter()
                .map(|term| {
                    (
                        u32_vector(&term["exponents"]),
                        term["coefficient"]
                            .as_str()
                            .expect("coefficient string")
                            .parse::<u64>()
                            .expect("u64 coefficient"),
                    )
                })
                .collect()
        })
        .collect();
    RootSystem {
        modulus: input["modulus"]
            .as_str()
            .expect("modulus string")
            .parse()
            .expect("u64 modulus"),
        n_vars: input["n_vars"].as_u64().expect("variable count") as usize,
        polynomials,
    }
}

fn parse_root_trace(bytes: &[u8]) -> RootTrace {
    for line in bytes
        .split(|byte| *byte == b'\n')
        .filter(|line| !line.is_empty())
    {
        let row: Value = serde_json::from_slice(line).expect("F4 event JSON");
        let event = &row["event"];
        if event["kind"] != "native_result" || event["node_id"] != 0 {
            continue;
        }
        let trace = &event["trace"];
        let steps = trace["steps"]
            .as_array()
            .expect("trace steps")
            .iter()
            .map(|step| TraceStep {
                degree: step["degree"].as_u64().expect("trace degree") as u32,
                rows: step["rows"]
                    .as_array()
                    .expect("trace rows")
                    .iter()
                    .map(|row| {
                        let pair = row.as_array().expect("trace row pair");
                        (
                            pair[0].as_u64().expect("basis index") as usize,
                            u32_vector(&pair[1]),
                        )
                    })
                    .collect(),
                new_lms: step["new_lms"]
                    .as_array()
                    .expect("new leading monomials")
                    .iter()
                    .map(u32_vector)
                    .collect(),
            })
            .collect();
        return RootTrace {
            trace: F4Trace {
                input_lms: trace["input_lms"]
                    .as_array()
                    .expect("input leading monomials")
                    .iter()
                    .map(u32_vector)
                    .collect(),
                steps,
                stopped: trace["stopped"].as_bool().expect("trace stop flag"),
            },
            basis_lms: event["report"]["basis"]
                .as_array()
                .expect("root basis")
                .iter()
                .map(|polynomial| {
                    u32_vector(
                        polynomial
                            .as_array()
                            .and_then(|terms| terms.first())
                            .and_then(Value::as_array)
                            .and_then(|term| term.first())
                            .expect("root basis leading monomial"),
                    )
                })
                .collect(),
        };
    }
    panic!("root F4 trace not found");
}

fn minimum_template_cover(coverage: &[Vec<bool>]) -> Option<usize> {
    let sources = coverage.len();
    let targets = coverage.first()?.len();
    if targets > 128 || coverage.iter().any(|row| row.len() != targets) {
        return None;
    }
    let masks = coverage
        .iter()
        .map(|row| {
            row.iter()
                .enumerate()
                .fold(0u128, |mask, (target, accepted)| {
                    if *accepted {
                        mask | 1u128 << target
                    } else {
                        mask
                    }
                })
        })
        .collect::<Vec<_>>();
    let full = if targets == 128 {
        u128::MAX
    } else {
        (1u128 << targets) - 1
    };
    if masks.iter().fold(0, |union, mask| union | mask) != full {
        return None;
    }
    let candidates = (0..targets)
        .map(|target| {
            masks
                .iter()
                .enumerate()
                .filter_map(|(source, mask)| ((*mask >> target) & 1 == 1).then_some(source))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();

    fn search(
        covered: u128,
        full: u128,
        masks: &[u128],
        candidates: &[Vec<usize>],
        used: usize,
        best: &mut usize,
        memo: &mut HashMap<u128, usize>,
    ) {
        if covered == full {
            *best = (*best).min(used);
            return;
        }
        if used >= *best || memo.get(&covered).is_some_and(|&old| old <= used) {
            return;
        }
        memo.insert(covered, used);
        let uncovered = full & !covered;
        let remaining = uncovered.count_ones() as usize;
        let max_gain = masks
            .iter()
            .map(|mask| (mask & uncovered).count_ones() as usize)
            .max()
            .unwrap_or(0);
        if max_gain == 0 || used + remaining.div_ceil(max_gain) >= *best {
            return;
        }
        let target = (0..candidates.len())
            .filter(|target| uncovered >> target & 1 == 1)
            .min_by_key(|target| {
                candidates[*target]
                    .iter()
                    .filter(|&&source| masks[source] & uncovered != 0)
                    .count()
            })
            .expect("uncovered target");
        let mut choices = candidates[target].clone();
        choices.sort_by_key(|&source| std::cmp::Reverse((masks[source] & uncovered).count_ones()));
        for source in choices {
            let next = covered | masks[source];
            if next != covered {
                search(next, full, masks, candidates, used + 1, best, memo);
            }
        }
    }

    let mut best = sources + 1;
    search(
        0,
        full,
        &masks,
        &candidates,
        0,
        &mut best,
        &mut HashMap::new(),
    );
    (best <= sources).then_some(best)
}

fn compositions(total: usize, parts: usize) -> Vec<Vec<usize>> {
    fn visit(remaining: usize, parts: usize, prefix: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if parts == 1 {
            prefix.push(remaining);
            out.push(prefix.clone());
            prefix.pop();
            return;
        }
        for count in (0..=remaining).rev() {
            prefix.push(count);
            visit(remaining - count, parts - 1, prefix, out);
            prefix.pop();
        }
    }
    let mut out = Vec::new();
    visit(total, parts, &mut Vec::new(), &mut out);
    out
}

fn event_summary(
    bytes: &[u8],
) -> (
    Vec<String>,
    BTreeMap<String, usize>,
    String,
    Option<String>,
    Value,
) {
    let mut kinds = Vec::new();
    let mut counts = BTreeMap::new();
    let mut structural = Vec::new();
    let mut root_structure = None;
    let mut root_metrics = Value::Null;
    for line in bytes
        .split(|byte| *byte == b'\n')
        .filter(|line| !line.is_empty())
    {
        let Ok(row) = serde_json::from_slice::<Value>(line) else {
            continue;
        };
        let event = &row["event"];
        let kind = event["kind"].as_str().unwrap_or("unknown").to_string();
        *counts.entry(kind.clone()).or_default() += 1;
        kinds.push(kind);
        let shape = match event["kind"].as_str() {
            Some("system") => json!({"kind":"system","active_variables":event["active_variables"],
                "assigned_variables":event["assignments"].as_array().into_iter().flatten()
                    .filter_map(|a|a.as_array()?.first().cloned()).collect::<Vec<_>>(),
                "input_lms":basis_lms(&event["polynomials"])}),
            Some("native_result") => {
                json!({"kind":"native_result","input_lms":event["trace"]["input_lms"],
                "steps":event["trace"]["steps"],"basis_lms":basis_lms(&event["report"]["basis"]),
                "degree_reached":event["report"]["degree_reached"],"solving_degree":event["report"]["solving_degree"],
                "max_rows":event["report"]["max_rows"],"max_cols":event["report"]["max_cols"],
                "steps_count":event["report"]["steps"],"pairs_above_bound":event["report"]["pairs_above_bound"]})
            }
            Some("branch") => {
                json!({"kind":"branch","original_variable":event["original_variable"],"source":event["source"]})
            }
            other => json!({"kind":other}),
        };
        if event["kind"] == "native_result" && event["node_id"] == 0 {
            root_structure = Some(digest(&shape));
            root_metrics = json!({"degree_reached":event["report"]["degree_reached"],
                "solving_degree":event["report"]["solving_degree"],"max_rows":event["report"]["max_rows"],
                "max_cols":event["report"]["max_cols"],"steps":event["report"]["steps"],
                "field_ops":event["report"]["field_ops"],
                "basis_size":event["report"]["basis"].as_array().map_or(0,Vec::len)});
        }
        structural.push(shape);
    }
    (
        kinds,
        counts,
        digest(&Value::Array(structural)),
        root_structure,
        root_metrics,
    )
}

fn main() {
    let factor_base_size = std::env::var("PRIME_F4_FACTOR_BASE_SIZE")
        .ok()
        .map(|value| value.parse::<usize>().expect("factor-base size"))
        .unwrap_or(2);
    assert!((2..=3).contains(&factor_base_size));
    let cfg = config(factor_base_size);
    let generated = curves::generate_planted(&cfg).unwrap();
    let curve = curves::prime_curve(&generated.public_instance).unwrap();
    let points = generated.factor_base["points"]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| curves::prime_point(value, &curve).unwrap())
        .collect::<Vec<_>>();
    assert_eq!(points.len(), factor_base_size);
    let a = curve.a_fe();
    let mut rows = Vec::new();
    let mut kind_sequences = BTreeSet::new();
    let mut structures = BTreeSet::new();
    let mut root_structures = BTreeSet::new();
    let mut systems = Vec::new();
    let mut traces = Vec::new();
    let target_compositions = compositions(cfg.m, factor_base_size);
    let mut targets = Vec::new();
    let mut seen_target_x = BTreeSet::new();
    for multiplicities in &target_compositions {
        let mut target = Point::Infinity;
        for (point, count) in points.iter().zip(multiplicities) {
            for _ in 0..*count {
                target = target.add_vartime(point, &a);
            }
        }
        let target_x = match &target {
            Point::Infinity => continue,
            Point::Affine { x, .. } => x.value.to_string(),
        };
        if seen_target_x.insert(target_x) {
            targets.push((multiplicities.clone(), target));
        }
    }
    for (multiplicities, target) in &targets {
        assert!(!matches!(target, Point::Infinity));
        let mut case = public_case(generated.clone());
        case.public_instance["target"] = point_json(target);
        let start = Instant::now();
        let solved = solvers::solve(&cfg, &case).unwrap();
        let input = solved
            .artifacts
            .iter()
            .find(|artifact| artifact.path == "prime-f4-input.json")
            .unwrap();
        let events = solved
            .artifacts
            .iter()
            .find(|a| a.path == "prime-f4-chain-events.jsonl")
            .unwrap();
        systems.push(parse_root_system(&input.bytes));
        traces.push(parse_root_trace(&events.bytes));
        let (kinds, counts, structure, root_structure, root_metrics) = event_summary(&events.bytes);
        kind_sequences.insert(kinds.clone());
        structures.insert(structure.clone());
        root_structures.insert(root_structure.clone().unwrap());
        rows.push(json!({"multiplicities":multiplicities,"target":point_json(target),
            "wall_ns":start.elapsed().as_nanos().to_string(),"status":solved.outcome["status"],
            "termination":solved.outcome["termination"],"counters":solved.outcome["counters"],
            "event_count":kinds.len(),"event_kinds":kinds,"event_kind_counts":counts,
            "coefficient_free_structural_hash":structure,"root_elimination_structural_hash":root_structure,
            "root_elimination_metrics":root_metrics}));
    }
    assert_eq!(rows.len(), targets.len());
    if factor_base_size == 2 {
        assert_eq!(
            (
                rows.len(),
                kind_sequences.len(),
                structures.len(),
                root_structures.len()
            ),
            (7, 1, 7, 7)
        );
    }
    let target_count = systems.len();
    let mut coverage = vec![vec![false; target_count]; target_count];
    let mut trace_only_coverage = vec![vec![false; target_count]; target_count];
    let mut replay_rows = Vec::new();
    let mut compatible_with_different_recorded_basis = 0usize;
    let mut self_replays_with_different_recorded_basis = 0usize;
    let mut compatible_fallback_steps = 0usize;
    for (source, source_trace) in traces.iter().enumerate() {
        for (target, system) in systems.iter().enumerate() {
            let mut options = F4Options::new(f4_fp::Ordering::Grevlex, cfg.degree_bound.min(12));
            options.max_pairs_per_step = Some(cfg.work_limit.clamp(1, 256) as usize);
            let start = Instant::now();
            let report = f4_fp::f4_replay(
                &system.polynomials,
                system.n_vars,
                system.modulus,
                &options,
                &source_trace.trace,
            );
            let replay_basis_lms = report
                .basis
                .iter()
                .map(|polynomial| polynomial[0].0.clone())
                .collect::<Vec<_>>();
            let target_basis_match = replay_basis_lms == traces[target].basis_lms;
            let trace_prefix_compatible = !report.trace_mismatch;
            let recorded_trace_steps = source_trace.trace.steps.len();
            let fallback_steps = report.steps.saturating_sub(recorded_trace_steps);
            let recorded_trace_only = trace_prefix_compatible && fallback_steps == 0;
            if source == target {
                assert!(trace_prefix_compatible);
                if !target_basis_match {
                    self_replays_with_different_recorded_basis += 1;
                }
            } else if trace_prefix_compatible && !target_basis_match {
                compatible_with_different_recorded_basis += 1;
            }
            if trace_prefix_compatible {
                compatible_fallback_steps += fallback_steps;
            }
            coverage[source][target] = trace_prefix_compatible;
            trace_only_coverage[source][target] = recorded_trace_only;
            replay_rows.push(json!({
                "source_target_index":source,
                "target_index":target,
                "source_multiplicities":&targets[source].0,
                "target_multiplicities":&targets[target].0,
                "trace_prefix_compatible":trace_prefix_compatible,
                "recorded_trace_only":recorded_trace_only,
                "trace_mismatch":report.trace_mismatch,
                "target_basis_match":target_basis_match,
                "recorded_trace_steps":recorded_trace_steps,
                "fallback_steps":fallback_steps,
                "field_ops":report.field_ops,
                "degree_reached":report.degree_reached,
                "solving_degree":report.solving_degree,
                "steps":report.steps,
                "wall_ns":start.elapsed().as_nanos().to_string()
            }));
        }
    }
    let exact_self_replays = (0..target_count)
        .filter(|&index| coverage[index][index])
        .count();
    let off_diagonal_accepted = coverage
        .iter()
        .enumerate()
        .map(|(source, row)| {
            row.iter()
                .enumerate()
                .filter(|&(target, accepted)| target != source && *accepted)
                .count()
        })
        .sum::<usize>();
    let source_cover_counts = coverage
        .iter()
        .map(|row| row.iter().filter(|accepted| **accepted).count())
        .collect::<Vec<_>>();
    let sources_covering_all = source_cover_counts
        .iter()
        .filter(|&&count| count == target_count)
        .count();
    let trace_only_sources_covering_all = trace_only_coverage
        .iter()
        .filter(|row| row.iter().all(|covered| *covered))
        .count();
    let recorded_trace_only_replays = trace_only_coverage
        .iter()
        .map(|row| row.iter().filter(|covered| **covered).count())
        .sum::<usize>();
    let minimum_templates = minimum_template_cover(&coverage).expect("self traces cover sample");
    assert_eq!(exact_self_replays, target_count);
    println!("{}",serde_json::to_string_pretty(&json!({
        "schema":"prime-f4-target-template-probe-v3",
        "scope":"one fixed ordinary prime-field toy curve and factor base; distinct affine target-x systems from positive six-summand compositions",
        "factor_base_size":factor_base_size,
        "target_compositions":target_compositions.len(),
        "unique_affine_target_x":targets.len(),
        "private_witness_visible_to_solver":false,
        "claim_boundary":"cross-target F4 remake feasibility probe only; finite toy incompatibility is not an asymptotic lower bound",
        "summary":{"targets":rows.len(),"distinct_event_kind_sequences":kind_sequences.len(),
            "distinct_coefficient_free_structures":structures.len(),
            "distinct_root_elimination_structures":root_structures.len(),
            "self_trace_prefix_compatible_replays":exact_self_replays,
            "off_diagonal_trace_prefix_compatible_replays":off_diagonal_accepted,
            "self_replays_with_different_recorded_basis":self_replays_with_different_recorded_basis,
            "compatible_cross_replays_with_different_recorded_basis":compatible_with_different_recorded_basis,
            "source_prefix_cover_counts":source_cover_counts,
            "sources_whose_prefix_covers_all_targets":sources_covering_all,
            "minimum_useful_row_prefixes_covering_sample":minimum_templates,
            "recorded_trace_only_replays":recorded_trace_only_replays,
            "recorded_trace_only_sources_covering_all_targets":trace_only_sources_covering_all,
            "compatible_replay_fallback_steps":compatible_fallback_steps,
            "literal_recorded_trace_reusable":trace_only_sources_covering_all > 0},
        "fully_charged_reuse_contract":{
            "factor_base_symbol":"B=r^(1/6)",
            "relation_targets":"B",
            "maximum_setup_and_storage":"B^2=r^(1/3)",
            "maximum_total_specialization_work":"B^2=r^(1/3)",
            "maximum_amortized_work_per_target":"B=r^(1/6)",
            "missing_proof":"bound the number and size of target-parametric trace branches and prove specialization plus replay fits the stated budgets"
        },
        "rows":rows,"cross_replays":replay_rows})).unwrap());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn minimum_cover_counts_distinct_templates() {
        let identity = vec![
            vec![true, false, false],
            vec![false, true, false],
            vec![false, false, true],
        ];
        assert_eq!(minimum_template_cover(&identity), Some(3));
        let universal = vec![vec![true, true, true], vec![false, true, false]];
        assert_eq!(minimum_template_cover(&universal), Some(1));
    }

    #[test]
    fn compositions_cover_weak_partitions() {
        assert_eq!(compositions(6, 2).len(), 7);
        assert_eq!(compositions(6, 3).len(), 28);
        assert!(compositions(6, 3)
            .iter()
            .all(|row| row.iter().sum::<usize>() == 6));
    }
}
