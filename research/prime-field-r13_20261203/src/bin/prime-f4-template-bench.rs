//! Probe target-to-target reuse in the Isogeny Labs prime affine-chain F4 path.

use std::collections::{hash_map::DefaultHasher, BTreeMap, BTreeSet};
use std::hash::{Hash, Hasher};
use std::time::Instant;

use crypto_lib::ecc::Point;
use crypto_lib::ml_dataset::{
    curves, solvers,
    types::{CaseConfig, CaseData},
};
use serde_json::{json, Value};

fn config() -> CaseConfig {
    CaseConfig {
        family: "prime".into(),
        n: 7,
        m: 6,
        twist: false,
        curve_seed: 1310 ^ 0xc0de_cafe,
        generator_index: 0,
        key_index: 0,
        seed: 1310,
        factor_base_size: 2,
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
    let cfg = config();
    let generated = curves::generate_planted(&cfg).unwrap();
    let curve = curves::prime_curve(&generated.public_instance).unwrap();
    let points = generated.factor_base["points"]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| curves::prime_point(value, &curve).unwrap())
        .collect::<Vec<_>>();
    assert_eq!(points.len(), 2);
    let a = curve.a_fe();
    let mut rows = Vec::new();
    let mut kind_sequences = BTreeSet::new();
    let mut structures = BTreeSet::new();
    let mut root_structures = BTreeSet::new();
    for second_count in 0..=6 {
        let mut target = Point::Infinity;
        for position in 0..6 {
            target = target.add_vartime(&points[usize::from(position < second_count)], &a);
        }
        assert_ne!(target, Point::Infinity);
        let mut case = public_case(generated.clone());
        case.public_instance["target"] = point_json(&target);
        let start = Instant::now();
        let solved = solvers::solve(&cfg, &case).unwrap();
        let events = solved
            .artifacts
            .iter()
            .find(|a| a.path == "prime-f4-chain-events.jsonl")
            .unwrap();
        let (kinds, counts, structure, root_structure, root_metrics) = event_summary(&events.bytes);
        kind_sequences.insert(kinds.clone());
        structures.insert(structure.clone());
        root_structures.insert(root_structure.clone().unwrap());
        rows.push(json!({"second_count":second_count,"target":point_json(&target),
            "wall_ns":start.elapsed().as_nanos().to_string(),"status":solved.outcome["status"],
            "termination":solved.outcome["termination"],"counters":solved.outcome["counters"],
            "event_count":kinds.len(),"event_kinds":kinds,"event_kind_counts":counts,
            "coefficient_free_structural_hash":structure,"root_elimination_structural_hash":root_structure,
            "root_elimination_metrics":root_metrics}));
    }
    assert_eq!(
        (
            rows.len(),
            kind_sequences.len(),
            structures.len(),
            root_structures.len()
        ),
        (7, 1, 7, 7)
    );
    println!("{}",serde_json::to_string_pretty(&json!({
        "schema":"prime-f4-target-template-probe-v1",
        "scope":"one fixed ordinary prime-field toy curve and factor base; positive six-summand targets",
        "private_witness_visible_to_solver":false,
        "claim_boundary":"target-specialization stability probe only; no asymptotic claim",
        "summary":{"targets":rows.len(),"distinct_event_kind_sequences":kind_sequences.len(),
            "distinct_coefficient_free_structures":structures.len(),
            "distinct_root_elimination_structures":root_structures.len(),
            "naive_specialized_trace_reusable":false},"rows":rows})).unwrap());
}
