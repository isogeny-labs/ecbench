//! Matched toy experiment for the six-summand prime-field PDP.

use std::time::Instant;

use crypto_lib::ml_dataset::{
    curves, solvers,
    types::{CaseConfig, CaseData},
};
use serde_json::{json, Value};

fn config(n: u32, seed: u64, factor_base_size: usize, solver: &str) -> CaseConfig {
    CaseConfig {
        family: "prime".into(),
        n,
        m: 6,
        twist: false,
        curve_seed: seed ^ 0xc0de_cafe,
        generator_index: 0,
        key_index: 0,
        seed,
        factor_base_size,
        degree_bound: 10,
        work_limit: 100_000,
        solver: solver.into(),
    }
}

fn value_u64(value: &Value) -> Option<u64> {
    value
        .as_u64()
        .or_else(|| value.as_str().and_then(|text| text.parse().ok()))
}

fn selected_config(n: u32, start_seed: u64, ordinal: usize) -> Result<(CaseConfig, u64), String> {
    let mut accepted = 0;
    for offset in 0..512_u64 {
        let seed = start_seed + offset;
        let probe = config(n, seed, 2, "f4");
        let Ok(case) = curves::generate(&probe) else {
            continue;
        };
        let Some(r) = value_u64(&case.public_instance["curve"]["subgroup_order"]) else {
            continue;
        };
        let r_bits = u64::BITS - r.leading_zeros();
        if r_bits + 1 < n {
            continue;
        }
        if accepted == ordinal {
            let size = ((r as f64).powf(1.0 / 6.0).round() as usize).max(2);
            return Ok((config(n, seed, size, "f4"), offset + 1));
        }
        accepted += 1;
    }
    Err(format!(
        "no ordinal-{ordinal} large-prime-subgroup curve in 512 deterministic probes"
    ))
}

fn public_case(mut case: CaseData) -> CaseData {
    case.private_witness = Value::Null;
    case
}

fn run_solver(base: &CaseConfig, case: &CaseData, solver: &str) -> Value {
    let mut cfg = base.clone();
    cfg.solver = solver.into();
    let start = Instant::now();
    match solvers::solve(&cfg, case) {
        Ok(result) => json!({
            "solver":solver,"wall_ns":start.elapsed().as_nanos().to_string(),
            "outcome":result.outcome,
            "artifacts":result.artifacts.iter().map(|artifact|json!({
                "path":artifact.path,"role":artifact.role,
                "encoding":artifact.encoding,"bytes":artifact.bytes.len()
            })).collect::<Vec<_>>()
        }),
        Err(error) => {
            json!({"solver":solver,"wall_ns":start.elapsed().as_nanos().to_string(),"error":error})
        }
    }
}

fn main() {
    let mut rows = Vec::new();
    for n in [7_u32, 9, 11, 13] {
        for ordinal in 0..2 {
            let (cfg, selection_attempts) = match selected_config(n, 0x51a, ordinal) {
                Ok(selected) => selected,
                Err(error) => {
                    rows.push(json!({"n":n,"selection_error":error}));
                    continue;
                }
            };
            let seed = cfg.seed;
            let generated = match curves::generate_planted(&cfg) {
                Ok(case) => case,
                Err(error) => {
                    rows.push(json!({"n":n,"seed":seed,"generation_error":error}));
                    continue;
                }
            };
            let factor_base_points = generated.factor_base["points"]
                .as_array()
                .map_or(0, Vec::len);
            let subgroup_order = generated.public_instance["curve"]["subgroup_order"].clone();
            let case = public_case(generated);
            let solvers = ["f4", "root", "enumerate", "bsgs"]
                .into_iter()
                .map(|solver| run_solver(&cfg, &case, solver))
                .collect::<Vec<_>>();
            rows.push(json!({
                "n":n,"seed":seed,"selection_attempts":selection_attempts,
                "selection_rule":"subgroup_bits + 1 >= field_bits; independent of solver outcomes",
                "m":6,"subgroup_order":subgroup_order,"factor_base_points":factor_base_points,
                "private_witness_visible_to_solvers":false,"solvers":solvers
            }));
        }
    }
    println!("{}",serde_json::to_string_pretty(&json!({
        "schema":"prime-six-summand-toy-v1",
        "scope":"planted positive controls on ordinary prime-field toy curves",
        "claim_boundary":"correctness and implementation discrimination only; no cryptographic-size or asymptotic claim",
        "prediction":"exact enumeration finds every planted decomposition; F4/root either agree or expose a bounded/encoding limitation",
        "rows":rows
    })).unwrap());
}
