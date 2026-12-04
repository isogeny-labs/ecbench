//! Exhaustive toy-field census of target-parameter F4 trace schedules.

use std::collections::{hash_map::DefaultHasher, BTreeMap};
use std::hash::{Hash, Hasher};

use crypto_lib::cryptanalysis::f4_fp::{self, F4Options, Poly};
use crypto_lib::ml_dataset::{curves, solvers, types::CaseConfig};
use serde_json::{json, Value};

const M: usize = 6;

fn config() -> CaseConfig {
    CaseConfig {
        family: "prime".into(),
        n: 7,
        m: M,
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

fn chain_polynomials(p: u64, a: u64, b: u64, target_x: u64, codes: &[u64]) -> Vec<Poly> {
    let n_vars = 2 * M - 2;
    let mul = |x: u64, y: u64| ((x as u128 * y as u128) % p as u128) as u64;
    let neg = |x: u64| if x == 0 { 0 } else { p - x };
    let s3 = |variables: [Option<usize>; 3]| {
        let raw = [
            ([2, 2, 0], 1),
            ([2, 0, 2], 1),
            ([0, 2, 2], 1),
            ([2, 1, 1], neg(2)),
            ([1, 2, 1], neg(2)),
            ([1, 1, 2], neg(2)),
            ([1, 1, 0], neg(mul(2, a))),
            ([1, 0, 1], neg(mul(2, a))),
            ([0, 1, 1], neg(mul(2, a))),
            ([1, 0, 0], neg(mul(4, b))),
            ([0, 1, 0], neg(mul(4, b))),
            ([0, 0, 1], neg(mul(4, b))),
            ([0, 0, 0], mul(a, a)),
        ];
        let terms = raw
            .into_iter()
            .map(|(powers, mut coefficient)| {
                let mut exponents = vec![0; n_vars];
                for (axis, power) in powers.into_iter().enumerate() {
                    if let Some(variable) = variables[axis] {
                        exponents[variable] += power;
                    } else {
                        for _ in 0..power {
                            coefficient = mul(coefficient, target_x);
                        }
                    }
                }
                (exponents, coefficient)
            })
            .collect::<Vec<_>>();
        f4_fp::normalise(&terms, p, f4_fp::Ordering::Grevlex)
    };

    let mut polynomials = vec![s3([Some(0), Some(1), Some(M)])];
    for auxiliary in 1..M - 2 {
        polynomials.push(s3([
            Some(M + auxiliary - 1),
            Some(auxiliary + 1),
            Some(M + auxiliary),
        ]));
    }
    polynomials.push(s3([Some(2 * M - 3), Some(M - 1), None]));

    let mut membership = vec![1u64];
    for &x in codes {
        let mut next = vec![0; membership.len() + 1];
        for (power, coefficient) in membership.into_iter().enumerate() {
            next[power] = (next[power] + p - mul(coefficient, x)) % p;
            next[power + 1] = (next[power + 1] + coefficient) % p;
        }
        membership = next;
    }
    for leaf in 0..M {
        let terms = membership
            .iter()
            .enumerate()
            .map(|(power, coefficient)| {
                let mut exponents = vec![0; n_vars];
                exponents[leaf] = power as u32;
                (exponents, *coefficient)
            })
            .collect::<Vec<_>>();
        polynomials.push(f4_fp::normalise(&terms, p, f4_fp::Ordering::Grevlex));
    }
    polynomials
}

fn artifact_polynomials(bytes: &[u8], p: u64) -> Vec<Poly> {
    let value: Value = serde_json::from_slice(bytes).expect("prime F4 input");
    value["polynomials"]
        .as_array()
        .expect("polynomials")
        .iter()
        .map(|polynomial| {
            let terms = polynomial
                .as_array()
                .expect("terms")
                .iter()
                .map(|term| {
                    (
                        term["exponents"]
                            .as_array()
                            .expect("exponents")
                            .iter()
                            .map(|entry| entry.as_u64().expect("exponent") as u32)
                            .collect(),
                        term["coefficient"]
                            .as_str()
                            .expect("coefficient")
                            .parse()
                            .expect("u64 coefficient"),
                    )
                })
                .collect::<Vec<_>>();
            f4_fp::normalise(&terms, p, f4_fp::Ordering::Grevlex)
        })
        .collect()
}

fn digest(text: &str) -> String {
    let mut hasher = DefaultHasher::new();
    text.hash(&mut hasher);
    format!("{:016x}", hasher.finish())
}

fn main() {
    let cfg = config();
    let mut generated = curves::generate_planted(&cfg).expect("planted case");
    let curve = curves::prime_curve(&generated.public_instance).expect("prime curve");
    let p = curve.p.to_string().parse::<u64>().expect("word modulus");
    let a = curve.a.to_string().parse::<u64>().expect("word a");
    let b = curve.b.to_string().parse::<u64>().expect("word b");
    let mut codes = generated.factor_base["points"]
        .as_array()
        .expect("factor-base points")
        .iter()
        .map(|value| {
            curves::prime_point(value, &curve)
                .expect("factor-base point")
                .x_coord()
                .expect("affine factor-base point")
                .to_string()
                .parse::<u64>()
                .expect("word x")
        })
        .collect::<Vec<_>>();
    codes.sort_unstable();
    codes.dedup();
    assert_eq!(codes.len(), cfg.factor_base_size);

    let planted_target_x = generated.public_instance["target"]["x"]
        .as_str()
        .expect("target x")
        .parse::<u64>()
        .expect("word target x");
    generated.private_witness = Value::Null;
    let solved = solvers::solve(&cfg, &generated).expect("pinned solver");
    let artifact = solved
        .artifacts
        .iter()
        .find(|artifact| artifact.path == "prime-f4-input.json")
        .expect("prime F4 input artifact");
    assert_eq!(
        chain_polynomials(p, a, b, planted_target_x, &codes),
        artifact_polynomials(&artifact.bytes, p),
        "reconstructed public polynomial system differs from pinned solver"
    );

    let mut classes = BTreeMap::<String, Vec<u64>>::new();
    let mut observations = Vec::new();
    for target_x in 0..p {
        let input = chain_polynomials(p, a, b, target_x, &codes);
        let mut options = F4Options::new(f4_fp::Ordering::Grevlex, cfg.degree_bound.min(12));
        options.max_pairs_per_step = Some(cfg.work_limit.clamp(1, 256) as usize);
        let (report, trace) = f4_fp::f4_record(&input, 2 * M - 2, p, &options);
        let signature = serde_json::to_string(&trace).expect("trace JSON");
        classes.entry(signature.clone()).or_default().push(target_x);
        observations.push((
            target_x,
            signature,
            report.field_ops,
            report.degree_reached,
            report.solving_degree,
            report.steps,
            report.pairs_above_bound,
            report.timed_out,
        ));
    }
    assert_eq!(observations.len(), p as usize);
    assert!(observations.iter().all(|observation| !observation.7));

    let class_ids = classes
        .keys()
        .enumerate()
        .map(|(id, signature)| (signature.clone(), id))
        .collect::<BTreeMap<_, _>>();
    let class_rows = classes
        .iter()
        .map(|(signature, targets)| {
            json!({
                "class_id":class_ids[signature],
                "signature_hash":digest(signature),
                "target_count":targets.len(),
                "targets":targets
            })
        })
        .collect::<Vec<_>>();
    let rows = observations
        .iter()
        .map(
            |(target, signature, field_ops, degree, solving_degree, steps, above, timed_out)| {
                json!({
                    "target_x":target,
                    "class_id":class_ids[signature],
                    "field_ops":field_ops,
                    "degree_reached":degree,
                    "solving_degree":solving_degree,
                    "steps":steps,
                    "pairs_above_bound":above,
                    "timed_out":timed_out
                })
            },
        )
        .collect::<Vec<_>>();
    let largest_class = classes.values().map(Vec::len).max().unwrap_or(0);
    let singleton_classes = classes
        .values()
        .filter(|targets| targets.len() == 1)
        .count();
    let distinct_classes = classes.len();
    let budget_classes = cfg.factor_base_size * cfg.factor_base_size;

    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "schema":"prime-target-parameter-f4-branch-census-v1",
            "scope":"all target parameter values in one 7-bit field; root degree-bounded F4 only",
            "curve":{"field_modulus":p.to_string(),"a":a.to_string(),"b":b.to_string()},
            "factor_base_x":codes,
            "system_reconstruction_matches_pinned_solver":true,
            "private_witness_visible_to_solver":false,
            "summary":{
                "target_parameters":p,
                "distinct_trace_classes":distinct_classes,
                "largest_class_size":largest_class,
                "largest_class_fraction":largest_class as f64 / p as f64,
                "singleton_classes":singleton_classes,
                "B2_numeric_schedule_budget":budget_classes,
                "classes_fit_B2_numeric_schedule_budget":distinct_classes <= budget_classes,
                "all_runs_avoided_deadline":true,
                "admissible_r13_algorithm_found":false
            },
            "fully_charged_contract":{
                "factor_base_symbol":"B=r^(1/6)",
                "maximum_setup_and_storage":"B^2=r^(1/3)",
                "maximum_total_specialization_work":"B^2=r^(1/3)",
                "maximum_amortized_work_per_target":"B=r^(1/6)"
            },
            "claim_boundary":"exhaustive toy-field schedule census only; class growth and symbolic coefficient cost remain unproved asymptotically",
            "classes":class_rows,
            "rows":rows
        }))
        .unwrap()
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn target_parameter_only_changes_final_chain_equation() {
        let first = chain_polynomials(127, 3, 5, 7, &[11, 13]);
        let second = chain_polynomials(127, 3, 5, 9, &[11, 13]);
        assert_eq!(first.len(), 11);
        assert_eq!(first[..4], second[..4]);
        assert_ne!(first[4], second[4]);
        assert_eq!(first[5..], second[5..]);
    }

    #[test]
    fn every_polynomial_uses_ten_variables() {
        for polynomial in chain_polynomials(127, 3, 5, 7, &[11, 13]) {
            assert!(polynomial
                .iter()
                .all(|(exponents, _)| exponents.len() == 10));
        }
    }
}
