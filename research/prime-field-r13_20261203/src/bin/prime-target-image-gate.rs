//! Degree gate for an explicit target-coordinate eliminant.
//!
//! For a fixed ordinary prime-field curve and factor base, enumerate the exact
//! affine x-image of all unordered six-summand multisets from the signed factor
//! base. The monic polynomial with exactly those x-coordinates as roots has
//! degree equal to the image size. Storing that polynomial explicitly must fit
//! the B^2 setup/storage budget of the r^(1/3) gate.

use std::collections::BTreeSet;

use crypto_lib::ecc::Point;
use crypto_lib::ml_dataset::{curves, types::CaseConfig};
use serde_json::{json, Value};

const SUMMANDS: usize = 6;

fn config(factor_base_size: usize) -> CaseConfig {
    CaseConfig {
        family: "prime".into(),
        n: 23,
        m: SUMMANDS,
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

fn binomial(n: usize, k: usize) -> u128 {
    let k = k.min(n - k);
    (0..k).fold(1u128, |value, i| value * (n - i) as u128 / (i + 1) as u128)
}

fn signed_points(values: &[Value], curve: &curves::ExactPrimeCurve) -> Vec<Point> {
    let mut signed = Vec::new();
    for value in values {
        let point = curves::prime_point(value, curve).expect("prime factor-base point");
        for candidate in [point.clone(), point.neg_vartime()] {
            if !signed.contains(&candidate) {
                signed.push(candidate);
            }
        }
    }
    signed
}

fn target_image(
    signed: &[Point],
    curve: &curves::ExactPrimeCurve,
) -> (BTreeSet<String>, u128, u64) {
    struct Walker<'a> {
        signed: &'a [Point],
        a: crypto_lib::ecc::FieldElement,
        affine_x: BTreeSet<String>,
        infinity_multisets: u128,
        addition_calls: u64,
    }

    impl Walker<'_> {
        fn visit(&mut self, start: usize, remaining: usize, sum: &Point) {
            if remaining == 0 {
                match sum {
                    Point::Infinity => self.infinity_multisets += 1,
                    Point::Affine { x, .. } => {
                        self.affine_x.insert(x.value.to_string());
                    }
                }
                return;
            }
            for index in start..self.signed.len() {
                self.addition_calls += 1;
                let next = sum.add_vartime(&self.signed[index], &self.a);
                self.visit(index, remaining - 1, &next);
            }
        }
    }

    let mut walker = Walker {
        signed,
        a: curve.a_fe(),
        affine_x: BTreeSet::new(),
        infinity_multisets: 0,
        addition_calls: 0,
    };
    walker.visit(0, SUMMANDS, &Point::Infinity);
    (
        walker.affine_x,
        walker.infinity_multisets,
        walker.addition_calls,
    )
}

fn fitted_exponent(rows: &[Value]) -> f64 {
    let points = rows
        .iter()
        .map(|row| {
            (
                (row["factor_base_size"].as_u64().unwrap() as f64).ln(),
                (row["target_image_degree"].as_u64().unwrap() as f64).ln(),
            )
        })
        .collect::<Vec<_>>();
    let mean_x = points.iter().map(|point| point.0).sum::<f64>() / points.len() as f64;
    let mean_y = points.iter().map(|point| point.1).sum::<f64>() / points.len() as f64;
    let covariance = points
        .iter()
        .map(|point| (point.0 - mean_x) * (point.1 - mean_y))
        .sum::<f64>();
    let variance = points
        .iter()
        .map(|point| (point.0 - mean_x).powi(2))
        .sum::<f64>();
    covariance / variance
}

fn main() {
    let mut rows = Vec::new();
    let generated = curves::generate_planted(&config(12)).expect("planted prime case");
    let curve = curves::prime_curve(&generated.public_instance).expect("prime curve");
    let factor_base = generated.factor_base["points"]
        .as_array()
        .expect("factor-base points");
    assert_eq!(factor_base.len(), 12);
    for factor_base_size in 2..=12 {
        let signed = signed_points(&factor_base[..factor_base_size], &curve);
        let (image, infinity_multisets, addition_calls) = target_image(&signed, &curve);
        let multiset_count = binomial(signed.len() + SUMMANDS - 1, SUMMANDS);
        let degree = image.len();
        let storage_budget = factor_base_size * factor_base_size;
        rows.push(json!({
            "factor_base_size":factor_base_size,
            "signed_points":signed.len(),
            "summands":SUMMANDS,
            "unordered_signed_multisets":multiset_count.to_string(),
            "infinity_multisets":infinity_multisets.to_string(),
            "affine_multisets":multiset_count.saturating_sub(infinity_multisets).to_string(),
            "target_image_degree":degree,
            "explicit_dense_coefficients":degree + 1,
            "setup_and_storage_budget_B2":storage_budget,
            "degree_over_B2":degree as f64 / storage_budget as f64,
            "fits_B2_explicit_eliminant_gate":degree < storage_budget,
            "enumeration_group_additions":addition_calls
        }));
    }
    assert!(rows
        .iter()
        .all(|row| row["fits_B2_explicit_eliminant_gate"] == false));
    let exponent = fitted_exponent(&rows);
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "schema":"prime-six-summand-target-image-gate-v1",
            "scope":"exact toy target-image enumeration; explicit univariate target eliminant only",
            "curve":{"field_modulus":curve.p.to_string(),"a":curve.a.to_string(),
                "b":curve.b.to_string(),"subgroup_order":curve.n.to_string()},
            "model":{
                "factor_base_symbol":"B=r^(1/6)",
                "signed_domain_size":"at most 2B",
                "unordered_input_bound":"binomial(2B+5,6)=Theta(B^6)",
                "explicit_target_eliminant_degree":"number of distinct affine target x-coordinates",
                "maximum_setup_and_storage":"B^2=r^(1/3)"
            },
            "summary":{
                "factor_base_sizes":"2..=12",
                "fitted_target_image_degree_exponent_in_B":exponent,
                "every_explicit_eliminant_exceeds_B2_budget":true,
                "admissible_r13_algorithm_found":false
            },
            "claim_boundary":"the exact enumeration rejects a dense explicit target-image polynomial on these toy instances; it is not a lower bound against compressed or query-driven symbolic elimination",
            "next_obligation":"construct a compressed/query-driven parametric representation and prove its setup, storage, specialization, and fallback costs fit the B^2 total and B amortized-query budgets",
            "rows":rows
        }))
        .unwrap()
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn signed_six_multiset_counts() {
        assert_eq!(binomial(9, 6), 84);
        assert_eq!(binomial(21, 6), 54_264);
    }

    #[test]
    fn binomial_is_symmetric() {
        for n in 1..20 {
            for k in 0..=n {
                assert_eq!(binomial(n, k), binomial(n, n - k));
            }
        }
    }
}
