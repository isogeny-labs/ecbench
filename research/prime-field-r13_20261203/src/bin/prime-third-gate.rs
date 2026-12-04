//! Exponent-accounting gate for prime-field ECDLP index-calculus proposals.
//!
//! This is deliberately not an ECDLP solver. It rejects proposals which only
//! reach r^(1/3) after silently making point decomposition free. Exponents are
//! charged in powers of the prime subgroup order r.

use serde_json::{json, Value};

const RHO_EXPONENT: f64 = 0.5;
const TARGET_EXPONENT: f64 = 1.0 / 3.0;

fn mitm_row(m: usize) -> Value {
    assert!(m >= 2);
    let lower = m / 2;
    let upper = m.div_ceil(2);
    let beta = 1.0 / m as f64;
    let setup = upper as f64 * beta;
    let relation_collection = (lower + 1) as f64 * beta;
    let linear_algebra = 2.0 * beta;
    let descent = lower as f64 * beta;
    let total = setup
        .max(relation_collection)
        .max(linear_algebra)
        .max(descent);
    let oracle_beta = 1.0 / (m + 1) as f64;

    json!({
        "summands_m": m,
        "factor_base_beta": beta,
        "generic_mitm": {
            "setup_exponent": setup,
            "relation_collection_exponent": relation_collection,
            "linear_algebra_exponent": linear_algebra,
            "descent_exponent": descent,
            "memory_exponent": setup,
            "total_time_exponent": total,
            "beats_rho": total < RHO_EXPONENT,
            "meets_one_third": total <= TARGET_EXPONENT
        },
        "free_decomposition_oracle": {
            "admissible": false,
            "factor_base_beta": oracle_beta,
            "total_time_exponent": 2.0 * oracle_beta,
            "reason": "point decomposition is the dominant unproved algorithmic obligation"
        }
    })
}

fn candidate_ledger() -> Value {
    json!([
        {"lead":"generic group algorithm","status":"rejected","best_supported_exponent":0.5,
         "reason":"generic discrete-log lower bound; a qualifying algorithm must exploit coordinates"},
        {"lead":"prime-field Semaev small-coordinate factor base","status":"open obligation",
         "reason":"the advertised improvement is conditional on an efficient bounded point-decomposition solver"},
        {"lead":"generic meet-in-the-middle point decomposition","status":"rejected",
         "infimum_as_m_tends_to_infinity":0.5,"attained_for_finite_m":false,
         "reason":"the optimized finite-m exponent is (floor(m/2)+1)/m, strictly above 1/2"},
        {"lead":"generalized birthday or Wagner decomposition","status":"rejected for generic prime-order curves",
         "reason":"requires compatible filters; a prime-order group has no nontrivial quotient and coordinate bits are not homomorphisms"},
        {"lead":"summation-polynomial Groebner solving","status":"rejected",
         "reason":"published prime-field variants remain worse than rho and solving-degree control is unproved asymptotically"},
        {"lead":"explicit dense target-image eliminant","status":"rejected",
         "best_supported_exponent":1.0,
         "reason":"at B=r^(1/6), the generic six-summand target image has Theta(B^6)=Theta(r) roots and coefficients, exceeding the B^2 setup and storage budget"},
        {"lead":"literal numeric F4 schedule library","status":"rejected",
         "reason":"exhaustive t in F_127 produced 89 useful-row schedules at B=2 versus a B^2=4 toy storage budget; symbolic coefficient and pivot-branch representations are not ruled out"},
        {"lead":"explicit target-symbolic Macaulay pivots","status":"bounded lead only",
         "reason":"degrees 4, 5, and 6 kept target-coefficient degrees at 2, 3, and 4 with no actual specialization rank drop, but explicit pivot storage grew from 19 to 1313 field coefficients; circuit compression and asymptotic bounds remain open"},
        {"lead":"hash-consed symbolic coefficient circuits","status":"constant-factor only in the bounded probe",
         "reason":"shared Horner payloads used 35, 194, and 769 words at degrees 4, 5, and 6 versus explicit payloads of 19, 207, and 1313; no representation approached the toy B^2=4 budget and no field-wide stable square pivot basis was found"},
        {"lead":"generic-chart exceptional-target rejection","status":"bounded positive optimization",
         "reason":"exact chart determinants t, t^10, and 123*t^60 reject only t=0, reducing bounded fallback to one zero test and resampling; the monomial pattern has no asymptotic proof and coefficient-circuit storage remains over budget"},
        {"lead":"query-driven generic-chart reduction","status":"rejected by the bounded fully charged gate",
         "reason":"shift sharing reduces evaluation to 14 operations and reachable setup templates to 3, 3, and 38 coefficients, but maximum query work is 29, 129, and 1044 operations and RREF templates need 8, 19, and 103 coefficients versus toy budgets B=2 and B^2=4"},
        {"lead":"query-driven shift recurrence under factor-base scaling","status":"bounded scaling rejection",
         "reason":"ordinary numeric RREF at matched D-B increased query work 4.21x and 4.60x while B increased only 1.5x; the target-row trace below supersedes this as the best bounded implementation"},
        {"lead":"shift-template normalization cache","status":"promising bounded lead only",
         "reason":"an exact cached RREF reduced matched query-work ratios to 1.45x and 1.28x for a 1.5x B increase, but absolute work and cache storage miss the toy gates, only two sizes are measured, and no later-F4 or asymptotic recurrence is proved"},
        {"lead":"exact interaction-template cache","status":"constant-factor only in the bounded probe",
         "reason":"only B=2 degree 6 had reuse: 8 of 20 eliminations reduced query work from 597 to 469 operations but required 447 field elements and 4590 monomial words"},
        {"lead":"full-space Woodbury or Schur target updates","status":"bounded rejection",
         "reason":"M(t)-M(1) had full row rank for all 125 nonreference targets in every tested cell; the smaller B=3 fixed-chart ranks do not reconstruct the full off-chart RREF"},
        {"lead":"shared scalar Krylov recurrences","status":"bounded rejection as a solver",
         "reason":"scalar degrees were at most 4 but recurrences were target-specific in every nontrivial cell and diagnostic generation alone cost up to 42750 operations"},
        {"lead":"provenance-directed normalization","status":"constant-factor only",
         "reason":"removing numeric cache keys halves the optimistic storage but still misses B^2 except at B=3 degree 4 and does not reduce charged field operations"},
        {"lead":"multivariate module displacement recurrence","status":"promising bounded theorem and algorithm lead only",
         "reason":"the B=3 degree-5-to-6 correction has rank 9 but one four-element shift template; rank and measured work still exceed B and no general correction-generator recurrence is proved"},
        {"lead":"same-field genus-2 cover","status":"rejected",
         "reason":"the Isogeny Labs transfer ledger classifies every deployed prime-field row as boundary"},
        {"lead":"isogeny walks and ordinary-curve endomorphisms","status":"constant-factor only"},
        {"lead":"pairing transfer","status":"out of scope or boundary",
         "reason":"useful embedding degree is a weak special class"},
        {"lead":"secant monodromy and finite-field Chebotarev","status":"theorem lead only",
         "reason":"can justify relation probabilities but supplies neither decomposition nor faster linear algebra"},
        {"lead":"large-prime variants, affine cosets, and factor-base symmetries","status":"constant-factor only"}
    ])
}

fn report() -> Value {
    json!({
        "schema":"prime-field-r13-gate-v1",
        "scope":"classical single-target ECDLP in a prime-order subgroup of an ordinary curve over a prime field",
        "cost_unit":"exponent e in r^(e+o(1))",
        "baselines":{"pollard_rho_time":RHO_EXPONENT,"required_total_time":TARGET_EXPONENT},
        "model":{
            "factor_base_size":"B=r^beta",
            "relation_probability":"min(1, B^m/r)",
            "relations_required":"Theta(B)",
            "sparse_linear_algebra":"Theta(B^2) field operations and Theta(B) words for constant row weight",
            "single_target_descent":"charged separately",
            "preprocessing":"charged to the one target"
        },
        "critical_cell_m6_beta_1_6":{
            "setup_exponent":0.5,"relation_collection_exponent":2.0/3.0,
            "linear_algebra_exponent":1.0/3.0,"descent_exponent":0.5,
            "memory_exponent":0.5,"total_time_exponent":2.0/3.0
        },
        "next_solver_contract_m6_beta_1_6":{
            "representation":"balanced S3 tree compared with direct S7",
            "relation_probability_exponent":0.0,"relations_required_exponent":1.0/6.0,
            "maximum_amortized_decomposition_exponent":1.0/6.0,
            "maximum_setup_exponent":1.0/3.0,"maximum_memory_exponent":1.0/3.0,
            "linear_algebra_exponent":1.0/3.0,"descent_maximum_exponent":1.0/3.0,
            "proof_obligations":[
                "constant-probability completeness for ordinary prime-field curves",
                "all roots lift to exact signed elliptic-curve decompositions",
                "setup plus all relation queries has exponent at most 1/3",
                "memory has exponent at most 1/3",
                "the bound is asymptotic and does not assume bounded toy solving degree"
            ]
        },
        "shared_elimination_gate_m6_beta_1_6":{
            "factor_base_symbol":"B=r^(1/6)",
            "pair_sum_precomputation":{"entries":"B^2","setup_exponent":1.0/3.0,"memory_exponent":1.0/3.0,"admissible_by_itself":true},
            "generic_pair_set_three_sum":{"pair_set_size_exponent":1.0/3.0,"per_target_exponent":2.0/3.0,"all_B_relation_targets_exponent":5.0/6.0,"admissible":false},
            "generic_three_plus_three":{"setup_exponent":0.5,"memory_exponent":0.5,"per_target_exponent":0.5,"all_B_relation_targets_exponent":2.0/3.0,"admissible":false},
            "generic_four_plus_two":{"setup_exponent":2.0/3.0,"memory_exponent":2.0/3.0,"per_target_exponent":1.0/3.0,"all_B_relation_targets_exponent":0.5,"admissible":false},
            "dense_target_image_eliminant":{"generic_degree":"Theta(B^6)=Theta(r)","setup_exponent":1.0,"memory_exponent":1.0,"admissible":false,
                "claim_boundary":"does not rule out compressed or query-driven target-parametric representations"},
            "numeric_f4_schedule_library":{"toy_field_parameters":127,"toy_distinct_schedules":89,"toy_B2_budget":4,"admissible":false,
                "claim_boundary":"finite toy rejection of literal numeric schedules, not an asymptotic bound against symbolic parametric elimination"},
            "symbolic_macaulay_pivots":{"degrees_tested":[4,5,6],"generic_target_dependent_ranks":[1,10,55],"maximum_parameter_degrees":[2,3,4],
                "stored_field_coefficients":[19,207,1313],"actual_specialization_rank_drops":0,"toy_B2_budget":4,"admissible":false,
                "next_optimization":"seek structural circuit recurrences or query-driven elimination beyond value-deduplicated Horner DAGs",
                "claim_boundary":"bounded Macaulay slices only; no asymptotic circuit-size, later-F4, fallback, or fully charged cost bound"},
            "symbolic_coefficient_circuits":{"degrees_tested":[4,5,6],"unique_expanded_field_coefficients":[17,53,139],
                "hash_consed_horner_payload_words":[35,194,769],"explicit_payload_words":[19,207,1313],
                "numeric_pivot_signatures":[2,2,2],"inclusion_minimal_universal_column_pools":[2,19,95],
                "target_dependent_ranks":[1,10,55],"stable_square_basis_found":[false,false,false],
                "toy_B2_budget":4,"admissible":false,
                "claim_boundary":"bounded value-deduplication and deterministic pair-basis search, not an exhaustive stable-minor or asymptotic circuit lower bound"},
            "generic_chart_branch_polynomials":{"degrees_tested":[4,5,6],"matrix_ranks":[1,10,55],
                "determinants":["t","t^10","123*t^60"],"field_roots":[[0],[0],[0]],
                "compressed_branch_words":[2,2,2],"toy_B2_budget":4,"branch_test_admissible":true,
                "whole_solver_admissible":false,
                "claim_boundary":"bounded exact determinants only; no asymptotic monomial-pattern, coefficient-circuit, or full ECDLP cost bound"},
            "query_driven_chart":{"degrees_tested":[4,5,6],"shared_evaluation_operations":[14,14,14],
                "reachable_setup_template_words":[3,3,38],"rref_template_words":[8,19,103],
                "shift_shared_maximum_query_operations":[29,129,1044],"toy_B":2,"toy_B2_budget":4,
                "admissible":false,
                "claim_boundary":"fixed-B bounded degree slices with optimistic shift sharing; no factor-base scaling or full F4 bound"},
            "query_driven_B2_B3_scaling":{"matched_excess_degrees":[2,3],
                "B2_cells":[{"degree":4,"query_operations":29,"rref_template_words":8},{"degree":5,"query_operations":129,"rref_template_words":19}],
                "B3_cells":[{"degree":5,"query_operations":122,"rref_template_words":18},{"degree":6,"query_operations":593,"rref_template_words":30}],
                "query_operation_ratios":[4.206896551724138,4.596899224806202],"B_ratio":1.5,
                "admissible":false,
                "claim_boundary":"two deterministic planted factor bases on one toy curve; not nested bases, a full F4 run, or an asymptotic lower bound"},
            "target_row_normalization_trace":{"degrees_tested":[4,5,6],
                "B2_cells":[
                    {"degree":4,"maximum_row_eliminations":0,"normalization_templates":1,"cached_query_operations":29,"cache_field_elements":16},
                    {"degree":5,"maximum_row_eliminations":1,"normalization_templates":2,"cached_query_operations":57,"cache_field_elements":38},
                    {"degree":6,"maximum_row_eliminations":20,"normalization_templates":8,"cached_query_operations":597,"cache_field_elements":206}],
                "B3_cells":[
                    {"degree":4,"maximum_row_eliminations":0,"normalization_templates":1,"cached_query_operations":24,"cache_field_elements":18},
                    {"degree":5,"maximum_row_eliminations":0,"normalization_templates":2,"cached_query_operations":42,"cache_field_elements":36},
                    {"degree":6,"maximum_row_eliminations":1,"normalization_templates":3,"cached_query_operations":73,"cache_field_elements":60}],
                "matched_excess_degrees":[2,3],"cached_query_operation_ratios":[1.4482758620689655,1.280701754385965],
                "B_ratio":1.5,"ordinary_and_cached_rref_match_for_every_nonzero_target":true,
                "cached_work_fits_toy_B_in_every_cell":false,"cache_storage_fits_toy_B2_in_every_cell":false,
                "admissible":false,
                "claim_boundary":"two non-nested planted factor bases and bounded Macaulay slices; no later F4 execution or asymptotic interaction recurrence"},
            "structured_target_query_sweep":{
                "exact_interaction_cache":{"B2_degree6_hits":8,"events":20,"operations_before":597,"operations_after":469,
                    "cache_field_elements":447,"cache_monomial_words":4590,"admissible":false},
                "reference_update_ranks":{"dimensions":[1,10,55],"full_rank_nonreference_targets_per_cell":[125,125,125,125,125,125],
                    "B3_fixed_chart_ranks":[0,1,10],"full_space_woodbury_admissible":false},
                "scalar_krylov":{"B2_maximum_degrees":[1,2,4],"B3_maximum_degrees":[1,2,3],
                    "distinct_recurrences_except_B3_degree4":126,"maximum_diagnostic_operations":42750,"admissible":false},
                "optimistic_provenance_value_words":{"B2":[8,19,103],"B3":[9,18,30],"admissible":false},
                "module_displacement":[
                    {"B":2,"degrees":"4->5","joint_rank":0,"shift_templates":0,"template_words":0,"operations":0},
                    {"B":2,"degrees":"5->6","joint_rank":5,"shift_templates":5,"template_words":40,"operations":45},
                    {"B":3,"degrees":"4->5","joint_rank":1,"shift_templates":1,"template_words":4,"operations":5},
                    {"B":3,"degrees":"5->6","joint_rank":9,"shift_templates":1,"template_words":4,"operations":45}],
                "strongest_bounded_lead":"derive a general correction-generator recurrence for the one-template B=3 module displacement",
                "admissible":false,
                "claim_boundary":"bounded sparse diagnostics on one curve; scalar Krylov does not reconstruct the full RREF and no cross-degree asymptotic recurrence is proved"},
            "required_shared_elimination":{"maximum_setup_and_memory_exponent":1.0/3.0,"maximum_all_queries_exponent":1.0/3.0,"maximum_amortized_per_query_exponent":1.0/6.0,
                "missing_property":"coordinate-specific compression of target dependence; pair-table reuse alone is insufficient"}
        },
        "mitm_sweep":(2..=32).map(mitm_row).collect::<Vec<_>>(),
        "isogeny_labs_prime_toy_evidence":{
            "mitm_fitted_exponent":0.8406832362282202_f64,
            "mitm_ci95":[0.6459284285311702_f64,0.952810259922878_f64],
            "subtract_fitted_exponent":1.0054133004771053_f64,
            "subtract_ci95":[0.8804901426557046_f64,1.0768766701311252_f64],
            "warning":"toy measurements are supporting evidence, not an asymptotic proof"
        },
        "candidate_ledger":candidate_ledger(),
        "admissible_candidate_found":false,
        "blocking_obligation":"construct and prove a coordinate-specific prime-field point-decomposition algorithm whose fully charged setup, relation collection, sparse linear algebra, descent, and memory total r^(1/3+o(1))"
    })
}

fn validate(report: &Value) {
    assert_eq!(report["admissible_candidate_found"], false);
    assert_eq!(
        report["critical_cell_m6_beta_1_6"]["total_time_exponent"],
        json!(2.0 / 3.0)
    );
    let rows = report["mitm_sweep"].as_array().expect("MITM sweep array");
    assert_eq!(rows.len(), 31);
    for row in rows {
        assert!(row["generic_mitm"]["total_time_exponent"].as_f64().unwrap() > RHO_EXPONENT);
        assert_eq!(row["free_decomposition_oracle"]["admissible"], false);
    }
}

fn main() {
    let report = report();
    validate(&report);
    println!("{}", serde_json::to_string_pretty(&report).unwrap());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_finite_mitm_split_is_strictly_worse_than_rho() {
        for m in 2..=10_000 {
            assert!(
                mitm_row(m)["generic_mitm"]["total_time_exponent"]
                    .as_f64()
                    .unwrap()
                    > RHO_EXPONENT
            );
        }
    }

    #[test]
    fn oracle_rows_are_never_admissible() {
        for m in 5..=32 {
            let row = mitm_row(m);
            assert!(
                row["free_decomposition_oracle"]["total_time_exponent"]
                    .as_f64()
                    .unwrap()
                    <= TARGET_EXPONENT
            );
            assert_eq!(row["free_decomposition_oracle"]["admissible"], false);
        }
    }
}
