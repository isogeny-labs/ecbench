//! Fraction-free target-symbolic elimination on degree-4 through degree-6
//! Macaulay slices.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

use crypto_lib::cryptanalysis::{f4_fp, groebner_f4::cmp_monomial};
use serde_json::json;

const P: u64 = 127;
const A: u64 = 33;
const B: u64 = 77;
const M: usize = 6;
const N_VARS: usize = 2 * M - 2;

type Monomial = Vec<u32>;
type NumericRow = BTreeMap<Monomial, u64>;
type SymbolicRow = BTreeMap<Monomial, Uni>;

#[derive(Clone, Debug, PartialEq, Eq)]
struct Uni(Vec<u64>);

impl Uni {
    fn new(mut coefficients: Vec<u64>) -> Self {
        for coefficient in &mut coefficients {
            *coefficient %= P;
        }
        while coefficients.last() == Some(&0) {
            coefficients.pop();
        }
        Self(coefficients)
    }

    fn zero() -> Self {
        Self(Vec::new())
    }

    fn constant(value: u64) -> Self {
        Self::new(vec![value])
    }

    fn term(degree: usize, coefficient: u64) -> Self {
        let mut out = vec![0; degree + 1];
        out[degree] = coefficient % P;
        Self::new(out)
    }

    fn is_zero(&self) -> bool {
        self.0.is_empty()
    }

    fn degree(&self) -> Option<usize> {
        self.0.len().checked_sub(1)
    }

    fn add(&self, other: &Self) -> Self {
        let mut out = vec![0; self.0.len().max(other.0.len())];
        for (index, value) in self.0.iter().enumerate() {
            out[index] = (out[index] + value) % P;
        }
        for (index, value) in other.0.iter().enumerate() {
            out[index] = (out[index] + value) % P;
        }
        Self::new(out)
    }

    fn sub(&self, other: &Self) -> Self {
        let mut out = vec![0; self.0.len().max(other.0.len())];
        for (index, value) in self.0.iter().enumerate() {
            out[index] = (out[index] + value) % P;
        }
        for (index, value) in other.0.iter().enumerate() {
            out[index] = (out[index] + P - value) % P;
        }
        Self::new(out)
    }

    fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0; self.0.len() + other.0.len() - 1];
        for (left_degree, left) in self.0.iter().enumerate() {
            for (right_degree, right) in other.0.iter().enumerate() {
                out[left_degree + right_degree] =
                    (out[left_degree + right_degree] + left * right) % P;
            }
        }
        Self::new(out)
    }

    fn scale(&self, scalar: u64) -> Self {
        Self::new(
            self.0
                .iter()
                .map(|coefficient| coefficient * scalar % P)
                .collect(),
        )
    }

    fn eval(&self, value: u64) -> u64 {
        self.0.iter().rev().fold(0, |accumulator, coefficient| {
            (accumulator * value + coefficient) % P
        })
    }

    fn monic(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        self.scale(inv_mod(*self.0.last().unwrap()))
    }

    fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero());
        let mut remainder = self.clone();
        let mut quotient = vec![
            0;
            self.degree()
                .unwrap_or(0)
                .saturating_sub(divisor.degree().unwrap())
                + 1
        ];
        let divisor_degree = divisor.degree().unwrap();
        let divisor_lead_inverse = inv_mod(*divisor.0.last().unwrap());
        while !remainder.is_zero() && remainder.degree().unwrap() >= divisor_degree {
            let shift = remainder.degree().unwrap() - divisor_degree;
            let coefficient = remainder.0.last().unwrap() * divisor_lead_inverse % P;
            quotient[shift] = coefficient;
            remainder = remainder.sub(&divisor.mul(&Self::term(shift, coefficient)));
        }
        (Self::new(quotient), remainder)
    }

    fn div_exact(&self, divisor: &Self) -> Self {
        let (quotient, remainder) = self.div_rem(divisor);
        assert!(remainder.is_zero(), "non-exact polynomial division");
        quotient
    }

    fn gcd(mut left: Self, mut right: Self) -> Self {
        while !right.is_zero() {
            let (_, remainder) = left.div_rem(&right);
            left = right;
            right = remainder;
        }
        left.monic()
    }

    fn json(&self) -> serde_json::Value {
        json!({"coefficients":self.0,"degree":self.degree()})
    }
}

fn inv_mod(value: u64) -> u64 {
    assert_ne!(value % P, 0);
    let mut base = value % P;
    let mut exponent = P - 2;
    let mut accumulator = 1u64;
    while exponent > 0 {
        if exponent & 1 == 1 {
            accumulator = accumulator * base % P;
        }
        base = base * base % P;
        exponent >>= 1;
    }
    accumulator
}

fn monomial_cmp(left: &Monomial, right: &Monomial) -> Ordering {
    cmp_monomial(left, right, f4_fp::Ordering::Grevlex)
}

fn leading_monomial<T>(row: &BTreeMap<Monomial, T>) -> Option<Monomial> {
    row.keys()
        .max_by(|left, right| monomial_cmp(left, right))
        .cloned()
}

fn exact_degree_monomials(variables: usize, degree: usize) -> Vec<Monomial> {
    fn visit(variable: usize, remaining: usize, monomial: &mut Monomial, out: &mut Vec<Monomial>) {
        if variable + 1 == monomial.len() {
            monomial[variable] = remaining as u32;
            out.push(monomial.clone());
            return;
        }
        for exponent in 0..=remaining {
            monomial[variable] = exponent as u32;
            visit(variable + 1, remaining - exponent, monomial, out);
        }
    }
    let mut out = Vec::new();
    visit(0, degree, &mut vec![0; variables], &mut out);
    out
}

fn add_monomials(left: &Monomial, right: &Monomial) -> Monomial {
    left.iter().zip(right).map(|(x, y)| x + y).collect()
}

fn s3(variables: [Option<usize>; 3]) -> Vec<(Monomial, Uni)> {
    let mul = |x: u64, y: u64| x * y % P;
    let neg = |x: u64| if x == 0 { 0 } else { P - x };
    let raw = [
        ([2, 2, 0], 1),
        ([2, 0, 2], 1),
        ([0, 2, 2], 1),
        ([2, 1, 1], neg(2)),
        ([1, 2, 1], neg(2)),
        ([1, 1, 2], neg(2)),
        ([1, 1, 0], neg(mul(2, A))),
        ([1, 0, 1], neg(mul(2, A))),
        ([0, 1, 1], neg(mul(2, A))),
        ([1, 0, 0], neg(mul(4, B))),
        ([0, 1, 0], neg(mul(4, B))),
        ([0, 0, 1], neg(mul(4, B))),
        ([0, 0, 0], mul(A, A)),
    ];
    let mut merged = BTreeMap::<Monomial, Uni>::new();
    for (powers, coefficient) in raw {
        let mut monomial = vec![0; N_VARS];
        let mut parameter_degree = 0usize;
        for (axis, power) in powers.into_iter().enumerate() {
            if let Some(variable) = variables[axis] {
                monomial[variable] += power;
            } else {
                parameter_degree += power as usize;
            }
        }
        let term = Uni::term(parameter_degree, coefficient);
        let next = merged
            .get(&monomial)
            .map_or(term.clone(), |old| old.add(&term));
        if next.is_zero() {
            merged.remove(&monomial);
        } else {
            merged.insert(monomial, next);
        }
    }
    merged.into_iter().collect()
}

fn system() -> Vec<Vec<(Monomial, Uni)>> {
    let mut polynomials = vec![s3([Some(0), Some(1), Some(M)])];
    for auxiliary in 1..M - 2 {
        polynomials.push(s3([
            Some(M + auxiliary - 1),
            Some(auxiliary + 1),
            Some(M + auxiliary),
        ]));
    }
    polynomials.push(s3([Some(2 * M - 3), Some(M - 1), None]));
    let codes = [18u64, 72u64];
    for leaf in 0..M {
        let mut polynomial = Vec::new();
        let constant = codes[0] * codes[1] % P;
        let linear = (P - (codes[0] + codes[1]) % P) % P;
        for (power, coefficient) in [(0, constant), (1, linear), (2, 1)] {
            let mut monomial = vec![0; N_VARS];
            monomial[leaf] = power;
            polynomial.push((monomial, Uni::constant(coefficient)));
        }
        polynomials.push(polynomial);
    }
    polynomials
}

fn macaulay_rows(macaulay_degree: usize) -> (Vec<NumericRow>, Vec<SymbolicRow>, usize) {
    let mut constant_rows = Vec::new();
    let mut symbolic_rows = Vec::new();
    let mut columns = BTreeSet::new();
    for polynomial in system() {
        let degree = polynomial
            .iter()
            .map(|(monomial, _)| monomial.iter().map(|value| *value as usize).sum::<usize>())
            .max()
            .unwrap();
        for multiplier in exact_degree_monomials(N_VARS, macaulay_degree - degree) {
            let row = polynomial
                .iter()
                .map(|(monomial, coefficient)| {
                    (add_monomials(monomial, &multiplier), coefficient.clone())
                })
                .collect::<SymbolicRow>();
            columns.extend(row.keys().cloned());
            if row
                .values()
                .all(|coefficient| coefficient.degree().unwrap_or(0) == 0)
            {
                constant_rows.push(
                    row.into_iter()
                        .map(|(monomial, coefficient)| (monomial, coefficient.0[0]))
                        .collect(),
                );
            } else {
                symbolic_rows.push(row);
            }
        }
    }
    (constant_rows, symbolic_rows, columns.len())
}

fn subtract_numeric_multiple(row: &mut NumericRow, pivot: &NumericRow, factor: u64) {
    for (monomial, coefficient) in pivot {
        let current = row.get(monomial).copied().unwrap_or(0);
        let next = (current + P - factor * coefficient % P) % P;
        if next == 0 {
            row.remove(monomial);
        } else {
            row.insert(monomial.clone(), next);
        }
    }
}

fn numeric_rref(rows: Vec<NumericRow>) -> BTreeMap<Monomial, NumericRow> {
    let mut pivots = BTreeMap::<Monomial, NumericRow>::new();
    for mut row in rows {
        for (pivot_monomial, pivot) in &pivots {
            if let Some(factor) = row.get(pivot_monomial).copied() {
                subtract_numeric_multiple(&mut row, pivot, factor);
            }
        }
        let Some(leading) = leading_monomial(&row) else {
            continue;
        };
        let inverse = inv_mod(row[&leading]);
        for coefficient in row.values_mut() {
            *coefficient = *coefficient * inverse % P;
        }
        for pivot in pivots.values_mut() {
            if let Some(factor) = pivot.get(&leading).copied() {
                subtract_numeric_multiple(pivot, &row, factor);
            }
        }
        pivots.insert(leading, row);
    }
    pivots
}

fn reduce_by_constants(row: &mut SymbolicRow, pivots: &BTreeMap<Monomial, NumericRow>) {
    for (pivot_monomial, pivot) in pivots {
        let Some(factor) = row.get(pivot_monomial).cloned() else {
            continue;
        };
        for (monomial, coefficient) in pivot {
            let product = factor.scale(*coefficient);
            let current = row.get(monomial).cloned().unwrap_or_else(Uni::zero);
            let next = current.sub(&product);
            if next.is_zero() {
                row.remove(monomial);
            } else {
                row.insert(monomial.clone(), next);
            }
        }
    }
}

fn primitive(row: &mut SymbolicRow) -> Option<Uni> {
    let mut content = None;
    for coefficient in row.values() {
        content = Some(match content {
            None => coefficient.clone(),
            Some(old) => Uni::gcd(old, coefficient.clone()),
        });
    }
    let removed = content.filter(|value| value.degree().unwrap_or(0) > 0);
    if let Some(content) = &removed {
        for coefficient in row.values_mut() {
            *coefficient = coefficient.div_exact(content);
        }
    }
    if let Some(leading) = leading_monomial(row) {
        let lead_scalar = *row[&leading].0.last().unwrap();
        let inverse = inv_mod(lead_scalar);
        for coefficient in row.values_mut() {
            *coefficient = coefficient.scale(inverse);
        }
    }
    removed.map(|value| value.monic())
}

fn fraction_free_eliminate(
    mut rows: Vec<SymbolicRow>,
) -> (Vec<(Monomial, SymbolicRow)>, Vec<Uni>, u64) {
    let mut pivots = Vec::<(Monomial, SymbolicRow)>::new();
    let mut removed_contents = Vec::new();
    let mut polynomial_products = 0u64;
    for row in &mut rows {
        for (pivot_monomial, pivot) in &pivots {
            let Some(factor) = row.get(pivot_monomial).cloned() else {
                continue;
            };
            let pivot_factor = pivot[pivot_monomial].clone();
            let monomials = row
                .keys()
                .chain(pivot.keys())
                .cloned()
                .collect::<BTreeSet<_>>();
            let mut next = SymbolicRow::new();
            for monomial in monomials {
                let left = row
                    .get(&monomial)
                    .cloned()
                    .unwrap_or_else(Uni::zero)
                    .mul(&pivot_factor);
                let right = pivot
                    .get(&monomial)
                    .cloned()
                    .unwrap_or_else(Uni::zero)
                    .mul(&factor);
                polynomial_products += 2;
                let coefficient = left.sub(&right);
                if !coefficient.is_zero() {
                    next.insert(monomial, coefficient);
                }
            }
            *row = next;
            if let Some(content) = primitive(row) {
                removed_contents.push(content);
            }
        }
        if let Some(leading) = leading_monomial(row) {
            if let Some(content) = primitive(row) {
                removed_contents.push(content);
            }
            pivots.push((leading, row.clone()));
        }
    }
    (pivots, removed_contents, polynomial_products)
}

fn specialized_rank(rows: &[SymbolicRow], target: u64) -> usize {
    let numeric = rows
        .iter()
        .map(|row| {
            row.iter()
                .filter_map(|(monomial, coefficient)| {
                    let value = coefficient.eval(target);
                    (value != 0).then(|| (monomial.clone(), value))
                })
                .collect::<NumericRow>()
        })
        .collect();
    numeric_rref(numeric).len()
}

fn main() {
    let macaulay_degree = std::env::var("PRIME_SYMBOLIC_MACAULAY_DEGREE")
        .ok()
        .map(|value| value.parse::<usize>().expect("Macaulay degree"))
        .unwrap_or(5);
    assert!((4..=6).contains(&macaulay_degree));
    let (constant_rows, mut symbolic_rows, columns) = macaulay_rows(macaulay_degree);
    let expected_rows = match macaulay_degree {
        4 => (334, 1),
        5 => (1_360, 10),
        6 => (4_510, 55),
        _ => unreachable!(),
    };
    assert_eq!((constant_rows.len(), symbolic_rows.len()), expected_rows);
    let constant_pivots = numeric_rref(constant_rows);
    let mut removed_contents = Vec::new();
    for row in &mut symbolic_rows {
        reduce_by_constants(row, &constant_pivots);
        if let Some(content) = primitive(row) {
            removed_contents.push(content);
        }
    }
    let (symbolic_pivots, later_contents, polynomial_products) =
        fraction_free_eliminate(symbolic_rows.clone());
    removed_contents.extend(later_contents);
    let generic_symbolic_rank = symbolic_pivots.len();
    let branch_polynomials = symbolic_pivots
        .iter()
        .map(|(monomial, row)| (monomial, row[monomial].monic()))
        .collect::<Vec<_>>();
    let branch_roots = (0..P)
        .filter(|target| {
            branch_polynomials
                .iter()
                .any(|(_, polynomial)| polynomial.eval(*target) == 0)
                || removed_contents
                    .iter()
                    .any(|polynomial| polynomial.eval(*target) == 0)
        })
        .collect::<Vec<_>>();
    let ranks = (0..P)
        .map(|target| (target, specialized_rank(&symbolic_rows, target)))
        .collect::<Vec<_>>();
    let rank_drops = ranks
        .iter()
        .filter(|(_, rank)| *rank < generic_symbolic_rank)
        .map(|(target, rank)| json!({"target":target,"rank":rank}))
        .collect::<Vec<_>>();
    assert!(rank_drops
        .iter()
        .all(|drop| { branch_roots.contains(&drop["target"].as_u64().unwrap()) }));

    let maximum_parameter_degree = symbolic_pivots
        .iter()
        .flat_map(|(_, row)| row.values())
        .filter_map(Uni::degree)
        .max()
        .unwrap_or(0);
    let stored_field_coefficients = symbolic_pivots
        .iter()
        .flat_map(|(_, row)| row.values())
        .map(|coefficient| coefficient.0.len())
        .sum::<usize>();
    let branch_rows = branch_polynomials
        .iter()
        .map(|(monomial, polynomial)| {
            json!({"pivot_monomial":monomial,"polynomial":polynomial.json(),
                "roots":(0..P).filter(|target|polynomial.eval(*target)==0).collect::<Vec<_>>()})
        })
        .collect::<Vec<_>>();

    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "schema":"prime-symbolic-target-pivot-probe-v1",
            "scope":format!("degree-{macaulay_degree} Macaulay slice of the two-point six-summand affine-chain system over F_127[t]"),
            "matrix":{
                "degree":macaulay_degree,
                "columns_materialized":columns,
                "target_independent_rows":expected_rows.0,
                "target_dependent_rows":expected_rows.1,
                "target_independent_rank":constant_pivots.len(),
                "generic_target_dependent_rank":generic_symbolic_rank
            },
            "symbolic":{
                "pivot_branch_polynomials":branch_polynomials.len(),
                "removed_content_branch_polynomials":removed_contents.iter().map(Uni::json).collect::<Vec<_>>(),
                "distinct_branch_roots":branch_roots,
                "rank_drops":rank_drops,
                "maximum_parameter_degree":maximum_parameter_degree,
                "stored_field_coefficients":stored_field_coefficients,
                "fraction_free_polynomial_products":polynomial_products,
                "pivots":branch_rows
            },
            "fully_charged_gate":{
                "toy_B":2,
                "toy_B2_setup_and_storage_budget":4,
                "symbolic_storage_fits_toy_B2":stored_field_coefficients <= 4,
                "asymptotic_branch_degree_bound_proved":false,
                "admissible_r13_algorithm_found":false
            },
            "claim_boundary":"one bounded Macaulay slice; later F4 steps, symbolic circuit compression, specialization, fallback, relation collection, linear algebra, and descent remain unproved"
        }))
        .unwrap()
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polynomial_arithmetic_round_trips() {
        let left = Uni::new(vec![3, 2, 1]);
        let right = Uni::new(vec![5, 1]);
        let product = left.mul(&right);
        assert_eq!(product.div_exact(&right), left);
        assert_eq!(Uni::gcd(product, right.clone()), right.monic());
    }

    #[test]
    fn symbolic_system_has_only_one_target_dependent_equation() {
        let polynomials = system();
        assert_eq!(polynomials.len(), 11);
        assert_eq!(
            polynomials
                .iter()
                .filter(|polynomial| polynomial.iter().any(|(_, c)| c.degree().unwrap_or(0) > 0))
                .count(),
            1
        );
    }

    #[test]
    fn degree_five_row_counts_match_combinatorics() {
        let (constant, symbolic, _) = macaulay_rows(5);
        assert_eq!(constant.len(), 1_360);
        assert_eq!(symbolic.len(), 10);
    }

    #[test]
    fn degree_four_is_the_single_symbolic_row_control() {
        let (constant, symbolic, _) = macaulay_rows(4);
        assert_eq!(constant.len(), 334);
        assert_eq!(symbolic.len(), 1);
    }

    #[test]
    fn degree_six_row_counts_match_combinatorics() {
        let (constant, symbolic, _) = macaulay_rows(6);
        assert_eq!(constant.len(), 4_510);
        assert_eq!(symbolic.len(), 55);
    }
}
