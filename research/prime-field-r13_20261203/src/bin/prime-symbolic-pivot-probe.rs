//! Fraction-free target-symbolic elimination on degree-4 through degree-6
//! Macaulay slices.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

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

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct InteractionTemplate {
    row: Vec<(Monomial, u64)>,
    pivot: Vec<(Monomial, u64)>,
    row_offset: Monomial,
    pivot_offset: Monomial,
    factor: u64,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Uni(Vec<u64>);

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum CircuitNode {
    Constant(u64),
    Parameter,
    Add(usize, usize),
    Multiply(usize, usize),
}

#[derive(Default)]
struct CircuitArena {
    nodes: Vec<CircuitNode>,
    ids: BTreeMap<CircuitNode, usize>,
}

impl CircuitArena {
    fn intern(&mut self, node: CircuitNode) -> usize {
        if let Some(id) = self.ids.get(&node) {
            return *id;
        }
        let id = self.nodes.len();
        self.nodes.push(node.clone());
        self.ids.insert(node, id);
        id
    }

    fn constant(&mut self, value: u64) -> usize {
        self.intern(CircuitNode::Constant(value % P))
    }

    fn parameter(&mut self) -> usize {
        self.intern(CircuitNode::Parameter)
    }

    fn is_constant(&self, id: usize, value: u64) -> bool {
        self.nodes[id] == CircuitNode::Constant(value % P)
    }

    fn add(&mut self, mut left: usize, mut right: usize) -> usize {
        if self.is_constant(left, 0) {
            return right;
        }
        if self.is_constant(right, 0) {
            return left;
        }
        if left > right {
            std::mem::swap(&mut left, &mut right);
        }
        self.intern(CircuitNode::Add(left, right))
    }

    fn multiply(&mut self, mut left: usize, mut right: usize) -> usize {
        if self.is_constant(left, 0) || self.is_constant(right, 0) {
            return self.constant(0);
        }
        if self.is_constant(left, 1) {
            return right;
        }
        if self.is_constant(right, 1) {
            return left;
        }
        if left > right {
            std::mem::swap(&mut left, &mut right);
        }
        self.intern(CircuitNode::Multiply(left, right))
    }

    fn encode_horner(&mut self, polynomial: &Uni) -> usize {
        if polynomial.is_zero() {
            return self.constant(0);
        }
        let parameter = self.parameter();
        let mut coefficients = polynomial.0.iter().rev();
        let mut accumulator = self.constant(*coefficients.next().unwrap());
        for coefficient in coefficients {
            let product = self.multiply(accumulator, parameter);
            let constant = self.constant(*coefficient);
            accumulator = self.add(product, constant);
        }
        accumulator
    }

    fn evaluate(&self, target: u64) -> Vec<u64> {
        let mut values = Vec::with_capacity(self.nodes.len());
        for node in &self.nodes {
            let value = match *node {
                CircuitNode::Constant(value) => value,
                CircuitNode::Parameter => target % P,
                CircuitNode::Add(left, right) => (values[left] + values[right]) % P,
                CircuitNode::Multiply(left, right) => values[left] * values[right] % P,
            };
            values.push(value);
        }
        values
    }
}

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

fn factor_base_codes(factor_base_size: usize) -> &'static [u64] {
    match factor_base_size {
        2 => &[18, 72],
        3 => &[43, 71, 74],
        _ => panic!("factor-base size must be 2 or 3"),
    }
}

fn vanishing_polynomial(roots: &[u64]) -> Vec<u64> {
    let mut coefficients = vec![1u64];
    for root in roots {
        let mut next = vec![0; coefficients.len() + 1];
        for (degree, coefficient) in coefficients.iter().enumerate() {
            next[degree] = (next[degree] + P - coefficient * root % P) % P;
            next[degree + 1] = (next[degree + 1] + coefficient) % P;
        }
        coefficients = next;
    }
    coefficients
}

fn system(factor_base_size: usize) -> Vec<Vec<(Monomial, Uni)>> {
    let mut polynomials = vec![s3([Some(0), Some(1), Some(M)])];
    for auxiliary in 1..M - 2 {
        polynomials.push(s3([
            Some(M + auxiliary - 1),
            Some(auxiliary + 1),
            Some(M + auxiliary),
        ]));
    }
    polynomials.push(s3([Some(2 * M - 3), Some(M - 1), None]));
    let factor_base_polynomial = vanishing_polynomial(factor_base_codes(factor_base_size));
    for leaf in 0..M {
        let mut polynomial = Vec::new();
        for (power, coefficient) in factor_base_polynomial.iter().copied().enumerate() {
            let mut monomial = vec![0; N_VARS];
            monomial[leaf] = power as u32;
            polynomial.push((monomial, Uni::constant(coefficient)));
        }
        polynomials.push(polynomial);
    }
    polynomials
}

fn macaulay_rows(
    macaulay_degree: usize,
    factor_base_size: usize,
) -> (Vec<NumericRow>, Vec<SymbolicRow>, usize) {
    let mut constant_rows = Vec::new();
    let mut symbolic_rows = Vec::new();
    let mut columns = BTreeSet::new();
    for polynomial in system(factor_base_size) {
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

#[derive(Clone, Default)]
struct NumericStats {
    field_multiplications: usize,
    field_additions: usize,
    field_inversions: usize,
    normalization_multiplications: usize,
    elimination_multiplications: usize,
    normalization_templates: BTreeSet<Vec<(Monomial, u64)>>,
    interaction_templates: BTreeSet<InteractionTemplate>,
    interaction_cache_hits: usize,
    interaction_cache_field_elements: usize,
    interaction_cache_monomial_words: usize,
    row_eliminations: usize,
    peak_row_nonzeros: usize,
    peak_matrix_nonzeros: usize,
}

impl NumericStats {
    fn add_assign(&mut self, other: &Self) {
        self.field_multiplications += other.field_multiplications;
        self.field_additions += other.field_additions;
        self.field_inversions += other.field_inversions;
        self.normalization_multiplications += other.normalization_multiplications;
        self.elimination_multiplications += other.elimination_multiplications;
        self.normalization_templates
            .extend(other.normalization_templates.iter().cloned());
        self.interaction_templates
            .extend(other.interaction_templates.iter().cloned());
        self.interaction_cache_hits += other.interaction_cache_hits;
        self.interaction_cache_field_elements += other.interaction_cache_field_elements;
        self.interaction_cache_monomial_words += other.interaction_cache_monomial_words;
        self.row_eliminations += other.row_eliminations;
        self.peak_row_nonzeros = self.peak_row_nonzeros.max(other.peak_row_nonzeros);
        self.peak_matrix_nonzeros = self.peak_matrix_nonzeros.max(other.peak_matrix_nonzeros);
    }

    fn total_field_operations(&self) -> usize {
        self.field_multiplications + self.field_additions + self.field_inversions
    }

    fn json(&self) -> serde_json::Value {
        json!({
            "field_multiplications":self.field_multiplications,
            "field_additions":self.field_additions,
            "field_inversions":self.field_inversions,
            "normalization_multiplications":self.normalization_multiplications,
            "elimination_multiplications":self.elimination_multiplications,
            "normalization_shift_templates":self.normalization_templates.len(),
            "interaction_templates":self.interaction_templates.len(),
            "interaction_cache_hits":self.interaction_cache_hits,
            "interaction_cache_field_elements":self.interaction_cache_field_elements,
            "interaction_cache_monomial_words":self.interaction_cache_monomial_words,
            "total_field_operations":self.total_field_operations(),
            "row_eliminations":self.row_eliminations,
            "peak_row_nonzeros":self.peak_row_nonzeros,
            "peak_matrix_nonzeros":self.peak_matrix_nonzeros
        })
    }
}

fn subtract_numeric_multiple(
    row: &mut NumericRow,
    pivot: &NumericRow,
    factor: u64,
    stats: &mut NumericStats,
) {
    stats.row_eliminations += 1;
    for (monomial, coefficient) in pivot {
        let current = row.get(monomial).copied().unwrap_or(0);
        let next = (current + P - factor * coefficient % P) % P;
        stats.field_multiplications += 1;
        stats.elimination_multiplications += 1;
        stats.field_additions += 1;
        if next == 0 {
            row.remove(monomial);
        } else {
            row.insert(monomial.clone(), next);
        }
    }
    stats.peak_row_nonzeros = stats.peak_row_nonzeros.max(row.len());
}

fn row_shift(row: &NumericRow) -> Monomial {
    let mut minimum = vec![u32::MAX; N_VARS];
    for monomial in row.keys() {
        for (index, exponent) in monomial.iter().enumerate() {
            minimum[index] = minimum[index].min(*exponent);
        }
    }
    minimum
}

fn componentwise_min(left: &Monomial, right: &Monomial) -> Monomial {
    left.iter()
        .zip(right)
        .map(|(left, right)| (*left).min(*right))
        .collect()
}

fn subtract_monomials(left: &Monomial, right: &Monomial) -> Monomial {
    left.iter()
        .zip(right)
        .map(|(left, right)| left - right)
        .collect()
}

fn relative_row(row: &NumericRow, anchor: &Monomial) -> Vec<(Monomial, u64)> {
    row.iter()
        .map(|(monomial, coefficient)| (subtract_monomials(monomial, anchor), *coefficient))
        .collect()
}

fn shifted_template(template: &[(Monomial, u64)], shift: &Monomial) -> NumericRow {
    template
        .iter()
        .map(|(monomial, coefficient)| {
            (
                monomial
                    .iter()
                    .zip(shift)
                    .map(|(exponent, offset)| exponent + offset)
                    .collect(),
                *coefficient,
            )
        })
        .collect()
}

fn subtract_numeric_multiple_with_cache(
    row: &mut NumericRow,
    pivot: &NumericRow,
    factor: u64,
    stats: &mut NumericStats,
    cache: Option<&mut BTreeMap<InteractionTemplate, Vec<(Monomial, u64)>>>,
) {
    let destination_shift = row_shift(row);
    let pivot_shift = row_shift(pivot);
    let anchor = componentwise_min(&destination_shift, &pivot_shift);
    let key = InteractionTemplate {
        row: shift_normalized_row(row),
        pivot: shift_normalized_row(pivot),
        row_offset: subtract_monomials(&destination_shift, &anchor),
        pivot_offset: subtract_monomials(&pivot_shift, &anchor),
        factor,
    };
    stats.interaction_templates.insert(key.clone());
    if let Some(cache) = cache {
        if let Some(output) = cache.get(&key) {
            stats.row_eliminations += 1;
            stats.interaction_cache_hits += 1;
            *row = shifted_template(output, &anchor);
            stats.peak_row_nonzeros = stats.peak_row_nonzeros.max(row.len());
            return;
        }
        subtract_numeric_multiple(row, pivot, factor, stats);
        let output = relative_row(row, &anchor);
        stats.interaction_cache_field_elements +=
            key.row.len() + key.pivot.len() + 1 + output.len();
        stats.interaction_cache_monomial_words +=
            N_VARS * (key.row.len() + key.pivot.len() + output.len() + 2);
        cache.insert(key, output);
    } else {
        subtract_numeric_multiple(row, pivot, factor, stats);
    }
}

fn numeric_rref_internal(
    rows: Vec<NumericRow>,
    share_normalization: bool,
    share_interaction: bool,
) -> (BTreeMap<Monomial, NumericRow>, NumericStats) {
    let mut pivots = BTreeMap::<Monomial, NumericRow>::new();
    let mut stats = NumericStats::default();
    let mut normalization_cache = BTreeMap::<Vec<(Monomial, u64)>, Vec<(Monomial, u64)>>::new();
    let mut interaction_cache = BTreeMap::<InteractionTemplate, Vec<(Monomial, u64)>>::new();
    let mut pivot_nonzeros = 0usize;
    for mut row in rows {
        stats.peak_row_nonzeros = stats.peak_row_nonzeros.max(row.len());
        stats.peak_matrix_nonzeros = stats.peak_matrix_nonzeros.max(pivot_nonzeros + row.len());
        for (pivot_monomial, pivot) in &pivots {
            if let Some(factor) = row.get(pivot_monomial).copied() {
                subtract_numeric_multiple_with_cache(
                    &mut row,
                    pivot,
                    factor,
                    &mut stats,
                    share_interaction.then_some(&mut interaction_cache),
                );
                stats.peak_matrix_nonzeros =
                    stats.peak_matrix_nonzeros.max(pivot_nonzeros + row.len());
            }
        }
        let Some(leading) = leading_monomial(&row) else {
            continue;
        };
        let shift = row_shift(&row);
        let template = shift_normalized_row(&row);
        stats.normalization_templates.insert(template.clone());
        if share_normalization {
            if let Some(normalized_template) = normalization_cache.get(&template) {
                row = shifted_template(normalized_template, &shift);
            } else {
                let inverse = inv_mod(row[&leading]);
                stats.field_inversions += 1;
                stats.field_multiplications += row.len();
                stats.normalization_multiplications += row.len();
                for coefficient in row.values_mut() {
                    *coefficient = *coefficient * inverse % P;
                }
                normalization_cache.insert(template, shift_normalized_row(&row));
            }
        } else {
            let inverse = inv_mod(row[&leading]);
            stats.field_inversions += 1;
            stats.field_multiplications += row.len();
            stats.normalization_multiplications += row.len();
            for coefficient in row.values_mut() {
                *coefficient = *coefficient * inverse % P;
            }
        }
        assert_eq!(row[&leading], 1);
        for pivot in pivots.values_mut() {
            if let Some(factor) = pivot.get(&leading).copied() {
                let old_nonzeros = pivot.len();
                subtract_numeric_multiple_with_cache(
                    pivot,
                    &row,
                    factor,
                    &mut stats,
                    share_interaction.then_some(&mut interaction_cache),
                );
                pivot_nonzeros = pivot_nonzeros + pivot.len() - old_nonzeros;
                stats.peak_matrix_nonzeros =
                    stats.peak_matrix_nonzeros.max(pivot_nonzeros + row.len());
            }
        }
        pivot_nonzeros += row.len();
        pivots.insert(leading, row);
        stats.peak_matrix_nonzeros = stats.peak_matrix_nonzeros.max(pivot_nonzeros);
    }
    (pivots, stats)
}

fn numeric_rref_with_stats(
    rows: Vec<NumericRow>,
) -> (BTreeMap<Monomial, NumericRow>, NumericStats) {
    numeric_rref_internal(rows, false, false)
}

fn numeric_rref_with_shared_normalization(
    rows: Vec<NumericRow>,
) -> (BTreeMap<Monomial, NumericRow>, NumericStats) {
    numeric_rref_internal(rows, true, false)
}

fn numeric_rref_with_shared_templates(
    rows: Vec<NumericRow>,
) -> (BTreeMap<Monomial, NumericRow>, NumericStats) {
    numeric_rref_internal(rows, true, true)
}

fn numeric_rref(rows: Vec<NumericRow>) -> BTreeMap<Monomial, NumericRow> {
    numeric_rref_with_stats(rows).0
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

fn coefficient_circuit(pivots: &[(Monomial, SymbolicRow)]) -> serde_json::Value {
    let coefficients = pivots
        .iter()
        .flat_map(|(_, row)| row.values())
        .collect::<Vec<_>>();
    let unique = coefficients
        .iter()
        .map(|coefficient| (*coefficient).clone())
        .collect::<BTreeSet<_>>();
    let unique_expanded_coefficients = unique
        .iter()
        .map(|coefficient| coefficient.0.len())
        .sum::<usize>();
    let mut arena = CircuitArena::default();
    let roots = unique
        .iter()
        .map(|coefficient| (coefficient.clone(), arena.encode_horner(coefficient)))
        .collect::<BTreeMap<_, _>>();
    for target in 0..P {
        let values = arena.evaluate(target);
        for (polynomial, root) in &roots {
            assert_eq!(values[*root], polynomial.eval(target));
        }
    }
    let constants = arena
        .nodes
        .iter()
        .filter(|node| matches!(node, CircuitNode::Constant(_)))
        .count();
    let parameters = arena
        .nodes
        .iter()
        .filter(|node| matches!(node, CircuitNode::Parameter))
        .count();
    let additions = arena
        .nodes
        .iter()
        .filter(|node| matches!(node, CircuitNode::Add(_, _)))
        .count();
    let multiplications = arena
        .nodes
        .iter()
        .filter(|node| matches!(node, CircuitNode::Multiply(_, _)))
        .count();
    let operation_nodes = additions + multiplications;
    let compact_payload_words = constants + 2 * operation_nodes + coefficients.len();
    json!({
        "coefficient_occurrences":coefficients.len(),
        "distinct_polynomial_values":unique.len(),
        "unique_expanded_field_coefficients":unique_expanded_coefficients,
        "horner_dag_nodes":arena.nodes.len(),
        "constant_nodes":constants,
        "parameter_nodes":parameters,
        "addition_nodes":additions,
        "multiplication_nodes":multiplications,
        "edges":2 * operation_nodes,
        "compact_payload_words":compact_payload_words,
        "encoding":"hash-consed Horner DAG; payload counts one word per constant, two child references per operation, and one root reference per coefficient occurrence; node tags and row monomials excluded",
        "exhaustive_evaluation_matches_expanded_polynomials":true
    })
}

fn specialized_rows(rows: &[SymbolicRow], target: u64) -> Vec<NumericRow> {
    rows.iter()
        .map(|row| {
            row.iter()
                .filter_map(|(monomial, coefficient)| {
                    let value = coefficient.eval(target);
                    (value != 0).then(|| (monomial.clone(), value))
                })
                .collect()
        })
        .collect()
}

fn evaluate_polynomial_with_stats(coefficient: &Uni, target: u64, stats: &mut NumericStats) -> u64 {
    let mut terms = coefficient.0.iter().rev();
    let mut value = *terms.next().unwrap();
    for term in terms {
        value = (value * target + term) % P;
        stats.field_multiplications += 1;
        stats.field_additions += 1;
    }
    value
}

fn specialize_row_from_values(row: &SymbolicRow, values: &BTreeMap<Uni, u64>) -> NumericRow {
    row.iter()
        .filter_map(|(monomial, coefficient)| {
            let value = values[coefficient];
            (value != 0).then(|| (monomial.clone(), value))
        })
        .collect()
}

fn reduce_numeric_by_constants(
    row: &mut NumericRow,
    pivots: &BTreeMap<Monomial, NumericRow>,
) -> (NumericStats, BTreeSet<Monomial>) {
    let mut stats = NumericStats {
        peak_row_nonzeros: row.len(),
        peak_matrix_nonzeros: row.len(),
        ..NumericStats::default()
    };
    let mut touched = BTreeSet::new();
    for (pivot_monomial, pivot) in pivots {
        if let Some(factor) = row.get(pivot_monomial).copied() {
            touched.insert(pivot_monomial.clone());
            subtract_numeric_multiple(row, pivot, factor, &mut stats);
        }
    }
    (stats, touched)
}

fn distribution(values: &[usize]) -> serde_json::Value {
    assert!(!values.is_empty());
    let mut sorted = values.to_vec();
    sorted.sort_unstable();
    let total = sorted.iter().sum::<usize>();
    json!({
        "minimum":sorted[0],
        "median":sorted[sorted.len() / 2],
        "maximum":sorted[sorted.len() - 1],
        "mean":total as f64 / sorted.len() as f64,
        "sum":total
    })
}

fn numeric_row_difference(left: &NumericRow, right: &NumericRow) -> NumericRow {
    let mut difference = left.clone();
    for (monomial, coefficient) in right {
        let current = difference.get(monomial).copied().unwrap_or(0);
        let next = (current + P - coefficient) % P;
        if next == 0 {
            difference.remove(monomial);
        } else {
            difference.insert(monomial.clone(), next);
        }
    }
    difference
}

fn restrict_numeric_rows(rows: &[NumericRow], columns: &BTreeSet<Monomial>) -> Vec<NumericRow> {
    rows.iter()
        .map(|row| {
            row.iter()
                .filter(|(monomial, _)| columns.contains(*monomial))
                .map(|(monomial, coefficient)| (monomial.clone(), *coefficient))
                .collect()
        })
        .collect()
}

fn chart_matrix(rows: &[NumericRow], columns: &[Monomial]) -> Vec<Vec<u64>> {
    rows.iter()
        .map(|row| {
            columns
                .iter()
                .map(|column| row.get(column).copied().unwrap_or(0))
                .collect()
        })
        .collect()
}

fn scalar_krylov_sequence(matrix: &[Vec<u64>], length: usize) -> (Vec<u64>, usize) {
    let dimension = matrix.len();
    assert!(matrix.iter().all(|row| row.len() == dimension));
    let left = (1..=dimension)
        .map(|index| index as u64 % P)
        .collect::<Vec<_>>();
    let mut vector = vec![1; dimension];
    let mut sequence = Vec::with_capacity(length);
    let mut operations = 0usize;
    for step in 0..length {
        let mut scalar = 0u64;
        for (coefficient, value) in left.iter().zip(&vector) {
            scalar = (scalar + coefficient * value) % P;
            operations += 2;
        }
        sequence.push(scalar);
        if step + 1 == length {
            break;
        }
        let mut next = vec![0; dimension];
        for (row_index, row) in matrix.iter().enumerate() {
            for (coefficient, value) in row.iter().zip(&vector) {
                if *coefficient != 0 {
                    next[row_index] = (next[row_index] + coefficient * value) % P;
                    operations += 2;
                }
            }
        }
        vector = next;
    }
    (sequence, operations)
}

fn berlekamp_massey(sequence: &[u64]) -> Vec<u64> {
    let mut current = vec![1u64];
    let mut previous = vec![1u64];
    let mut length = 0usize;
    let mut shift = 1usize;
    let mut previous_discrepancy = 1u64;
    for index in 0..sequence.len() {
        let mut discrepancy = sequence[index];
        for offset in 1..=length {
            discrepancy = (discrepancy + current[offset] * sequence[index - offset]) % P;
        }
        if discrepancy == 0 {
            shift += 1;
            continue;
        }
        let scale = discrepancy * inv_mod(previous_discrepancy) % P;
        let old = current.clone();
        if current.len() < previous.len() + shift {
            current.resize(previous.len() + shift, 0);
        }
        for (offset, coefficient) in previous.iter().enumerate() {
            let position = offset + shift;
            current[position] = (current[position] + P - scale * coefficient % P) % P;
        }
        if 2 * length <= index {
            length = index + 1 - length;
            previous = old;
            previous_discrepancy = discrepancy;
            shift = 1;
        } else {
            shift += 1;
        }
    }
    current.resize(length + 1, 0);
    current
}

fn recurrence_holds(sequence: &[u64], recurrence: &[u64], start: usize) -> bool {
    let degree = recurrence.len() - 1;
    (start.max(degree)..sequence.len()).all(|index| {
        let mut value = sequence[index];
        for offset in 1..=degree {
            value = (value + recurrence[offset] * sequence[index - offset]) % P;
        }
        value == 0
    })
}

fn shift_normalized_row(row: &NumericRow) -> Vec<(Monomial, u64)> {
    let minimum = row_shift(row);
    row.iter()
        .map(|(monomial, coefficient)| {
            (
                monomial
                    .iter()
                    .zip(&minimum)
                    .map(|(exponent, offset)| exponent - offset)
                    .collect(),
                *coefficient,
            )
        })
        .collect()
}

fn query_driven_benchmark(
    raw_symbolic_rows: &[SymbolicRow],
    constant_pivots: &BTreeMap<Monomial, NumericRow>,
    constant_setup_stats: &NumericStats,
    constant_input_rows: usize,
    constant_input_nonzeros: usize,
    expected_rank: usize,
) -> serde_json::Value {
    let constant_pivot_nonzeros = constant_pivots.values().map(BTreeMap::len).sum::<usize>();
    let raw_template_occurrences = raw_symbolic_rows.iter().map(BTreeMap::len).sum::<usize>();
    let raw_template_field_coefficients = raw_symbolic_rows
        .iter()
        .flat_map(|row| row.values())
        .map(|coefficient| coefficient.0.len())
        .sum::<usize>();
    let unique_template_polynomials = raw_symbolic_rows
        .iter()
        .flat_map(|row| row.values().cloned())
        .collect::<BTreeSet<_>>();
    let unique_template_field_coefficients = unique_template_polynomials
        .iter()
        .map(|coefficient| coefficient.0.len())
        .sum::<usize>();
    let naive_rowwise_evaluation_operations = raw_symbolic_rows
        .iter()
        .flat_map(|row| row.values())
        .map(|coefficient| 2 * coefficient.degree().unwrap_or(0))
        .sum::<usize>();
    let mut evaluation_operations = Vec::new();
    let mut naive_evaluation_operations = Vec::new();
    let mut constant_reduction_operations = Vec::new();
    let mut shift_shared_reduction_operations = Vec::new();
    let mut query_rref_operations = Vec::new();
    let mut query_rref_eliminations = Vec::new();
    let mut query_rref_interaction_operations = Vec::new();
    let mut query_rref_normalization_operations = Vec::new();
    let mut template_normalization_operations = Vec::new();
    let mut normalization_shift_templates = Vec::new();
    let mut normalization_cache_field_elements = Vec::new();
    let mut provenance_keyless_cache_field_elements = Vec::new();
    let mut total_operations = Vec::new();
    let mut shift_shared_total_operations = Vec::new();
    let mut template_shared_total_operations = Vec::new();
    let mut fully_cached_total_operations = Vec::new();
    let mut interaction_cache_hits = Vec::new();
    let mut interaction_cache_templates = Vec::new();
    let mut interaction_cache_field_elements = Vec::new();
    let mut interaction_cache_monomial_words = Vec::new();
    let mut reference_update_ranks = Vec::new();
    let mut reference_chart_update_ranks = Vec::new();
    let mut krylov_degrees = Vec::new();
    let mut krylov_operations = Vec::new();
    let mut peak_query_words = Vec::new();
    let mut touched_pivot_rows = Vec::new();
    let mut reduced_shift_templates = Vec::new();
    let mut reduced_template_field_elements = Vec::new();
    let mut rref_shift_templates = Vec::new();
    let mut rref_template_field_elements = Vec::new();
    let mut reachable_pivots = BTreeSet::<Monomial>::new();
    let mut signatures = BTreeSet::<Vec<Monomial>>::new();
    let mut reference_rows = None::<Vec<NumericRow>>;
    let mut reference_chart_columns = None::<BTreeSet<Monomial>>;
    let mut krylov_recurrences = BTreeSet::<Vec<u64>>::new();
    for target in 1..P {
        let mut rows = Vec::with_capacity(raw_symbolic_rows.len());
        let mut evaluation_stats = NumericStats::default();
        let coefficient_values = unique_template_polynomials
            .iter()
            .map(|coefficient| {
                (
                    coefficient.clone(),
                    evaluate_polynomial_with_stats(coefficient, target, &mut evaluation_stats),
                )
            })
            .collect::<BTreeMap<_, _>>();
        let mut reduction_stats = NumericStats::default();
        let mut reduction_template_operations = BTreeMap::<Vec<(Monomial, u64)>, usize>::new();
        let mut initial_nonzeros = 0usize;
        let mut reduced_nonzeros = 0usize;
        for raw in raw_symbolic_rows {
            let mut row = specialize_row_from_values(raw, &coefficient_values);
            initial_nonzeros += row.len();
            let (row_reduction, row_touched) =
                reduce_numeric_by_constants(&mut row, constant_pivots);
            reachable_pivots.extend(row_touched.iter().cloned());
            touched_pivot_rows.push(row_touched.len());
            reduced_nonzeros += row.len();
            let normalized = shift_normalized_row(&row);
            let operations = row_reduction.total_field_operations();
            if let Some(previous) = reduction_template_operations.insert(normalized, operations) {
                assert_eq!(previous, operations);
            }
            reduction_stats.add_assign(&row_reduction);
            rows.push(row);
        }
        let reduced_templates = rows
            .iter()
            .map(shift_normalized_row)
            .collect::<BTreeSet<_>>();
        reduced_shift_templates.push(reduced_templates.len());
        reduced_template_field_elements.push(reduced_templates.iter().map(Vec::len).sum::<usize>());
        if target == 1 {
            reference_rows = Some(rows.clone());
        }
        let differences = rows
            .iter()
            .zip(reference_rows.as_ref().unwrap())
            .map(|(row, reference)| numeric_row_difference(row, reference))
            .collect::<Vec<_>>();
        reference_update_ranks.push(numeric_rref(differences.clone()).len());
        let (pivots, rref_stats) = numeric_rref_with_stats(rows.clone());
        let (shared_pivots, shared_rref_stats) =
            numeric_rref_with_shared_normalization(rows.clone());
        let (fully_cached_pivots, fully_cached_rref_stats) =
            numeric_rref_with_shared_templates(rows.clone());
        assert_eq!(shared_pivots, pivots);
        assert_eq!(fully_cached_pivots, pivots);
        assert_eq!(pivots.len(), expected_rank);
        if target == 1 {
            reference_chart_columns = Some(pivots.keys().cloned().collect());
        }
        let chart_columns = reference_chart_columns.as_ref().unwrap();
        reference_chart_update_ranks
            .push(numeric_rref(restrict_numeric_rows(&differences, chart_columns)).len());
        let ordered_chart_columns = chart_columns.iter().cloned().collect::<Vec<_>>();
        let chart = chart_matrix(&rows, &ordered_chart_columns);
        assert_eq!(
            numeric_rref(restrict_numeric_rows(&rows, chart_columns)).len(),
            expected_rank
        );
        let (krylov_sequence, krylov_operation_count) =
            scalar_krylov_sequence(&chart, 3 * expected_rank);
        let recurrence = berlekamp_massey(&krylov_sequence[..2 * expected_rank]);
        assert!(recurrence_holds(
            &krylov_sequence,
            &recurrence,
            2 * expected_rank
        ));
        krylov_degrees.push(recurrence.len() - 1);
        krylov_operations.push(krylov_operation_count);
        krylov_recurrences.insert(recurrence);
        assert_eq!(
            rref_stats.field_additions,
            rref_stats.elimination_multiplications
        );
        let interaction_operations = 2 * rref_stats.elimination_multiplications;
        let normalization_operations =
            rref_stats.normalization_multiplications + rref_stats.field_inversions;
        assert_eq!(
            rref_stats.total_field_operations(),
            interaction_operations + normalization_operations
        );
        assert_eq!(
            shared_rref_stats.elimination_multiplications,
            rref_stats.elimination_multiplications
        );
        assert_eq!(
            shared_rref_stats.normalization_templates,
            rref_stats.normalization_templates
        );
        let shared_normalization_operations =
            shared_rref_stats.normalization_multiplications + shared_rref_stats.field_inversions;
        assert_eq!(
            shared_rref_stats.total_field_operations(),
            interaction_operations + shared_normalization_operations
        );
        assert_eq!(
            fully_cached_rref_stats.normalization_templates,
            rref_stats.normalization_templates
        );
        assert_eq!(
            fully_cached_rref_stats.row_eliminations,
            rref_stats.row_eliminations
        );
        assert!(
            fully_cached_rref_stats.total_field_operations()
                <= shared_rref_stats.total_field_operations()
        );
        let rref_templates = pivots
            .values()
            .map(shift_normalized_row)
            .collect::<BTreeSet<_>>();
        rref_shift_templates.push(rref_templates.len());
        rref_template_field_elements.push(rref_templates.iter().map(Vec::len).sum::<usize>());
        signatures.insert(pivots.keys().cloned().collect());
        evaluation_operations.push(evaluation_stats.total_field_operations());
        naive_evaluation_operations.push(naive_rowwise_evaluation_operations);
        constant_reduction_operations.push(reduction_stats.total_field_operations());
        let shared_reduction_operations = reduction_template_operations.values().sum::<usize>();
        shift_shared_reduction_operations.push(shared_reduction_operations);
        query_rref_operations.push(rref_stats.total_field_operations());
        query_rref_eliminations.push(rref_stats.row_eliminations);
        query_rref_interaction_operations.push(interaction_operations);
        query_rref_normalization_operations.push(normalization_operations);
        template_normalization_operations.push(shared_normalization_operations);
        normalization_shift_templates.push(rref_stats.normalization_templates.len());
        normalization_cache_field_elements.push(
            2 * rref_stats
                .normalization_templates
                .iter()
                .map(Vec::len)
                .sum::<usize>(),
        );
        provenance_keyless_cache_field_elements.push(
            rref_stats
                .normalization_templates
                .iter()
                .map(Vec::len)
                .sum::<usize>(),
        );
        interaction_cache_hits.push(fully_cached_rref_stats.interaction_cache_hits);
        interaction_cache_templates.push(fully_cached_rref_stats.interaction_templates.len());
        interaction_cache_field_elements
            .push(fully_cached_rref_stats.interaction_cache_field_elements);
        interaction_cache_monomial_words
            .push(fully_cached_rref_stats.interaction_cache_monomial_words);
        total_operations.push(
            evaluation_stats.total_field_operations()
                + reduction_stats.total_field_operations()
                + rref_stats.total_field_operations(),
        );
        shift_shared_total_operations.push(
            evaluation_stats.total_field_operations()
                + shared_reduction_operations
                + rref_stats.total_field_operations(),
        );
        template_shared_total_operations.push(
            evaluation_stats.total_field_operations()
                + shared_reduction_operations
                + interaction_operations
                + shared_normalization_operations,
        );
        fully_cached_total_operations.push(
            evaluation_stats.total_field_operations()
                + shared_reduction_operations
                + fully_cached_rref_stats.total_field_operations(),
        );
        peak_query_words.push(
            initial_nonzeros
                .max(reduced_nonzeros)
                .max(rref_stats.peak_matrix_nonzeros),
        );
    }
    assert_eq!(signatures.len(), 1);
    let reachable_pivot_field_elements = reachable_pivots
        .iter()
        .map(|monomial| constant_pivots[monomial].len())
        .sum::<usize>();
    let reachable_coefficient_patterns = reachable_pivots
        .iter()
        .map(|monomial| {
            constant_pivots[monomial]
                .values()
                .copied()
                .collect::<Vec<_>>()
        })
        .collect::<BTreeSet<_>>();
    let reachable_pattern_field_elements = reachable_coefficient_patterns
        .iter()
        .map(Vec::len)
        .sum::<usize>();
    let reachable_shift_normalized_templates = reachable_pivots
        .iter()
        .map(|monomial| shift_normalized_row(&constant_pivots[monomial]))
        .collect::<BTreeSet<_>>();
    let reachable_template_field_elements = reachable_shift_normalized_templates
        .iter()
        .map(Vec::len)
        .sum::<usize>();
    json!({
        "targets_measured":P - 1,
        "all_query_ranks":expected_rank,
        "numeric_pivot_signatures":signatures.len(),
        "target_independent_setup":{
            "input_rows":constant_input_rows,
            "input_nonzeros":constant_input_nonzeros,
            "retained_pivot_rows":constant_pivots.len(),
            "retained_pivot_field_elements":constant_pivot_nonzeros,
            "reachable_pivot_rows":reachable_pivots.len(),
            "reachable_pivot_field_elements":reachable_pivot_field_elements,
            "distinct_reachable_coefficient_patterns":reachable_coefficient_patterns.len(),
            "reachable_coefficient_pattern_field_elements":reachable_pattern_field_elements,
            "distinct_shift_normalized_pivot_templates":reachable_shift_normalized_templates.len(),
            "shift_normalized_template_field_elements":reachable_template_field_elements,
            "rref_operations":constant_setup_stats.json()
        },
        "raw_target_template":{
            "rows":raw_symbolic_rows.len(),
            "coefficient_occurrences":raw_template_occurrences,
            "expanded_field_coefficients":raw_template_field_coefficients,
            "distinct_polynomial_values":unique_template_polynomials.len(),
            "unique_expanded_field_coefficients":unique_template_field_coefficients
        },
        "per_target":{
            "shared_evaluation_operations":distribution(&evaluation_operations),
            "naive_rowwise_evaluation_operations":distribution(&naive_evaluation_operations),
            "constant_reduction_operations":distribution(&constant_reduction_operations),
            "shift_shared_reduction_operations":distribution(&shift_shared_reduction_operations),
            "query_rref_operations":distribution(&query_rref_operations),
            "query_rref_row_eliminations":distribution(&query_rref_eliminations),
            "query_rref_interaction_operations":distribution(&query_rref_interaction_operations),
            "query_rref_normalization_operations":distribution(&query_rref_normalization_operations),
            "template_normalization_operations":distribution(&template_normalization_operations),
            "normalization_shift_templates":distribution(&normalization_shift_templates),
            "normalization_cache_field_elements":distribution(&normalization_cache_field_elements),
            "optimistic_provenance_keyless_cache_field_elements":distribution(&provenance_keyless_cache_field_elements),
            "total_field_operations":distribution(&total_operations),
            "shift_shared_total_field_operations":distribution(&shift_shared_total_operations),
            "template_shared_total_field_operations":distribution(&template_shared_total_operations),
            "fully_cached_total_field_operations":distribution(&fully_cached_total_operations),
            "interaction_cache_hits":distribution(&interaction_cache_hits),
            "interaction_cache_templates":distribution(&interaction_cache_templates),
            "interaction_cache_field_elements":distribution(&interaction_cache_field_elements),
            "interaction_cache_monomial_words":distribution(&interaction_cache_monomial_words),
            "reference_update_rank":distribution(&reference_update_ranks),
            "reference_chart_update_rank":distribution(&reference_chart_update_ranks),
            "full_rank_nonreference_reference_updates":reference_update_ranks.iter().skip(1).filter(|rank|**rank==expected_rank).count(),
            "full_rank_nonreference_chart_updates":reference_chart_update_ranks.iter().skip(1).filter(|rank|**rank==expected_rank).count(),
            "scalar_krylov_degree":distribution(&krylov_degrees),
            "scalar_krylov_operations":distribution(&krylov_operations),
            "distinct_scalar_krylov_recurrences":krylov_recurrences.len(),
            "targets_with_zero_rref_eliminations":query_rref_eliminations.iter().filter(|value|**value==0).count(),
            "peak_numeric_field_elements":distribution(&peak_query_words),
            "touched_constant_pivot_rows_per_raw_row":distribution(&touched_pivot_rows),
            "reduced_shift_templates":distribution(&reduced_shift_templates),
            "reduced_template_field_elements":distribution(&reduced_template_field_elements),
            "rref_shift_templates":distribution(&rref_shift_templates),
            "rref_template_field_elements":distribution(&rref_template_field_elements)
        },
        "accounting":"one operation per field add, multiply, or inverse; monomial keys, allocation, comparisons, and integer control work excluded",
        "claim_boundary":"bounded Macaulay slices over F_127; counts do not prove asymptotic setup, memory, or per-query bounds"
    })
}

fn shift_numeric_row_variable(row: &NumericRow, variable: usize) -> NumericRow {
    row.iter()
        .map(|(monomial, coefficient)| {
            let mut shifted = monomial.clone();
            shifted[variable] += 1;
            (shifted, *coefficient)
        })
        .collect()
}

fn module_displacement_benchmark(
    factor_base_size: usize,
    parent_degree: usize,
) -> serde_json::Value {
    assert!((4..=5).contains(&parent_degree));
    let child_degree = parent_degree + 1;
    let (parent_constants, parent_symbolic, _) = macaulay_rows(parent_degree, factor_base_size);
    let (child_constants, child_symbolic, _) = macaulay_rows(child_degree, factor_base_size);
    let parent_pivots = numeric_rref(parent_constants);
    let child_pivots = numeric_rref(child_constants);
    let parent_multipliers = exact_degree_monomials(N_VARS, parent_degree - 4);
    let child_multipliers = exact_degree_monomials(N_VARS, child_degree - 4);
    assert_eq!(parent_symbolic.len(), parent_multipliers.len());
    assert_eq!(child_symbolic.len(), child_multipliers.len());
    let child_indices = child_multipliers
        .iter()
        .cloned()
        .enumerate()
        .map(|(index, monomial)| (monomial, index))
        .collect::<BTreeMap<_, _>>();
    let mut joint_ranks = Vec::new();
    let mut nonzero_paths = Vec::new();
    let mut template_counts = Vec::new();
    let mut template_field_elements = Vec::new();
    let mut rref_operations = Vec::new();
    let mut variable_ranks = vec![Vec::new(); N_VARS];
    let mut signatures = BTreeSet::<Vec<Monomial>>::new();
    for target in 1..P {
        let raw_parent = specialized_rows(&parent_symbolic, target);
        let raw_child = specialized_rows(&child_symbolic, target);
        let mut reduced_parent = raw_parent.clone();
        let mut reduced_child = raw_child.clone();
        for row in &mut reduced_parent {
            reduce_numeric_by_constants(row, &parent_pivots);
        }
        for row in &mut reduced_child {
            reduce_numeric_by_constants(row, &child_pivots);
        }
        let mut joint = Vec::with_capacity(parent_multipliers.len() * N_VARS);
        let mut per_variable = vec![Vec::new(); N_VARS];
        for (parent_index, multiplier) in parent_multipliers.iter().enumerate() {
            for variable in 0..N_VARS {
                let mut child_multiplier = multiplier.clone();
                child_multiplier[variable] += 1;
                let child_index = child_indices[&child_multiplier];
                assert_eq!(
                    shift_numeric_row_variable(&raw_parent[parent_index], variable),
                    raw_child[child_index]
                );
                let shifted_parent =
                    shift_numeric_row_variable(&reduced_parent[parent_index], variable);
                let displacement =
                    numeric_row_difference(&reduced_child[child_index], &shifted_parent);
                let mut quotient_control = displacement.clone();
                reduce_numeric_by_constants(&mut quotient_control, &child_pivots);
                assert!(quotient_control.is_empty());
                per_variable[variable].push(displacement.clone());
                joint.push(displacement);
            }
        }
        nonzero_paths.push(joint.iter().filter(|row| !row.is_empty()).count());
        let templates = joint
            .iter()
            .filter(|row| !row.is_empty())
            .map(shift_normalized_row)
            .collect::<BTreeSet<_>>();
        template_counts.push(templates.len());
        template_field_elements.push(templates.iter().map(Vec::len).sum::<usize>());
        for (variable, rows) in per_variable.into_iter().enumerate() {
            variable_ranks[variable].push(numeric_rref(rows).len());
        }
        let (pivots, stats) = numeric_rref_with_stats(joint);
        joint_ranks.push(pivots.len());
        rref_operations.push(stats.total_field_operations());
        signatures.insert(pivots.keys().cloned().collect());
    }
    json!({
        "parent_degree":parent_degree,
        "child_degree":child_degree,
        "parent_rows":parent_multipliers.len(),
        "child_rows":child_multipliers.len(),
        "paths_per_target":parent_multipliers.len() * N_VARS,
        "joint_rank":distribution(&joint_ranks),
        "variable_ranks":variable_ranks.iter().map(|ranks|distribution(ranks)).collect::<Vec<_>>(),
        "nonzero_paths":distribution(&nonzero_paths),
        "shift_templates":distribution(&template_counts),
        "template_field_elements":distribution(&template_field_elements),
        "rref_field_operations":distribution(&rref_operations),
        "pivot_signatures":signatures.len(),
        "raw_shift_identity_checked":true,
        "quotient_zero_control_checked":true,
        "fits_toy_rank_B":joint_ranks.iter().all(|rank|*rank<=factor_base_size),
        "fits_toy_storage_B2":template_field_elements.iter().all(|words|*words<=factor_base_size*factor_base_size),
        "claim_boundary":"cross-degree ambient correction ranks on bounded Macaulay slices; no general module-generator recurrence is proved"
    })
}

fn restricted_specialized_rank(
    rows: &[SymbolicRow],
    target: u64,
    columns: &BTreeSet<Monomial>,
) -> usize {
    let restricted = specialized_rows(rows, target)
        .into_iter()
        .map(|row| {
            row.into_iter()
                .filter(|(monomial, _)| columns.contains(monomial))
                .collect()
        })
        .collect();
    numeric_rref(restricted).len()
}

fn capped_binomial(n: usize, k: usize, cap: usize) -> usize {
    let k = k.min(n - k);
    let mut value = 1usize;
    for index in 0..k {
        value = value.saturating_mul(n - index) / (index + 1);
        if value > cap {
            return cap + 1;
        }
    }
    value
}

fn combinations(items: &[Monomial], choose: usize) -> Vec<Vec<Monomial>> {
    fn visit(
        items: &[Monomial],
        choose: usize,
        start: usize,
        current: &mut Vec<Monomial>,
        out: &mut Vec<Vec<Monomial>>,
    ) {
        if current.len() == choose {
            out.push(current.clone());
            return;
        }
        let remaining = choose - current.len();
        for index in start..=items.len() - remaining {
            current.push(items[index].clone());
            visit(items, choose, index + 1, current, out);
            current.pop();
        }
    }
    let mut out = Vec::new();
    visit(items, choose, 0, &mut Vec::new(), &mut out);
    out
}

fn maximum_common_independent_columns(
    rows: &[SymbolicRow],
    left_target: u64,
    right_target: u64,
    ground: &[Monomial],
) -> (BTreeSet<Monomial>, usize) {
    let mut selected = BTreeSet::<usize>::new();
    let mut rank_tests = 0usize;
    loop {
        let mut predecessor = vec![None; ground.len()];
        let mut visited = vec![false; ground.len()];
        let mut queue = VecDeque::new();
        for (outside, was_visited) in visited.iter_mut().enumerate() {
            if selected.contains(&outside) {
                continue;
            }
            let mut trial = selected.clone();
            trial.insert(outside);
            let columns = trial
                .iter()
                .map(|index| ground[*index].clone())
                .collect::<BTreeSet<_>>();
            rank_tests += 1;
            if restricted_specialized_rank(rows, left_target, &columns) == trial.len() {
                *was_visited = true;
                queue.push_back(outside);
            }
        }
        let mut sink = None;
        while let Some(vertex) = queue.pop_front() {
            if !selected.contains(&vertex) {
                let mut trial = selected.clone();
                trial.insert(vertex);
                let columns = trial
                    .iter()
                    .map(|index| ground[*index].clone())
                    .collect::<BTreeSet<_>>();
                rank_tests += 1;
                if restricted_specialized_rank(rows, right_target, &columns) == trial.len() {
                    sink = Some(vertex);
                    break;
                }
                for inside in selected.iter().copied() {
                    if visited[inside] {
                        continue;
                    }
                    let mut exchanged = selected.clone();
                    exchanged.remove(&inside);
                    exchanged.insert(vertex);
                    let columns = exchanged
                        .iter()
                        .map(|index| ground[*index].clone())
                        .collect::<BTreeSet<_>>();
                    rank_tests += 1;
                    if restricted_specialized_rank(rows, right_target, &columns) == exchanged.len()
                    {
                        visited[inside] = true;
                        predecessor[inside] = Some(vertex);
                        queue.push_back(inside);
                    }
                }
            } else {
                for (outside, was_visited) in visited.iter_mut().enumerate() {
                    if selected.contains(&outside) || *was_visited {
                        continue;
                    }
                    let mut exchanged = selected.clone();
                    exchanged.remove(&vertex);
                    exchanged.insert(outside);
                    let columns = exchanged
                        .iter()
                        .map(|index| ground[*index].clone())
                        .collect::<BTreeSet<_>>();
                    rank_tests += 1;
                    if restricted_specialized_rank(rows, left_target, &columns) == exchanged.len() {
                        *was_visited = true;
                        predecessor[outside] = Some(vertex);
                        queue.push_back(outside);
                    }
                }
            }
        }
        let Some(mut vertex) = sink else {
            break;
        };
        loop {
            if !selected.insert(vertex) {
                selected.remove(&vertex);
            }
            let Some(previous) = predecessor[vertex] else {
                break;
            };
            vertex = previous;
        }
        let columns = selected
            .iter()
            .map(|index| ground[*index].clone())
            .collect::<BTreeSet<_>>();
        assert_eq!(
            restricted_specialized_rank(rows, left_target, &columns),
            selected.len()
        );
        assert_eq!(
            restricted_specialized_rank(rows, right_target, &columns),
            selected.len()
        );
    }
    (
        selected
            .into_iter()
            .map(|index| ground[index].clone())
            .collect(),
        rank_tests,
    )
}

fn stable_pivot_columns(rows: &[SymbolicRow], generic_rank: usize) -> serde_json::Value {
    let mut signatures = BTreeMap::<Vec<Monomial>, Vec<u64>>::new();
    for target in 0..P {
        let pivots = numeric_rref(specialized_rows(rows, target))
            .into_keys()
            .collect::<Vec<_>>();
        assert_eq!(pivots.len(), generic_rank);
        signatures.entry(pivots).or_default().push(target);
    }
    let largest_signature_class = signatures.values().map(Vec::len).max().unwrap_or(0);
    let observed_union = signatures
        .keys()
        .flatten()
        .cloned()
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect::<Vec<_>>();
    let dominant_signature = signatures
        .iter()
        .max_by_key(|(_, targets)| targets.len())
        .map(|(columns, _)| columns.iter().cloned().collect::<BTreeSet<_>>())
        .unwrap();
    let dominant_targets = signatures
        .iter()
        .max_by_key(|(_, targets)| targets.len())
        .map(|(_, targets)| targets.clone())
        .unwrap();
    let exceptional_targets = (0..P)
        .filter(|target| !dominant_targets.contains(target))
        .collect::<Vec<_>>();
    let all_columns = rows
        .iter()
        .flat_map(|row| row.keys().cloned())
        .collect::<BTreeSet<_>>();
    let search_cap = 4_096usize;
    let mut rank_tests = 0usize;
    let mut stable_observed_signature = None;
    for columns in signatures.keys() {
        let column_set = columns.iter().cloned().collect::<BTreeSet<_>>();
        let mut works = true;
        for target in 0..P {
            rank_tests += 1;
            if restricted_specialized_rank(rows, target, &column_set) != generic_rank {
                works = false;
                break;
            }
        }
        if works {
            stable_observed_signature = Some(columns.clone());
            break;
        }
    }
    let mut candidates_tested = 0usize;
    let mut exhaustive_through_size = generic_rank.saturating_sub(1);
    let mut minimum_pool = None;
    'sizes: for size in generic_rank..=observed_union.len() {
        let count = capped_binomial(observed_union.len(), size, search_cap - candidates_tested);
        if count > search_cap - candidates_tested {
            break;
        }
        for columns in combinations(&observed_union, size) {
            candidates_tested += 1;
            let column_set = columns.iter().cloned().collect::<BTreeSet<_>>();
            let mut works = true;
            for target in 0..P {
                rank_tests += 1;
                if restricted_specialized_rank(rows, target, &column_set) != generic_rank {
                    works = false;
                    break;
                }
            }
            if works {
                minimum_pool = Some(json!({
                    "columns":columns,
                    "column_count":size,
                    "rank":generic_rank,
                    "overhead_columns":size - generic_rank,
                    "verified_targets":P
                }));
                exhaustive_through_size = size;
                break 'sizes;
            }
        }
        exhaustive_through_size = size;
    }
    let stable_square_minor = minimum_pool
        .as_ref()
        .filter(|pool| pool["column_count"].as_u64().unwrap() as usize == generic_rank)
        .cloned();
    let exceptional_target = exceptional_targets.first().copied().unwrap_or(0);
    let mut pair_trials = 0usize;
    let mut pair_rank_tests = 0usize;
    let mut best_pair = None;
    let mut stable_pair_basis = None;
    for partner in 0..P {
        if partner == exceptional_target {
            continue;
        }
        pair_trials += 1;
        let (basis, tests) =
            maximum_common_independent_columns(rows, exceptional_target, partner, &observed_union);
        pair_rank_tests += tests;
        let rank_drops = (0..P)
            .filter_map(|target| {
                let rank = restricted_specialized_rank(rows, target, &basis);
                (rank < generic_rank).then_some(json!({"target":target,"rank":rank}))
            })
            .collect::<Vec<_>>();
        let replace_best = best_pair.as_ref().is_none_or(|best: &serde_json::Value| {
            rank_drops.len() < best["rank_drops"].as_array().unwrap().len()
        });
        if replace_best {
            best_pair = Some(json!({
                "partner_target":partner,
                "common_independent_columns":basis.len(),
                "basis":basis.clone(),
                "rank_drops":rank_drops.clone()
            }));
        }
        if basis.len() == generic_rank && rank_drops.is_empty() {
            stable_pair_basis = Some(json!({
                "partner_target":partner,
                "columns":basis,
                "column_count":generic_rank,
                "verified_targets":P
            }));
            break;
        }
    }
    let mut greedy_pool = observed_union.iter().cloned().collect::<BTreeSet<_>>();
    let mut removal_order = observed_union.clone();
    removal_order.sort_by_key(|column| dominant_signature.contains(column));
    for column in removal_order {
        if greedy_pool.len() == generic_rank {
            break;
        }
        let mut trial = greedy_pool.clone();
        trial.remove(&column);
        let mut works = true;
        for target in 0..P {
            rank_tests += 1;
            if restricted_specialized_rank(rows, target, &trial) != generic_rank {
                works = false;
                break;
            }
        }
        if works {
            greedy_pool = trial;
        }
    }
    for target in 0..P {
        assert_eq!(
            restricted_specialized_rank(rows, target, &greedy_pool),
            generic_rank
        );
    }
    let greedy_pool_size = greedy_pool.len();
    json!({
        "numeric_pivot_signatures":signatures.len(),
        "largest_signature_class":largest_signature_class,
        "observed_signature_union_columns":observed_union.len(),
        "all_residual_columns":all_columns.len(),
        "column_subsets_tested":candidates_tested,
        "restricted_rank_tests":rank_tests,
        "stable_observed_pivot_signature":stable_observed_signature,
        "subset_search_cap":search_cap,
        "exhaustive_through_pool_size":exhaustive_through_size,
        "stable_square_minor":stable_square_minor,
        "two_specialization_matroid_intersection_sweep":{
            "exceptional_target":exceptional_target,
            "ground_set":"union of the two observed numeric pivot signatures",
            "required_rank":generic_rank,
            "partner_targets_tested":pair_trials,
            "rank_tests":pair_rank_tests,
            "best_pair":best_pair,
            "stable_square_basis":stable_pair_basis
        },
        "minimum_universal_column_pool":minimum_pool,
        "inclusion_minimal_universal_column_pool":{
            "columns":greedy_pool,
            "column_count":greedy_pool_size,
            "rank":generic_rank,
            "overhead_columns":greedy_pool_size - generic_rank,
            "verified_targets":P,
            "removal_priority":"non-dominant-signature columns first"
        },
        "claim_boundary":"subset minimality is only within the union of numeric RREF pivot signatures and targets are exhaustively checked only over F_127; this is not an asymptotic theorem"
    })
}

#[derive(Default)]
struct DeterminantStats {
    polynomial_products: usize,
    exact_divisions: usize,
    row_swaps: usize,
    maximum_intermediate_degree: usize,
}

fn polynomial_determinant(mut matrix: Vec<Vec<Uni>>) -> (Uni, DeterminantStats) {
    let size = matrix.len();
    assert!(size > 0 && matrix.iter().all(|row| row.len() == size));
    if size == 1 {
        return (matrix[0][0].clone(), DeterminantStats::default());
    }
    let mut stats = DeterminantStats::default();
    let mut previous = Uni::constant(1);
    let mut sign = 1u64;
    for pivot_index in 0..size - 1 {
        let pivot_row = (pivot_index..size)
            .find(|row| !matrix[*row][pivot_index].is_zero())
            .expect("nonzero polynomial pivot");
        if pivot_row != pivot_index {
            matrix.swap(pivot_row, pivot_index);
            stats.row_swaps += 1;
            sign = P - sign;
        }
        let pivot = matrix[pivot_index][pivot_index].clone();
        for row in pivot_index + 1..size {
            for column in pivot_index + 1..size {
                let left = matrix[row][column].mul(&pivot);
                let right = matrix[row][pivot_index].mul(&matrix[pivot_index][column]);
                stats.polynomial_products += 2;
                let numerator = left.sub(&right);
                stats.maximum_intermediate_degree = stats
                    .maximum_intermediate_degree
                    .max(numerator.degree().unwrap_or(0));
                matrix[row][column] = if pivot_index == 0 {
                    numerator
                } else {
                    stats.exact_divisions += 1;
                    numerator.div_exact(&previous)
                };
                stats.maximum_intermediate_degree = stats
                    .maximum_intermediate_degree
                    .max(matrix[row][column].degree().unwrap_or(0));
            }
            matrix[row][pivot_index] = Uni::zero();
        }
        previous = pivot;
    }
    (matrix[size - 1][size - 1].scale(sign), stats)
}

fn numeric_determinant(mut matrix: Vec<Vec<u64>>) -> u64 {
    let size = matrix.len();
    assert!(size > 0 && matrix.iter().all(|row| row.len() == size));
    let mut determinant = 1u64;
    for pivot_index in 0..size {
        let Some(pivot_row) = (pivot_index..size).find(|row| matrix[*row][pivot_index] != 0) else {
            return 0;
        };
        if pivot_row != pivot_index {
            matrix.swap(pivot_row, pivot_index);
            determinant = (P - determinant) % P;
        }
        let pivot = matrix[pivot_index][pivot_index];
        determinant = determinant * pivot % P;
        let inverse = inv_mod(pivot);
        for row in pivot_index + 1..size {
            let factor = matrix[row][pivot_index] * inverse % P;
            for column in pivot_index..size {
                matrix[row][column] =
                    (matrix[row][column] + P - factor * matrix[pivot_index][column] % P) % P;
            }
        }
    }
    determinant
}

fn generic_chart_branch_polynomial(rows: &[SymbolicRow]) -> serde_json::Value {
    let columns = numeric_rref(specialized_rows(rows, 1))
        .into_keys()
        .collect::<Vec<_>>();
    assert_eq!(columns.len(), rows.len());
    let matrix = rows
        .iter()
        .map(|row| {
            columns
                .iter()
                .map(|column| row.get(column).cloned().unwrap_or_else(Uni::zero))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let (determinant, stats) = polynomial_determinant(matrix.clone());
    assert!(!determinant.is_zero());
    let roots = (0..P)
        .filter(|target| determinant.eval(*target) == 0)
        .collect::<Vec<_>>();
    let root_count = roots.len();
    for target in 0..P {
        let numeric = matrix
            .iter()
            .map(|row| {
                row.iter()
                    .map(|coefficient| coefficient.eval(target))
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        assert_eq!(determinant.eval(target), numeric_determinant(numeric));
    }
    let target_valuation = determinant
        .0
        .iter()
        .position(|coefficient| *coefficient != 0)
        .unwrap();
    let residual = Uni::new(determinant.0[target_valuation..].to_vec()).monic();
    let is_monomial = determinant
        .0
        .iter()
        .filter(|coefficient| **coefficient != 0)
        .count()
        == 1;
    json!({
        "chart_source_target":1,
        "matrix_size":rows.len(),
        "determinant":determinant.json(),
        "determinant_degree":determinant.degree().unwrap(),
        "target_adic_valuation":target_valuation,
        "is_target_monomial":is_monomial,
        "compressed_monomial_words":is_monomial.then_some(2),
        "residual_after_target_power":residual.json(),
        "field_roots":roots,
        "field_root_count":root_count,
        "field_rejection_probability":root_count as f64 / P as f64,
        "exception_test":"one target-is-zero comparison",
        "horner_evaluation_multiplications":determinant.degree().unwrap(),
        "fraction_free_stats":{
            "polynomial_products":stats.polynomial_products,
            "exact_divisions":stats.exact_divisions,
            "row_swaps":stats.row_swaps,
            "maximum_intermediate_degree":stats.maximum_intermediate_degree
        },
        "numeric_determinant_checked_at_all_targets":true,
        "claim_boundary":"one toy chart over F_127; bounded determinant degree here is not an asymptotic branch-degree theorem"
    })
}

fn main() {
    let factor_base_size = std::env::var("PRIME_SYMBOLIC_FACTOR_BASE_SIZE")
        .ok()
        .map(|value| value.parse::<usize>().expect("factor-base size"))
        .unwrap_or(2);
    assert!((2..=3).contains(&factor_base_size));
    let macaulay_degree = std::env::var("PRIME_SYMBOLIC_MACAULAY_DEGREE")
        .ok()
        .map(|value| value.parse::<usize>().expect("Macaulay degree"))
        .unwrap_or(5);
    assert!((4..=6).contains(&macaulay_degree));
    if std::env::var("PRIME_STRUCTURED_DISPLACEMENT_ONLY").as_deref() == Ok("1") {
        assert!((4..=5).contains(&macaulay_degree));
        println!(
            "{}",
            serde_json::to_string_pretty(&json!({
                "schema":"prime-multivariate-module-displacement-v1",
                "field":P,
                "factor_base_size":factor_base_size,
                "factor_base_x":factor_base_codes(factor_base_size),
                "displacement":module_displacement_benchmark(factor_base_size,macaulay_degree),
                "admissible_r13_algorithm_found":false
            }))
            .unwrap()
        );
        return;
    }
    let (constant_rows, mut symbolic_rows, columns) =
        macaulay_rows(macaulay_degree, factor_base_size);
    let expected_rows = match (factor_base_size, macaulay_degree) {
        (2, 4) => (334, 1),
        (2, 5) => (1_360, 10),
        (2, 6) => (4_510, 55),
        (3, 4) => (64, 1),
        (3, 5) => (370, 10),
        (3, 6) => (1_540, 55),
        _ => unreachable!(),
    };
    assert_eq!((constant_rows.len(), symbolic_rows.len()), expected_rows);
    let constant_input_rows = constant_rows.len();
    let constant_input_nonzeros = constant_rows.iter().map(BTreeMap::len).sum::<usize>();
    let raw_symbolic_rows = symbolic_rows.clone();
    let (constant_pivots, constant_setup_stats) = numeric_rref_with_stats(constant_rows);
    if std::env::var("PRIME_SYMBOLIC_QUERY_ONLY").as_deref() == Ok("1") {
        let query_driven = query_driven_benchmark(
            &raw_symbolic_rows,
            &constant_pivots,
            &constant_setup_stats,
            constant_input_rows,
            constant_input_nonzeros,
            expected_rows.1,
        );
        println!(
            "{}",
            serde_json::to_string_pretty(&json!({
                "schema":"prime-query-driven-scaling-probe-v1",
                "field":P,
                "factor_base_size":factor_base_size,
                "factor_base_x":factor_base_codes(factor_base_size),
                "macaulay_degree":macaulay_degree,
                "matrix":{
                    "columns_materialized":columns,
                    "target_independent_rows":expected_rows.0,
                    "target_independent_rank":constant_pivots.len(),
                    "target_dependent_rows":expected_rows.1
                },
                "query_driven":query_driven,
                "budget":{
                    "setup_and_storage_words":factor_base_size * factor_base_size,
                    "amortized_field_operations_per_query":factor_base_size
                },
                "claim_boundary":"fixed small factor bases and bounded Macaulay degrees; later F4 and asymptotic scaling remain unproved"
            }))
            .unwrap()
        );
        return;
    }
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
    let circuit = coefficient_circuit(&symbolic_pivots);
    let circuit_payload_words = circuit["compact_payload_words"].as_u64().unwrap();
    let pivot_selection = stable_pivot_columns(&symbolic_rows, generic_symbolic_rank);
    let generic_chart = generic_chart_branch_polynomial(&symbolic_rows);
    let generic_chart_branch_words = generic_chart["compressed_monomial_words"]
        .as_u64()
        .unwrap_or(u64::MAX);
    let generic_chart_only_rejects_zero = generic_chart["field_roots"] == json!([0]);
    let query_driven = query_driven_benchmark(
        &raw_symbolic_rows,
        &constant_pivots,
        &constant_setup_stats,
        constant_input_rows,
        constant_input_nonzeros,
        generic_symbolic_rank,
    );
    let query_setup_words = query_driven["target_independent_setup"]
        ["retained_pivot_field_elements"]
        .as_u64()
        .unwrap();
    let query_reachable_setup_words = query_driven["target_independent_setup"]
        ["reachable_pivot_field_elements"]
        .as_u64()
        .unwrap();
    let query_shift_template_setup_words = query_driven["target_independent_setup"]
        ["shift_normalized_template_field_elements"]
        .as_u64()
        .unwrap();
    let query_peak_words = query_driven["per_target"]["peak_numeric_field_elements"]["maximum"]
        .as_u64()
        .unwrap();
    let query_maximum_operations = query_driven["per_target"]["total_field_operations"]["maximum"]
        .as_u64()
        .unwrap();
    let query_shift_shared_maximum_operations = query_driven["per_target"]
        ["shift_shared_total_field_operations"]["maximum"]
        .as_u64()
        .unwrap();
    let query_template_shared_maximum_operations = query_driven["per_target"]
        ["template_shared_total_field_operations"]["maximum"]
        .as_u64()
        .unwrap();
    let query_fully_cached_maximum_operations = query_driven["per_target"]
        ["fully_cached_total_field_operations"]["maximum"]
        .as_u64()
        .unwrap();
    let query_rref_template_words = query_driven["per_target"]["rref_template_field_elements"]
        ["maximum"]
        .as_u64()
        .unwrap();
    let query_normalization_cache_words = query_driven["per_target"]
        ["normalization_cache_field_elements"]["maximum"]
        .as_u64()
        .unwrap();
    let query_provenance_keyless_cache_words = query_driven["per_target"]
        ["optimistic_provenance_keyless_cache_field_elements"]["maximum"]
        .as_u64()
        .unwrap();
    let stable_square_basis_found = !pivot_selection
        ["two_specialization_matroid_intersection_sweep"]["stable_square_basis"]
        .is_null();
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
            "scope":format!("degree-{macaulay_degree} Macaulay slice of the B={factor_base_size} six-summand affine-chain system over F_127[t]"),
            "matrix":{
                "degree":macaulay_degree,
                "factor_base_size":factor_base_size,
                "factor_base_x":factor_base_codes(factor_base_size),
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
            "coefficient_circuit":circuit,
            "pivot_selection":pivot_selection,
            "generic_chart":generic_chart,
            "query_driven":query_driven,
            "fully_charged_gate":{
                "toy_B":factor_base_size,
                "toy_B2_setup_and_storage_budget":factor_base_size * factor_base_size,
                "symbolic_storage_fits_toy_B2":stored_field_coefficients <= factor_base_size * factor_base_size,
                "circuit_payload_fits_toy_B2":circuit_payload_words <= (factor_base_size * factor_base_size) as u64,
                "generic_chart_branch_test_fits_toy_B2":generic_chart_branch_words <= (factor_base_size * factor_base_size) as u64,
                "generic_chart_only_rejects_zero":generic_chart_only_rejects_zero,
                "query_driven_setup_storage_fits_toy_B2":query_setup_words <= (factor_base_size * factor_base_size) as u64,
                "query_driven_reachable_setup_storage_fits_toy_B2":query_reachable_setup_words <= (factor_base_size * factor_base_size) as u64,
                "query_driven_shift_template_setup_fits_toy_B2":query_shift_template_setup_words <= (factor_base_size * factor_base_size) as u64,
                "query_driven_peak_query_storage_fits_toy_B2":query_peak_words <= (factor_base_size * factor_base_size) as u64,
                "query_driven_rref_template_storage_fits_toy_B2":query_rref_template_words <= (factor_base_size * factor_base_size) as u64,
                "query_driven_normalization_cache_storage_fits_toy_B2":query_normalization_cache_words <= (factor_base_size * factor_base_size) as u64,
                "query_driven_optimistic_provenance_cache_storage_fits_toy_B2":query_provenance_keyless_cache_words <= (factor_base_size * factor_base_size) as u64,
                "query_driven_per_target_operations_fit_toy_B":query_maximum_operations <= factor_base_size as u64,
                "query_driven_shift_shared_operations_fit_toy_B":query_shift_shared_maximum_operations <= factor_base_size as u64,
                "query_driven_template_shared_operations_fit_toy_B":query_template_shared_maximum_operations <= factor_base_size as u64,
                "query_driven_fully_cached_operations_fit_toy_B":query_fully_cached_maximum_operations <= factor_base_size as u64,
                "field_wide_stable_square_basis_found":stable_square_basis_found,
                "asymptotic_branch_degree_bound_proved":false,
                "asymptotic_circuit_size_bound_proved":false,
                "admissible_r13_algorithm_found":false
            },
            "claim_boundary":"one bounded Macaulay slice; the circuit is a value-level Horner encoding and the deterministic pair-basis sweep does not enumerate every stable minor; later F4, fallback, relation collection, linear algebra, and descent remain unproved"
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
        let polynomials = system(2);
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
        let (constant, symbolic, _) = macaulay_rows(5, 2);
        assert_eq!(constant.len(), 1_360);
        assert_eq!(symbolic.len(), 10);
    }

    #[test]
    fn degree_four_is_the_single_symbolic_row_control() {
        let (constant, symbolic, _) = macaulay_rows(4, 2);
        assert_eq!(constant.len(), 334);
        assert_eq!(symbolic.len(), 1);
    }

    #[test]
    fn degree_six_row_counts_match_combinatorics() {
        let (constant, symbolic, _) = macaulay_rows(6, 2);
        assert_eq!(constant.len(), 4_510);
        assert_eq!(symbolic.len(), 55);
    }

    #[test]
    fn three_point_row_counts_and_vanishing_polynomial_match() {
        let (constant, symbolic, _) = macaulay_rows(6, 3);
        assert_eq!(constant.len(), 1_540);
        assert_eq!(symbolic.len(), 55);
        let polynomial = Uni::new(vanishing_polynomial(factor_base_codes(3)));
        for root in factor_base_codes(3) {
            assert_eq!(polynomial.eval(*root), 0);
        }
    }

    #[test]
    fn horner_circuit_matches_expanded_polynomials() {
        let polynomials = [Uni::new(vec![3, 0, 5]), Uni::new(vec![3, 0, 5])];
        let mut arena = CircuitArena::default();
        let roots = polynomials
            .iter()
            .map(|polynomial| arena.encode_horner(polynomial))
            .collect::<Vec<_>>();
        assert_eq!(roots[0], roots[1]);
        for target in 0..P {
            let values = arena.evaluate(target);
            assert_eq!(values[roots[0]], polynomials[0].eval(target));
        }
    }

    #[test]
    fn matroid_intersection_finds_degree_four_pair_basis() {
        let (constant_rows, mut symbolic_rows, _) = macaulay_rows(4, 2);
        let constant_pivots = numeric_rref(constant_rows);
        for row in &mut symbolic_rows {
            reduce_by_constants(row, &constant_pivots);
            primitive(row);
        }
        let ground = symbolic_rows
            .iter()
            .flat_map(|row| row.keys().cloned())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let (basis, _) = maximum_common_independent_columns(&symbolic_rows, 0, 1, &ground);
        assert_eq!(basis.len(), 1);
        assert_eq!(restricted_specialized_rank(&symbolic_rows, 0, &basis), 1);
        assert_eq!(restricted_specialized_rank(&symbolic_rows, 1, &basis), 1);
    }

    #[test]
    fn fraction_free_determinant_matches_two_by_two_formula() {
        let matrix = vec![
            vec![Uni::new(vec![1, 1]), Uni::constant(2)],
            vec![Uni::constant(3), Uni::new(vec![4, 1])],
        ];
        let expected = matrix[0][0]
            .mul(&matrix[1][1])
            .sub(&matrix[0][1].mul(&matrix[1][0]));
        let (actual, _) = polynomial_determinant(matrix);
        assert_eq!(actual, expected);
    }

    #[test]
    fn row_shift_normalization_removes_common_monomial() {
        let first = vec![
            (vec![1, 2, 0, 0, 0, 0, 0, 0, 0, 0], 3),
            (vec![2, 2, 0, 0, 0, 0, 0, 0, 0, 0], 5),
        ]
        .into_iter()
        .collect::<NumericRow>();
        let shifted = vec![
            (vec![4, 3, 0, 0, 0, 0, 0, 0, 0, 0], 3),
            (vec![5, 3, 0, 0, 0, 0, 0, 0, 0, 0], 5),
        ]
        .into_iter()
        .collect::<NumericRow>();
        assert_eq!(shift_normalized_row(&first), shift_normalized_row(&shifted));
    }

    #[test]
    fn shifted_template_reconstructs_the_original_row() {
        let row = vec![
            (vec![4, 3, 0, 0, 0, 0, 0, 0, 0, 0], 3),
            (vec![5, 3, 0, 0, 0, 0, 0, 0, 0, 0], 5),
        ]
        .into_iter()
        .collect::<NumericRow>();
        assert_eq!(
            shifted_template(&shift_normalized_row(&row), &row_shift(&row)),
            row
        );
    }

    #[test]
    fn rref_trace_partitions_normalization_and_interaction_work() {
        let one = vec![0; N_VARS];
        let mut x0 = one.clone();
        x0[0] = 1;
        let mut x1 = one.clone();
        x1[1] = 1;
        let rows = vec![
            [(x0.clone(), 2), (one, 3)].into_iter().collect(),
            [(x0, 4), (x1, 5)].into_iter().collect(),
        ];
        let (_, stats) = numeric_rref_with_stats(rows);
        let interaction_operations = 2 * stats.elimination_multiplications;
        let normalization_operations = stats.normalization_multiplications + stats.field_inversions;

        assert!(stats.row_eliminations > 0);
        assert_eq!(stats.field_additions, stats.elimination_multiplications);
        assert_eq!(
            stats.total_field_operations(),
            interaction_operations + normalization_operations
        );
        assert_eq!(stats.normalization_templates.len(), 2);
    }

    #[test]
    fn berlekamp_massey_recovers_fibonacci_recurrence() {
        let mut sequence = vec![1u64, 1];
        for index in 2..20 {
            sequence.push((sequence[index - 1] + sequence[index - 2]) % P);
        }
        let recurrence = berlekamp_massey(&sequence[..12]);
        assert_eq!(recurrence, vec![1, P - 1, P - 1]);
        assert!(recurrence_holds(&sequence, &recurrence, 12));
    }
}
