//! Complete square-root Velu and twist transport in Rust.
//! Public inputs only. Existing Montgomery/Jacobian arithmetic is included from
//! its repository source; FLINT primitives are loaded through the small C ABI.
#[path = "isogeny_eval/candidate.rs"]
pub mod candidate;
#[path = "isogeny_eval/flint.rs"]
mod flint;
// Treat the unchanged included arithmetic as the existing library dependency:
// its two indexed Montgomery loops retain their original implementation.
#[allow(dead_code, clippy::needless_range_loop)]
#[path = "../../ecc/mont_vt.rs"]
mod mont;

use flint::{Api, Context, Poly};
use mont::{Jac, Mont};
use num_bigint::BigUint;
use num_traits::{One, ToPrimitive, Zero};
use serde_json::json;
use std::path::Path;
use std::rc::Rc;

type F = [u64; 4];
type Point = Option<(F, F)>;
type Jet = [Poly; 4];
type IndexedNormValues = Vec<(usize, Option<[F; 3]>)>;

fn require(ok: bool, why: &str) -> Result<(), String> {
    if ok {
        Ok(())
    } else {
        Err(why.into())
    }
}
fn decimal(s: &str) -> Result<BigUint, String> {
    require(
        !s.is_empty()
            && (s.len() == 1 || !s.starts_with('0'))
            && s.bytes().all(|b| b.is_ascii_digit()),
        "noncanonical unsigned decimal",
    )?;
    BigUint::parse_bytes(s.as_bytes(), 10).ok_or_else(|| "invalid decimal".into())
}

// Source coefficients follow the original evaluator's signed integer format;
// their residues define the equation. Field/degree/point encodings stay strict.
fn coefficient(s: &str, p: &BigUint) -> Result<BigUint, String> {
    let (negative, digits) = s
        .strip_prefix('-')
        .map_or((false, s.strip_prefix('+').unwrap_or(s)), |v| (true, v));
    let residue = decimal(digits)? % p;
    Ok(if negative && !residue.is_zero() {
        p - residue
    } else {
        residue
    })
}

struct Field {
    p: BigUint,
    f: Mont<4>,
    exponent: BigUint,
}
impl Field {
    fn new(p: BigUint) -> Result<Self, String> {
        let f = Mont::<4>::new(&p).ok_or("field outside four-limb range")?;
        let exponent = &p - 2u8;
        Ok(Self { p, f, exponent })
    }
    fn enter(&self, n: &BigUint) -> F {
        self.f.enter(&(n % &self.p)).expect("reduced field value")
    }
    fn small(&self, n: u64) -> F {
        self.enter(&BigUint::from(n))
    }
    fn add(&self, a: F, b: F) -> F {
        self.f.add(&a, &b)
    }
    fn sub(&self, a: F, b: F) -> F {
        self.f.sub(&a, &b)
    }
    fn neg(&self, a: F) -> F {
        self.sub([0; 4], a)
    }
    fn mul(&self, a: F, b: F) -> F {
        self.f.mul(&a, &b)
    }
    fn square(&self, a: F) -> F {
        self.mul(a, a)
    }
    fn inverse(&self, a: F) -> Result<F, String> {
        require(a != [0; 4], "inverse of zero")?;
        Ok(self.f.pow(&a, &self.exponent))
    }
    fn leave(&self, a: F) -> BigUint {
        self.f.leave(&a)
    }
    fn point(&self, x: &str, y: &str) -> Result<Point, String> {
        let x = decimal(x)?;
        let y = decimal(y)?;
        require(x < self.p && y < self.p, "noncanonical point coordinates")?;
        Ok(Some((self.enter(&x), self.enter(&y))))
    }
    fn on(&self, p: Point, a: F, b: F) -> bool {
        p.is_none_or(|(x, y)| {
            self.square(y) == self.add(self.add(self.mul(self.square(x), x), self.mul(a, x)), b)
        })
    }
    fn affine(&self, p: Option<Jac<4>>) -> Result<Point, String> {
        let Some(p) = p else { return Ok(None) };
        if p.z == [0; 4] {
            return Ok(None);
        }
        let zi = self.inverse(p.z)?;
        let z2 = self.square(zi);
        Ok(Some((self.mul(p.x, z2), self.mul(self.mul(p.y, z2), zi))))
    }
    fn lift(&self, p: Point) -> Option<Jac<4>> {
        p.map(|(x, y)| Jac {
            x,
            y,
            z: self.f.one(),
        })
    }
    fn mixed(&self, p: Option<Jac<4>>, q: Point, a: F) -> Option<Jac<4>> {
        match (p, q) {
            (_, None) => p,
            (None, Some(_)) => self.lift(q),
            (Some(p), Some((x, y))) => self.f.add_affine(&p, &x, &y, &a),
        }
    }
    fn add_point(&self, p: Point, q: Point, a: F) -> Result<Point, String> {
        self.affine(self.mixed(self.lift(p), q, a))
    }
    fn multiply(&self, p: Point, n: &BigUint, a: F) -> Result<Point, String> {
        let mut current = None;
        for bit in (0..n.bits()).rev() {
            current = current.and_then(|p| self.f.double(&p, &a));
            if n.bit(bit) {
                current = self.mixed(current, p, a);
            }
        }
        self.affine(current)
    }
    fn encoded(&self, p: Point) -> serde_json::Value {
        p.map_or(serde_json::Value::Null, |(x, y)| {
            json!([self.leave(x).to_string(), self.leave(y).to_string()])
        })
    }
}

#[derive(Default)]
struct Walk {
    inverse_calls: u128,
    additions: u128,
    points: u128,
    peak: usize,
}
impl Field {
    fn walk_x(
        &self,
        start: Point,
        step: Point,
        a: F,
        count: usize,
        batch: usize,
        diagnostic: &mut Walk,
    ) -> Result<Vec<F>, String> {
        require(
            (1..=65536).contains(&batch),
            "projective batch outside1..65536",
        )?;
        let mut result = Vec::with_capacity(count);
        let mut current = self.lift(start);
        while result.len() < count {
            let size = batch.min(count - result.len());
            let mut xs = Vec::with_capacity(size);
            let mut zs = Vec::with_capacity(size);
            let mut prefix = Vec::with_capacity(size);
            let mut acc = self.f.one();
            for k in 0..size {
                let p = current.ok_or("projective walk infinity")?;
                require(p.z != [0; 4], "projective walk infinity")?;
                xs.push(p.x);
                zs.push(p.z);
                prefix.push(acc);
                acc = self.mul(acc, p.z);
                if result.len() + k + 1 < count {
                    current = self.mixed(current, step, a);
                    diagnostic.additions += 1;
                }
            }
            let mut inv = self.inverse(acc)?;
            diagnostic.inverse_calls += 1;
            for k in (0..size).rev() {
                let zi = self.mul(inv, prefix[k]);
                inv = self.mul(inv, zs[k]);
                xs[k] = self.mul(xs[k], self.square(zi));
            }
            result.extend(xs);
            diagnostic.points += size as u128;
            diagnostic.peak = diagnostic.peak.max(size);
        }
        Ok(result)
    }
}

fn zero_jet(ctx: &Rc<Context>) -> Jet {
    std::array::from_fn(|_| Poly::zero(ctx.clone()))
}
fn one_jet(ctx: &Rc<Context>) -> Jet {
    let mut j = zero_jet(ctx);
    j[0] = Poly::constant(ctx.clone(), &BigUint::one());
    j
}
fn jet_product(a: &Jet, b: &Jet, ctx: &Rc<Context>) -> Jet {
    let mut out = zero_jet(ctx);
    for k in 0..4 {
        for i in 0..=k {
            out[k] = out[k].add(&a[i].mul(&b[k - i]));
        }
    }
    out
}
fn ingest(bins: &mut Vec<Option<Jet>>, mut value: Jet, ctx: &Rc<Context>) {
    let mut i = 0;
    while i < bins.len() && bins[i].is_some() {
        value = jet_product(&bins[i].take().expect("present"), &value, ctx);
        i += 1;
    }
    if i == bins.len() {
        bins.push(None)
    }
    bins[i] = Some(value);
}
fn finish(bins: &mut [Option<Jet>], ctx: &Rc<Context>) -> Jet {
    let mut out = one_jet(ctx);
    for value in bins.iter_mut().rev().filter_map(Option::take) {
        out = jet_product(&out, &value, ctx)
    }
    out
}

struct Norm {
    h: Poly,
    hi: Poly,
    weights: Poly,
    preinverse_reduction: bool,
    newton_remainders: std::cell::Cell<u128>,
    generic_remainders: std::cell::Cell<u128>,
    leading_cancellations: std::cell::Cell<u128>,
    inverse_attempts: std::cell::Cell<u128>,
    separate_gcd_checks: std::cell::Cell<u128>,
    batch_calls: std::cell::Cell<u128>,
    batch_fallbacks: std::cell::Cell<u128>,
    batch_modular_products: std::cell::Cell<u128>,
    denominator_reductions: std::cell::Cell<u128>,
    peak_denominators: std::cell::Cell<usize>,
}
impl Norm {
    fn new(h: Poly, preinverse_reduction: bool) -> Result<Self, String> {
        let n = h.len().checked_sub(1).ok_or("zero norm modulus")?;
        require(
            n > 0 && h.coefficient(n)? == BigUint::one(),
            "norm modulus must be monic nonconstant",
        )?;
        let hi = h.reverse(n + 1).inverse_series(n);
        let weights = h.derivative().reverse(n).mullow(&hi, n);
        Ok(Self {
            h,
            hi,
            weights,
            preinverse_reduction,
            newton_remainders: std::cell::Cell::new(0),
            generic_remainders: std::cell::Cell::new(0),
            leading_cancellations: std::cell::Cell::new(0),
            inverse_attempts: std::cell::Cell::new(0),
            separate_gcd_checks: std::cell::Cell::new(0),
            batch_calls: std::cell::Cell::new(0),
            batch_fallbacks: std::cell::Cell::new(0),
            batch_modular_products: std::cell::Cell::new(0),
            denominator_reductions: std::cell::Cell::new(0),
            peak_denominators: std::cell::Cell::new(0),
        })
    }
    fn reduce(&self, value: &Poly) -> Result<Poly, String> {
        if !self.preinverse_reduction {
            self.generic_remainders
                .set(self.generic_remainders.get() + 1);
            return Ok(value.remainder(&self.h));
        }
        let (value, work) = value.remainder_preinv(&self.h, &self.hi)?;
        self.newton_remainders
            .set(self.newton_remainders.get() + work.newton_calls);
        self.generic_remainders
            .set(self.generic_remainders.get() + work.generic_calls);
        self.leading_cancellations
            .set(self.leading_cancellations.get() + work.leading_cancellations);
        Ok(value)
    }
    fn evaluate(&self, j: &Jet, field: &Field) -> Result<Option<[F; 3]>, String> {
        // Inversion already computes coprimality. Avoid a second large GCD on
        // successful queries; keep it on failure to preserve kernel vs error.
        self.inverse_attempts.set(self.inverse_attempts.get() + 1);
        let reduced;
        let denominator = if self.preinverse_reduction {
            reduced = self.reduce(&j[0])?;
            &reduced
        } else {
            &j[0]
        };
        let gi = match denominator.inverse_mod(&self.h) {
            Ok(inverse) => inverse,
            Err(reason) => {
                self.separate_gcd_checks
                    .set(self.separate_gcd_checks.get() + 1);
                if self.h.gcd(&j[0]).len() > 1 {
                    return Ok(None);
                }
                return Err(reason);
            }
        };
        self.evaluate_with_inverse(j, &gi, field).map(Some)
    }
    fn evaluate_with_inverse(&self, j: &Jet, gi: &Poly, field: &Field) -> Result<[F; 3], String> {
        let product = |value: &Poly| -> Result<Poly, String> {
            if self.preinverse_reduction {
                Ok(self.reduce(value)?.mulmod_preinv(gi, &self.h, &self.hi))
            } else {
                Ok(value.mulmod(gi, &self.h))
            }
        };
        let u = product(&j[1])?;
        let v = product(&j[2])?;
        let w = product(&j[3])?;
        let u2 = u.mulmod_preinv(&u, &self.h, &self.hi);
        let u3 = u2.mulmod_preinv(&u, &self.h, &self.hi);
        let uv = u.mulmod_preinv(&v, &self.h, &self.hi);
        let half = field.leave(field.inverse(field.small(2))?);
        let third = field.leave(field.inverse(field.small(3))?);
        let c2 = v.sub(&u2.scaled(&half));
        let c3 = w.sub(&uv).add(&u3.scaled(&third));
        Ok([
            field.enter(&u.dot(&self.weights)?),
            field.enter(&c2.dot(&self.weights)?),
            field.enter(&c3.dot(&self.weights)?),
        ])
    }
    fn evaluate_many(
        &self,
        jets: &[(usize, Jet)],
        field: &Field,
        batch: bool,
    ) -> Result<IndexedNormValues, String> {
        if !batch || jets.len() < 2 {
            return jets
                .iter()
                .map(|(q, jet)| self.evaluate(jet, field).map(|value| (*q, value)))
                .collect();
        }
        self.batch_calls.set(self.batch_calls.get() + 1);
        self.peak_denominators
            .set(self.peak_denominators.get().max(jets.len()));
        // h need not be irreducible: Montgomery's trick uses only units in
        // the commutative ring Fp[X]/h. Preinverse multiplication needs reduced
        // operands, so charge and retain each actual denominator reduction.
        let denominators: Vec<_> = jets
            .iter()
            .map(|(_, jet)| self.reduce(&jet[0]))
            .collect::<Result<_, _>>()?;
        self.denominator_reductions
            .set(self.denominator_reductions.get() + denominators.len() as u128);
        let product = |a: &Poly, b: &Poly| {
            self.batch_modular_products
                .set(self.batch_modular_products.get() + 1);
            a.mulmod_preinv(b, &self.h, &self.hi)
        };
        let mut prefix = Vec::with_capacity(denominators.len());
        prefix.push(denominators[0].clone());
        for denominator in &denominators[1..] {
            prefix.push(product(prefix.last().expect("prefix"), denominator));
        }
        self.inverse_attempts.set(self.inverse_attempts.get() + 1);
        let mut inverse = match prefix.last().expect("nonempty batch").inverse_mod(&self.h) {
            Ok(value) => value,
            Err(reason) => {
                self.batch_fallbacks.set(self.batch_fallbacks.get() + 1);
                let values: Vec<_> = jets
                    .iter()
                    .map(|(q, jet)| self.evaluate(jet, field).map(|value| (*q, value)))
                    .collect::<Result<_, _>>()?;
                require(
                    values.iter().any(|(_, value)| value.is_none()),
                    &format!(
                        "batch inverse failed despite individually invertible factors: {reason}"
                    ),
                )?;
                return Ok(values);
            }
        };
        let mut values = Vec::with_capacity(jets.len());
        for index in (1..jets.len()).rev() {
            let gi = product(&inverse, &prefix[index - 1]);
            values.push((
                jets[index].0,
                Some(self.evaluate_with_inverse(&jets[index].1, &gi, field)?),
            ));
            inverse = product(&inverse, &denominators[index]);
        }
        values.push((
            jets[0].0,
            Some(self.evaluate_with_inverse(&jets[0].1, &inverse, field)?),
        ));
        values.reverse();
        Ok(values)
    }
}

struct Coverage {
    b: usize,
    g: usize,
    block: usize,
    i: usize,
    j: usize,
    covered: BigUint,
    left: BigUint,
    expected_left: BigUint,
}
impl Coverage {
    fn new(b: usize, g: usize, block: usize, n: &BigUint) -> Result<Self, String> {
        let rectangular = BigUint::from(b) * g * 2u8;
        require(
            b > 0 && g > 0 && block > 0 && rectangular <= *n,
            "invalid coverage geometry",
        )?;
        Ok(Self {
            b,
            g,
            block,
            i: 0,
            j: 0,
            covered: BigUint::zero(),
            left: BigUint::zero(),
            expected_left: n - rectangular,
        })
    }
    fn tile(&mut self, i: usize, ni: usize, j: usize, nj: usize) -> Result<(), String> {
        require(
            self.i < self.b && i == self.i && j == self.j,
            "coverage gap/duplicate/order",
        )?;
        require(
            ni == self.block.min(self.b - self.i) && nj == self.block.min(self.g - self.j),
            "coverage extent",
        )?;
        self.covered += BigUint::from(ni) * nj * 2u8;
        self.j += nj;
        if self.j == self.g {
            self.j = 0;
            self.i += ni;
        }
        Ok(())
    }
    fn leftover(&mut self, ordinal: &BigUint) -> Result<(), String> {
        require(
            self.i == self.b
                && self.j == 0
                && ordinal == &self.left
                && self.left < self.expected_left,
            "leftover coverage",
        )?;
        self.left += 1u8;
        Ok(())
    }
    fn complete(&self, n: &BigUint) -> Result<(), String> {
        require(
            self.i == self.b
                && self.j == 0
                && self.left == self.expected_left
                && &self.covered + &self.left == *n,
            "incomplete coverage; assembly refused",
        )
    }
}

#[derive(Default)]
struct Work {
    baby_products: u128,
    baby_starts: u128,
    baby_additions: u128,
    giant_starts: u128,
    giant_additions: u128,
    leftover_starts: u128,
    leftover_additions: u128,
    tiles: u128,
    norm_calls: u128,
    prepared_calls: u128,
    norm_inverse_attempts: u128,
    norm_separate_gcd_checks: u128,
    norm_batch_calls: u128,
    norm_batch_fallbacks: u128,
    norm_batch_modular_products: u128,
    norm_denominator_reductions: u128,
    norm_peak_denominators: usize,
    norm_newton_remainders: u128,
    norm_generic_remainders: u128,
    norm_leading_cancellations: u128,
    walk: Walk,
}

/// Optional construction diagnostics, separate from mathematical output and
/// timing admission. A fresh file is mandatory; no per-point-loop I/O.
struct Progress {
    file: Option<std::fs::File>,
    start: std::time::Instant,
}
impl Progress {
    fn new() -> Result<Self, String> {
        std::env::var_os("CONDUCTOR_ISOGENY_PROGRESS")
            .map(|path| {
                std::fs::OpenOptions::new()
                    .create_new(true)
                    .write(true)
                    .open(path)
                    .map_err(|e| format!("fresh progress file: {e}"))
            })
            .transpose()
            .map(|file| Self {
                file,
                start: std::time::Instant::now(),
            })
    }
    fn mark(&mut self, phase: &str, i: usize, j: usize, q: Option<usize>) -> Result<(), String> {
        if let Some(file) = self.file.as_mut() {
            use std::io::Write;
            serde_json::to_writer(&mut *file, &json!({"phase":phase,"i":i,"j":j,"target":q,"elapsed_ns":self.start.elapsed().as_nanos().to_string()}))
                .map_err(|e| e.to_string())?;
            file.write_all(b"\n").map_err(|e| e.to_string())?;
        }
        Ok(())
    }
}
struct Input {
    field: Field,
    a: F,
    b: F,
    ell: BigUint,
    k: Point,
    points: Vec<Point>,
    twist: F,
}
fn parse_input(text: &str, twist: &str, api: &Api) -> Result<Input, String> {
    let mut words = text.split_whitespace();
    let mut next = || words.next().ok_or("missing case header".to_string());
    let p = decimal(next()?)?;
    require(
        p > BigUint::from(3u8) && p.bits() <= 256,
        "field outside5..2^256",
    )?;
    require(api.is_prime(&p), "nonprime field modulus")?;
    let aa = coefficient(next()?, &p)?;
    let bb = coefficient(next()?, &p)?;
    let ell = decimal(next()?)?;
    require(
        ell >= BigUint::from(5u8) && ell != p && api.is_prime(&ell),
        "invalid or nonprime degree",
    )?;
    let field = Field::new(p)?;
    let a = field.enter(&aa);
    let b = field.enter(&bb);
    let twist = decimal(twist)?;
    require(
        !twist.is_zero() && twist < field.p,
        "noncanonical or zero twist scale",
    )?;
    let twist = field.enter(&twist);
    let kx = next()?;
    let ky = next()?;
    let k = field.point(kx, ky)?;
    let count = decimal(next()?)?.to_usize().ok_or("point count width")?;
    require(count <= 64, "at most64 point inputs")?;
    let mut points = Vec::with_capacity(count);
    for _ in 0..count {
        let x = words.next().ok_or("missing point input")?;
        points.push(if x == "O" {
            None
        } else {
            field.point(x, words.next().ok_or("missing point ordinate")?)?
        });
    }
    require(words.next().is_none(), "extra input after declared points")?;
    require(
        field.add(
            field.mul(field.small(4), field.mul(field.square(a), a)),
            field.mul(field.small(27), field.square(b)),
        ) != [0; 4],
        "singular source",
    )?;
    Ok(Input {
        field,
        a,
        b,
        ell,
        k,
        points,
        twist,
    })
}

fn construct(
    input: &Input,
    ctx: Rc<Context>,
    block: usize,
    max_window: usize,
    baby_window: usize,
    batch: usize,
) -> Result<serde_json::Value, String> {
    let Input {
        field: f,
        a,
        b,
        ell,
        k,
        points,
        twist,
    } = input;
    let (a, b, k, twist) = (*a, *b, *k, *twist);
    require(
        block > 0 && max_window > 0 && (1..=65536).contains(&batch),
        "invalid block/window/batch",
    )?;
    let n = (ell - 1u8) / 2u8;
    let mut bs = (&n / 2u8).sqrt().max(BigUint::one());
    if baby_window != 0 {
        bs = BigUint::from(baby_window);
        require(&bs * 2u8 <= n, "baby window outside coverage range")?;
    }
    let bcount = bs.to_usize().ok_or("baby index width")?;
    let gcount = (&n / (&bs * 2u8)).to_usize().ok_or("giant index width")?;
    require(
        gcount > 0 && bcount <= max_window && gcount <= max_window,
        "window exceeds declared limit; assembly refused",
    )?;
    require(
        f.on(k, a, b) && k.is_some() && f.multiply(k, ell, a)?.is_none(),
        "kernel witness",
    )?;
    let untwist = f.inverse(twist)?;
    let t2 = f.square(twist);
    let t3 = f.mul(t2, twist);
    let sourcea = f.mul(t2, a);
    let sourceb = f.mul(t3, b);
    for &p in points {
        require(f.on(p, sourcea, sourceb), "source membership")?;
    }
    let mut coverage = Coverage::new(bcount, gcount, block, &n)?;
    let norm_strategy = match std::env::var("CONDUCTOR_NORM_STRATEGY") {
        Ok(value) if value == "individual" || value == "batch" => value,
        Err(std::env::VarError::NotPresent) => "batch".to_string(),
        _ => return Err("CONDUCTOR_NORM_STRATEGY must be individual or batch".into()),
    };
    let reduction_strategy = match std::env::var("CONDUCTOR_POLY_REDUCTION") {
        Ok(value) if value == "generic" || value == "preinverse" => value,
        Err(std::env::VarError::NotPresent) => "generic".to_string(),
        _ => return Err("CONDUCTOR_POLY_REDUCTION must be generic or preinverse".into()),
    };
    let mut work = Work::default();
    let mut progress = Progress::new()?;
    progress.mark("setup-complete", bcount, gcount, None)?;
    let mut sums = vec![[[0; 4]; 3]; points.len() + 1];
    let mut kernel: Vec<bool> = points.iter().map(Option::is_none).collect();
    let constant = |x: F| Poly::constant(ctx.clone(), &f.leave(x));
    let mut z = Poly::zero(ctx.clone());
    z.set_coefficient(1, &BigUint::one());
    let baby_step = f.multiply(k, &BigUint::from(2u8), a)?;
    let giant_step = f.multiply(k, &(BigUint::from(bcount) * 4u8), a)?;
    let two = f.small(2);
    let three = f.small(3);
    let four = f.small(4);
    let twelve = f.small(12);
    for i in (0..bcount).step_by(block) {
        progress.mark("baby-start", i, 0, None)?;
        let ni = block.min(bcount - i);
        let start = f.multiply(k, &(BigUint::from(i) * 2u8 + 1u8), a)?;
        work.baby_starts += 1;
        let roots = f.walk_x(start, baby_step, a, ni, batch, &mut work.walk)?;
        work.baby_additions += ni.saturating_sub(1) as u128;
        let roots: Vec<BigUint> = roots.into_iter().map(|x| f.leave(x)).collect();
        let norm = Norm::new(
            Poly::roots(ctx.clone(), &roots)?,
            reduction_strategy == "preinverse",
        )?;
        progress.mark("baby-prepared", i, 0, None)?;
        work.baby_products += 1;
        for j in (0..gcount).step_by(block) {
            progress.mark("giant-start", i, j, None)?;
            let nj = block.min(gcount - j);
            let mut bins: Vec<Vec<Option<Jet>>> =
                (0..points.len() + 1).map(|_| Vec::new()).collect();
            let start = f.multiply(k, &((BigUint::from(j) * 4u8 + 2u8) * bcount), a)?;
            work.giant_starts += 1;
            for x in f.walk_x(start, giant_step, a, nj, batch, &mut work.walk)? {
                let zm = z.sub(&constant(x));
                let zp = z.add(&constant(x));
                let xz = z.scaled(&f.leave(x));
                let f0 = zm.mul(&zm);
                let f1 = xz
                    .add(&constant(a))
                    .mul(&zp)
                    .scaled(&f.leave(f.neg(two)))
                    .sub(&constant(f.mul(four, b)));
                let xa = xz.sub(&constant(a));
                let f2 = xa.mul(&xa).sub(&zp.scaled(&f.leave(f.mul(four, b))));
                let mut jet = zero_jet(&ctx);
                jet[0] = f0.clone();
                jet[1] = f1.clone();
                jet[2] = f2.clone();
                ingest(&mut bins[0], jet, &ctx);
                for q in 0..points.len() {
                    if !kernel[q] {
                        let alpha = f.mul(points[q].expect("nonzero").0, untwist);
                        let mut jet = zero_jet(&ctx);
                        jet[0] = f0
                            .scaled(&f.leave(f.square(alpha)))
                            .add(&f1.scaled(&f.leave(alpha)))
                            .add(&f2);
                        jet[1] = f0.scaled(&f.leave(f.mul(two, alpha))).add(&f1);
                        jet[2] = f0.clone();
                        ingest(&mut bins[q + 1], jet, &ctx);
                    }
                }
            }
            work.giant_additions += nj.saturating_sub(1) as u128;
            progress.mark("giant-jets-built", i, j, None)?;
            let mut jets = Vec::with_capacity(sums.len());
            for q in 0..sums.len() {
                if q == 0 || !kernel[q - 1] {
                    progress.mark("jet-finish-start", i, j, Some(q))?;
                    work.norm_calls += 1;
                    jets.push((q, finish(&mut bins[q], &ctx)));
                    progress.mark("jet-finish-complete", i, j, Some(q))?;
                }
            }
            progress.mark("norm-batch-start", i, j, None)?;
            for (q, value) in norm.evaluate_many(&jets, f, norm_strategy == "batch")? {
                work.prepared_calls += 1;
                if let Some(value) = value {
                    for (s, v) in sums[q].iter_mut().zip(value) {
                        *s = f.add(*s, v);
                    }
                } else {
                    require(q > 0, "infinity-jet collision")?;
                    kernel[q - 1] = true;
                }
            }
            progress.mark("norm-batch-complete", i, j, None)?;
            coverage.tile(i, ni, j, nj)?;
            work.tiles += 1;
            progress.mark("rectangle-complete", i, j, None)?;
        }
        work.norm_inverse_attempts += norm.inverse_attempts.get();
        work.norm_separate_gcd_checks += norm.separate_gcd_checks.get();
        work.norm_batch_calls += norm.batch_calls.get();
        work.norm_batch_fallbacks += norm.batch_fallbacks.get();
        work.norm_batch_modular_products += norm.batch_modular_products.get();
        work.norm_denominator_reductions += norm.denominator_reductions.get();
        work.norm_newton_remainders += norm.newton_remainders.get();
        work.norm_generic_remainders += norm.generic_remainders.get();
        work.norm_leading_cancellations += norm.leading_cancellations.get();
        work.norm_peak_denominators = work
            .norm_peak_denominators
            .max(norm.peak_denominators.get());
    }
    progress.mark("leftover-start", bcount, gcount, None)?;
    let mut moments = [
        f.neg(sums[0][0]),
        f.neg(f.mul(two, sums[0][1])),
        f.neg(f.mul(three, sums[0][2])),
    ];
    let mut index = BigUint::from(bcount) * gcount * 4u8 + 1u8;
    let mut ordinal = BigUint::zero();
    let mut leftover = if &index < ell {
        work.leftover_starts += 1;
        f.multiply(k, &index, a)?
    } else {
        None
    };
    let half = f.inverse(two)?;
    let third = f.inverse(three)?;
    while &index < ell {
        let x = leftover.ok_or("leftover infinity")?.0;
        let x2 = f.square(x);
        moments[0] = f.add(moments[0], x);
        moments[1] = f.add(moments[1], x2);
        moments[2] = f.add(moments[2], f.mul(x2, x));
        for q in 0..points.len() {
            if !kernel[q] {
                let alpha = f.mul(points[q].expect("nonzero").0, untwist);
                if alpha == x {
                    kernel[q] = true;
                    continue;
                }
                let r = f.inverse(f.sub(alpha, x))?;
                let r2 = f.square(r);
                sums[q + 1][0] = f.add(sums[q + 1][0], r);
                sums[q + 1][1] = f.sub(sums[q + 1][1], f.mul(r2, half));
                sums[q + 1][2] = f.add(sums[q + 1][2], f.mul(f.mul(r2, r), third));
            }
        }
        coverage.leftover(&ordinal)?;
        ordinal += 1u8;
        index += 2u8;
        if &index < ell {
            leftover = f.add_point(leftover, baby_step, a)?;
            work.leftover_additions += 1;
        }
    }
    coverage.complete(&n)?;
    progress.mark("leftover-complete", bcount, gcount, None)?;
    let nf = f.enter(&n);
    let ef = f.enter(ell);
    let ca = f.mul(
        t2,
        f.sub(
            a,
            f.mul(f.small(10), f.add(f.mul(three, moments[1]), f.mul(a, nf))),
        ),
    );
    let cb = f.mul(
        t3,
        f.sub(
            b,
            f.mul(
                f.small(14),
                f.add(
                    f.add(
                        f.mul(f.small(5), moments[2]),
                        f.mul(f.mul(three, a), moments[0]),
                    ),
                    f.mul(f.mul(two, b), nf),
                ),
            ),
        ),
    );
    let mut images = Vec::with_capacity(points.len());
    for q in 0..points.len() {
        let image = if kernel[q] {
            None
        } else {
            let (px, y) = points[q].expect("nonzero");
            let x = f.mul(px, untwist);
            let d = sums[q + 1];
            let fx = f.add(f.add(f.mul(f.square(x), x), f.mul(a, x)), b);
            let df = f.add(f.mul(three, f.square(x)), a);
            let hx = f.mul(
                twist,
                f.sub(
                    f.sub(
                        f.sub(f.mul(ef, x), f.mul(two, moments[0])),
                        f.mul(f.mul(two, df), d[0]),
                    ),
                    f.mul(f.mul(f.small(8), fx), d[1]),
                ),
            );
            let hy = f.mul(
                y,
                f.sub(
                    f.sub(
                        f.sub(ef, f.mul(f.mul(twelve, x), d[0])),
                        f.mul(f.mul(twelve, df), d[1]),
                    ),
                    f.mul(f.mul(f.small(24), fx), d[2]),
                ),
            );
            Some((hx, hy))
        };
        require(f.on(image, ca, cb), "destination membership")?;
        images.push(json!({"input":f.encoded(points[q]),"image":f.encoded(image)}));
    }
    progress.mark("map-complete", bcount, gcount, None)?;
    Ok(
        json!({"status":"complete_evaluation","implementation":"rust_complete_twist_v1","p":f.p.to_string(),"source":[f.leave(sourcea).to_string(),f.leave(sourceb).to_string()],"ell":ell.to_string(),"auxiliary_kernel":f.encoded(k),"twist_scale":f.leave(twist).to_string(),"auxiliary_source":[f.leave(a).to_string(),f.leave(b).to_string()],"codomain":[f.leave(ca).to_string(),f.leave(cb).to_string()],"baby_count":bcount,"giant_count":gcount,"block":block,"max_window":max_window,"kernel_pairs_covered":n.to_string(),"images":images,
       "work_counts":{"baby_products":work.baby_products.to_string(),"baby_scalar_starts":work.baby_starts.to_string(),"baby_recurrence_additions":work.baby_additions.to_string(),"giant_scalar_starts":work.giant_starts.to_string(),"giant_recurrence_additions":work.giant_additions.to_string(),"leftover_scalar_starts":work.leftover_starts.to_string(),"leftover_recurrence_additions":work.leftover_additions.to_string(),"rectangles":work.tiles.to_string(),"lognorm_calls":work.norm_calls.to_string()},
       "walk_backend":{"name":"rust_existing_mont_jacobian","batch_cap":batch,"batch_inverse_calls":work.walk.inverse_calls.to_string(),"projective_additions":work.walk.additions.to_string(),"projective_points":work.walk.points.to_string(),"peak_batch_points":work.walk.peak},
       "norm_backend":{"name":"rust_prepared_flint_preinverse_reduction_v4","strategy":norm_strategy,"reduction_strategy":reduction_strategy,"newton_remainder_calls":work.norm_newton_remainders.to_string(),"explicit_generic_remainder_calls":work.norm_generic_remainders.to_string(),"monic_leading_cancellations":work.norm_leading_cancellations.to_string(),"modulus_preparations":work.baby_products.to_string(),"evaluations":work.prepared_calls.to_string(),"inverse_attempts":work.norm_inverse_attempts.to_string(),"separate_gcd_checks":work.norm_separate_gcd_checks.to_string(),"batch_calls":work.norm_batch_calls.to_string(),"batch_fallbacks":work.norm_batch_fallbacks.to_string(),"batch_modular_products":work.norm_batch_modular_products.to_string(),"denominator_reductions":work.norm_denominator_reductions.to_string(),"peak_denominators":work.norm_peak_denominators,"decimal_ffi_marshalling":true},"ordinary_status":null,"conductor_gap":null,"runtime_measurements":null,"cost_accounting":"native arithmetic and FFI conversion work unpriced; no performance admission"}),
    )
}

#[allow(clippy::too_many_arguments)]
pub fn run(
    input: &Path,
    out: &Path,
    library: &Path,
    expected_sha: &str,
    twist: &str,
    max_window: usize,
    block: usize,
    baby_window: usize,
    batch: usize,
    lock: &str,
) -> Result<(), String> {
    let api = Api::load(library, expected_sha)?;
    let text = std::fs::read_to_string(input).map_err(|e| e.to_string())?;
    let input = parse_input(&text, twist, &api)?;
    let _lock = crypto_lib::cryptanalysis::ecbench::isolation::BenchLock::acquire(lock, false)?;
    // Refuse overwriting output before any complete construction is started.
    require(!out.exists(), "fresh output path required")?;
    let ctx = Context::new(api, &input.field.p)?;
    let mut value = construct(&input, ctx, block, max_window, baby_window, batch)?;
    value["native_library_sha256"] = json!(expected_sha);
    let (binary, _) =
        crypto_lib::store::hash_file(&std::env::current_exe().map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    value["binary_sha256"] = json!(binary);
    let mut stream = std::fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(out)
        .map_err(|e| e.to_string())?;
    use std::io::Write;
    serde_json::to_writer(&mut stream, &value).map_err(|e| e.to_string())?;
    stream.write_all(b"\n").map_err(|e| e.to_string())?;
    println!("complete Rust evaluation -> {}", out.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn coverage_rejects_incomplete_duplicate_extent_and_leftover() {
        let n = BigUint::from(9u8);
        let mut c = Coverage::new(2, 2, 1, &n).unwrap();
        assert!(c.complete(&n).is_err());
        assert!(c.tile(0, 1, 1, 1).is_err());
        assert!(c.tile(0, 2, 0, 1).is_err());
        c.tile(0, 1, 0, 1).unwrap();
        assert!(c.tile(0, 1, 0, 1).is_err());
        c.tile(0, 1, 1, 1).unwrap();
        c.tile(1, 1, 0, 1).unwrap();
        c.tile(1, 1, 1, 1).unwrap();
        assert!(c.complete(&n).is_err());
        assert!(c.leftover(&BigUint::one()).is_err());
        c.leftover(&BigUint::zero()).unwrap();
        c.complete(&n).unwrap();
    }
    #[test]
    fn canonical_decimal_guards_reject_signs_and_aliases() {
        for s in ["", "+1", "-1", "01", "1e3", " 1"] {
            assert!(decimal(s).is_err(), "{s}");
        }
        assert_eq!(decimal("0").unwrap(), BigUint::zero());
    }
    #[test]
    fn signed_source_coefficients_preserve_field_residues() {
        let p = BigUint::from(71u8);
        for (text, expected) in [("-140", 2u8), ("+5", 5), ("76", 5), ("-0", 0)] {
            assert_eq!(coefficient(text, &p).unwrap(), BigUint::from(expected));
        }
        for text in ["-", "+", "-01", "+01"] {
            assert!(coefficient(text, &p).is_err());
        }
    }
}
