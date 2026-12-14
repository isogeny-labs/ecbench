//! Bounded public synthetic coordinates in the existing D=-19 family.
//! Parameter and point generation is not an evaluated conductor crossing.
use super::{require, Api, Field, Point, F};
use num_bigint::BigUint;
use num_traits::{One, Zero};
use serde::Serialize;
use serde_json::{json, Value};
use std::{fmt::Write as _, fs, io::Write as _, path::Path};

#[derive(clap::Args)]
pub struct Args {
    #[arg(long)]
    out: std::path::PathBuf,
    #[arg(long)]
    native_library: std::path::PathBuf,
    #[arg(long)]
    native_sha256: String,
    #[arg(long, default_value_t = 42)]
    degree_bits: u32,
    #[arg(long, default_value_t = 2026113042)]
    seed: u64,
    #[arg(long, default_value_t = 100000)]
    q_draws: u64,
    #[arg(long, default_value_t = 1000000)]
    degree_trials: u64,
    #[arg(long, default_value_t = 4096)]
    point_trials: u64,
    #[arg(long, default_value = crypto_lib::cryptanalysis::ecbench::isolation::DEFAULT_LOCK)]
    lock: String,
}

fn next(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e3779b97f4a7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}
fn mul_mod(a: u64, b: u64, q: u64) -> u64 {
    (u128::from(a) * u128::from(b) % u128::from(q)) as u64
}
fn pow_mod(mut a: u64, mut e: u64, q: u64) -> u64 {
    let mut out = 1;
    while e != 0 {
        if e & 1 != 0 {
            out = mul_mod(out, a, q);
        }
        a = mul_mod(a, a, q);
        e >>= 1;
    }
    out
}
fn write_json(path: &Path, value: &Value) -> Result<(), String> {
    let mut f = fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(path)
        .map_err(|e| e.to_string())?;
    serde_json::to_writer_pretty(&mut f, value).map_err(|e| e.to_string())?;
    f.write_all(b"\n").map_err(|e| e.to_string())
}
#[derive(Default, Serialize)]
struct Search {
    q_draws: u64,
    q_primes: u64,
    splitting_q: u64,
    degree_candidates: u64,
    degree_primes: u64,
    field_primes: u64,
    repeated_subgroup_factor_rejects: u64,
}
struct Params {
    p: BigUint,
    ell: BigUint,
    r: u64,
    n: BigUint,
    nt: BigUint,
}
fn parameters(
    args: &Args,
    api: &Api,
    state: &mut u64,
    work: &mut Search,
    events: &mut fs::File,
) -> Result<Option<Params>, String> {
    let lower = BigUint::one() << (args.degree_bits - 1);
    let upper = &lower << 1usize;
    for _ in 0..args.q_draws {
        work.q_draws += 1;
        let q = u64::from((next(state) as u32) | 0x80000003);
        if !api.is_prime(&BigUint::from(q)) {
            continue;
        }
        work.q_primes += 1;
        let s = pow_mod(q - 19, (q + 1) / 4, q);
        if mul_mod(s, s, q) != q - 19 {
            continue;
        }
        work.splitting_q += 1;
        let inverse_five = pow_mod(5, q - 2, q);
        for numerator in [(1 + s) % q, (1 + q - s) % q] {
            let root = mul_mod(numerator, inverse_five, q);
            let k0 = ((11 - root % 8) * (q % 8)) % 8;
            let base = BigUint::from(root + q * k0);
            let step = BigUint::from(q) * 8u8;
            let mut ell = if base < lower {
                &base + ((&lower - &base + &step - 1u8) / &step) * &step
            } else {
                base
            };
            while ell < upper {
                if work.degree_candidates == args.degree_trials {
                    return Ok(None);
                }
                work.degree_candidates += 1;
                if api.is_prime(&ell) {
                    work.degree_primes += 1;
                    let square = &ell * &ell;
                    let p = &square * 5u8 - &ell + 1u8;
                    let prime_p = api.is_prime(&p);
                    writeln!(events, "{}", json!({"ell":ell.to_string(),"q":q,"p":p.to_string(),"native_field_prime":prime_p})).map_err(|e| e.to_string())?;
                    if prime_p {
                        work.field_primes += 1;
                        let n = &p - &ell + 3u8;
                        let qb = BigUint::from(q);
                        require((&n % &qb).is_zero(), "CRT subgroup relation")?;
                        if (&n % (&qb * &qb)).is_zero() {
                            work.repeated_subgroup_factor_rejects += 1;
                        } else {
                            require(
                                ell.bits() == u64::from(args.degree_bits)
                                    && (&ell % 8u8) == BigUint::from(3u8),
                                "degree interval/congruence",
                            )?;
                            return Ok(Some(Params {
                                p,
                                ell,
                                r: q,
                                n,
                                nt: square * 5u8,
                            }));
                        }
                    }
                }
                ell += &step;
            }
        }
    }
    Ok(None)
}

struct Sampler {
    state: u64,
    remaining: u64,
    x_candidates: u64,
}
impl Sampler {
    fn point(&mut self, f: &Field, a: F, b: F) -> Result<Point, String> {
        let exponent = (&f.p + 1u8) / 4u8;
        while self.remaining != 0 {
            self.remaining -= 1;
            self.x_candidates += 1;
            let mut bytes = [0u8; 32];
            for chunk in bytes.as_chunks_mut::<8>().0 {
                chunk.copy_from_slice(&next(&mut self.state).to_le_bytes());
            }
            let x = f.enter(&(BigUint::from_bytes_le(&bytes) % &f.p));
            let rhs = f.add(f.add(f.mul(f.square(x), x), f.mul(a, x)), b);
            let y = f.f.pow(&rhs, &exponent);
            if f.square(y) == rhs {
                return Ok(Some((x, y)));
            }
        }
        Err("global public point-sampling budget exhausted".into())
    }
}
fn point_json(f: &Field, p: Point) -> Result<Value, String> {
    let (x, y) = p.ok_or("unexpected identity in coordinate receipt")?;
    Ok(json!([f.leave(x).to_string(), f.leave(y).to_string()]))
}
fn numeric(value: &Value) -> Result<Value, String> {
    match value {
        Value::String(s) => serde_json::from_str(s).map_err(|e| e.to_string()),
        Value::Array(a) => a
            .iter()
            .map(numeric)
            .collect::<Result<Vec<_>, _>>()
            .map(Value::Array),
        _ => Ok(value.clone()),
    }
}
fn coordinates(
    args: &Args,
    p: &Params,
    sampler: &mut Sampler,
    work: &Search,
) -> Result<Value, String> {
    let f = Field::new(p.p.clone())?;
    require(
        (&p.p % 8u8) == BigUint::from(3u8),
        "source square-root/twist condition",
    )?;
    let j = f.neg(f.small(884736));
    let delta = f.sub(f.small(1728), j);
    let mut a = f.mul(f.small(3), f.mul(j, delta));
    let mut b = f.mul(f.small(2), f.mul(j, f.square(delta)));
    // CM supplies only the two opposite traces; a non-5-torsion point
    // distinguishes their orders because gcd(N,NT) divides5. Independent
    // PARI cardinalities remain mandatory before accepting these models.
    let probe = loop {
        let point = sampler.point(&f, a, b)?;
        if f.multiply(point, &BigUint::from(5u8), a)?.is_some() {
            break point;
        }
    };
    if f.multiply(probe, &p.nt, a)?.is_some() {
        require(
            f.multiply(probe, &p.n, a)?.is_none(),
            "neither CM trace annihilates source sample",
        )?;
        a = f.mul(f.small(4), a);
        b = f.mul(f.small(8), b);
    }
    let (kernel, five) = loop {
        let point = sampler.point(&f, a, b)?;
        let kernel = f.multiply(point, &BigUint::from(5u8), a)?;
        let five = f.multiply(point, &p.ell, a)?;
        if kernel.is_some() && five.is_some() {
            require(
                f.multiply(kernel, &p.ell, a)?.is_none()
                    && f.multiply(five, &BigUint::from(5u8), a)?.is_none(),
                "auxiliary kernel/five-torsion order",
            )?;
            break (kernel, five);
        }
    };
    let mut probes = Vec::new();
    while probes.len() < 4 {
        let point = sampler.point(&f, a, b)?;
        let point = f.multiply(point, &BigUint::from(5u8), a)?;
        if point.is_some() && point != kernel && !probes.contains(&point) {
            require(f.multiply(point, &p.ell, a)?.is_none(), "probe order")?;
            probes.push(point);
        }
    }
    let ea = f.mul(f.small(4), a);
    let eb = f.mul(f.small(8), b);
    let cofactor = &p.n / p.r;
    let generator = loop {
        let point = sampler.point(&f, ea, eb)?;
        let point = f.multiply(point, &cofactor, ea)?;
        if point.is_some() {
            require(
                f.multiply(point, &BigUint::from(p.r), ea)?.is_none(),
                "chosen subgroup order",
            )?;
            break point;
        }
    };
    let mut scalar_state = args.seed ^ 0x2026113042aa;
    let mut scalars = vec![1u64];
    while scalars.len() < 3 {
        let k = next(&mut scalar_state) % (p.r - 1) + 1;
        if !scalars.contains(&k) {
            scalars.push(k);
        }
    }
    let points: Vec<_> = scalars
        .iter()
        .map(|k| {
            f.multiply(generator, &BigUint::from(*k), ea)
                .and_then(|point| point_json(&f, point))
        })
        .collect::<Result<_, _>>()?;
    let probes: Vec<_> = probes
        .into_iter()
        .map(|point| point_json(&f, point))
        .collect::<Result<_, _>>()?;
    Ok(json!({
        "schema":"conductor.native-coordinate-candidate/v1",
        "status":"candidate_coordinates_generated_not_independently_verified",
        "provenance":"native existing Mont4/FLINT primitives; deterministic public sampler, not asserted uniform or secret-safe",
        "seed":args.seed,"p":p.p.to_string(),"field_bits":p.p.bits(),"ell":p.ell.to_string(),"ell_bits":p.ell.bits(),"r":p.r,"r_bits":32,
        "group_order_model":p.n.to_string(),"auxiliary_group_order_model":p.nt.to_string(),"cofactor_model":cofactor.to_string(),"trace":(&p.ell-2u8).to_string(),
        "auxiliary_source":[f.leave(a).to_string(),f.leave(b).to_string()],"source":[f.leave(ea).to_string(),f.leave(eb).to_string()],
        "kernel":point_json(&f,kernel)?,"auxiliary_five_torsion":point_json(&f,five)?,"auxiliary_probe_candidates":probes,"generator":point_json(&f,generator)?,
        "map_input_scalars":scalars,"map_input_points":points,"twist_scale":"2","search_counts":work,"point_x_candidates":sampler.x_candidates,
        "quotient":null,"certified_End_conductor_target":null,"independent_point_count_certificate":null,"ECDLP_measured":false,"original80bit_goal_complete":false
    }))
}

pub fn run(args: &Args) -> Result<(), String> {
    require(
        (40..=120).contains(&args.degree_bits)
            && args.q_draws > 0
            && args.degree_trials > 0
            && args.point_trials > 0,
        "candidate bit range/budgets",
    )?;
    require(
        !args.out.exists(),
        "fresh candidate output directory required",
    )?;
    let api = Api::load(&args.native_library, &args.native_sha256)?;
    let _lock =
        crypto_lib::cryptanalysis::ecbench::isolation::BenchLock::acquire(&args.lock, false)?;
    fs::create_dir(&args.out).map_err(|e| e.to_string())?;
    let mut events = fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(args.out.join("search-events.jsonl"))
        .map_err(|e| e.to_string())?;
    let mut state = args.seed;
    let mut work = Search::default();
    let selected = parameters(args, &api, &mut state, &mut work, &mut events);
    write_json(
        &args.out.join("search-summary.json"),
        &json!({"scope":"bounded parameter search only","seed":args.seed,"degree_bits":args.degree_bits,"parameter_found":matches!(&selected,Ok(Some(_))),"search_error":selected.as_ref().err(),"work":work}),
    )?;
    let p = selected?.ok_or("no candidate within declared parameter-search bounds")?;
    write_json(
        &args.out.join("parameter-candidate.json"),
        &json!({"p":p.p.to_string(),"ell":p.ell.to_string(),"r":p.r,"N":p.n.to_string(),"NT":p.nt.to_string(),"status":"not an evaluated crossing"}),
    )?;
    let mut sampler = Sampler {
        state,
        remaining: args.point_trials,
        x_candidates: 0,
    };
    let result = coordinates(args, &p, &mut sampler, &work);
    write_json(
        &args.out.join("point-search-summary.json"),
        &json!({"x_candidates":sampler.x_candidates,"remaining_budget":sampler.remaining,"coordinates_generated":result.is_ok(),"error":result.as_ref().err()}),
    )?;
    let mut c = result?;
    let (binary, _) =
        crypto_lib::store::hash_file(&std::env::current_exe().map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    c["binary_sha256"] = json!(binary);
    c["native_library_sha256"] = json!(args.native_sha256);
    write_json(&args.out.join("candidate.json"), &c)?;
    let mut input = format!(
        "{} {} {} {} {} {} 3\n",
        c["p"].as_str().unwrap(),
        c["auxiliary_source"][0].as_str().unwrap(),
        c["auxiliary_source"][1].as_str().unwrap(),
        c["ell"].as_str().unwrap(),
        c["kernel"][0].as_str().unwrap(),
        c["kernel"][1].as_str().unwrap()
    );
    for point in c["map_input_points"].as_array().unwrap() {
        writeln!(
            &mut input,
            "{} {}",
            point[0].as_str().unwrap(),
            point[1].as_str().unwrap()
        )
        .map_err(|e| e.to_string())?;
    }
    fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(args.out.join("main.txt"))
        .and_then(|mut f| f.write_all(input.as_bytes()))
        .map_err(|e| e.to_string())?;
    let audit = numeric(&json!([
        c["p"],
        c["ell"],
        c["r"],
        c["group_order_model"],
        c["auxiliary_group_order_model"],
        c["auxiliary_source"],
        c["source"],
        c["kernel"],
        c["auxiliary_probe_candidates"],
        c["auxiliary_five_torsion"],
        c["generator"],
        c["map_input_scalars"],
        c["map_input_points"]
    ]))?;
    let mut f = fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(args.out.join("candidate-audit.gpvec"))
        .map_err(|e| e.to_string())?;
    serde_json::to_writer(&mut f, &audit).map_err(|e| e.to_string())?;
    f.write_all(b"\n").map_err(|e| e.to_string())?;
    println!(
        "{}",
        json!({"status":"candidate coordinates generated; independent source checks and actual quotient pending","degree_bits":p.ell.bits(),"field_bits":p.p.bits(),"candidate":args.out.join("candidate.json")})
    );
    Ok(())
}
