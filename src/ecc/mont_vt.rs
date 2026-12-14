//! Variable-time fixed-width Montgomery arithmetic mod an odd `p < 2^(64·N)`,
//! for the public-input Jacobian ladder of [`Point::scalar_mul`].
//!
//! [`FieldElement`]'s operations run on `num-bigint`: every one allocates,
//! multiplies in a general loop and reduces by a long division, and an
//! inversion is a 3-multiplications-a-bit exponentiation.  Here an element
//! is `N` words in Montgomery form (`a·R mod p`, `R = 2^(64·N)`), the
//! product is one CIOS pass, and every value is kept in `[0, p)`, so the
//! Montgomery form is canonical: zero tests and equality tests are the ones
//! on the integers.  Nothing here depends on `p` being prime: the formulas
//! are ring operations, and the inversion is the Fermat power `a^(p−2)`
//! that [`FieldElement::inv`] computes, so results equal the `BigUint`
//! path's for every odd modulus.  Variable time: for public values only.
//!
//! [`Point::scalar_mul`]: super::point::Point::scalar_mul
//! [`FieldElement`]: super::field::FieldElement
//! [`FieldElement::inv`]: super::field::FieldElement::inv

use num_bigint::BigUint;

/// The constants of an odd modulus `p` of at most `N` words.
#[derive(Clone, Copy)]
pub(crate) struct Mont<const N: usize> {
    p: [u64; N],
    /// `-p⁻¹ mod 2^64`.
    n0: u64,
    /// `R² mod p`.
    r2: [u64; N],
    /// `R mod p`: one, in Montgomery form.
    one: [u64; N],
    /// `R³ mod p`: converts a plain inverse `(aR)⁻¹` back to `a⁻¹R`.
    r3: [u64; N],
    /// `p`, `n0`, `H = (n0·p + 1)/2^64` and `n1` (`pn0[N] = n0`,
    /// `pn0[N+1..2N+1] = H`, `pn0[2N+1] = n1` with `n0 + n1·2^64 = -p⁻¹ mod
    /// 2^128`), contiguous for the ADX kernels, which read them through one
    /// pointer register.  `H` is the quotient-pipelining constant of
    /// [`mont_mul4_adx_qp`] / [`mont_mul6_adx_qp`], `n1` the two-word factor's
    /// high word for [`mont_mul4_adx_tw`] / [`mont_mul6_adx_tw`].
    pn0: [u64; 20],
    /// `p` in 52-bit limbs (`⌈64N/52⌉` used, zero padded) for the IFMA
    /// kernels.
    p52: [u64; 8],
}

fn limbs<const N: usize>(v: &BigUint) -> Option<[u64; N]> {
    let mut out = [0u64; N];
    let mut it = v.iter_u64_digits();
    for o in out.iter_mut() {
        match it.next() {
            Some(d) => *o = d,
            None => return Some(out),
        }
    }
    it.next().is_none().then_some(out)
}

fn to_big<const N: usize>(a: &[u64; N]) -> BigUint {
    BigUint::from_slice(
        &a.iter()
            .flat_map(|w| [*w as u32, (*w >> 32) as u32])
            .collect::<Vec<u32>>(),
    )
}

/// `a ≥ b`.
#[inline(always)]
fn geq<const N: usize>(a: &[u64; N], b: &[u64; N]) -> bool {
    for i in (0..N).rev() {
        if a[i] != b[i] {
            return a[i] > b[i];
        }
    }
    true
}

/// `a − b` in place, returning the borrow.
#[inline(always)]
fn sub_in_place<const N: usize>(a: &mut [u64; N], b: &[u64; N]) -> bool {
    let mut borrow = false;
    for i in 0..N {
        let (d, b1) = a[i].overflowing_sub(b[i]);
        let (d, b2) = d.overflowing_sub(borrow as u64);
        a[i] = d;
        borrow = b1 | b2;
    }
    borrow
}

impl<const N: usize> Mont<N> {
    /// The modulus words (for kernels outside this file).
    #[allow(dead_code)] // unused where this file is included by path
    #[inline(always)]
    pub(crate) fn p_words(&self) -> &[u64; N] {
        &self.p
    }

    /// `p` as `L = ⌈64N/52⌉`-limb 52-bit words (padded to 8) and
    /// `-p⁻¹ mod 2^52`, for the IFMA kernels (`ecc::mont_ifma`).
    #[allow(dead_code)] // unused where this file is included by path
    #[inline(always)]
    pub(crate) fn ifma_consts(&self) -> (&[u64; 8], u64) {
        (&self.p52, self.n0 & ((1u64 << 52) - 1))
    }
}

impl<const N: usize> Mont<N> {
    /// The context for `modulus`, or `None` if it is even, below 3, or
    /// wider than `N` words.
    pub(crate) fn new(modulus: &BigUint) -> Option<Self> {
        let p = limbs::<N>(modulus)?;
        if p[0] & 1 == 0 || *modulus < BigUint::from(3u32) {
            return None;
        }
        // n0 = -p⁻¹ mod 2^64 by Newton iteration.
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(p[0].wrapping_mul(inv)));
        }
        let r = BigUint::from(1u8) << (64 * N);
        let one = limbs::<N>(&(&r % modulus))?;
        let r2 = limbs::<N>(&((&r * &r) % modulus))?;
        let r3 = limbs::<N>(&((&r * &r * &r) % modulus))?;
        let mut pn0 = [0u64; 20];
        pn0[..N].copy_from_slice(&p);
        pn0[N] = inv.wrapping_neg();
        // H = (n0·p + 1)/2^64 < 2^(64N): n0·p ≡ -1 mod 2^64, so exact.
        let h: BigUint = (modulus * BigUint::from(inv.wrapping_neg()) + 1u32) >> 64usize;
        for (k, d) in h.iter_u64_digits().enumerate() {
            pn0[N + 1 + k] = d;
        }
        // n1: high word of -p⁻¹ mod 2^128 (one more Newton step in u128).
        let p128 = p[0] as u128 | ((if N > 1 { p[1] } else { 0 }) as u128) << 64;
        let mut inv128 = inv as u128;
        inv128 = inv128.wrapping_mul(2u128.wrapping_sub(p128.wrapping_mul(inv128)));
        let n128 = inv128.wrapping_neg();
        debug_assert_eq!(n128 as u64, inv.wrapping_neg());
        pn0[2 * N + 1] = (n128 >> 64) as u64;
        // p in 52-bit limbs (up to 8 = 416 bits; zero beyond).
        let mut p52 = [0u64; 8];
        for (k, w) in p52.iter_mut().enumerate() {
            let bit = 52 * k;
            if bit >= 64 * N {
                break;
            }
            let (i, o) = (bit / 64, bit % 64);
            let mut v = p[i] >> o;
            if o > 12 && i + 1 < N {
                v |= p[i + 1] << (64 - o);
            }
            *w = v & ((1u64 << 52) - 1);
        }
        Some(Mont {
            p,
            n0: inv.wrapping_neg(),
            r2,
            one,
            r3,
            pn0,
            p52,
        })
    }

    /// `a·b·R⁻¹ mod p` for `a, b < p` (CIOS), in `[0, p)`.
    #[inline(always)]
    pub(crate) fn mul(&self, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        let mut t = [0u64; N];
        let mut t_n: u64 = 0;
        for i in 0..N {
            let bi = b[i] as u128;
            let mut carry: u128 = 0;
            for j in 0..N {
                let s = t[j] as u128 + a[j] as u128 * bi + carry;
                t[j] = s as u64;
                carry = s >> 64;
            }
            let s = t_n as u128 + carry;
            t_n = s as u64;
            let t_n1 = (s >> 64) as u64;

            let m = t[0].wrapping_mul(self.n0) as u128;
            let s = t[0] as u128 + m * self.p[0] as u128;
            let mut carry = s >> 64;
            for j in 1..N {
                let s = t[j] as u128 + m * self.p[j] as u128 + carry;
                t[j - 1] = s as u64;
                carry = s >> 64;
            }
            let s = t_n as u128 + carry;
            t[N - 1] = s as u64;
            t_n = t_n1 + (s >> 64) as u64;
        }
        if t_n != 0 || geq(&t, &self.p) {
            sub_in_place(&mut t, &self.p);
        }
        t
    }

    #[inline(always)]
    pub(crate) fn add(&self, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        let mut s = [0u64; N];
        let mut carry = false;
        for i in 0..N {
            let (d, c1) = a[i].overflowing_add(b[i]);
            let (d, c2) = d.overflowing_add(carry as u64);
            s[i] = d;
            carry = c1 | c2;
        }
        if carry || geq(&s, &self.p) {
            sub_in_place(&mut s, &self.p);
        }
        s
    }

    #[inline(always)]
    pub(crate) fn sub(&self, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        let mut d = *a;
        if sub_in_place(&mut d, b) {
            let mut carry = false;
            for i in 0..N {
                let (v, c1) = d[i].overflowing_add(self.p[i]);
                let (v, c2) = v.overflowing_add(carry as u64);
                d[i] = v;
                carry = c1 | c2;
            }
        }
        d
    }

    /// Canonical integer `v < p` to Montgomery form.
    pub(crate) fn enter(&self, v: &BigUint) -> Option<[u64; N]> {
        let w = limbs::<N>(v)?;
        if !geq(&w, &self.p) {
            Some(self.mul(&w, &self.r2))
        } else {
            None
        }
    }

    pub(crate) fn one(&self) -> [u64; N] {
        self.one
    }

    /// Montgomery form back to the integer in `[0, p)`.
    pub(crate) fn leave(&self, a: &[u64; N]) -> BigUint {
        let mut unit = [0u64; N];
        unit[0] = 1;
        to_big(&self.mul(a, &unit))
    }

    /// `a^e` for a Montgomery-form `a` and an integer exponent, square and
    /// multiply from the top bit (as `FieldElement::pow` computes the same
    /// power); the result is in Montgomery form.
    pub(crate) fn pow(&self, a: &[u64; N], e: &BigUint) -> [u64; N] {
        self.pow_k::<ProdKernel>(a, e)
    }

    /// [`pow`](Self::pow) on the kernel `K`.
    pub(crate) fn pow_k<K: MulKernel>(&self, a: &[u64; N], e: &BigUint) -> [u64; N] {
        let mut acc = self.one;
        for i in (0..e.bits()).rev() {
            acc = K::sqr(self, &acc);
            if e.bit(i) {
                acc = K::mul(self, &acc, a);
            }
        }
        acc
    }
}

/// Scratch width for a double-length product: `2·N ≤ 18` words (`N ≤ 9`).
const WIDE: usize = 18;

/// `out[..a.len()+b.len()] = a·b`, schoolbook (operand-scanning), for the
/// half-size products of [`Mont::mul_wide_karatsuba`].  `out` is overwritten.
#[inline(always)]
fn mul_slices(a: &[u64], b: &[u64], out: &mut [u64]) {
    for o in out[..a.len() + b.len()].iter_mut() {
        *o = 0;
    }
    for (i, &bi) in b.iter().enumerate() {
        let mut c: u128 = 0;
        for (j, &aj) in a.iter().enumerate() {
            let s = out[i + j] as u128 + aj as u128 * bi as u128 + c;
            out[i + j] = s as u64;
            c = s >> 64;
        }
        out[i + a.len()] = c as u64;
    }
}

/// `out = |x − y|` for equal-length `x`, `y`; returns `x < y`.
#[inline(always)]
fn abs_diff(x: &[u64], y: &[u64], out: &mut [u64]) -> bool {
    let mut borrow = false;
    for i in 0..x.len() {
        let (d, b1) = x[i].overflowing_sub(y[i]);
        let (d, b2) = d.overflowing_sub(borrow as u64);
        out[i] = d;
        borrow = b1 | b2;
    }
    if borrow {
        // Two's-complement negate: out = 2^(64·len) − out.
        let mut c = true;
        for o in out[..x.len()].iter_mut() {
            let (v, c1) = (!*o).overflowing_add(c as u64);
            *o = v;
            c = c1;
        }
    }
    borrow
}

/// `acc[..] += x[..]` with carry propagated to the end of `acc`; returns the
/// carry out of `acc`.
#[inline(always)]
fn add_into(acc: &mut [u64], x: &[u64]) -> bool {
    let mut c = false;
    for i in 0..acc.len() {
        let xi = if i < x.len() { x[i] } else { 0 };
        if i >= x.len() && !c {
            break;
        }
        let (v, c1) = acc[i].overflowing_add(xi);
        let (v, c2) = v.overflowing_add(c as u64);
        acc[i] = v;
        c = c1 | c2;
    }
    c
}

/// `acc[..] −= x[..]` with borrow propagated; returns the borrow out.
#[inline(always)]
fn sub_into(acc: &mut [u64], x: &[u64]) -> bool {
    let mut b = false;
    for i in 0..acc.len() {
        let xi = if i < x.len() { x[i] } else { 0 };
        if i >= x.len() && !b {
            break;
        }
        let (v, b1) = acc[i].overflowing_sub(xi);
        let (v, b2) = v.overflowing_sub(b as u64);
        acc[i] = v;
        b = b1 | b2;
    }
    b
}

impl<const N: usize> Mont<N> {
    /// The full `2N`-word product `a·b` (schoolbook), in `t[..2N]`.
    #[inline(always)]
    pub(crate) fn mul_wide(a: &[u64; N], b: &[u64; N]) -> [u64; WIDE] {
        let mut t = [0u64; WIDE];
        for i in 0..N {
            let bi = b[i] as u128;
            let mut c: u128 = 0;
            for j in 0..N {
                let s = t[i + j] as u128 + a[j] as u128 * bi + c;
                t[i + j] = s as u64;
                c = s >> 64;
            }
            t[i + N] = c as u64;
        }
        t
    }

    /// The full `2N`-word square `a²`: each cross product `aᵢ·aⱼ` (`i < j`)
    /// once, the sum doubled by a shift, then the diagonal `aᵢ²` added —
    /// `N(N+1)/2` word products instead of the `N²` of [`mul_wide`].
    ///
    /// [`mul_wide`]: Self::mul_wide
    #[inline(always)]
    pub(crate) fn sqr_wide(a: &[u64; N]) -> [u64; WIDE] {
        let mut t = [0u64; WIDE];
        for i in 0..N {
            let ai = a[i] as u128;
            let mut c: u128 = 0;
            for j in (i + 1)..N {
                let s = t[i + j] as u128 + ai * a[j] as u128 + c;
                t[i + j] = s as u64;
                c = s >> 64;
            }
            if i + N < 2 * N {
                t[i + N] = c as u64;
            }
        }
        // Σ_{i<j} aᵢaⱼ·2^(64(i+j)) < 2^(128N−1), so the doubling cannot overflow.
        let mut top = 0u64;
        for w in t.iter_mut().take(2 * N) {
            let v = *w;
            *w = (v << 1) | top;
            top = v >> 63;
        }
        let mut c: u128 = 0;
        for i in 0..N {
            let d = a[i] as u128 * a[i] as u128;
            let s = t[2 * i] as u128 + (d as u64) as u128 + c;
            t[2 * i] = s as u64;
            let s2 = t[2 * i + 1] as u128 + (d >> 64) + (s >> 64);
            t[2 * i + 1] = s2 as u64;
            c = s2 >> 64;
        }
        t
    }

    /// The full product by one level of subtractive Karatsuba for even
    /// `N ≥ 4` (`a₀b₁ + a₁b₀ = a₀b₀ + a₁b₁ + (a₀ − a₁)(b₁ − b₀)`): three
    /// `N/2`-word products, `3N²/4` word products against `N²`.  Odd or
    /// small `N` falls back to [`mul_wide`](Self::mul_wide).
    #[inline(always)]
    pub(crate) fn mul_wide_karatsuba(a: &[u64; N], b: &[u64; N]) -> [u64; WIDE] {
        if !N.is_multiple_of(2) || N < 4 {
            return Self::mul_wide(a, b);
        }
        let h = N / 2;
        let mut t = [0u64; WIDE];
        // z0 = a0·b0 into t[0..N], z2 = a1·b1 into t[N..2N].
        let (lo, hi) = t.split_at_mut(N);
        mul_slices(&a[..h], &b[..h], lo);
        mul_slices(&a[h..], &b[h..], &mut hi[..N]);
        let mut da = [0u64; 5];
        let mut db = [0u64; 5];
        let neg_a = abs_diff(&a[..h], &a[h..], &mut da[..h]);
        let neg_b = abs_diff(&b[h..], &b[..h], &mut db[..h]);
        let mut m = [0u64; 10];
        mul_slices(&da[..h], &db[..h], &mut m[..N]);
        // mid = z0 + z2 ± m, in N+1 words (non-negative: it is a0b1 + a1b0).
        let mut mid = [0u64; 10];
        mid[..N].copy_from_slice(&t[..N]);
        let mut z2 = [0u64; 9];
        z2[..N].copy_from_slice(&t[N..2 * N]);
        add_into(&mut mid[..N + 1], &z2[..N]);
        if neg_a == neg_b {
            add_into(&mut mid[..N + 1], &m[..N]);
        } else {
            sub_into(&mut mid[..N + 1], &m[..N]);
        }
        add_into(&mut t[h..2 * N], &mid[..N + 1]);
        t
    }

    /// Montgomery reduction (SOS) of a `2N`-word `t < p·R`: `t·R⁻¹ mod p`,
    /// in `[0, p)`.
    #[inline(always)]
    pub(crate) fn redc(&self, mut t: [u64; WIDE]) -> [u64; N] {
        let mut carry_hi: u64 = 0;
        for i in 0..N {
            let m = t[i].wrapping_mul(self.n0) as u128;
            let mut c: u128 = 0;
            for j in 0..N {
                let s = t[i + j] as u128 + m * self.p[j] as u128 + c;
                t[i + j] = s as u64;
                c = s >> 64;
            }
            let s = t[i + N] as u128 + c + carry_hi as u128;
            t[i + N] = s as u64;
            carry_hi = (s >> 64) as u64;
        }
        let mut r = [0u64; N];
        r.copy_from_slice(&t[N..2 * N]);
        if carry_hi != 0 || geq(&r, &self.p) {
            sub_in_place(&mut r, &self.p);
        }
        r
    }

    /// `a²·R⁻¹ mod p` for `a < p`: [`sqr_wide`](Self::sqr_wide) then
    /// [`redc`](Self::redc).  Equal to `self.mul(a, a)` for every `a < p`.
    #[inline(always)]
    pub(crate) fn sqr(&self, a: &[u64; N]) -> [u64; N] {
        self.redc(Self::sqr_wide(a))
    }

    /// `a·b·R⁻¹ mod p` through [`mul_wide_karatsuba`](Self::mul_wide_karatsuba)
    /// and [`redc`](Self::redc).  Equal to `self.mul(a, b)`.
    #[inline(always)]
    pub(crate) fn mul_karatsuba(&self, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        self.redc(Self::mul_wide_karatsuba(a, b))
    }

    /// The inverse of a Montgomery-form `a` in Montgomery form, by the
    /// binary extended Euclidean algorithm on `N` words, in **variable
    /// time**; `None` when `a` is not a unit.  About `2·log₂p` shift/subtract
    /// steps on fixed-width words, no allocation.  Over a prime this is the
    /// Fermat inverse [`pow`](Self::pow)`(a, p − 2)`; on a composite modulus
    /// the two differ (as for `FieldElement::inv_vartime`).
    pub(crate) fn inv_bingcd(&self, a: &[u64; N]) -> Option<[u64; N]> {
        #[inline(always)]
        fn is_one<const N: usize>(x: &[u64; N]) -> bool {
            x[0] == 1 && x[1..].iter().all(|&w| w == 0)
        }
        #[inline(always)]
        fn shr1<const N: usize>(x: &mut [u64; N], top: u64) {
            for i in 0..N - 1 {
                x[i] = (x[i] >> 1) | (x[i + 1] << 63);
            }
            x[N - 1] = (x[N - 1] >> 1) | (top << 63);
        }
        // x ← x/2 mod p for x < p.
        let half = |x: &mut [u64; N]| {
            if x[0] & 1 == 0 {
                shr1(x, 0);
            } else {
                let mut c = false;
                for i in 0..N {
                    let (v, c1) = x[i].overflowing_add(self.p[i]);
                    let (v, c2) = v.overflowing_add(c as u64);
                    x[i] = v;
                    c = c1 | c2;
                }
                shr1(x, c as u64);
            }
        };
        if Self::is_zero(a) {
            return None;
        }
        let mut u = *a;
        let mut v = self.p;
        let mut x1 = [0u64; N];
        x1[0] = 1;
        let mut x2 = [0u64; N];
        while !is_one(&u) && !is_one(&v) {
            if Self::is_zero(&u) || Self::is_zero(&v) {
                return None;
            }
            while u[0] & 1 == 0 {
                shr1(&mut u, 0);
                half(&mut x1);
            }
            while v[0] & 1 == 0 {
                shr1(&mut v, 0);
                half(&mut x2);
            }
            if geq(&u, &v) {
                sub_in_place(&mut u, &v);
                x1 = self.sub(&x1, &x2);
            } else {
                sub_in_place(&mut v, &u);
                x2 = self.sub(&x2, &x1);
            }
        }
        let inv = if is_one(&u) { x1 } else { x2 };
        // inv = (aR)⁻¹; (aR)⁻¹·R³·R⁻¹ = a⁻¹·R.
        Some(self.mul(&inv, &self.r3))
    }
}

/// How a ladder multiplies and squares in [`Mont`]: every kernel returns the
/// same residues, so the choice changes speed only.
pub(crate) trait MulKernel {
    fn mul<const N: usize>(ctx: &Mont<N>, a: &[u64; N], b: &[u64; N]) -> [u64; N];
    fn sqr<const N: usize>(ctx: &Mont<N>, a: &[u64; N]) -> [u64; N];
}

/// The pre-change kernel: interleaved CIOS for products and squares alike.
pub(crate) struct CiosKernel;
/// CIOS products, dedicated squaring ([`Mont::sqr`]).
pub(crate) struct SqrKernel;
/// One-level Karatsuba products ([`Mont::mul_karatsuba`]) and dedicated squaring.
pub(crate) struct KaratsubaKernel;

impl MulKernel for CiosKernel {
    #[inline(always)]
    fn mul<const N: usize>(ctx: &Mont<N>, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        ctx.mul(a, b)
    }
    #[inline(always)]
    fn sqr<const N: usize>(ctx: &Mont<N>, a: &[u64; N]) -> [u64; N] {
        ctx.mul(a, a)
    }
}

impl MulKernel for SqrKernel {
    #[inline(always)]
    fn mul<const N: usize>(ctx: &Mont<N>, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        ctx.mul(a, b)
    }
    #[inline(always)]
    fn sqr<const N: usize>(ctx: &Mont<N>, a: &[u64; N]) -> [u64; N] {
        ctx.sqr(a)
    }
}

impl MulKernel for KaratsubaKernel {
    #[inline(always)]
    fn mul<const N: usize>(ctx: &Mont<N>, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        ctx.mul_karatsuba(a, b)
    }
    #[inline(always)]
    fn sqr<const N: usize>(ctx: &Mont<N>, a: &[u64; N]) -> [u64; N] {
        ctx.sqr(a)
    }
}

/// Width-tuned kernel from the 2026-11-25 ablation (`docs/notes/
/// mont-mul-kernels-20261125/`, local Xeon, single core), chosen on the
/// end-to-end scalar multiplication, not the isolated kernel loop: at
/// `N ≤ 3` plain CIOS (SOS and dedicated squaring each lost 1–4% inside the
/// ladder although the isolated SOS loop was 2% faster); dedicated squaring
/// from `N = 4`; the separated schoolbook + SOS product only at `N = 5`
/// (+3% end to end; it lost at `N = 4` and 7–24% per product at `N ≥ 6`).
/// `N` is a constant, so the choice compiles away.
pub(crate) struct TunedKernel;

impl MulKernel for TunedKernel {
    #[inline(always)]
    fn mul<const N: usize>(ctx: &Mont<N>, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        if N == 5 {
            ctx.redc(Mont::<N>::mul_wide(a, b))
        } else {
            ctx.mul(a, b)
        }
    }
    #[inline(always)]
    fn sqr<const N: usize>(ctx: &Mont<N>, a: &[u64; N]) -> [u64; N] {
        if N >= 4 {
            ctx.sqr(a)
        } else {
            ctx.mul(a, a)
        }
    }
}

/// Whether this CPU has ADX and BMI2 (`adcx`/`adox`/`mulx`), detected once.
#[cfg(target_arch = "x86_64")]
pub(crate) fn has_adx() -> bool {
    use std::sync::OnceLock;
    static HAS: OnceLock<bool> = OnceLock::new();
    *HAS.get_or_init(|| {
        std::is_x86_feature_detected!("adx") && std::is_x86_feature_detected!("bmi2")
    })
}

#[cfg(not(target_arch = "x86_64"))]
pub(crate) fn has_adx() -> bool {
    false
}

/// `a·b·R⁻¹ mod p` for four-word `a, b < p` by CIOS on `mulx`/`adcx`/`adox`
/// (two independent carry chains per row), in `[0, p)`.  `pn0` is
/// `[p₀, p₁, p₂, p₃, n0]`.
///
/// # Safety
/// The CPU must support ADX and BMI2 ([`has_adx`]).
#[cfg(target_arch = "x86_64")]
#[inline]
pub(crate) unsafe fn mont_mul4_adx(a: &[u64; 4], b: &[u64; 4], pn0: &[u64]) -> [u64; 4] {
    debug_assert!(pn0.len() >= 5);
    // Four unrolled CIOS rows.  Row i: t += a·b[i] with the low halves of
    // the mulx products on the adcx (CF) chain and the high halves on the
    // adox (OF) chain, then t += m·p for m = t₀·n0.  The register holding t₀
    // is then exactly zero and becomes the next row's top word, so the
    // one-word shift is a renaming (r8..r13 rotate) instead of moves.
    // rsi = a, rdi = b, rcx = [p₀, p₁, p₂, p₃, n0], rax = 0 after each xor.
    let (t0, t1, t2, t3, t4): (u64, u64, u64, u64, u64);
    core::arch::asm!(
        "xor r8d, r8d",
        "xor r9d, r9d",
        "xor r10d, r10d",
        "xor r11d, r11d",
        "xor r12d, r12d",
        "xor r13d, r13d",
        // row 0
        "mov rdx, [rdi + 0]",
        "xor eax, eax",
        "mulx r15, r14, [rsi + 0]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r11, r14",
        "adox r12, r15",
        "adcx r12, rax",
        "adox r13, rax",
        "adcx r13, rax",
        "mov rdx, r8",
        "imul rdx, [rcx + 32]",
        "xor eax, eax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r11, r14",
        "adox r12, r15",
        "adcx r12, rax",
        "adox r13, rax",
        "adcx r13, rax",
        // row 1
        "mov rdx, [rdi + 8]",
        "xor eax, eax",
        "mulx r15, r14, [rsi + 0]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r12, r14",
        "adox r13, r15",
        "adcx r13, rax",
        "adox r8, rax",
        "adcx r8, rax",
        "mov rdx, r9",
        "imul rdx, [rcx + 32]",
        "xor eax, eax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r12, r14",
        "adox r13, r15",
        "adcx r13, rax",
        "adox r8, rax",
        "adcx r8, rax",
        // row 2
        "mov rdx, [rdi + 16]",
        "xor eax, eax",
        "mulx r15, r14, [rsi + 0]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r13, r14",
        "adox r8, r15",
        "adcx r8, rax",
        "adox r9, rax",
        "adcx r9, rax",
        "mov rdx, r10",
        "imul rdx, [rcx + 32]",
        "xor eax, eax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r13, r14",
        "adox r8, r15",
        "adcx r8, rax",
        "adox r9, rax",
        "adcx r9, rax",
        // row 3
        "mov rdx, [rdi + 24]",
        "xor eax, eax",
        "mulx r15, r14, [rsi + 0]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r13, r14",
        "adox r8, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r8, r14",
        "adox r9, r15",
        "adcx r9, rax",
        "adox r10, rax",
        "adcx r10, rax",
        "mov rdx, r11",
        "imul rdx, [rcx + 32]",
        "xor eax, eax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r13, r14",
        "adox r8, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r8, r14",
        "adox r9, r15",
        "adcx r9, rax",
        "adox r10, rax",
        "adcx r10, rax",
        in("rsi") a.as_ptr(),
        in("rdi") b.as_ptr(),
        in("rcx") pn0.as_ptr(),
        out("rax") _,
        out("rdx") _,
        out("r12") t0,
        out("r13") t1,
        out("r8") t2,
        out("r9") t3,
        out("r10") t4,
        out("r11") _,
        out("r14") _,
        out("r15") _,
        options(pure, readonly, nostack),
    );
    // t₄·2^256 + t < 2p: subtract p once when t₄ = 1 or t ≥ p.
    let mut t = [t0, t1, t2, t3];
    let p = [pn0[0], pn0[1], pn0[2], pn0[3]];
    if t4 != 0 || geq(&t, &p) {
        sub_in_place(&mut t, &p);
    }
    t
}

/// `a·b·R⁻¹ mod p` for six-word `a, b < p` by CIOS on `mulx`/`adcx`/`adox`,
/// in `[0, p)`: [`mont_mul4_adx`] widened to six limbs.  `pn0` is
/// `[p₀, …, p₅, n0]`.
///
/// Eight accumulator words, the `mulx` multiplier, two product halves, a
/// zero and three pointers need fifteen registers, two more than Rust lets
/// inline asm name (`rbx` and `rbp` are reserved), so the block saves `rbx`
/// and `rbp` on the stack, uses them as accumulators and restores them
/// before it ends (no operand is addressed through either).
///
/// # Safety
/// The CPU must support ADX and BMI2 ([`has_adx`]).
#[cfg(target_arch = "x86_64")]
#[inline]
pub(crate) unsafe fn mont_mul6_adx(a: &[u64; 6], b: &[u64; 6], pn0: &[u64]) -> [u64; 6] {
    debug_assert!(pn0.len() >= 7);
    // Six rows as in mont_mul4_adx; the accumulators rotate through
    // r8..r13, rbx, rbp (t_j of row i is register (i + j) mod 8).
    // rsi = a, rdi = b, rcx = [p₀..p₅, n0], rax = 0 after each xor.
    let (t0, t1, t2, t3, t4, t5, t6): (u64, u64, u64, u64, u64, u64, u64);
    core::arch::asm!(
        "push rbx",
        "push rbp",
        "xor r8d, r8d",
        "xor r9d, r9d",
        "xor r10d, r10d",
        "xor r11d, r11d",
        "xor r12d, r12d",
        "xor r13d, r13d",
        "xor ebx, ebx",
        "xor ebp, ebp",
        // row 0
        "mov rdx, [rdi + 0]",
        "xor eax, eax",
        "mulx r15, r14, [rsi + 0]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx r13, r14",
        "adox rbx, r15",
        "adcx rbx, rax",
        "adox rbp, rax",
        "adcx rbp, rax",
        "mov rdx, r8",
        "imul rdx, [rcx + 48]",
        "xor eax, eax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx r13, r14",
        "adox rbx, r15",
        "adcx rbx, rax",
        "adox rbp, rax",
        "adcx rbp, rax",
        // row 1
        "mov rdx, [rdi + 8]",
        "xor eax, eax",
        "mulx r15, r14, [rsi + 0]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "adcx rbp, rax",
        "adox r8, rax",
        "adcx r8, rax",
        "mov rdx, r9",
        "imul rdx, [rcx + 48]",
        "xor eax, eax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "adcx rbp, rax",
        "adox r8, rax",
        "adcx r8, rax",
        // row 2
        "mov rdx, [rdi + 16]",
        "xor eax, eax",
        "mulx r15, r14, [rsi + 0]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx rbp, r14",
        "adox r8, r15",
        "adcx r8, rax",
        "adox r9, rax",
        "adcx r9, rax",
        "mov rdx, r10",
        "imul rdx, [rcx + 48]",
        "xor eax, eax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx rbp, r14",
        "adox r8, r15",
        "adcx r8, rax",
        "adox r9, rax",
        "adcx r9, rax",
        // row 3
        "mov rdx, [rdi + 24]",
        "xor eax, eax",
        "mulx r15, r14, [rsi + 0]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx r8, r14",
        "adox r9, r15",
        "adcx r9, rax",
        "adox r10, rax",
        "adcx r10, rax",
        "mov rdx, r11",
        "imul rdx, [rcx + 48]",
        "xor eax, eax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx r8, r14",
        "adox r9, r15",
        "adcx r9, rax",
        "adox r10, rax",
        "adcx r10, rax",
        // row 4
        "mov rdx, [rdi + 32]",
        "xor eax, eax",
        "mulx r15, r14, [rsi + 0]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx r9, r14",
        "adox r10, r15",
        "adcx r10, rax",
        "adox r11, rax",
        "adcx r11, rax",
        "mov rdx, r12",
        "imul rdx, [rcx + 48]",
        "xor eax, eax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx r9, r14",
        "adox r10, r15",
        "adcx r10, rax",
        "adox r11, rax",
        "adcx r11, rax",
        // row 5
        "mov rdx, [rdi + 40]",
        "xor eax, eax",
        "mulx r15, r14, [rsi + 0]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx r10, r14",
        "adox r11, r15",
        "adcx r11, rax",
        "adox r12, rax",
        "adcx r12, rax",
        "mov rdx, r13",
        "imul rdx, [rcx + 48]",
        "xor eax, eax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx r10, r14",
        "adox r11, r15",
        "adcx r11, rax",
        "adox r12, rax",
        "adcx r12, rax",
        "mov r14, rbx",
        "mov r15, rbp",
        "pop rbp",
        "pop rbx",
        in("rsi") a.as_ptr(),
        in("rdi") b.as_ptr(),
        in("rcx") pn0.as_ptr(),
        out("rax") _,
        out("rdx") _,
        out("r14") t0,
        out("r15") t1,
        out("r8") t2,
        out("r9") t3,
        out("r10") t4,
        out("r11") t5,
        out("r12") t6,
        out("r13") _,
        options(pure, readonly),
    );
    // t₆·2^384 + t < 2p: subtract p once when t₆ = 1 or t ≥ p.
    let mut t = [t0, t1, t2, t3, t4, t5];
    let p = [pn0[0], pn0[1], pn0[2], pn0[3], pn0[4], pn0[5]];
    if t6 != 0 || geq(&t, &p) {
        sub_in_place(&mut t, &p);
    }
    t
}

/// [`mont_mul4_adx`] with each row's Montgomery factor formed ahead of
/// its products: `m = (t₀ + a₀·bᵢ)·n0 = t₀·n0 + bᵢ·(a₀·n0)`, with `a₀·n0`
/// computed once into a stack slot.  Row i's `m` then depends only on the
/// t₀ the previous reduction left, so its two `imul`s overlap the end of
/// that reduction and the reduction of row i starts as soon as the products
/// are issued.  The register freed by dropping the zero register holds `m`:
/// rows end with an immediate `adc` or an add from a register known to be
/// zero (t_(N+1) before the products, t₀ after the reduction), which also
/// leaves CF = OF = 0, so no per-row `xor`.  Same result as
/// [`mont_mul4_adx`], in `[0, p)`.
///
/// # Safety
/// The CPU must support ADX and BMI2 ([`has_adx`]).
#[cfg(target_arch = "x86_64")]
#[inline]
pub(crate) unsafe fn mont_mul4_adx_il(a: &[u64; 4], b: &[u64; 4], pn0: &[u64]) -> [u64; 4] {
    debug_assert!(pn0.len() >= 5);
    // Accumulators rotate through r8..r13 (t_j of row i is register
    // (i + j) mod 6); rsi = a, rdi = b, rcx = [p₀..p_3, n0], rax = m.
    let (t0, t1, t2, t3, t4): (u64, u64, u64, u64, u64);
    core::arch::asm!(
        "xor r8d, r8d",
        "xor r9d, r9d",
        "xor r10d, r10d",
        "xor r11d, r11d",
        "xor r12d, r12d",
        "xor r13d, r13d",
        // [rsp] = a0*n0 mod 2^64, used to form each row's m ahead of its products
        "mov r14, [rsi]",
        "imul r14, [rcx + 32]",
        "push r14",
        // row 0: m = t0*n0 + b0*(a0*n0), off the carry chains
        "mov rdx, [rdi + 0]",
        "mov rax, r8",
        "imul rax, [rcx + 32]",
        "mov r14, rdx",
        "imul r14, [rsp]",
        "add rax, r14",
        "xor r13d, r13d",
        "mulx r15, r14, [rsi + 0]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r11, r14",
        "adox r12, r15",
        "adox r13, r13",
        "adc r12, 0",
        "adc r13, 0",
        // CF = OF = 0 here (t_{N+1} small); reduction t += m*p
        "mov rdx, rax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r11, r14",
        "adox r12, r15",
        "adcx r12, r8",
        "adox r13, r8",
        "adcx r13, r8",
        // row 1: m = t0*n0 + b1*(a0*n0), off the carry chains
        "mov rdx, [rdi + 8]",
        "mov rax, r9",
        "imul rax, [rcx + 32]",
        "mov r14, rdx",
        "imul r14, [rsp]",
        "add rax, r14",
        "xor r8d, r8d",
        "mulx r15, r14, [rsi + 0]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r12, r14",
        "adox r13, r15",
        "adox r8, r8",
        "adc r13, 0",
        "adc r8, 0",
        // CF = OF = 0 here (t_{N+1} small); reduction t += m*p
        "mov rdx, rax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r12, r14",
        "adox r13, r15",
        "adcx r13, r9",
        "adox r8, r9",
        "adcx r8, r9",
        // row 2: m = t0*n0 + b2*(a0*n0), off the carry chains
        "mov rdx, [rdi + 16]",
        "mov rax, r10",
        "imul rax, [rcx + 32]",
        "mov r14, rdx",
        "imul r14, [rsp]",
        "add rax, r14",
        "xor r9d, r9d",
        "mulx r15, r14, [rsi + 0]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r13, r14",
        "adox r8, r15",
        "adox r9, r9",
        "adc r8, 0",
        "adc r9, 0",
        // CF = OF = 0 here (t_{N+1} small); reduction t += m*p
        "mov rdx, rax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r13, r14",
        "adox r8, r15",
        "adcx r8, r10",
        "adox r9, r10",
        "adcx r9, r10",
        // row 3: m = t0*n0 + b3*(a0*n0), off the carry chains
        "mov rdx, [rdi + 24]",
        "mov rax, r11",
        "imul rax, [rcx + 32]",
        "mov r14, rdx",
        "imul r14, [rsp]",
        "add rax, r14",
        "xor r10d, r10d",
        "mulx r15, r14, [rsi + 0]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r13, r14",
        "adox r8, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r8, r14",
        "adox r9, r15",
        "adox r10, r10",
        "adc r9, 0",
        "adc r10, 0",
        // CF = OF = 0 here (t_{N+1} small); reduction t += m*p
        "mov rdx, rax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r13, r14",
        "adox r8, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r8, r14",
        "adox r9, r15",
        "adcx r9, r11",
        "adox r10, r11",
        "adcx r10, r11",
        "add rsp, 8",
        in("rsi") a.as_ptr(),
        in("rdi") b.as_ptr(),
        in("rcx") pn0.as_ptr(),
        out("rax") _,
        out("rdx") _,
        out("r12") t0,
        out("r13") t1,
        out("r8") t2,
        out("r9") t3,
        out("r10") t4,
        out("r11") _,
        out("r14") _,
        out("r15") _,
        options(pure, readonly),
    );
    let mut t = [t0, t1, t2, t3];
    let p = [pn0[0], pn0[1], pn0[2], pn0[3]];
    if t4 != 0 || geq(&t, &p) {
        sub_in_place(&mut t, &p);
    }
    t
}

/// [`mont_mul6_adx`] with each row's Montgomery factor formed ahead of
/// its products: `m = (t₀ + a₀·bᵢ)·n0 = t₀·n0 + bᵢ·(a₀·n0)`, with `a₀·n0`
/// computed once into a stack slot.  Row i's `m` then depends only on the
/// t₀ the previous reduction left, so its two `imul`s overlap the end of
/// that reduction and the reduction of row i starts as soon as the products
/// are issued.  The register freed by dropping the zero register holds `m`:
/// rows end with an immediate `adc` or an add from a register known to be
/// zero (t_(N+1) before the products, t₀ after the reduction), which also
/// leaves CF = OF = 0, so no per-row `xor`.  Same result as
/// [`mont_mul6_adx`], in `[0, p)`.
///
/// # Safety
/// The CPU must support ADX and BMI2 ([`has_adx`]).
#[cfg(target_arch = "x86_64")]
#[inline]
pub(crate) unsafe fn mont_mul6_adx_il(a: &[u64; 6], b: &[u64; 6], pn0: &[u64]) -> [u64; 6] {
    debug_assert!(pn0.len() >= 7);
    // Accumulators rotate through r8..r13, rbx, rbp (t_j of row i is register
    // (i + j) mod 8); rsi = a, rdi = b, rcx = [p₀..p_5, n0], rax = m.
    let (t0, t1, t2, t3, t4, t5, t6): (u64, u64, u64, u64, u64, u64, u64);
    core::arch::asm!(
        "push rbx",
        "push rbp",
        "xor r8d, r8d",
        "xor r9d, r9d",
        "xor r10d, r10d",
        "xor r11d, r11d",
        "xor r12d, r12d",
        "xor r13d, r13d",
        "xor ebx, ebx",
        "xor ebp, ebp",
        // [rsp] = a0*n0 mod 2^64, used to form each row's m ahead of its products
        "mov r14, [rsi]",
        "imul r14, [rcx + 48]",
        "push r14",
        // row 0: m = t0*n0 + b0*(a0*n0), off the carry chains
        "mov rdx, [rdi + 0]",
        "mov rax, r8",
        "imul rax, [rcx + 48]",
        "mov r14, rdx",
        "imul r14, [rsp]",
        "add rax, r14",
        "xor ebp, ebp",
        "mulx r15, r14, [rsi + 0]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx r13, r14",
        "adox rbx, r15",
        "adox rbp, rbp",
        "adc rbx, 0",
        "adc rbp, 0",
        // CF = OF = 0 here (t_{N+1} small); reduction t += m*p
        "mov rdx, rax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx r13, r14",
        "adox rbx, r15",
        "adcx rbx, r8",
        "adox rbp, r8",
        "adcx rbp, r8",
        // row 1: m = t0*n0 + b1*(a0*n0), off the carry chains
        "mov rdx, [rdi + 8]",
        "mov rax, r9",
        "imul rax, [rcx + 48]",
        "mov r14, rdx",
        "imul r14, [rsp]",
        "add rax, r14",
        "xor r8d, r8d",
        "mulx r15, r14, [rsi + 0]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "adox r8, r8",
        "adc rbp, 0",
        "adc r8, 0",
        // CF = OF = 0 here (t_{N+1} small); reduction t += m*p
        "mov rdx, rax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "adcx rbp, r9",
        "adox r8, r9",
        "adcx r8, r9",
        // row 2: m = t0*n0 + b2*(a0*n0), off the carry chains
        "mov rdx, [rdi + 16]",
        "mov rax, r10",
        "imul rax, [rcx + 48]",
        "mov r14, rdx",
        "imul r14, [rsp]",
        "add rax, r14",
        "xor r9d, r9d",
        "mulx r15, r14, [rsi + 0]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx rbp, r14",
        "adox r8, r15",
        "adox r9, r9",
        "adc r8, 0",
        "adc r9, 0",
        // CF = OF = 0 here (t_{N+1} small); reduction t += m*p
        "mov rdx, rax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx rbp, r14",
        "adox r8, r15",
        "adcx r8, r10",
        "adox r9, r10",
        "adcx r9, r10",
        // row 3: m = t0*n0 + b3*(a0*n0), off the carry chains
        "mov rdx, [rdi + 24]",
        "mov rax, r11",
        "imul rax, [rcx + 48]",
        "mov r14, rdx",
        "imul r14, [rsp]",
        "add rax, r14",
        "xor r10d, r10d",
        "mulx r15, r14, [rsi + 0]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx r8, r14",
        "adox r9, r15",
        "adox r10, r10",
        "adc r9, 0",
        "adc r10, 0",
        // CF = OF = 0 here (t_{N+1} small); reduction t += m*p
        "mov rdx, rax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx r8, r14",
        "adox r9, r15",
        "adcx r9, r11",
        "adox r10, r11",
        "adcx r10, r11",
        // row 4: m = t0*n0 + b4*(a0*n0), off the carry chains
        "mov rdx, [rdi + 32]",
        "mov rax, r12",
        "imul rax, [rcx + 48]",
        "mov r14, rdx",
        "imul r14, [rsp]",
        "add rax, r14",
        "xor r11d, r11d",
        "mulx r15, r14, [rsi + 0]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx r9, r14",
        "adox r10, r15",
        "adox r11, r11",
        "adc r10, 0",
        "adc r11, 0",
        // CF = OF = 0 here (t_{N+1} small); reduction t += m*p
        "mov rdx, rax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx r9, r14",
        "adox r10, r15",
        "adcx r10, r12",
        "adox r11, r12",
        "adcx r11, r12",
        // row 5: m = t0*n0 + b5*(a0*n0), off the carry chains
        "mov rdx, [rdi + 40]",
        "mov rax, r13",
        "imul rax, [rcx + 48]",
        "mov r14, rdx",
        "imul r14, [rsp]",
        "add rax, r14",
        "xor r12d, r12d",
        "mulx r15, r14, [rsi + 0]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx r10, r14",
        "adox r11, r15",
        "adox r12, r12",
        "adc r11, 0",
        "adc r12, 0",
        // CF = OF = 0 here (t_{N+1} small); reduction t += m*p
        "mov rdx, rax",
        "mulx r15, r14, [rcx + 0]",
        "adcx r13, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx r10, r14",
        "adox r11, r15",
        "adcx r11, r13",
        "adox r12, r13",
        "adcx r12, r13",
        "add rsp, 8",
        "mov r14, rbx",
        "mov r15, rbp",
        "pop rbp",
        "pop rbx",
        in("rsi") a.as_ptr(),
        in("rdi") b.as_ptr(),
        in("rcx") pn0.as_ptr(),
        out("rax") _,
        out("rdx") _,
        out("r14") t0,
        out("r15") t1,
        out("r8") t2,
        out("r9") t3,
        out("r10") t4,
        out("r11") t5,
        out("r12") t6,
        out("r13") _,
        options(pure, readonly),
    );
    let mut t = [t0, t1, t2, t3, t4, t5];
    let p = [pn0[0], pn0[1], pn0[2], pn0[3], pn0[4], pn0[5]];
    if t6 != 0 || geq(&t, &p) {
        sub_in_place(&mut t, &p);
    }
    t
}

/// `a·b·R⁻¹ mod p` for 4-word `a, b < p` with quotient pipelining: rows
/// `0..3` reduce modulo `M̃ = n0·p` (`n0 = -p⁻¹ mod 2^64`, so
/// `M̃ ≡ -1 mod 2^64` and `M̃ ≡ 0 mod p`), whose Montgomery factor is just
/// `m = t₀`: `t ← (t − m)/2^64 + m·H` with `H = (M̃ + 1)/2^64` (4 words), the
/// low word cancelling exactly.  The row-to-row recurrence loses its
/// `m = t₀·n0` multiplication (it becomes `mulx m·H₀` and adds).  The last
/// row reduces with the standard quotient modulo `p`, which bounds the
/// result by `3p + p·2^-63`; up to three subtractions bring it into
/// `[0, p)`.  `pn0` is `[p₀..p_3, n0, H₀..H_3]`.
///
/// # Safety
/// The CPU must support ADX and BMI2 ([`has_adx`]).
#[cfg(target_arch = "x86_64")]
#[inline]
pub(crate) unsafe fn mont_mul4_adx_qp(a: &[u64; 4], b: &[u64; 4], pn0: &[u64]) -> [u64; 4] {
    debug_assert!(pn0.len() >= 9);
    // 7 accumulators rotate through r8, r9, r10, r11, r12, r13, rax (t_j of row i is
    // register (i + j) mod 7); rsi = a, rdi = b, rcx = pn0.
    let (t0, t1, t2, t3, t4, t5): (u64, u64, u64, u64, u64, u64);
    core::arch::asm!(
        "xor r8d, r8d",
        "xor r9d, r9d",
        "xor r10d, r10d",
        "xor r11d, r11d",
        "xor r12d, r12d",
        "xor r13d, r13d",
        // row 0: t_(N+2) = rax (the register that held the previous row's m) is zeroed; this also clears CF/OF
        "xor eax, eax",
        "mov rdx, [rdi + 0]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r11, r14",
        "adox r12, r15",
        "adox r13, rax",
        "adcx r12, rax",
        "adcx r13, rax",
        // pipelined quotient: m = t0 (M~ = n0*p = -1 mod 2^64); t <- (t - m)/2^64 + m*H, the low word cancels
        "mov rdx, r8",
        "mulx r15, r14, [rcx + 40]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rcx + 48]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 56]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 64]",
        "adcx r12, r14",
        "adox r13, r15",
        "adox rax, rax",
        "adc r13, 0",
        "adc rax, 0",
        // row 1: t_(N+2) = r8 (the register that held the previous row's m) is zeroed; this also clears CF/OF
        "xor r8d, r8d",
        "mov rdx, [rdi + 8]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r12, r14",
        "adox r13, r15",
        "adox rax, r8",
        "adcx r13, r8",
        "adcx rax, r8",
        // pipelined quotient: m = t0 (M~ = n0*p = -1 mod 2^64); t <- (t - m)/2^64 + m*H, the low word cancels
        "mov rdx, r9",
        "mulx r15, r14, [rcx + 40]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 48]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 56]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 64]",
        "adcx r13, r14",
        "adox rax, r15",
        "adox r8, r8",
        "adc rax, 0",
        "adc r8, 0",
        // row 2: t_(N+2) = r9 (the register that held the previous row's m) is zeroed; this also clears CF/OF
        "xor r9d, r9d",
        "mov rdx, [rdi + 16]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r13, r14",
        "adox rax, r15",
        "adox r8, r9",
        "adcx rax, r9",
        "adcx r8, r9",
        // pipelined quotient: m = t0 (M~ = n0*p = -1 mod 2^64); t <- (t - m)/2^64 + m*H, the low word cancels
        "mov rdx, r10",
        "mulx r15, r14, [rcx + 40]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 48]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 56]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rcx + 64]",
        "adcx rax, r14",
        "adox r8, r15",
        "adox r9, r9",
        "adc r8, 0",
        "adc r9, 0",
        // row 3: t_(N+2) = r10 (the register that held the previous row's m) is zeroed; this also clears CF/OF
        "xor r10d, r10d",
        "mov rdx, [rdi + 24]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx rax, r14",
        "adox r8, r15",
        "adox r9, r10",
        "adcx r8, r10",
        "adcx r9, r10",
        // last row: standard quotient q = t0*n0 with modulus p, so the result stays below 3p + p/2^63
        "mov rdx, r11",
        "imul rdx, [rcx + 32]",
        "xor r10d, r10d",
        "mulx r15, r14, [rcx + 0]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx rax, r14",
        "adox r8, r15",
        "adox r9, r10",
        "adcx r8, r10",
        "adcx r9, r10",
        in("rsi") a.as_ptr(),
        in("rdi") b.as_ptr(),
        in("rcx") pn0.as_ptr(),
        out("rax") t2,
        out("rdx") _,
        out("r8") t3,
        out("r9") t4,
        out("r10") t5,
        out("r11") _,
        out("r12") t0,
        out("r13") t1,
        out("r14") _,
        out("r15") _,
        options(pure, readonly, nostack),
    );
    let mut t = [t0, t1, t2, t3];
    let mut hi = (t4, t5);
    let p: &[u64; 4] = pn0[..4].try_into().unwrap();
    while hi != (0, 0) || geq(&t, p) {
        let br = sub_in_place(&mut t, p);
        let (h0, c) = hi.0.overflowing_sub(br as u64);
        hi = (h0, hi.1 - c as u64);
    }
    t
}

/// `a·b·R⁻¹ mod p` for 6-word `a, b < p` with quotient pipelining: rows
/// `0..5` reduce modulo `M̃ = n0·p` (`n0 = -p⁻¹ mod 2^64`, so
/// `M̃ ≡ -1 mod 2^64` and `M̃ ≡ 0 mod p`), whose Montgomery factor is just
/// `m = t₀`: `t ← (t − m)/2^64 + m·H` with `H = (M̃ + 1)/2^64` (6 words), the
/// low word cancelling exactly.  The row-to-row recurrence loses its
/// `m = t₀·n0` multiplication (it becomes `mulx m·H₀` and adds).  The last
/// row reduces with the standard quotient modulo `p`, which bounds the
/// result by `3p + p·2^-63`; up to three subtractions bring it into
/// `[0, p)`.  `pn0` is `[p₀..p_5, n0, H₀..H_5]`.
///
/// # Safety
/// The CPU must support ADX and BMI2 ([`has_adx`]).
#[cfg(target_arch = "x86_64")]
#[inline]
pub(crate) unsafe fn mont_mul6_adx_qp(a: &[u64; 6], b: &[u64; 6], pn0: &[u64]) -> [u64; 6] {
    debug_assert!(pn0.len() >= 13);
    // 9 accumulators rotate through r8, r9, r10, r11, r12, r13, rax, rbx, rbp (t_j of row i is
    // register (i + j) mod 9); rsi = a, rdi = b, rcx = pn0.
    let (t0, t1, t2, t3, t4, t5, t6, t7): (u64, u64, u64, u64, u64, u64, u64, u64);
    core::arch::asm!(
        "push rbx",
        "push rbp",
        "xor r8d, r8d",
        "xor r9d, r9d",
        "xor r10d, r10d",
        "xor r11d, r11d",
        "xor r12d, r12d",
        "xor r13d, r13d",
        "xor eax, eax",
        "xor ebx, ebx",
        // row 0: t_(N+2) = rbp (the register that held the previous row's m) is zeroed; this also clears CF/OF
        "xor ebp, ebp",
        "mov rdx, [rdi + 0]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx r13, r14",
        "adox rax, r15",
        "adox rbx, rbp",
        "adcx rax, rbp",
        "adcx rbx, rbp",
        // pipelined quotient: m = t0 (M~ = n0*p = -1 mod 2^64); t <- (t - m)/2^64 + m*H, the low word cancels
        "mov rdx, r8",
        "mulx r15, r14, [rcx + 56]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rcx + 64]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 72]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 80]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 88]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rcx + 96]",
        "adcx rax, r14",
        "adox rbx, r15",
        "adox rbp, rbp",
        "adc rbx, 0",
        "adc rbp, 0",
        // row 1: t_(N+2) = r8 (the register that held the previous row's m) is zeroed; this also clears CF/OF
        "xor r8d, r8d",
        "mov rdx, [rdi + 8]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx rax, r14",
        "adox rbx, r15",
        "adox rbp, r8",
        "adcx rbx, r8",
        "adcx rbp, r8",
        // pipelined quotient: m = t0 (M~ = n0*p = -1 mod 2^64); t <- (t - m)/2^64 + m*H, the low word cancels
        "mov rdx, r9",
        "mulx r15, r14, [rcx + 56]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 64]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 72]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 80]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rcx + 88]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 96]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "adox r8, r8",
        "adc rbp, 0",
        "adc r8, 0",
        // row 2: t_(N+2) = r9 (the register that held the previous row's m) is zeroed; this also clears CF/OF
        "xor r9d, r9d",
        "mov rdx, [rdi + 16]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "adox r8, r9",
        "adcx rbp, r9",
        "adcx r8, r9",
        // pipelined quotient: m = t0 (M~ = n0*p = -1 mod 2^64); t <- (t - m)/2^64 + m*H, the low word cancels
        "mov rdx, r10",
        "mulx r15, r14, [rcx + 56]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 64]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 72]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rcx + 80]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 88]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rcx + 96]",
        "adcx rbp, r14",
        "adox r8, r15",
        "adox r9, r9",
        "adc r8, 0",
        "adc r9, 0",
        // row 3: t_(N+2) = r10 (the register that held the previous row's m) is zeroed; this also clears CF/OF
        "xor r10d, r10d",
        "mov rdx, [rdi + 24]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx rbp, r14",
        "adox r8, r15",
        "adox r9, r10",
        "adcx r8, r10",
        "adcx r9, r10",
        // pipelined quotient: m = t0 (M~ = n0*p = -1 mod 2^64); t <- (t - m)/2^64 + m*H, the low word cancels
        "mov rdx, r11",
        "mulx r15, r14, [rcx + 56]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 64]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rcx + 72]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 80]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rcx + 88]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rcx + 96]",
        "adcx r8, r14",
        "adox r9, r15",
        "adox r10, r10",
        "adc r9, 0",
        "adc r10, 0",
        // row 4: t_(N+2) = r11 (the register that held the previous row's m) is zeroed; this also clears CF/OF
        "xor r11d, r11d",
        "mov rdx, [rdi + 32]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx r8, r14",
        "adox r9, r15",
        "adox r10, r11",
        "adcx r9, r11",
        "adcx r10, r11",
        // pipelined quotient: m = t0 (M~ = n0*p = -1 mod 2^64); t <- (t - m)/2^64 + m*H, the low word cancels
        "mov rdx, r12",
        "mulx r15, r14, [rcx + 56]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rcx + 64]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 72]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rcx + 80]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rcx + 88]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rcx + 96]",
        "adcx r9, r14",
        "adox r10, r15",
        "adox r11, r11",
        "adc r10, 0",
        "adc r11, 0",
        // row 5: t_(N+2) = r12 (the register that held the previous row's m) is zeroed; this also clears CF/OF
        "xor r12d, r12d",
        "mov rdx, [rdi + 40]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx r9, r14",
        "adox r10, r15",
        "adox r11, r12",
        "adcx r10, r12",
        "adcx r11, r12",
        // last row: standard quotient q = t0*n0 with modulus p, so the result stays below 3p + p/2^63
        "mov rdx, r13",
        "imul rdx, [rcx + 48]",
        "xor r12d, r12d",
        "mulx r15, r14, [rcx + 0]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx r9, r14",
        "adox r10, r15",
        "adox r11, r12",
        "adcx r10, r12",
        "adcx r11, r12",
        "mov r14, rbx",
        "mov r15, rbp",
        "pop rbp",
        "pop rbx",
        in("rsi") a.as_ptr(),
        in("rdi") b.as_ptr(),
        in("rcx") pn0.as_ptr(),
        out("rax") t0,
        out("rdx") _,
        out("r8") t3,
        out("r9") t4,
        out("r10") t5,
        out("r11") t6,
        out("r12") t7,
        out("r13") _,
        out("r14") t1,
        out("r15") t2,
        options(pure, readonly),
    );
    let mut t = [t0, t1, t2, t3, t4, t5];
    let mut hi = (t6, t7);
    let p: &[u64; 6] = pn0[..6].try_into().unwrap();
    while hi != (0, 0) || geq(&t, p) {
        let br = sub_in_place(&mut t, p);
        let (h0, c) = hi.0.overflowing_sub(br as u64);
        hi = (h0, hi.1 - c as u64);
    }
    t
}

/// `a·b·R⁻¹ mod p` for 4-word `a, b < p` with two-word Montgomery reduction:
/// 2 double rows, each adding `a·(b_2k + b_(2k+1)·2^64)` and then `m·p` for
/// the two-word factor `m = t mod 2^128 · (-p⁻¹ mod 2^128) mod 2^128`
/// (`m₀ = lo(t₀n₀)`, `m₁ = hi(t₀n₀) + lo(t₀n₁) + lo(t₁n₀)`), then shifting by
/// two words.  Half as many factor computations and shifts as one-word
/// CIOS; `t < 2p` at the end, so one conditional subtraction.  `pn0` is
/// `[p₀..p_3, n₀, H₀..H_3, n₁]` (`n₀ + n₁·2^64 = -p⁻¹ mod 2^128`).
///
/// # Safety
/// The CPU must support ADX and BMI2 ([`has_adx`]).
#[cfg(target_arch = "x86_64")]
#[inline]
pub(crate) unsafe fn mont_mul4_adx_tw(a: &[u64; 4], b: &[u64; 4], pn0: &[u64]) -> [u64; 4] {
    debug_assert!(pn0.len() >= 10);
    // 7 accumulators rotate through r8, r9, r10, r11, r12, r13, rax (t_j of double row k is
    // register (2k + j) mod 7); rsi = a, rdi = b, rcx = pn0, [rsp] = m₁.
    let (t0, t1, t2, t3, t4): (u64, u64, u64, u64, u64);
    core::arch::asm!(
        "sub rsp, 8",
        "xor r8d, r8d",
        "xor r9d, r9d",
        "xor r10d, r10d",
        "xor r11d, r11d",
        "xor r12d, r12d",
        "xor r13d, r13d",
        "xor eax, eax",
        // double row 0: t += a*b0 (t_(N+1), t_(N+2) are zero here)
        "mov rdx, [rdi + 0]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r11, r14",
        "adox r12, r15",
        "adox r13, rax",
        "adcx r12, rax",
        "adcx r13, rax",
        // t += a*b1*2^64
        "mov rdx, [rdi + 8]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r12, r14",
        "adox r13, r15",
        "adox rax, rax",
        "adc r13, 0",
        "adc rax, 0",
        // m = (t0 + t1*2^64)*(n0 + n1*2^64) mod 2^128: m0 = lo(t0*n0), m1 = hi(t0*n0) + lo(t0*n1) + lo(t1*n0)
        "mov rdx, r8",
        "mulx r15, r14, [rcx + 32]",
        "imul rdx, [rcx + 72]",
        "add r15, rdx",
        "mov rdx, r9",
        "imul rdx, [rcx + 32]",
        "add r15, rdx",
        "mov [rsp], r15",
        "mov rdx, r14",
        "test r14, r14",
        // t += m0*p: t0 becomes zero
        "mulx r15, r14, [rcx + 0]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r11, r14",
        "adox r12, r15",
        "adox r13, r8",
        "adox rax, r8",
        "adcx r12, r8",
        "adcx r13, r8",
        "adcx rax, r8",
        // t += m1*p*2^64: t1 becomes zero
        "mov rdx, [rsp]",
        "mulx r15, r14, [rcx + 0]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r12, r14",
        "adox r13, r15",
        "adox rax, r9",
        "adcx r13, r9",
        "adcx rax, r9",
        // double row 1: t += a*b2 (t_(N+1), t_(N+2) are zero here)
        "mov rdx, [rdi + 16]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r13, r14",
        "adox rax, r15",
        "adox r8, r9",
        "adcx rax, r9",
        "adcx r8, r9",
        // t += a*b3*2^64
        "mov rdx, [rdi + 24]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx rax, r14",
        "adox r8, r15",
        "adox r9, r9",
        "adc r8, 0",
        "adc r9, 0",
        // m = (t0 + t1*2^64)*(n0 + n1*2^64) mod 2^128: m0 = lo(t0*n0), m1 = hi(t0*n0) + lo(t0*n1) + lo(t1*n0)
        "mov rdx, r10",
        "mulx r15, r14, [rcx + 32]",
        "imul rdx, [rcx + 72]",
        "add r15, rdx",
        "mov rdx, r11",
        "imul rdx, [rcx + 32]",
        "add r15, rdx",
        "mov [rsp], r15",
        "mov rdx, r14",
        "test r14, r14",
        // t += m0*p: t0 becomes zero
        "mulx r15, r14, [rcx + 0]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r13, r14",
        "adox rax, r15",
        "adox r8, r10",
        "adox r9, r10",
        "adcx rax, r10",
        "adcx r8, r10",
        "adcx r9, r10",
        // t += m1*p*2^64: t1 becomes zero
        "mov rdx, [rsp]",
        "mulx r15, r14, [rcx + 0]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx rax, r14",
        "adox r8, r15",
        "adox r9, r11",
        "adcx r8, r11",
        "adcx r9, r11",
        "add rsp, 8",
        in("rsi") a.as_ptr(),
        in("rdi") b.as_ptr(),
        in("rcx") pn0.as_ptr(),
        out("rax") t2,
        out("rdx") _,
        out("r8") t3,
        out("r9") t4,
        out("r10") _,
        out("r11") _,
        out("r12") t0,
        out("r13") t1,
        out("r14") _,
        out("r15") _,
        options(pure, readonly),
    );
    let mut t = [t0, t1, t2, t3];
    let p: &[u64; 4] = pn0[..4].try_into().unwrap();
    if t4 != 0 || geq(&t, p) {
        sub_in_place(&mut t, p);
    }
    t
}

/// `a·b·R⁻¹ mod p` for 6-word `a, b < p` with two-word Montgomery reduction:
/// 3 double rows, each adding `a·(b_2k + b_(2k+1)·2^64)` and then `m·p` for
/// the two-word factor `m = t mod 2^128 · (-p⁻¹ mod 2^128) mod 2^128`
/// (`m₀ = lo(t₀n₀)`, `m₁ = hi(t₀n₀) + lo(t₀n₁) + lo(t₁n₀)`), then shifting by
/// two words.  Half as many factor computations and shifts as one-word
/// CIOS; `t < 2p` at the end, so one conditional subtraction.  `pn0` is
/// `[p₀..p_5, n₀, H₀..H_5, n₁]` (`n₀ + n₁·2^64 = -p⁻¹ mod 2^128`).
///
/// # Safety
/// The CPU must support ADX and BMI2 ([`has_adx`]).
#[cfg(target_arch = "x86_64")]
#[inline]
pub(crate) unsafe fn mont_mul6_adx_tw(a: &[u64; 6], b: &[u64; 6], pn0: &[u64]) -> [u64; 6] {
    debug_assert!(pn0.len() >= 14);
    // 9 accumulators rotate through r8, r9, r10, r11, r12, r13, rax, rbx, rbp (t_j of double row k is
    // register (2k + j) mod 9); rsi = a, rdi = b, rcx = pn0, [rsp] = m₁.
    let (t0, t1, t2, t3, t4, t5, t6): (u64, u64, u64, u64, u64, u64, u64);
    core::arch::asm!(
        "push rbx",
        "push rbp",
        "sub rsp, 8",
        "xor r8d, r8d",
        "xor r9d, r9d",
        "xor r10d, r10d",
        "xor r11d, r11d",
        "xor r12d, r12d",
        "xor r13d, r13d",
        "xor eax, eax",
        "xor ebx, ebx",
        "xor ebp, ebp",
        // double row 0: t += a*b0 (t_(N+1), t_(N+2) are zero here)
        "mov rdx, [rdi + 0]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx r13, r14",
        "adox rax, r15",
        "adox rbx, rbp",
        "adcx rax, rbp",
        "adcx rbx, rbp",
        // t += a*b1*2^64
        "mov rdx, [rdi + 8]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx rax, r14",
        "adox rbx, r15",
        "adox rbp, rbp",
        "adc rbx, 0",
        "adc rbp, 0",
        // m = (t0 + t1*2^64)*(n0 + n1*2^64) mod 2^128: m0 = lo(t0*n0), m1 = hi(t0*n0) + lo(t0*n1) + lo(t1*n0)
        "mov rdx, r8",
        "mulx r15, r14, [rcx + 48]",
        "imul rdx, [rcx + 104]",
        "add r15, rdx",
        "mov rdx, r9",
        "imul rdx, [rcx + 48]",
        "add r15, rdx",
        "mov [rsp], r15",
        "mov rdx, r14",
        "test r14, r14",
        // t += m0*p: t0 becomes zero
        "mulx r15, r14, [rcx + 0]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx r13, r14",
        "adox rax, r15",
        "adox rbx, r8",
        "adox rbp, r8",
        "adcx rax, r8",
        "adcx rbx, r8",
        "adcx rbp, r8",
        // t += m1*p*2^64: t1 becomes zero
        "mov rdx, [rsp]",
        "mulx r15, r14, [rcx + 0]",
        "adcx r9, r14",
        "adox r10, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx rax, r14",
        "adox rbx, r15",
        "adox rbp, r9",
        "adcx rbx, r9",
        "adcx rbp, r9",
        // double row 1: t += a*b2 (t_(N+1), t_(N+2) are zero here)
        "mov rdx, [rdi + 16]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "adox r8, r9",
        "adcx rbp, r9",
        "adcx r8, r9",
        // t += a*b3*2^64
        "mov rdx, [rdi + 24]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx rbp, r14",
        "adox r8, r15",
        "adox r9, r9",
        "adc r8, 0",
        "adc r9, 0",
        // m = (t0 + t1*2^64)*(n0 + n1*2^64) mod 2^128: m0 = lo(t0*n0), m1 = hi(t0*n0) + lo(t0*n1) + lo(t1*n0)
        "mov rdx, r10",
        "mulx r15, r14, [rcx + 48]",
        "imul rdx, [rcx + 104]",
        "add r15, rdx",
        "mov rdx, r11",
        "imul rdx, [rcx + 48]",
        "add r15, rdx",
        "mov [rsp], r15",
        "mov rdx, r14",
        "test r14, r14",
        // t += m0*p: t0 becomes zero
        "mulx r15, r14, [rcx + 0]",
        "adcx r10, r14",
        "adox r11, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "adox r8, r10",
        "adox r9, r10",
        "adcx rbp, r10",
        "adcx r8, r10",
        "adcx r9, r10",
        // t += m1*p*2^64: t1 becomes zero
        "mov rdx, [rsp]",
        "mulx r15, r14, [rcx + 0]",
        "adcx r11, r14",
        "adox r12, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx rbp, r14",
        "adox r8, r15",
        "adox r9, r11",
        "adcx r8, r11",
        "adcx r9, r11",
        // double row 2: t += a*b4 (t_(N+1), t_(N+2) are zero here)
        "mov rdx, [rdi + 32]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx r8, r14",
        "adox r9, r15",
        "adox r10, r11",
        "adcx r9, r11",
        "adcx r10, r11",
        // t += a*b5*2^64
        "mov rdx, [rdi + 40]",
        "mulx r15, r14, [rsi + 0]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rsi + 8]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rsi + 16]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rsi + 24]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rsi + 32]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rsi + 40]",
        "adcx r9, r14",
        "adox r10, r15",
        "adox r11, r11",
        "adc r10, 0",
        "adc r11, 0",
        // m = (t0 + t1*2^64)*(n0 + n1*2^64) mod 2^128: m0 = lo(t0*n0), m1 = hi(t0*n0) + lo(t0*n1) + lo(t1*n0)
        "mov rdx, r12",
        "mulx r15, r14, [rcx + 48]",
        "imul rdx, [rcx + 104]",
        "add r15, rdx",
        "mov rdx, r13",
        "imul rdx, [rcx + 48]",
        "add r15, rdx",
        "mov [rsp], r15",
        "mov rdx, r14",
        "test r14, r14",
        // t += m0*p: t0 becomes zero
        "mulx r15, r14, [rcx + 0]",
        "adcx r12, r14",
        "adox r13, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx r8, r14",
        "adox r9, r15",
        "adox r10, r12",
        "adox r11, r12",
        "adcx r9, r12",
        "adcx r10, r12",
        "adcx r11, r12",
        // t += m1*p*2^64: t1 becomes zero
        "mov rdx, [rsp]",
        "mulx r15, r14, [rcx + 0]",
        "adcx r13, r14",
        "adox rax, r15",
        "mulx r15, r14, [rcx + 8]",
        "adcx rax, r14",
        "adox rbx, r15",
        "mulx r15, r14, [rcx + 16]",
        "adcx rbx, r14",
        "adox rbp, r15",
        "mulx r15, r14, [rcx + 24]",
        "adcx rbp, r14",
        "adox r8, r15",
        "mulx r15, r14, [rcx + 32]",
        "adcx r8, r14",
        "adox r9, r15",
        "mulx r15, r14, [rcx + 40]",
        "adcx r9, r14",
        "adox r10, r15",
        "adox r11, r13",
        "adcx r10, r13",
        "adcx r11, r13",
        "add rsp, 8",
        "mov r14, rbx",
        "mov r15, rbp",
        "pop rbp",
        "pop rbx",
        in("rsi") a.as_ptr(),
        in("rdi") b.as_ptr(),
        in("rcx") pn0.as_ptr(),
        out("rax") t0,
        out("rdx") _,
        out("r8") t3,
        out("r9") t4,
        out("r10") t5,
        out("r11") t6,
        out("r12") _,
        out("r13") _,
        out("r14") t1,
        out("r15") t2,
        options(pure, readonly),
    );
    let mut t = [t0, t1, t2, t3, t4, t5];
    let p: &[u64; 6] = pn0[..6].try_into().unwrap();
    if t6 != 0 || geq(&t, p) {
        sub_in_place(&mut t, p);
    }
    t
}

impl<const N: usize> Mont<N> {
    /// CIOS on the `mulx` / `addcarry` intrinsics for any `N`, compiled for
    /// ADX+BMI2 (the compiler chooses the instructions; it usually emits
    /// `mulx` and a single `adc` chain).  Equal to [`mul`](Self::mul).
    ///
    /// # Safety
    /// The CPU must support ADX and BMI2 ([`has_adx`]).
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "adx,bmi2")]
    pub(crate) unsafe fn mul_mulx(&self, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        use core::arch::x86_64::{_addcarry_u64, _mulx_u64};
        let mut t = [0u64; N];
        let mut t_n: u64 = 0;
        for i in 0..N {
            let bi = b[i];
            let mut carry_hi = 0u64;
            let mut c = 0u8;
            for j in 0..N {
                let mut hi = 0u64;
                let lo = _mulx_u64(a[j], bi, &mut hi);
                // t[j] + lo + carry_hi (+ propagated)
                let mut s = 0u64;
                let c1 = _addcarry_u64(0, t[j], lo, &mut s);
                let mut s2 = 0u64;
                let c2 = _addcarry_u64(c, s, carry_hi, &mut s2);
                t[j] = s2;
                c = c2;
                carry_hi = hi.wrapping_add(c1 as u64);
            }
            let mut s = 0u64;
            let c3 = _addcarry_u64(c, t_n, carry_hi, &mut s);
            t_n = s;
            let t_n1 = c3 as u64;

            let m = t[0].wrapping_mul(self.n0);
            let mut hi = 0u64;
            let lo = _mulx_u64(m, self.p[0], &mut hi);
            let mut s = 0u64;
            let c1 = _addcarry_u64(0, t[0], lo, &mut s);
            let mut carry_hi = hi.wrapping_add(c1 as u64);
            let mut c = 0u8;
            for j in 1..N {
                let mut hi = 0u64;
                let lo = _mulx_u64(m, self.p[j], &mut hi);
                let mut s = 0u64;
                let c1 = _addcarry_u64(0, t[j], lo, &mut s);
                let mut s2 = 0u64;
                let c2 = _addcarry_u64(c, s, carry_hi, &mut s2);
                t[j - 1] = s2;
                c = c2;
                carry_hi = hi.wrapping_add(c1 as u64);
            }
            let mut s = 0u64;
            let c3 = _addcarry_u64(c, t_n, carry_hi, &mut s);
            t[N - 1] = s;
            t_n = t_n1 + c3 as u64;
        }
        if t_n != 0 || geq(&t, &self.p) {
            sub_in_place(&mut t, &self.p);
        }
        t
    }

    /// [`mont_mul4_adx`] when `N = 4`, without the CPU check: the caller
    /// has established [`has_adx`] once (the kernels below are only
    /// dispatched after it).  Other `N`: `None`.
    ///
    /// # Safety
    /// The CPU must support ADX and BMI2.
    #[inline(always)]
    pub(crate) unsafe fn mul_adx4_unchecked(&self, a: &[u64; N], b: &[u64; N]) -> Option<[u64; N]> {
        #[cfg(target_arch = "x86_64")]
        if N == 4 {
            let a4 = &*(a as *const [u64; N] as *const [u64; 4]);
            let b4 = &*(b as *const [u64; N] as *const [u64; 4]);
            let r = mont_mul4_adx(a4, b4, &self.pn0);
            return Some(*(&r as *const [u64; 4] as *const [u64; N]));
        }
        let _ = (a, b);
        None
    }

    /// [`mont_mul6_adx`] when `N = 6`, without the CPU check (as
    /// [`mul_adx4_unchecked`](Self::mul_adx4_unchecked)).  Other `N`: `None`.
    ///
    /// # Safety
    /// The CPU must support ADX and BMI2.
    #[inline(always)]
    pub(crate) unsafe fn mul_adx6_unchecked(&self, a: &[u64; N], b: &[u64; N]) -> Option<[u64; N]> {
        #[cfg(target_arch = "x86_64")]
        if N == 6 {
            let a6 = &*(a as *const [u64; N] as *const [u64; 6]);
            let b6 = &*(b as *const [u64; N] as *const [u64; 6]);
            let r = mont_mul6_adx(a6, b6, &self.pn0);
            return Some(*(&r as *const [u64; 6] as *const [u64; N]));
        }
        let _ = (a, b);
        None
    }

    /// [`mont_mul6_adx`] when `N = 6` and the CPU has ADX, else `None`.
    #[inline(always)]
    pub(crate) fn mul_adx6(&self, a: &[u64; N], b: &[u64; N]) -> Option<[u64; N]> {
        if N == 6 && has_adx() {
            // SAFETY: has_adx() checked the CPU features.
            return unsafe { self.mul_adx6_unchecked(a, b) };
        }
        let _ = (a, b);
        None
    }

    /// [`mont_mul4_adx_il`] / [`mont_mul6_adx_il`] when `N` is 4 / 6, without
    /// the CPU check.  Other `N`: `None`.
    ///
    /// # Safety
    /// The CPU must support ADX and BMI2.
    #[inline(always)]
    pub(crate) unsafe fn mul_adx_il_unchecked(
        &self,
        a: &[u64; N],
        b: &[u64; N],
    ) -> Option<[u64; N]> {
        #[cfg(target_arch = "x86_64")]
        {
            if N == 4 {
                let a4 = &*(a as *const [u64; N] as *const [u64; 4]);
                let b4 = &*(b as *const [u64; N] as *const [u64; 4]);
                let r = mont_mul4_adx_il(a4, b4, &self.pn0);
                return Some(*(&r as *const [u64; 4] as *const [u64; N]));
            }
            if N == 6 {
                let a6 = &*(a as *const [u64; N] as *const [u64; 6]);
                let b6 = &*(b as *const [u64; N] as *const [u64; 6]);
                let r = mont_mul6_adx_il(a6, b6, &self.pn0);
                return Some(*(&r as *const [u64; 6] as *const [u64; N]));
            }
        }
        let _ = (a, b);
        None
    }

    /// [`mul_adx_il_unchecked`](Self::mul_adx_il_unchecked) when the CPU has
    /// ADX, else `None`.
    #[inline(always)]
    pub(crate) fn mul_adx_il(&self, a: &[u64; N], b: &[u64; N]) -> Option<[u64; N]> {
        if has_adx() {
            // SAFETY: has_adx() checked the CPU features.
            return unsafe { self.mul_adx_il_unchecked(a, b) };
        }
        let _ = (a, b);
        None
    }

    /// [`mont_mul4_adx_qp`] / [`mont_mul6_adx_qp`] when `N` is 4 / 6, without
    /// the CPU check.  Other `N`: `None`.
    ///
    /// # Safety
    /// The CPU must support ADX and BMI2.
    #[inline(always)]
    pub(crate) unsafe fn mul_adx_qp_unchecked(
        &self,
        a: &[u64; N],
        b: &[u64; N],
    ) -> Option<[u64; N]> {
        #[cfg(target_arch = "x86_64")]
        {
            if N == 4 {
                let a4 = &*(a as *const [u64; N] as *const [u64; 4]);
                let b4 = &*(b as *const [u64; N] as *const [u64; 4]);
                let r = mont_mul4_adx_qp(a4, b4, &self.pn0);
                return Some(*(&r as *const [u64; 4] as *const [u64; N]));
            }
            if N == 6 {
                let a6 = &*(a as *const [u64; N] as *const [u64; 6]);
                let b6 = &*(b as *const [u64; N] as *const [u64; 6]);
                let r = mont_mul6_adx_qp(a6, b6, &self.pn0);
                return Some(*(&r as *const [u64; 6] as *const [u64; N]));
            }
        }
        let _ = (a, b);
        None
    }

    /// [`mul_adx_qp_unchecked`](Self::mul_adx_qp_unchecked) when the CPU has
    /// ADX, else `None`.
    #[inline(always)]
    pub(crate) fn mul_adx_qp(&self, a: &[u64; N], b: &[u64; N]) -> Option<[u64; N]> {
        if has_adx() {
            // SAFETY: has_adx() checked the CPU features.
            return unsafe { self.mul_adx_qp_unchecked(a, b) };
        }
        let _ = (a, b);
        None
    }

    /// [`mont_mul4_adx_tw`] / [`mont_mul6_adx_tw`] when `N` is 4 / 6, without
    /// the CPU check.  Other `N`: `None`.
    ///
    /// # Safety
    /// The CPU must support ADX and BMI2.
    #[inline(always)]
    pub(crate) unsafe fn mul_adx_tw_unchecked(
        &self,
        a: &[u64; N],
        b: &[u64; N],
    ) -> Option<[u64; N]> {
        #[cfg(target_arch = "x86_64")]
        {
            if N == 4 {
                let a4 = &*(a as *const [u64; N] as *const [u64; 4]);
                let b4 = &*(b as *const [u64; N] as *const [u64; 4]);
                let r = mont_mul4_adx_tw(a4, b4, &self.pn0);
                return Some(*(&r as *const [u64; 4] as *const [u64; N]));
            }
            if N == 6 {
                let a6 = &*(a as *const [u64; N] as *const [u64; 6]);
                let b6 = &*(b as *const [u64; N] as *const [u64; 6]);
                let r = mont_mul6_adx_tw(a6, b6, &self.pn0);
                return Some(*(&r as *const [u64; 6] as *const [u64; N]));
            }
        }
        let _ = (a, b);
        None
    }

    /// [`mul_adx_tw_unchecked`](Self::mul_adx_tw_unchecked) when the CPU has
    /// ADX, else `None`.
    #[inline(always)]
    pub(crate) fn mul_adx_tw(&self, a: &[u64; N], b: &[u64; N]) -> Option<[u64; N]> {
        if has_adx() {
            // SAFETY: has_adx() checked the CPU features.
            return unsafe { self.mul_adx_tw_unchecked(a, b) };
        }
        let _ = (a, b);
        None
    }

    /// [`mont_mul4_adx`] when `N = 4` and the CPU has ADX, else `None`.
    #[inline(always)]
    pub(crate) fn mul_adx4(&self, a: &[u64; N], b: &[u64; N]) -> Option<[u64; N]> {
        #[cfg(target_arch = "x86_64")]
        if N == 4 && has_adx() {
            // SAFETY: N == 4, so the casts are between identical layouts;
            // has_adx() checked the CPU features.
            unsafe {
                let a4 = &*(a as *const [u64; N] as *const [u64; 4]);
                let b4 = &*(b as *const [u64; N] as *const [u64; 4]);
                let r = mont_mul4_adx(a4, b4, &self.pn0);
                return Some(*(&r as *const [u64; 4] as *const [u64; N]));
            }
        }
        let _ = (a, b);
        None
    }
}

/// ADX/MULX kernel: the inline-asm dual-carry-chain product at `N = 4`
/// (squares too, as `a·a`), the [`TunedKernel`] at other widths.  Only
/// dispatch it after [`has_adx`] returned true: its methods do not re-check.
pub(crate) struct AdxKernel;
/// [`AdxKernel`] products with [`TunedKernel`] squares (dedicated squaring).
pub(crate) struct AdxSqrKernel;
/// The `mulx`/`addcarry` intrinsic CIOS for every `N` (products and
/// squares), the [`TunedKernel`] without ADX.
pub(crate) struct MulxKernel;

impl MulKernel for AdxKernel {
    #[inline(always)]
    fn mul<const N: usize>(ctx: &Mont<N>, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        // SAFETY: dispatched only after has_adx() (see the type's docs).
        unsafe { ctx.mul_adx4_unchecked(a, b) }.unwrap_or_else(|| TunedKernel::mul(ctx, a, b))
    }
    #[inline(always)]
    fn sqr<const N: usize>(ctx: &Mont<N>, a: &[u64; N]) -> [u64; N] {
        // SAFETY: as above.
        unsafe { ctx.mul_adx4_unchecked(a, a) }.unwrap_or_else(|| TunedKernel::sqr(ctx, a))
    }
}

impl MulKernel for AdxSqrKernel {
    #[inline(always)]
    fn mul<const N: usize>(ctx: &Mont<N>, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        // SAFETY: as for AdxKernel.
        unsafe { ctx.mul_adx4_unchecked(a, b) }.unwrap_or_else(|| TunedKernel::mul(ctx, a, b))
    }
    #[inline(always)]
    fn sqr<const N: usize>(ctx: &Mont<N>, a: &[u64; N]) -> [u64; N] {
        TunedKernel::sqr(ctx, a)
    }
}

impl MulKernel for MulxKernel {
    #[inline(always)]
    fn mul<const N: usize>(ctx: &Mont<N>, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        #[cfg(target_arch = "x86_64")]
        if has_adx() {
            // SAFETY: has_adx() checked the CPU features.
            return unsafe { ctx.mul_mulx(a, b) };
        }
        TunedKernel::mul(ctx, a, b)
    }
    #[inline(always)]
    fn sqr<const N: usize>(ctx: &Mont<N>, a: &[u64; N]) -> [u64; N] {
        #[cfg(target_arch = "x86_64")]
        if has_adx() {
            // SAFETY: has_adx() checked the CPU features.
            return unsafe { ctx.mul_mulx(a, a) };
        }
        TunedKernel::sqr(ctx, a)
    }
}

/// [`ProdAdxKernel`] with the two-word-reduction asm kernels
/// ([`mont_mul4_adx_tw`], [`mont_mul6_adx_tw`]): products at 4 limbs (squares
/// stay tuned), products and squares at 6.  Benchmark arm only.  Dispatch
/// only after [`has_adx`].
pub(crate) struct AdxTwKernel;

impl MulKernel for AdxTwKernel {
    #[inline(always)]
    fn mul<const N: usize>(ctx: &Mont<N>, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        // SAFETY: dispatched only after has_adx().
        unsafe { ctx.mul_adx_tw_unchecked(a, b) }.unwrap_or_else(|| ProdAdxKernel::mul(ctx, a, b))
    }
    #[inline(always)]
    fn sqr<const N: usize>(ctx: &Mont<N>, a: &[u64; N]) -> [u64; N] {
        if N == 6 {
            // SAFETY: as above.
            if let Some(r) = unsafe { ctx.mul_adx_tw_unchecked(a, a) } {
                return r;
            }
        }
        ProdAdxKernel::sqr(ctx, a)
    }
}

/// [`ProdAdxKernel`] with the quotient-pipelined asm kernels
/// ([`mont_mul4_adx_qp`], [`mont_mul6_adx_qp`]): products at 4 limbs (squares
/// stay tuned), products and squares at 6.  Benchmark arm only.  Dispatch
/// only after [`has_adx`].
pub(crate) struct AdxQpKernel;

impl MulKernel for AdxQpKernel {
    #[inline(always)]
    fn mul<const N: usize>(ctx: &Mont<N>, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        // SAFETY: dispatched only after has_adx().
        unsafe { ctx.mul_adx_qp_unchecked(a, b) }.unwrap_or_else(|| ProdAdxKernel::mul(ctx, a, b))
    }
    #[inline(always)]
    fn sqr<const N: usize>(ctx: &Mont<N>, a: &[u64; N]) -> [u64; N] {
        if N == 6 {
            // SAFETY: as above.
            if let Some(r) = unsafe { ctx.mul_adx_qp_unchecked(a, a) } {
                return r;
            }
        }
        ProdAdxKernel::sqr(ctx, a)
    }
}

/// [`ProdAdxKernel`] with the interleaved asm kernels ([`mont_mul4_adx_il`],
/// [`mont_mul6_adx_il`]) in place of [`mont_mul4_adx`] / [`mont_mul6_adx`]:
/// products at 4 limbs (squares stay tuned), products and squares at 6.
/// Benchmark arm only.  Dispatch only after
/// [`has_adx`].
pub(crate) struct AdxIlKernel;

impl MulKernel for AdxIlKernel {
    #[inline(always)]
    fn mul<const N: usize>(ctx: &Mont<N>, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        // SAFETY: dispatched only after has_adx().
        unsafe { ctx.mul_adx_il_unchecked(a, b) }.unwrap_or_else(|| ProdAdxKernel::mul(ctx, a, b))
    }
    #[inline(always)]
    fn sqr<const N: usize>(ctx: &Mont<N>, a: &[u64; N]) -> [u64; N] {
        if N == 6 {
            // SAFETY: as above.
            if let Some(r) = unsafe { ctx.mul_adx_il_unchecked(a, a) } {
                return r;
            }
        }
        ProdAdxKernel::sqr(ctx, a)
    }
}

/// The six-limb asm product ([`mont_mul6_adx`]) for products and squares at
/// `N = 6` (what [`ProdAdxKernel`] now does there), [`ProdAdxKernel`] elsewhere.  Dispatch only after [`has_adx`].
pub(crate) struct Adx6Kernel;
/// The six-limb asm product for products only at `N = 6`; squares on the
/// `mulx` intrinsic CIOS (the 2026-11-25 production choice).  Dispatch only after [`has_adx`].
pub(crate) struct Adx6MulKernel;

impl MulKernel for Adx6Kernel {
    #[inline(always)]
    fn mul<const N: usize>(ctx: &Mont<N>, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        // SAFETY: dispatched only after has_adx().
        unsafe { ctx.mul_adx6_unchecked(a, b) }.unwrap_or_else(|| ProdAdxKernel::mul(ctx, a, b))
    }
    #[inline(always)]
    fn sqr<const N: usize>(ctx: &Mont<N>, a: &[u64; N]) -> [u64; N] {
        // SAFETY: as above.
        unsafe { ctx.mul_adx6_unchecked(a, a) }.unwrap_or_else(|| ProdAdxKernel::sqr(ctx, a))
    }
}

impl MulKernel for Adx6MulKernel {
    #[inline(always)]
    fn mul<const N: usize>(ctx: &Mont<N>, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        // SAFETY: dispatched only after has_adx().
        unsafe { ctx.mul_adx6_unchecked(a, b) }.unwrap_or_else(|| ProdAdxKernel::mul(ctx, a, b))
    }
    #[inline(always)]
    fn sqr<const N: usize>(ctx: &Mont<N>, a: &[u64; N]) -> [u64; N] {
        #[cfg(target_arch = "x86_64")]
        if N >= 6 {
            // SAFETY: dispatched only after has_adx().
            return unsafe { ctx.mul_mulx(a, a) };
        }
        ProdAdxKernel::sqr(ctx, a)
    }
}

/// Production kernel on CPUs with ADX+BMI2, from the 2026-11-25 ADX run
/// (`docs/notes/adx-hgcd-20261125/`): the inline-asm dual-carry-chain
/// product at `N = 4` with [`TunedKernel`] squares (+1.5% end to end), the
/// `mulx` intrinsic CIOS for products and squares at `N ≥ 6` (+5–12%), and
/// [`TunedKernel`] at `N ≤ 3` and `N = 5`, where neither won.  At `N = 6`
/// the inline-asm six-limb product ([`mont_mul6_adx`]) for products and
/// squares, from the 2026-11-28 run (`docs/notes/adx6-20261128/`: about 8%
/// end to end over the `mulx` CIOS).  Dispatch only after [`has_adx`]
/// returned true.
pub(crate) struct ProdAdxKernel;

impl MulKernel for ProdAdxKernel {
    #[inline(always)]
    fn mul<const N: usize>(ctx: &Mont<N>, a: &[u64; N], b: &[u64; N]) -> [u64; N] {
        #[cfg(target_arch = "x86_64")]
        {
            if N == 4 {
                // SAFETY: dispatched only after has_adx().
                if let Some(r) = unsafe { ctx.mul_adx4_unchecked(a, b) } {
                    return r;
                }
            }
            if N == 6 {
                // SAFETY: as above.
                if let Some(r) = unsafe { ctx.mul_adx6_unchecked(a, b) } {
                    return r;
                }
            }
            if N >= 6 {
                // SAFETY: as above.
                return unsafe { ctx.mul_mulx(a, b) };
            }
        }
        TunedKernel::mul(ctx, a, b)
    }
    #[inline(always)]
    fn sqr<const N: usize>(ctx: &Mont<N>, a: &[u64; N]) -> [u64; N] {
        #[cfg(target_arch = "x86_64")]
        {
            if N == 6 {
                // SAFETY: dispatched only after has_adx().
                if let Some(r) = unsafe { ctx.mul_adx6_unchecked(a, a) } {
                    return r;
                }
            }
            if N >= 6 {
                // SAFETY: as above.
                return unsafe { ctx.mul_mulx(a, a) };
            }
        }
        TunedKernel::sqr(ctx, a)
    }
}

/// The kernel [`Point::scalar_mul`](super::point::Point::scalar_mul) uses.
pub(crate) type ProdKernel = TunedKernel;

/// A Jacobian point `(X : Y : Z)` in Montgomery form, `Z ≠ 0` not assumed.
#[derive(Clone, Copy)]
pub(crate) struct Jac<const N: usize> {
    pub x: [u64; N],
    pub y: [u64; N],
    pub z: [u64; N],
}

impl<const N: usize> Mont<N> {
    #[inline(always)]
    fn is_zero(a: &[u64; N]) -> bool {
        a.iter().all(|&w| w == 0)
    }

    /// `2P` as `Jacobian::double` of `point.rs` (dbl-2007-bl) on the
    /// production kernel: `None` when `Y = 0`.  (Kept for
    /// `src/bin/ecbench/isogeny_eval.rs`, which includes this file by path.)
    #[allow(dead_code)] // used by src/bin/ecbench/isogeny_eval.rs (path include)
    pub(crate) fn double(&self, j: &Jac<N>, a: &[u64; N]) -> Option<Jac<N>> {
        self.double_k::<ProdKernel>(j, a)
    }

    /// `P + (x₂, y₂)` as `Jacobian::add_affine` (madd-2007-bl) on the
    /// production kernel.
    #[allow(dead_code)] // used by src/bin/ecbench/isogeny_eval.rs (path include)
    pub(crate) fn add_affine(
        &self,
        j: &Jac<N>,
        x2: &[u64; N],
        y2: &[u64; N],
        a: &[u64; N],
    ) -> Option<Jac<N>> {
        self.add_affine_k::<ProdKernel>(j, x2, y2, a)
    }

    /// `2P` as `Jacobian::double` of `point.rs` (dbl-2007-bl) on the kernel
    /// `K` (squares go to `K::sqr`): `None` when `Y = 0`.
    #[inline(always)]
    pub(crate) fn double_k<K: MulKernel>(&self, j: &Jac<N>, a: &[u64; N]) -> Option<Jac<N>> {
        if Self::is_zero(&j.y) {
            return None;
        }
        let xx = K::sqr(self, &j.x);
        let yy = K::sqr(self, &j.y);
        let yyyy = K::sqr(self, &yy);
        let zz = K::sqr(self, &j.z);
        let t = self.add(&j.x, &yy);
        let s = self.sub(&self.sub(&K::sqr(self, &t), &xx), &yyyy);
        let s = self.add(&s, &s);
        let m = self.add(
            &self.add(&self.add(&xx, &xx), &xx),
            &K::mul(self, a, &K::sqr(self, &zz)),
        );
        let x3 = self.sub(&self.sub(&K::sqr(self, &m), &s), &s);
        let yyyy8 = {
            let d = self.add(&yyyy, &yyyy);
            let q = self.add(&d, &d);
            self.add(&q, &q)
        };
        let y3 = self.sub(&K::mul(self, &m, &self.sub(&s, &x3)), &yyyy8);
        let yz = self.add(&j.y, &j.z);
        let z3 = self.sub(&self.sub(&K::sqr(self, &yz), &yy), &zz);
        Some(Jac {
            x: x3,
            y: y3,
            z: z3,
        })
    }

    /// `P + (x₂, y₂)` as `Jacobian::add_affine` (madd-2007-bl) on the
    /// kernel `K`.
    #[inline(always)]
    pub(crate) fn add_affine_k<K: MulKernel>(
        &self,
        j: &Jac<N>,
        x2: &[u64; N],
        y2: &[u64; N],
        a: &[u64; N],
    ) -> Option<Jac<N>> {
        let z1z1 = K::sqr(self, &j.z);
        let u2 = K::mul(self, x2, &z1z1);
        let s2 = K::mul(self, &K::mul(self, y2, &j.z), &z1z1);
        let h = self.sub(&u2, &j.x);
        let r = self.sub(&s2, &j.y);
        if Self::is_zero(&h) {
            return if Self::is_zero(&r) {
                self.double_k::<K>(j, a)
            } else {
                None
            };
        }
        let r = self.add(&r, &r);
        let hh = K::sqr(self, &h);
        let i = self.add(&hh, &hh);
        let i = self.add(&i, &i);
        let jj = K::mul(self, &h, &i);
        let v = K::mul(self, &j.x, &i);
        let x3 = self.sub(&self.sub(&self.sub(&K::sqr(self, &r), &jj), &v), &v);
        let y1j = K::mul(self, &j.y, &jj);
        let y3 = self.sub(&self.sub(&K::mul(self, &r, &self.sub(&v, &x3)), &y1j), &y1j);
        let zh = self.add(&j.z, &h);
        let z3 = self.sub(&self.sub(&K::sqr(self, &zh), &z1z1), &hh);
        Some(Jac {
            x: x3,
            y: y3,
            z: z3,
        })
    }

    /// `k·(x, y)` by left-to-right binary double-and-add on the kernel `K`,
    /// as a Jacobian point (`None` is the identity).  The operation
    /// sequence is the one of the `BigUint` ladder in `Point::scalar_mul`.
    pub(crate) fn ladder_binary<K: MulKernel>(
        &self,
        xm: &[u64; N],
        ym: &[u64; N],
        am: &[u64; N],
        k: &BigUint,
    ) -> Option<Jac<N>> {
        let mut acc: Option<Jac<N>> = None;
        let digits: Vec<u64> = k.iter_u64_digits().collect();
        for i in (0..k.bits()).rev() {
            if let Some(j) = &acc {
                acc = self.double_k::<K>(j, am);
            }
            if (digits[(i / 64) as usize] >> (i % 64)) & 1 == 1 {
                acc = match &acc {
                    None => Some(Jac {
                        x: *xm,
                        y: *ym,
                        z: self.one(),
                    }),
                    Some(j) => self.add_affine_k::<K>(j, xm, ym, am),
                };
            }
        }
        acc
    }

    /// `k·(x, y)` by width-`w` NAF (`2 ≤ w ≤ 6`) on the kernel `K`, with
    /// about `bits/(w+1)` mixed additions in place of the binary ladder's
    /// `bits/2`.  Variable time.
    ///
    /// The odd multiples `P, 3P, …, (2^(w−1) − 1)P` are built without
    /// inverting `2P`: with `2P = (X₂ : Y₂ : Z₂)`, the isomorphism
    /// `φ(x, y) = (Z₂²x, Z₂³y)` to `y² = x³ + a·Z₂⁴·x + b·Z₂⁶` sends `2P` to
    /// the affine `(X₂, Y₂)`, so the table is built by mixed additions on
    /// the image curve and made affine by one batch (Montgomery-trick)
    /// inversion; the ladder runs on the image curve, and its result
    /// `(X : Y : Z)` is `(X : Y : Z·Z₂)` on the original one.  Returns the
    /// Jacobian result (`Some(None)` is the identity); declines (`None`)
    /// when `2P` or a table entry is the identity or a `Z` is not a unit
    /// (a small-order base, a composite modulus), where the caller keeps
    /// the binary ladder.  Over a prime field the point equals
    /// [`ladder_binary`](Self::ladder_binary)'s.
    pub(crate) fn ladder_wnaf<K: MulKernel>(
        &self,
        xm: &[u64; N],
        ym: &[u64; N],
        am: &[u64; N],
        k: &BigUint,
        w: usize,
    ) -> Option<Option<Jac<N>>> {
        debug_assert!((2..=6).contains(&w));
        let naf = wnaf_digits(k, w);
        let tsize = 1usize << (w - 2);
        let p1 = Jac {
            x: *xm,
            y: *ym,
            z: self.one(),
        };
        let d = self.double_k::<K>(&p1, am)?;
        if Self::is_zero(&d.z) {
            return None;
        }
        // Image curve: a' = a·Z₂⁴, φ(P) = (Z₂²x, Z₂³y), φ(2P) = (X₂, Y₂).
        let z2sq = K::sqr(self, &d.z);
        let z2cu = K::mul(self, &z2sq, &d.z);
        let a_img = K::mul(self, am, &K::sqr(self, &z2sq));
        let mut tx = vec![K::mul(self, xm, &z2sq); tsize];
        let mut ty = vec![K::mul(self, ym, &z2cu); tsize];
        if tsize > 1 {
            let mut jacs: Vec<Jac<N>> = Vec::with_capacity(tsize - 1);
            let mut cur = Jac {
                x: tx[0],
                y: ty[0],
                z: self.one(),
            };
            for _ in 1..tsize {
                cur = self.add_affine_k::<K>(&cur, &d.x, &d.y, &a_img)?;
                jacs.push(cur);
            }
            let mut prefix = Vec::with_capacity(jacs.len());
            let mut accz = self.one();
            for j in &jacs {
                accz = K::mul(self, &accz, &j.z);
                prefix.push(accz);
            }
            let mut inv = self.inv_bingcd(&accz)?;
            for i in (0..jacs.len()).rev() {
                let zi = if i == 0 {
                    inv
                } else {
                    K::mul(self, &inv, &prefix[i - 1])
                };
                inv = K::mul(self, &inv, &jacs[i].z);
                let zi2 = K::sqr(self, &zi);
                let zi3 = K::mul(self, &zi2, &zi);
                tx[i + 1] = K::mul(self, &jacs[i].x, &zi2);
                ty[i + 1] = K::mul(self, &jacs[i].y, &zi3);
            }
        }
        let zero = [0u64; N];
        let mut acc: Option<Jac<N>> = None;
        for &dg in naf.iter().rev() {
            if let Some(j) = &acc {
                acc = self.double_k::<K>(j, &a_img);
            }
            if dg != 0 {
                let idx = (dg.unsigned_abs() as usize) >> 1;
                let x = &tx[idx];
                let y = if dg > 0 {
                    ty[idx]
                } else {
                    self.sub(&zero, &ty[idx])
                };
                acc = match &acc {
                    None => Some(Jac {
                        x: *x,
                        y,
                        z: self.one(),
                    }),
                    Some(j) => self.add_affine_k::<K>(j, x, &y, &a_img),
                };
            }
        }
        Some(acc.map(|j| Jac {
            z: K::mul(self, &j.z, &d.z),
            ..j
        }))
    }
}

/// Width-`w` non-adjacent form of `k`, least significant digit first: every
/// nonzero digit is odd with `|d| < 2^(w−1)`, any two nonzero digits are at
/// least `w` apart, and `Σ dᵢ·2^i = k`.
pub(crate) fn wnaf_digits(k: &BigUint, w: usize) -> Vec<i8> {
    let mut x: Vec<u64> = k.iter_u64_digits().collect();
    let n = x.len();
    x.push(0);
    x.push(0);
    let limit = 64 * (n + 1);
    let mut naf = vec![0i8; limit];
    let width = 1u64 << w;
    let mask = width - 1;
    let mut pos = 0usize;
    let mut carry = 0u64;
    while pos < limit {
        let idx = pos / 64;
        let bit = pos % 64;
        let buf = if bit < 64 - w {
            x[idx] >> bit
        } else {
            (x[idx] >> bit) | (x[idx + 1] << (64 - bit))
        };
        let window = carry + (buf & mask);
        if window & 1 == 0 {
            pos += 1;
            continue;
        }
        if window < width / 2 {
            carry = 0;
            naf[pos] = window as i8;
        } else {
            carry = 1;
            naf[pos] = (window as i64 - width as i64) as i8;
        }
        pos += w;
    }
    while naf.last() == Some(&0) {
        naf.pop();
    }
    naf
}

/// Constant-time Montgomery product of four-word residues: `a·b·R⁻¹ mod p`
/// for `a, b < p`, `R = 2^256`, `n0 = -p⁻¹ mod 2^64`, in `[0, p)` — the
/// value of [`Uint::mont_mul`](crate::ct_bignum::Uint::mont_mul) for every
/// such input, by one interleaved (CIOS) pass instead of a full product
/// followed by a reduction, with every loop bound fixed and the final
/// subtraction selected by a mask (no branch and no table index depends
/// on a value), as in `ct_bignum`.
#[inline(always)]
pub(crate) fn ct_mont_mul4(a: &[u64; 4], b: &[u64; 4], p: &[u64; 4], n0: u64) -> [u64; 4] {
    let mut t = [0u64; 4];
    let mut t4: u64 = 0;
    for i in 0..4 {
        let bi = b[i] as u128;
        let mut carry: u128 = 0;
        for j in 0..4 {
            let s = t[j] as u128 + a[j] as u128 * bi + carry;
            t[j] = s as u64;
            carry = s >> 64;
        }
        let s = t4 as u128 + carry;
        t4 = s as u64;
        let t5 = (s >> 64) as u64;

        let m = t[0].wrapping_mul(n0) as u128;
        let s = t[0] as u128 + m * p[0] as u128;
        let mut carry = s >> 64;
        for j in 1..4 {
            let s = t[j] as u128 + m * p[j] as u128 + carry;
            t[j - 1] = s as u64;
            carry = s >> 64;
        }
        let s = t4 as u128 + carry;
        t[3] = s as u64;
        t4 = t5 + (s >> 64) as u64;
    }
    // t4·2^256 + t < 2p: subtract p when t4 = 1 or t >= p.
    let mut d = [0u64; 4];
    let mut borrow = 0u64;
    for i in 0..4 {
        let (v, b1) = t[i].overflowing_sub(p[i]);
        let (v, b2) = v.overflowing_sub(borrow);
        d[i] = v;
        borrow = (b1 | b2) as u64;
    }
    let need = t4 | (borrow ^ 1);
    let mask = 0u64.wrapping_sub(need & 1);
    [
        (t[0] & !mask) | (d[0] & mask),
        (t[1] & !mask) | (d[1] & mask),
        (t[2] & !mask) | (d[2] & mask),
        (t[3] & !mask) | (d[3] & mask),
    ]
}

/// `base^exp mod p` for a canonical `base < p` and a 256-bit `exp`, by the
/// fixed 256-iteration square-and-always-multiply ladder of
/// [`mont_pow_ct`](crate::ct_bignum::mont_pow_ct) (the product is always
/// computed and kept or dropped by a mask) on [`ct_mont_mul4`]; `r2` is
/// `R² mod p` and `one` is `R mod p`.  The result is the canonical power.
pub(crate) fn ct_pow4(
    base: &[u64; 4],
    exp: &[u64; 4],
    p: &[u64; 4],
    n0: u64,
    r2: &[u64; 4],
    one: &[u64; 4],
) -> [u64; 4] {
    let base_m = ct_mont_mul4(base, r2, p, n0);
    let mut acc = *one;
    for i in (0..256).rev() {
        acc = ct_mont_mul4(&acc, &acc, p, n0);
        let prod = ct_mont_mul4(&acc, &base_m, p, n0);
        let mask = 0u64.wrapping_sub((exp[i / 64] >> (i % 64)) & 1);
        for k in 0..4 {
            acc[k] = (acc[k] & !mask) | (prod[k] & mask);
        }
    }
    ct_mont_mul4(&acc, &[1, 0, 0, 0], p, n0)
}

/// [`ct_pow4`] for a **public** exponent: the same power, by a fixed
/// four-bit window (about 256 squarings and 64 products against the
/// ladder's 256 and 256).  The sequence of operations follows the bits of
/// `exp`, so `exp` must not be secret; it does not depend on `base`.
pub(crate) fn ct_pow4_public(
    base: &[u64; 4],
    exp: &[u64; 4],
    p: &[u64; 4],
    n0: u64,
    r2: &[u64; 4],
    one: &[u64; 4],
) -> [u64; 4] {
    let base_m = ct_mont_mul4(base, r2, p, n0);
    let mut table = [*one; 16];
    table[1] = base_m;
    for i in 2..16 {
        table[i] = ct_mont_mul4(&table[i - 1], &base_m, p, n0);
    }
    let mut acc = *one;
    let mut started = false;
    for w in (0..64).rev() {
        let nib = ((exp[w / 16] >> (4 * (w % 16))) & 15) as usize;
        if started {
            for _ in 0..4 {
                acc = ct_mont_mul4(&acc, &acc, p, n0);
            }
        }
        if nib != 0 {
            acc = if started {
                ct_mont_mul4(&acc, &table[nib], p, n0)
            } else {
                table[nib]
            };
            started = true;
        }
    }
    ct_mont_mul4(&acc, &[1, 0, 0, 0], p, n0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ct_bignum::{compute_minv64, Uint, U256};
    use num_bigint::RandBigInt;
    use num_traits::Zero;
    use rand::{rngs::StdRng, SeedableRng};

    fn moduli() -> Vec<BigUint> {
        let two = |e: u32| BigUint::from(1u8) << e;
        vec![
            crate::ecc::curve::CurveParams::p256().p.clone(),
            crate::ecc::curve::CurveParams::secp256k1().p.clone(),
            two(256) - 189u32,
            two(256) - 1u32,
            two(255) + 95u32,
            two(192) + 133u32,
            BigUint::from(3u32),
        ]
    }

    /// `ct_mont_mul4` is `Uint::mont_mul`, on random and edge operands.
    #[test]
    fn ct_mont_mul4_matches_ct_bignum() {
        let mut rng = StdRng::seed_from_u64(0x6d75_6c34);
        for m in moduli() {
            let p = U256::from_biguint(&m);
            let n0 = compute_minv64(p.0[0]);
            let mut vals = vec![BigUint::from(0u8), BigUint::from(1u8), &m - 1u32, &m - 2u32];
            for _ in 0..200 {
                vals.push(rng.gen_biguint_below(&m));
            }
            for a in &vals {
                for b in vals.iter().take(24) {
                    let (ua, ub) = (U256::from_biguint(a), U256::from_biguint(b));
                    assert_eq!(
                        ct_mont_mul4(&ua.0, &ub.0, &p.0, n0),
                        Uint::mont_mul(&ua, &ub, &p, n0).0,
                        "m={m} a={a} b={b}"
                    );
                }
            }
        }
    }

    /// `ct_pow4_public` is `ct_pow4`, on random, sparse and edge exponents.
    #[test]
    fn ct_pow4_public_matches_ct_pow4() {
        let mut rng = StdRng::seed_from_u64(0x7075_6232);
        for m in moduli().into_iter().take(4) {
            let p = U256::from_biguint(&m);
            let n0 = compute_minv64(p.0[0]);
            let one = U256::from_biguint(&((BigUint::from(1u8) << 256) % &m));
            let r2 = U256::from_biguint(&((BigUint::from(1u8) << 512) % &m));
            let mut exps = vec![
                BigUint::from(0u8),
                BigUint::from(1u8),
                BigUint::from(15u8),
                BigUint::from(16u8),
                &m - 2u32,
                &m - 1u32,
                (BigUint::from(1u8) << 256) - 1u32,
                BigUint::from(1u8) << 255,
            ];
            for _ in 0..20 {
                exps.push(rng.gen_biguint(256));
            }
            for e in exps {
                let b = U256::from_biguint(&rng.gen_biguint_below(&m));
                let e = U256::from_biguint(&e);
                assert_eq!(
                    ct_pow4_public(&b.0, &e.0, &p.0, n0, &r2.0, &one.0),
                    ct_pow4(&b.0, &e.0, &p.0, n0, &r2.0, &one.0)
                );
            }
        }
    }

    /// `ct_pow4` is `mont_pow_ct`.
    #[test]
    fn ct_pow4_matches_mont_pow_ct() {
        use crate::ct_bignum::{mont_pow_ct, MontgomeryContext};
        let mut rng = StdRng::seed_from_u64(0x706f_7734);
        for m in moduli().into_iter().take(4) {
            let ctx = MontgomeryContext::new(U256::from_biguint(&m)).unwrap();
            for _ in 0..24 {
                let b = U256::from_biguint(&rng.gen_biguint_below(&m));
                let e = U256::from_biguint(&rng.gen_biguint(256));
                assert_eq!(
                    ct_pow4(
                        &b.0,
                        &e.0,
                        &ctx.n.0,
                        ctx.n_inv_low,
                        &ctx.r2_mod_n.0,
                        &ctx.r_mod_n.0
                    ),
                    mont_pow_ct(&b, &e, &ctx).0
                );
            }
        }
    }

    /// The generic variable-time product against `BigUint`, every width.
    fn generic_mul_matches<const N: usize>(m: &BigUint, rng: &mut StdRng) {
        let ctx = Mont::<N>::new(m).unwrap();
        for _ in 0..200 {
            let (a, b) = (rng.gen_biguint_below(m), rng.gen_biguint_below(m));
            let (am, bm) = (ctx.enter(&a).unwrap(), ctx.enter(&b).unwrap());
            assert_eq!(ctx.leave(&ctx.mul(&am, &bm)), (&a * &b) % m);
            assert_eq!(ctx.leave(&ctx.add(&am, &bm)), (&a + &b) % m);
            assert_eq!(ctx.leave(&ctx.sub(&am, &bm)), (m + &a - &b) % m);
        }
    }

    /// Dedicated squaring and Karatsuba products equal CIOS on random and
    /// edge residues, every width 1..=9 (Karatsuba runs for even N ≥ 4 and
    /// falls back elsewhere).
    fn kernels_match<const N: usize>(m: &BigUint, rng: &mut StdRng) {
        let ctx = Mont::<N>::new(m).unwrap();
        let mut vals = vec![
            BigUint::from(0u8),
            BigUint::from(1u8),
            m - 1u32,
            m - 2u32,
            m >> 1,
        ];
        for _ in 0..300 {
            vals.push(rng.gen_biguint_below(m));
        }
        let ms: Vec<_> = vals.iter().map(|v| ctx.enter(v).unwrap()).collect();
        for (i, a) in ms.iter().enumerate() {
            assert_eq!(ctx.sqr(a), ctx.mul(a, a), "sqr N={N} m={m} a={}", vals[i]);
            for b in ms.iter().take(12) {
                assert_eq!(ctx.mul_karatsuba(a, b), ctx.mul(a, b), "kara N={N} m={m}");
            }
            let wide = Mont::<N>::mul_wide_karatsuba(a, &ms[i / 2]);
            assert_eq!(wide, Mont::<N>::mul_wide(a, &ms[i / 2]), "wide N={N}");
            assert_eq!(
                Mont::<N>::sqr_wide(a),
                Mont::<N>::mul_wide(a, a),
                "sqr_wide N={N}"
            );
        }
        // All-ones words exercise every carry chain of the wide products.
        let ones = [u64::MAX; N];
        assert_eq!(
            Mont::<N>::sqr_wide(&ones),
            Mont::<N>::mul_wide(&ones, &ones)
        );
        assert_eq!(
            Mont::<N>::mul_wide_karatsuba(&ones, &ones),
            Mont::<N>::mul_wide(&ones, &ones)
        );
    }

    #[test]
    fn squaring_and_karatsuba_match_cios() {
        let mut rng = StdRng::seed_from_u64(0x6b61_7261);
        let two = |e: u32| BigUint::from(1u8) << e;
        kernels_match::<1>(&BigUint::from(u64::MAX - 58), &mut rng);
        kernels_match::<2>(&(two(127) - 1u32), &mut rng);
        kernels_match::<2>(&(two(128) - 159u32), &mut rng);
        kernels_match::<3>(&(two(192) - two(64) - 1u32), &mut rng);
        kernels_match::<4>(&(two(256) - 189u32), &mut rng);
        kernels_match::<4>(&(two(255) - 19u32), &mut rng);
        kernels_match::<4>(&(two(200) + 235u32), &mut rng);
        kernels_match::<5>(&(two(320) - 197u32), &mut rng);
        kernels_match::<6>(&(two(384) - two(128) - two(96) + two(32) - 1u32), &mut rng);
        kernels_match::<6>(&(two(321) + 9u32), &mut rng);
        kernels_match::<7>(&(two(448) - two(224) - 1u32), &mut rng);
        kernels_match::<8>(&(two(512) - 569u32), &mut rng);
        kernels_match::<8>(&(two(512) - 1u32), &mut rng);
        kernels_match::<9>(&(two(521) - 1u32), &mut rng);
        kernels_match::<9>(&(two(576) - 3u32), &mut rng);
    }

    /// The ADX inline-asm product (4 limbs) and the `mulx` intrinsic CIOS
    /// (every width) equal CIOS, on random and edge residues.
    #[test]
    fn adx_and_mulx_match_cios() {
        if !has_adx() {
            eprintln!("skipping: no ADX/BMI2 on this CPU");
            return;
        }
        let mut rng = StdRng::seed_from_u64(0x6164_7834);
        let two = |e: u32| BigUint::from(1u8) << e;
        fn check<const N: usize>(m: &BigUint, rng: &mut StdRng) {
            let ctx = Mont::<N>::new(m).unwrap();
            let mut vals = vec![
                BigUint::from(0u8),
                BigUint::from(1u8),
                m - 1u32,
                m - 2u32,
                m >> 1,
            ];
            for _ in 0..300 {
                vals.push(rng.gen_biguint_below(m));
            }
            let ms: Vec<_> = vals.iter().map(|v| ctx.enter(v).unwrap()).collect();
            for a in &ms {
                for b in ms.iter().take(16) {
                    let want = ctx.mul(a, b);
                    #[cfg(target_arch = "x86_64")]
                    // SAFETY: the caller checked has_adx().
                    assert_eq!(unsafe { ctx.mul_mulx(a, b) }, want, "mulx N={N} m={m}");
                    if N == 4 {
                        assert_eq!(ctx.mul_adx4(a, b), Some(want), "adx m={m}");
                    }
                    if N == 6 {
                        assert_eq!(ctx.mul_adx6(a, b), Some(want), "adx6 m={m}");
                    }
                    if N == 4 || N == 6 {
                        assert_eq!(ctx.mul_adx_il(a, b), Some(want), "adx_il N={N} m={m}");
                    }
                    if N == 4 || N == 6 {
                        assert_eq!(ctx.mul_adx_qp(a, b), Some(want), "adx_qp N={N} m={m}");
                        assert_eq!(ctx.mul_adx_tw(a, b), Some(want), "adx_tw N={N} m={m}");
                    }
                }
            }
        }
        for m in moduli().into_iter().take(6) {
            check::<4>(&m, &mut rng);
        }
        check::<4>(&(two(255) - 19u32), &mut rng);
        check::<4>(&(two(193) + two(64) * 3u32 + 1u32), &mut rng);
        check::<2>(&(two(127) - 1u32), &mut rng);
        check::<3>(&(two(192) - two(64) - 1u32), &mut rng);
        check::<5>(&(two(320) - 197u32), &mut rng);
        check::<6>(&(two(384) - two(128) - two(96) + two(32) - 1u32), &mut rng);
        // Six-limb moduli with the top bit set and clear, and one just above
        // 2^320 (so t₆ and the final subtraction are exercised).
        check::<6>(&(two(384) - 317u32), &mut rng);
        check::<6>(&(two(383) + 231u32), &mut rng);
        check::<6>(&(two(320) + 1u32 + two(64) * 5u32), &mut rng);
        check::<9>(&(two(521) - 1u32), &mut rng);
        check::<9>(&(two(576) - 3u32), &mut rng);
    }

    /// The binary-GCD inverse is the Fermat inverse on primes, and `None`
    /// exactly on non-units of a composite modulus.
    #[test]
    fn bingcd_inverse_matches_fermat() {
        let mut rng = StdRng::seed_from_u64(0x6269_6e67);
        fn check<const N: usize>(m: &BigUint, rng: &mut StdRng) {
            let ctx = Mont::<N>::new(m).unwrap();
            let e = m - 2u32;
            let mut vals = vec![BigUint::from(1u8), BigUint::from(2u8), m - 1u32, m >> 1];
            for _ in 0..60 {
                vals.push(rng.gen_biguint_below(m));
            }
            for v in vals.iter().filter(|v| !v.is_zero()) {
                let am = ctx.enter(v).unwrap();
                assert_eq!(ctx.inv_bingcd(&am), Some(ctx.pow(&am, &e)), "m={m} v={v}");
            }
            assert_eq!(ctx.inv_bingcd(&[0u64; N]), None);
        }
        let two = |e: u32| BigUint::from(1u8) << e;
        check::<2>(&(two(127) - 1u32), &mut rng);
        check::<3>(&(two(192) - two(64) - 1u32), &mut rng);
        check::<4>(&(two(255) - 19u32), &mut rng);
        check::<4>(&crate::ecc::curve::CurveParams::p256().p.clone(), &mut rng);
        check::<5>(&(two(320) - 197u32), &mut rng);
        check::<7>(&(two(448) - two(224) - 1u32), &mut rng);
        check::<8>(&(two(512) - 569u32), &mut rng);
        check::<9>(&(two(521) - 1u32), &mut rng);
        // Composite 3·(2^127 − 1) (129 bits, 3 limbs): multiples of 3 have no inverse.
        let m = BigUint::from(3u8) * (two(127) - 1u32);
        let ctx = Mont::<3>::new(&m).unwrap();
        let am = ctx.enter(&BigUint::from(6u8)).unwrap();
        assert_eq!(ctx.inv_bingcd(&am), None);
        let bm = ctx.enter(&BigUint::from(5u8)).unwrap();
        let inv = ctx.inv_bingcd(&bm).unwrap();
        assert_eq!(ctx.leave(&ctx.mul(&inv, &bm)), BigUint::from(1u8));
    }

    /// wNAF digits reconstruct the scalar and satisfy the width rules.
    #[test]
    fn wnaf_digits_reconstruct() {
        use num_bigint::BigInt;
        let mut rng = StdRng::seed_from_u64(0x776e_6166);
        let mut ks: Vec<BigUint> = (0u32..300).map(BigUint::from).collect();
        ks.push((BigUint::from(1u8) << 521) - 1u32);
        ks.push(BigUint::from(u64::MAX));
        for bits in [63u64, 64, 65, 127, 128, 255, 256, 521, 576] {
            for _ in 0..20 {
                ks.push(rng.gen_biguint(bits));
            }
        }
        for w in 2..=6usize {
            for k in &ks {
                let naf = wnaf_digits(k, w);
                let mut acc = BigInt::from(0);
                let mut last: Option<usize> = None;
                for (i, &d) in naf.iter().enumerate().rev() {
                    acc = (acc << 1) + BigInt::from(d);
                    if d != 0 {
                        assert!(d % 2 != 0 && (d.unsigned_abs() as u64) < (1u64 << (w - 1)));
                        if let Some(l) = last {
                            assert!(l - i >= w, "w={w} k={k}");
                        }
                        last = Some(i);
                    }
                }
                assert_eq!(acc, BigInt::from(k.clone()), "w={w}");
            }
        }
    }

    #[test]
    fn generic_arithmetic_matches_biguint() {
        let mut rng = StdRng::seed_from_u64(0x6765_6e31);
        let two = |e: u32| BigUint::from(1u8) << e;
        generic_mul_matches::<1>(&BigUint::from(u64::MAX), &mut rng);
        generic_mul_matches::<1>(&BigUint::from(97u32), &mut rng);
        generic_mul_matches::<2>(&(two(128) - 159u32), &mut rng);
        generic_mul_matches::<4>(&(two(256) - 189u32), &mut rng);
        generic_mul_matches::<4>(&(two(200) + 235u32), &mut rng);
        generic_mul_matches::<9>(&(two(521) - 1u32), &mut rng);
        generic_mul_matches::<9>(&(two(576) - 3u32), &mut rng);
    }
}
