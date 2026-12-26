//! Morton encoding of 2D/3D vectors.

// From https://github.com/DGriffin91/obvhs/tree/main/src/ploc/morton.rs
// MIT/Apache 2 license.

//---------------------------------------------------
// --- 21 bit resolution per channel morton curve ---
//---------------------------------------------------

use crate::math::{Real, Vector};

// 21-bit coordinate mask (`2^21 - 1`): keeps bits 0..21 so bit `i` can be spread to `3 * i <= 60`
// without overflowing 63 bits (max shifted z-bit is `3 * 20 + 2 = 62 < 64`).
const MORTON_MASK_21: u64 = 0x0000_0000_001f_ffff;
// Five magic-bit masks that interleave two zero bits between each of the 21 low bits:
//   stage 1 (<< 32): places bits 16..21 at 48..53, keeps bits 0..16 at 0..16
//   stage 2 (<< 16): spreads 8-bit groups across bits 0..8, 24..32, 48..53
//   stage 3 (<<  8): spreads 4-bit nibbles spaced by 12 bits
//   stage 4 (<<  4): spreads 2-bit pairs spaced by 6 bits
//   stage 5 (<<  2): places every bit `i in 0..21` at position `3 * i`
const MAGIC_MASK_1: u64 = 0x001f_0000_0000_ffff;
const MAGIC_MASK_2: u64 = 0x001f_0000_ff00_00ff;
const MAGIC_MASK_3: u64 = 0x100f_00f0_0f00_f00f;
const MAGIC_MASK_4: u64 = 0x10c3_0c30_c30c_30c3;
const MAGIC_MASK_5: u64 = 0x1249_2492_4924_9249;
// Exact power-of-two quantization scale (`2^21 = 2_097_152.0`).
const UNORM_SCALE: f64 = (1u64 << 21) as f64;
// Upper bound (`2^31 = 2_147_483_648.0`) below which non-negative values convert
// identically via signed `cvttp{s,d}2dq` and Rust's saturating `as u32`.
// For `f32`, multiplying by `2^21` adds 21 to the exponent with zero mantissa rounding
// whenever `x * 2^21 < 2^31` (and subnormals truncate to 0 in both `f32` and `f64`).
#[cfg(all(
    target_arch = "x86_64",
    feature = "f32",
    any(feature = "std", target_feature = "avx2")
))]
const UNORM_SCALE_F32: f32 = (1u64 << 21) as f32;
#[cfg(all(
    target_arch = "x86_64",
    feature = "f32",
    any(feature = "std", target_feature = "avx2")
))]
const AVX2_CVTT_LIMIT_F32: f32 = 2_147_483_648.0;
#[cfg(all(
    target_arch = "x86_64",
    feature = "f64",
    any(feature = "std", target_feature = "avx2")
))]
const AVX2_CVTT_LIMIT_F64: f64 = 2_147_483_648.0;

#[inline(always)]
#[cfg_attr(feature = "f64", expect(clippy::unnecessary_cast))]
fn quantize_unorm(v: Real) -> u32 {
    (v as f64 * UNORM_SCALE) as u32
}

#[inline]
fn split_by_3_u64(a: u32) -> u64 {
    let mut x = a as u64 & MORTON_MASK_21; // we only look at the first 21 bits
    x = (x | x << 32) & MAGIC_MASK_1;
    x = (x | x << 16) & MAGIC_MASK_2;
    x = (x | x << 8) & MAGIC_MASK_3;
    x = (x | x << 4) & MAGIC_MASK_4;
    x = (x | x << 2) & MAGIC_MASK_5;
    x
}

#[inline]
/// Encode x,y,z position into a u64 morton value.
/// Input should be 0..=2u32.pow(21) (or 1u32 << 21)
fn morton_encode_u64(x: u32, y: u32, z: u32) -> u64 {
    split_by_3_u64(x) | split_by_3_u64(y) << 1 | split_by_3_u64(z) << 2
}

#[inline]
/// Encode a 3D position into a u64 morton value.
/// Input should be 0.0..=1.0
pub fn morton_encode_u64_unorm(p: Vector) -> u64 {
    let x = quantize_unorm(p.x);
    let y = quantize_unorm(p.y);
    #[cfg(feature = "dim2")]
    return morton_encode_u64(x, y, 0);
    #[cfg(feature = "dim3")]
    {
        let z = quantize_unorm(p.z);
        morton_encode_u64(x, y, z)
    }
}

/// Portable 4-lane magic-bit expansion (exact bit-for-bit match to `split_by_3_u64`).
#[inline(always)]
fn split_by_3_u64x4_scalar(a: [u32; 4]) -> [u64; 4] {
    let mut x = [
        a[0] as u64 & MORTON_MASK_21,
        a[1] as u64 & MORTON_MASK_21,
        a[2] as u64 & MORTON_MASK_21,
        a[3] as u64 & MORTON_MASK_21,
    ];
    for v in &mut x {
        *v = (*v | (*v << 32)) & MAGIC_MASK_1;
    }
    for v in &mut x {
        *v = (*v | (*v << 16)) & MAGIC_MASK_2;
    }
    for v in &mut x {
        *v = (*v | (*v << 8)) & MAGIC_MASK_3;
    }
    for v in &mut x {
        *v = (*v | (*v << 4)) & MAGIC_MASK_4;
    }
    for v in &mut x {
        *v = (*v | (*v << 2)) & MAGIC_MASK_5;
    }
    x
}

#[inline(always)]
fn morton_encode_u64_unorm_x4_scalar(p0: Vector, p1: Vector, p2: Vector, p3: Vector) -> [u64; 4] {
    let ex = split_by_3_u64x4_scalar([
        quantize_unorm(p0.x),
        quantize_unorm(p1.x),
        quantize_unorm(p2.x),
        quantize_unorm(p3.x),
    ]);
    let ey = split_by_3_u64x4_scalar([
        quantize_unorm(p0.y),
        quantize_unorm(p1.y),
        quantize_unorm(p2.y),
        quantize_unorm(p3.y),
    ]);
    #[cfg(feature = "dim2")]
    {
        [
            ex[0] | (ey[0] << 1),
            ex[1] | (ey[1] << 1),
            ex[2] | (ey[2] << 1),
            ex[3] | (ey[3] << 1),
        ]
    }
    #[cfg(feature = "dim3")]
    {
        let ez = split_by_3_u64x4_scalar([
            quantize_unorm(p0.z),
            quantize_unorm(p1.z),
            quantize_unorm(p2.z),
            quantize_unorm(p3.z),
        ]);
        [
            ex[0] | (ey[0] << 1) | (ez[0] << 2),
            ex[1] | (ey[1] << 1) | (ez[1] << 2),
            ex[2] | (ey[2] << 1) | (ez[2] << 2),
            ex[3] | (ey[3] << 1) | (ez[3] << 2),
        ]
    }
}

fn morton_encode_u64_unorm_batch_scalar(points: &[Vector], out: &mut [u64]) {
    let (chunks_in, rem_in) = points.as_chunks::<4>();
    let (chunks_out, rem_out) = out.as_chunks_mut::<4>();
    for (p, dst) in chunks_in.iter().zip(chunks_out.iter_mut()) {
        *dst = morton_encode_u64_unorm_x4_scalar(p[0], p[1], p[2], p[3]);
    }
    for (&p, dst) in rem_in.iter().zip(rem_out.iter_mut()) {
        *dst = morton_encode_u64_unorm(p);
    }
}

#[cfg(all(target_arch = "x86_64", any(feature = "std", target_feature = "avx2")))]
#[cold]
#[inline(never)]
fn morton_encode_u64_unorm_x4_overflow_fallback(
    p0: Vector,
    p1: Vector,
    p2: Vector,
    p3: Vector,
) -> [u64; 4] {
    morton_encode_u64_unorm_x4_scalar(p0, p1, p2, p3)
}

#[cfg(all(target_arch = "x86_64", any(feature = "std", target_feature = "avx2")))]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn split_by_3_u64x4_avx2(v: core::arch::x86_64::__m256i) -> core::arch::x86_64::__m256i {
    use core::arch::x86_64::*;

    let mut x = _mm256_and_si256(v, _mm256_set1_epi64x(MORTON_MASK_21 as i64));
    x = _mm256_and_si256(
        _mm256_or_si256(x, _mm256_slli_epi64::<32>(x)),
        _mm256_set1_epi64x(MAGIC_MASK_1 as i64),
    );
    x = _mm256_and_si256(
        _mm256_or_si256(x, _mm256_slli_epi64::<16>(x)),
        _mm256_set1_epi64x(MAGIC_MASK_2 as i64),
    );
    x = _mm256_and_si256(
        _mm256_or_si256(x, _mm256_slli_epi64::<8>(x)),
        _mm256_set1_epi64x(MAGIC_MASK_3 as i64),
    );
    x = _mm256_and_si256(
        _mm256_or_si256(x, _mm256_slli_epi64::<4>(x)),
        _mm256_set1_epi64x(MAGIC_MASK_4 as i64),
    );
    _mm256_and_si256(
        _mm256_or_si256(x, _mm256_slli_epi64::<2>(x)),
        _mm256_set1_epi64x(MAGIC_MASK_5 as i64),
    )
}

#[cfg(all(
    target_arch = "x86_64",
    feature = "f32",
    any(feature = "std", target_feature = "avx2")
))]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn morton_encode_u64_unorm_x4_avx2(
    p0: Vector,
    p1: Vector,
    p2: Vector,
    p3: Vector,
) -> [u64; 4] {
    use core::arch::x86_64::*;

    let scale = _mm_set1_ps(UNORM_SCALE_F32);
    let zero = _mm_setzero_ps();
    let limit = _mm_set1_ps(AVX2_CVTT_LIMIT_F32);

    // x86 `vmaxps(a, 0.0)` evaluates `(a > 0.0) ? a : 0.0`, mapping NaN, -Inf, -0.0,
    // and negative values to +0.0, matching Rust's saturating `as u32` -> 0.
    let cx = _mm_max_ps(_mm_mul_ps(_mm_set_ps(p3.x, p2.x, p1.x, p0.x), scale), zero);
    let cy = _mm_max_ps(_mm_mul_ps(_mm_set_ps(p3.y, p2.y, p1.y, p0.y), scale), zero);
    let ok_xy = _mm_and_ps(_mm_cmplt_ps(cx, limit), _mm_cmplt_ps(cy, limit));

    #[cfg(feature = "dim3")]
    let (cz, ok_all) = {
        let cz = _mm_max_ps(_mm_mul_ps(_mm_set_ps(p3.z, p2.z, p1.z, p0.z), scale), zero);
        let ok = _mm_and_ps(ok_xy, _mm_cmplt_ps(cz, limit));
        (cz, ok)
    };
    #[cfg(feature = "dim2")]
    let ok_all = ok_xy;

    if _mm_movemask_ps(ok_all) != 0xF {
        return morton_encode_u64_unorm_x4_overflow_fallback(p0, p1, p2, p3);
    }

    let vx = _mm256_cvtepu32_epi64(_mm_cvttps_epi32(cx));
    let vy = _mm256_cvtepu32_epi64(_mm_cvttps_epi32(cy));
    let ex = split_by_3_u64x4_avx2(vx);
    let ey = _mm256_slli_epi64::<1>(split_by_3_u64x4_avx2(vy));

    #[cfg(feature = "dim2")]
    let codes = _mm256_or_si256(ex, ey);

    #[cfg(feature = "dim3")]
    let codes = {
        let vz = _mm256_cvtepu32_epi64(_mm_cvttps_epi32(cz));
        let ez = _mm256_slli_epi64::<2>(split_by_3_u64x4_avx2(vz));
        _mm256_or_si256(_mm256_or_si256(ex, ey), ez)
    };

    let mut out = [0u64; 4];
    _mm256_storeu_si256(out.as_mut_ptr().cast(), codes);
    out
}

#[cfg(all(
    target_arch = "x86_64",
    feature = "f64",
    any(feature = "std", target_feature = "avx2")
))]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn morton_encode_u64_unorm_x4_avx2(
    p0: Vector,
    p1: Vector,
    p2: Vector,
    p3: Vector,
) -> [u64; 4] {
    use core::arch::x86_64::*;

    let scale = _mm256_set1_pd(UNORM_SCALE);
    let zero = _mm256_setzero_pd();
    let limit = _mm256_set1_pd(AVX2_CVTT_LIMIT_F64);

    let cx = _mm256_max_pd(
        _mm256_mul_pd(_mm256_set_pd(p3.x, p2.x, p1.x, p0.x), scale),
        zero,
    );
    let cy = _mm256_max_pd(
        _mm256_mul_pd(_mm256_set_pd(p3.y, p2.y, p1.y, p0.y), scale),
        zero,
    );
    let ok_xy = _mm256_and_pd(
        _mm256_cmp_pd::<_CMP_LT_OQ>(cx, limit),
        _mm256_cmp_pd::<_CMP_LT_OQ>(cy, limit),
    );

    #[cfg(feature = "dim3")]
    let (cz, ok_all) = {
        let cz = _mm256_max_pd(
            _mm256_mul_pd(_mm256_set_pd(p3.z, p2.z, p1.z, p0.z), scale),
            zero,
        );
        let ok = _mm256_and_pd(ok_xy, _mm256_cmp_pd::<_CMP_LT_OQ>(cz, limit));
        (cz, ok)
    };
    #[cfg(feature = "dim2")]
    let ok_all = ok_xy;

    if _mm256_movemask_pd(ok_all) != 0xF {
        return morton_encode_u64_unorm_x4_overflow_fallback(p0, p1, p2, p3);
    }

    let vx = _mm256_cvtepu32_epi64(_mm256_cvttpd_epi32(cx));
    let vy = _mm256_cvtepu32_epi64(_mm256_cvttpd_epi32(cy));
    let ex = split_by_3_u64x4_avx2(vx);
    let ey = _mm256_slli_epi64::<1>(split_by_3_u64x4_avx2(vy));

    #[cfg(feature = "dim2")]
    let codes = _mm256_or_si256(ex, ey);

    #[cfg(feature = "dim3")]
    let codes = {
        let vz = _mm256_cvtepu32_epi64(_mm256_cvttpd_epi32(cz));
        let ez = _mm256_slli_epi64::<2>(split_by_3_u64x4_avx2(vz));
        _mm256_or_si256(_mm256_or_si256(ex, ey), ez)
    };

    let mut out = [0u64; 4];
    _mm256_storeu_si256(out.as_mut_ptr().cast(), codes);
    out
}

#[cfg(all(target_arch = "x86_64", any(feature = "std", target_feature = "avx2")))]
#[target_feature(enable = "avx2")]
unsafe fn morton_encode_u64_unorm_batch_avx2(points: &[Vector], out: &mut [u64]) {
    let (chunks_in, rem_in) = points.as_chunks::<4>();
    let (chunks_out, rem_out) = out.as_chunks_mut::<4>();
    for (p, dst) in chunks_in.iter().zip(chunks_out.iter_mut()) {
        *dst = morton_encode_u64_unorm_x4_avx2(p[0], p[1], p[2], p[3]);
    }
    for (&p, dst) in rem_in.iter().zip(rem_out.iter_mut()) {
        *dst = morton_encode_u64_unorm(p);
    }
}

/// Encode a slice of normalized positions (`0.0..=1.0`) into 63-bit `u64` Morton codes.
///
/// Produces bit-identical results to calling [`morton_encode_u64_unorm`] on each element,
/// encoding 4 coordinates per iteration (using AVX2 on `x86_64` when available).
///
/// # Panics
///
/// Panics if `points.len() != out.len()`.
///
/// # Example
///
/// ```rust
/// # #[cfg(all(feature = "dim3", feature = "f32"))] {
/// use parry3d::math::Vector;
/// use parry3d::utils::morton::{morton_encode_u64_unorm, morton_encode_u64_unorm_batch};
///
/// let points = [
///     Vector::new(0.0, 0.0, 0.0),
///     Vector::new(0.25, 0.5, 0.75),
///     Vector::new(1.0, 0.0, 1.0),
///     Vector::new(0.5, 0.5, 0.5),
/// ];
/// let mut batch = [0u64; 4];
/// morton_encode_u64_unorm_batch(&points, &mut batch);
/// for (p, code) in points.iter().zip(batch.iter()) {
///     assert_eq!(*code, morton_encode_u64_unorm(*p));
/// }
/// # }
/// ```
pub fn morton_encode_u64_unorm_batch(points: &[Vector], out: &mut [u64]) {
    assert_eq!(
        points.len(),
        out.len(),
        "points and output slices must have equal length"
    );

    #[cfg(all(target_arch = "x86_64", target_feature = "avx2"))]
    {
        // SAFETY: `avx2` is enabled at compile time.
        unsafe { morton_encode_u64_unorm_batch_avx2(points, out) };
        return;
    }

    #[cfg(all(target_arch = "x86_64", not(target_feature = "avx2"), feature = "std"))]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: `avx2` availability was verified at runtime above.
            unsafe { morton_encode_u64_unorm_batch_avx2(points, out) };
            return;
        }
    }

    morton_encode_u64_unorm_batch_scalar(points, out);
}

#[cfg(feature = "alloc")]
fn encode_u64_unorm_indexed_scalar<T, F: FnMut(&T) -> Vector>(
    items: &[T],
    mut to_unorm: F,
    out: &mut alloc::vec::Vec<(u64, usize)>,
) {
    let mut base = 0usize;
    let (chunks, rem) = items.as_chunks::<4>();
    for chunk in chunks {
        let p0 = to_unorm(&chunk[0]);
        let p1 = to_unorm(&chunk[1]);
        let p2 = to_unorm(&chunk[2]);
        let p3 = to_unorm(&chunk[3]);
        let codes = morton_encode_u64_unorm_x4_scalar(p0, p1, p2, p3);
        out.extend_from_slice(&[
            (codes[0], base),
            (codes[1], base + 1),
            (codes[2], base + 2),
            (codes[3], base + 3),
        ]);
        base += 4;
    }
    for item in rem {
        out.push((morton_encode_u64_unorm(to_unorm(item)), base));
        base += 1;
    }
}

#[cfg(all(
    feature = "alloc",
    target_arch = "x86_64",
    any(feature = "std", target_feature = "avx2")
))]
#[target_feature(enable = "avx2")]
unsafe fn encode_u64_unorm_indexed_avx2<T, F: FnMut(&T) -> Vector>(
    items: &[T],
    mut to_unorm: F,
    out: &mut alloc::vec::Vec<(u64, usize)>,
) {
    let mut base = 0usize;
    let (chunks, rem) = items.as_chunks::<4>();
    for chunk in chunks {
        let p0 = to_unorm(&chunk[0]);
        let p1 = to_unorm(&chunk[1]);
        let p2 = to_unorm(&chunk[2]);
        let p3 = to_unorm(&chunk[3]);
        let codes = morton_encode_u64_unorm_x4_avx2(p0, p1, p2, p3);
        out.extend_from_slice(&[
            (codes[0], base),
            (codes[1], base + 1),
            (codes[2], base + 2),
            (codes[3], base + 3),
        ]);
        base += 4;
    }
    for item in rem {
        out.push((morton_encode_u64_unorm(to_unorm(item)), base));
        base += 1;
    }
}

/// Batch-encode `(morton_code, original_index)` pairs for sorting while preserving
/// exact stable tie-breaking order via the unique original index.
#[cfg(feature = "alloc")]
pub(crate) fn encode_u64_unorm_indexed<T, F: FnMut(&T) -> Vector>(
    items: &[T],
    to_unorm: F,
    out: &mut alloc::vec::Vec<(u64, usize)>,
) {
    out.clear();
    out.reserve(items.len());

    #[cfg(all(target_arch = "x86_64", target_feature = "avx2"))]
    {
        // SAFETY: `avx2` is enabled at compile time.
        unsafe { encode_u64_unorm_indexed_avx2(items, to_unorm, out) };
        return;
    }

    #[cfg(all(target_arch = "x86_64", not(target_feature = "avx2"), feature = "std"))]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: `avx2` availability was verified at runtime above.
            unsafe { encode_u64_unorm_indexed_avx2(items, to_unorm, out) };
            return;
        }
    }

    encode_u64_unorm_indexed_scalar(items, to_unorm, out);
}

#[cfg(test)]
mod tests {
    use super::*;
    use alloc::vec;
    use alloc::vec::Vec;

    fn ref_morton_encode_u64(x: u32, y: u32, z: u32) -> u64 {
        let mut code = 0u64;
        for i in 0..21u32 {
            code |= (((x >> i) & 1) as u64) << (3 * i);
            code |= (((y >> i) & 1) as u64) << (3 * i + 1);
            code |= (((z >> i) & 1) as u64) << (3 * i + 2);
        }
        code
    }

    fn make_vec(x: Real, y: Real, #[allow(unused_variables)] z: Real) -> Vector {
        #[cfg(feature = "dim2")]
        {
            Vector::new(x, y)
        }
        #[cfg(feature = "dim3")]
        {
            Vector::new(x, y, z)
        }
    }

    fn test_points(n: usize) -> Vec<Vector> {
        let mut pts = Vec::with_capacity(n);
        let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
        let special = [
            make_vec(0.0, 0.0, 0.0),
            make_vec(1.0, 0.0, 0.0),
            make_vec(0.0, 1.0, 0.0),
            make_vec(0.0, 0.0, 1.0),
            make_vec(1.0, 1.0, 1.0),
            make_vec(0.5, 0.25, 0.75),
            make_vec(-0.5, 2.5, Real::NAN),
            make_vec(Real::INFINITY, Real::NEG_INFINITY, 0.999999),
            make_vec(-0.0, 1023.9999, 1024.0),
            make_vec(1024.0, 1023.5, 2048.5),
            make_vec(0.125, 1024.001, 0.25),
            make_vec(0.125, 0.25, 1024.001),
            make_vec(1e20, 0.5, 0.5),
            make_vec(0.5, 1e20, 0.5),
        ];
        for i in 0..n {
            if i < special.len() {
                pts.push(special[i]);
            } else {
                let mut next = || {
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    ((state >> 40) as Real) / ((1u32 << 24) as Real)
                };
                pts.push(make_vec(next(), next(), next()));
            }
        }
        pts
    }

    #[test]
    fn split_by_3_and_encode_match_bit_reference() {
        let samples = [
            0u32,
            1,
            2,
            3,
            0x55555,
            0xaaaaa,
            0x15_5555,
            0x0a_aaaa,
            0x1f_ffff,
            0x20_0000, // bit 21 masked off
            0x3f_ffff, // bit 21 masked off
            u32::MAX,
        ];
        for &x in &samples {
            for &y in &samples {
                for &z in &samples {
                    assert_eq!(morton_encode_u64(x, y, z), ref_morton_encode_u64(x, y, z));
                }
            }
        }
    }

    #[test]
    fn batch_encode_matches_scalar_all_remainders() {
        let all_pts = test_points(1027);
        let expected: Vec<u64> = all_pts
            .iter()
            .map(|&p| morton_encode_u64_unorm(p))
            .collect();

        // Check every length 0..=17 (empty, tail-only, exact multiples, non-multiples) and 1027.
        for len in (0..=17).chain(core::iter::once(1027)) {
            let pts = &all_pts[..len];
            let mut out = vec![0u64; len];
            morton_encode_u64_unorm_batch(pts, &mut out);
            assert_eq!(out, expected[..len], "batch mismatch at len={len}");

            let mut out_scalar = vec![0u64; len];
            morton_encode_u64_unorm_batch_scalar(pts, &mut out_scalar);
            assert_eq!(
                out_scalar,
                expected[..len],
                "4-way scalar mismatch at len={len}"
            );

            #[cfg(feature = "alloc")]
            {
                let mut indexed = Vec::new();
                encode_u64_unorm_indexed(pts, |&p| p, &mut indexed);
                assert_eq!(indexed.len(), len);
                for (idx, &(code, orig_idx)) in indexed.iter().enumerate() {
                    assert_eq!(orig_idx, idx);
                    assert_eq!(
                        code, expected[idx],
                        "indexed mismatch at len={len}, idx={idx}"
                    );
                }

                let mut indexed_scalar = Vec::new();
                encode_u64_unorm_indexed_scalar(pts, |&p| p, &mut indexed_scalar);
                assert_eq!(indexed_scalar, indexed);
            }
        }
    }

    #[test]
    #[cfg_attr(feature = "f64", expect(clippy::unnecessary_cast))]
    fn unit_axis_bit_order_matches_reference() {
        let unit = (1.0 / UNORM_SCALE) as Real;
        assert_eq!(morton_encode_u64_unorm(make_vec(unit, 0.0, 0.0)), 1);
        assert_eq!(morton_encode_u64_unorm(make_vec(0.0, unit, 0.0)), 2);
        #[cfg(feature = "dim3")]
        assert_eq!(morton_encode_u64_unorm(make_vec(0.0, 0.0, unit)), 4);
    }
}
