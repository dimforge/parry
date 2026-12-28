use crate::mass_properties::MassProperties;
#[cfg(feature = "dim3")]
use crate::math::Matrix;
#[cfg(all(feature = "dim3", feature = "alloc"))]
use crate::math::VectorExt;
use crate::math::{ComplexField, Real, RealField, Vector};
#[cfg(all(feature = "dim2", feature = "alloc"))]
use crate::shape::RoundConvexPolygon;
#[cfg(all(feature = "dim3", feature = "alloc"))]
use crate::shape::RoundConvexPolyhedron;
#[cfg(feature = "dim3")]
use crate::shape::{RoundCone, RoundCylinder};
use crate::shape::{RoundCuboid, RoundTriangle, Shape};

// Clamps reciprocal-normalized length scales into [4 * MIN_POSITIVE, 0.25 * MAX]
// so `1.0 / scale` is always finite and normal, preventing `0.0 * inf = NaN` on subnormals.
#[inline]
fn clamp_recip_scale(scale: Real) -> Real {
    scale.clamp(4.0 * Real::MIN_POSITIVE, 0.25 * Real::MAX)
}

#[cfg(any(feature = "dim2", feature = "alloc"))]
#[inline]
fn power_of_two_scale(raw_scale: Real) -> Real {
    let clamped = clamp_recip_scale(raw_scale);
    ComplexField::exp2(ComplexField::floor(ComplexField::log2(clamped)))
}

// Evaluates theta - sin(theta) without subtractive cancellation for small positive angles.
#[cfg(feature = "dim3")]
#[inline]
fn angle_minus_sin(theta: Real) -> Real {
    if theta < 1.0e-2 {
        let t2 = theta * theta;
        theta * t2 * ((1.0 / 6.0) - t2 * ((1.0 / 120.0) - t2 * (1.0 / 5040.0)))
    } else {
        theta - ComplexField::sin(theta)
    }
}

// Error-free product: `a * b == p + e` exactly (Dekker), barring underflow.
#[cfg(all(feature = "dim3", feature = "alloc"))]
#[inline]
fn two_prod(a: Real, b: Real) -> (Real, Real) {
    #[cfg(feature = "f32")]
    const SPLIT: Real = 4097.0; // 2^12 + 1
    #[cfg(feature = "f64")]
    const SPLIT: Real = 134_217_729.0; // 2^27 + 1
    let split = |x: Real| {
        let t = SPLIT * x;
        let hi = t - (t - x);
        (hi, x - hi)
    };
    let p = a * b;
    let (ah, al) = split(a);
    let (bh, bl) = split(b);
    (p, ((ah * bh - p) + ah * bl + al * bh) + al * bl)
}

// Error-free sum: `a + b == s + e` exactly (Knuth).
#[cfg(all(feature = "dim3", feature = "alloc"))]
#[inline]
fn two_sum(a: Real, b: Real) -> (Real, Real) {
    let s = a + b;
    let bb = s - a;
    (s, (a - (s - bb)) + (b - bb))
}

// Evaluates `basis^T * ((a - b) * scale)` with compensated arithmetic.
//
// On a slender body, rounding `a - b` or the rotation at `EPSILON * length` is a large
// relative error on coordinates of the size of its width. `scale` must be a power of two
// bringing `a - b` to O(1).
#[cfg(all(feature = "dim3", feature = "alloc"))]
fn rotated_difference(basis: &Matrix, a: Vector, b: Vector, scale: Real) -> Vector {
    let (dx, ex) = two_sum(a.x, -b.x);
    let (dy, ey) = two_sum(a.y, -b.y);
    let (dz, ez) = two_sum(a.z, -b.z);
    let hi = Vector::new(dx, dy, dz) * scale;
    let lo = Vector::new(ex, ey, ez) * scale;
    let dot = |axis: Vector| {
        let (px, qx) = two_prod(axis.x, hi.x);
        let (py, qy) = two_prod(axis.y, hi.y);
        let (pz, qz) = two_prod(axis.z, hi.z);
        let (s, r0) = two_sum(px, py);
        let (s, r1) = two_sum(s, pz);
        s + (r0 + r1 + qx + qy + qz + axis.dot(lo))
    };
    Vector::new(dot(basis.x_axis), dot(basis.y_axis), dot(basis.z_axis))
}

// Disk integrals without the common factor π. The axial coordinate is measured
// from the center of the end face, with positive y pointing into the shape.
#[cfg(feature = "dim3")]
struct End {
    volume: Real, // ∫ q² dy, where q is the disk radius
    first: Real,  // ∫ y q² dy
    second: Real, // ∫ y² q² dy
    fourth: Real, // ∫ q⁴ dy
}

// On the rounded end, y = b t and q = r + b sqrt(1 - t²), for -1 ≤ t ≤ s.
// The side normal has radial and axial components c and s at the join.
#[cfg(feature = "dim3")]
fn rounded_end(r: Real, b: Real, s: Real, c: Real, angle: Real) -> End {
    let r2 = r * r;
    let b2 = b * b;
    let c2 = c * c;
    let c4 = c2 * c2;

    // A_n = ∫_{-1}^s (1 - t²)^(n/2) dt. For s < 0, factor u = 1 + s = c² / (1 - s)
    // and β = atan2(c, -s) so grazing caps (s -> -1) evaluate with positive polynomials.
    let (a0, a1, a2, a3, a4, a0_m_a2, a1_m_a3, a2_m_a4) = if s >= 0.0 {
        let a0 = 1.0 + s;
        let a1 = (Real::frac_pi_2() + angle + s * c) * 0.5;
        let a2 = (s * c2 + 2.0 * a0) / 3.0;
        let a3 = (s * c2 * c + 3.0 * a1) / 4.0;
        let a4 = (s * c4 + 4.0 * a2) / 5.0;
        (a0, a1, a2, a3, a4, a0 - a2, a1 - a3, a2 - a4)
    } else {
        let ns = -s;
        let u = c2 / (1.0 + ns);
        let u2 = u * u;
        let a0 = u;
        let a2 = u2 * (2.0 + ns) / 3.0;
        let a4 = (u2 * u) * (8.0 + 9.0 * ns + 3.0 * ns * ns) / 15.0;
        let a0_m_a2 = u * (3.0 - 2.0 * u - ns * u) / 3.0;
        let a2_m_a4 = u2 * (2.0 + 4.0 * ns + 6.0 * ns * ns + 3.0 * ns * ns * ns) / 15.0;

        let beta = RealField::atan2(c, ns);
        let (a1, a3, a1_m_a3) = if beta < 1.0e-2 {
            let bt2 = beta * beta;
            let bt3 = bt2 * beta;
            let a1 = bt3 * ((1.0 / 3.0) - bt2 * ((1.0 / 15.0) - bt2 * (2.0 / 315.0)));
            let a3 = (bt3 * bt2) * ((1.0 / 5.0) - bt2 * ((1.0 / 7.0) - bt2 * (2.0 / 45.0)));
            let a1_m_a3 = bt3 * ((1.0 / 3.0) - bt2 * ((4.0 / 15.0) - bt2 * (4.0 / 35.0)));
            (a1, a3, a1_m_a3)
        } else {
            let a1 = (beta - ns * c) * 0.5;
            let a3 = (3.0 * a1 - ns * c2 * c) * 0.25;
            (a1, a3, a1 - a3)
        };
        (a0, a1, a2, a3, a4, a0_m_a2, a1_m_a3, a2_m_a4)
    };

    // Inserting t or t² into A_n gives -c^(n+2)/(n+2) or A_n - A_{n+2}.
    End {
        volume: b * (r2 * a0 + 2.0 * r * b * a1 + b2 * a2),
        first: -b2 * c2 * (r2 * 0.5 + 2.0 * r * b * c / 3.0 + b2 * c2 * 0.25),
        second: b2 * b * (r2 * a0_m_a2 + 2.0 * r * b * a1_m_a3 + b2 * a2_m_a4),
        fourth: b
            * (r2 * r2 * a0
                + 4.0 * r2 * r * b * a1
                + 6.0 * r2 * b2 * a2
                + 4.0 * r * b2 * b * a3
                + b2 * b2 * a4),
    }
}

#[cfg(feature = "dim3")]
fn rounded_frustum(density: Real, h: Real, bottom: Real, top: Real, b: Real) -> MassProperties {
    let height = 2.0 * h;
    let delta = bottom - top;
    let (s, c, angle, first) = if delta == 0.0 {
        (0.0, 1.0, 0.0, 0.0)
    } else {
        let length = ComplexField::hypot(height, delta);
        let c = height / length;
        let angle = RealField::atan2(delta, height);

        // Collect the first moment about the origin by powers of b before
        // evaluating it. Subtracting nearly equal end moments can reverse the
        // sign of the centroid near the capsule limit. Each coefficient below
        // has the sign of delta for nonnegative radii and height.
        let sum = bottom + top;
        let f0 = (h * delta) * (h * sum / 3.0);
        let f1 = h * delta * (sum + length / 3.0);
        let f2 = h * (delta * Real::frac_pi_2() + sum * angle);
        let f3 = (2.0 / 3.0) * (delta * c);
        let first = -(f0 + b * (f1 + b * (f2 + b * f3)));
        (delta / length, c, angle, first)
    };
    let lower = rounded_end(bottom, b, s, c, angle);
    let upper = rounded_end(top, b, -s, c, -angle);

    // Offsetting the side translates both ends by (bc, bs). In the middle
    // section y = bs + ht and q = m - dt, where -1 ≤ t ≤ 1.
    let shift = b * s;
    let m = (bottom + top) * 0.5 + b * c;
    let d = delta * 0.5;
    let m2 = m * m;
    let d2 = d * d;
    let side_volume = height * (m2 + d2 / 3.0);
    // Orthogonal Legendre expansion of ∫_{-1}^1 (bs + ht)² (m - dt)² h dt ≥ 0.
    let c0 = shift * m - h * d / 3.0;
    let c1 = h * m - shift * d;
    let c2 = (-2.0 / 3.0) * h * d;
    let side_second_shifted = height * (c0 * c0 + (c1 * c1) / 3.0 + (c2 * c2) / 5.0);
    let side_fourth = height * (m2 * m2 + 2.0 * m2 * d2 + d2 * d2 / 5.0);

    // Reflect the upper end and translate all three sections to the local origin.
    let volume = side_volume + lower.volume + upper.volume;
    let second =
        side_second_shifted + lower.second + upper.second + h * h * (lower.volume + upper.volume)
            - height * (lower.first + upper.first);
    let fourth = side_fourth + lower.fourth + upper.fourth;

    // A disk contributes q²/2 per unit mass about Y and q²/4 about a diameter.
    // A positive border can still yield zero volume through underflow.
    let y = if volume == 0.0 { 0.0 } else { first / volume };
    let scale = Real::pi() * density;
    let axial = scale * (fourth * 0.5);
    let transverse = scale * (second - y * first + fourth * 0.25);
    MassProperties::new(
        Vector::new(0.0, y, 0.0),
        scale * volume,
        Vector::new(transverse, axial, transverse),
    )
}

#[cfg(feature = "dim2")]
#[derive(Default, Copy, Clone)]
struct Moments2 {
    area: Real,
    first: Vector,
    second: Real,
}

#[cfg(feature = "dim2")]
impl Moments2 {
    fn into_mass_properties(self, density: Real, ref_pt: Vector, scale: Real) -> MassProperties {
        if self.area <= 0.0 || scale <= 0.0 {
            return MassProperties::new(ref_pt, 0.0, 0.0);
        }
        let com_rel = self.first / self.area;
        let inertia = (self.second - com_rel.dot(self.first)).max(0.0);
        let s2 = scale * scale;
        MassProperties::new(
            ref_pt + com_rel * scale,
            self.area * s2 * density,
            inertia * s2 * s2 * density,
        )
    }

    fn add_point_rel(&mut self, p: Vector, b: Real) {
        let b2 = b * b;
        let area = Real::pi() * b2;
        self.area += area;
        self.first += p * area;
        self.second += area * (p.length_squared() + 0.5 * b2);
    }

    fn add_segment_rel(&mut self, p0: Vector, p1: Vector, b: Real) {
        let d = p1 - p0;
        let len = ComplexField::hypot(d.x, d.y);
        if len == 0.0 {
            self.add_point_rel(p0, b);
            return;
        }
        let t = d / len;
        let mid = (p0 + p1) * 0.5;
        let b2 = b * b;

        let rect_area = 2.0 * b * len;
        self.area += rect_area;
        self.first += mid * rect_area;
        self.second += rect_area * (mid.length_squared() + (len * len + 4.0 * b2) / 12.0);

        let semi_area = 0.5 * Real::pi() * b2;
        let c_off = (4.0 * b) / (3.0 * Real::pi());
        for (v, dir) in [(p0, -t), (p1, t)] {
            let com = v + dir * c_off;
            self.area += semi_area;
            self.first += com * semi_area;
            self.second += semi_area * (0.5 * b2 + v.length_squared() + 2.0 * c_off * v.dot(dir));
        }
    }

    fn add_triangle_rel(&mut self, p0: Vector, p1: Vector, p2: Vector, cross: Real) {
        if cross <= 0.0 {
            return;
        }
        let area = 0.5 * cross;
        let com = (p0 + p1 + p2) / 3.0;
        self.area += area;
        self.first += com * area;
        let sum_sq = p0.length_squared()
            + p1.length_squared()
            + p2.length_squared()
            + p0.dot(p1)
            + p1.dot(p2)
            + p2.dot(p0);
        self.second += (area / 6.0) * sum_sq;
    }

    fn add_edge_strip_rel(&mut self, p0: Vector, p1: Vector, n: Vector, b: Real) {
        let d = p1 - p0;
        let len = ComplexField::hypot(d.x, d.y);
        if len == 0.0 {
            return;
        }
        let area = len * b;
        let com = (p0 + p1) * 0.5 + n * (0.5 * b);
        self.area += area;
        self.first += com * area;
        self.second += area * (com.length_squared() + (len * len + b * b) / 12.0);
    }

    fn add_sector_rel(&mut self, v: Vector, n_prev: Vector, n_curr: Vector, b: Real) {
        let sin_a = n_prev.perp_dot(n_curr).max(0.0);
        let cos_a = n_prev.dot(n_curr);
        let alpha = RealField::atan2(sin_a, cos_a);
        if alpha <= 0.0 {
            return;
        }
        let b2 = b * b;
        let area = 0.5 * alpha * b2;
        let (half_sin, half_cos) = ComplexField::sin_cos(0.5 * alpha);
        let t_prev = Vector::new(-n_prev.y, n_prev.x);
        let u = n_prev * half_cos + t_prev * half_sin;
        let first_wrt_v = u * ((2.0 / 3.0) * b2 * b * half_sin);
        self.area += area;
        self.first += v * area + first_wrt_v;
        self.second += 0.5 * area * b2 + area * v.length_squared() + 2.0 * v.dot(first_wrt_v);
    }
}

#[cfg(feature = "dim2")]
fn round_ccw_polygon_moments(
    points: &[Vector],
    normals: &[Vector],
    b: Real,
    density: Real,
) -> MassProperties {
    let n = points.len();
    let ref_pt = crate::utils::center(points);
    // Choose a translation-invariant power-of-two scale from edge vectors and `b`
    // so rescaling is exact in IEEE-754 significands while still preventing underflow.
    let mut max_edge: Real = 0.0;
    for i in 0..n {
        let d = (points[(i + 1) % n] - points[i]).abs().max_element();
        max_edge = max_edge.max(d);
    }
    if max_edge == 0.0 {
        let mut props = MassProperties::from_ball(density, b);
        props.local_com = ref_pt;
        return props;
    }
    let raw_scale = b.max(max_edge);
    if raw_scale <= 0.0 {
        return MassProperties::new(ref_pt, 0.0, 0.0);
    }
    let scale = if raw_scale < 1.0e-6 || raw_scale > 1.0e6 {
        power_of_two_scale(raw_scale)
    } else {
        1.0
    };
    let inv_s = 1.0 / scale;
    let bs = b * inv_s;
    let mut m = Moments2::default();

    let p0 = (points[0] - ref_pt) * inv_s;
    for i in 1..(n - 1) {
        // Compute edge offsets before shifting to ref_pt so far translations
        // cannot collapse short edges, while normalizing by scale to avoid underflow.
        let ei = (points[i] - points[0]) * inv_s;
        let ej = (points[i + 1] - points[0]) * inv_s;
        let cross = ei.perp_dot(ej);
        m.add_triangle_rel(
            p0,
            (points[i] - ref_pt) * inv_s,
            (points[i + 1] - ref_pt) * inv_s,
            cross,
        );
    }
    for i in 0..n {
        let next = (i + 1) % n;
        let prev = if i == 0 { n - 1 } else { i - 1 };
        let vi = (points[i] - ref_pt) * inv_s;
        let vj = (points[next] - ref_pt) * inv_s;
        m.add_edge_strip_rel(vi, vj, normals[i], bs);
        m.add_sector_rel(vi, normals[prev], normals[i], bs);
    }
    m.into_mass_properties(density, ref_pt, scale)
}

#[cfg(all(feature = "dim3", feature = "alloc"))]
#[derive(Copy, Clone)]
struct Moments3 {
    volume: Real,
    first: Vector,
    cov: Matrix,
}

#[cfg(all(feature = "dim3", feature = "alloc"))]
impl Default for Moments3 {
    fn default() -> Self {
        Self {
            volume: 0.0,
            first: Vector::ZERO,
            cov: Matrix::ZERO,
        }
    }
}

#[cfg(all(feature = "dim3", feature = "alloc"))]
impl Moments3 {
    #[inline]
    fn add_centered(&mut self, vol: Real, com: Vector, cov_com: Matrix) {
        self.volume += vol;
        self.first += com * vol;
        self.cov += cov_com + com.kronecker(com) * vol;
    }

    #[inline]
    fn add_anchored(&mut self, vol: Real, v: Vector, first_v: Vector, cov_v: Matrix) {
        self.volume += vol;
        self.first += v * vol + first_v;
        let vf = v.kronecker(first_v);
        self.cov += cov_v + vf + vf.transpose() + v.kronecker(v) * vol;
    }

    // Two-sided cyclic Jacobi eigensolver for a 3x3 symmetric positive semi-definite
    // inertia matrix. Unlike trigonometric cubic root formulas (`q + 2 p cos(φ)`),
    // plane Givens rotations never add the trace `q` to small eigenvalues, preserving
    // extreme aspect-ratio roll inertia (`I_roll / I_pitch ~ 1e-10` in f32).
    fn jacobi_eigen_3x3(mat: Matrix) -> (Vector, Matrix) {
        let mut a = [
            [mat.x_axis.x, mat.y_axis.x, mat.z_axis.x],
            [mat.x_axis.y, mat.y_axis.y, mat.z_axis.y],
            [mat.x_axis.z, mat.y_axis.z, mat.z_axis.z],
        ];
        let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

        for _ in 0..8 {
            let mut max_off: Real = 0.0;
            for &(p, q) in &[(0usize, 1usize), (0, 2), (1, 2)] {
                let apq = a[p][q];
                let abs_apq = apq.abs();
                if abs_apq <= 0.0 {
                    continue;
                }
                max_off = max_off.max(abs_apq);
                let app = a[p][p];
                let aqq = a[q][q];
                if abs_apq <= Real::EPSILON * 0.125 * (app.abs() + aqq.abs()) {
                    a[p][q] = 0.0;
                    a[q][p] = 0.0;
                    continue;
                }
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + ComplexField::hypot(1.0, tau))
                } else {
                    -1.0 / (-tau + ComplexField::hypot(1.0, tau))
                };
                let c = 1.0 / ComplexField::hypot(1.0, t);
                let s = t * c;

                a[p][p] = app - t * apq;
                a[q][q] = aqq + t * apq;
                a[p][q] = 0.0;
                a[q][p] = 0.0;

                let r = 3 - p - q;
                let arp = a[r][p];
                let arq = a[r][q];
                a[r][p] = c * arp - s * arq;
                a[p][r] = a[r][p];
                a[r][q] = s * arp + c * arq;
                a[q][r] = a[r][q];

                for row in &mut v {
                    let vip = row[p];
                    let viq = row[q];
                    row[p] = c * vip - s * viq;
                    row[q] = s * vip + c * viq;
                }
            }
            if max_off == 0.0 {
                break;
            }
        }

        let evals = Vector::new(a[0][0].max(0.0), a[1][1].max(0.0), a[2][2].max(0.0));
        let mut evecs = Matrix::from_cols(
            Vector::new(v[0][0], v[1][0], v[2][0]),
            Vector::new(v[0][1], v[1][1], v[2][1]),
            Vector::new(v[0][2], v[1][2], v[2][2]),
        );
        // Re-orthonormalize columns in f32 so 8 Jacobi sweeps + Rotation::from_mat3
        // do not accumulate O(10 * EPSILON) drift in reconstruct_inertia_matrix().
        if let Some(e0) = evecs.x_axis.try_normalize() {
            evecs.x_axis = e0;
            let e1_raw = evecs.y_axis - e0 * evecs.y_axis.dot(e0);
            if let Some(e1) = e1_raw.try_normalize() {
                evecs.y_axis = e1;
                evecs.z_axis = e0.cross(e1);
            }
        }
        if evecs.determinant() < 0.0 {
            evecs.z_axis = -evecs.z_axis;
        }
        (evals, evecs)
    }

    fn into_mass_properties(
        self,
        density: Real,
        ref_pt: Vector,
        basis: crate::math::Rotation,
        length_scale: Real,
    ) -> MassProperties {
        if self.volume <= 0.0 || length_scale <= 0.0 {
            return MassProperties::new(ref_pt, 0.0, Vector::ZERO);
        }
        let com_rel = self.first / self.volume;
        let cov_com = self.cov - com_rel.kronecker(self.first);
        // Sum the two transverse moments directly for slender bodies.
        let mut inertia = -cov_com;
        inertia.x_axis.x = cov_com.y_axis.y + cov_com.z_axis.z;
        inertia.y_axis.y = cov_com.x_axis.x + cov_com.z_axis.z;
        inertia.z_axis.z = cov_com.x_axis.x + cov_com.y_axis.y;

        let scale = inertia.x_axis.x.max(inertia.y_axis.y).max(inertia.z_axis.z);
        let s2 = length_scale * length_scale;
        let s3 = s2 * length_scale;
        let mass = self.volume * s3 * density;
        let com = ref_pt + basis * (com_rel * length_scale);
        if scale <= 0.0 || density == 0.0 {
            return MassProperties::new(com, mass, Vector::ZERO);
        }
        let (eig_vals, eig_vecs) = Self::jacobi_eigen_3x3(inertia / scale);
        let local_rot = crate::math::Rotation::from_mat3(&eig_vecs).normalize();
        MassProperties::with_principal_inertia_frame(
            com,
            mass,
            eig_vals * (scale * (s3 * s2) * density),
            (basis * local_rot).normalize(),
        )
    }

    #[cfg(feature = "alloc")]
    fn add_tetrahedron_rel(
        &mut self,
        c_tri: Vector,
        da: Vector,
        db: Vector,
        dc: Vector,
        cr: Vector,
    ) {
        let vol = c_tri.dot(cr) / 6.0;
        self.volume += vol;
        self.first += c_tri * (vol * 0.75);
        // Separating triangle centroid `c_tri` from zero-mean vertex offsets `(da, db, dc)`
        // avoids adding O(L) axial coordinates to O(w) transverse cap offsets before squaring.
        self.cov += c_tri.kronecker(c_tri) * (vol * 0.6)
            + (da.kronecker(da) + db.kronecker(db) + dc.kronecker(dc)) * (vol * 0.05);
    }

    #[cfg(feature = "alloc")]
    fn add_triangle_prism_rel(
        &mut self,
        c_tri: Vector,
        da: Vector,
        db: Vector,
        dc: Vector,
        area: Real,
        n: Vector,
        height: Real,
    ) {
        if area == 0.0 || height == 0.0 {
            return;
        }
        let vol = area * height;
        let com = c_tri + n * (0.5 * height);
        let cov_2d_unit = (da.kronecker(da) + db.kronecker(db) + dc.kronecker(dc)) / 12.0;
        let cov_com = (cov_2d_unit + n.kronecker(n) * (height * height / 12.0)) * vol;
        self.add_centered(vol, com, cov_com);
    }

    // Cylindrical sector of radius `b` centered on `mid` along unit axis `e` of length `len`,
    // spanning angle `theta` with outward unit bisector `u` and `half_sin = sin(theta / 2)`.
    #[cfg(feature = "alloc")]
    fn add_edge_wedge_rel(
        &mut self,
        mid: Vector,
        e: Vector,
        len: Real,
        theta: Real,
        half_sin: Real,
        u: Vector,
        b: Real,
    ) {
        if theta <= 0.0 || len == 0.0 {
            return;
        }
        let w = e.cross(u);

        let b2 = b * b;
        let vol = 0.5 * theta * b2 * len;
        let first_mid = u * (len * (2.0 / 3.0) * b2 * b * half_sin);

        let c_ee = vol * (len * len / 12.0);
        let b4_8 = len * (b2 * b2 * 0.125);
        let c_uu = b4_8 * (theta + ComplexField::sin(theta));
        let c_ww = b4_8 * angle_minus_sin(theta);
        let cov_mid = e.kronecker(e) * c_ee + u.kronecker(u) * c_uu + w.kronecker(w) * c_ww;

        self.add_anchored(vol, mid, first_mid, cov_mid);
    }

    // Spherical triangle sector of radius `b` centered at `v` with CCW unit vertices (u0, u1, u2).
    // Bisects any obtuse great-circle arc (dot < 0) so 1 + pa·pb ≥ 1 everywhere in the rational
    // surface-divergence tensor J_ab = ((pa + pb) ⊗ (pa × pb)) / (1 + pa·pb).
    fn add_spherical_triangle_rel(
        &mut self,
        v: Vector,
        u0: Vector,
        u1: Vector,
        u2: Vector,
        b: Real,
    ) {
        let d01 = u0.dot(u1);
        let d12 = u1.dot(u2);
        let d20 = u2.dot(u0);
        let min_dot = d01.min(d12).min(d20);
        if min_dot < 0.0 {
            let (a, b_v, c) = if d01 <= d12 && d01 <= d20 {
                (u0, u1, u2)
            } else if d12 <= d20 {
                (u1, u2, u0)
            } else {
                (u2, u0, u1)
            };
            let cross = a.cross(b_v);
            let c_max = cross.abs().max_element();
            let mid = if c_max <= 0.0 {
                // Exact antipodal arc (b_v == -a): bisect along the half-lune containing `c`.
                let lune = c.cross(a);
                let l_max = lune.abs().max_element();
                if l_max <= 0.0 {
                    return;
                }
                let Some(mid) = (lune / l_max).try_normalize() else {
                    return;
                };
                mid
            } else {
                let cs = cross / c_max;
                let cs_len = cs.length();
                let sin_p = c_max * cs_len;
                let phi = RealField::atan2(sin_p, a.dot(b_v));
                let m = cs / cs_len;
                let t_a = m.cross(a);
                let (hs, hc) = ComplexField::sin_cos(0.5 * phi);
                let raw_mid = a * hc + t_a * hs;
                let m_max = raw_mid.abs().max_element();
                if m_max <= 0.0 {
                    return;
                }
                let Some(mid) = (raw_mid / m_max).try_normalize() else {
                    return;
                };
                mid
            };
            self.add_spherical_triangle_rel(v, a, mid, c, b);
            self.add_spherical_triangle_rel(v, mid, b_v, c, b);
            return;
        }

        let det = u0.dot(u1.cross(u2));
        if det <= 0.0 {
            return;
        }
        let omega = 2.0 * RealField::atan2(det, 1.0 + d01 + d12 + d20);
        if omega <= 0.0 {
            return;
        }

        let b2 = b * b;
        let b3 = b2 * b;
        let b4 = b2 * b2;
        let vol = (b3 / 3.0) * omega;

        let mut first_unit = Vector::ZERO;
        let mut j_mat = Matrix::ZERO;
        for (pa, pb, cos_p) in [(u0, u1, d01), (u1, u2, d12), (u2, u0, d20)] {
            let cross = pa.cross(pb);
            let sin_p = ComplexField::hypot(ComplexField::hypot(cross.x, cross.y), cross.z);
            let phi_over_sin = if sin_p < 1.0e-2 {
                let s2 = sin_p * sin_p;
                1.0 + s2 * ((1.0 / 6.0) + s2 * ((3.0 / 40.0) + s2 * (5.0 / 112.0)))
            } else {
                RealField::atan2(sin_p, cos_p) / sin_p
            };
            first_unit += cross * (0.5 * phi_over_sin);
            j_mat += (pa + pb).kronecker(cross) / (1.0 + cos_p);
        }

        let j_sym = (j_mat + j_mat.transpose()) * 0.5;
        let second_ang = (Matrix::from_diagonal(Vector::splat(omega)) + j_sym) / 3.0;
        self.add_anchored(
            vol,
            v,
            first_unit * (0.25 * b4),
            second_ang * (0.2 * b4 * b),
        );
    }
}

impl MassProperties {
    #[cfg(feature = "dim3")]
    fn capsule_segment_mass_properties(
        density: Real,
        a_pt: Vector,
        b_end: Vector,
        b: Real,
    ) -> Self {
        let d = b_end - a_pt;
        let base_len = ComplexField::hypot(ComplexField::hypot(d.x, d.y), d.z);
        if base_len == 0.0 {
            let mut props = Self::from_ball(density, b);
            props.local_com = a_pt;
            return props;
        }
        if b.max(base_len) <= 0.0 {
            return Self::new(a_pt.midpoint(b_end), 0.0, Vector::ZERO);
        }
        let scale = clamp_recip_scale(b.max(base_len));
        let inv_s = 1.0 / scale;
        let h_s = 0.5 * base_len * inv_s;
        let r_s = b * inv_s;
        let (cyl_vol, cyl_unit_i) = Self::cylinder_y_volume_unit_inertia(h_s, r_s);
        let (ball_vol, ball_unit_i) = Self::ball_volume_unit_angular_inertia(r_s);
        let vol_s = cyl_vol + ball_vol;
        let mut i_s = cyl_unit_i * cyl_vol + ball_unit_i * ball_vol;
        let len_s = 2.0 * h_s;
        let extra = (len_s * len_s * 0.25 + len_s * r_s * 3.0 / 8.0) * ball_vol;
        i_s.x += extra;
        i_s.z += extra;

        let mut dir = d / base_len;
        if dir.y < 0.0 {
            dir = -dir;
        }
        let frame = if dir.is_finite() {
            crate::math::Rotation::from_rotation_arc(Vector::Y, dir.normalize_or(Vector::Y))
        } else {
            crate::math::Rotation::IDENTITY
        };
        let s2 = scale * scale;
        let s3 = s2 * scale;
        Self::with_principal_inertia_frame(
            a_pt.midpoint(b_end),
            vol_s * s3 * density,
            i_s * (s3 * s2) * density,
            frame,
        )
    }

    #[cfg(feature = "dim3")]
    pub(crate) fn from_round_cone(density: Real, shape: &RoundCone) -> Self {
        let h = shape.inner_shape.half_height.abs();
        let r = shape.inner_shape.radius.abs();
        if shape.border_radius <= 0.0 {
            return Self::from_cone(density, h, r);
        }
        // A zero-height cone is a disk, with identical rims on both sides.
        let top = if h == 0.0 { r } else { 0.0 };
        rounded_frustum(density, h, r, top, shape.border_radius)
    }

    #[cfg(feature = "dim3")]
    pub(crate) fn from_round_cylinder(density: Real, shape: &RoundCylinder) -> Self {
        let h = shape.inner_shape.half_height.abs();
        let r = shape.inner_shape.radius.abs();
        if shape.border_radius <= 0.0 {
            return Self::from_cylinder(density, h, r);
        }
        rounded_frustum(density, h, r, r, shape.border_radius)
    }

    pub(crate) fn from_round_cuboid(density: Real, shape: &RoundCuboid) -> Self {
        let a = shape.inner_shape.half_extents.abs();
        let b = shape.border_radius;
        if b <= 0.0 {
            return Self::from_cuboid(density, a);
        }

        #[cfg(feature = "dim2")]
        {
            let (ax, ay) = (a.x, a.y);
            let b2 = b * b;
            let pi = Real::pi();

            let area_box = 4.0 * ax * ay;
            let area_x_slabs = 4.0 * b * ay;
            let area_y_slabs = 4.0 * b * ax;
            let area_corners = pi * b2;
            let area = area_box + area_x_slabs + area_y_slabs + area_corners;

            let cx_slab = ax + 0.5 * b;
            let cy_slab = ay + 0.5 * b;
            let second = area_box * ((ax * ax + ay * ay) / 3.0)
                + area_x_slabs * (cx_slab * cx_slab + b2 / 12.0 + ay * ay / 3.0)
                + area_y_slabs * (cy_slab * cy_slab + b2 / 12.0 + ax * ax / 3.0)
                + area_corners * (ax * ax + ay * ay + 0.5 * b2)
                + (8.0 / 3.0) * (ax + ay) * b2 * b;

            Self::new(Vector::ZERO, area * density, second * density)
        }

        #[cfg(feature = "dim3")]
        {
            let (ax, ay, az) = (a.x, a.y, a.z);
            let (ax2, ay2, az2) = (ax * ax, ay * ay, az * az);
            let b2 = b * b;
            let b3 = b2 * b;
            let pi = Real::pi();

            let v_box = 8.0 * ax * ay * az;
            let mut sx = v_box * (ax2 / 3.0);
            let mut sy = v_box * (ay2 / 3.0);
            let mut sz = v_box * (az2 / 3.0);

            let v_fx = 8.0 * b * ay * az;
            let cx = ax + 0.5 * b;
            sx += v_fx * (cx * cx + b2 / 12.0);
            sy += v_fx * (ay2 / 3.0);
            sz += v_fx * (az2 / 3.0);

            let v_fy = 8.0 * b * ax * az;
            let cy = ay + 0.5 * b;
            sx += v_fy * (ax2 / 3.0);
            sy += v_fy * (cy * cy + b2 / 12.0);
            sz += v_fy * (az2 / 3.0);

            let v_fz = 8.0 * b * ax * ay;
            let cz = az + 0.5 * b;
            sx += v_fz * (ax2 / 3.0);
            sy += v_fz * (ay2 / 3.0);
            sz += v_fz * (cz * cz + b2 / 12.0);

            let v_ex = 2.0 * ax * pi * b2;
            sx += v_ex * (ax2 / 3.0);
            sy += v_ex * (ay2 + 0.25 * b2) + (16.0 / 3.0) * ax * ay * b3;
            sz += v_ex * (az2 + 0.25 * b2) + (16.0 / 3.0) * ax * az * b3;

            let v_ey = 2.0 * ay * pi * b2;
            sy += v_ey * (ay2 / 3.0);
            sx += v_ey * (ax2 + 0.25 * b2) + (16.0 / 3.0) * ay * ax * b3;
            sz += v_ey * (az2 + 0.25 * b2) + (16.0 / 3.0) * ay * az * b3;

            let v_ez = 2.0 * az * pi * b2;
            sz += v_ez * (az2 / 3.0);
            sx += v_ez * (ax2 + 0.25 * b2) + (16.0 / 3.0) * az * ax * b3;
            sy += v_ez * (ay2 + 0.25 * b2) + (16.0 / 3.0) * az * ay * b3;

            let v_sp = (4.0 / 3.0) * pi * b3;
            let b4 = b2 * b2;
            sx += v_sp * (ax2 + 0.2 * b2) + pi * ax * b4;
            sy += v_sp * (ay2 + 0.2 * b2) + pi * ay * b4;
            sz += v_sp * (az2 + 0.2 * b2) + pi * az * b4;

            let volume = v_box + v_fx + v_fy + v_fz + v_ex + v_ey + v_ez + v_sp;
            let inertia = Vector::new(sy + sz, sx + sz, sx + sy) * density;
            Self::new(Vector::ZERO, volume * density, inertia)
        }
    }

    pub(crate) fn from_round_triangle(density: Real, shape: &RoundTriangle) -> Self {
        let tri = &shape.inner_shape;
        let b = shape.border_radius;
        if b <= 0.0 {
            return tri.mass_properties(density);
        }

        #[cfg(feature = "dim2")]
        {
            let (p0, mut p1, mut p2) = (tri.a, tri.b, tri.c);
            let d01 = p1 - p0;
            let d12 = p2 - p1;
            let d20 = p0 - p2;
            let l01 = ComplexField::hypot(d01.x, d01.y);
            let l12 = ComplexField::hypot(d12.x, d12.y);
            let l20 = ComplexField::hypot(d20.x, d20.y);
            let max_l = l01.max(l12).max(l20);

            if max_l == 0.0 {
                let mut props = Self::from_ball(density, b);
                props.local_com = p0;
                return props;
            }

            let stadium_fallback = move || {
                let (end_a, end_b) = if l01 >= l12 && l01 >= l20 {
                    (p0, p1)
                } else if l12 >= l20 {
                    (p1, p2)
                } else {
                    (p2, p0)
                };
                let mid = end_a.midpoint(end_b);
                let scale = clamp_recip_scale(b.max(max_l));
                let inv_s = 1.0 / scale;
                let mut m = Moments2::default();
                m.add_segment_rel((end_a - mid) * inv_s, (end_b - mid) * inv_s, b * inv_s);
                m.into_mass_properties(density, mid, scale)
            };

            let inv_l = 1.0 / clamp_recip_scale(max_l);
            let cross_scaled = (d01 * inv_l).perp_dot((p2 - p0) * inv_l);
            if cross_scaled == 0.0 {
                return stadium_fallback();
            }

            if cross_scaled < 0.0 {
                core::mem::swap(&mut p1, &mut p2);
            }
            let pts = [p0, p1, p2];
            let unit_normal = |a: Vector, b_pt: Vector| -> Option<Vector> {
                let ab = b_pt - a;
                let mx = ab.abs().max_element();
                if mx == 0.0 {
                    return None;
                }
                Vector::new(ab.y / mx, -ab.x / mx).try_normalize()
            };
            let (Some(n0), Some(n1), Some(n2)) = (
                unit_normal(pts[0], pts[1]),
                unit_normal(pts[1], pts[2]),
                unit_normal(pts[2], pts[0]),
            ) else {
                return stadium_fallback();
            };
            round_ccw_polygon_moments(&pts, &[n0, n1, n2], b, density)
        }

        #[cfg(feature = "dim3")]
        {
            let (p0, p1, p2) = (tri.a, tri.b, tri.c);
            let norm3 = |v: Vector| ComplexField::hypot(ComplexField::hypot(v.x, v.y), v.z);
            let l01 = norm3(p1 - p0);
            let l12 = norm3(p2 - p1);
            let l20 = norm3(p0 - p2);
            let max_l = l01.max(l12).max(l20);

            if max_l == 0.0 {
                let mut props = Self::from_ball(density, b);
                props.local_com = p0;
                return props;
            }

            // Use the longest edge as the base. A small nonzero altitude can
            // dominate the volume when the border is even thinner.
            let (a, b_pt, c, len) = if l01 >= l12 && l01 >= l20 {
                (p0, p1, p2, l01)
            } else if l12 >= l20 {
                (p1, p2, p0, l12)
            } else {
                (p2, p0, p1, l20)
            };

            let capsule_fallback = |a_pt: Vector, b_end: Vector| -> Self {
                Self::capsule_segment_mass_properties(density, a_pt, b_end, b)
            };

            let t1 = (b_pt - a) / len;
            let ca_s = (c - a) / len;
            let cb_s = (c - b_pt) / len;
            let cross_s = ca_s.cross(cb_s);
            let cross_s_len = norm3(cross_s);
            let scale = clamp_recip_scale(b.max(len));
            let inv_s = 1.0 / scale;
            let bs = b * inv_s;
            let len_s = len * inv_s;
            if cross_s_len * len_s <= Real::EPSILON * bs {
                return capsule_fallback(a, b_pt);
            }

            // The plane normal is a principal axis. Work relative to a vertex
            // in dimensionless coordinates normalized by `scale = max(len, b)`.
            let n = cross_s / cross_s_len;
            // Cancellation in a nearly collinear cross product may leave
            // a component along the base. Re-orthogonalize the frame.
            let t2_raw = n.cross(t1);
            let t2_max = t2_raw.abs().max_element();
            if t2_max <= 0.0 {
                return capsule_fallback(a, b_pt);
            }
            let Some(t2) = (t2_raw / t2_max).try_normalize() else {
                return capsule_fallback(a, b_pt);
            };
            let n = t1.cross(t2);
            let x = ca_s.dot(t1) * len_s;
            let height = cross_s_len * len_s;
            let cx = (len_s + x) / 3.0;
            let cy = height / 3.0;
            let w0 = [-cx, -cy];
            let w1 = [len_s - cx, -cy];
            let w2 = [x - cx, height - cy];

            let area = 0.5 * len_s * height;
            let b2 = bs * bs;
            let b3 = b2 * bs;
            let b4 = b2 * b2;
            let b5 = b4 * bs;
            let pi = Real::pi();

            // 1. Interior prism of height 2*bs centered at (0, 0).
            let v_prism = 2.0 * area * bs;
            let mut vol = v_prism;
            let mut fu = 0.0;
            let mut fv = 0.0;
            let scale_prism = v_prism / 12.0;
            let mut c11 = scale_prism * (w0[0] * w0[0] + w1[0] * w1[0] + w2[0] * w2[0]);
            let mut c12 = scale_prism * (w0[0] * w0[1] + w1[0] * w1[1] + w2[0] * w2[1]);
            let mut c22 = scale_prism * (w0[1] * w0[1] + w1[1] * w1[1] + w2[1] * w2[1]);

            // 2. Three half-cylinders along CCW 2D edges.
            let verts = [w0, w1, w2];
            let mut edge_normals: [[Real; 2]; 3] = [[0.0; 2]; 3];
            let mut perim = 0.0;
            for k in 0..3 {
                let wa = verts[k];
                let wb = verts[(k + 1) % 3];
                let (du, dv) = match k {
                    0 => (len_s, 0.0),
                    1 => (cb_s.dot(t1) * len_s, height),
                    _ => (-x, -height),
                };
                let elen = ComplexField::hypot(du, dv);
                perim += elen;
                let eu = du / elen;
                let ev = dv / elen;
                let mu = ev;
                let mv = -eu;
                edge_normals[k] = [mu, mv];

                let vk = 0.5 * pi * b2 * elen;
                let mid_u = 0.5 * (wa[0] + wb[0]);
                let mid_v = 0.5 * (wa[1] + wb[1]);
                let f_rel = (2.0 / 3.0) * b3 * elen;
                let fru = mu * f_rel;
                let frv = mv * f_rel;

                vol += vk;
                fu += vk * mid_u + fru;
                fv += vk * mid_v + frv;

                let c_ee = vk * (elen * elen / 12.0);
                let c_mm = 0.125 * pi * b4 * elen;
                c11 += c_ee * eu * eu + c_mm * mu * mu + 2.0 * mid_u * fru + vk * mid_u * mid_u;
                c12 += c_ee * eu * ev
                    + c_mm * mu * mv
                    + mid_u * frv
                    + mid_v * fru
                    + vk * mid_u * mid_v;
                c22 += c_ee * ev * ev + c_mm * mv * mv + 2.0 * mid_v * frv + vk * mid_v * mid_v;
            }

            // 3. Three spherical lunes at vertices.
            let b5_2_15 = (2.0 / 15.0) * b5;
            for k in 0..3 {
                let prev = if k == 0 { 2 } else { k - 1 };
                let mp = edge_normals[prev];
                let mc = edge_normals[k];
                let sin_a = (mp[0] * mc[1] - mp[1] * mc[0]).max(0.0);
                let cos_a = mp[0] * mc[0] + mp[1] * mc[1];
                let alpha = RealField::atan2(sin_a, cos_a);
                if alpha > 0.0 {
                    let (hs, hc) = ComplexField::sin_cos(0.5 * alpha);
                    let uu = mp[0] * hc - mp[1] * hs;
                    let uv = mp[1] * hc + mp[0] * hs;
                    let wu = -uv;
                    let wv = uu;

                    let vk = (2.0 / 3.0) * alpha * b3;
                    let f_rel = 0.25 * pi * b4 * hs;
                    let fru = uu * f_rel;
                    let frv = uv * f_rel;
                    let wk = verts[k];

                    vol += vk;
                    fu += vk * wk[0] + fru;
                    fv += vk * wk[1] + frv;

                    let c_uu = b5_2_15 * (alpha + ComplexField::sin(alpha));
                    let c_ww = b5_2_15 * angle_minus_sin(alpha);
                    c11 += c_uu * uu * uu + c_ww * wu * wu + 2.0 * wk[0] * fru + vk * wk[0] * wk[0];
                    c12 += c_uu * uu * uv
                        + c_ww * wu * wv
                        + wk[0] * frv
                        + wk[1] * fru
                        + vk * wk[0] * wk[1];
                    c22 += c_uu * uv * uv + c_ww * wv * wv + 2.0 * wk[1] * frv + vk * wk[1] * wk[1];
                }
            }

            if vol <= 0.0 {
                return Self::new(a + (t1 * cx + t2 * cy) * scale, 0.0, Vector::ZERO);
            }
            let cu = fu / vol;
            let cv = fv / vol;
            c11 -= cu * fu;
            c12 -= cu * fv;
            c22 -= cv * fv;
            let c33 = (2.0 / 3.0) * area * b3 + 0.125 * pi * perim * b4 + (4.0 / 15.0) * pi * b5;

            let mu = 0.5 * (c11 + c22);
            let delta = 0.5 * (c11 - c22);
            let rad = ComplexField::hypot(delta, c12);
            let lam1 = (mu + rad).max(0.0);
            let lam2 = if lam1 > 0.0 {
                ((c11 / lam1) * c22 - (c12 / lam1) * c12).max(0.0)
            } else {
                0.0
            };

            let phi = 0.5 * RealField::atan2(c12, delta);
            let (sp, cp) = ComplexField::sin_cos(phi);
            let e1 = t1 * cp + t2 * sp;
            let e2 = t2 * cp - t1 * sp;
            let frame = crate::math::Rotation::from_mat3(&Matrix::from_cols(e1, e2, n)).normalize();

            let s2 = scale * scale;
            let s3 = s2 * scale;
            let local_com = a + (t1 * (cx + cu) + t2 * (cy + cv)) * scale;
            let principal = Vector::new(lam2 + c33, lam1 + c33, c11 + c22) * (s3 * s2) * density;
            Self::with_principal_inertia_frame(local_com, vol * s3 * density, principal, frame)
        }
    }

    #[cfg(all(feature = "dim2", feature = "alloc"))]
    pub(crate) fn from_round_convex_polygon(density: Real, shape: &RoundConvexPolygon) -> Self {
        let poly = &shape.inner_shape;
        let b = shape.border_radius;
        if b <= 0.0 {
            return poly.mass_properties(density);
        }
        let points = poly.points();
        let normals = poly.normals();
        if points.len() < 3 || points.len() != normals.len() {
            return poly.mass_properties(density);
        }
        round_ccw_polygon_moments(points, normals, b, density)
    }

    #[cfg(all(feature = "dim3", feature = "alloc"))]
    pub(crate) fn from_round_convex_polyhedron(
        density: Real,
        shape: &RoundConvexPolyhedron,
    ) -> Self {
        use alloc::vec::Vec;

        let poly = &shape.inner_shape;
        let b = shape.border_radius;
        if b <= 0.0 {
            return poly.mass_properties(density);
        }

        let points = poly.points();
        let faces = poly.faces();
        let edges = poly.edges();
        let verts_adj_face = poly.vertices_adj_to_face();
        let vertices = poly.vertices();

        if points.is_empty() || faces.is_empty() {
            return Self::new(Vector::ZERO, 0.0, Vector::ZERO);
        }

        let ref_pt = crate::utils::center(points);

        // Build an intrinsic right-handed orthonormal frame aligned with the
        // polyhedron's principal span around `ref_pt` so off-axis slender bodies
        // do not cancel transverse roll inertia in world-axis covariance entries.
        // Choose `axis0` from the normalized covariance tensor `∑ (p_i - ref_pt)⊗(p_i - ref_pt)`
        // via power iteration rather than a single corner vertex, which is tilted by O(w / L)
        // on a slender rod and leaks O((w/L)^2 * I_pitch) into I_roll.
        let mut max_span: Real = 0.0;
        for &pt in points {
            max_span = max_span.max((pt - ref_pt).abs().max_element());
        }
        if max_span == 0.0 {
            let mut props = Self::from_ball(density, b);
            props.local_com = ref_pt;
            return props;
        }
        let mut axis0 = Vector::X;
        let mut axis1;
        {
            let inv_span = 1.0 / clamp_recip_scale(max_span);
            let mut p_cov = Matrix::ZERO;
            let mut best_d0: Real = 0.0;
            for &pt in points {
                let d = (pt - ref_pt) * inv_span;
                p_cov += d.kronecker(d);
                let len = d.length();
                if len > best_d0 {
                    axis0 = d / len;
                    best_d0 = len;
                }
            }
            for _ in 0..8 {
                let next = p_cov * axis0;
                let n_max = next.abs().max_element();
                if n_max <= 0.0 {
                    break;
                }
                if let Some(u) = (next / n_max).try_normalize() {
                    axis0 = u;
                } else {
                    break;
                }
            }
            axis1 = axis0.any_orthonormal_vector();
            let t1 = axis1;
            let t2 = axis0.cross(t1);
            let c11 = t1.dot(p_cov * t1);
            let c12 = t1.dot(p_cov * t2);
            let c22 = t2.dot(p_cov * t2);
            if c11 + c22 > 0.0 {
                let phi = 0.5 * RealField::atan2(2.0 * c12, c11 - c22);
                let (sp, cp) = ComplexField::sin_cos(phi);
                if let Some(u1) = (t1 * cp + t2 * sp).try_normalize() {
                    axis1 = u1;
                }
            }
        }
        let axis2 = axis0.cross(axis1);
        let basis =
            crate::math::Rotation::from_mat3(&Matrix::from_cols(axis0, axis1, axis2)).normalize();
        let rot_mat = Matrix::from_quat(basis);
        let to_local = |v: Vector| rot_mat.transpose() * v;

        let face_normals: Vec<Vector> = faces.iter().map(|face| to_local(face.normal)).collect();

        let raw_scale = b.max(max_span);
        if raw_scale <= 0.0 {
            return Self::new(ref_pt, 0.0, Vector::ZERO);
        }
        let length_scale = power_of_two_scale(raw_scale);
        let inv_scale = 1.0 / length_scale;
        let b_scaled = b * inv_scale;
        let pts_local: Vec<Vector> = points
            .iter()
            .map(|&pt| rotated_difference(&rot_mat, pt, ref_pt, inv_scale))
            .collect();

        // If subnormal vertex quantization collapsed all points onto a 1D line segment,
        // `P ⊕ B_b` is the exact capsule spanning `[p_min, p_max]`.
        let mut min_x_idx = 0usize;
        let mut max_x_idx = 0usize;
        let mut max_transverse: Real = 0.0;
        for (idx, &p) in pts_local.iter().enumerate() {
            if p.x < pts_local[min_x_idx].x {
                min_x_idx = idx;
            }
            if p.x > pts_local[max_x_idx].x {
                max_x_idx = idx;
            }
            max_transverse = max_transverse.max(p.y.abs().max(p.z.abs()));
        }
        if max_transverse == 0.0 {
            return Self::capsule_segment_mass_properties(
                density,
                points[min_x_idx],
                points[max_x_idx],
                b,
            );
        }

        #[derive(Copy, Clone)]
        struct EdgeFrame {
            f0: usize,
            f1: usize,
            e: Vector,
            len: Real,
            theta: Real,
            half_sin: Real,
            u: Vector,
        }

        let mut edge_frames: Vec<Option<EdgeFrame>> = Vec::with_capacity(edges.len());
        let mut has_collapsed_active_edge = false;
        for edge in edges {
            if edge.is_deleted() {
                edge_frames.push(None);
                continue;
            }
            let f0 = edge.faces[0] as usize;
            let f1 = edge.faces[1] as usize;
            if f0 == f1 || f0 >= faces.len() || f1 >= faces.len() {
                edge_frames.push(None);
                continue;
            }
            let wa = points[edge.vertices[0] as usize];
            let wb = points[edge.vertices[1] as usize];
            // Subtract world vertices before rotating into the local frame so nearby
            // vertices across a slender cross-section stay Sterbenz-exact.
            let d = rotated_difference(&rot_mat, wb, wa, inv_scale);
            let d_max = d.abs().max_element();
            if d_max <= 0.0 {
                has_collapsed_active_edge = true;
                edge_frames.push(None);
                continue;
            }
            let ds = d / d_max;
            let ds_len = ds.length();
            let len = d_max * ds_len;
            let e = ds / ds_len;

            let n0 = face_normals[f0];
            let n1 = face_normals[f1];
            let r0_raw = n0 - e * n0.dot(e);
            let r0_max = r0_raw.abs().max_element();
            let Some(r0) = (if r0_max > 0.0 {
                (r0_raw / r0_max).try_normalize()
            } else {
                None
            }) else {
                edge_frames.push(None);
                continue;
            };
            let r1_raw = n1 - e * n1.dot(e);
            let r1_max = r1_raw.abs().max_element();
            let r1 = (if r1_max > 0.0 {
                (r1_raw / r1_max).try_normalize()
            } else {
                None
            })
            .unwrap_or(r0);

            // vertices[0] -> vertices[1] runs CCW around faces[0].normal,
            // so e × r0 always points outward from faces[0] toward faces[1].
            let t0 = e.cross(r0);
            let cos_t = r0.dot(r1).clamp(-1.0, 1.0);
            let sin_t = if cos_t >= 0.0 {
                t0.dot(r1 - r0).max(0.0)
            } else {
                t0.dot(r1 + r0).max(0.0)
            };
            let theta = RealField::atan2(sin_t, cos_t);
            let (half_sin, half_cos) = ComplexField::sin_cos(0.5 * theta);
            let u = r0 * half_cos + t0 * half_sin;
            edge_frames.push(Some(EdgeFrame {
                f0,
                f1,
                e,
                len,
                theta,
                half_sin,
                u,
            }));
        }

        // If subnormal coordinate underflow collapsed active edges on a hull of diameter
        // `<= (EPSILON / 16) * b`, `B(ref_pt, b) ⊆ P ⊕ B_b ⊆ B(ref_pt, b + √3 * max_span)`
        // guarantees `Ball(b)` at `ref_pt` is accurate to < 0.35 ULP while avoiding broken topology.
        if has_collapsed_active_edge && max_span <= Real::EPSILON * 0.0625 * b {
            let mut props = Self::from_ball(density, b);
            props.local_com = ref_pt;
            return props;
        }

        let mut inner = Moments3::default();
        let mut border = Moments3::default();

        for (fid, face) in faces.iter().enumerate() {
            let start = face.first_vertex_or_edge as usize;
            let count = face.num_vertices_or_edges as usize;
            if count < 3 {
                continue;
            }
            let i0 = verts_adj_face[start] as usize;
            let w0 = points[i0];
            let p0 = pts_local[i0];
            let n = face_normals[fid];
            for k in 1..(count - 1) {
                let i1 = verts_adj_face[start + k] as usize;
                let i2 = verts_adj_face[start + k + 1] as usize;
                let w1 = points[i1];
                let w2 = points[i2];
                // Subtract all three world edges before rotating and omit the longest edge
                // from the cross product so slender faces never cross two nearly-parallel O(L) diagonals.
                let d01 = rotated_difference(&rot_mat, w1, w0, inv_scale);
                let d12 = rotated_difference(&rot_mat, w2, w1, inv_scale);
                let d20 = rotated_difference(&rot_mat, w0, w2, inv_scale);
                let l01 = d01.length_squared();
                let l12 = d12.length_squared();
                let l20 = d20.length_squared();
                let cr = if l20 >= l01 && l20 >= l12 {
                    d01.cross(d12)
                } else if l01 >= l12 {
                    d12.cross(d20)
                } else {
                    d20.cross(d01)
                };
                let area = 0.5 * ComplexField::hypot(ComplexField::hypot(cr.x, cr.y), cr.z);
                let c_tri = (p0 + pts_local[i1] + pts_local[i2]) / 3.0;
                let da = (d20 - d01) / 3.0;
                let db = (d01 - d12) / 3.0;
                let dc = (d12 - d20) / 3.0;
                inner.add_tetrahedron_rel(c_tri, da, db, dc, cr);
                border.add_triangle_prism_rel(c_tri, da, db, dc, area, n, b_scaled);
            }
        }

        let mut m = Moments3 {
            volume: inner.volume + border.volume,
            first: inner.first + border.first,
            cov: inner.cov + border.cov,
        };

        // Collect directed CCW face-to-face transitions around each vertex as we
        // integrate active edge wedges. Around vertices[0], the edge runs outward
        // so moving CCW around the vertex crosses from f1 to f0; around vertices[1],
        // it crosses from f0 to f1.
        let mut vert_transitions: Vec<Vec<(usize, usize, Vector)>> =
            alloc::vec![Vec::new(); vertices.len()];

        for (eid, edge) in edges.iter().enumerate() {
            let Some(ef) = edge_frames[eid] else {
                continue;
            };
            let v0_idx = edge.vertices[0] as usize;
            let v1_idx = edge.vertices[1] as usize;
            let p0 = pts_local[v0_idx];
            let p1 = pts_local[v1_idx];
            m.add_edge_wedge_rel(
                (p0 + p1) * 0.5,
                ef.e,
                ef.len,
                ef.theta,
                ef.half_sin,
                ef.u,
                b_scaled,
            );

            vert_transitions[v0_idx].push((ef.f1, ef.f0, ef.u));
            vert_transitions[v1_idx].push((ef.f0, ef.f1, ef.u));
        }

        // Tile each vertex's spherical Gauss-map polygon by ordering its active edge
        // transitions into a CCW cycle and interleaving edge bisectors `u` with
        // destination face normals `n_to`. This uniformly handles general valence >= 3
        // vertices, valence-2 merged-face lunes, partially merged asymmetric hulls,
        // and subnormal-anisotropic wafers whose top/bottom normals collapsed to ±Z.
        let mut ordered = Vec::new();
        let mut chain = Vec::new();
        for (vid, transitions) in vert_transitions.iter_mut().enumerate() {
            while transitions.len() >= 2 {
                ordered.clear();
                let first = transitions.swap_remove(0);
                let start_face = first.0;
                ordered.push(first);
                while !transitions.is_empty() {
                    let last_to = ordered.last().unwrap().1;
                    if last_to == start_face {
                        break;
                    }
                    if let Some(pos) = transitions.iter().position(|t| t.0 == last_to) {
                        ordered.push(transitions.swap_remove(pos));
                    } else {
                        break;
                    }
                }
                if ordered.len() < 2 {
                    continue;
                }

                chain.clear();
                for &(f_from, f_to, u_mid) in &ordered {
                    let n_from = face_normals[f_from];
                    let n_to = face_normals[f_to];
                    // Only insert the edge bisector `u_mid` when `n_from` and `n_to`
                    // are nearly antipodal (lune edge) so general corners triangulate
                    // with minimal spherical triangles without antipodal arcs.
                    if n_from.dot(n_to) < -0.5 {
                        chain.push(u_mid);
                    }
                    if chain
                        .last()
                        .is_none_or(|&prev| prev.dot(n_to) < 1.0 - Real::EPSILON)
                    {
                        chain.push(n_to);
                    }
                }
                if chain.len() >= 2
                    && chain.first().unwrap().dot(*chain.last().unwrap()) >= 1.0 - Real::EPSILON
                {
                    let _ = chain.pop();
                }
                let v = pts_local[vid];
                if chain.len() == 3 {
                    m.add_spherical_triangle_rel(v, chain[0], chain[1], chain[2], b_scaled);
                } else if chain.len() > 3 {
                    let sum_dir = chain
                        .iter()
                        .copied()
                        .fold(Vector::ZERO, |acc, dir| acc + dir);
                    let s_max = sum_dir.abs().max_element();
                    let center = if s_max > 0.0 {
                        (sum_dir / s_max).try_normalize().unwrap_or(chain[0])
                    } else {
                        chain[0].cross(chain[1]).try_normalize().unwrap_or(chain[0])
                    };
                    for idx in 0..chain.len() {
                        m.add_spherical_triangle_rel(
                            v,
                            center,
                            chain[idx],
                            chain[(idx + 1) % chain.len()],
                            b_scaled,
                        );
                    }
                }
            }
        }

        m.into_mass_properties(density, ref_pt, basis, length_scale)
    }
}

#[cfg(test)]
#[cfg_attr(feature = "f64", expect(clippy::unnecessary_cast))]
mod tests {
    use crate::mass_properties::MassProperties;
    use crate::math::{Real, Vector};
    #[cfg(feature = "dim3")]
    use crate::shape::{Cone, Cylinder, RoundCone, RoundCylinder};
    #[cfg(all(feature = "dim2", feature = "alloc"))]
    use crate::shape::{ConvexPolygon, RoundConvexPolygon};
    #[cfg(all(feature = "dim3", feature = "alloc"))]
    use crate::shape::{ConvexPolyhedron, RoundConvexPolyhedron};
    use crate::shape::{Cuboid, RoundCuboid, RoundTriangle, Shape, Triangle};

    #[test]
    fn thin_triangle_retains_interior() {
        let h = Real::EPSILON;
        let r = h * 0.125;
        let props = RoundTriangle {
            inner_shape: Triangle::new(Vector::ZERO, Vector::X, Vector::X * 0.25 + Vector::Y * h),
            border_radius: r,
        }
        .mass_properties(1.0);
        // Perimeter differs from 2 only at second order in h.
        let pi = core::f64::consts::PI as Real;
        #[cfg(feature = "dim2")]
        let expected = h * 0.5 + 2.0 * r + pi * r * r;
        #[cfg(feature = "dim3")]
        let expected = r * (h + pi * r * (1.0 + 4.0 * r / 3.0));
        assert!((props.mass() / expected - 1.0).abs() < 16.0 * Real::EPSILON);
    }

    #[test]
    fn triangle_inertia_is_translation_invariant() {
        let offset = Vector::splat(1.0 / Real::EPSILON);
        let props = |o| {
            RoundTriangle {
                inner_shape: Triangle::new(o, o + Vector::X * 4.0, o + Vector::Y * 2.0),
                border_radius: 0.25,
            }
            .mass_properties(1.0)
        };
        let a = props(Vector::ZERO);
        let b = props(offset);
        assert_eq!(a.mass(), b.mass());
        #[cfg(feature = "dim3")]
        assert_eq!(
            a.reconstruct_inertia_matrix(),
            b.reconstruct_inertia_matrix()
        );
        #[cfg(feature = "dim2")]
        assert!((a.principal_inertia() / b.principal_inertia() - 1.0).abs() < 16.0 * Real::EPSILON);
    }

    #[cfg(all(feature = "dim2", feature = "alloc"))]
    #[test]
    fn reflected_polygon_matches_triangle() {
        let pts = [Vector::ZERO, Vector::new(2.0, 0.4), Vector::new(0.3, 1.0)];
        let poly = ConvexPolygon::from_convex_hull(&pts).unwrap();
        assert!(poly.clone().scaled(Vector::X).is_none());
        for scale in [Vector::new(-2.0, 0.5), Vector::new(-2.0, -0.5)] {
            let hull = poly.clone().scaled(scale).unwrap();
            for (i, n) in hull.normals().iter().enumerate() {
                let d = hull.points()[(i + 1) % 3] - hull.points()[i];
                assert!(d.normalize().perp_dot(*n) < -1.0 + 8.0 * Real::EPSILON);
            }
            let a = RoundConvexPolygon {
                inner_shape: hull,
                border_radius: 0.3,
            }
            .mass_properties(1.4);
            let [x, y, z] = pts.map(|p| p * scale);
            let b = RoundTriangle {
                inner_shape: Triangle::new(x, y, z),
                border_radius: 0.3,
            }
            .mass_properties(1.4);
            assert!((a.mass() / b.mass() - 1.0).abs() < 16.0 * Real::EPSILON);
            assert!((a.local_com - b.local_com).length() < 16.0 * Real::EPSILON);
            assert!(
                (a.principal_inertia() / b.principal_inertia() - 1.0).abs() < 16.0 * Real::EPSILON
            );
        }
    }

    #[cfg(feature = "dim3")]
    #[test]
    fn triangle_inertia_scales_as_fifth_power() {
        let props = |s: Real| {
            RoundTriangle {
                inner_shape: Triangle::new(Vector::ZERO, Vector::X * s, Vector::Y * s),
                border_radius: 0.25 * s,
            }
            .mass_properties(1.0)
            .principal_inertia()
        };
        #[cfg(feature = "f32")]
        let large = 1.0e6;
        #[cfg(feature = "f64")]
        let large = 1.0e50;
        for s in [large, 1.0 / large] {
            let ratio = props(s) / (s * s * s * s * s) / props(1.0);
            assert!((ratio - Vector::ONE).abs().max_element() < 32.0 * Real::EPSILON);
        }
    }

    // 16-point Gauss-Legendre nodes and weights on [-1, 1].
    const GL16_X: [f64; 16] = [
        -0.9894009349916499,
        -0.9445750230732326,
        -0.8656312023878318,
        -0.755404408355003,
        -0.6178762444026438,
        -0.4580167776572274,
        -0.2816035507792589,
        -0.0950125098376374,
        0.0950125098376374,
        0.2816035507792589,
        0.4580167776572274,
        0.6178762444026438,
        0.755404408355003,
        0.8656312023878318,
        0.9445750230732326,
        0.9894009349916499,
    ];
    const GL16_W: [f64; 16] = [
        0.0271524594117541,
        0.0622535239386479,
        0.0951585116824928,
        0.1246289712555339,
        0.1495959888165767,
        0.1691565193950025,
        0.1826034150449236,
        0.1894506104550685,
        0.1894506104550685,
        0.1826034150449236,
        0.1691565193950025,
        0.1495959888165767,
        0.1246289712555339,
        0.0951585116824928,
        0.0622535239386479,
        0.0271524594117541,
    ];

    // True 16 * Real::EPSILON tolerance (3.5527e-15 in f64, 1.9073e-6 in f32).
    #[inline]
    fn eps16() -> f64 {
        16.0 * Real::EPSILON as f64
    }

    #[derive(Default, Copy, Clone)]
    struct Kahan {
        sum: f64,
        c: f64,
    }

    impl Kahan {
        #[inline]
        fn add(&mut self, x: f64) {
            let y = x - self.c;
            let t = self.sum + y;
            self.c = (t - self.sum) - y;
            self.sum = t;
        }
    }

    #[cfg(feature = "dim3")]
    mod dim3_tests {
        use super::*;
        use crate::math::{ComplexField, Matrix, Rotation};

        fn mat_max_diff(a: Matrix, b: Matrix) -> f64 {
            let d = (a - b).abs();
            d.x_axis
                .max_element()
                .max(d.y_axis.max_element())
                .max(d.z_axis.max_element()) as f64
        }

        // Exact piecewise Gauss-Legendre disk quadrature of RoundCone / RoundCylinder in f64.
        fn quadrature_rev_gl(h: Real, r: Real, b: Real, density: Real, cone: bool) -> [f64; 4] {
            let (h, r, b, rho) = (h as f64, r as f64, b as f64, density as f64);
            let top = if cone && h > 0.0 { 0.0 } else { r };
            let delta = r - top;
            let height = 2.0 * h;
            let (s, c) = if delta == 0.0 {
                (0.0, 1.0)
            } else {
                let len = height.hypot(delta);
                (delta / len, height / len)
            };
            let alpha = s.asin();

            let mut mass = 0.0;
            let mut first = 0.0;
            let mut axial = 0.0;
            let mut second_y = 0.0;

            let mut accum_disk = |y: f64, q: f64, dy: f64| {
                let dm = core::f64::consts::PI * rho * q * q * dy;
                mass += dm;
                first += y * dm;
                axial += 0.5 * q * q * dm;
                second_y += (y * y + 0.25 * q * q) * dm;
            };

            // Lower cap: θ ∈ [-π/2, α], y = -h + b sin θ, q = r + b cos θ.
            if b > 0.0 {
                let a0 = -0.5 * core::f64::consts::PI;
                let a1 = alpha;
                for i in 0..16 {
                    let th = 0.5 * (a0 + a1) + 0.5 * (a1 - a0) * GL16_X[i];
                    let w = 0.5 * (a1 - a0) * GL16_W[i];
                    let (st, ct) = th.sin_cos();
                    accum_disk(-h + b * st, r + b * ct, b * ct * w);
                }
            }
            // Flank: u ∈ [-h, h], y = u + b s, q = ((r + top)/2 - (delta / 2) (u / h)) + b c.
            if h > 0.0 {
                for i in 0..16 {
                    let t = GL16_X[i];
                    let dy = h * GL16_W[i];
                    let y = h * t + b * s;
                    let q = 0.5 * (r + top) - 0.5 * delta * t + b * c;
                    accum_disk(y, q, dy);
                }
            }
            // Upper cap: θ ∈ [α, π/2], y = h + b sin θ, q = top + b cos θ.
            if b > 0.0 {
                let a0 = alpha;
                let a1 = 0.5 * core::f64::consts::PI;
                for i in 0..16 {
                    let th = 0.5 * (a0 + a1) + 0.5 * (a1 - a0) * GL16_X[i];
                    let w = 0.5 * (a1 - a0) * GL16_W[i];
                    let (st, ct) = th.sin_cos();
                    accum_disk(h + b * st, top + b * ct, b * ct * w);
                }
            }

            [mass, first / mass, axial, second_y - first * first / mass]
        }

        // Unsplit 32,768-point midpoint quadrature from parry#498 (independent of join locations).
        fn quadrature_unsplit(h: Real, r: Real, b: Real, density: Real, cone: bool) -> [f64; 4] {
            let (h, r, b) = (h as f64, r as f64, b as f64);
            let k = if cone && h > 0.0 { r / (2.0 * h) } else { 0.0 };
            let offset = b * k / ComplexField::sqrt(1.0 + k * k);
            let (mut mass, mut first, mut axial, mut transverse) = (0.0, 0.0, 0.0, 0.0);
            const N: usize = 32_768;
            for i in 0..N {
                let t = (2 * i + 1) as f64 / N as f64 - 1.0;
                let y = (h + b) * t * (3.0 - t * t) * 0.5;
                let dy = (h + b) * 3.0 * (1.0 - t * t) / N as f64;
                let u = (y - offset).clamp(-h, h);
                let radius =
                    r - k * (u + h) + ComplexField::sqrt((b * b - (y - u) * (y - u)).max(0.0));
                let dm = core::f64::consts::PI * density as f64 * radius * radius * dy;
                mass += dm;
                first += y * dm;
                axial += radius * radius * dm * 0.5;
                transverse += (y * y + radius * radius * 0.25) * dm;
            }
            [mass, first / mass, axial, transverse - first * first / mass]
        }

        fn check(h: Real, r: Real, b: Real, density: Real, cone: bool) {
            let cone_shape = RoundCone {
                inner_shape: Cone::new(h, r),
                border_radius: b,
            };
            let cylinder = RoundCylinder {
                inner_shape: Cylinder::new(h, r),
                border_radius: b,
            };
            let shape: &dyn Shape = if cone { &cone_shape } else { &cylinder };
            let props = shape.mass_properties(density);
            let inertia = props.principal_inertia();

            // 1. True 16 * Real::EPSILON check against piecewise Gauss-Legendre quadrature.
            let [mass, y, axial, transverse] = quadrature_rev_gl(h, r, b, density, cone);
            let tol = eps16();
            assert_relative_eq!(props.mass() as f64, mass, max_relative = tol);
            assert_relative_eq!(props.local_com.y as f64, y, epsilon = tol * (h + b) as f64);
            assert_relative_eq!(inertia.y as f64, axial, max_relative = tol);
            assert_relative_eq!(inertia.x as f64, transverse, max_relative = tol);

            // 2. Unsplit midpoint check (independent of analytic join formulas).
            let [u_mass, u_y, u_axial, u_trans] = quadrature_unsplit(h, r, b, density, cone);
            let u_tol = tol.max(1.0e-8);
            assert_relative_eq!(props.mass() as f64, u_mass, max_relative = u_tol);
            assert_relative_eq!(
                props.local_com.y as f64,
                u_y,
                epsilon = u_tol * (h + b) as f64
            );
            assert_relative_eq!(inertia.y as f64, u_axial, max_relative = u_tol);
            assert_relative_eq!(inertia.x as f64, u_trans, max_relative = u_tol);

            assert_eq!(inertia.x, inertia.z);
            assert_eq!(props.local_com.x, 0.0);
            assert_eq!(props.local_com.z, 0.0);
            assert_eq!(props.principal_inertia_local_frame, Rotation::IDENTITY);
            if !cone || r == 0.0 || h == 0.0 {
                assert_eq!(props.local_com.y, 0.0);
            }
            let zero = shape.mass_properties(0.0);
            assert_eq!(zero.local_com, props.local_com);
            assert_eq!(zero.mass(), 0.0);
            assert_eq!(zero.principal_inertia(), Vector::ZERO);
        }

        #[test]
        fn thin_round_cone_centroid_points_toward_the_base() {
            // For h = b = 1 and r tending to zero, V / pi tends to 10/3
            // and the derivative of the first moment / pi is -(4/3 + pi/2).
            let r = Real::EPSILON * 0.125;
            let cone = RoundCone {
                inner_shape: Cone::new(1.0, r),
                border_radius: 1.0,
            };
            let y = cone.mass_properties(1.0).local_com.y;
            let limit = -(8.0 + 3.0 * core::f64::consts::PI) / 20.0;
            assert_relative_eq!((y / r) as f64, limit, epsilon = 8.0 * Real::EPSILON as f64);
        }

        #[test]
        fn pancake_round_cone_matches_gl_to_epsilon() {
            // Extreme flat cone h << r where s -> 1 and upper cap has -s -> -1.
            for h in [1.0e-3, 1.0e-5, 1.0e-7] {
                let cone = RoundCone {
                    inner_shape: Cone::new(h, 1.0),
                    border_radius: 0.5,
                };
                let props = cone.mass_properties(2.0);
                let inertia = props.principal_inertia();
                let [mass, y, axial, transverse] = quadrature_rev_gl(h, 1.0, 0.5, 2.0, true);
                let tol = eps16();
                assert_relative_eq!(props.mass() as f64, mass, max_relative = tol);
                assert_relative_eq!(props.local_com.y as f64, y, epsilon = tol * 1.5);
                assert_relative_eq!(inertia.y as f64, axial, max_relative = tol);
                assert_relative_eq!(inertia.x as f64, transverse, max_relative = tol);
            }
        }

        #[test]
        fn round_cone_issue_138() {
            check(0.25733, 0.13448, 0.25, 1.0, true);
        }

        #[test]
        fn rounded_solids_match_quadrature() {
            for (h, r, b) in [
                (1.0, 0.5, 0.01),
                (0.1, 2.0, 0.4),
                (2.0, 0.1, 0.5),
                (0.2, 0.1, 3.0),
                (0.0, 0.5, 0.2), // disk
                (1.0, 0.0, 0.4), // segment
                (0.0, 0.0, 0.5), // point
            ] {
                check(h, r, b, 2.75, false);
                check(h, r, b, 2.75, true);
            }
        }

        #[test]
        fn zero_border_preserves_inner_properties() {
            let cone = RoundCone {
                inner_shape: Cone::new(0.7, 1.1),
                border_radius: 0.0,
            };
            let cylinder = RoundCylinder {
                inner_shape: Cylinder::new(0.7, 1.1),
                border_radius: 0.0,
            };
            let cuboid = RoundCuboid {
                inner_shape: Cuboid::new(Vector::new(0.4, 0.9, 1.3)),
                border_radius: 0.0,
            };
            let tri = RoundTriangle {
                inner_shape: Triangle::new(
                    Vector::new(0.1, -0.2, 0.3),
                    Vector::new(1.4, 0.5, -0.1),
                    Vector::new(-0.3, 1.2, 0.8),
                ),
                border_radius: 0.0,
            };
            assert_eq!(
                cone.mass_properties(2.0),
                cone.inner_shape.mass_properties(2.0)
            );
            assert_eq!(
                cylinder.mass_properties(2.0),
                cylinder.inner_shape.mass_properties(2.0)
            );
            assert_eq!(
                cuboid.mass_properties(2.0),
                cuboid.inner_shape.mass_properties(2.0)
            );
            assert_eq!(
                tri.mass_properties(2.0),
                tri.inner_shape.mass_properties(2.0)
            );
        }

        fn quadrature_round_cuboid_3d(
            ax: f64,
            ay: f64,
            az: f64,
            b: f64,
            density: f64,
        ) -> (f64, [f64; 3]) {
            let (mut vol_oct, mut sx_oct, mut sy_oct, mut sz_oct) = (0.0, 0.0, 0.0, 0.0);

            let mut accum_z = |z: f64, wz: f64, dz_excess: f64| {
                let r_xy = (b * b - dz_excess * dz_excess).max(0.0).sqrt();
                if ay > 0.0 {
                    let hx = ax + r_xy;
                    let dvol = wz * ay * hx;
                    vol_oct += dvol;
                    sx_oct += dvol * (hx * hx / 3.0);
                    sy_oct += dvol * (ay * ay / 3.0);
                    sz_oct += dvol * (z * z);
                }
                if r_xy > 0.0 {
                    for j in 0..16 {
                        let phi = 0.25 * core::f64::consts::PI * (GL16_X[j] + 1.0);
                        let w_phi = 0.25 * core::f64::consts::PI * GL16_W[j];
                        let (sp, cp) = phi.sin_cos();
                        let y = ay + r_xy * sp;
                        let dy = r_xy * cp * w_phi;
                        let hx = ax + r_xy * cp;
                        let dvol = wz * dy * hx;
                        vol_oct += dvol;
                        sx_oct += dvol * (hx * hx / 3.0);
                        sy_oct += dvol * (y * y);
                        sz_oct += dvol * (z * z);
                    }
                }
            };

            if az > 0.0 {
                for i in 0..16 {
                    let z = 0.5 * az * (GL16_X[i] + 1.0);
                    let wz = 0.5 * az * GL16_W[i];
                    accum_z(z, wz, 0.0);
                }
            }
            if b > 0.0 {
                for i in 0..16 {
                    let theta = 0.25 * core::f64::consts::PI * (GL16_X[i] + 1.0);
                    let w_theta = 0.25 * core::f64::consts::PI * GL16_W[i];
                    let (st, ct) = theta.sin_cos();
                    let dz = b * st;
                    accum_z(az + dz, b * ct * w_theta, dz);
                }
            }

            let mass = 8.0 * vol_oct * density;
            let sx = 8.0 * sx_oct * density;
            let sy = 8.0 * sy_oct * density;
            let sz = 8.0 * sz_oct * density;
            (mass, [sy + sz, sx + sz, sx + sy])
        }

        #[test]
        fn round_cuboid_matches_quadrature_to_16_epsilon() {
            let tol = eps16();
            for (ax, ay, az, b) in [
                (1.0, 2.0, 3.0, 0.25),
                (0.5, 0.5, 0.5, 1.7),
                (3.2, 0.05, 1.1, 0.4),
                (0.0, 1.2, 0.8, 0.35),
                (0.0, 1.5, 0.0, 0.4),
                (0.0, 0.0, 0.0, 0.9),
                (1.0, 2.0, 3.0, 1.0e-6),
            ] {
                let shape = RoundCuboid {
                    inner_shape: Cuboid::new(Vector::new(ax, ay, az)),
                    border_radius: b,
                };
                let props = shape.mass_properties(2.5);
                let inertia = props.principal_inertia();
                let (q_mass, q_i) =
                    quadrature_round_cuboid_3d(ax as f64, ay as f64, az as f64, b as f64, 2.5);
                assert_relative_eq!(props.mass() as f64, q_mass, max_relative = tol);
                assert_relative_eq!(inertia.x as f64, q_i[0], max_relative = tol);
                assert_relative_eq!(inertia.y as f64, q_i[1], max_relative = tol);
                assert_relative_eq!(inertia.z as f64, q_i[2], max_relative = tol);
                assert_eq!(props.local_com, Vector::ZERO);
            }

            let as_cap = MassProperties::from_capsule(
                2.5,
                Vector::new(0.0, -1.5, 0.0),
                Vector::new(0.0, 1.5, 0.0),
                0.4,
            );
            let as_rcub = RoundCuboid {
                inner_shape: Cuboid::new(Vector::new(0.0, 1.5, 0.0)),
                border_radius: 0.4,
            }
            .mass_properties(2.5);
            assert_relative_eq!(
                as_rcub.mass() as f64,
                as_cap.mass() as f64,
                max_relative = tol
            );
            assert_relative_eq!(
                as_rcub.principal_inertia().x as f64,
                as_cap.principal_inertia().x as f64,
                max_relative = tol
            );
            assert_relative_eq!(
                as_rcub.principal_inertia().y as f64,
                as_cap.principal_inertia().y as f64,
                max_relative = tol
            );
        }

        // Slice quadrature of 3D RoundTriangle: horizontal slices at z = b sin θ are 2D parallel
        // triangles of offset radius r(z) = b cos θ, integrated around centroid ref_pt in f64.
        fn quadrature_round_triangle_3d(
            a: Vector,
            b_pt: Vector,
            c: Vector,
            border: Real,
            density: Real,
        ) -> (f64, [f64; 3], [[f64; 3]; 3]) {
            let p0_raw = [a.x as f64, a.y as f64, a.z as f64];
            let p1_raw = [b_pt.x as f64, b_pt.y as f64, b_pt.z as f64];
            let p2_raw = [c.x as f64, c.y as f64, c.z as f64];
            let ref_pt = [
                (p0_raw[0] + p1_raw[0] + p2_raw[0]) / 3.0,
                (p0_raw[1] + p1_raw[1] + p2_raw[1]) / 3.0,
                (p0_raw[2] + p1_raw[2] + p2_raw[2]) / 3.0,
            ];
            let sub = |u: [f64; 3], v: [f64; 3]| [u[0] - v[0], u[1] - v[1], u[2] - v[2]];
            let add = |u: [f64; 3], v: [f64; 3]| [u[0] + v[0], u[1] + v[1], u[2] + v[2]];
            let scale = |u: [f64; 3], s: f64| [u[0] * s, u[1] * s, u[2] * s];
            let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
            let cross = |u: [f64; 3], v: [f64; 3]| {
                [
                    u[1] * v[2] - u[2] * v[1],
                    u[2] * v[0] - u[0] * v[2],
                    u[0] * v[1] - u[1] * v[0],
                ]
            };
            let norm = |u: [f64; 3]| dot(u, u).sqrt();

            let p0 = sub(p0_raw, ref_pt);
            let q1 = sub(p1_raw, ref_pt);
            let q2 = sub(p2_raw, ref_pt);
            let r = border as f64;
            let rho = density as f64;

            let n_raw = cross(sub(q1, p0), sub(q2, p0));
            let area2 = norm(n_raw);
            let n = scale(n_raw, 1.0 / area2);
            let verts = [p0, q1, q2];

            let mut vol = Kahan::default();
            let mut first = [Kahan::default(); 3];
            let mut cov = [[Kahan::default(); 3]; 3];
            let mut accum_pt = |x: [f64; 3], dv: f64| {
                vol.add(dv);
                for i in 0..3 {
                    first[i].add(x[i] * dv);
                    for j in 0..3 {
                        cov[i][j].add(x[i] * x[j] * dv);
                    }
                }
            };

            let mut en = [[0.0; 3]; 3];
            let mut lens = [0.0; 3];
            let mut dirs = [[0.0; 3]; 3];
            for k in 0..3 {
                let d = sub(verts[(k + 1) % 3], verts[k]);
                lens[k] = norm(d);
                dirs[k] = scale(d, 1.0 / lens[k]);
                en[k] = cross(dirs[k], n);
            }

            for half in 0..2 {
                let t0 = -0.5 * core::f64::consts::PI + (half as f64) * 0.5 * core::f64::consts::PI;
                let t1 = t0 + 0.5 * core::f64::consts::PI;
                for iz in 0..16 {
                    let theta = 0.5 * (t0 + t1) + 0.5 * (t1 - t0) * GL16_X[iz];
                    let w_theta = 0.5 * (t1 - t0) * GL16_W[iz];
                    let (st, ct) = theta.sin_cos();
                    let dz = r * ct * w_theta;
                    let rz = r * ct;
                    let z_off = scale(n, r * st);

                    for iu in 0..8 {
                        const GL4_X: [f64; 4] = [
                            -0.8611363115940526,
                            -0.3399810435848563,
                            0.3399810435848563,
                            0.8611363115940526,
                        ];
                        const GL4_W: [f64; 4] = [
                            0.3478548451374538,
                            0.6521451548625461,
                            0.6521451548625461,
                            0.3478548451374538,
                        ];
                        if iu < 4 {
                            let u = 0.5 * (GL4_X[iu] + 1.0);
                            let wu = 0.5 * GL4_W[iu];
                            for iv in 0..4 {
                                let v = (1.0 - u) * 0.5 * (GL4_X[iv] + 1.0);
                                let wv = (1.0 - u) * 0.5 * GL4_W[iv];
                                let pt = add(
                                    z_off,
                                    add(scale(p0, 1.0 - u - v), add(scale(q1, u), scale(q2, v))),
                                );
                                accum_pt(pt, dz * area2 * wu * wv);
                            }
                        }
                    }

                    for k in 0..3 {
                        let va = verts[k];
                        let len = lens[k];
                        let e = dirs[k];
                        for is in 0..16 {
                            let s = 0.5 * len * (GL16_X[is] + 1.0);
                            let ws = 0.5 * len * GL16_W[is];
                            for it in 0..16 {
                                let t = 0.5 * rz * (GL16_X[it] + 1.0);
                                let wt = 0.5 * rz * GL16_W[it];
                                let pt = add(z_off, add(va, add(scale(e, s), scale(en[k], t))));
                                accum_pt(pt, dz * ws * wt);
                            }
                        }
                    }

                    for k in 0..3 {
                        let np = en[(k + 2) % 3];
                        let nc = en[k];
                        let alpha = dot(n, cross(np, nc)).atan2(dot(np, nc));
                        let tangent = cross(n, np);
                        for ia in 0..16 {
                            let ang = 0.5 * alpha * (GL16_X[ia] + 1.0);
                            let wa = 0.5 * alpha * GL16_W[ia];
                            let (sa, ca) = ang.sin_cos();
                            let dir = add(scale(np, ca), scale(tangent, sa));
                            for ir in 0..16 {
                                let rad = 0.5 * rz * (GL16_X[ir] + 1.0);
                                let wr = 0.5 * rz * GL16_W[ir];
                                let pt = add(z_off, add(verts[k], scale(dir, rad)));
                                accum_pt(pt, dz * rad * wr * wa);
                            }
                        }
                    }
                }
            }

            let v_sum = vol.sum;
            let com_rel = [
                first[0].sum / v_sum,
                first[1].sum / v_sum,
                first[2].sum / v_sum,
            ];
            let mut cov_c = [[0.0; 3]; 3];
            let mut tr = 0.0;
            for i in 0..3 {
                for j in 0..3 {
                    cov_c[i][j] = cov[i][j].sum - v_sum * com_rel[i] * com_rel[j];
                }
                tr += cov_c[i][i];
            }
            let mut inertia = [[0.0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    inertia[i][j] = rho * ((if i == j { tr } else { 0.0 }) - cov_c[i][j]);
                }
            }
            (v_sum * rho, add(ref_pt, com_rel), inertia)
        }

        #[test]
        fn round_triangle_3d_matches_quadrature_to_16_epsilon() {
            let tol = eps16();
            for (a, b_pt, c, border) in [
                (
                    Vector::new(0.0, 0.0, 0.0),
                    Vector::new(2.0, 0.0, 0.0),
                    Vector::new(0.4, 1.5, 0.0),
                    0.35,
                ),
                (
                    Vector::new(1.2, -0.7, 2.1),
                    Vector::new(3.5, 0.4, 1.3),
                    Vector::new(0.2, -1.1, 2.8),
                    0.45,
                ),
                // Razor needle triangle (interior angle ~ 0.005 rad)
                (
                    Vector::new(-2.0, 0.5, 1.0),
                    Vector::new(2.0, 0.5, 1.0),
                    Vector::new(0.0, 0.51, 1.005),
                    1.2,
                ),
            ] {
                let shape = RoundTriangle {
                    inner_shape: Triangle::new(a, b_pt, c),
                    border_radius: border,
                };
                let props = shape.mass_properties(1.75);
                let mat = props.reconstruct_inertia_matrix();
                let (q_mass, q_com, q_i) = quadrature_round_triangle_3d(a, b_pt, c, border, 1.75);
                let scale_len = ((b_pt - a).length() + (c - a).length() + border) as f64;

                assert_relative_eq!(props.mass() as f64, q_mass, max_relative = tol);
                assert_relative_eq!(
                    props.local_com.x as f64,
                    q_com[0],
                    epsilon = tol * scale_len
                );
                assert_relative_eq!(
                    props.local_com.y as f64,
                    q_com[1],
                    epsilon = tol * scale_len
                );
                assert_relative_eq!(
                    props.local_com.z as f64,
                    q_com[2],
                    epsilon = tol * scale_len
                );

                let q_mat = Matrix::from_cols(
                    Vector::new(q_i[0][0] as Real, q_i[1][0] as Real, q_i[2][0] as Real),
                    Vector::new(q_i[0][1] as Real, q_i[1][1] as Real, q_i[2][1] as Real),
                    Vector::new(q_i[0][2] as Real, q_i[1][2] as Real, q_i[2][2] as Real),
                );
                let norm_i = (q_i[0][0] + q_i[1][1] + q_i[2][2]) / 3.0;
                assert!(
                    mat_max_diff(mat, q_mat) <= tol * norm_i,
                    "mat diff {} > {}",
                    mat_max_diff(mat, q_mat),
                    tol * norm_i
                );

                let zero = shape.mass_properties(0.0);
                assert_eq!(zero.local_com, props.local_com);
                assert_eq!(zero.mass(), 0.0);
            }

            // Winding invariance
            let t_fwd = RoundTriangle {
                inner_shape: Triangle::new(
                    Vector::new(0.3, 1.1, -0.5),
                    Vector::new(2.1, -0.4, 0.9),
                    Vector::new(-0.8, 0.7, 1.6),
                ),
                border_radius: 0.3,
            }
            .mass_properties(2.0);
            let t_rev = RoundTriangle {
                inner_shape: Triangle::new(
                    Vector::new(0.3, 1.1, -0.5),
                    Vector::new(-0.8, 0.7, 1.6),
                    Vector::new(2.1, -0.4, 0.9),
                ),
                border_radius: 0.3,
            }
            .mass_properties(2.0);
            assert_relative_eq!(t_fwd.mass() as f64, t_rev.mass() as f64, max_relative = tol);
            assert_relative_eq!(
                (t_fwd.local_com - t_rev.local_com).length() as f64,
                0.0,
                epsilon = tol
            );
            assert!(
                mat_max_diff(
                    t_fwd.reconstruct_inertia_matrix(),
                    t_rev.reconstruct_inertia_matrix()
                ) <= tol * t_fwd.principal_inertia().max_element() as f64
            );

            // Collinear -> Capsule; Coincident -> Ball
            let p_a = Vector::new(1.0, 2.0, 3.0);
            let p_b = Vector::new(4.0, -1.0, 5.0);
            let col_props = RoundTriangle {
                inner_shape: Triangle::new(p_a, p_a.lerp(p_b, 0.37), p_b),
                border_radius: 0.5,
            }
            .mass_properties(1.3);
            let cap_props = MassProperties::from_capsule(1.3, p_a, p_b, 0.5);
            assert_relative_eq!(
                col_props.mass() as f64,
                cap_props.mass() as f64,
                max_relative = tol
            );
            assert!(
                mat_max_diff(
                    col_props.reconstruct_inertia_matrix(),
                    cap_props.reconstruct_inertia_matrix()
                ) <= tol * cap_props.principal_inertia().max_element() as f64
            );

            // Underflow of area * border_radius and border_radius^2 yields finite zero mass without NaNs.
            let tiny = Real::MIN_POSITIVE;
            let under = RoundTriangle {
                inner_shape: Triangle::new(
                    Vector::ZERO,
                    Vector::X,
                    Vector::new(1.0, tiny * 2.0, 0.0),
                ),
                border_radius: tiny,
            }
            .mass_properties(1.8);
            assert_eq!(under.mass(), 0.0);
            assert!(under.local_com.is_finite());
            assert!(under.principal_inertia().is_finite());
            assert!(under.reconstruct_inertia_matrix().is_finite());

            // Sub-sqrt(MIN_POSITIVE) segment-like triangle converges to Ball(border_radius)
            // in mass, local_com, and principal_inertia.
            let s = Real::MIN_POSITIVE.sqrt() * 1.0e-4;
            let tiny_seg = RoundTriangle {
                inner_shape: Triangle::new(
                    Vector::new(-s, 0.0, 0.0),
                    Vector::new(s, 0.0, 0.0),
                    Vector::ZERO,
                ),
                border_radius: 0.5,
            }
            .mass_properties(1.8);
            let ball_ref = crate::shape::Ball::new(0.5).mass_properties(1.8);
            assert_eq!(tiny_seg.local_com, Vector::ZERO);
            assert_relative_eq!(
                tiny_seg.mass() as f64,
                ball_ref.mass() as f64,
                max_relative = tol
            );
            assert_relative_eq!(
                tiny_seg.principal_inertia().x as f64,
                ball_ref.principal_inertia().x as f64,
                max_relative = tol
            );
            assert_relative_eq!(
                tiny_seg.principal_inertia().y as f64,
                ball_ref.principal_inertia().y as f64,
                max_relative = tol
            );
            assert_relative_eq!(
                tiny_seg.principal_inertia().z as f64,
                ball_ref.principal_inertia().z as f64,
                max_relative = tol
            );
            assert!(
                mat_max_diff(
                    tiny_seg.reconstruct_inertia_matrix(),
                    ball_ref.reconstruct_inertia_matrix()
                ) <= tol * ball_ref.principal_inertia().max_element() as f64
            );

            // Uniform scale-law tests down to the IEEE-754 MassProperties inverse-mass
            // and inverse-inertia representable floors (mass >= 64 / Real::MAX, inertia >= 64 / Real::MAX).
            let base_pts = [
                Vector::new(0.4, -0.3, 0.2),
                Vector::new(2.2, 0.5, -0.4),
                Vector::new(0.7, 1.8, 0.9),
            ];
            let base_b: Real = 0.65;
            let base_props = RoundTriangle {
                inner_shape: Triangle::new(base_pts[0], base_pts[1], base_pts[2]),
                border_radius: base_b,
            }
            .mass_properties(1.5);

            let s_mass = ComplexField::powf(64.0 / Real::MAX, 1.0 / 3.0);
            let scaled_m = RoundTriangle {
                inner_shape: Triangle::new(
                    base_pts[0] * s_mass,
                    base_pts[1] * s_mass,
                    base_pts[2] * s_mass,
                ),
                border_radius: base_b * s_mass,
            }
            .mass_properties(1.5);
            let s_m3 = s_mass * s_mass * s_mass;
            assert!(scaled_m.mass() > 0.0 && scaled_m.inv_mass.is_finite());
            assert_relative_eq!(
                (scaled_m.mass() / s_m3) as f64,
                base_props.mass() as f64,
                max_relative = tol * 4.0
            );
            assert_relative_eq!(
                ((scaled_m.local_com / s_mass) - base_props.local_com).length() as f64,
                0.0,
                epsilon = tol * 4.0
            );

            let s_iner = ComplexField::powf(64.0 / Real::MAX, 1.0 / 5.0);
            let scaled_i = RoundTriangle {
                inner_shape: Triangle::new(
                    base_pts[0] * s_iner,
                    base_pts[1] * s_iner,
                    base_pts[2] * s_iner,
                ),
                border_radius: base_b * s_iner,
            }
            .mass_properties(1.5);
            let s_i2 = s_iner * s_iner;
            let s_i3 = s_i2 * s_iner;
            let s_i5 = s_i3 * s_i2;
            assert!(scaled_i.principal_inertia().min_element() > 0.0);
            assert!(scaled_i.inv_principal_inertia.is_finite());
            assert_relative_eq!(
                (scaled_i.mass() / s_i3) as f64,
                base_props.mass() as f64,
                max_relative = tol * 4.0
            );
            assert_relative_eq!(
                ((scaled_i.local_com / s_iner) - base_props.local_com).length() as f64,
                0.0,
                epsilon = tol * 4.0
            );
            assert!(
                mat_max_diff(
                    scaled_i.reconstruct_inertia_matrix() / s_i5,
                    base_props.reconstruct_inertia_matrix()
                ) <= tol * 4.0 * base_props.principal_inertia().max_element() as f64
            );
        }

        #[cfg(feature = "alloc")]
        mod polyhedron_tests {
            use super::*;
            use crate::math::Pose;

            const GL4_X: [f64; 4] = [
                -0.8611363115940526,
                -0.3399810435848563,
                0.3399810435848563,
                0.8611363115940526,
            ];
            const GL4_W: [f64; 4] = [
                0.3478548451374538,
                0.6521451548625461,
                0.6521451548625461,
                0.3478548451374538,
            ];

            fn quadrature_round_polyhedron(
                poly: &ConvexPolyhedron,
                border: Real,
                density: Real,
            ) -> (f64, [f64; 3], [[f64; 3]; 3]) {
                let b = border as f64;
                let rho = density as f64;
                let sub = |u: [f64; 3], v: [f64; 3]| [u[0] - v[0], u[1] - v[1], u[2] - v[2]];
                let add = |u: [f64; 3], v: [f64; 3]| [u[0] + v[0], u[1] + v[1], u[2] + v[2]];
                let scale = |u: [f64; 3], s: f64| [u[0] * s, u[1] * s, u[2] * s];
                let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
                let cross = |u: [f64; 3], v: [f64; 3]| {
                    [
                        u[1] * v[2] - u[2] * v[1],
                        u[2] * v[0] - u[0] * v[2],
                        u[0] * v[1] - u[1] * v[0],
                    ]
                };
                let norm = |u: [f64; 3]| dot(u, u).sqrt();

                let raw_pts: alloc::vec::Vec<[f64; 3]> = poly
                    .points()
                    .iter()
                    .map(|p| [p.x as f64, p.y as f64, p.z as f64])
                    .collect();
                let mut ref_pt = [0.0; 3];
                for p in &raw_pts {
                    ref_pt = add(ref_pt, *p);
                }
                ref_pt = scale(ref_pt, 1.0 / raw_pts.len() as f64);
                let pts: alloc::vec::Vec<[f64; 3]> =
                    raw_pts.iter().map(|p| sub(*p, ref_pt)).collect();

                let mut vol = Kahan::default();
                let mut first = [Kahan::default(); 3];
                let mut cov = [[Kahan::default(); 3]; 3];
                let mut accum = |x: [f64; 3], dv: f64| {
                    vol.add(dv);
                    for i in 0..3 {
                        first[i].add(x[i] * dv);
                        for j in 0..3 {
                            cov[i][j].add(x[i] * x[j] * dv);
                        }
                    }
                };

                let faces = poly.faces();
                let v_adj = poly.vertices_adj_to_face();

                let mut inner_vol = 0.0;
                let mut inner_first = [0.0; 3];
                for face in faces {
                    let s = face.first_vertex_or_edge as usize;
                    let cnt = face.num_vertices_or_edges as usize;
                    let n = [
                        face.normal.x as f64,
                        face.normal.y as f64,
                        face.normal.z as f64,
                    ];
                    let p0 = pts[v_adj[s] as usize];
                    for k in 1..(cnt - 1) {
                        let p1 = pts[v_adj[s + k] as usize];
                        let p2 = pts[v_adj[s + k + 1] as usize];
                        let d01 = sub(p1, p0);
                        let d12 = sub(p2, p1);
                        let d20 = sub(p0, p2);
                        let (l01, l12, l20) = (dot(d01, d01), dot(d12, d12), dot(d20, d20));
                        let cr = if l20 >= l01 && l20 >= l12 {
                            cross(d01, d12)
                        } else if l01 >= l12 {
                            cross(d12, d20)
                        } else {
                            cross(d20, d01)
                        };
                        let det6 = dot(p0, cr);
                        let area2 = norm(cr);
                        inner_vol += det6 / 6.0;
                        inner_first = add(inner_first, scale(add(p0, add(p1, p2)), det6 / 24.0));

                        for i in 0..4 {
                            let u = 0.5 * (GL4_X[i] + 1.0);
                            let wu = 0.5 * GL4_W[i];
                            for j in 0..4 {
                                let v = (1.0 - u) * 0.5 * (GL4_X[j] + 1.0);
                                let wv = (1.0 - u) * 0.5 * GL4_W[j];
                                let tri_pt =
                                    add(scale(p0, 1.0 - u - v), add(scale(p1, u), scale(p2, v)));
                                for l in 0..4 {
                                    let w = 0.5 * (GL4_X[l] + 1.0);
                                    let ww = 0.5 * GL4_W[l];
                                    accum(scale(tri_pt, w), det6 * w * w * wu * wv * ww);

                                    let h = 0.5 * b * (GL4_X[l] + 1.0);
                                    let wh = 0.5 * b * GL4_W[l];
                                    accum(add(tri_pt, scale(n, h)), area2 * wu * wv * wh);
                                }
                            }
                        }
                    }
                }
                let c_int = if inner_vol > 0.0 {
                    scale(inner_first, 1.0 / inner_vol)
                } else {
                    [0.0; 3]
                };

                for edge in poly.edges() {
                    let f0 = edge.faces[0] as usize;
                    let f1 = edge.faces[1] as usize;
                    if f0 == f1 || f0 >= faces.len() || f1 >= faces.len() {
                        continue;
                    }
                    let pa = pts[edge.vertices[0] as usize];
                    let pb = pts[edge.vertices[1] as usize];
                    let d = sub(pb, pa);
                    let len = norm(d);
                    if len == 0.0 {
                        continue;
                    }
                    let e = scale(d, 1.0 / len);
                    let n0 = [
                        faces[f0].normal.x as f64,
                        faces[f0].normal.y as f64,
                        faces[f0].normal.z as f64,
                    ];
                    let n1 = [
                        faces[f1].normal.x as f64,
                        faces[f1].normal.y as f64,
                        faces[f1].normal.z as f64,
                    ];
                    let cross_n = cross(n0, n1);
                    let signed_sin = dot(e, cross_n);
                    let theta = signed_sin.abs().atan2(dot(n0, n1));
                    if theta <= 0.0 {
                        continue;
                    }
                    let r0_raw = sub(n0, scale(e, dot(n0, e)));
                    let r0 = scale(r0_raw, 1.0 / norm(r0_raw));
                    let sign = if signed_sin >= 0.0 { 1.0 } else { -1.0 };
                    let t_perp = scale(cross(e, r0), sign);

                    for ia in 0..16 {
                        let ang = 0.5 * theta * (GL16_X[ia] + 1.0);
                        let wa = 0.5 * theta * GL16_W[ia];
                        let dir = add(scale(r0, ang.cos()), scale(t_perp, ang.sin()));
                        for is in 0..4 {
                            let s = 0.5 * len * (GL4_X[is] + 1.0);
                            let ws = 0.5 * len * GL4_W[is];
                            let base = add(pa, scale(e, s));
                            for ir in 0..4 {
                                let rad = 0.5 * b * (GL4_X[ir] + 1.0);
                                let wr = 0.5 * b * GL4_W[ir];
                                accum(add(base, scale(dir, rad)), ws * rad * wr * wa);
                            }
                        }
                    }
                }

                // Radial projection of split acute spherical sub-triangles onto S² using GL16×GL16×GL4.
                fn integrate_sph_tri<F: FnMut([f64; 3], f64)>(
                    vp: [f64; 3],
                    u0: [f64; 3],
                    u1: [f64; 3],
                    u2: [f64; 3],
                    b: f64,
                    accum: &mut F,
                ) {
                    let dot = |a: [f64; 3], c: [f64; 3]| a[0] * c[0] + a[1] * c[1] + a[2] * c[2];
                    let add = |a: [f64; 3], c: [f64; 3]| [a[0] + c[0], a[1] + c[1], a[2] + c[2]];
                    let scale = |a: [f64; 3], s: f64| [a[0] * s, a[1] * s, a[2] * s];
                    let cross = |a: [f64; 3], c: [f64; 3]| {
                        [
                            a[1] * c[2] - a[2] * c[1],
                            a[2] * c[0] - a[0] * c[2],
                            a[0] * c[1] - a[1] * c[0],
                        ]
                    };
                    let d01 = dot(u0, u1);
                    let d12 = dot(u1, u2);
                    let d20 = dot(u2, u0);
                    if d01.min(d12).min(d20) < 0.3 {
                        let (a, bv, c) = if d01 <= d12 && d01 <= d20 {
                            (u0, u1, u2)
                        } else if d12 <= d20 {
                            (u1, u2, u0)
                        } else {
                            (u2, u0, u1)
                        };
                        let cr = cross(a, bv);
                        let sp = dot(cr, cr).sqrt();
                        if sp <= 0.0 {
                            return;
                        }
                        let phi = sp.atan2(dot(a, bv));
                        let m = scale(cr, 1.0 / sp);
                        let ta = cross(m, a);
                        let mid_raw =
                            add(scale(a, (0.5 * phi).cos()), scale(ta, (0.5 * phi).sin()));
                        let mid = scale(mid_raw, 1.0 / dot(mid_raw, mid_raw).sqrt());
                        integrate_sph_tri(vp, a, mid, c, b, accum);
                        integrate_sph_tri(vp, mid, bv, c, b, accum);
                        return;
                    }
                    let det = dot(u0, cross(u1, u2));
                    if det <= 0.0 {
                        return;
                    }
                    for iu in 0..16 {
                        let u = 0.5 * (GL16_X[iu] + 1.0);
                        let wu = 0.5 * GL16_W[iu];
                        for iv in 0..16 {
                            let v = (1.0 - u) * 0.5 * (GL16_X[iv] + 1.0);
                            let wv = (1.0 - u) * 0.5 * GL16_W[iv];
                            let p = add(scale(u0, 1.0 - u - v), add(scale(u1, u), scale(u2, v)));
                            let plen = dot(p, p).sqrt();
                            let dir = scale(p, 1.0 / plen);
                            let d_omega = (det / (plen * plen * plen)) * wu * wv;
                            for ir in 0..4 {
                                let rad = 0.5 * b * (GL4_X[ir] + 1.0);
                                let wr = 0.5 * b * GL4_W[ir];
                                accum(add(vp, scale(dir, rad)), rad * rad * wr * d_omega);
                            }
                        }
                    }
                }

                let f_adj_v = poly.faces_adj_to_vertex();
                for (vid, vert) in poly.vertices().iter().enumerate() {
                    let cnt = vert.num_adj_faces_or_edge as usize;
                    if cnt < 3 {
                        continue;
                    }
                    let start = vert.first_adj_face_or_edge as usize;
                    let mut fids = alloc::vec::Vec::new();
                    for &fid in &f_adj_v[start..start + cnt] {
                        if !fids.contains(&fid) {
                            fids.push(fid);
                        }
                    }
                    if fids.len() < 3 {
                        continue;
                    }
                    let vp = pts[vid];
                    let ray = sub(vp, c_int);
                    let axis = scale(ray, 1.0 / norm(ray));
                    let ref_d = if axis[0].abs() < 0.9 {
                        [1.0, 0.0, 0.0]
                    } else {
                        [0.0, 1.0, 0.0]
                    };
                    let tx_raw = cross(ref_d, axis);
                    let tx = scale(tx_raw, 1.0 / norm(tx_raw));
                    let ty = cross(axis, tx);

                    let mut proj = alloc::vec::Vec::new();
                    let (mut gxm, mut gym) = (0.0, 0.0);
                    for &fid in &fids {
                        let fn_i = [
                            faces[fid as usize].normal.x as f64,
                            faces[fid as usize].normal.y as f64,
                            faces[fid as usize].normal.z as f64,
                        ];
                        let den = dot(fn_i, axis);
                        let gx = dot(fn_i, tx) / den;
                        let gy = dot(fn_i, ty) / den;
                        gxm += gx;
                        gym += gy;
                        proj.push((fn_i, gx, gy));
                    }
                    gxm /= proj.len() as f64;
                    gym /= proj.len() as f64;
                    proj.sort_by(|a, b_it| {
                        (a.2 - gym)
                            .atan2(a.1 - gxm)
                            .partial_cmp(&(b_it.2 - gym).atan2(b_it.1 - gxm))
                            .unwrap()
                    });

                    let u0 = proj[0].0;
                    for k in 1..(proj.len() - 1) {
                        integrate_sph_tri(vp, u0, proj[k].0, proj[k + 1].0, b, &mut accum);
                    }
                }

                let v_sum = vol.sum;
                let com_rel = [
                    first[0].sum / v_sum,
                    first[1].sum / v_sum,
                    first[2].sum / v_sum,
                ];
                let mut cov_c = [[0.0; 3]; 3];
                let mut tr = 0.0;
                for i in 0..3 {
                    for j in 0..3 {
                        cov_c[i][j] = cov[i][j].sum - v_sum * com_rel[i] * com_rel[j];
                    }
                    tr += cov_c[i][i];
                }
                let mut inertia = [[0.0; 3]; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        inertia[i][j] = rho * ((if i == j { tr } else { 0.0 }) - cov_c[i][j]);
                    }
                }
                (v_sum * rho, add(ref_pt, com_rel), inertia)
            }

            #[test]
            fn scaled_hull_preserves_off_diagonal_inertia() {
                let hull = ConvexPolyhedron::from_convex_hull(&[
                    Vector::ZERO,
                    Vector::X,
                    Vector::Y * 2.0,
                    Vector::Z * 3.0,
                ])
                .unwrap();
                let inertia = |s: Real| {
                    RoundConvexPolyhedron {
                        inner_shape: hull.clone().scaled(Vector::splat(s)).unwrap(),
                        border_radius: 0.25 * s,
                    }
                    .mass_properties(1.0)
                    .reconstruct_inertia_matrix()
                };
                #[cfg(feature = "f32")]
                let large = 1.0e6;
                #[cfg(feature = "f64")]
                let large = 1.0e50;
                let expected = inertia(1.0);
                for s in [large, 1.0 / large] {
                    let actual = inertia(s) / (s * s * s * s * s);
                    assert!(mat_max_diff(expected, actual) < 64.0 * Real::EPSILON as f64);
                }
            }

            #[test]
            fn round_polyhedron_matches_round_cuboid_to_16_epsilon() {
                let tol = eps16();
                let cuboid = Cuboid::new(Vector::new(1.3, 0.7, 2.1));
                let (verts, idx) = cuboid.to_trimesh();
                let poly = ConvexPolyhedron::from_convex_mesh(verts, &idx).unwrap();

                let rcub = RoundCuboid {
                    inner_shape: cuboid,
                    border_radius: 0.45,
                }
                .mass_properties(2.3);
                let rpoly = RoundConvexPolyhedron {
                    inner_shape: poly,
                    border_radius: 0.45,
                }
                .mass_properties(2.3);

                assert_relative_eq!(rpoly.mass() as f64, rcub.mass() as f64, max_relative = tol);
                assert_relative_eq!(rpoly.local_com.length() as f64, 0.0, epsilon = tol * 2.0);
                let scale_i = rcub.principal_inertia().max_element() as f64;
                assert!(
                    mat_max_diff(
                        rpoly.reconstruct_inertia_matrix(),
                        rcub.reconstruct_inertia_matrix()
                    ) <= tol * scale_i
                );

                // SE(3) equivariance under arbitrary off-origin pose
                let pose = Pose::from_parts(
                    Vector::new(4.2, -3.1, 1.7),
                    Rotation::from_axis_angle(Vector::new(1.0, -2.0, 0.5).normalize(), 1.13),
                );
                let (mut t_verts, t_idx) = cuboid.to_trimesh();
                for v in &mut t_verts {
                    *v = pose * *v;
                }
                let t_poly = ConvexPolyhedron::from_convex_mesh(t_verts, &t_idx).unwrap();
                let r_tpoly = RoundConvexPolyhedron {
                    inner_shape: t_poly,
                    border_radius: 0.45,
                }
                .mass_properties(2.3);
                let expected = rcub.transform_by(&pose);

                assert_relative_eq!(
                    r_tpoly.mass() as f64,
                    expected.mass() as f64,
                    max_relative = tol
                );
                assert_relative_eq!(
                    (r_tpoly.local_com - expected.local_com).length() as f64,
                    0.0,
                    epsilon = tol * 8.0
                );
                assert!(
                    mat_max_diff(
                        r_tpoly.reconstruct_inertia_matrix(),
                        expected.reconstruct_inertia_matrix()
                    ) <= tol * scale_i * 2.0
                );
            }

            #[test]
            fn round_polyhedra_match_quadrature_to_16_epsilon() {
                let tol = eps16();

                let tet = ConvexPolyhedron::from_convex_hull(&[
                    Vector::new(0.2, -0.5, 1.1),
                    Vector::new(2.3, 0.1, 0.4),
                    Vector::new(0.7, 1.9, -0.3),
                    Vector::new(0.9, 0.4, 2.7),
                ])
                .unwrap();

                let pyramid = ConvexPolyhedron::from_convex_hull(&[
                    Vector::new(-1.0, 0.0, -1.2),
                    Vector::new(1.4, 0.0, -1.2),
                    Vector::new(1.4, 0.0, 0.9),
                    Vector::new(-1.0, 0.0, 0.9),
                    Vector::new(0.3, 2.1, -0.1),
                ])
                .unwrap();

                // Asymmetric razor needle pyramid (incident normals span > 179° on S²)
                let needle_pyramid = ConvexPolyhedron::from_convex_hull(&[
                    Vector::new(-2.0, 0.0, -0.02),
                    Vector::new(2.0, 0.0, -0.02),
                    Vector::new(2.0, 0.0, 0.02),
                    Vector::new(-2.0, 0.0, 0.02),
                    Vector::new(1.8, 3.0, 0.0),
                ])
                .unwrap();

                let mut hull_pts = alloc::vec::Vec::new();
                let mut seed: u64 = 0x9E37_79B9_7F4A_7C15;
                for _ in 0..16 {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    let x = ((seed >> 32) as f64 / u32::MAX as f64) * 3.0 - 1.0;
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    let y = ((seed >> 32) as f64 / u32::MAX as f64) * 2.5 + 0.5;
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    let z = ((seed >> 32) as f64 / u32::MAX as f64) * 4.0 - 2.0;
                    hull_pts.push(Vector::new(x as Real, y as Real, z as Real));
                }
                let random_hull = ConvexPolyhedron::from_convex_hull(&hull_pts).unwrap();

                for (poly, border) in [
                    (tet, 0.35),
                    (pyramid, 0.5),
                    (needle_pyramid, 0.6),
                    (random_hull, 0.4),
                ] {
                    let shape = RoundConvexPolyhedron {
                        inner_shape: poly.clone(),
                        border_radius: border,
                    };
                    let props = shape.mass_properties(1.8);
                    let mat = props.reconstruct_inertia_matrix();
                    let (q_mass, q_com, q_i) = quadrature_round_polyhedron(&poly, border, 1.8);

                    assert_relative_eq!(props.mass() as f64, q_mass, max_relative = tol);
                    assert_relative_eq!(props.local_com.x as f64, q_com[0], epsilon = tol * 4.0);
                    assert_relative_eq!(props.local_com.y as f64, q_com[1], epsilon = tol * 4.0);
                    assert_relative_eq!(props.local_com.z as f64, q_com[2], epsilon = tol * 4.0);

                    let q_mat = Matrix::from_cols(
                        Vector::new(q_i[0][0] as Real, q_i[1][0] as Real, q_i[2][0] as Real),
                        Vector::new(q_i[0][1] as Real, q_i[1][1] as Real, q_i[2][1] as Real),
                        Vector::new(q_i[0][2] as Real, q_i[1][2] as Real, q_i[2][2] as Real),
                    );
                    let norm_i = (q_i[0][0] + q_i[1][1] + q_i[2][2]) / 3.0;
                    assert!(
                        mat_max_diff(mat, q_mat) <= tol * norm_i,
                        "polyhedron inertia diff {} > {}",
                        mat_max_diff(mat, q_mat),
                        tol * norm_i
                    );
                }
            }

            #[test]
            fn two_face_planar_and_wafer_polyhedra_match_closed_form() {
                let tol = eps16();

                // 1. Direct 2-face planar rectangle (coplanar diamond merged to 2 opposite faces)
                // under arbitrary SE(3) pose matches RoundCuboid((ax, ay, 0), b).
                let (ax, ay, border, density) = (1.3, 0.85, 0.55, 1.9);
                let pose = Pose::from_parts(
                    Vector::new(-2.4, 3.7, 1.1),
                    Rotation::from_axis_angle(Vector::new(2.0, -1.0, 1.5).normalize(), 0.93),
                );
                let h_merge = Real::EPSILON.sqrt() * 0.125;
                let pts = alloc::vec![
                    pose * Vector::new(-ax, -ay, 0.0),
                    pose * Vector::new(ax, -ay, 0.0),
                    pose * Vector::new(ax, ay, 0.0),
                    pose * Vector::new(-ax, ay, 0.0),
                    pose * Vector::new(0.0, 0.0, h_merge),
                    pose * Vector::new(0.0, 0.0, -h_merge),
                ];
                let idx = [
                    [0, 1, 4],
                    [1, 2, 4],
                    [2, 3, 4],
                    [3, 0, 4],
                    [1, 0, 5],
                    [2, 1, 5],
                    [3, 2, 5],
                    [0, 3, 5],
                ];
                let flat_poly = ConvexPolyhedron::from_convex_mesh(pts, &idx).unwrap();
                assert_eq!(flat_poly.faces().len(), 2);

                let actual = RoundConvexPolyhedron {
                    inner_shape: flat_poly,
                    border_radius: border,
                }
                .mass_properties(density);
                let expected = RoundCuboid {
                    inner_shape: Cuboid::new(Vector::new(ax, ay, 0.0)),
                    border_radius: border,
                }
                .mass_properties(density)
                .transform_by(&pose);

                assert_relative_eq!(
                    actual.mass() as f64,
                    expected.mass() as f64,
                    max_relative = tol * 4.0
                );
                assert_relative_eq!(
                    (actual.local_com - expected.local_com).length() as f64,
                    0.0,
                    epsilon = tol * 8.0
                );
                let scale_i = expected.principal_inertia().max_element() as f64;
                assert!(
                    mat_max_diff(
                        actual.reconstruct_inertia_matrix(),
                        expected.reconstruct_inertia_matrix()
                    ) <= tol * scale_i * 4.0
                );

                // 2. Direct 2-face asymmetric triangle matches 3D RoundTriangle.
                let ta = pose * Vector::new(0.0, 0.0, 0.0);
                let tb = pose * Vector::new(2.2, 0.0, 0.0);
                let tc = pose * Vector::new(0.6, 1.4, 0.0);
                let tri_poly = ConvexPolyhedron::from_convex_mesh(
                    alloc::vec![ta, tb, tc],
                    &[[0, 1, 2], [0, 2, 1]],
                )
                .unwrap();
                assert_eq!(tri_poly.faces().len(), 2);
                let tri_actual = RoundConvexPolyhedron {
                    inner_shape: tri_poly,
                    border_radius: border,
                }
                .mass_properties(density);
                let tri_expected = RoundTriangle {
                    inner_shape: Triangle::new(ta, tb, tc),
                    border_radius: border,
                }
                .mass_properties(density);
                assert_relative_eq!(
                    tri_actual.mass() as f64,
                    tri_expected.mass() as f64,
                    max_relative = tol * 2.0
                );
                assert_relative_eq!(
                    (tri_actual.local_com - tri_expected.local_com).length() as f64,
                    0.0,
                    epsilon = tol * 8.0
                );
                let tri_scale_i = tri_expected.principal_inertia().max_element() as f64;
                assert!(
                    mat_max_diff(
                        tri_actual.reconstruct_inertia_matrix(),
                        tri_expected.reconstruct_inertia_matrix()
                    ) <= tol * tri_scale_i * 4.0
                );

                // 3. Extreme anisotropic 8-face wafer (octahedron scaled below sqrt(MIN_POSITIVE) in Z)
                // retains all 4 equatorial spherical hemisphere caps without cross.length() underflow.
                let oct = ConvexPolyhedron::from_convex_hull(&[
                    Vector::X,
                    -Vector::X,
                    Vector::Y,
                    -Vector::Y,
                    Vector::Z,
                    -Vector::Z,
                ])
                .unwrap();
                let z_wafer = Real::MIN_POSITIVE.sqrt() * 1.0e-4;
                let wafer = oct.clone().scaled(Vector::new(1.0, 1.0, z_wafer)).unwrap();
                assert_eq!(wafer.faces().len(), 8);
                let wafer_props = RoundConvexPolyhedron {
                    inner_shape: wafer,
                    border_radius: 0.5,
                }
                .mass_properties(1.8);
                let rot45 = Pose::from_parts(
                    Vector::ZERO,
                    Rotation::from_axis_angle(Vector::Z, core::f64::consts::FRAC_PI_4 as Real),
                );
                let half_side = (0.5_f64.sqrt()) as Real;
                let sq_expected = RoundCuboid {
                    inner_shape: Cuboid::new(Vector::new(half_side, half_side, 0.0)),
                    border_radius: 0.5,
                }
                .mass_properties(1.8)
                .transform_by(&rot45);
                assert_relative_eq!(
                    wafer_props.mass() as f64,
                    sq_expected.mass() as f64,
                    max_relative = tol * 4.0
                );
                assert_relative_eq!(
                    wafer_props.local_com.length() as f64,
                    0.0,
                    epsilon = tol * 4.0
                );
                assert!(
                    mat_max_diff(
                        wafer_props.reconstruct_inertia_matrix(),
                        sq_expected.reconstruct_inertia_matrix()
                    ) <= tol * sq_expected.principal_inertia().max_element() as f64 * 4.0
                );

                // 4. Uniform, partial, 1D-needle, 0D-point, and double-subnormal scales
                // plus reflected RoundCuboid and non-positive border_radius handling.
                #[cfg(feature = "f32")]
                let min_lsb: Real = f32::from_bits(1);
                #[cfg(feature = "f64")]
                let min_lsb: Real = f64::from_bits(1);

                let sub_s = Real::MIN_POSITIVE * 0.25;
                if sub_s > 0.0 {
                    let ball_props = MassProperties::from_ball(1.8, 0.5);
                    for sub_hull in [
                        oct.clone().scaled(Vector::splat(sub_s)).unwrap(),
                        // Complete 0D subnormal point collapse: all 6 vertices underflow to 0.
                        oct.clone()
                            .scaled(Vector::splat(0.25))
                            .unwrap()
                            .scaled(Vector::splat(min_lsb))
                            .unwrap(),
                        // Partial 1D subnormal collapse: ±X = ±min_lsb, equatorial vertices = 0.
                        oct.clone()
                            .scaled(Vector::new(1.0, 0.25, 0.25))
                            .unwrap()
                            .scaled(Vector::splat(min_lsb))
                            .unwrap(),
                        // Partial 2D subnormal collapse: ±X, ±Y = ±min_lsb, ±Z = 0.
                        oct.clone()
                            .scaled(Vector::new(1.0, 1.0, 0.25))
                            .unwrap()
                            .scaled(Vector::splat(min_lsb))
                            .unwrap(),
                    ] {
                        let sub_props = RoundConvexPolyhedron {
                            inner_shape: sub_hull,
                            border_radius: 0.5,
                        }
                        .mass_properties(1.8);
                        assert_relative_eq!(
                            sub_props.mass() as f64,
                            ball_props.mass() as f64,
                            max_relative = tol * 4.0
                        );
                        assert!(sub_props.local_com.is_finite());
                        assert!(
                            mat_max_diff(
                                sub_props.reconstruct_inertia_matrix(),
                                ball_props.reconstruct_inertia_matrix()
                            ) <= tol * ball_props.principal_inertia().max_element() as f64 * 4.0
                        );
                    }

                    // 1D macro needle collapse (`[-1, 1]` on X, transverse axes collapsed to 0) -> Capsule.
                    let needle_hull = oct
                        .clone()
                        .scaled(Vector::new(1.0, 0.25, 0.25))
                        .unwrap()
                        .scaled(Vector::new(1.0, min_lsb, min_lsb))
                        .unwrap();
                    let needle_props = RoundConvexPolyhedron {
                        inner_shape: needle_hull,
                        border_radius: 0.5,
                    }
                    .mass_properties(1.8);
                    let cap_ref = MassProperties::from_capsule(1.8, -Vector::X, Vector::X, 0.5);
                    assert_relative_eq!(
                        needle_props.mass() as f64,
                        cap_ref.mass() as f64,
                        max_relative = tol * 4.0
                    );
                    assert!(
                        mat_max_diff(
                            needle_props.reconstruct_inertia_matrix(),
                            cap_ref.reconstruct_inertia_matrix()
                        ) <= tol * cap_ref.principal_inertia().max_element() as f64 * 4.0
                    );

                    // Double-subnormal (both hull span and border_radius < MIN_POSITIVE): 0 mass, zero NaNs.
                    let dbl_sub_hull = RoundConvexPolyhedron {
                        inner_shape: oct.clone().scaled(Vector::splat(sub_s)).unwrap(),
                        border_radius: sub_s,
                    }
                    .mass_properties(1.8);
                    assert_eq!(dbl_sub_hull.mass(), 0.0);
                    assert!(dbl_sub_hull.local_com.is_finite());
                    assert!(dbl_sub_hull.reconstruct_inertia_matrix().is_finite());

                    let dbl_sub_tri = RoundTriangle {
                        inner_shape: Triangle::new(
                            Vector::ZERO,
                            Vector::new(sub_s, 0.0, 0.0),
                            Vector::new(0.0, sub_s, 0.0),
                        ),
                        border_radius: sub_s,
                    }
                    .mass_properties(1.8);
                    assert_eq!(dbl_sub_tri.mass(), 0.0);
                    assert!(dbl_sub_tri.local_com.is_finite());
                    assert!(dbl_sub_tri.reconstruct_inertia_matrix().is_finite());
                }

                // Reflected RoundCuboid & negative border_radius guard.
                let rcub_pos = RoundCuboid {
                    inner_shape: Cuboid::new(Vector::new(1.2, 0.7, 1.9)),
                    border_radius: 0.4,
                }
                .mass_properties(1.8);
                let rcub_refl = RoundCuboid {
                    inner_shape: Cuboid::new(Vector::new(1.2, 0.7, 1.9))
                        .scaled(Vector::new(-1.0, 1.0, -1.0)),
                    border_radius: 0.4,
                }
                .mass_properties(1.8);
                assert_eq!(rcub_refl, rcub_pos);
                let rcub_neg_b = RoundCuboid {
                    inner_shape: Cuboid::new(Vector::new(1.2, 0.7, 1.9)),
                    border_radius: -0.25,
                }
                .mass_properties(1.8);
                assert_eq!(
                    rcub_neg_b,
                    Cuboid::new(Vector::new(1.2, 0.7, 1.9)).mass_properties(1.8)
                );

                // 5. Constructor-merged 1 cm bipyramid & saddle across from_convex_mesh and
                // from_convex_hull, plus partially merged valence >= 3 thin hulls and reflected scales.
                let h_cm: Real = 0.005;
                for h_thin in [h_cm, Real::EPSILON.sqrt() * 0.25] {
                    let ring = alloc::vec![
                        Vector::new(-1.0, -1.0, 0.0),
                        Vector::new(1.0, -1.0, 0.0),
                        Vector::new(1.0, 1.0, 0.0),
                        Vector::new(-1.0, 1.0, 0.0),
                    ];
                    let mut bip_pts = ring.clone();
                    bip_pts.extend([
                        Vector::new(0.0, 0.0, h_thin),
                        Vector::new(0.0, 0.0, -h_thin),
                    ]);
                    let bip_idx = [
                        [0, 1, 4],
                        [1, 2, 4],
                        [2, 3, 4],
                        [3, 0, 4],
                        [1, 0, 5],
                        [2, 1, 5],
                        [3, 2, 5],
                        [0, 3, 5],
                    ];
                    let sad_pts: alloc::vec::Vec<_> = ring
                        .iter()
                        .map(|p| *p + Vector::Z * (h_thin * p.x * p.y))
                        .collect();
                    let flat_ref = RoundCuboid {
                        inner_shape: Cuboid::new(Vector::new(1.0, 1.0, 0.0)),
                        border_radius: 0.6,
                    }
                    .mass_properties(1.0);

                    for poly in [
                        ConvexPolyhedron::from_convex_mesh(bip_pts.clone(), &bip_idx).unwrap(),
                        ConvexPolyhedron::from_convex_hull(&bip_pts).unwrap(),
                        ConvexPolyhedron::from_convex_hull(&sad_pts).unwrap(),
                    ] {
                        let p = RoundConvexPolyhedron {
                            inner_shape: poly.clone(),
                            border_radius: 0.6,
                        }
                        .mass_properties(1.0);
                        // At h_thin <= 0.005, true bipyramid mass differs from flat square by <= 0.14%.
                        assert_relative_eq!(
                            p.mass() as f64,
                            flat_ref.mass() as f64,
                            max_relative = 2.0e-3
                        );
                        assert!(p.local_com.length() < (32.0 * Real::EPSILON).max(1.0e-6));

                        let refl = poly.scaled(Vector::new(-1.0, 1.0, 1.0)).unwrap();
                        let p_refl = RoundConvexPolyhedron {
                            inner_shape: refl,
                            border_radius: 0.6,
                        }
                        .mass_properties(1.0);
                        assert_relative_eq!(
                            p_refl.mass() as f64,
                            p.mass() as f64,
                            max_relative = tol * 4.0
                        );
                        assert!(p_refl.local_com.length() < (32.0 * Real::EPSILON).max(1.0e-6));
                    }
                }

                // Partially merged asymmetric bipyramid (top faces merge to 1 quad, bottom stays 4 triangles):
                // Adjacent triangle normals differ by ~ h^2, while constructor merging tests
                // `1 - dot < DEFAULT_EPSILON.sqrt()`, so `h = DEFAULT_EPSILON^(1/4)` is the threshold!
                let h_thresh = crate::math::DEFAULT_EPSILON.sqrt().sqrt();
                let h_top = h_thresh * 0.25;
                let h_bot = h_thresh * 4.0;
                let hm_pts = alloc::vec![
                    Vector::new(-1.0, -1.0, 0.0),
                    Vector::new(1.0, -1.0, 0.0),
                    Vector::new(1.0, 1.0, 0.0),
                    Vector::new(-1.0, 1.0, 0.0),
                    Vector::new(0.0, 0.0, h_top),
                    Vector::new(0.0, 0.0, -h_bot),
                ];
                let hm_idx = [
                    [0, 1, 4],
                    [1, 2, 4],
                    [2, 3, 4],
                    [3, 0, 4],
                    [1, 0, 5],
                    [2, 1, 5],
                    [3, 2, 5],
                    [0, 3, 5],
                ];
                let half_merged = ConvexPolyhedron::from_convex_mesh(hm_pts, &hm_idx).unwrap();
                assert_eq!(half_merged.faces().len(), 5);
                let hm_props = RoundConvexPolyhedron {
                    inner_shape: half_merged,
                    border_radius: 0.6,
                }
                .mass_properties(1.0);
                assert!(hm_props.local_com.x.abs() < 32.0 * Real::EPSILON);
                assert!(hm_props.local_com.y.abs() < 32.0 * Real::EPSILON);

                // 6. Subnormal-anisotropic shallow-slope bipyramid (`|n_xy| < 0.5`, scaled by
                // min positive subnormal in Z so `n_xy * sub_z == 0`, collapsing normals to ±Z
                // while equatorial vertices retain valence == 4).
                let shallow_bip = ConvexPolyhedron::from_convex_hull(&[
                    Vector::new(-1.0, -1.0, 0.0),
                    Vector::new(1.0, -1.0, 0.0),
                    Vector::new(1.0, 1.0, 0.0),
                    Vector::new(-1.0, 1.0, 0.0),
                    Vector::new(0.0, 0.0, 0.2),
                    Vector::new(0.0, 0.0, -0.2),
                ])
                .unwrap();
                #[cfg(feature = "f32")]
                let sub_z: Real = f32::from_bits(1);
                #[cfg(feature = "f64")]
                let sub_z: Real = f64::from_bits(1);
                let signs: [Real; 2] = [1.0, -1.0];
                for sx in signs {
                    let sub_wafer = shallow_bip
                        .clone()
                        .scaled(Vector::new(sx, 1.0, sub_z))
                        .unwrap();
                    assert_eq!(sub_wafer.faces().len(), 8);
                    assert!(sub_wafer
                        .vertices()
                        .iter()
                        .all(|v| v.num_adj_faces_or_edge == 4));
                    let sw_props = RoundConvexPolyhedron {
                        inner_shape: sub_wafer,
                        border_radius: 0.6,
                    }
                    .mass_properties(1.4);
                    let sw_expected = RoundCuboid {
                        inner_shape: Cuboid::new(Vector::new(1.0, 1.0, 0.0)),
                        border_radius: 0.6,
                    }
                    .mass_properties(1.4);
                    assert_relative_eq!(
                        sw_props.mass() as f64,
                        sw_expected.mass() as f64,
                        max_relative = tol * 4.0
                    );
                    assert_relative_eq!(
                        sw_props.local_com.length() as f64,
                        0.0,
                        epsilon = tol * 4.0
                    );
                    assert!(
                        mat_max_diff(
                            sw_props.reconstruct_inertia_matrix(),
                            sw_expected.reconstruct_inertia_matrix()
                        ) <= tol * sw_expected.principal_inertia().max_element() as f64 * 4.0
                    );
                }
            }

            // A single direction can pass or fail depending on how the platform rounds the
            // rotated vertices, so sweep many of them.
            #[test]
            fn slender_polyhedron_mass_is_accurate_in_every_direction() {
                let border: Real = 1.0e-4;
                let (verts, idx) = Cuboid::new(Vector::new(0.5, 0.5e-4, 0.5e-4)).to_trimesh();
                for i in 0..64 {
                    // Fibonacci sphere.
                    let z = 1.0 - (2 * i + 1) as Real / 64.0;
                    let (sin, cos) = ComplexField::sin_cos(i as Real * 2.399_963_2);
                    let r = ComplexField::sqrt(1.0 - z * z);
                    let dir = Vector::new(r * cos, r * sin, z).normalize();
                    let rot = Rotation::from_rotation_arc(Vector::X, dir);
                    let pts = verts.iter().map(|&v| rot * v).collect();
                    let poly = ConvexPolyhedron::from_convex_mesh(pts, &idx).unwrap();
                    let (expected, _, _) = quadrature_round_polyhedron(&poly, border, 1.0);
                    let props = RoundConvexPolyhedron {
                        inner_shape: poly,
                        border_radius: border,
                    }
                    .mass_properties(1.0);
                    assert_relative_eq!(
                        props.mass() as f64,
                        expected,
                        max_relative = 2.0 * eps16()
                    );
                }
            }

            #[test]
            fn off_axis_slender_polyhedron_preserves_roll_inertia() {
                // Slender rounded rod (length 1.0, cross-section & border_radius = 1e-4)
                // rotated along (1, 1, 1) / sqrt(3).
                // Without intrinsic-frame accumulation and Jacobi diagonalization, world-axis
                // diagonal covariance entries of O(1e-8) cancel the O(1e-16) roll inertia in f32
                // (+63.1% to -100% error before fix).
                let cuboid = Cuboid::new(Vector::new(0.5, 0.5e-4, 0.5e-4));
                let border: Real = 1.0e-4;
                let density: Real = 1.7;
                let rcub = RoundCuboid {
                    inner_shape: cuboid,
                    border_radius: border,
                }
                .mass_properties(density);

                let (verts, idx) = cuboid.to_trimesh();
                let diag_dir = Vector::new(1.0, 1.0, 1.0).normalize();
                let rot = Rotation::from_rotation_arc(Vector::X, diag_dir);
                let pose = Pose::from_parts(Vector::ZERO, rot);
                let rot_verts: alloc::vec::Vec<Vector> = verts.iter().map(|&v| pose * v).collect();
                let rot_poly = ConvexPolyhedron::from_convex_mesh(rot_verts, &idx).unwrap();
                let rpoly = RoundConvexPolyhedron {
                    inner_shape: rot_poly.clone(),
                    border_radius: border,
                }
                .mass_properties(density);

                // 1. Exact solver accuracy on the constructed `rot_poly` vertices against
                // independent f64 Kahan quadrature (no coordinate-quantization confound):
                let (q_mass, q_com, q_i) = quadrature_round_polyhedron(&rot_poly, border, density);
                let mut q_a = q_i;
                for _ in 0..12 {
                    for &(p, q) in &[(0usize, 1usize), (0, 2), (1, 2)] {
                        let apq = q_a[p][q];
                        if apq.abs() <= 1.0e-30 {
                            continue;
                        }
                        let tau = (q_a[q][q] - q_a[p][p]) / (2.0 * apq);
                        let t = if tau >= 0.0 {
                            1.0 / (tau + (1.0 + tau * tau).sqrt())
                        } else {
                            -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                        };
                        let c = 1.0 / (1.0 + t * t).sqrt();
                        let s = t * c;
                        let app = q_a[p][p];
                        let aqq = q_a[q][q];
                        q_a[p][p] = app - t * apq;
                        q_a[q][q] = aqq + t * apq;
                        q_a[p][q] = 0.0;
                        q_a[q][p] = 0.0;
                        let r = 3 - p - q;
                        let arp = q_a[r][p];
                        let arq = q_a[r][q];
                        q_a[r][p] = c * arp - s * arq;
                        q_a[p][r] = q_a[r][p];
                        q_a[r][q] = s * arp + c * arq;
                        q_a[q][r] = q_a[r][q];
                    }
                }
                let mut p_quad = [q_a[0][0], q_a[1][1], q_a[2][2]];
                let mut p_actual = rpoly.principal_inertia().to_array();
                p_quad.sort_by(|a, b| a.partial_cmp(b).unwrap());
                p_actual.sort_by(|a, b| a.partial_cmp(b).unwrap());

                let tol = eps16();
                assert_relative_eq!(rpoly.mass() as f64, q_mass, max_relative = tol);
                assert_relative_eq!(rpoly.local_com.x as f64, q_com[0], epsilon = tol * 4.0);
                assert_relative_eq!(rpoly.local_com.y as f64, q_com[1], epsilon = tol * 4.0);
                assert_relative_eq!(rpoly.local_com.z as f64, q_com[2], epsilon = tol * 4.0);
                // All 3 eigenvalues — including the O(1e-15) roll eigenvalue p_actual[0] —
                // match the f64 integral of `rot_poly` to O(16 * EPSILON).
                for k in 0..3 {
                    assert_relative_eq!(p_actual[k] as f64, p_quad[k], max_relative = tol * 4.0);
                }

                // 2. Rotational invariance against the unrotated analytical `RoundCuboid`,
                // bounded by physical vertex-coordinate quantization ULP(0.5) / width (width = 1e-4).
                let mut p_expected = rcub.principal_inertia().to_array();
                p_expected.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let quant_tol = (tol * 4.0).max(8.0 * (0.5 * Real::EPSILON as f64) / 1.0e-4);
                assert_relative_eq!(
                    rpoly.mass() as f64,
                    rcub.mass() as f64,
                    max_relative = quant_tol
                );
                for k in 0..3 {
                    assert_relative_eq!(
                        p_actual[k] as f64,
                        p_expected[k] as f64,
                        max_relative = quant_tol
                    );
                }

                let frame_mat = Matrix::from_quat(rpoly.principal_inertia_local_frame);
                let raw_p = rpoly.principal_inertia();
                let roll_axis = if raw_p.x <= raw_p.y && raw_p.x <= raw_p.z {
                    frame_mat.x_axis
                } else if raw_p.y <= raw_p.z {
                    frame_mat.y_axis
                } else {
                    frame_mat.z_axis
                };
                assert!(roll_axis.dot(diag_dir).abs() > 1.0 - 16.0 * Real::EPSILON);
            }
        }
    }

    #[cfg(feature = "dim2")]
    mod dim2_tests {
        use super::*;

        fn quadrature_round_polygon_2d(
            pts: &[[f64; 2]],
            b: f64,
            density: f64,
        ) -> (f64, [f64; 2], f64) {
            let n = pts.len();
            let (mut rx, mut ry) = (0.0, 0.0);
            for p in pts {
                rx += p[0];
                ry += p[1];
            }
            rx /= n as f64;
            ry /= n as f64;

            let (mut area, mut fx, mut fy, mut second) = (
                Kahan::default(),
                Kahan::default(),
                Kahan::default(),
                Kahan::default(),
            );
            let mut accum = |x: f64, y: f64, da: f64| {
                let dx = x - rx;
                let dy = y - ry;
                area.add(da);
                fx.add(dx * da);
                fy.add(dy * da);
                second.add((dx * dx + dy * dy) * da);
            };

            let p0 = pts[0];
            for k in 1..(n - 1) {
                let p1 = pts[k];
                let p2 = pts[k + 1];
                let cross = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0]);
                for iu in 0..16 {
                    let u = 0.5 * (GL16_X[iu] + 1.0);
                    let wu = 0.5 * GL16_W[iu];
                    for iv in 0..16 {
                        let v = (1.0 - u) * 0.5 * (GL16_X[iv] + 1.0);
                        let wv = (1.0 - u) * 0.5 * GL16_W[iv];
                        let x = (1.0 - u - v) * p0[0] + u * p1[0] + v * p2[0];
                        let y = (1.0 - u - v) * p0[1] + u * p1[1] + v * p2[1];
                        accum(x, y, cross * wu * wv);
                    }
                }
            }

            let mut normals = [[0.0; 2]; 32];
            for i in 0..n {
                let p_a = pts[i];
                let p_b = pts[(i + 1) % n];
                let dx = p_b[0] - p_a[0];
                let dy = p_b[1] - p_a[1];
                let len = dx.hypot(dy);
                let (ex, ey) = (dx / len, dy / len);
                let (nx, ny) = (ey, -ex);
                normals[i] = [nx, ny];

                for is in 0..16 {
                    let s = 0.5 * len * (GL16_X[is] + 1.0);
                    let ws = 0.5 * len * GL16_W[is];
                    for it in 0..16 {
                        let t = 0.5 * b * (GL16_X[it] + 1.0);
                        let wt = 0.5 * b * GL16_W[it];
                        accum(p_a[0] + ex * s + nx * t, p_a[1] + ey * s + ny * t, ws * wt);
                    }
                }
            }
            for i in 0..n {
                let np = normals[(i + n - 1) % n];
                let nc = normals[i];
                let alpha = (np[0] * nc[1] - np[1] * nc[0]).atan2(np[0] * nc[0] + np[1] * nc[1]);
                let (tx, ty) = (-np[1], np[0]);
                for ia in 0..16 {
                    let ang = 0.5 * alpha * (GL16_X[ia] + 1.0);
                    let wa = 0.5 * alpha * GL16_W[ia];
                    let (sa, ca) = ang.sin_cos();
                    let dx = np[0] * ca + tx * sa;
                    let dy = np[1] * ca + ty * sa;
                    for ir in 0..16 {
                        let rad = 0.5 * b * (GL16_X[ir] + 1.0);
                        let wr = 0.5 * b * GL16_W[ir];
                        accum(pts[i][0] + dx * rad, pts[i][1] + dy * rad, rad * wr * wa);
                    }
                }
            }

            let cx = fx.sum / area.sum;
            let cy = fy.sum / area.sum;
            let inertia = (second.sum - (cx * fx.sum + cy * fy.sum)) * density;
            (area.sum * density, [rx + cx, ry + cy], inertia)
        }

        // Exact closed-form 2D stadium (length L, radius b, density rho) with true 4b/(3π) semicircle centroid.
        fn exact_stadium_2d(len: f64, b: f64, rho: f64) -> (f64, f64) {
            let rect_a = 2.0 * b * len;
            let disk_a = core::f64::consts::PI * b * b;
            let area = rect_a + disk_a;
            let i_rect = rect_a * (len * len + 4.0 * b * b) / 12.0;
            let i_caps = disk_a * (0.5 * b * b + 0.25 * len * len) + (4.0 / 3.0) * len * b * b * b;
            (area * rho, (i_rect + i_caps) * rho)
        }

        #[test]
        fn round_cuboid_2d_matches_quadrature_to_16_epsilon() {
            let tol = eps16();
            for (ax, ay, b) in [
                (1.2, 0.7, 0.35),
                (0.05, 2.5, 0.9),
                (0.0, 1.4, 0.4),
                (0.0, 0.0, 0.8),
            ] {
                let shape = RoundCuboid {
                    inner_shape: Cuboid::new(Vector::new(ax, ay)),
                    border_radius: b,
                };
                let props = shape.mass_properties(2.2);
                if ax > 0.0 && ay > 0.0 {
                    let (ax64, ay64) = (ax as f64, ay as f64);
                    let pts = [[-ax64, -ay64], [ax64, -ay64], [ax64, ay64], [-ax64, ay64]];
                    let (q_m, _, q_i) = quadrature_round_polygon_2d(&pts, b as f64, 2.2);
                    assert_relative_eq!(props.mass() as f64, q_m, max_relative = tol);
                    assert_relative_eq!(props.principal_inertia() as f64, q_i, max_relative = tol);
                }
                assert_eq!(props.local_com, Vector::ZERO);
            }

            let (st_m, st_i) = exact_stadium_2d(2.8, 0.4, 2.2);
            let rcub = RoundCuboid {
                inner_shape: Cuboid::new(Vector::new(0.0, 1.4)),
                border_radius: 0.4,
            }
            .mass_properties(2.2);
            assert_relative_eq!(rcub.mass() as f64, st_m, max_relative = tol);
            assert_relative_eq!(rcub.principal_inertia() as f64, st_i, max_relative = tol);
        }

        #[test]
        fn round_triangle_and_polygon_2d_match_quadrature_to_16_epsilon() {
            let tol = eps16();
            let a = Vector::new(1.3, -0.8);
            let b_pt = Vector::new(3.7, 0.4);
            let c = Vector::new(1.9, 2.1);

            let fwd = RoundTriangle {
                inner_shape: Triangle::new(a, b_pt, c),
                border_radius: 0.45,
            }
            .mass_properties(1.6);
            let rev = RoundTriangle {
                inner_shape: Triangle::new(a, c, b_pt),
                border_radius: 0.45,
            }
            .mass_properties(1.6);

            let (q_m, q_c, q_i) = quadrature_round_polygon_2d(
                &[
                    [a.x as f64, a.y as f64],
                    [b_pt.x as f64, b_pt.y as f64],
                    [c.x as f64, c.y as f64],
                ],
                0.45,
                1.6,
            );
            for props in [fwd, rev] {
                assert_relative_eq!(props.mass() as f64, q_m, max_relative = tol);
                assert_relative_eq!(props.local_com.x as f64, q_c[0], epsilon = tol * 4.0);
                assert_relative_eq!(props.local_com.y as f64, q_c[1], epsilon = tol * 4.0);
                assert_relative_eq!(props.principal_inertia() as f64, q_i, max_relative = tol);
            }

            // Collinear 2D triangle -> exact 2D stadium
            let col = RoundTriangle {
                inner_shape: Triangle::new(a, a.lerp(b_pt, 0.25), b_pt),
                border_radius: 0.3,
            }
            .mass_properties(1.6);
            let len64 = ((b_pt.x - a.x) as f64).hypot((b_pt.y - a.y) as f64);
            let (st_m, st_i) = exact_stadium_2d(len64, 0.3, 1.6);
            assert_relative_eq!(col.mass() as f64, st_m, max_relative = tol);
            assert_relative_eq!(
                (col.local_com - a.midpoint(b_pt)).length() as f64,
                0.0,
                epsilon = tol * 4.0
            );
            assert_relative_eq!(col.principal_inertia() as f64, st_i, max_relative = tol);

            // Coincident 2D triangle -> 2D Ball
            let pt = RoundTriangle {
                inner_shape: Triangle::new(a, a, a),
                border_radius: 0.5,
            }
            .mass_properties(1.6);
            let ball = MassProperties::from_ball(1.6, 0.5);
            assert_relative_eq!(pt.mass() as f64, ball.mass() as f64, max_relative = tol);
            assert_eq!(pt.local_com, a);
            assert_relative_eq!(
                pt.principal_inertia() as f64,
                ball.principal_inertia() as f64,
                max_relative = tol
            );

            // Short third edge (below sqrt(MIN_POSITIVE)) falls back to longest-edge 2D stadium
            // rather than dropping border_radius.
            let tiny_step = Real::MIN_POSITIVE.sqrt() * 1.0e-4;
            let sliver = RoundTriangle {
                inner_shape: Triangle::new(
                    Vector::ZERO,
                    Vector::new(2.0, 0.0),
                    Vector::new(2.0, tiny_step),
                ),
                border_radius: 0.5,
            }
            .mass_properties(1.8);
            let (sl_m, sl_i) = exact_stadium_2d(2.0, 0.5, 1.8);
            assert_relative_eq!(sliver.mass() as f64, sl_m, max_relative = tol * 2.0);
            assert_relative_eq!(sliver.local_com.x as f64, 1.0, epsilon = tol * 2.0);
            assert_relative_eq!(sliver.local_com.y as f64, 0.0, epsilon = tol * 2.0);
            assert_relative_eq!(
                sliver.principal_inertia() as f64,
                sl_i,
                max_relative = tol * 2.0
            );

            // Sub-sqrt(MIN_POSITIVE) segment-like 2D triangle converges to Ball(border_radius)
            // in mass, local_com, and principal_inertia.
            let s2d = Real::MIN_POSITIVE.sqrt() * 1.0e-4;
            let tiny2d = RoundTriangle {
                inner_shape: Triangle::new(
                    Vector::new(-s2d, 0.0),
                    Vector::new(s2d, 0.0),
                    Vector::ZERO,
                ),
                border_radius: 0.45,
            }
            .mass_properties(1.6);
            let ball2d = crate::shape::Ball::new(0.45).mass_properties(1.6);
            assert_eq!(tiny2d.local_com, Vector::ZERO);
            assert_relative_eq!(
                tiny2d.mass() as f64,
                ball2d.mass() as f64,
                max_relative = tol
            );
            assert_relative_eq!(
                tiny2d.principal_inertia() as f64,
                ball2d.principal_inertia() as f64,
                max_relative = tol
            );

            // Uniform 2D scale-law tests down to the IEEE-754 MassProperties inverse-mass
            // and inverse-inertia representable floors (mass >= 64 / Real::MAX, inertia >= 64 / Real::MAX).
            let base2d_pts = [
                Vector::new(0.3, -0.4),
                Vector::new(2.1, 0.5),
                Vector::new(0.8, 1.7),
            ];
            let base2d_b: Real = 0.55;
            let base2d_props = RoundTriangle {
                inner_shape: Triangle::new(base2d_pts[0], base2d_pts[1], base2d_pts[2]),
                border_radius: base2d_b,
            }
            .mass_properties(1.6);

            let s2_mass = (64.0 / Real::MAX).sqrt();
            let scaled2_m = RoundTriangle {
                inner_shape: Triangle::new(
                    base2d_pts[0] * s2_mass,
                    base2d_pts[1] * s2_mass,
                    base2d_pts[2] * s2_mass,
                ),
                border_radius: base2d_b * s2_mass,
            }
            .mass_properties(1.6);
            let s2_m2 = s2_mass * s2_mass;
            assert!(scaled2_m.mass() > 0.0 && scaled2_m.inv_mass.is_finite());
            assert_relative_eq!(
                (scaled2_m.mass() / s2_m2) as f64,
                base2d_props.mass() as f64,
                max_relative = tol * 4.0
            );
            assert_relative_eq!(
                ((scaled2_m.local_com / s2_mass) - base2d_props.local_com).length() as f64,
                0.0,
                epsilon = tol * 4.0
            );

            let s2_iner = (64.0 / Real::MAX).sqrt().sqrt();
            let scaled2_i = RoundTriangle {
                inner_shape: Triangle::new(
                    base2d_pts[0] * s2_iner,
                    base2d_pts[1] * s2_iner,
                    base2d_pts[2] * s2_iner,
                ),
                border_radius: base2d_b * s2_iner,
            }
            .mass_properties(1.6);
            let s2_i2 = s2_iner * s2_iner;
            let s2_i4 = s2_i2 * s2_i2;
            assert!(
                scaled2_i.principal_inertia() > 0.0 && scaled2_i.inv_principal_inertia.is_finite()
            );
            assert_relative_eq!(
                (scaled2_i.mass() / s2_i2) as f64,
                base2d_props.mass() as f64,
                max_relative = tol * 4.0
            );
            assert_relative_eq!(
                ((scaled2_i.local_com / s2_iner) - base2d_props.local_com).length() as f64,
                0.0,
                epsilon = tol * 4.0
            );
            assert_relative_eq!(
                (scaled2_i.principal_inertia() / s2_i4) as f64,
                base2d_props.principal_inertia() as f64,
                max_relative = tol * 4.0
            );

            #[cfg(feature = "alloc")]
            {
                let verts = alloc::vec![
                    Vector::new(2.0, -1.0),
                    Vector::new(4.5, -0.4),
                    Vector::new(5.2, 1.3),
                    Vector::new(3.8, 2.9),
                    Vector::new(1.7, 2.4),
                    Vector::new(1.1, 0.6),
                ];
                let poly = ConvexPolygon::from_convex_polyline(verts.clone()).unwrap();
                let rpoly = RoundConvexPolygon {
                    inner_shape: poly,
                    border_radius: 0.55,
                }
                .mass_properties(2.1);

                let pts64: alloc::vec::Vec<[f64; 2]> =
                    verts.iter().map(|v| [v.x as f64, v.y as f64]).collect();
                let (qm, qc, qi) = quadrature_round_polygon_2d(&pts64, 0.55, 2.1);
                assert_relative_eq!(rpoly.mass() as f64, qm, max_relative = tol);
                assert_relative_eq!(rpoly.local_com.x as f64, qc[0], epsilon = tol * 4.0);
                assert_relative_eq!(rpoly.local_com.y as f64, qc[1], epsilon = tol * 4.0);
                assert_relative_eq!(rpoly.principal_inertia() as f64, qi, max_relative = tol);

                // Near-collinear vertex simplification bound:
                // ConvexPolygon::from_convex_polyline prunes vertices with 1 - cos(alpha) < sqrt(DEFAULT_EPSILON).
                // On the pruned polygon, RoundConvexPolygon matches quadrature to 16 * EPSILON,
                // while the area difference against the unpruned polygon (`from_convex_polyline_unmodified`)
                // is bounded by the pruned cap triangle + boundary shift O(L*(L + b)*sqrt(sqrt(DEFAULT_EPSILON))).
                let eps_turn = crate::math::DEFAULT_EPSILON.sqrt();
                let sag = (0.5 * eps_turn).sqrt(); // turning angle alpha ~ sqrt(2 * sag^2) < sqrt(2 * eps_turn)
                let near_collinear = alloc::vec![
                    Vector::new(0.0, 0.0),
                    Vector::new(1.0, -sag * 0.5),
                    Vector::new(2.0, 0.0),
                    Vector::new(2.0, 1.5),
                    Vector::new(0.0, 1.5),
                ];
                let pruned = ConvexPolygon::from_convex_polyline(near_collinear.clone()).unwrap();
                let unpruned =
                    ConvexPolygon::from_convex_polyline_unmodified(near_collinear.clone()).unwrap();
                assert_eq!(pruned.points().len(), 4);
                assert_eq!(unpruned.points().len(), 5);

                let mp_pruned = RoundConvexPolygon {
                    inner_shape: pruned.clone(),
                    border_radius: 0.35,
                }
                .mass_properties(1.8);
                let mp_unpruned = RoundConvexPolygon {
                    inner_shape: unpruned,
                    border_radius: 0.35,
                }
                .mass_properties(1.8);

                let pruned64: alloc::vec::Vec<[f64; 2]> = pruned
                    .points()
                    .iter()
                    .map(|v| [v.x as f64, v.y as f64])
                    .collect();
                let (qp_m, qp_c, qp_i) = quadrature_round_polygon_2d(&pruned64, 0.35, 1.8);
                assert_relative_eq!(mp_pruned.mass() as f64, qp_m, max_relative = tol);
                assert_relative_eq!(mp_pruned.local_com.x as f64, qp_c[0], epsilon = tol * 4.0);
                assert_relative_eq!(mp_pruned.local_com.y as f64, qp_c[1], epsilon = tol * 4.0);
                assert_relative_eq!(
                    mp_pruned.principal_inertia() as f64,
                    qp_i,
                    max_relative = tol
                );

                // Geometric area loss from pruning a single vertex of turning angle alpha on chord L = 2:
                // Delta A_inner = 0.5 * 2.0 * (0.5 * sag) = 0.5 * sag, plus perimeter reduction O(sag^2 * b).
                let expected_dm = 1.8 * (0.5 * sag as f64);
                let actual_dm = (mp_unpruned.mass() - mp_pruned.mass()) as f64;
                assert!((actual_dm - expected_dm).abs() <= 1.0e-3 * expected_dm + tol * qp_m);

                // 2D subnormal & reflected RoundCuboid checks: finite, NaN-free, reflection-invariant.
                let sub2 = Real::MIN_POSITIVE * 0.25;
                if sub2 > 0.0 {
                    let sub_poly = pruned.clone().scaled(Vector::splat(sub2)).unwrap();
                    let sub_ball = RoundConvexPolygon {
                        inner_shape: sub_poly.clone(),
                        border_radius: 0.45,
                    }
                    .mass_properties(1.8);
                    let ball2 = MassProperties::from_ball(1.8, 0.45);
                    assert_relative_eq!(
                        sub_ball.mass() as f64,
                        ball2.mass() as f64,
                        max_relative = tol * 4.0
                    );
                    assert_relative_eq!(
                        sub_ball.principal_inertia() as f64,
                        ball2.principal_inertia() as f64,
                        max_relative = tol * 4.0
                    );

                    let dbl_sub_poly = RoundConvexPolygon {
                        inner_shape: sub_poly,
                        border_radius: sub2,
                    }
                    .mass_properties(1.8);
                    assert_eq!(dbl_sub_poly.mass(), 0.0);
                    assert!(dbl_sub_poly.local_com.is_finite());
                    assert!(dbl_sub_poly.principal_inertia().is_finite());

                    let dbl_sub_tri2 = RoundTriangle {
                        inner_shape: Triangle::new(
                            Vector::ZERO,
                            Vector::new(sub2, 0.0),
                            Vector::new(0.0, sub2),
                        ),
                        border_radius: sub2,
                    }
                    .mass_properties(1.8);
                    assert_eq!(dbl_sub_tri2.mass(), 0.0);
                    assert!(dbl_sub_tri2.local_com.is_finite());
                    assert!(dbl_sub_tri2.principal_inertia().is_finite());
                }

                let rcub2_pos = RoundCuboid {
                    inner_shape: Cuboid::new(Vector::new(1.2, 0.7)),
                    border_radius: 0.35,
                }
                .mass_properties(1.8);
                let rcub2_refl = RoundCuboid {
                    inner_shape: Cuboid::new(Vector::new(1.2, 0.7)).scaled(Vector::new(-1.0, 1.0)),
                    border_radius: 0.35,
                }
                .mass_properties(1.8);
                assert_eq!(rcub2_refl, rcub2_pos);
            }
        }
    }
}
