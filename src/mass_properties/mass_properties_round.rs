use crate::mass_properties::MassProperties;
use crate::math::{ComplexField, Real, RealField, Vector};
use crate::shape::{RoundCone, RoundCylinder};

// Disk integrals without the common factor π. The axial coordinate is measured
// from the center of the end face, with positive y pointing into the shape.
struct End {
    volume: Real, // ∫ q² dy, where q is the disk radius
    first: Real,  // ∫ y q² dy
    second: Real, // ∫ y² q² dy
    fourth: Real, // ∫ q⁴ dy
}

// On the rounded end, y = b t and q = r + b sqrt(1 - t²), for -1 ≤ t ≤ s.
// The side normal has radial and axial components c and s at the join.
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

impl MassProperties {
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

    pub(crate) fn from_round_cylinder(density: Real, shape: &RoundCylinder) -> Self {
        let h = shape.inner_shape.half_height.abs();
        let r = shape.inner_shape.radius.abs();
        if shape.border_radius <= 0.0 {
            return Self::from_cylinder(density, h, r);
        }
        rounded_frustum(density, h, r, r, shape.border_radius)
    }
}

#[cfg(test)]
#[cfg_attr(feature = "f64", expect(clippy::unnecessary_cast))]
mod tests {
    use crate::math::{ComplexField, Real, Rotation, Vector};
    use crate::shape::{Cone, Cylinder, RoundCone, RoundCylinder, Shape};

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

    #[inline]
    fn eps16() -> f64 {
        16.0 * Real::EPSILON as f64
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

    // Unsplit 32,768-point midpoint quadrature (independent of analytic join formulas).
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
            let radius = r - k * (u + h) + ComplexField::sqrt((b * b - (y - u) * (y - u)).max(0.0));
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

        let [mass, y, axial, transverse] = quadrature_rev_gl(h, r, b, density, cone);
        let tol = eps16();
        assert_relative_eq!(props.mass() as f64, mass, max_relative = tol);
        assert_relative_eq!(props.local_com.y as f64, y, epsilon = tol * (h + b) as f64);
        assert_relative_eq!(inertia.y as f64, axial, max_relative = tol);
        assert_relative_eq!(inertia.x as f64, transverse, max_relative = tol);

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
        assert_eq!(
            cone.mass_properties(2.0),
            cone.inner_shape.mass_properties(2.0)
        );
        assert_eq!(
            cylinder.mass_properties(2.0),
            cylinder.inner_shape.mass_properties(2.0)
        );
    }
}
