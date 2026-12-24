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

    // A_n = ∫_{-1}^s (1 - t²)^(n/2) dt. Integration by parts gives
    // (n + 1) A_n = s c^n + n A_{n-2}. The angle is asin(s).
    let a0 = 1.0 + s;
    let a1 = (Real::frac_pi_2() + angle + s * c) * 0.5;
    let a2 = (s * c2 + 2.0 * a0) / 3.0;
    let a3 = (s * c2 * c + 3.0 * a1) / 4.0;
    let a4 = (s * c4 + 4.0 * a2) / 5.0;

    // Inserting t or t² into A_n gives -c^(n+2)/(n+2) or A_n - A_{n+2}.
    End {
        volume: b * (r2 * a0 + 2.0 * r * b * a1 + b2 * a2),
        first: -b2 * c2 * (r2 * 0.5 + 2.0 * r * b * c / 3.0 + b2 * c2 * 0.25),
        second: b2 * b * (r2 * (a0 - a2) + 2.0 * r * b * (a1 - a3) + b2 * (a2 - a4)),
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
    let (s, c, angle) = if delta == 0.0 {
        (0.0, 1.0, 0.0)
    } else {
        let length = ComplexField::hypot(height, delta);
        (
            delta / length,
            height / length,
            RealField::atan2(delta, height),
        )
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
    let side_first = -height * h * (2.0 / 3.0) * m * d;
    let side_second = height * h * h * (m2 / 3.0 + d2 / 5.0);
    let side_fourth = height * (m2 * m2 + 2.0 * m2 * d2 + d2 * d2 / 5.0);

    // Reflect the upper end and translate all three sections to the local origin.
    let volume = side_volume + lower.volume + upper.volume;
    let first = side_first
        + shift * side_volume
        + h * (upper.volume - lower.volume)
        + (lower.first - upper.first);
    let second = side_second
        + shift * (2.0 * side_first + shift * side_volume)
        + lower.second
        + upper.second
        + h * h * (lower.volume + upper.volume)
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
        let h = shape.inner_shape.half_height;
        let r = shape.inner_shape.radius;
        if shape.border_radius == 0.0 {
            return Self::from_cone(density, h, r);
        }
        // A zero-height cone is a disk, with identical rims on both sides.
        let top = if h == 0.0 { r } else { 0.0 };
        rounded_frustum(density, h, r, top, shape.border_radius)
    }

    pub(crate) fn from_round_cylinder(density: Real, shape: &RoundCylinder) -> Self {
        let h = shape.inner_shape.half_height;
        let r = shape.inner_shape.radius;
        if shape.border_radius == 0.0 {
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

    // Integrate disks in f64 without splitting the profile at the analytic joins.
    // At a given y, maximize the inner radius at u plus sqrt(b² - (y-u)²).
    // The unconstrained maximum on a line of slope -k is u = y - bk/sqrt(1+k²).
    fn quadrature(h: Real, r: Real, b: Real, density: Real, cone: bool) -> [f64; 4] {
        let (h, r, b) = (h as f64, r as f64, b as f64);
        let k = if cone && h > 0.0 { r / (2.0 * h) } else { 0.0 };
        let offset = b * k / ComplexField::sqrt(1.0 + k * k);
        let (mut mass, mut first, mut axial, mut transverse) = (0.0, 0.0, 0.0, 0.0);
        const N: usize = 32_768;
        for i in 0..N {
            // Midpoint rule with a cubic change of variable to resolve both poles.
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
        let [mass, y, axial, transverse] = quadrature(h, r, b, density, cone);
        let tol = (16.0 * Real::EPSILON as f64).max(1.0e-8);
        assert_relative_eq!(props.mass() as f64, mass, max_relative = tol);
        assert_relative_eq!(props.local_com.y as f64, y, epsilon = tol * (h + b) as f64);
        assert_relative_eq!(inertia.y as f64, axial, max_relative = tol);
        assert_relative_eq!(inertia.x as f64, transverse, max_relative = tol);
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
