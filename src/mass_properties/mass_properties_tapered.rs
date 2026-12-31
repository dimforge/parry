use crate::mass_properties::MassProperties;
#[cfg(not(feature = "std"))]
use crate::math::ComplexField;
use crate::math::{Real, Rotation, Vector};
use num::Zero;

/// Evaluates `∫ r(y)^2 dy`, `∫ y r(y)^2 dy`, `∫ r(y)^4 dy`, and `∫ y^2 r(y)^2 dy`
/// over `[y_a, y_b]` for `r(y)^2 = c0 + c1*y + c2*y^2` in `f64`, centered at
/// midpoint `y_m = 0.5*(y_a + y_b)` to prevent subtractive cancellation on thin caps.
#[inline]
fn poly_slab_moments_f64(y_a: f64, y_b: f64, c0: f64, c1: f64, c2: f64) -> (f64, f64, f64, f64) {
    let ym = 0.5 * (y_a + y_b);
    let d = 0.5 * (y_b - y_a);
    if d <= 0.0 {
        return (0.0, 0.0, 0.0, 0.0);
    }
    let a0 = c0 + c1 * ym + c2 * ym * ym;
    let a1 = c1 + 2.0 * c2 * ym;
    let a2 = c2;

    let d2 = d * d;
    let d3 = d2 * d;
    let d4 = d2 * d2;

    let i_r2 = 2.0 * d * (a0 + a2 * d2 / 3.0);
    let i_ur2 = 2.0 * a1 * d3 / 3.0;
    let i_yr2 = ym * i_r2 + i_ur2;
    let i_r4 = 2.0 * d * (a0 * a0 + (2.0 * a0 * a2 + a1 * a1) * d2 / 3.0 + (a2 * a2) * d4 / 5.0);
    let i_u2r2 = 2.0 * d3 * (a0 / 3.0 + a2 * d2 / 5.0);
    let i_y2r2 = ym * ym * i_r2 + 2.0 * ym * i_ur2 + i_u2r2;

    (i_r2, i_yr2, i_r4, i_y2r2)
}

impl MassProperties {
    /// Closed-form mass properties of a Y-aligned circular frustum (`TaperedCylinder`).
    #[allow(clippy::unnecessary_cast)]
    pub fn from_tapered_cylinder(
        density: Real,
        half_height: Real,
        radius_bottom: Real,
        radius_top: Real,
    ) -> Self {
        let rho = density as f64;
        let h = (half_height as f64).abs();
        let rb = (radius_bottom as f64).max(0.0);
        let rt = (radius_top as f64).max(0.0);
        let s2 = rb * rb + rb * rt + rt * rt;
        if rho <= 0.0 || h <= 0.0 || s2 <= 0.0 {
            return Self::zero();
        }

        let height = 2.0 * h;
        let pi = core::f64::consts::PI;
        let vol = (pi * height / 3.0) * s2;
        let mass = rho * vol;
        let com_y = h * (rt * rt - rb * rb) / (2.0 * s2);

        let s4 = rb.powi(4) + rb.powi(3) * rt + rb * rb * rt * rt + rb * rt.powi(3) + rt.powi(4);
        let iyy = rho * (pi * height / 10.0) * s4;
        let int_y2_r2 = (2.0 * h.powi(3) / 15.0) * (2.0 * rb * rb + rb * rt + 2.0 * rt * rt);
        let ixx_origin = 0.5 * iyy + rho * pi * int_y2_r2;
        let ixx_com = (ixx_origin - mass * com_y * com_y).max(0.0);

        Self::with_principal_inertia_frame(
            Vector::new(0.0, com_y as Real, 0.0),
            mass as Real,
            Vector::new(ixx_com as Real, iyy.max(0.0) as Real, ixx_com as Real),
            Rotation::IDENTITY,
        )
    }

    /// Closed-form Archimedes slice mass properties of a Y-aligned `TaperedCapsule`.
    #[allow(clippy::unnecessary_cast)]
    pub fn from_tapered_capsule(
        density: Real,
        half_height: Real,
        radius_bottom: Real,
        radius_top: Real,
    ) -> Self {
        let rho = density as f64;
        let h = (half_height as f64).abs();
        let rb = (radius_bottom as f64).max(0.0);
        let rt = (radius_top as f64).max(0.0);
        if rho <= 0.0 || (rb <= 0.0 && rt <= 0.0) {
            return Self::zero();
        }

        let height = 2.0 * h;
        let dr = rb - rt;
        let pi = core::f64::consts::PI;

        // Degenerate containment: one sphere encloses the other completely.
        if height <= dr.abs() {
            let (r, cy) = if rb >= rt { (rb, -h) } else { (rt, h) };
            let mass = rho * (4.0 / 3.0) * pi * r.powi(3);
            let iner = 0.4 * mass * r * r;
            return Self::with_principal_inertia_frame(
                Vector::new(0.0, cy as Real, 0.0),
                mass as Real,
                Vector::new(iner as Real, iner as Real, iner as Real),
                Rotation::IDENTITY,
            );
        }

        let sin_t = dr / height;
        let cos_t = (1.0 - sin_t * sin_t).max(0.0).sqrt();
        let y1 = -h + rb * sin_t;
        let y2 = h + rt * sin_t;
        let r1 = rb * cos_t;
        let r2 = rt * cos_t;

        let s1 = poly_slab_moments_f64(-h - rb, y1, rb * rb - h * h, -2.0 * h, -1.0);
        let s2 = if y2 > y1 {
            let slope = (r2 - r1) / (y2 - y1);
            let r0 = r1 - slope * y1;
            poly_slab_moments_f64(y1, y2, r0 * r0, 2.0 * r0 * slope, slope * slope)
        } else {
            (0.0, 0.0, 0.0, 0.0)
        };
        let s3 = poly_slab_moments_f64(y2, h + rt, rt * rt - h * h, 2.0 * h, -1.0);

        let i_r2 = s1.0 + s2.0 + s3.0;
        if i_r2 <= 0.0 {
            return Self::zero();
        }
        let i_yr2 = s1.1 + s2.1 + s3.1;
        let i_r4 = s1.2 + s2.2 + s3.2;
        let i_y2r2 = s1.3 + s2.3 + s3.3;

        let vol = pi * i_r2;
        let mass = rho * vol;
        let com_y = i_yr2 / i_r2;
        let iyy = rho * 0.5 * pi * i_r4;
        let ixx_origin = 0.5 * iyy + rho * pi * i_y2r2;
        let ixx_com = (ixx_origin - mass * com_y * com_y).max(0.0);

        Self::with_principal_inertia_frame(
            Vector::new(0.0, com_y as Real, 0.0),
            mass as Real,
            Vector::new(ixx_com as Real, iyy.max(0.0) as Real, ixx_com as Real),
            Rotation::IDENTITY,
        )
    }
}

#[cfg(test)]
mod tests {
    use crate::mass_properties::MassProperties;
    use crate::math::{Real, Vector};
    use crate::shape::{TaperedCapsule, TaperedCylinder};

    #[test]
    fn tapered_cylinder_matches_cone_and_cylinder_limits() {
        let cyl = MassProperties::from_cylinder(750.0, 0.6, 0.35);
        let tap_cyl = MassProperties::from_tapered_cylinder(750.0, 0.6, 0.35, 0.35);
        assert!((cyl.mass() - tap_cyl.mass()).abs() < 1e-4);
        assert!((cyl.local_com - tap_cyl.local_com).length() < 1e-6);
        assert!((cyl.principal_inertia() - tap_cyl.principal_inertia()).length() < 1e-4);

        let cone = MassProperties::from_cone(750.0, 0.8, 0.4);
        let tap_cone = MassProperties::from_tapered_cylinder(750.0, 0.8, 0.4, 0.0);
        assert!((cone.mass() - tap_cone.mass()).abs() < 1e-4);
        assert!((cone.local_com - tap_cone.local_com).length() < 1e-6);
        assert!((cone.principal_inertia() - tap_cone.principal_inertia()).length() < 1e-4);

        let inv_cone = MassProperties::from_tapered_cylinder(750.0, 0.8, 0.0, 0.4);
        assert!((cone.mass() - inv_cone.mass()).abs() < 1e-4);
        assert!((inv_cone.local_com.y - 0.4).abs() < 1e-6);
    }

    #[test]
    fn tapered_capsule_matches_wobby_toy_and_capsule_limits() {
        let cap = MassProperties::from_capsule(
            500.0,
            Vector::new(0.0, -0.4, 0.0),
            Vector::new(0.0, 0.4, 0.0),
            0.25,
        );
        let tap_cap = MassProperties::from_tapered_capsule(500.0, 0.4, 0.25, 0.25);
        assert!((cap.mass() - tap_cap.mass()).abs() < 1e-4);
        assert!((cap.local_com - tap_cap.local_com).length() < 1e-6);
        assert!((cap.principal_inertia() - tap_cap.principal_inertia()).length() < 1e-4);

        // Official Khronos WobbyToy dimensions: height=0.5498, radiusBottom=0.389, radiusTop=0.25
        let wobby = MassProperties::from_tapered_capsule(1.0, 0.5498 * 0.5, 0.389, 0.25);
        assert!((wobby.mass() - 0.34655557 as Real).abs() < 1e-5);
        assert!((wobby.local_com.y - (-0.13553770 as Real)).abs() < 1e-5);
        let iner = wobby.principal_inertia() / wobby.mass();
        assert!((iner.x - 0.10291255 as Real).abs() < 1e-5);
        assert!((iner.y - 0.05592663 as Real).abs() < 1e-5);
        assert!((iner.z - 0.10291255 as Real).abs() < 1e-5);
    }

    #[cfg(feature = "alloc")]
    #[test]
    fn tapered_trimesh_mass_converges_to_closed_form() {
        let frustum = TaperedCylinder::new(0.45, 0.38, 0.19);
        let (v1, i1) = frustum.to_trimesh(128);
        let m_exact = MassProperties::from_tapered_cylinder(1000.0, 0.45, 0.38, 0.19);
        let m_mesh = MassProperties::from_trimesh(1000.0, &v1, &i1);
        assert!((m_exact.mass() - m_mesh.mass()).abs() / m_exact.mass() < 1e-3);
        assert!((m_exact.local_com.y - m_mesh.local_com.y).abs() < 1e-4);

        let tcap = TaperedCapsule::new(0.35, 0.32, 0.18);
        let (v2, i2) = tcap.to_trimesh(96, 48);
        let c_exact = MassProperties::from_tapered_capsule(1000.0, 0.35, 0.32, 0.18);
        let c_mesh = MassProperties::from_trimesh(1000.0, &v2, &i2);
        assert!((c_exact.mass() - c_mesh.mass()).abs() / c_exact.mass() < 2e-3);
        assert!((c_exact.local_com.y - c_mesh.local_com.y).abs() < 5e-4);
    }
}
