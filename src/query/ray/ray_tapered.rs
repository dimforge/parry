#[cfg(not(feature = "std"))]
use crate::math::ComplexField;
use crate::math::{Real, Vector};
use crate::query::{Ray, RayCast, RayIntersection};
use crate::shape::{FeatureId, TaperedCapsule, TaperedCylinder};

/// Closed-form 1D ray interval `[t_enter, t_exit]` with outward surface normals `(n_enter, n_exit)`
/// for the truncated circular cone `{ y ∈ [y_lo, y_hi], x² + z² ≤ r(y)² }` where `r(y_lo) = r_lo ≥ 0`
/// and `r(y_hi) = r_hi ≥ 0`.
#[inline]
fn frustum_ray_interval(
    orig: Vector,
    dir: Vector,
    y_lo: Real,
    y_hi: Real,
    r_lo: Real,
    r_hi: Real,
) -> Option<(Real, Vector, Real, Vector)> {
    let height = y_hi - y_lo;
    if height <= 0.0 {
        return None;
    }

    let (ty0, n0, ty1, n1) = if dir.y == 0.0 {
        if orig.y < y_lo || orig.y > y_hi {
            return None;
        }
        (
            -Real::MAX,
            Vector::new(0.0, -1.0, 0.0),
            Real::MAX,
            Vector::new(0.0, 1.0, 0.0),
        )
    } else {
        let t_a = (y_lo - orig.y) / dir.y;
        let t_b = (y_hi - orig.y) / dir.y;
        if t_a <= t_b {
            (
                t_a,
                Vector::new(0.0, -1.0, 0.0),
                t_b,
                Vector::new(0.0, 1.0, 0.0),
            )
        } else {
            (
                t_b,
                Vector::new(0.0, 1.0, 0.0),
                t_a,
                Vector::new(0.0, -1.0, 0.0),
            )
        }
    };

    let k = (r_hi - r_lo) / height;
    let r0 = r_lo - k * y_lo;
    let big_r0 = r0 + k * orig.y;
    let big_r1 = k * dir.y;

    let a = dir.x * dir.x + dir.z * dir.z - big_r1 * big_r1;
    let b = orig.x * dir.x + orig.z * dir.z - big_r0 * big_r1;
    let c = orig.x * orig.x + orig.z * orig.z - big_r0 * big_r0;

    let lat_normal = |t: Real| -> Vector {
        let p = orig + dir * t;
        let ry = (r0 + k * p.y).max(0.0);
        let raw = Vector::new(p.x, -k * ry, p.z);
        let len = raw.length();
        if len > 1e-12 {
            raw / len
        } else if k < 0.0 {
            Vector::Y
        } else {
            -Vector::Y
        }
    };

    let clip_with = |c0: Real,
                     c1: Real,
                     use_lat0: bool,
                     use_lat1: bool|
     -> Option<(Real, Vector, Real, Vector)> {
        let t_in = ty0.max(c0);
        let t_out = ty1.min(c1);
        if t_in > t_out {
            return None;
        }
        let n_in = if use_lat0 && c0 > ty0 {
            lat_normal(t_in)
        } else {
            n0
        };
        let n_out = if use_lat1 && c1 < ty1 {
            lat_normal(t_out)
        } else {
            n1
        };
        Some((t_in, n_in, t_out, n_out))
    };

    if a != 0.0 {
        // Expand b² - ac in the transverse plane to avoid subtracting two
        // large squared distances for long, nearly radial rays.
        let ux = big_r0 * dir.x - big_r1 * orig.x;
        let uz = big_r0 * dir.z - big_r1 * orig.z;
        let cross = orig.x * dir.z - orig.z * dir.x;
        let disc = ux * ux + uz * uz - cross * cross;
        if disc < 0.0 {
            return if a < 0.0 {
                Some((ty0, n0, ty1, n1))
            } else {
                None
            };
        }

        // Recover the smaller-magnitude root by Vieta's formula, even
        // for rays nearly parallel to a generator. A double root at the
        // apex has b == c == 0 and must not evaluate 0/0.
        let q = -b - disc.sqrt().copysign(b);
        let t0 = q / a;
        let t1 = if q == 0.0 { t0 } else { c / q };
        let lo = t0.min(t1);
        let hi = t0.max(t1);
        if a > 0.0 {
            // Note: since `ty0..ty1` already restricts `r(t)` to `[min(r_lo, r_hi), max(r_lo, r_hi)] >= 0`,
            // any sub-interval `[lo, hi] ∩ [ty0, ty1]` automatically lies in the `r(t) >= 0` nappe
            // (at the apex `r(t_apex) = 0`, `f(t_apex) = x^2 + z^2 >= 0` separates the two nappes).
            clip_with(lo, hi, true, true)
        } else if big_r1 > 0.0 {
            // `a < 0`: `f(t) <= 0` outside `(lo, hi)`, and `lo <= t_apex <= hi`, so only `t >= hi` has `r(t) >= 0`.
            clip_with(hi, Real::MAX, true, false)
        } else {
            // `a < 0` and `big_r1 < 0` (`big_r1 == 0` implies `a >= 0`): only `t <= lo` has `r(t) >= 0`.
            clip_with(-Real::MAX, lo, false, true)
        }
    } else if b != 0.0 {
        let t_lin = -c / (2.0 * b);
        if b > 0.0 {
            clip_with(-Real::MAX, t_lin, false, true)
        } else {
            clip_with(t_lin, Real::MAX, true, false)
        }
    } else if c <= 0.0 {
        Some((ty0, n0, ty1, n1))
    } else {
        None
    }
}

#[inline]
fn ball_ray_interval(
    orig: Vector,
    dir: Vector,
    center_y: Real,
    radius: Real,
) -> Option<(Real, Vector, Real, Vector)> {
    if radius <= 0.0 {
        return None;
    }
    let d_orig = orig - Vector::new(0.0, center_y, 0.0);
    let a = dir.length_squared();
    let b = d_orig.dot(dir);
    let c = d_orig.length_squared() - radius * radius;
    if a == 0.0 {
        return if c <= 0.0 {
            Some((0.0, Vector::Y, 0.0, Vector::Y))
        } else {
            None
        };
    }
    let t_perp = -b / a;
    let p_perp = d_orig + dir * t_perp;
    let rem = radius * radius - p_perp.length_squared();
    if rem < 0.0 {
        return None;
    }
    let half_chord = (rem / a).sqrt();
    let t0 = t_perp - half_chord;
    let t1 = t_perp + half_chord;
    let n0 = (d_orig + dir * t0).normalize_or(Vector::Y);
    let n1 = (d_orig + dir * t1).normalize_or(Vector::Y);
    Some((t0, n0, t1, n1))
}

#[inline]
fn resolve_interval_hit(
    interval: (Real, Vector, Real, Vector),
    max_toi: Real,
    solid: bool,
) -> Option<RayIntersection> {
    let (t_in, n_in, t_out, n_out) = interval;
    if t_out < 0.0 {
        return None;
    }
    if t_in <= 0.0 {
        if solid {
            Some(RayIntersection::new(0.0, Vector::ZERO, FeatureId::Unknown))
        } else if t_out <= max_toi {
            Some(RayIntersection::new(t_out, -n_out, FeatureId::Unknown))
        } else {
            None
        }
    } else if t_in <= max_toi {
        Some(RayIntersection::new(t_in, n_in, FeatureId::Unknown))
    } else {
        None
    }
}

impl RayCast for TaperedCylinder {
    #[inline]
    fn cast_local_ray_and_get_normal(
        &self,
        ray: &Ray,
        max_time_of_impact: Real,
        solid: bool,
    ) -> Option<RayIntersection> {
        if ray.dir.length_squared() == 0.0 {
            use crate::query::PointQuery;
            return if self.contains_local_point(ray.origin) {
                Some(RayIntersection::new(0.0, Vector::ZERO, FeatureId::Unknown))
            } else {
                None
            };
        }
        let iv = frustum_ray_interval(
            ray.origin,
            ray.dir,
            -self.half_height,
            self.half_height,
            self.radius_bottom,
            self.radius_top,
        )?;
        resolve_interval_hit(iv, max_time_of_impact, solid)
    }
}

impl RayCast for TaperedCapsule {
    #[inline]
    fn cast_local_ray_and_get_normal(
        &self,
        ray: &Ray,
        max_time_of_impact: Real,
        solid: bool,
    ) -> Option<RayIntersection> {
        if ray.dir.length_squared() == 0.0 {
            use crate::query::PointQuery;
            return if self.contains_local_point(ray.origin) {
                Some(RayIntersection::new(0.0, Vector::ZERO, FeatureId::Unknown))
            } else {
                None
            };
        }
        let h = self.half_height;
        let rb = self.radius_bottom;
        let rt = self.radius_top;
        let height = 2.0 * h;
        let dr = rb - rt;

        if height <= dr.abs() {
            let (cy, r) = if rb >= rt { (-h, rb) } else { (h, rt) };
            let iv = ball_ray_interval(ray.origin, ray.dir, cy, r)?;
            return resolve_interval_hit(iv, max_time_of_impact, solid);
        }

        let sin_t = dr / height;
        let cos_t = (1.0 - sin_t * sin_t).max(0.0).sqrt();
        let y1 = -h + rb * sin_t;
        let y2 = h + rt * sin_t;
        let r1 = rb * cos_t;
        let r2 = rt * cos_t;

        let cands = [
            ball_ray_interval(ray.origin, ray.dir, -h, rb),
            frustum_ray_interval(ray.origin, ray.dir, y1, y2, r1, r2),
            ball_ray_interval(ray.origin, ray.dir, h, rt),
        ];

        let mut merged: Option<(Real, Vector, Real, Vector)> = None;
        for iv in cands.into_iter().flatten() {
            merged = Some(match merged {
                None => iv,
                Some(cur) => {
                    let (t_in, n_in) = if iv.0 < cur.0 {
                        (iv.0, iv.1)
                    } else {
                        (cur.0, cur.1)
                    };
                    let (t_out, n_out) = if iv.2 > cur.2 {
                        (iv.2, iv.3)
                    } else {
                        (cur.2, cur.3)
                    };
                    (t_in, n_in, t_out, n_out)
                }
            });
        }

        resolve_interval_hit(merged?, max_time_of_impact, solid)
    }
}

#[cfg(test)]
mod tests {
    use crate::math::{Real, Vector};
    use crate::query::{Ray, RayCast};
    use crate::shape::{TaperedCapsule, TaperedCylinder};

    #[test]
    fn tapered_axial_rays_clip_to_the_positive_cone() {
        for sign in [-1.0, 1.0] {
            let (rb, rt) = if sign > 0.0 { (0.4, 0.2) } else { (0.2, 0.4) };
            let frustum = TaperedCylinder::new(0.5, rb, rt);
            let capsule = TaperedCapsule::new(0.5, rb, rt);
            let down = |x| Ray::new(Vector::new(x, 2.0 * sign, 0.0), -Vector::Y * sign);
            assert!(frustum.cast_local_ray(&down(1.0), 4.0, true).is_none());
            assert!(capsule.cast_local_ray(&down(1.0), 4.0, true).is_none());
            // r = 0.3 - 0.2 * sign * y reaches 0.35 at sign * y = -0.25.
            let hit = frustum
                .cast_local_ray_and_get_normal(&down(0.35), 4.0, true)
                .unwrap();
            assert!((hit.time_of_impact - 2.25).abs() < 1e-6);
            assert!((hit.normal - Vector::new(1.0, 0.2 * sign, 0.0).normalize()).length() < 1e-6);
            assert!(frustum.cast_local_ray(&down(0.35), 2.0, true).is_none());
            let inside = Ray::new(Vector::new(0.25, 0.0, 0.0), Vector::Y * sign);
            let exit = frustum.cast_local_ray(&inside, 1.0, false).unwrap();
            assert!((exit - 0.25).abs() < 1e-6);
        }
    }

    #[test]
    fn tapered_ray_direction_scale_preserves_hit_position() {
        let shape = TaperedCylinder::new(0.5, 0.4, 0.2);
        for speed in [1e-13, 1e-6, 1.0, 1e6] {
            let ray = Ray::new(Vector::X, -Vector::X * speed);
            let t = shape.cast_local_ray(&ray, 2.0 / speed, true).unwrap();
            assert!((t * speed - 0.7).abs() < 1e-6);
        }
    }

    #[test]
    fn tapered_capsule_so2_raycast_invariance() {
        let h = 0.5498 * 0.5;
        let rb = 0.389;
        let rt = 0.25;
        let shape = TaperedCapsule::new(h, rb, rt);

        let sin_t = (rb - rt) / (2.0 * h);
        let cos_t = (1.0 - sin_t * sin_t).sqrt();
        let y1 = -h + rb * sin_t;
        let y2 = h + rt * sin_t;
        let r1 = rb * cos_t;
        let r2 = rt * cos_t;

        for y in [-0.45 as Real, y1, 0.5 * (y1 + y2), y2, 0.42] {
            let expected_r = if y <= y1 {
                (rb * rb - (y + h) * (y + h)).sqrt()
            } else if y >= y2 {
                (rt * rt - (y - h) * (y - h)).sqrt()
            } else {
                r1 + ((y - y1) / (y2 - y1)) * (r2 - r1)
            };

            for k in 0..24 {
                let phi = (k as Real) * (core::f64::consts::PI as Real) / 12.0;
                let (dx, dz) = (phi.cos(), phi.sin());
                let ray = Ray::new(
                    Vector::new(2.0 * dx, y, 2.0 * dz),
                    Vector::new(-dx, 0.0, -dz),
                );
                let hit = shape
                    .cast_local_ray_and_get_normal(&ray, 4.0, true)
                    .expect("ray should hit tapered capsule");
                let r_hit = 2.0 - hit.time_of_impact;
                assert!((r_hit - expected_r).abs() < 1e-6);

                // Long-range ray (100 m away) must avoid b^2 - a*c subtractive cancellation in f32
                let far = 100.0 as Real;
                let far_ray = Ray::new(
                    Vector::new(far * dx, y, far * dz),
                    Vector::new(-dx, 0.0, -dz),
                );
                let far_hit = shape
                    .cast_local_ray_and_get_normal(&far_ray, far * 2.0, true)
                    .expect("far ray should hit tapered capsule");
                let far_r = far - far_hit.time_of_impact;
                assert!((far_r - expected_r).abs() < 1e-4);
            }
        }
    }

    #[test]
    fn tapered_generator_parallel_and_double_nappe_rays() {
        // Cone frustum: half_height = 0.5, rb = 0.4 at y = -0.5, rt = 0.2 at y = 0.5.
        // Slope k = -0.2, apex at y = 1.5.
        let frustum = TaperedCylinder::new(0.5, 0.4, 0.2);
        let capsule = TaperedCapsule::new(0.5, 0.4, 0.2);

        // 1. Ray starting far above apex (y = 4.0 inside inverted upper nappe x = 0.3 < |r(4)| = 0.5)
        // aimed upward (+Y): must miss completely (never report inverted-nappe false positive).
        let up_in_upper_nappe = Ray::new(Vector::new(0.3, 4.0, 0.0), Vector::Y);
        assert!(frustum
            .cast_local_ray(&up_in_upper_nappe, 10.0, true)
            .is_none());
        assert!(capsule
            .cast_local_ray(&up_in_upper_nappe, 10.0, true)
            .is_none());

        // 2. Ray starting in upper nappe (x = 0.1, y = 3.0) aimed downward (-Y):
        // crosses upper nappe at y = 2.0 (MUST IGNORE) and hits true top cap y = 0.5 at t = 2.5.
        let down_from_upper_nappe = Ray::new(Vector::new(0.1, 3.0, 0.0), -Vector::Y);
        let hit_cap = frustum
            .cast_local_ray_and_get_normal(&down_from_upper_nappe, 10.0, true)
            .unwrap();
        assert!((hit_cap.time_of_impact - 2.5).abs() < 1e-6);
        assert!((hit_cap.normal - Vector::Y).length() < 1e-6);

        // 3. Generator-parallel ray (`a == 0`): dir = (-0.2, 1.0, 0.0) moves parallel to right flank.
        // Starting at (0.5, -1.0, 0.0), x(t) = 0.5 - 0.2*t, y(t) = -1.0 + t, r(t) = 0.3 - 0.2*(-1+t) = 0.5 - 0.2*t?
        // Shift slightly inward: start at (0.4, -1.0, 0.0), crosses bottom cap y = -0.5 at t = 0.5 (x = 0.3 <= 0.4)
        // and exits flank when x(t)^2 == r(y(t))^2 or top cap. With opposite slope dir = (0.2, 1.0, 0.0):
        // x(t) = 0.0 + 0.2*t, r(t) = 0.5 - 0.2*t => meets flank at 0.2*t = 0.5 - 0.2*t => t = 1.25 (y = 0.25, x = 0.25).
        let gen_ray = Ray::new(Vector::new(0.0, -1.0, 0.0), Vector::new(0.2, 1.0, 0.0));
        let hit_gen = frustum
            .cast_local_ray_and_get_normal(&gen_ray, 10.0, true)
            .unwrap();
        // Enters bottom cap y = -0.5 at t = 0.5 (where x = 0.1 <= 0.4)
        assert!((hit_gen.time_of_impact - 0.5).abs() < 1e-6);
        assert!((hit_gen.normal + Vector::Y).length() < 1e-6);

        // Non-solid exit from inside along generator-parallel ray (a == 0):
        let inside_gen = Ray::new(Vector::new(0.1, -0.5, 0.0), Vector::new(0.2, 1.0, 0.0));
        // Inside at t=0.01; x(t) = 0.1 + 0.2*t, r(t) = 0.4 - 0.2*t => exit flank at 0.4*t = 0.3 => t = 0.75 (y = 0.25).
        let inside_gen_shifted = Ray::new(
            Vector::new(0.1, -0.5, 0.0) + Vector::new(0.2, 1.0, 0.0) * 0.1,
            Vector::new(0.2, 1.0, 0.0),
        );
        let exit_gen = frustum
            .cast_local_ray(&inside_gen_shifted, 10.0, false)
            .unwrap();
        assert!((exit_gen - 0.65).abs() < 1e-5);
        let _ = inside_gen;
    }

    #[test]
    fn tapered_cylinder_raycast_lateral_and_caps() {
        let frustum = TaperedCylinder::new(0.5, 0.4, 0.2);
        let ray_side = Ray::new(Vector::new(1.0, 0.0, 0.0), Vector::new(-1.0, 0.0, 0.0));
        let hit_side = frustum
            .cast_local_ray_and_get_normal(&ray_side, 4.0, true)
            .unwrap();
        assert!((hit_side.time_of_impact - 0.7).abs() < 1e-5);

        let ray_top = Ray::new(Vector::new(0.1, 2.0, 0.0), Vector::new(0.0, -1.0, 0.0));
        let hit_top = frustum
            .cast_local_ray_and_get_normal(&ray_top, 4.0, true)
            .unwrap();
        assert!((hit_top.time_of_impact - 1.5).abs() < 1e-5);
        assert!((hit_top.normal - Vector::Y).length() < 1e-5);
    }
}
