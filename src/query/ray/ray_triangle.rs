use crate::math::Real;
#[cfg(feature = "dim2")]
use crate::math::Vector;
#[cfg(feature = "dim3")]
use crate::math::Vector;
use crate::query::{Ray, RayCast, RayIntersection};
use crate::shape::{FeatureId, Triangle};

impl RayCast for Triangle {
    #[inline]
    #[cfg(feature = "dim2")]
    fn cast_local_ray_and_get_normal(
        &self,
        ray: &Ray,
        max_time_of_impact: Real,
        solid: bool,
    ) -> Option<RayIntersection> {
        let edges = self.edges();

        if solid {
            // Check if ray starts in triangle
            let perp_sign1 = edges[0]
                .scaled_direction()
                .perp_dot(ray.origin - edges[0].a)
                > 0.0;
            let perp_sign2 = edges[1]
                .scaled_direction()
                .perp_dot(ray.origin - edges[1].a)
                > 0.0;
            let perp_sign3 = edges[2]
                .scaled_direction()
                .perp_dot(ray.origin - edges[2].a)
                > 0.0;

            if perp_sign1 == perp_sign2 && perp_sign1 == perp_sign3 {
                return Some(RayIntersection::new(0.0, Vector::Y, FeatureId::Face(0)));
            }
        }

        let mut best = None;
        let mut smallest_toi = Real::MAX;

        for edge in &edges {
            if let Some(inter) = edge.cast_local_ray_and_get_normal(ray, max_time_of_impact, solid)
            {
                if inter.time_of_impact < smallest_toi {
                    smallest_toi = inter.time_of_impact;
                    best = Some(inter);
                }
            }
        }

        best
    }

    #[inline]
    #[cfg(feature = "dim3")]
    fn cast_local_ray(&self, ray: &Ray, max_time_of_impact: Real, _: bool) -> Option<Real> {
        local_ray_triangle_hit(self.a, self.b, self.c, ray, max_time_of_impact)
            .map(|(time_of_impact, _, _, _)| time_of_impact)
    }

    #[inline]
    #[cfg(feature = "dim3")]
    fn cast_local_ray_and_get_normal(
        &self,
        ray: &Ray,
        max_time_of_impact: Real,
        _: bool,
    ) -> Option<RayIntersection> {
        let (time_of_impact, n, neg_normal, fid) =
            local_ray_triangle_hit(self.a, self.b, self.c, ray, max_time_of_impact)?;
        let normal = if neg_normal {
            -n.normalize()
        } else {
            n.normalize()
        };

        Some(RayIntersection::new(
            time_of_impact,
            normal,
            FeatureId::Face(fid),
        ))
    }
}

/// Computes the ray-triangle hit time of impact, unnormalized normal, sign flag, and face id.
///
/// Rejects hits beyond `max_time_of_impact` before normalizing the triangle normal or scaling
/// barycentric coordinates, preserving the exact floating-point evaluation order of
/// [`local_ray_intersection_with_triangle`].
#[cfg(feature = "dim3")]
#[inline]
fn local_ray_triangle_hit(
    a: Vector,
    b: Vector,
    c: Vector,
    ray: &Ray,
    max_time_of_impact: Real,
) -> Option<(Real, Vector, bool, u32)> {
    let ab = b - a;
    let ac = c - a;

    // normal
    let n = ab.cross(ac);
    let d = n.dot(ray.dir);

    // the normal and the ray direction are parallel
    if d == 0.0 {
        return None;
    }

    let ap = ray.origin - a;
    let t = ap.dot(n);

    // the ray does not intersect the halfspace defined by the triangle
    if (t < 0.0 && d < 0.0) || (t > 0.0 && d > 0.0) {
        return None;
    }

    let fid = if d < 0.0 { 0 } else { 1 };
    let d = d.abs();
    let e = -ray.dir.cross(ap);

    let (time_of_impact, neg_normal) = if t < 0.0 {
        let v = -ac.dot(e);
        if v < 0.0 || v > d {
            return None;
        }
        let w = ab.dot(e);
        if w < 0.0 || v + w > d {
            return None;
        }
        (-t * (1.0 / d), true)
    } else {
        let v = ac.dot(e);
        if v < 0.0 || v > d {
            return None;
        }
        let w = -ab.dot(e);
        if w < 0.0 || v + w > d {
            return None;
        }
        (t * (1.0 / d), false)
    };

    if time_of_impact <= max_time_of_impact {
        Some((time_of_impact, n, neg_normal, fid))
    } else {
        None
    }
}

/// Computes the intersection between a triangle and a ray.
///
/// If an intersection is found, the time of impact, the normal and the barycentric coordinates of
/// the intersection point are returned.
#[cfg(feature = "dim3")]
pub fn local_ray_intersection_with_triangle(
    a: Vector,
    b: Vector,
    c: Vector,
    ray: &Ray,
) -> Option<(RayIntersection, Vector)> {
    let ab = b - a;
    let ac = c - a;

    // normal
    let n = ab.cross(ac);
    let d = n.dot(ray.dir);

    // the normal and the ray direction are parallel
    if d == 0.0 {
        return None;
    }

    let ap = ray.origin - a;
    let t = ap.dot(n);

    // the ray does not intersect the halfspace defined by the triangle
    if (t < 0.0 && d < 0.0) || (t > 0.0 && d > 0.0) {
        return None;
    }

    let fid = if d < 0.0 { 0 } else { 1 };

    let d = d.abs();

    //
    // intersection: compute barycentric coordinates
    //
    let e = -ray.dir.cross(ap);

    let mut v;
    let mut w;
    let time_of_impact;
    let normal;

    if t < 0.0 {
        v = -ac.dot(e);

        if v < 0.0 || v > d {
            return None;
        }

        w = ab.dot(e);

        if w < 0.0 || v + w > d {
            return None;
        }

        let invd = 1.0 / d;
        time_of_impact = -t * invd;
        normal = -n.normalize();
        v *= invd;
        w *= invd;
    } else {
        v = ac.dot(e);

        if v < 0.0 || v > d {
            return None;
        }

        w = -ab.dot(e);

        if w < 0.0 || v + w > d {
            return None;
        }

        let invd = 1.0 / d;
        time_of_impact = t * invd;
        normal = n.normalize();
        v *= invd;
        w *= invd;
    }

    Some((
        RayIntersection::new(time_of_impact, normal, FeatureId::Face(fid)),
        Vector::new(-v - w + 1.0, v, w),
    ))
}

#[cfg(all(test, feature = "dim3"))]
mod test {
    use super::*;

    #[test]
    fn triangle_cast_local_ray_matches_full_intersection() {
        let tri = Triangle::new(
            Vector::new(0.0, 0.0, 0.0),
            Vector::new(3.0, 0.0, 0.0),
            Vector::new(0.0, 3.0, 0.0),
        );

        let cases = [
            // Front-face hit (d < 0, t > 0)
            Ray::new(Vector::new(0.5, 0.5, 4.0), Vector::new(0.0, 0.0, -1.0)),
            // Back-face hit (d > 0, t < 0)
            Ray::new(Vector::new(0.5, 0.5, -4.0), Vector::new(0.0, 0.0, 1.0)),
            // Coplanar ray origin on triangle plane (t == 0) from both sides
            Ray::new(Vector::new(0.5, 0.5, 0.0), Vector::new(0.0, 0.0, -1.0)),
            Ray::new(Vector::new(0.5, 0.5, 0.0), Vector::new(0.0, 0.0, 1.0)),
            // Parallel ray (d == 0)
            Ray::new(Vector::new(0.5, 0.5, 1.0), Vector::new(1.0, 0.0, 0.0)),
            // Behind halfspace
            Ray::new(Vector::new(0.5, 0.5, 4.0), Vector::new(0.0, 0.0, 1.0)),
            Ray::new(Vector::new(0.5, 0.5, -4.0), Vector::new(0.0, 0.0, -1.0)),
            // Outside barycentric bounds (v < 0, v > d, w < 0, v + w > d)
            Ray::new(Vector::new(-0.5, 0.5, 4.0), Vector::new(0.0, 0.0, -1.0)),
            Ray::new(Vector::new(0.5, -0.5, 4.0), Vector::new(0.0, 0.0, -1.0)),
            Ray::new(Vector::new(2.0, 2.0, 4.0), Vector::new(0.0, 0.0, -1.0)),
            Ray::new(Vector::new(4.0, 0.1, -4.0), Vector::new(0.0, 0.0, 1.0)),
            Ray::new(Vector::new(-0.5, 0.5, -4.0), Vector::new(0.0, 0.0, 1.0)),
            Ray::new(Vector::new(2.0, 2.0, -4.0), Vector::new(0.0, 0.0, 1.0)),
        ];

        for ray in &cases {
            let reference = local_ray_intersection_with_triangle(tri.a, tri.b, tri.c, ray)
                .map(|(inter, _)| inter);
            for &max_toi in &[0.0, 3.999, 4.0, 10.0, Real::NAN] {
                let expected = reference.filter(|inter| inter.time_of_impact <= max_toi);
                let got_norm = tri.cast_local_ray_and_get_normal(ray, max_toi, true);
                let got_toi = tri.cast_local_ray(ray, max_toi, true);

                assert_eq!(
                    got_toi.map(Real::to_bits),
                    expected.map(|inter| inter.time_of_impact.to_bits()),
                    "cast_local_ray mismatch for ray={ray:?} max_toi={max_toi}"
                );
                assert_eq!(
                    got_norm.map(|i| (
                        i.time_of_impact.to_bits(),
                        i.normal.x.to_bits(),
                        i.normal.y.to_bits(),
                        i.normal.z.to_bits(),
                        i.feature
                    )),
                    expected.map(|i| (
                        i.time_of_impact.to_bits(),
                        i.normal.x.to_bits(),
                        i.normal.y.to_bits(),
                        i.normal.z.to_bits(),
                        i.feature
                    )),
                    "cast_local_ray_and_get_normal mismatch for ray={ray:?} max_toi={max_toi}"
                );
            }
        }
    }
}
