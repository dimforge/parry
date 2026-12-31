#[cfg(not(feature = "std"))]
use crate::math::ComplexField;
use crate::math::{Real, Vector, Vector2};
use crate::query::{PointProjection, PointQuery};
use crate::shape::{FeatureId, TaperedCapsule, TaperedCylinder};

#[inline]
fn project_2d_segment(q: Vector2, a: Vector2, b: Vector2) -> Vector2 {
    let ab = b - a;
    let len_sq = ab.length_squared();
    if len_sq <= crate::math::DEFAULT_EPSILON {
        return a;
    }
    let t = ((q - a).dot(ab) / len_sq).clamp(0.0, 1.0);
    a + ab * t
}

impl PointQuery for TaperedCylinder {
    #[inline]
    fn project_local_point(&self, pt: Vector, solid: bool) -> PointProjection {
        let (mut dir2, rho) = Vector2::new(pt.x, pt.z).normalize_and_length();
        if rho <= crate::math::DEFAULT_EPSILON {
            dir2 = Vector2::X;
        }

        let h = self.half_height;
        let rb = self.radius_bottom;
        let rt = self.radius_top;

        if h <= crate::math::DEFAULT_EPSILON {
            let r_max = rb.max(rt);
            if rho <= r_max {
                let inside = pt.y.abs() <= crate::math::DEFAULT_EPSILON;
                if inside && solid {
                    return PointProjection::new(true, pt);
                }
                return PointProjection::new(inside, Vector::new(pt.x, 0.0, pt.z));
            }
            let rim = dir2 * r_max;
            return PointProjection::new(false, Vector::new(rim.x, 0.0, rim.y));
        }

        let u = (pt.y + h) / (2.0 * h);
        let r_at_y = rb + (rt - rb) * u;
        let inside = pt.y >= -h && pt.y <= h && rho <= r_at_y;

        let q = Vector2::new(rho, pt.y);
        let seg_proj = project_2d_segment(q, Vector2::new(rb, -h), Vector2::new(rt, h));
        let side_pt = Vector::new(dir2.x * seg_proj.x, seg_proj.y, dir2.y * seg_proj.x);

        if inside {
            if solid {
                return PointProjection::new(true, pt);
            }
            let mut best_pt = side_pt;
            let mut best_d2 = (best_pt - pt).length_squared();

            if rt > 0.0 {
                let top_r = rho.min(rt);
                let top_pt = Vector::new(dir2.x * top_r, h, dir2.y * top_r);
                let d2 = (top_pt - pt).length_squared();
                if d2 < best_d2 {
                    best_d2 = d2;
                    best_pt = top_pt;
                }
            }
            if rb > 0.0 {
                let bot_r = rho.min(rb);
                let bot_pt = Vector::new(dir2.x * bot_r, -h, dir2.y * bot_r);
                let d2 = (bot_pt - pt).length_squared();
                if d2 < best_d2 {
                    best_pt = bot_pt;
                }
            }
            PointProjection::new(true, best_pt)
        } else {
            if pt.y > h && rho <= rt {
                return PointProjection::new(false, Vector::new(pt.x, h, pt.z));
            }
            if pt.y < -h && rho <= rb {
                return PointProjection::new(false, Vector::new(pt.x, -h, pt.z));
            }
            PointProjection::new(false, side_pt)
        }
    }

    #[inline]
    fn project_local_point_and_get_feature(&self, pt: Vector) -> (PointProjection, FeatureId) {
        (self.project_local_point(pt, false), FeatureId::Unknown)
    }
}

#[inline]
fn project_sphere(pt: Vector, center_y: Real, radius: Real, solid: bool) -> PointProjection {
    let center = Vector::new(0.0, center_y, 0.0);
    let d = pt - center;
    let dist = d.length();
    let inside = dist <= radius;
    if inside && solid {
        return PointProjection::new(true, pt);
    }
    let u = if dist > crate::math::DEFAULT_EPSILON {
        d / dist
    } else {
        Vector::Y
    };
    PointProjection::new(inside, center + u * radius)
}

impl PointQuery for TaperedCapsule {
    #[inline]
    fn project_local_point(&self, pt: Vector, solid: bool) -> PointProjection {
        let h = self.half_height;
        let rb = self.radius_bottom;
        let rt = self.radius_top;
        let height = 2.0 * h;
        let dr = rb - rt;

        if height <= dr.abs() {
            return if rb >= rt {
                project_sphere(pt, -h, rb, solid)
            } else {
                project_sphere(pt, h, rt, solid)
            };
        }

        let (mut dir2, rho) = Vector2::new(pt.x, pt.z).normalize_and_length();
        if rho <= crate::math::DEFAULT_EPSILON {
            dir2 = Vector2::X;
        }

        let sin_t = dr / height;
        let cos_t = (1.0 - sin_t * sin_t).max(0.0).sqrt();
        let denom = height * cos_t;
        if denom <= crate::math::DEFAULT_EPSILON {
            return if rb >= rt {
                project_sphere(pt, -h, rb, solid)
            } else {
                project_sphere(pt, h, rt, solid)
            };
        }

        let s_cone = ((pt.y + h) * cos_t - rho * sin_t) / denom;
        if s_cone <= 0.0 {
            return project_sphere(pt, -h, rb, solid);
        }
        if s_cone >= 1.0 {
            return project_sphere(pt, h, rt, solid);
        }

        let d_signed = (rho * cos_t + (pt.y + h) * sin_t) - rb;
        let inside = d_signed <= 0.0;
        if inside && solid {
            return PointProjection::new(true, pt);
        }
        let n_out = Vector::new(dir2.x * cos_t, sin_t, dir2.y * cos_t);
        let base = if rho <= crate::math::DEFAULT_EPSILON {
            Vector::new(0.0, pt.y, 0.0)
        } else {
            pt
        };
        PointProjection::new(inside, base - n_out * d_signed)
    }

    #[inline]
    fn project_local_point_and_get_feature(&self, pt: Vector) -> (PointProjection, FeatureId) {
        (self.project_local_point(pt, false), FeatureId::Unknown)
    }
}
