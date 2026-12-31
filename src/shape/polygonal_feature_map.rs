#[cfg(not(feature = "std"))]
use crate::math::ComplexField;
use crate::math::Vector;
#[cfg(feature = "dim3")]
use crate::shape::{Cone, Cylinder, PackedFeatureId, TaperedCapsuleCore, TaperedCylinder};
use crate::shape::{Cuboid, PolygonalFeature, Segment, SupportMap, Triangle};
#[cfg(feature = "dim3")]
use crate::utils::WSign;

/// Trait implemented by convex shapes with features with polyhedral approximations.
pub trait PolygonalFeatureMap: SupportMap {
    /// Compute the support polygonal face of `self` towards the `dir`.
    fn local_support_feature(&self, dir: Vector, out_feature: &mut PolygonalFeature);

    /// Compute the support polygonal face of `self` towards `dir`, oriented so that it best
    /// covers the neighborhood of the local-space point `hint`.
    ///
    /// The default implementation ignores `hint`, which is exact for genuine polygons.
    /// Shapes approximating a curved feature (like a cylinder cap by an inscribed square)
    /// must orient it from `hint`: a fixed azimuth misses up to ~36% of the cap near its
    /// rim, leaving contacts there with a single unclippable point.
    fn local_support_feature_toward(
        &self,
        dir: Vector,
        hint: Vector,
        out_feature: &mut PolygonalFeature,
    ) {
        let _ = hint;
        self.local_support_feature(dir, out_feature);
    }

    // TODO: this is currently just a workaround for https://github.com/dimforge/rapier/issues/417
    //       until we get a better way to deal with the issue without breaking internal edges
    //       handling.
    /// Is this shape a `ConvexPolyhedron`?
    fn is_convex_polyhedron(&self) -> bool {
        false
    }
}

impl PolygonalFeatureMap for Segment {
    fn local_support_feature(&self, _: Vector, out_feature: &mut PolygonalFeature) {
        *out_feature = PolygonalFeature::from(*self);
    }
}

impl PolygonalFeatureMap for Triangle {
    fn local_support_feature(&self, dir: Vector, out_feature: &mut PolygonalFeature) {
        *out_feature = self.support_face(dir);
    }
}

impl PolygonalFeatureMap for Cuboid {
    fn local_support_feature(&self, dir: Vector, out_feature: &mut PolygonalFeature) {
        *out_feature = self.support_face(dir);
    }
}

/// Azimuth (unit `xz` direction) orienting the polygonal approximation of a cylinder's or
/// cone's curved features, taken from `hint` if it lies off the axis, else from `dir`.
#[cfg(feature = "dim3")]
fn feature_azimuth(dir: Vector, hint: Option<Vector>) -> crate::math::Vector2 {
    use crate::math::Vector2;
    hint.and_then(|hint| Vector2::new(hint.x, hint.z).try_normalize())
        .or_else(|| Vector2::new(dir.x, dir.z).try_normalize())
        .unwrap_or(Vector2::X)
}

#[cfg(feature = "dim3")]
impl PolygonalFeatureMap for Cylinder {
    fn local_support_feature(&self, dir: Vector, out_features: &mut PolygonalFeature) {
        self.support_feature_with_azimuth(dir, feature_azimuth(dir, None), out_features);
    }

    fn local_support_feature_toward(
        &self,
        dir: Vector,
        hint: Vector,
        out_features: &mut PolygonalFeature,
    ) {
        // Orienting the cap's square approximation so that one of its vertices (which lie on
        // the cap's rim) sits at the contact's azimuth guarantees the approximation covers
        // the cap's surface in the contact's neighborhood, wherever it lies on the cap.
        self.support_feature_with_azimuth(dir, feature_azimuth(dir, Some(hint)), out_features);
    }
}

#[cfg(feature = "dim3")]
impl Cylinder {
    fn support_feature_with_azimuth(
        &self,
        dir: Vector,
        dir2: crate::math::Vector2,
        out_features: &mut PolygonalFeature,
    ) {
        // About feature ids.
        // At all times, we consider our cylinder to be approximated as follows:
        // - The curved part is approximated by a single segment.
        // - Each flat cap of the cylinder is approximated by a square.
        // - The curved-part segment has a feature ID of 0, and its endpoint with negative
        //   `y` coordinate has an ID of 1.
        // - The bottom cap has its vertices with feature ID of 1,3,5,7 (in counter-clockwise order
        //   when looking at the cap with an eye looking towards +y).
        // - The bottom cap has its four edge feature IDs of 2,4,6,8, in counter-clockwise order.
        // - The bottom cap has its face feature ID of 9.
        // - The feature IDs of the top cap are the same as the bottom cap to which we add 10.
        //   So its vertices have IDs 11,13,15,17, its edges 12,14,16,18, and its face 19.
        // - Note that at all times, one of each cap's vertices are the same as the curved-part
        //   segment endpoints.
        if dir.y.abs() < 0.5 {
            // We return a segment lying on the cylinder's curved part.
            out_features.vertices[0] = Vector::new(
                dir2.x * self.radius,
                -self.half_height,
                dir2.y * self.radius,
            );
            out_features.vertices[1] =
                Vector::new(dir2.x * self.radius, self.half_height, dir2.y * self.radius);
            out_features.eids = PackedFeatureId::edges([0, 0, 0, 0]);
            out_features.fid = PackedFeatureId::face(0);
            out_features.num_vertices = 2;
            out_features.vids = PackedFeatureId::vertices([1, 11, 11, 11]);
        } else {
            // We return a square approximation of the cylinder cap.
            let y = dir.y.copy_sign_to(self.half_height);
            out_features.vertices[0] = Vector::new(dir2.x * self.radius, y, dir2.y * self.radius);
            out_features.vertices[1] = Vector::new(-dir2.y * self.radius, y, dir2.x * self.radius);
            out_features.vertices[2] = Vector::new(-dir2.x * self.radius, y, -dir2.y * self.radius);
            out_features.vertices[3] = Vector::new(dir2.y * self.radius, y, -dir2.x * self.radius);

            if dir.y < 0.0 {
                out_features.eids = PackedFeatureId::edges([2, 4, 6, 8]);
                out_features.fid = PackedFeatureId::face(9);
                out_features.num_vertices = 4;
                out_features.vids = PackedFeatureId::vertices([1, 3, 5, 7]);
            } else {
                out_features.eids = PackedFeatureId::edges([12, 14, 16, 18]);
                out_features.fid = PackedFeatureId::face(19);
                out_features.num_vertices = 4;
                out_features.vids = PackedFeatureId::vertices([11, 13, 15, 17]);
            }
        }
    }
}

#[cfg(feature = "dim3")]
impl PolygonalFeatureMap for Cone {
    fn local_support_feature(&self, dir: Vector, out_features: &mut PolygonalFeature) {
        self.support_feature_with_azimuth(dir, feature_azimuth(dir, None), out_features);
    }

    fn local_support_feature_toward(
        &self,
        dir: Vector,
        hint: Vector,
        out_features: &mut PolygonalFeature,
    ) {
        // See the comment in the cylinder's implementation.
        self.support_feature_with_azimuth(dir, feature_azimuth(dir, Some(hint)), out_features);
    }
}

#[cfg(feature = "dim3")]
impl Cone {
    fn support_feature_with_azimuth(
        &self,
        dir: Vector,
        dir2: crate::math::Vector2,
        out_features: &mut PolygonalFeature,
    ) {
        // About feature ids. It is very similar to the feature ids of cylinders.
        // At all times, we consider our cone to be approximated as follows:
        // - The curved part is approximated by a single segment.
        // - The flat cap of the cone is approximated by a square.
        // - The curved-part segment has a feature ID of 0, and its endpoint with negative
        //   `y` coordinate has an ID of 1.
        // - The bottom cap has its vertices with feature ID of 1,3,5,7 (in counter-clockwise order
        //   when looking at the cap with an eye looking towards +y).
        // - The bottom cap has its four edge feature IDs of 2,4,6,8, in counter-clockwise order.
        // - The bottom cap has its face feature ID of 9.
        // - Note that at all times, one of the cap's vertices are the same as the curved-part
        //   segment endpoints.
        if dir.y > 0.0 {
            // We return a segment lying on the cone's curved part.
            out_features.vertices[0] = Vector::new(
                dir2.x * self.radius,
                -self.half_height,
                dir2.y * self.radius,
            );
            out_features.vertices[1] = Vector::new(0.0, self.half_height, 0.0);
            out_features.eids = PackedFeatureId::edges([0, 0, 0, 0]);
            out_features.fid = PackedFeatureId::face(0);
            out_features.num_vertices = 2;
            out_features.vids = PackedFeatureId::vertices([1, 11, 11, 11]);
        } else {
            // We return a square approximation of the cone cap.
            let y = -self.half_height;
            out_features.vertices[0] = Vector::new(dir2.x * self.radius, y, dir2.y * self.radius);
            out_features.vertices[1] = Vector::new(-dir2.y * self.radius, y, dir2.x * self.radius);
            out_features.vertices[2] = Vector::new(-dir2.x * self.radius, y, -dir2.y * self.radius);
            out_features.vertices[3] = Vector::new(dir2.y * self.radius, y, -dir2.x * self.radius);

            out_features.eids = PackedFeatureId::edges([2, 4, 6, 8]);
            out_features.fid = PackedFeatureId::face(9);
            out_features.num_vertices = 4;
            out_features.vids = PackedFeatureId::vertices([1, 3, 5, 7]);
        }
    }
}

#[cfg(feature = "dim3")]
impl PolygonalFeatureMap for TaperedCylinder {
    fn local_support_feature(&self, dir: Vector, out_features: &mut PolygonalFeature) {
        self.support_feature_with_azimuth(dir, feature_azimuth(dir, None), out_features);
    }

    fn local_support_feature_toward(
        &self,
        dir: Vector,
        hint: Vector,
        out_features: &mut PolygonalFeature,
    ) {
        self.support_feature_with_azimuth(dir, feature_azimuth(dir, Some(hint)), out_features);
    }
}

#[cfg(feature = "dim3")]
impl TaperedCylinder {
    fn support_feature_with_azimuth(
        &self,
        dir: Vector,
        dir2: crate::math::Vector2,
        out_features: &mut PolygonalFeature,
    ) {
        let d = dir.normalize_or_zero();
        let h = self.half_height;
        let rb = self.radius_bottom;
        let rt = self.radius_top;
        let slant = ((2.0 * h) * (2.0 * h) + (rb - rt) * (rb - rt)).sqrt();
        let ny = if slant > 0.0 { (rb - rt) / slant } else { 0.0 };

        if rb > 0.0 && (h == 0.0 && d.y < 0.0 || d.y < (ny - 0.35).max(0.5 * (ny - 1.0)).min(-0.5))
        {
            let y = -h;
            out_features.vertices[0] = Vector::new(dir2.x * rb, y, dir2.y * rb);
            out_features.vertices[1] = Vector::new(-dir2.y * rb, y, dir2.x * rb);
            out_features.vertices[2] = Vector::new(-dir2.x * rb, y, -dir2.y * rb);
            out_features.vertices[3] = Vector::new(dir2.y * rb, y, -dir2.x * rb);
            out_features.eids = PackedFeatureId::edges([2, 4, 6, 8]);
            out_features.fid = PackedFeatureId::face(9);
            out_features.num_vertices = 4;
            out_features.vids = PackedFeatureId::vertices([1, 3, 5, 7]);
        } else if rt > 0.0
            && (h == 0.0 && d.y >= 0.0 || d.y > (ny + 0.35).min(0.5 * (ny + 1.0)).max(0.5))
        {
            let y = h;
            out_features.vertices[0] = Vector::new(dir2.x * rt, y, dir2.y * rt);
            out_features.vertices[1] = Vector::new(-dir2.y * rt, y, dir2.x * rt);
            out_features.vertices[2] = Vector::new(-dir2.x * rt, y, -dir2.y * rt);
            out_features.vertices[3] = Vector::new(dir2.y * rt, y, -dir2.x * rt);
            out_features.eids = PackedFeatureId::edges([12, 14, 16, 18]);
            out_features.fid = PackedFeatureId::face(19);
            out_features.num_vertices = 4;
            out_features.vids = PackedFeatureId::vertices([11, 13, 15, 17]);
        } else {
            out_features.vertices[0] = Vector::new(dir2.x * rb, -h, dir2.y * rb);
            out_features.vertices[1] = Vector::new(dir2.x * rt, h, dir2.y * rt);
            out_features.eids = PackedFeatureId::edges([0, 0, 0, 0]);
            out_features.fid = PackedFeatureId::face(0);
            out_features.num_vertices = 2;
            out_features.vids = PackedFeatureId::vertices([1, 11, 11, 11]);
        }
    }
}

#[cfg(feature = "dim3")]
impl PolygonalFeatureMap for TaperedCapsuleCore {
    fn local_support_feature(&self, dir: Vector, out_features: &mut PolygonalFeature) {
        self.support_feature_with_azimuth(dir, feature_azimuth(dir, None), out_features);
    }

    fn local_support_feature_toward(
        &self,
        dir: Vector,
        hint: Vector,
        out_features: &mut PolygonalFeature,
    ) {
        self.support_feature_with_azimuth(dir, feature_azimuth(dir, Some(hint)), out_features);
    }
}

#[cfg(feature = "dim3")]
impl TaperedCapsuleCore {
    fn support_feature_with_azimuth(
        &self,
        dir: Vector,
        dir2: crate::math::Vector2,
        out_features: &mut PolygonalFeature,
    ) {
        let h = self.0.half_height;
        let (rb, rt) = self.core_radii();
        let height = 2.0 * h;
        let dr = rb - rt;
        let d = dir.normalize_or(Vector::Y);

        if dr == 0.0 && h > 0.0 {
            out_features.vertices[0] = Vector::new(0.0, -h, 0.0);
            out_features.vertices[1] = Vector::new(0.0, h, 0.0);
            out_features.eids = PackedFeatureId::edges([0, 0, 0, 0]);
            out_features.fid = PackedFeatureId::face(0);
            out_features.num_vertices = 2;
            out_features.vids = PackedFeatureId::vertices([0, 1, 1, 1]);
            return;
        }

        if height > dr.abs() {
            let sin_t = dr / height;
            if (d.y - sin_t).abs() <= 0.25 {
                let cos_t = (1.0 - sin_t * sin_t).max(0.0).sqrt();
                let n_lat = Vector::new(dir2.x * cos_t, sin_t, dir2.y * cos_t);
                out_features.vertices[0] = Vector::new(0.0, -h, 0.0) + n_lat * rb;
                out_features.vertices[1] = Vector::new(0.0, h, 0.0) + n_lat * rt;
                out_features.eids = PackedFeatureId::edges([0, 0, 0, 0]);
                out_features.fid = PackedFeatureId::face(0);
                out_features.num_vertices = 2;
                out_features.vids = PackedFeatureId::vertices([1, 11, 11, 11]);
                return;
            }
        }

        let pt = self.local_support_point_toward(d);
        out_features.vertices = [pt, pt, pt, pt];
        out_features.eids = PackedFeatureId::edges([0, 0, 0, 0]);
        out_features.fid = PackedFeatureId::face(0);
        out_features.num_vertices = 1;
        out_features.vids = PackedFeatureId::vertices([1, 1, 1, 1]);
    }
}
