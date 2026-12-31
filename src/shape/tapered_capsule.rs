//! Support mapping based TaperedCapsule shape.

use crate::math::{Real, Vector};
use crate::shape::SupportMap;

#[cfg(feature = "alloc")]
use either::Either;

/// A 3D tapered capsule aligned with the Y axis: the convex hull of two spheres
/// centered at `(0, -half_height, 0)` with `radius_bottom` and `(0, +half_height, 0)`
/// with `radius_top` (matching Khronos `KHR_implicit_shapes` `capsule`).
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "bytemuck", derive(bytemuck::Pod, bytemuck::Zeroable))]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Deserialize, rkyv::Serialize)
)]
#[derive(PartialEq, Debug, Copy, Clone)]
#[repr(C)]
pub struct TaperedCapsule {
    /// Half the center-to-center distance between the bottom and top spheres along Y.
    pub half_height: Real,
    /// Radius of the sphere centered at `(0, -half_height, 0)`.
    pub radius_bottom: Real,
    /// Radius of the sphere centered at `(0, +half_height, 0)`.
    pub radius_top: Real,
}

impl TaperedCapsule {
    /// Creates a new Y-aligned tapered capsule.
    #[inline]
    pub fn new(half_height: Real, radius_bottom: Real, radius_top: Real) -> Self {
        assert!(
            half_height >= 0.0 && radius_bottom >= 0.0 && radius_top >= 0.0,
            "TaperedCapsule dimensions must be non-negative"
        );
        Self {
            half_height,
            radius_bottom,
            radius_top,
        }
    }

    /// Minimum of `radius_bottom` and `radius_top`, used as the exact Minkowski `border_radius`
    /// over [`TaperedCapsuleCore`] so shallow contacts remain in `GJKResult::ClosestPoints`
    /// without dropping into faceted `EPA`.
    #[inline]
    pub fn min_radius(&self) -> Real {
        self.radius_bottom.min(self.radius_top)
    }

    /// Computes a scaled version of this tapered capsule.
    ///
    /// Uniform scaling (`|scale.x| == |scale.y| == |scale.z|`) preserves an exact
    /// `TaperedCapsule`; non-uniform scaling falls back to a `ConvexPolyhedron`.
    #[cfg(feature = "alloc")]
    #[inline]
    pub fn scaled(
        self,
        scale: Vector,
        nsubdivs: u32,
    ) -> Option<Either<Self, super::ConvexPolyhedron>> {
        let ax = scale.x.abs();
        let ay = scale.y.abs();
        let az = scale.z.abs();
        if ax != ay || ax != az || ax == 0.0 {
            let (mut vtx, idx) = self.to_trimesh(nsubdivs, nsubdivs);
            vtx.iter_mut().for_each(|pt| *pt *= scale);
            Some(Either::Right(super::ConvexPolyhedron::from_convex_mesh(
                vtx, &idx,
            )?))
        } else {
            let (rb, rt) = if scale.y < 0.0 {
                (self.radius_top * ax, self.radius_bottom * ax)
            } else {
                (self.radius_bottom * ax, self.radius_top * ax)
            };
            Some(Either::Left(Self::new(self.half_height * ax, rb, rt)))
        }
    }
}

impl SupportMap for TaperedCapsule {
    #[inline]
    fn local_support_point(&self, dir: Vector) -> Vector {
        let norm = dir.length();
        let u = if norm > 0.0 { dir / norm } else { Vector::Y };
        self.local_support_point_toward(u)
    }

    #[inline]
    fn local_support_point_toward(&self, dir: Vector) -> Vector {
        if 2.0 * self.half_height * dir.y + (self.radius_top - self.radius_bottom) >= 0.0 {
            Vector::new(0.0, self.half_height, 0.0) + dir * self.radius_top
        } else {
            Vector::new(0.0, -self.half_height, 0.0) + dir * self.radius_bottom
        }
    }
}

/// Transparent view of [`TaperedCapsule`] deflated by `min(radius_bottom, radius_top)`.
///
/// By Minkowski linearity `conv(B(-hŷ, r_b) ∪ B(+hŷ, r_t)) = Core(h, r_b - r_min, r_t - r_min) ⊕ B(0, r_min)`.
#[repr(transparent)]
#[derive(PartialEq, Debug, Copy, Clone)]
pub(crate) struct TaperedCapsuleCore(pub TaperedCapsule);

impl TaperedCapsuleCore {
    #[inline]
    pub(crate) fn from_ref(shape: &TaperedCapsule) -> &Self {
        // SAFETY: `TaperedCapsuleCore` is `#[repr(transparent)]` over `TaperedCapsule`.
        unsafe { &*(shape as *const TaperedCapsule as *const Self) }
    }

    #[inline]
    pub(crate) fn core_radii(&self) -> (Real, Real) {
        let r_min = self.0.min_radius();
        (self.0.radius_bottom - r_min, self.0.radius_top - r_min)
    }
}

impl SupportMap for TaperedCapsuleCore {
    #[inline]
    fn local_support_point(&self, dir: Vector) -> Vector {
        let norm = dir.length();
        let u = if norm > 0.0 { dir / norm } else { Vector::Y };
        self.local_support_point_toward(u)
    }

    #[inline]
    fn local_support_point_toward(&self, dir: Vector) -> Vector {
        let (rb, rt) = self.core_radii();
        if 2.0 * self.0.half_height * dir.y + (rt - rb) >= 0.0 {
            Vector::new(0.0, self.0.half_height, 0.0) + dir * rt
        } else {
            Vector::new(0.0, -self.0.half_height, 0.0) + dir * rb
        }
    }
}

#[cfg(all(test, feature = "alloc"))]
mod tests {
    use crate::math::{Pose, Real, Rotation, Vector};
    use crate::query::{ContactManifold, DefaultQueryDispatcher, PersistentQueryDispatcher};
    use crate::shape::{Cuboid, HalfSpace, TaperedCapsule, TaperedCylinder};

    #[test]
    fn tapered_cylinder_and_capsule_contact_manifolds() {
        let dispatcher = DefaultQueryDispatcher;
        let floor = Cuboid::new(Vector::new(5.0, 0.5, 5.0));

        // 1. TaperedCylinder upright on flat bottom cap -> 4-point contact manifold
        let frustum = TaperedCylinder::new(0.5, 0.4, 0.2);
        let pos_upright = Pose::from_parts(Vector::new(0.0, 1.0, 0.0), Rotation::IDENTITY);
        let mut m1 = ContactManifold::<(), ()>::new();
        dispatcher
            .contact_manifold_convex_convex(
                &pos_upright,
                &floor,
                &frustum,
                None,
                None,
                0.02,
                &mut m1,
            )
            .expect("TaperedCylinder vs Cuboid must be supported");
        assert!(
            m1.points.len() >= 4,
            "upright TaperedCylinder flat base should produce >= 4 contacts, got {}",
            m1.points.len()
        );

        // 2. TaperedCapsule upright on smooth bottom ball (penetrating by 2 mm < r_min = 0.25 m -> EPA-free!)
        let wobby = TaperedCapsule::new(0.5498 * 0.5, 0.389, 0.25);
        let y_touch = 0.5 + 0.5498 * 0.5 + 0.389 - 0.002;
        let pos_wobby = Pose::from_parts(Vector::new(0.0, y_touch, 0.0), Rotation::IDENTITY);
        let mut m2 = ContactManifold::<(), ()>::new();
        dispatcher
            .contact_manifold_convex_convex(&pos_wobby, &floor, &wobby, None, None, 0.02, &mut m2)
            .expect("TaperedCapsule vs Cuboid must be supported");
        assert!(!m2.points.is_empty());
        assert!(
            (m2.local_n1 - Vector::Y).length() < 1e-5,
            "smooth sphere cap normal must be exact +Y without EPA facet tilt, got {:?}",
            m2.local_n1
        );
        assert!((m2.points[0].dist - (-0.002 as Real)).abs() < 1e-4);

        // 3. TaperedCapsule resting on its conical flank against a HalfSpace -> 2-point generator manifold
        let halfspace = HalfSpace::new(Vector::Y);
        let sin_t = (0.389 - 0.25) / 0.5498;
        let tilt = (sin_t as Real).asin();
        let rot_flank =
            Rotation::from_axis_angle(Vector::Z, (core::f64::consts::FRAC_PI_2 as Real) + tilt);
        let pos_flank = Pose::from_parts(Vector::new(0.0, 0.32, 0.0), rot_flank);
        let mut m3 = ContactManifold::<(), ()>::new();
        dispatcher
            .contact_manifold_convex_convex(
                &pos_flank, &halfspace, &wobby, None, None, 0.5, &mut m3,
            )
            .expect("TaperedCapsule vs HalfSpace must be supported");
        assert_eq!(
            m3.points.len(),
            2,
            "conical flank on plane should emit 2-point generator manifold"
        );
    }

    #[test]
    fn wide_tapered_cylinder_caps_are_reachable() {
        use crate::shape::{PolygonalFeature, PolygonalFeatureMap};

        let dispatcher = DefaultQueryDispatcher;
        let floor = Cuboid::new(Vector::new(5.0, 0.5, 5.0));

        // |rb - rt| > 1.71 * half_height previously pushed the cap threshold outside [-1, 1]
        for (h, rb, rt, dir) in [
            (0.5, 0.5, 1.5, -Vector::Y),
            (0.5, 1.5, 0.5, Vector::Y),
            (0.05, 0.2, 2.0, -Vector::Y),
        ] {
            let shape = TaperedCylinder::new(h, rb, rt);
            let mut f = PolygonalFeature::default();
            shape.local_support_feature(dir, &mut f);
            assert_eq!(
                f.num_vertices, 4,
                "wide TaperedCylinder({h}, {rb}, {rt}) small cap must return 4 vertices for dir={dir:?}"
            );
            let slant = ((2.0 * h) * (2.0 * h) + (rb - rt) * (rb - rt)).sqrt();
            let side_dir = Vector::new(2.0 * h / slant, (rb - rt) / slant, 0.0);
            shape.local_support_feature(side_dir, &mut f);
            assert_eq!(
                f.num_vertices, 2,
                "wide TaperedCylinder({h}, {rb}, {rt}) side normal must return 2 vertices"
            );
        }

        // Standing upright on its small bottom cap must produce a full 4-point contact manifold
        let wide = TaperedCylinder::new(0.5, 0.5, 1.5);
        let pos = Pose::from_parts(Vector::new(0.0, 1.0, 0.0), Rotation::IDENTITY);
        let mut m = ContactManifold::<(), ()>::new();
        dispatcher
            .contact_manifold_convex_convex(&pos, &floor, &wide, None, None, 0.02, &mut m)
            .expect("wide TaperedCylinder vs Cuboid must be supported");
        assert!(
            m.points.len() >= 4,
            "wide TaperedCylinder upright on small cap should produce >= 4 contacts, got {}",
            m.points.len()
        );
    }
}
