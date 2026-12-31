//! Support mapping based TaperedCylinder (circular frustum) shape.

#[cfg(not(feature = "std"))]
use crate::math::ComplexField;
use crate::math::{Real, Vector};
use crate::shape::SupportMap;

#[cfg(feature = "alloc")]
use either::Either;

/// A 3D circular frustum (tapered cylinder) aligned with the Y axis.
///
/// The bottom circular cap of radius `radius_bottom` lies at `y = -half_height`,
/// and the top circular cap of radius `radius_top` lies at `y = +half_height`.
/// One of `radius_bottom` or `radius_top` may be zero (degenerating to a cone),
/// or both may be equal (degenerating to a cylinder).
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
#[cfg_attr(feature = "bytemuck", derive(bytemuck::Pod, bytemuck::Zeroable))]
#[cfg_attr(
    feature = "rkyv",
    derive(rkyv::Archive, rkyv::Deserialize, rkyv::Serialize)
)]
#[derive(PartialEq, Debug, Copy, Clone)]
#[repr(C)]
pub struct TaperedCylinder {
    /// Half the total height along the Y axis (`y ∈ [-half_height, +half_height]`).
    pub half_height: Real,
    /// Radius of the circular base at `y = -half_height`.
    pub radius_bottom: Real,
    /// Radius of the circular top at `y = +half_height`.
    pub radius_top: Real,
}

impl TaperedCylinder {
    /// Creates a new Y-aligned tapered cylinder (circular frustum).
    #[inline]
    pub fn new(half_height: Real, radius_bottom: Real, radius_top: Real) -> Self {
        assert!(
            half_height >= 0.0 && radius_bottom >= 0.0 && radius_top >= 0.0,
            "TaperedCylinder dimensions must be non-negative"
        );
        Self {
            half_height,
            radius_bottom,
            radius_top,
        }
    }

    /// Computes a scaled version of this tapered cylinder.
    ///
    /// Circular cross-sections (`|scale.x| == |scale.z|`) preserve an exact `TaperedCylinder`
    /// (swapping `radius_bottom` and `radius_top` when `scale.y < 0.0`); elliptical scaling
    /// falls back to a `ConvexPolyhedron`.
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
        if ax != az || ax == 0.0 || ay == 0.0 {
            let (mut vtx, idx) = self.to_trimesh(nsubdivs);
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
            Some(Either::Left(Self::new(self.half_height * ay, rb, rt)))
        }
    }
}

impl SupportMap for TaperedCylinder {
    #[inline]
    fn local_support_point(&self, dir: Vector) -> Vector {
        let rho = (dir.x * dir.x + dir.z * dir.z).sqrt();
        let (ux, uz) = if rho > 0.0 {
            (dir.x / rho, dir.z / rho)
        } else {
            (0.0, 0.0)
        };
        if 2.0 * self.half_height * dir.y + (self.radius_top - self.radius_bottom) * rho >= 0.0 {
            Vector::new(ux * self.radius_top, self.half_height, uz * self.radius_top)
        } else {
            Vector::new(
                ux * self.radius_bottom,
                -self.half_height,
                uz * self.radius_bottom,
            )
        }
    }
}
