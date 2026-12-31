use crate::bounding_volume::BoundingSphere;
use crate::math::{ComplexField, Pose, Real, Vector};
use crate::shape::{Cone, TaperedCapsule, TaperedCylinder};

impl Cone {
    /// Computes the world-space bounding sphere of this cone, transformed by `pos`.
    #[inline]
    pub fn bounding_sphere(&self, pos: &Pose) -> BoundingSphere {
        let bv: BoundingSphere = self.local_bounding_sphere();
        bv.transform_by(pos)
    }

    /// Computes the local-space bounding sphere of this cone.
    #[inline]
    pub fn local_bounding_sphere(&self) -> BoundingSphere {
        let radius = <Real as ComplexField>::sqrt(
            self.radius * self.radius + self.half_height * self.half_height,
        );

        BoundingSphere::new(Vector::ZERO, radius)
    }
}

impl TaperedCylinder {
    /// Computes the world-space bounding sphere of this tapered cylinder, transformed by `pos`.
    #[inline]
    pub fn bounding_sphere(&self, pos: &Pose) -> BoundingSphere {
        self.local_bounding_sphere().transform_by(pos)
    }

    /// Computes the local-space bounding sphere of this tapered cylinder.
    #[inline]
    pub fn local_bounding_sphere(&self) -> BoundingSphere {
        let r = self.radius_bottom.max(self.radius_top);
        let radius = <Real as ComplexField>::sqrt(r * r + self.half_height * self.half_height);
        BoundingSphere::new(Vector::ZERO, radius)
    }
}

impl TaperedCapsule {
    /// Computes the world-space bounding sphere of this tapered capsule, transformed by `pos`.
    #[inline]
    pub fn bounding_sphere(&self, pos: &Pose) -> BoundingSphere {
        self.local_bounding_sphere().transform_by(pos)
    }

    /// Computes the local-space minimal enclosing sphere of this tapered capsule.
    #[inline]
    pub fn local_bounding_sphere(&self) -> BoundingSphere {
        let y_min =
            (-self.half_height - self.radius_bottom).min(self.half_height - self.radius_top);
        let y_max =
            (-self.half_height + self.radius_bottom).max(self.half_height + self.radius_top);
        let cy = 0.5 * (y_min + y_max);
        let radius = 0.5 * (y_max - y_min);
        BoundingSphere::new(Vector::new(0.0, cy, 0.0), radius)
    }
}
