use crate::math::{Pose, Real, Vector};
use crate::query::{sat, Contact, PointQuery};
use crate::shape::{Cuboid, SupportMap};

/// Contact between two cuboids.
#[inline]
pub fn contact_cuboid_cuboid(
    pos12: &Pose,
    cuboid1: &Cuboid,
    cuboid2: &Cuboid,
    prediction: Real,
) -> Option<Contact> {
    let pos21 = pos12.inverse();

    let sep1 = sat::cuboid_cuboid_find_local_separating_normal_oneway(cuboid1, cuboid2, pos12);
    if sep1.0 > prediction {
        return None;
    }

    let sep2 = sat::cuboid_cuboid_find_local_separating_normal_oneway(cuboid2, cuboid1, &pos21);
    if sep2.0 > prediction {
        return None;
    }

    // A cross product coinciding with a face normal can win by roundoff.
    // Prefer the face in a tie because it has no unique support edge.
    let scale = cuboid1.half_extents.max_element() + cuboid2.half_extents.max_element();
    let tolerance = 8.0 * Real::EPSILON * scale;

    #[cfg(feature = "dim3")]
    {
        use crate::query::details::closest_points_segment_segment_with_locations;
        let (dist, normal1) =
            sat::cuboid_cuboid_find_local_separating_edge_twoway(cuboid1, cuboid2, pos12);
        if dist > prediction {
            return None;
        }
        if dist > sep1.0.max(sep2.0) + tolerance {
            // A penetrating pair of edges can be farther apart than the
            // prediction in unsigned distance. Only test the signed distance.
            let normal2 = pos21.rotation * -normal1;
            let edge1 = cuboid1.local_support_edge_segment(normal1);
            let edge2 = cuboid2.local_support_edge_segment(normal2);
            let (a, b) = closest_points_segment_segment_with_locations(pos12, &edge1, &edge2);
            let point1 = edge1.point_at(&a);
            let point2 = edge2.point_at(&b);
            if dist > 0.0 {
                return separated_contact(pos12, point1, point2, normal1, prediction);
            }
            return Some(Contact::new(point1, point2, normal1, normal2, dist));
        }
    }

    if sep1.0 >= sep2.0 {
        face_contact(pos12, cuboid1, cuboid2, sep1, prediction, tolerance)
    } else {
        face_contact(&pos21, cuboid2, cuboid1, sep2, prediction, tolerance).map(Contact::flipped)
    }
}

fn face_contact(
    pos12: &Pose,
    cuboid1: &Cuboid,
    cuboid2: &Cuboid,
    (dist, normal1): (Real, Vector),
    prediction: Real,
    tolerance: Real,
) -> Option<Contact> {
    let normal2 = pos12.rotation.inverse() * -normal1;
    let vertex = pos12 * cuboid2.local_support_point(normal2);

    // Move the incident vertex onto the separating plane before clamping it
    // to the face. The nearest face of the solid may be a different one.
    let point1 = cuboid1
        .project_local_point(vertex - normal1 * dist, true)
        .point;
    let point2 = pos12.inverse_transform_point(point1 + normal1 * dist);
    let proj2 = cuboid2.project_local_point(point2, true).point;
    if (proj2 - point2).abs().max_element() <= tolerance {
        return Some(Contact::new(point1, proj2, normal1, normal2, dist));
    }

    // In 3D parallel faces can cross without either containing a corner
    // of the other. Clip the incident edges against the reference box at
    // the instant of contact, allowing for roundoff in the transform.
    #[cfg(feature = "dim3")]
    {
        use crate::bounding_volume::BoundingVolume;
        let bounds = cuboid1.local_aabb().loosened(tolerance);
        let vertices = cuboid2.support_face(normal2).vertices;
        let mut a = vertices[3];
        for b in vertices {
            let origin = pos12 * a - normal1 * dist;
            let dir = pos12.rotation * (b - a);
            if let Some((lo, hi)) = bounds.clip_line_parameters(origin, dir) {
                let lo = lo.max(0.0);
                let hi = hi.min(1.0);
                if lo <= hi {
                    let t = (lo + hi) * 0.5;
                    return Some(Contact::new(
                        origin + dir * t,
                        a.lerp(b, t),
                        normal1,
                        normal2,
                        dist,
                    ));
                }
            }
            a = b;
        }
    }

    if dist > 0.0 {
        // Project the original vertex to keep the true corner distance.
        // Project back as in closest_points_cuboid_cuboid for parallel edges.
        let point1 = cuboid1.project_local_point(vertex, true).point;
        let point2 = cuboid2
            .project_local_point(pos12.inverse_transform_point(point1), true)
            .point;
        return separated_contact(pos12, point1, point2, normal1, prediction);
    }
    Some(Contact::new(point1, proj2, normal1, normal2, dist))
}

// For separated features the axis distance may only be a lower bound.
fn separated_contact(
    pos12: &Pose,
    point1: Vector,
    point2: Vector,
    axis: Vector,
    prediction: Real,
) -> Option<Contact> {
    let delta = pos12 * point2 - point1;
    let dist = delta.length();
    if dist > prediction {
        return None;
    }
    let normal1 = if dist > 0.0 { delta / dist } else { axis };
    Some(Contact::new(
        point1,
        point2,
        normal1,
        pos12.rotation.inverse() * -normal1,
        dist,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check_contact(
        pos12: Pose,
        a: &Cuboid,
        b: &Cuboid,
        prediction: Real,
        dist: Real,
        normal: Vector,
    ) {
        let contact = contact_cuboid_cuboid(&pos12, a, b, prediction).unwrap();
        let reversed = contact_cuboid_cuboid(&pos12.inverse(), b, a, prediction).unwrap();
        for c in [contact, reversed.flipped()] {
            assert!((c.dist - dist).abs() < 1.0e-5, "{c:?}");
            assert!((c.normal1 - normal).length() < 1.0e-5);
            assert!((pos12.rotation * c.normal2 + normal).length() < 1.0e-5);
            assert!((pos12 * c.point2 - c.point1 - normal * dist).length() < 1.0e-5);
            assert!((c.point1.abs() - a.half_extents).max_element().abs() < 1.0e-5);
            assert!((c.point2.abs() - b.half_extents).max_element().abs() < 1.0e-5);
        }
    }

    #[test]
    fn penetration_uses_the_separating_face() {
        let thin = Cuboid::new(Vector::splat(5.0) - Vector::X * 4.0);
        let wide = Cuboid::new(Vector::ONE + Vector::X);
        // The incident vertex is closer to the opposite face at x = -1.
        check_contact(
            Pose::from_translation(Vector::X * 0.5),
            &thin,
            &wide,
            0.0,
            -2.5,
            Vector::X,
        );

        let wall = Cuboid::new(Vector::splat(5.0) - Vector::Y * 3.0);
        let cube = Cuboid::new(Vector::ONE);
        // A side face is closer to the incident vertex than the face at x = 5.
        for offset in [-0.8, 0.8] {
            check_contact(
                Pose::from_translation(Vector::X * 4.5 + Vector::Y * offset),
                &wall,
                &cube,
                0.0,
                -1.5,
                Vector::X,
            );
        }
    }

    #[test]
    fn separated_corners_use_the_euclidean_distance() {
        use crate::math::RealField;
        let cube = Cuboid::new(Vector::ONE);
        let translation = Vector::X * 3.0 + Vector::Y * 4.5;
        #[cfg(feature = "dim2")]
        let pose = Pose::new(translation, Real::frac_pi_6());
        #[cfg(feature = "dim3")]
        let pose = Pose::new(translation, Vector::Z * Real::frac_pi_6());

        let corner = Vector::X + Vector::Y;
        let (normal, dist) = (pose * -corner - corner).normalize_and_length();
        for prediction in [10.0, 3.0] {
            check_contact(pose, &cube, &cube, prediction, dist, normal);
        }
        assert!(contact_cuboid_cuboid(&pose, &cube, &cube, 2.6).is_none());

        // The closest edges can overlap along Z without their endpoints aligning.
        #[cfg(feature = "dim3")]
        for z in [-1.5, 1.5] {
            let shifted = Pose::from_translation(Vector::Z * z) * pose;
            check_contact(shifted, &cube, &cube, 3.0, dist, normal);
        }
    }

    #[test]
    fn parallel_faces_use_their_shared_extent() {
        let small = Cuboid::new(Vector::ONE);
        let large = Cuboid::new(Vector::splat(2.0));
        for dist in [-0.25, 0.0, 0.25] {
            let pose = Pose::from_translation(Vector::X * (3.0 + dist));
            check_contact(pose, &small, &large, dist.max(0.0), dist, Vector::X);
        }
        let pose = Pose::from_translation(Vector::X * 3.25);
        assert!(contact_cuboid_cuboid(&pose, &small, &large, 0.24).is_none());
    }

    #[cfg(feature = "dim3")]
    #[test]
    fn edge_parallel_to_the_reference_face() {
        use crate::math::{RealField, Rotation};
        let cube = Cuboid::new(Vector::ONE);
        let bar = Cuboid::new(Vector::new(1.0, 3.0, 1.0));
        // The bar's long edge is parallel to the YZ plane. Its nearest
        // point along X is at 2 - sqrt(2), inside the face at x = 1.
        for angle in [0.3, 0.5, 0.7] {
            let rotation =
                Rotation::from_rotation_x(angle) * Rotation::from_rotation_y(Real::frac_pi_4());
            let pose = Pose::from_parts(Vector::X * 2.0, rotation);
            check_contact(
                pose,
                &cube,
                &bar,
                0.0,
                1.0 - (Vector::X + Vector::Y).length(),
                Vector::X,
            );
        }
    }

    #[cfg(feature = "dim3")]
    #[test]
    fn crossing_faces_have_a_common_witness() {
        use crate::math::{RealField, Rotation};
        let slab = Cuboid::new(Vector::new(1.0, 4.0, 0.5));
        let rot = Rotation::from_rotation_x(Real::frac_pi_4());
        let pose = Pose::from_parts(Vector::X * 1.75, rot);
        check_contact(pose, &slab, &slab, 0.0, -0.25, Vector::X);
    }

    #[cfg(feature = "dim3")]
    #[test]
    fn penetrating_edges_do_not_need_a_positive_prediction() {
        use crate::math::{RealField, Rotation};
        let bar = Cuboid::new(Vector::new(4.0, 1.0, 1.0));
        let tilt = Rotation::from_rotation_x(Real::frac_pi_4());
        let rotation = tilt * Rotation::from_rotation_z(Real::frac_pi_2()) * tilt;
        let axis = Vector::new(0.0, -1.0, 1.0);
        let pose = Pose::from_parts(axis * 1.5, rotation);
        check_contact(
            pose,
            &bar,
            &bar,
            0.0,
            -0.5 * axis.length(),
            axis.normalize(),
        );
    }
}
