// Regression test for https://github.com/dimforge/parry/issues/472
//
// `contact_support_map_halfspace` passed `pos12` (the halfspace's pose relative to the
// support-mapped shape) unchanged to `contact_halfspace_support_map`, which expects the
// opposite relative pose. With a translated or rotated halfspace, the contact computed with
// the support-mapped shape first was wrong. This checks that both orders agree.

use parry3d::math::{Pose, Vector};
use parry3d::query::contact;
use parry3d::shape::{Cuboid, HalfSpace};

fn check_both_orders(pos_plane: Pose, expected_dist: f32) {
    let cuboid = Cuboid::new(Vector::new(1.0, 1.0, 1.0));
    let halfspace = HalfSpace::new(Vector::X);
    let pos_cuboid = Pose::IDENTITY;
    let prediction = 3.0;

    let c12 = contact(&pos_plane, &halfspace, &pos_cuboid, &cuboid, prediction)
        .unwrap()
        .expect("the cuboid is within the prediction distance of the halfspace");
    let c21 = contact(&pos_cuboid, &cuboid, &pos_plane, &halfspace, prediction)
        .unwrap()
        .expect("the flipped query must detect the same contact");

    assert!(
        (c12.dist - expected_dist).abs() < 1.0e-5,
        "dist = {}",
        c12.dist
    );
    assert!((c21.dist - c12.dist).abs() < 1.0e-5, "dist = {}", c21.dist);
    assert!((c21.point1 - c12.point2).length() < 1.0e-5);
    assert!((c21.point2 - c12.point1).length() < 1.0e-5);
    assert!((c21.normal1 - c12.normal2).length() < 1.0e-5);
    assert!((c21.normal2 - c12.normal1).length() < 1.0e-5);
}

#[test]
fn translated_halfspace_contact_agrees_with_flipped_order() {
    // The halfspace boundary is the plane x = -3, the cuboid spans [-1, 1] on x.
    check_both_orders(Pose::translation(-3.0, 0.0, 0.0), 2.0);
}

#[test]
fn rotated_halfspace_contact_agrees_with_flipped_order() {
    // Rotating by 90 degrees around z turns the halfspace normal from +x into +y, and the
    // boundary ends up on the plane y = -2.5.
    let pos_plane = Pose::new(
        Vector::new(0.4, -2.5, 0.0),
        Vector::new(0.0, 0.0, core::f32::consts::FRAC_PI_2),
    );
    check_both_orders(pos_plane, 1.5);
}

#[test]
fn separated_beyond_prediction_gives_no_contact_in_either_order() {
    let cuboid = Cuboid::new(Vector::new(1.0, 1.0, 1.0));
    let halfspace = HalfSpace::new(Vector::X);
    let pos_plane = Pose::translation(-12.0, 0.0, 0.0);
    let prediction = 3.0;

    assert!(
        contact(&pos_plane, &halfspace, &Pose::IDENTITY, &cuboid, prediction)
            .unwrap()
            .is_none()
    );
    assert!(
        contact(&Pose::IDENTITY, &cuboid, &pos_plane, &halfspace, prediction)
            .unwrap()
            .is_none()
    );
}
