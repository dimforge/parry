// Regression test for https://github.com/dimforge/parry/issues/429
// (adapted from the test of PR #430, by its author)
//
// `cast_shapes` returned a time of impact short by an amount scaling with the target
// shape's extent: with large support coordinates orthogonal to the cast, float
// cancellation kept the GJK upper bound from decreasing and the last-chance exit
// returned the unrefined lower bound. It now refines it with the simplex witnesses.

use parry3d::math::{Pose, Real, Vector};
use parry3d::query::{self, ShapeCastOptions};
use parry3d::shape::{Ball, Cuboid};

#[test]
fn shape_cast_toi_accuracy_does_not_scale_with_shape_extent() {
    const BALL_RADIUS: Real = 0.5166;
    const MAX_TOI_ERROR: Real = 2.0e-4; // 0.2 mm.
    const MAX_WITNESS_ERROR: Real = 1.0e-6;
    const MAX_NORMAL_ERROR: Real = 5.0e-4;

    let ball = Ball::new(BALL_RADIUS);
    let direction = -Vector::Y;
    let mut toi_errors = Vec::new();

    for half_extent in [5.0, 50.0, 500.0] {
        let ground = Cuboid::new(Vector::new(half_extent, 0.5, half_extent));
        let ground_pose = Pose::translation(0.0, -0.5, 0.0);
        let mut max_toi_error: Real = 0.0;
        let mut max_witness_error: Real = 0.0;
        let mut max_normal_error: Real = 0.0;

        // Sweep sub-millimetre start offsets at several lateral positions. This mirrors
        // suspension probes near their resting pose while exercising large support points.
        for i in 0..200 {
            let y = 1.177 + i as Real * 5.0e-5;
            for (x, z) in [(1.4, 2.8), (-1.4, -0.4), (1.4, -2.0), (-1.4, 2.0)] {
                let ball_pose = Pose::translation(x, y, z);
                let hit = query::cast_shapes(
                    &ground_pose,
                    Vector::ZERO,
                    &ground,
                    &ball_pose,
                    direction,
                    &ball,
                    ShapeCastOptions::with_max_time_of_impact(2.0),
                )
                .unwrap()
                .expect("the downward cast should hit the cuboid");

                let expected_toi = y - BALL_RADIUS;
                max_toi_error = max_toi_error.max((hit.time_of_impact - expected_toi).abs());

                let witness1 = ground_pose.transform_point(hit.witness1);
                max_witness_error = max_witness_error.max(witness1.y.abs());
                max_normal_error = max_normal_error.max((hit.normal1 - Vector::Y).length());
            }
        }

        assert!(
            max_witness_error <= MAX_WITNESS_ERROR,
            "shape-cast witness error {max_witness_error} exceeded {MAX_WITNESS_ERROR} for half-extent {half_extent}",
        );
        assert!(
            max_normal_error <= MAX_NORMAL_ERROR,
            "shape-cast normal error {max_normal_error} exceeded {MAX_NORMAL_ERROR} for half-extent {half_extent}",
        );
        println!(
            "half-extent {half_extent}: max TOI error = {} mm, max witness error = {} mm",
            max_toi_error * 1000.0,
            max_witness_error * 1000.0,
        );
        toi_errors.push((half_extent, max_toi_error));
    }

    for (half_extent, max_toi_error) in toi_errors {
        assert!(
            max_toi_error <= MAX_TOI_ERROR,
            "shape-cast TOI error {max_toi_error} exceeded {MAX_TOI_ERROR} for half-extent {half_extent}",
        );
    }
}

#[test]
fn oblique_round_cone_ray_cast_does_not_overshoot_curved_cap() {
    use parry3d::query::{Ray, RayCast};
    use parry3d::shape::{Cone, RoundShape};

    let h: Real = 0.5498;
    let rb: Real = 0.389;
    let rt: Real = 0.25;
    let y_cone: Real = 0.017570935;
    let rc = RoundShape {
        inner_shape: Cone::new(0.25732906, 0.13448438),
        border_radius: rt,
    };

    let sin_t = (rb - rt) / h;
    let cos_t = (1.0 - sin_t * sin_t).sqrt();
    let y1 = -h * 0.5 + rb * sin_t;
    let r1 = rb * cos_t;
    let y2 = h * 0.5 + rt * sin_t;
    let r2 = rt * cos_t;
    let exact_radius_at_y = |y: Real| -> Real {
        if y <= y1 {
            (rb * rb - (y + h * 0.5).powi(2)).sqrt()
        } else if y >= y2 {
            (rt * rt - (y - h * 0.5).powi(2)).sqrt()
        } else {
            r1 + ((y - y1) / (y2 - y1)) * (r2 - r1)
        }
    };

    let phi: Real = core::f32::consts::PI / 24.0;
    let (dx, dz) = (phi.cos(), phi.sin());
    for y in [y1, 0.5 * (y1 + y2), y2, 0.42] {
        let ray0 = Ray::new(
            Vector::new(2.0, y - y_cone, 0.0),
            Vector::new(-1.0, 0.0, 0.0),
        );
        let ray_mid = Ray::new(
            Vector::new(2.0 * dx, y - y_cone, 2.0 * dz),
            Vector::new(-dx, 0.0, -dz),
        );
        let r0 = 2.0
            - rc.cast_local_ray_and_get_normal(&ray0, 4.0, true)
                .unwrap()
                .time_of_impact;
        let r_mid = 2.0
            - rc.cast_local_ray_and_get_normal(&ray_mid, 4.0, true)
                .unwrap()
                .time_of_impact;
        let exact = exact_radius_at_y(y);
        assert!(
            (r0 - r_mid).abs() < 1.0e-6,
            "SO(2) invariance at y={y}: r0={r0}, r_mid={r_mid}"
        );
        assert!(
            (r_mid - exact).abs() < 2.5e-4,
            "RoundCone raycast at y={y}: r_mid={r_mid}, exact={exact}, err={}",
            r_mid - exact
        );
    }
}

#[test]
fn oblique_curved_shapes_ray_cast_matches_analytic_surface() {
    use parry3d::query::{Ray, RayCast};
    use parry3d::shape::{Capsule, Cylinder, RoundShape};

    let phi: Real = 0.37;
    let (dx, dz) = (phi.cos(), phi.sin());

    // RoundCylinder cap + flank
    let cyl = RoundShape {
        inner_shape: Cylinder::new(0.4, 0.3),
        border_radius: 0.2,
    };
    for (y, exact_r) in [
        (0.0, 0.5),
        (0.25, 0.5),
        (0.52, 0.3 + (0.04 - 0.12_f32.powi(2)).sqrt() as Real),
    ] {
        let ray = Ray::new(
            Vector::new(2.0 * dx, y, 2.0 * dz),
            Vector::new(-dx, 0.0, -dz),
        );
        let hit = cyl.cast_local_ray_and_get_normal(&ray, 4.0, true).unwrap();
        let r_hit = 2.0 - hit.time_of_impact;
        assert!(
            (r_hit - exact_r).abs() < 2.5e-4,
            "RoundCylinder y={y}: got {r_hit}, expected {exact_r}"
        );
    }

    // Capsule hemisphere cap
    let cap = Capsule::new_y(0.5, 0.35);
    let y_cap: Real = 0.71;
    let exact_cap_r = (0.35_f32.powi(2) - (0.71_f32 - 0.5_f32).powi(2)).sqrt() as Real;
    let ray_cap = Ray::new(
        Vector::new(2.0 * dx, y_cap, 2.0 * dz),
        Vector::new(-dx, 0.0, -dz),
    );
    let hit_cap = cap
        .cast_local_ray_and_get_normal(&ray_cap, 4.0, true)
        .unwrap();
    let r_cap = 2.0 - hit_cap.time_of_impact;
    assert!(
        (r_cap - exact_cap_r).abs() < 2.0e-4,
        "Capsule cap: got {r_cap}, expected {exact_cap_r}"
    );
}
