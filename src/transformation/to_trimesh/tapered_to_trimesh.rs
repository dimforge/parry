#[cfg(not(feature = "std"))]
use crate::math::ComplexField;
use crate::math::{Real, RealField, Vector};
use crate::shape::{TaperedCapsule, TaperedCylinder};
use crate::transformation::utils;
use alloc::vec::Vec;

/// Revolves an open `(r >= 0, y)` meridional profile from bottom (`y_min`) to top (`y_max`)
/// around the `+Y` axis into a closed outward-wound (CCW) triangle mesh.
fn revolve_closed_profile(profile: &[(Real, Real)], nsubdiv: u32) -> (Vec<Vector>, Vec<[u32; 3]>) {
    let n = nsubdiv.max(3);
    let dtheta = Real::two_pi() / (n as Real);
    let mut coords = Vec::new();
    let mut indices = Vec::new();

    #[derive(Copy, Clone)]
    enum Station {
        Pole(u32),
        Ring(u32),
    }

    let mut stations = Vec::with_capacity(profile.len() + 2);
    if let Some(&(r0, y0)) = profile.first() {
        if r0 > 1e-7 {
            let pole = coords.len() as u32;
            coords.push(Vector::new(0.0, y0, 0.0));
            stations.push(Station::Pole(pole));
        }
    }

    for &(r, y) in profile {
        if r <= 1e-7 {
            let pole = coords.len() as u32;
            coords.push(Vector::new(0.0, y, 0.0));
            stations.push(Station::Pole(pole));
        } else {
            let start = coords.len() as u32;
            utils::push_circle(r, n, dtheta, y, &mut coords);
            stations.push(Station::Ring(start));
        }
    }

    if let Some(&(rl, yl)) = profile.last() {
        if rl > 1e-7 {
            let pole = coords.len() as u32;
            coords.push(Vector::new(0.0, yl, 0.0));
            stations.push(Station::Pole(pole));
        }
    }

    // `push_circle` generates vertices CCW when viewed from +Y (`r̂ × t̂ = +ŷ`, `t̂ × ŷ = +r̂`).
    for pair in stations.windows(2) {
        match (pair[0], pair[1]) {
            (Station::Pole(p_bot), Station::Ring(r_top)) => {
                for i in 0..n {
                    let next = (i + 1) % n;
                    indices.push([p_bot, r_top + next, r_top + i]);
                }
            }
            (Station::Ring(r_bot), Station::Pole(p_top)) => {
                for i in 0..n {
                    let next = (i + 1) % n;
                    indices.push([r_bot + i, r_bot + next, p_top]);
                }
            }
            (Station::Ring(r_bot), Station::Ring(r_top)) => {
                for i in 0..n {
                    let next = (i + 1) % n;
                    indices.push([r_bot + i, r_bot + next, r_top + next]);
                    indices.push([r_bot + i, r_top + next, r_top + i]);
                }
            }
            (Station::Pole(_), Station::Pole(_)) => {}
        }
    }

    (coords, indices)
}

impl TaperedCylinder {
    /// Discretizes the boundary of this tapered cylinder as an outward-wound triangle mesh.
    pub fn to_trimesh(&self, nsubdiv: u32) -> (Vec<Vector>, Vec<[u32; 3]>) {
        let profile = [
            (self.radius_bottom, -self.half_height),
            (self.radius_top, self.half_height),
        ];
        revolve_closed_profile(&profile, nsubdiv)
    }
}

impl TaperedCapsule {
    /// Discretizes the boundary of this tapered capsule as an outward-wound triangle mesh.
    pub fn to_trimesh(&self, ntheta_subdiv: u32, nphi_subdiv: u32) -> (Vec<Vector>, Vec<[u32; 3]>) {
        let h = self.half_height;
        let rb = self.radius_bottom;
        let rt = self.radius_top;
        let height = 2.0 * h;
        let dr = rb - rt;
        let cap_steps = (nphi_subdiv / 2).max(2);
        let half_pi = Real::frac_pi_2();

        let mut profile: Vec<(Real, Real)> = Vec::new();
        let mut push_pt = |r: Real, y: Real| {
            let r_clamped = r.max(0.0);
            if let Some(&(pr, py)) = profile.last() {
                if ((r_clamped - pr) * (r_clamped - pr) + (y - py) * (y - py)).sqrt() <= 1e-6 {
                    return;
                }
            }
            profile.push((r_clamped, y));
        };

        if height <= dr.abs() {
            let (r, cy) = if rb >= rt { (rb, -h) } else { (rt, h) };
            let steps = (cap_steps * 2).max(4);
            for i in 0..=steps {
                let a = -half_pi + (Real::pi() * (i as Real)) / (steps as Real);
                let rc = if i == 0 || i == steps {
                    0.0
                } else {
                    r * a.cos()
                };
                push_pt(rc, cy + r * a.sin());
            }
            return revolve_closed_profile(&profile, ntheta_subdiv);
        }

        let theta = (dr / height).clamp(-1.0, 1.0).asin();
        if rb > 0.0 {
            for i in 0..=cap_steps {
                let a = -half_pi + ((theta + half_pi) * (i as Real)) / (cap_steps as Real);
                push_pt(if i == 0 { 0.0 } else { rb * a.cos() }, -h + rb * a.sin());
            }
        } else {
            push_pt(0.0, -h);
        }

        if rt > 0.0 {
            for i in 0..=cap_steps {
                let a = theta + ((half_pi - theta) * (i as Real)) / (cap_steps as Real);
                push_pt(
                    if i == cap_steps { 0.0 } else { rt * a.cos() },
                    h + rt * a.sin(),
                );
            }
        } else {
            push_pt(0.0, h);
        }

        revolve_closed_profile(&profile, ntheta_subdiv)
    }
}
