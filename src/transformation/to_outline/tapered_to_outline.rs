#[cfg(not(feature = "std"))]
use crate::math::ComplexField;
use crate::math::{Real, RealField, Vector};
use crate::shape::{TaperedCapsule, TaperedCylinder};
use crate::transformation::utils;
use alloc::vec::Vec;

impl TaperedCylinder {
    /// Outlines this tapered cylinder using polylines.
    pub fn to_outline(&self, nsubdiv: u32) -> (Vec<Vector>, Vec<[u32; 2]>) {
        let n = nsubdiv.max(3);
        let dtheta = Real::two_pi() / (n as Real);
        let mut vtx = Vec::new();
        let mut idx = Vec::new();

        let bot_start = 0u32;
        utils::push_circle(self.radius_bottom, n, dtheta, -self.half_height, &mut vtx);
        let top_start = vtx.len() as u32;
        utils::push_circle(self.radius_top, n, dtheta, self.half_height, &mut vtx);

        for i in 0..n {
            let next = (i + 1) % n;
            idx.push([bot_start + i, bot_start + next]);
            idx.push([top_start + i, top_start + next]);
        }
        let pillars = 4.min(n);
        for k in 0..pillars {
            let i = (k * n) / pillars;
            idx.push([bot_start + i, top_start + i]);
        }
        (vtx, idx)
    }
}

impl TaperedCapsule {
    /// Outlines this tapered capsule using polylines.
    pub fn to_outline(&self, nsubdiv: u32) -> (Vec<Vector>, Vec<[u32; 2]>) {
        let n = nsubdiv.max(4);
        let dtheta = Real::two_pi() / (n as Real);
        let mut vtx = Vec::new();
        let mut idx = Vec::new();

        let h = self.half_height;
        let rb = self.radius_bottom;
        let rt = self.radius_top;

        let bot_start = vtx.len() as u32;
        utils::push_circle(rb, n, dtheta, -h, &mut vtx);
        let top_start = vtx.len() as u32;
        utils::push_circle(rt, n, dtheta, h, &mut vtx);

        for i in 0..n {
            let next = (i + 1) % n;
            idx.push([bot_start + i, bot_start + next]);
            idx.push([top_start + i, top_start + next]);
        }

        // Two orthogonal meridional outlines in the XY and ZY planes.
        let half = (n / 2).max(2);
        let half_pi = Real::frac_pi_2();
        let height = 2.0 * h;
        let theta = if height > (rb - rt).abs() && height > 0.0 {
            ((rb - rt) / height).clamp(-1.0, 1.0).asin()
        } else {
            0.0
        };

        let axes: [(Real, Real); 2] = [(1.0, 0.0), (0.0, 1.0)];
        let signs: [Real; 2] = [1.0, -1.0];
        for &(cx, cz) in &axes {
            let mut ring = Vec::new();
            for s in &signs {
                if s > &0.0 {
                    for i in 0..=half {
                        let a = -half_pi + ((theta + half_pi) * (i as Real)) / (half as Real);
                        ring.push(Vector::new(
                            cx * s * rb * a.cos(),
                            -h + rb * a.sin(),
                            cz * s * rb * a.cos(),
                        ));
                    }
                    for i in 0..=half {
                        let a = theta + ((half_pi - theta) * (i as Real)) / (half as Real);
                        ring.push(Vector::new(
                            cx * s * rt * a.cos(),
                            h + rt * a.sin(),
                            cz * s * rt * a.cos(),
                        ));
                    }
                } else {
                    for i in 0..=half {
                        let a = half_pi - ((half_pi - theta) * (i as Real)) / (half as Real);
                        ring.push(Vector::new(
                            cx * s * rt * a.cos(),
                            h + rt * a.sin(),
                            cz * s * rt * a.cos(),
                        ));
                    }
                    for i in 0..=half {
                        let a = theta - ((theta + half_pi) * (i as Real)) / (half as Real);
                        ring.push(Vector::new(
                            cx * s * rb * a.cos(),
                            -h + rb * a.sin(),
                            cz * s * rb * a.cos(),
                        ));
                    }
                }
            }
            let base = vtx.len() as u32;
            let m = ring.len() as u32;
            vtx.extend(ring);
            for i in 0..m {
                idx.push([base + i, base + ((i + 1) % m)]);
            }
        }

        (vtx, idx)
    }
}
