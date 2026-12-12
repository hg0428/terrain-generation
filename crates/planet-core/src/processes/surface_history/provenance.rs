//! Where in the excavation cavity the ejecta landing at each range came from.
//!
//! Ejecta are not the cavity's mean: material launched near the impact point
//! leaves fastest and lands farthest, and it comes from shallow depth;
//! material from the deepest part of the cavity is launched last, slowest,
//! near the transient rim, and lands closest ("inverted stratigraphy";
//! Melosh 1989, ch. 5 and 6).
//!
//! The rank structure comes from Maxwell's Z-model with Z = 3 and the flow
//! centre at the surface (Maxwell 1977; Melosh 1989, §5.3): streamlines
//! R = x·(1 − cos θ) (θ from the downward vertical) leave the surface at
//! radius x, a parcel on the streamline sits at depth z = x·u·(1 − u) with
//! u = 1 − cos θ, and the volume between streamlines x and x + dx is
//! 2π·x²·u³·du·dx. So the volume launched inside x grows as x³, and the
//! parcels launched at x come from depths spread as 4u³ over u ∈ [0, 1].
//!
//! The volumes by depth come from the model's own cavity (a paraboloid
//! `d_e·(1 − ρ²/r²)`, whose volume above normalised depth ζ is 2ζ − ζ²),
//! not from the Z-model's lens. The two are joined by quantiles: a parcel
//! at the lens depth quantile p sits at the paraboloid's depth quantile p.
//! This keeps the Z-model's ordering (which depths land where) while every
//! depth level of the real cavity is ejected exactly once.
//!
//! Ranges enter through `F`, the share of the crater's ejecta that lands
//! beyond a point: the fastest (innermost) `F` of the launched volume, so
//! the launch radius is x = r_e·F^(1/3).

/// Weights of normalised cavity depth bins for ejecta landing where a share
/// `F` of the ejecta lands farther out.
pub struct Provenance {
    depth_bins: usize,
    /// `f_nodes` rows of `depth_bins` weights (each row sums to 1), at
    /// F^(1/3) = i/(f_nodes − 1).
    rows: Vec<f64>,
    f_nodes: usize,
}

/// Quadrature points per unit for the tables (midpoint rule).
const QUAD: usize = 400;

impl Provenance {
    pub fn new(depth_bins: usize, f_nodes: usize) -> Self {
        assert!(depth_bins >= 1 && f_nodes >= 2);
        // Lens depth CDF G(ζ) on a fine grid: x ~ 3x², u ~ 4u³, ζ = 4u(1−u)x.
        let g_n = 4096;
        let mut g = vec![0.0f64; g_n + 1];
        for i in 0..QUAD {
            let x = (i as f64 + 0.5) / QUAD as f64;
            let wx = 3.0 * x * x / QUAD as f64;
            for j in 0..QUAD {
                let u = (j as f64 + 0.5) / QUAD as f64;
                let wu = 4.0 * u * u * u / QUAD as f64;
                let zeta = 4.0 * u * (1.0 - u) * x;
                let k = ((zeta * g_n as f64) as usize).min(g_n - 1) + 1;
                g[k] += wx * wu;
            }
        }
        for k in 1..=g_n {
            g[k] += g[k - 1];
        }
        let total = g[g_n];
        for v in g.iter_mut() {
            *v /= total;
        }
        let lens_cdf = |zeta: f64| {
            let p = zeta.clamp(0.0, 1.0) * g_n as f64;
            let k = (p as usize).min(g_n - 1);
            let f = p - k as f64;
            g[k] + f * (g[k + 1] - g[k])
        };
        // Paraboloid quantile: volume above ζ is 2ζ − ζ².
        let par_of = |p: f64| 1.0 - (1.0 - p.clamp(0.0, 1.0)).sqrt();
        let mut rows = vec![0.0; f_nodes * depth_bins];
        for i in 0..f_nodes {
            let x = i as f64 / (f_nodes - 1) as f64;
            let row = &mut rows[i * depth_bins..(i + 1) * depth_bins];
            if x == 0.0 {
                row[0] = 1.0; // launched at the point of impact: the very top
                continue;
            }
            for j in 0..QUAD {
                let u = (j as f64 + 0.5) / QUAD as f64;
                let w = 4.0 * u * u * u / QUAD as f64;
                let zp = par_of(lens_cdf(4.0 * u * (1.0 - u) * x));
                let b = ((zp * depth_bins as f64) as usize).min(depth_bins - 1);
                row[b] += w;
            }
            let s: f64 = row.iter().sum();
            row.iter_mut().for_each(|v| *v /= s);
        }
        Provenance {
            depth_bins,
            rows,
            f_nodes,
        }
    }

    pub fn depth_bins(&self) -> usize {
        self.depth_bins
    }

    /// Depth-bin weights (summing to 1) for ejecta where a share `f` of the
    /// ejecta lands farther out, written into `out`.
    pub fn weights(&self, f: f64, out: &mut [f64]) {
        let x = f.clamp(0.0, 1.0).cbrt() * (self.f_nodes - 1) as f64;
        let i = (x as usize).min(self.f_nodes - 2);
        let t = x - i as f64;
        let (a, b) = (
            &self.rows[i * self.depth_bins..(i + 1) * self.depth_bins],
            &self.rows[(i + 1) * self.depth_bins..(i + 2) * self.depth_bins],
        );
        for ((o, p), q) in out.iter_mut().zip(a).zip(b) {
            *o = (1.0 - t) * p + t * q;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_depth_is_ejected_once() {
        // Integrating the weights over the launched volume (uniform in F)
        // must give the paraboloid's volume per depth bin: 2ζ − ζ² per bin edge.
        let bins = 16;
        let p = Provenance::new(bins, 129);
        let mut acc = vec![0.0; bins];
        let mut w = vec![0.0; bins];
        let n = 20000;
        for i in 0..n {
            p.weights((i as f64 + 0.5) / n as f64, &mut w);
            for (a, x) in acc.iter_mut().zip(&w) {
                *a += x / n as f64;
            }
        }
        for (b, a) in acc.iter().enumerate() {
            let (z0, z1) = (b as f64 / bins as f64, (b + 1) as f64 / bins as f64);
            let want = (2.0 * z1 - z1 * z1) - (2.0 * z0 - z0 * z0);
            assert!((a - want).abs() < 0.004, "bin {b}: {a} vs {want}");
        }
    }

    #[test]
    fn deep_material_lands_near_the_rim() {
        let p = Provenance::new(10, 129);
        let mean_depth = |f: f64| {
            let mut w = vec![0.0; 10];
            p.weights(f, &mut w);
            w.iter()
                .enumerate()
                .map(|(b, x)| (b as f64 + 0.5) / 10.0 * x)
                .sum::<f64>()
        };
        let (rim, mid, far) = (mean_depth(1.0), mean_depth(0.3), mean_depth(0.01));
        assert!(rim > mid && mid > far, "{rim} {mid} {far}");
        // Far ejecta come from the top fifth only.
        let mut w = vec![0.0; 10];
        p.weights(0.01, &mut w);
        assert!(w[2..].iter().sum::<f64>() < 1e-9);
        // The rim receives material from the deepest bin.
        p.weights(1.0, &mut w);
        assert!(w[9] > 0.0);
    }
}
