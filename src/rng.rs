//! xoshiro256** seeded through SplitMix64, plus direction sampling that uses
//! only `+ - * /` and `sqrt` (rejection sampling, no trigonometry), so the
//! same seed gives the same rays on every platform.

use crate::vec3::Vec3;

#[derive(Clone, Debug)]
pub struct Rng {
    s: [u64; 4],
}

fn splitmix(x: &mut u64) -> u64 {
    *x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *x;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

impl Rng {
    pub fn new(seed: u64) -> Rng {
        let mut x = seed;
        let a = splitmix(&mut x);
        let b = splitmix(&mut x);
        let c = splitmix(&mut x);
        let d = splitmix(&mut x);
        Rng { s: [a, b, c, d] }
    }

    /// An independent stream for sub-task `k` of a run seeded with `seed`.
    pub fn stream(seed: u64, k: u64) -> Rng {
        let mut x = seed ^ k.wrapping_mul(0xd1b5_4a32_d192_ed03);
        Rng::new(splitmix(&mut x))
    }

    pub fn next_u64(&mut self) -> u64 {
        let r = self.s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        r
    }

    /// Uniform in [0, 1).
    pub fn uniform(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / 9_007_199_254_740_992.0)
    }

    /// Uniform in [-1, 1).
    fn signed(&mut self) -> f64 {
        2.0 * self.uniform() - 1.0
    }

    /// Uniform direction on the unit sphere (Marsaglia 1972).
    pub fn sphere(&mut self) -> Vec3 {
        loop {
            let u = self.signed();
            let v = self.signed();
            let s = u * u + v * v;
            if s < 1.0 && s > 0.0 {
                let f = 2.0 * (1.0 - s).sqrt();
                return Vec3::new(u * f, v * f, 1.0 - 2.0 * s);
            }
        }
    }

    /// Cosine-weighted (Lambert) direction about the unit normal `n`:
    /// a uniform point on the unit disk lifted onto the hemisphere.
    pub fn lambert(&mut self, n: Vec3) -> Vec3 {
        let (u, v, s) = loop {
            let u = self.signed();
            let v = self.signed();
            let s = u * u + v * v;
            if s < 1.0 {
                break (u, v, s);
            }
        };
        let w = (1.0 - s).sqrt();
        let a = if n.x.abs() > 0.5 { Vec3::new(0.0, 1.0, 0.0) } else { Vec3::new(1.0, 0.0, 0.0) };
        let t = n.cross(a).unit();
        let b = n.cross(t);
        (t * u + b * v + n * w).unit()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sphere_is_uniform() {
        let mut r = Rng::new(7);
        let n = 200_000;
        let mut mean = Vec3::default();
        let mut upper = 0usize;
        let mut zz = 0.0;
        for _ in 0..n {
            let d = r.sphere();
            assert!((d.norm() - 1.0).abs() < 1e-12);
            mean = mean + d;
            if d.z > 0.5 {
                upper += 1;
            }
            zz += d.z * d.z;
        }
        let m = mean * (1.0 / n as f64);
        assert!(m.norm() < 0.01);
        // A cap above z = 0.5 holds a quarter of a uniform sphere.
        assert!((upper as f64 / n as f64 - 0.25).abs() < 0.005);
        assert!((zz / n as f64 - 1.0 / 3.0).abs() < 0.005);
    }

    #[test]
    fn lambert_has_cosine_law() {
        let mut r = Rng::new(3);
        let nrm = Vec3::new(0.3, -0.5, 0.8).unit();
        let n = 200_000;
        let mut c = 0.0;
        let mut c2 = 0.0;
        for _ in 0..n {
            let d = r.lambert(nrm);
            let k = d.dot(nrm);
            assert!(k >= 0.0);
            c += k;
            c2 += k * k;
        }
        // For p(theta) ~ cos(theta): E[cos] = 2/3, E[cos^2] = 1/2.
        assert!((c / n as f64 - 2.0 / 3.0).abs() < 0.004);
        assert!((c2 / n as f64 - 0.5).abs() < 0.004);
    }

    #[test]
    fn streams_differ_and_repeat() {
        let a: Vec<u64> = (0..4).map(|_| 0).scan(Rng::stream(1, 2), |r, _| Some(r.next_u64())).collect();
        let b: Vec<u64> = (0..4).map(|_| 0).scan(Rng::stream(1, 2), |r, _| Some(r.next_u64())).collect();
        let c: Vec<u64> = (0..4).map(|_| 0).scan(Rng::stream(1, 3), |r, _| Some(r.next_u64())).collect();
        assert_eq!(a, b);
        assert_ne!(a, c);
    }
}
