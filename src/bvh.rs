//! Bounding volume hierarchy over triangles, with Möller–Trumbore ray tests.
//!
//! Built top-down by splitting at the median centroid along the longest axis
//! of the node's centroid bounds; leaves hold up to four triangles. The tree
//! answers three questions: the closest hit along a ray, whether a segment is
//! blocked, and how many surfaces a ray crosses (for inside/outside tests).

use crate::vec3::Vec3;

#[derive(Clone, Debug)]
pub struct Tri {
    pub a: Vec3,
    pub e1: Vec3,
    pub e2: Vec3,
    /// Index of the polygon face this triangle belongs to.
    pub face: usize,
}

impl Tri {
    pub fn new(a: Vec3, b: Vec3, c: Vec3, face: usize) -> Tri {
        Tri { a, e1: b - a, e2: c - a, face }
    }

    fn lo(&self) -> Vec3 {
        self.a.min(self.a + self.e1).min(self.a + self.e2)
    }

    fn hi(&self) -> Vec3 {
        self.a.max(self.a + self.e1).max(self.a + self.e2)
    }

    fn centroid(&self) -> Vec3 {
        self.a + (self.e1 + self.e2) * (1.0 / 3.0)
    }

    /// Möller–Trumbore. Edges are inclusive (with a tiny tolerance) so a ray
    /// through a shared edge cannot slip between two triangles.
    pub fn intersect(&self, o: Vec3, d: Vec3) -> Option<f64> {
        const EDGE: f64 = 1e-10;
        let p = d.cross(self.e2);
        let det = self.e1.dot(p);
        if det.abs() < 1e-300 {
            return None;
        }
        let inv = 1.0 / det;
        let s = o - self.a;
        let u = s.dot(p) * inv;
        if !(-EDGE..=1.0 + EDGE).contains(&u) {
            return None;
        }
        let q = s.cross(self.e1);
        let v = d.dot(q) * inv;
        if v < -EDGE || u + v > 1.0 + EDGE {
            return None;
        }
        let t = self.e2.dot(q) * inv;
        Some(t)
    }
}

#[derive(Clone, Debug)]
struct Node {
    lo: Vec3,
    hi: Vec3,
    /// Leaf: first index into `order`. Inner: index of the left child.
    first: u32,
    /// Number of triangles for a leaf, 0 for an inner node.
    count: u32,
}

#[derive(Clone, Debug)]
pub struct Bvh {
    pub tris: Vec<Tri>,
    nodes: Vec<Node>,
    order: Vec<u32>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hit {
    pub t: f64,
    pub tri: usize,
    pub face: usize,
}

/// Smallest accepted hit distance, in metres.
pub const T_MIN: f64 = 1e-9;

impl Bvh {
    pub fn new(tris: Vec<Tri>) -> Bvh {
        let mut bvh = Bvh { order: (0..tris.len() as u32).collect(), tris, nodes: Vec::new() };
        if !bvh.tris.is_empty() {
            bvh.nodes.push(Node { lo: Vec3::default(), hi: Vec3::default(), first: 0, count: 0 });
            bvh.build(0, 0, bvh.tris.len());
        }
        bvh
    }

    fn build(&mut self, node: usize, start: usize, end: usize) {
        let mut lo = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut hi = -lo;
        let mut clo = lo;
        let mut chi = hi;
        for &i in &self.order[start..end] {
            let t = &self.tris[i as usize];
            lo = lo.min(t.lo());
            hi = hi.max(t.hi());
            clo = clo.min(t.centroid());
            chi = chi.max(t.centroid());
        }
        self.nodes[node].lo = lo;
        self.nodes[node].hi = hi;
        let n = end - start;
        let ext = chi - clo;
        let axis = if ext.x >= ext.y && ext.x >= ext.z {
            0
        } else if ext.y >= ext.z {
            1
        } else {
            2
        };
        if n <= 4 || ext.axis(axis) <= 0.0 {
            self.nodes[node].first = start as u32;
            self.nodes[node].count = n as u32;
            return;
        }
        let tris = &self.tris;
        // Sort by centroid along the axis, ties by index, so the tree is the
        // same on every platform.
        self.order[start..end].sort_by(|&a, &b| {
            let ca = tris[a as usize].centroid().axis(axis);
            let cb = tris[b as usize].centroid().axis(axis);
            ca.total_cmp(&cb).then(a.cmp(&b))
        });
        let mid = start + n / 2;
        let left = self.nodes.len();
        let blank = Node { lo: Vec3::default(), hi: Vec3::default(), first: 0, count: 0 };
        self.nodes.push(blank.clone());
        self.nodes.push(blank);
        self.nodes[node].first = left as u32;
        self.nodes[node].count = 0;
        self.build(left, start, mid);
        self.build(left + 1, mid, end);
    }

    fn slab(node: &Node, o: Vec3, inv: Vec3, tmax: f64) -> bool {
        let mut t0: f64 = 0.0;
        let mut t1 = tmax;
        for i in 0..3 {
            let a = (node.lo.axis(i) - o.axis(i)) * inv.axis(i);
            let b = (node.hi.axis(i) - o.axis(i)) * inv.axis(i);
            // NaN (0 * inf on a slab boundary) is ignored by min/max.
            t0 = t0.max(a.min(b));
            t1 = t1.min(a.max(b));
        }
        t0 <= t1 * (1.0 + 1e-12) + 1e-12
    }

    /// Visits every triangle whose leaf box the ray reaches before `tmax`.
    fn walk(&self, o: Vec3, d: Vec3, tmax: &mut f64, mut f: impl FnMut(usize, &mut f64) -> bool) {
        if self.nodes.is_empty() {
            return;
        }
        let inv = Vec3::new(1.0 / d.x, 1.0 / d.y, 1.0 / d.z);
        let mut stack = [0u32; 64];
        let mut sp = 1;
        while sp > 0 {
            sp -= 1;
            let node = &self.nodes[stack[sp] as usize];
            if !Self::slab(node, o, inv, *tmax) {
                continue;
            }
            if node.count > 0 {
                let first = node.first as usize;
                for k in first..first + node.count as usize {
                    if f(self.order[k] as usize, tmax) {
                        return;
                    }
                }
            } else if sp + 2 <= stack.len() {
                stack[sp] = node.first + 1;
                stack[sp + 1] = node.first;
                sp += 2;
            }
        }
    }

    /// Closest hit with `T_MIN < t < tmax`, ignoring triangles of `skip_face`.
    pub fn closest(&self, o: Vec3, d: Vec3, tmax: f64, skip_face: usize) -> Option<Hit> {
        let mut best: Option<Hit> = None;
        let mut limit = tmax;
        self.walk(o, d, &mut limit, |i, limit| {
            let tri = &self.tris[i];
            if tri.face == skip_face {
                return false;
            }
            if let Some(t) = tri.intersect(o, d)
                && t > T_MIN
                && t < *limit
            {
                *limit = t;
                best = Some(Hit { t, tri: i, face: tri.face });
            }
            false
        });
        best
    }

    /// True if any triangle not on `skip_a` or `skip_b` lies on the ray
    /// strictly between `T_MIN` and `tmax`.
    pub fn occluded(&self, o: Vec3, d: Vec3, tmax: f64, skip_a: usize, skip_b: usize) -> bool {
        let mut hit = false;
        let mut limit = tmax;
        self.walk(o, d, &mut limit, |i, _| {
            let tri = &self.tris[i];
            if tri.face == skip_a || tri.face == skip_b {
                return false;
            }
            if let Some(t) = tri.intersect(o, d)
                && t > T_MIN
                && t < tmax
            {
                hit = true;
                return true;
            }
            false
        });
        hit
    }

    /// Number of distinct crossings along the whole ray, for parity tests.
    /// Hits closer than 1e-9 m to each other count once (a shared edge).
    pub fn crossings(&self, o: Vec3, d: Vec3) -> usize {
        let mut ts = Vec::new();
        let mut limit = f64::INFINITY;
        self.walk(o, d, &mut limit, |i, _| {
            if let Some(t) = self.tris[i].intersect(o, d)
                && t > T_MIN
            {
                ts.push(t);
            }
            false
        });
        ts.sort_by(|a, b| a.total_cmp(b));
        ts.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
        ts.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Rng;

    fn soup(n: usize, seed: u64) -> Vec<Tri> {
        let mut r = Rng::new(seed);
        (0..n)
            .map(|i| {
                let c = Vec3::new(r.uniform() * 10.0, r.uniform() * 10.0, r.uniform() * 10.0);
                let a = r.sphere();
                let b = r.sphere();
                let d = r.sphere();
                Tri::new(c + a, c + b * 0.8, c + d * 0.6, i)
            })
            .collect()
    }

    #[test]
    fn matches_brute_force() {
        let tris = soup(500, 11);
        let bvh = Bvh::new(tris.clone());
        let mut r = Rng::new(5);
        let mut hits = 0;
        for _ in 0..3000 {
            let o = Vec3::new(r.uniform() * 12.0 - 1.0, r.uniform() * 12.0 - 1.0, r.uniform() * 12.0 - 1.0);
            let d = r.sphere();
            let brute = tris
                .iter()
                .enumerate()
                .filter_map(|(i, t)| t.intersect(o, d).filter(|&t| t > T_MIN).map(|t| (t, i)))
                .min_by(|a, b| a.0.total_cmp(&b.0));
            let fast = bvh.closest(o, d, f64::INFINITY, usize::MAX).map(|h| (h.t, h.tri));
            assert_eq!(brute, fast);
            if let Some((t, _)) = brute {
                hits += 1;
                assert!(bvh.occluded(o, d, t * 1.001, usize::MAX, usize::MAX));
                assert!(!bvh.occluded(o, d, t * 0.999, usize::MAX, usize::MAX));
            }
        }
        assert!(hits > 500);
    }

    #[test]
    fn every_triangle_is_reachable() {
        let tris = soup(300, 2);
        let bvh = Bvh::new(tris.clone());
        for (i, t) in tris.iter().enumerate() {
            let c = t.centroid();
            let n = t.e1.cross(t.e2).unit();
            let o = c + n * 0.01;
            let h = bvh.closest(o, -n, 0.02, usize::MAX).expect("triangle missing from the tree");
            assert_eq!(h.tri, i);
        }
    }
}
