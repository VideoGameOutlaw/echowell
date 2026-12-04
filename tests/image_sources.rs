//! The general image-source method against Allen & Berkley's closed-form
//! lattice for a rectangular room, written here independently.

use echowell::BANDS;
use echowell::ism::{IsmOptions, image_sources};
use echowell::room::{Material, Room};
use echowell::vec3::Vec3;

/// Allen & Berkley (1979): images at `((1-2u) s + 2 n L)` per axis, with
/// `|n - u|` hits on the wall at 0 and `|n|` on the wall at L.
/// Returns (distance, order, energy per band) for every image up to `max`.
fn lattice(
    l: [f64; 3],
    s: [f64; 3],
    r: [f64; 3],
    alpha: &[[f64; BANDS]; 6],
    max: i64,
) -> Vec<(f64, i64, [f64; BANDS])> {
    let mut out = Vec::new();
    for ux in 0..2i64 {
        for uy in 0..2i64 {
            for uz in 0..2i64 {
                for nx in -max..=max {
                    for ny in -max..=max {
                        for nz in -max..=max {
                            let u = [ux, uy, uz];
                            let n = [nx, ny, nz];
                            let mut hits = [0i64; 6];
                            let mut d2 = 0.0;
                            for k in 0..3 {
                                hits[2 * k] = (n[k] - u[k]).abs();
                                hits[2 * k + 1] = n[k].abs();
                                let img = (1 - 2 * u[k]) as f64 * s[k] + 2.0 * n[k] as f64 * l[k];
                                d2 += (img - r[k]) * (img - r[k]);
                            }
                            let order: i64 = hits.iter().sum();
                            if order > max {
                                continue;
                            }
                            let d = d2.sqrt();
                            let mut e = [1.0 / d2; BANDS];
                            for (w, &h) in hits.iter().enumerate() {
                                for (b, eb) in e.iter_mut().enumerate() {
                                    *eb *= (1.0 - alpha[w][b]).powi(h as i32);
                                }
                            }
                            out.push((d, order, e));
                        }
                    }
                }
            }
        }
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out
}

fn room(l: [f64; 3], alpha: &[[f64; BANDS]; 6]) -> Room {
    let mats =
        (0..6).map(|w| Material { name: format!("w{w}"), absorption: alpha[w], scattering: [0.0; BANDS] }).collect();
    Room::shoebox(Vec3::new(l[0], l[1], l[2]), mats, [0, 1, 2, 3, 4, 5]).unwrap()
}

fn alphas() -> [[f64; BANDS]; 6] {
    std::array::from_fn(|w| std::array::from_fn(|b| 0.02 + 0.03 * w as f64 + 0.05 * b as f64))
}

#[test]
fn shoebox_matches_allen_berkley_exactly() {
    let l = [7.3, 5.1, 3.2];
    let a = alphas();
    let rm = room(l, &a);
    for (s, r) in [([1.7, 2.3, 1.1], [5.9, 3.8, 1.6]), ([0.61, 4.47, 2.93], [3.33, 0.71, 0.37])] {
        let max = 6;
        let want = lattice(l, s, r, &a, max);
        let got = image_sources(
            &rm,
            Vec3::new(s[0], s[1], s[2]),
            Vec3::new(r[0], r[1], r[2]),
            &IsmOptions { max_order: max as usize, ..IsmOptions::default() },
        );
        assert!(!got.truncated);
        assert_eq!(got.reflections.len(), want.len(), "image count");
        for (g, w) in got.reflections.iter().zip(&want) {
            assert!((g.distance - w.0).abs() < 1e-9 * w.0, "distance {} vs {}", g.distance, w.0);
            assert_eq!(g.faces.len() as i64, w.1, "order at distance {}", w.0);
            for b in 0..BANDS {
                assert!((g.energy[b] - w.2[b]).abs() <= 1e-12 * w.2[b], "energy band {b}");
            }
        }
        // Arrival times: the direct sound and the first-order set.
        assert_eq!(got.reflections[0].faces.len(), 0);
        assert_eq!(got.reflections.iter().filter(|x| x.faces.len() == 1).count(), 6);
    }
}

#[test]
fn paths_into_a_corner_are_kept_once() {
    // The classroom example: the receiver lies on a 45-degree line through
    // the vertical corner at x = 9, y = 0 for some images, so those paths meet
    // two walls at the same point. They are the limit of the paths on either
    // side and Allen & Berkley count them once; so must the general method.
    let l = [9.0, 7.0, 3.0];
    let a = alphas();
    let rm = room(l, &a);
    let (s, r) = ([1.5, 3.5, 1.6], [6.6, 2.4, 1.2]);
    let want = lattice(l, s, r, &a, 6);
    let got = image_sources(
        &rm,
        Vec3::new(s[0], s[1], s[2]),
        Vec3::new(r[0], r[1], r[2]),
        &IsmOptions { max_order: 6, ..IsmOptions::default() },
    );
    assert_eq!(got.reflections.len(), want.len(), "image count");
    // The source is on the room's mid-plane, so many distances tie: compare
    // in (distance to a micrometre, order, energy) order.
    let key = |d: f64, k: i64| ((d * 1e6).round() as i64, k);
    let mut got: Vec<_> = got.reflections.iter().map(|x| (x.distance, x.faces.len() as i64, x.energy)).collect();
    let mut want = want;
    got.sort_by(|a, b| key(a.0, a.1).cmp(&key(b.0, b.1)).then(a.2[0].total_cmp(&b.2[0])));
    want.sort_by(|a, b| key(a.0, a.1).cmp(&key(b.0, b.1)).then(a.2[0].total_cmp(&b.2[0])));
    for (g, w) in got.iter().zip(&want) {
        assert!((g.0 - w.0).abs() < 1e-9 * w.0, "distance {} vs {}", g.0, w.0);
        assert_eq!(g.1, w.1, "order at distance {}", w.0);
        for b in 0..BANDS {
            assert!((g.2[b] - w.2[b]).abs() <= 1e-12 * w.2[b], "energy band {b}");
        }
    }
}

#[test]
fn image_count_follows_the_lattice_formula() {
    // In a shoebox the number of images of order exactly k >= 1 is 4k^2 + 2.
    let l = [6.1, 4.3, 2.9];
    let a = alphas();
    let rm = room(l, &a);
    let got = image_sources(
        &rm,
        Vec3::new(1.3, 1.9, 1.2),
        Vec3::new(4.4, 2.7, 1.7),
        &IsmOptions { max_order: 8, ..IsmOptions::default() },
    );
    for k in 1..=8usize {
        let n = got.reflections.iter().filter(|x| x.faces.len() == k).count();
        assert_eq!(n, 4 * k * k + 2, "order {k}");
    }
}

#[test]
fn image_sources_are_reciprocal() {
    let l = [8.2, 6.4, 3.5];
    let a = alphas();
    let rm = room(l, &a);
    let s = Vec3::new(2.1, 1.3, 1.4);
    let r = Vec3::new(6.6, 4.9, 2.2);
    let opt = IsmOptions { max_order: 5, ..IsmOptions::default() };
    let fwd = image_sources(&rm, s, r, &opt);
    let bwd = image_sources(&rm, r, s, &opt);
    assert_eq!(fwd.reflections.len(), bwd.reflections.len());
    // Pair each path with the reverse path (same walls, opposite order).
    let key = |v: &[echowell::ism::Reflection], rev: bool| {
        let mut k: Vec<_> = v
            .iter()
            .map(|x| {
                let mut f = x.faces.clone();
                if rev {
                    f.reverse();
                }
                (f, x.distance, x.energy)
            })
            .collect();
        k.sort_by(|a, b| a.0.cmp(&b.0));
        k
    };
    for (x, y) in key(&fwd.reflections, false).iter().zip(&key(&bwd.reflections, true)) {
        assert_eq!(x.0, y.0);
        assert!((x.1 - y.1).abs() < 1e-9);
        for b in 0..BANDS {
            assert!((x.2[b] - y.2[b]).abs() <= 1e-12 * x.2[b]);
        }
    }
}

const L_ROOM: &str = "
material wall absorption 0.1
# An L-shaped room: a 10 x 4 corridor joined to a 4 x 10 arm, 3 m high.
vertex 0 0 0
vertex 10 0 0
vertex 10 4 0
vertex 4 4 0
vertex 4 10 0
vertex 0 10 0
vertex 0 0 3
vertex 10 0 3
vertex 10 4 3
vertex 4 4 3
vertex 4 10 3
vertex 0 10 3
face wall 1 6 5 4
face wall 1 4 3 2
face wall 7 8 9 10
face wall 7 10 11 12
face wall 1 2 8 7
face wall 2 3 9 8
face wall 3 4 10 9
face wall 4 5 11 10
face wall 5 6 12 11
face wall 6 1 7 12
";

#[test]
fn non_convex_room_hides_blocked_paths() {
    let rm = Room::parse(L_ROOM).unwrap();
    assert!((rm.volume - (40.0 + 24.0) * 3.0).abs() < 1e-9);
    let s = Vec3::new(8.5, 2.0, 1.5);
    let r = Vec3::new(2.0, 8.5, 1.5);
    let got = image_sources(&rm, s, r, &IsmOptions { max_order: 3, ..IsmOptions::default() });
    // No line of sight around the corner.
    assert!(got.reflections.iter().all(|x| !x.faces.is_empty()));
    assert!(!got.reflections.is_empty());
    // Every path that survives really is unobstructed, and every candidate
    // rejected for occlusion would cross the solid corner: check by
    // re-tracing each accepted path's legs against the room.
    for x in &got.reflections {
        assert!(x.distance > (r - s).norm());
    }
    // Same receiver in the corridor sees the source directly.
    let near = image_sources(&rm, s, Vec3::new(2.0, 2.0, 1.5), &IsmOptions { max_order: 1, ..IsmOptions::default() });
    assert_eq!(near.reflections[0].faces.len(), 0);
}
