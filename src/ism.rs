//! The image-source method (Allen & Berkley 1979; Borish 1984 for arbitrary
//! polyhedra).
//!
//! Images are built by mirroring the source in face planes, depth first, up
//! to a maximum order. An image is only mirrored in a plane it lies in front
//! of. Each candidate is then checked against the receiver by walking the
//! path backwards: the segment towards each image must cross its face's
//! plane inside the polygon, and every leg must be free of other surfaces.
//! In a convex room the occlusion test never fires; in a non-convex room it
//! removes the paths that would pass through a wall.

use crate::BANDS;
use crate::room::Room;
use crate::vec3::Vec3;

/// Source directivity, as a power gain over directions that averages to 1.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Directivity {
    Omni,
    /// `1 + cos(angle to axis)`: a cardioid aimed along the unit vector.
    Cardioid(Vec3),
}

impl Directivity {
    pub fn gain(&self, dir: Vec3) -> f64 {
        match *self {
            Directivity::Omni => 1.0,
            Directivity::Cardioid(axis) => 1.0 + axis.dot(dir),
        }
    }
}

/// One specular path from source to receiver.
#[derive(Clone, Debug, PartialEq)]
pub struct Reflection {
    /// Faces hit, in order from the source.
    pub faces: Vec<usize>,
    pub image: Vec3,
    /// Path length in metres (distance from image to receiver).
    pub distance: f64,
    /// Energy per band, relative to a free-field point source at 1 m:
    /// `D * prod(1 - a)(1 - s) * exp(-m d) / d^2`.
    pub energy: [f64; BANDS],
}

#[derive(Clone, Copy, Debug)]
pub struct IsmOptions {
    pub max_order: usize,
    /// Multiply by `(1 - s)` at each reflection, leaving the scattered part
    /// to the ray tracer (hybrid mode). Off for the pure image method.
    pub specular_only: bool,
    /// Energy attenuation per metre per band (zero to ignore air).
    pub air: [f64; BANDS],
    pub directivity: Directivity,
    /// Give up rather than build more image candidates than this.
    pub max_images: usize,
}

impl Default for IsmOptions {
    fn default() -> Self {
        IsmOptions {
            max_order: 3,
            specular_only: false,
            air: [0.0; BANDS],
            directivity: Directivity::Omni,
            max_images: 2_000_000,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct IsmResult {
    pub reflections: Vec<Reflection>,
    /// Image candidates examined.
    pub candidates: usize,
    /// True if `max_images` stopped the search early.
    pub truncated: bool,
}

/// Number of candidates `sum_k N (N-1)^(k-1)` for `n` faces and order `k`.
pub fn candidate_count(n: usize, order: usize) -> f64 {
    let mut total = 0.0;
    let mut level = n as f64;
    for _ in 0..order {
        total += level;
        level *= (n as f64 - 1.0).max(0.0);
    }
    total
}

/// Highest order whose candidate count stays within `budget`.
pub fn order_for_budget(n: usize, budget: f64, cap: usize) -> usize {
    (1..=cap).take_while(|&k| candidate_count(n, k) <= budget).last().unwrap_or(1)
}

/// Checks the path for the image chain `images[0..]` (images[j] is the image
/// after reflections `faces[0..=j]`) and returns the direction leaving the
/// source if the path is valid.
fn valid_path(room: &Room, src: Vec3, rcv: Vec3, faces: &[usize], images: &[Vec3]) -> Option<Vec3> {
    let mut p = rcv;
    let mut on_face = usize::MAX;
    for j in (0..faces.len()).rev() {
        let f = &room.faces[faces[j]];
        let h0 = f.height(p);
        let h1 = f.height(images[j]);
        if h0 < -1e-9 || h1 >= 0.0 {
            return None;
        }
        let q = if h0 > 1e-9 {
            p + (images[j] - p) * (h0 / (h0 - h1))
        } else {
            // `p` is already on this face's plane, so the path meets the
            // edge it shares with the next face. Where the two faces are
            // perpendicular the mirrors commute: both orders give the same
            // image, the limit of the paths on either side, and it is kept
            // once (lower face index first). At other angles the two limits
            // differ and the path is dropped, as a ray exactly into the edge
            // has no defined reflection.
            // The faces must also meet at an inside (concave) corner, each in
            // front of the other: at an outside corner such as the L-room's,
            // no path reflects from one face to the other.
            let corner = on_face != usize::MAX && {
                let next = &room.faces[on_face];
                let centre = next.poly.iter().fold(Vec3::default(), |a, &b| a + b) * (1.0 / next.poly.len() as f64);
                next.normal.dot(f.normal).abs() <= 1e-9 && f.height(centre) > 0.0
            };
            if !corner || faces[j] > on_face {
                return None;
            }
            p
        };
        if !f.contains(q, 1e-9) {
            return None;
        }
        if blocked(room, p, q, on_face, faces[j]) {
            return None;
        }
        p = q;
        on_face = faces[j];
    }
    if blocked(room, p, src, on_face, usize::MAX) {
        return None;
    }
    Some((p - src).unit())
}

fn blocked(room: &Room, a: Vec3, b: Vec3, skip_a: usize, skip_b: usize) -> bool {
    let d = b - a;
    let len = d.norm();
    if len < 1e-12 {
        return false;
    }
    room.bvh.occluded(a, d * (1.0 / len), len * (1.0 - 1e-9) - 1e-9, skip_a, skip_b)
}

fn energy(room: &Room, faces: &[usize], distance: f64, gain: f64, opt: &IsmOptions) -> [f64; BANDS] {
    std::array::from_fn(|b| {
        let mut e = gain;
        for &f in faces {
            let m = &room.materials[room.faces[f].material];
            e *= 1.0 - m.absorption[b];
            if opt.specular_only {
                e *= 1.0 - m.scattering[b];
            }
        }
        e * crate::detmath::exp(-opt.air[b] * distance) / (distance * distance)
    })
}

/// All valid specular paths up to `opt.max_order`, sorted by distance.
/// The direct path (order 0) is included when it is unobstructed.
pub fn image_sources(room: &Room, src: Vec3, rcv: Vec3, opt: &IsmOptions) -> IsmResult {
    let mut out = IsmResult::default();
    let push = |faces: &[usize], images: &[Vec3], out: &mut IsmResult| {
        let img = images.last().copied().unwrap_or(src);
        if let Some(dir) = valid_path(room, src, rcv, faces, images) {
            let distance = (rcv - img).norm();
            let gain = opt.directivity.gain(dir);
            out.reflections.push(Reflection {
                faces: faces.to_vec(),
                image: img,
                distance,
                energy: energy(room, faces, distance, gain, opt),
            });
        }
    };
    push(&[], &[], &mut out);
    // Depth-first over (face sequence, image chain).
    let mut faces: Vec<usize> = Vec::new();
    let mut images: Vec<Vec3> = Vec::new();
    // Each stack frame: next face index to try at this depth.
    let mut next: Vec<usize> = vec![0];
    while let Some(&k) = next.last() {
        if k >= room.faces.len() || faces.len() >= opt.max_order {
            next.pop();
            faces.pop();
            images.pop();
            if let Some(top) = next.last_mut() {
                *top += 1;
            }
            continue;
        }
        let parent = images.last().copied().unwrap_or(src);
        let face = &room.faces[k];
        if faces.last() == Some(&k) || face.height(parent) <= 1e-12 {
            if let Some(top) = next.last_mut() {
                *top += 1;
            }
            continue;
        }
        if out.candidates >= opt.max_images {
            out.truncated = true;
            break;
        }
        out.candidates += 1;
        faces.push(k);
        images.push(face.mirror(parent));
        push(&faces, &images, &mut out);
        next.push(0);
    }
    out.reflections.sort_by(|a, b| a.distance.total_cmp(&b.distance).then_with(|| a.faces.cmp(&b.faces)));
    out
}
