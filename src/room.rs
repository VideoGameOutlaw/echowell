//! Rooms: closed polyhedra with per-surface materials, read from a small
//! text format and checked before any simulation runs.
//!
//! ```text
//! # comments start with '#'
//! material plaster absorption 0.01 0.02 0.02 0.03 0.04 0.05 scattering 0.1
//! air 20 50                      # temperature in C, relative humidity in %
//! source 2 3 1.5
//! receiver 6 4 1.2
//! vertex 0 0 0                   # vertices are numbered from 1
//! face plaster 1 2 3 4           # a convex planar polygon
//! shoebox 10 8 3 walls=plaster floor=wood ceiling=tiles
//! ```
//!
//! A file holds either `shoebox` or `vertex`/`face` lines. Absorption and
//! scattering take one value per octave band (125 Hz to 4 kHz) or a single
//! value for all six.

use crate::BANDS;
use crate::bvh::{Bvh, Tri};
use crate::vec3::Vec3;
use std::collections::BTreeMap;
use std::fmt;

#[derive(Clone, Debug, PartialEq)]
pub struct Material {
    pub name: String,
    pub absorption: [f64; BANDS],
    pub scattering: [f64; BANDS],
}

impl Material {
    pub fn uniform(name: &str, absorption: f64, scattering: f64) -> Material {
        Material { name: name.to_string(), absorption: [absorption; BANDS], scattering: [scattering; BANDS] }
    }
}

/// A convex planar polygon. Vertices run counter-clockwise seen from outside
/// the room; `normal` is the unit normal pointing into the room.
#[derive(Clone, Debug)]
pub struct Face {
    pub poly: Vec<Vec3>,
    pub normal: Vec3,
    /// Plane offset: `normal . x == offset` on the face.
    pub offset: f64,
    pub material: usize,
    pub area: f64,
}

impl Face {
    /// Signed distance from the plane, positive on the room side.
    pub fn height(&self, p: Vec3) -> f64 {
        self.normal.dot(p) - self.offset
    }

    /// Mirror image of `p` in the face's plane.
    pub fn mirror(&self, p: Vec3) -> Vec3 {
        p - self.normal * (2.0 * self.height(p))
    }

    /// Distance from `p` to the closest point of the polygon: to the plane
    /// if `p` projects inside it, otherwise to the nearest edge.
    pub fn distance(&self, p: Vec3) -> f64 {
        let h = self.height(p);
        if self.contains(p - self.normal * h, 0.0) {
            return h.abs();
        }
        let n = self.poly.len();
        (0..n)
            .map(|i| {
                let a = self.poly[i];
                let e = self.poly[(i + 1) % n] - a;
                let t = ((p - a).dot(e) / e.norm2()).clamp(0.0, 1.0);
                (p - (a + e * t)).norm()
            })
            .fold(f64::INFINITY, f64::min)
    }

    /// True if `q` (on the plane) lies inside the polygon, edges included.
    pub fn contains(&self, q: Vec3, tol: f64) -> bool {
        let n = self.poly.len();
        let out = -self.normal;
        (0..n).all(|i| {
            let a = self.poly[i];
            let b = self.poly[(i + 1) % n];
            let e = b - a;
            e.cross(q - a).dot(out) >= -tol * e.norm()
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Air {
    pub celsius: f64,
    pub humidity: f64,
}

impl Default for Air {
    fn default() -> Air {
        Air { celsius: 20.0, humidity: 50.0 }
    }
}

#[derive(Clone, Debug)]
pub struct Room {
    pub materials: Vec<Material>,
    pub faces: Vec<Face>,
    pub bvh: Bvh,
    pub volume: f64,
    pub area: f64,
    pub lo: Vec3,
    pub hi: Vec3,
    pub air: Air,
    pub source: Option<Vec3>,
    pub receiver: Option<Vec3>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct RoomError {
    /// 1-based line number, or 0 for errors about the room as a whole.
    pub line: usize,
    pub msg: String,
}

impl fmt::Display for RoomError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.line > 0 { write!(f, "line {}: {}", self.line, self.msg) } else { write!(f, "room: {}", self.msg) }
    }
}

impl std::error::Error for RoomError {}

fn err<T>(line: usize, msg: impl Into<String>) -> Result<T, RoomError> {
    Err(RoomError { line, msg: msg.into() })
}

fn num(tok: &str, line: usize) -> Result<f64, RoomError> {
    match tok.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => err(line, format!("'{tok}' is not a finite number")),
    }
}

fn bands(vals: &[f64], what: &str, line: usize) -> Result<[f64; BANDS], RoomError> {
    let out = match vals.len() {
        1 => [vals[0]; BANDS],
        BANDS => {
            let mut a = [0.0; BANDS];
            a.copy_from_slice(vals);
            a
        }
        n => return err(line, format!("{what} needs 1 or {BANDS} values (125 Hz to 4 kHz), found {n}")),
    };
    if out.iter().any(|v| !(0.0..=1.0).contains(v)) {
        return err(line, format!("{what} values must lie between 0 and 1"));
    }
    Ok(out)
}

/// A parsed `shoebox` line: lengths, (surface, material) pairs, line.
type Shoebox = (Vec3, Vec<(String, String)>, usize);

/// Raw polygon soup before validation: vertices plus faces as index lists.
pub struct Mesh {
    pub vertices: Vec<Vec3>,
    /// (material index, vertex indices, source line)
    pub faces: Vec<(usize, Vec<usize>, usize)>,
}

/// The six faces of an axis-aligned box `[0,lx] x [0,ly] x [0,lz]`, in the
/// order x=0, x=lx, y=0, y=ly, z=0 (floor), z=lz (ceiling).
pub fn shoebox_mesh(l: Vec3, mats: [usize; 6]) -> Mesh {
    let v = |i: usize| {
        Vec3::new(
            if i & 1 != 0 { l.x } else { 0.0 },
            if i & 2 != 0 { l.y } else { 0.0 },
            if i & 4 != 0 { l.z } else { 0.0 },
        )
    };
    // Counter-clockwise seen from outside.
    let quads = [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]];
    Mesh { vertices: (0..8).map(v).collect(), faces: (0..6).map(|k| (mats[k], quads[k].to_vec(), 0)).collect() }
}

/// A pair of faces that share no vertex but whose polygons intersect, if
/// any. In a closed surface faces meet only along shared edges, so such a
/// pair means the surface passes through itself. Faces that share a vertex
/// are not compared (their contact is expected), nor are coplanar ones.
fn crossing_faces(
    faces: &[(usize, Vec<usize>, usize)],
    polys: &[(Vec<Vec3>, Vec3, f64, usize, usize)],
    size: f64,
) -> Option<(usize, usize)> {
    let tol = 1e-9 * size;
    let bounds: Vec<(Vec3, Vec3)> =
        polys.iter().map(|(p, ..)| p.iter().fold((p[0], p[0]), |(lo, hi), &q| (lo.min(q), hi.max(q)))).collect();
    // True if an edge of polygon `a` passes through the inside of polygon `b`.
    let pierces = |a: usize, b: usize| {
        // `Face::contains` expects the normal opposite to the polygon's
        // Newell normal.
        let (pb, nb, ..) = &polys[b];
        let face = Face { poly: pb.clone(), normal: -*nb, offset: -nb.dot(pb[0]), material: 0, area: 0.0 };
        let pa = &polys[a].0;
        (0..pa.len()).any(|i| {
            let (u, v) = (pa[i], pa[(i + 1) % pa.len()]);
            let (hu, hv) = (face.height(u), face.height(v));
            if (hu > tol && hv < -tol) || (hu < -tol && hv > tol) {
                let q = u + (v - u) * (hu / (hu - hv));
                face.contains(q, -tol)
            } else {
                false
            }
        })
    };
    for a in 0..polys.len() {
        for b in a + 1..polys.len() {
            let ((alo, ahi), (blo, bhi)) = (bounds[a], bounds[b]);
            let apart = alo.x > bhi.x + tol
                || blo.x > ahi.x + tol
                || alo.y > bhi.y + tol
                || blo.y > ahi.y + tol
                || alo.z > bhi.z + tol
                || blo.z > ahi.z + tol;
            if apart || faces[a].1.iter().any(|i| faces[b].1.contains(i)) {
                continue;
            }
            if pierces(a, b) || pierces(b, a) {
                return Some((a, b));
            }
        }
    }
    None
}

impl Room {
    /// A shoebox with one material per wall in the order x=0, x=lx, y=0,
    /// y=ly, floor, ceiling.
    pub fn shoebox(l: Vec3, materials: Vec<Material>, walls: [usize; 6]) -> Result<Room, RoomError> {
        if !(l.x > 0.0 && l.y > 0.0 && l.z > 0.0 && l.is_finite()) {
            return err(0, "shoebox dimensions must be positive");
        }
        Room::from_mesh(shoebox_mesh(l, walls), materials, Air::default())
    }

    /// Parses and validates a room file.
    pub fn parse(text: &str) -> Result<Room, RoomError> {
        let mut materials: Vec<Material> = Vec::new();
        let mut names: BTreeMap<String, usize> = BTreeMap::new();
        let mut vertices = Vec::new();
        let mut faces = Vec::new();
        let mut shoebox: Option<Shoebox> = None;
        let mut air = Air::default();
        let mut source = None;
        let mut receiver = None;
        for (i, raw) in text.lines().enumerate() {
            let ln = i + 1;
            let line = raw.split('#').next().unwrap_or("");
            let toks: Vec<&str> = line.split_whitespace().collect();
            let Some(&kw) = toks.first() else { continue };
            match kw {
                "material" => {
                    let Some(&name) = toks.get(1) else { return err(ln, "material needs a name") };
                    let mut abs = None;
                    let mut sca = vec![0.0];
                    let mut k = 2;
                    while k < toks.len() {
                        let key = toks[k];
                        let mut vals = Vec::new();
                        k += 1;
                        while k < toks.len() && toks[k].parse::<f64>().is_ok() {
                            vals.push(num(toks[k], ln)?);
                            k += 1;
                        }
                        match key {
                            "absorption" => abs = Some(vals),
                            "scattering" => sca = vals,
                            other => return err(ln, format!("unknown material property '{other}'")),
                        }
                    }
                    let Some(abs) = abs else { return err(ln, format!("material '{name}' has no absorption")) };
                    if names.contains_key(name) {
                        return err(ln, format!("material '{name}' is defined twice"));
                    }
                    names.insert(name.to_string(), materials.len());
                    materials.push(Material {
                        name: name.to_string(),
                        absorption: bands(&abs, "absorption", ln)?,
                        scattering: bands(&sca, "scattering", ln)?,
                    });
                }
                "vertex" | "source" | "receiver" => {
                    if toks.len() != 4 {
                        return err(ln, format!("{kw} needs three coordinates"));
                    }
                    let p = Vec3::new(num(toks[1], ln)?, num(toks[2], ln)?, num(toks[3], ln)?);
                    match kw {
                        "vertex" => vertices.push(p),
                        "source" => source = Some(p),
                        _ => receiver = Some(p),
                    }
                }
                "air" => {
                    if toks.len() != 3 {
                        return err(ln, "air needs a temperature in C and a relative humidity in %");
                    }
                    air = Air { celsius: num(toks[1], ln)?, humidity: num(toks[2], ln)? };
                    if !(-20.0..=50.0).contains(&air.celsius) || !(1.0..=100.0).contains(&air.humidity) {
                        return err(ln, "air must be between -20 and 50 C and 1 to 100 % humidity");
                    }
                }
                "face" => {
                    let Some(&m) = toks.get(1) else { return err(ln, "face needs a material and vertices") };
                    let Some(&mi) = names.get(m) else {
                        return err(ln, format!("material '{m}' is not defined above this line"));
                    };
                    let mut idx = Vec::new();
                    for t in &toks[2..] {
                        match t.parse::<usize>() {
                            Ok(v) if v >= 1 && v <= vertices.len() => idx.push(v - 1),
                            _ => {
                                return err(
                                    ln,
                                    format!("'{t}' is not a vertex number defined above (1..{})", vertices.len()),
                                );
                            }
                        }
                    }
                    if idx.len() < 3 {
                        return err(ln, "a face needs at least three vertices");
                    }
                    faces.push((mi, idx, ln));
                }
                "shoebox" => {
                    if toks.len() < 5 {
                        return err(ln, "shoebox needs three lengths and a material");
                    }
                    let l = Vec3::new(num(toks[1], ln)?, num(toks[2], ln)?, num(toks[3], ln)?);
                    if !(l.x > 0.0 && l.y > 0.0 && l.z > 0.0) {
                        return err(ln, "shoebox lengths must be positive");
                    }
                    let mut assign = Vec::new();
                    for t in &toks[4..] {
                        match t.split_once('=') {
                            Some((k, v)) => assign.push((k.to_string(), v.to_string())),
                            None => assign.push(("all".to_string(), t.to_string())),
                        }
                    }
                    shoebox = Some((l, assign, ln));
                }
                other => return err(ln, format!("unknown keyword '{other}'")),
            }
        }
        let mesh = match shoebox {
            Some((l, assign, ln)) => {
                if !faces.is_empty() || !vertices.is_empty() {
                    return err(ln, "a file holds either a shoebox or vertex and face lines, not both");
                }
                let mut walls: [Option<usize>; 6] = [None; 6];
                for (k, v) in assign {
                    let Some(&mi) = names.get(&v) else { return err(ln, format!("material '{v}' is not defined")) };
                    let which: &[usize] = match k.as_str() {
                        "all" => &[0, 1, 2, 3, 4, 5],
                        "walls" => &[0, 1, 2, 3],
                        "x0" => &[0],
                        "x1" => &[1],
                        "y0" => &[2],
                        "y1" => &[3],
                        "floor" => &[4],
                        "ceiling" => &[5],
                        _ => {
                            return err(
                                ln,
                                format!("unknown surface '{k}' (use all, walls, x0, x1, y0, y1, floor, ceiling)"),
                            );
                        }
                    };
                    for &w in which {
                        walls[w] = Some(mi);
                    }
                }
                let mut mats = [0; 6];
                for (w, m) in walls.iter().enumerate() {
                    let names = ["x0", "x1", "y0", "y1", "floor", "ceiling"];
                    match m {
                        Some(m) => mats[w] = *m,
                        None => return err(ln, format!("shoebox surface {} has no material", names[w])),
                    }
                }
                shoebox_mesh(l, mats)
            }
            None => Mesh { vertices, faces },
        };
        if mesh.faces.is_empty() {
            return err(0, "no faces: add a shoebox line or vertex and face lines");
        }
        let mut room = Room::from_mesh(mesh, materials, air)?;
        for (p, what) in [(source, "source"), (receiver, "receiver")] {
            if let Some(p) = p {
                room.check_point(p, what)?;
            }
        }
        if let (Some(s), Some(r)) = (source, receiver) {
            room.check_endpoints(s, r)?;
        }
        room.source = source;
        room.receiver = receiver;
        Ok(room)
    }

    /// Validates a mesh and builds the room: faces must be planar, convex and
    /// non-degenerate, and every edge must be shared by exactly two faces
    /// running it in opposite directions (a closed, consistently oriented
    /// surface). A room given inside out is flipped.
    pub fn from_mesh(mesh: Mesh, materials: Vec<Material>, air: Air) -> Result<Room, RoomError> {
        let Mesh { vertices, faces } = mesh;
        let mut lo = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut hi = -lo;
        for (_, idx, _) in &faces {
            for &i in idx {
                lo = lo.min(vertices[i]);
                hi = hi.max(vertices[i]);
            }
        }
        let size = (hi - lo).norm();
        if size.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) || size > 1e5 {
            return err(0, "room size must be between 0 and 100 km");
        }
        // Newell normals (outward for counter-clockwise-from-outside).
        let mut polys = Vec::new();
        for (fi, (m, idx, ln)) in faces.iter().enumerate() {
            let (m, ln) = (*m, *ln);
            let line = if ln > 0 { ln } else { 0 };
            let label = if ln > 0 { "this face".to_string() } else { format!("face {}", fi + 1) };
            if m >= materials.len() {
                return err(line, format!("{label} uses an unknown material"));
            }
            let mut uniq = idx.clone();
            uniq.sort_unstable();
            uniq.dedup();
            if uniq.len() != idx.len() {
                return err(line, format!("{label} repeats a vertex"));
            }
            let p: Vec<Vec3> = idx.iter().map(|&i| vertices[i]).collect();
            let mut nrm = Vec3::default();
            for i in 0..p.len() {
                nrm = nrm + p[i].cross(p[(i + 1) % p.len()]);
            }
            let area = 0.5 * nrm.norm();
            if area <= 1e-9 * size * size {
                return err(line, format!("{label} is degenerate (zero area)"));
            }
            let n = nrm * (0.5 / area);
            let c = p.iter().fold(Vec3::default(), |a, &b| a + b) * (1.0 / p.len() as f64);
            for q in &p {
                if n.dot(*q - c).abs() > 1e-6 * size {
                    return err(line, format!("{label} is not planar"));
                }
            }
            for i in 0..p.len() {
                let a = p[i];
                let b = p[(i + 1) % p.len()];
                let d = p[(i + 2) % p.len()];
                if (b - a).cross(d - b).dot(n) < -1e-9 * size * size {
                    return err(line, format!("{label} is not convex; split it into convex polygons"));
                }
            }
            polys.push((p, n, area, m, line));
        }
        // Edge manifold check.
        let mut edges: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        for (fi, (_, idx, _)) in faces.iter().enumerate() {
            for i in 0..idx.len() {
                let e = (idx[i], idx[(i + 1) % idx.len()]);
                if let Some(&other) = edges.get(&e) {
                    return err(
                        0,
                        format!(
                            "faces {} and {} run edge {}-{} in the same direction: orientation is inconsistent or the edge is shared by more than two faces",
                            other + 1,
                            fi + 1,
                            e.0 + 1,
                            e.1 + 1
                        ),
                    );
                }
                edges.insert(e, fi);
            }
        }
        for (&(a, b), &fi) in &edges {
            if !edges.contains_key(&(b, a)) {
                return err(
                    0,
                    format!(
                        "edge {}-{} of face {} belongs to no other face: the room is not closed",
                        a + 1,
                        b + 1,
                        fi + 1
                    ),
                );
            }
        }
        if faces.len() < 4 {
            return err(0, "a closed room needs at least four faces");
        }
        if let Some((a, b)) = crossing_faces(&faces, &polys, size) {
            return err(
                0,
                format!("faces {} and {} cross each other: the room surface intersects itself", a + 1, b + 1),
            );
        }
        // Signed volume by the divergence theorem.
        let mut vol = 0.0;
        for (p, _, _, _, _) in &polys {
            for k in 1..p.len() - 1 {
                vol += p[0].dot(p[k].cross(p[k + 1])) / 6.0;
            }
        }
        if vol.abs() <= 1e-9 * size * size * size {
            return err(0, "the room has no volume");
        }
        let flip = vol < 0.0;
        let mut out_faces = Vec::new();
        let mut tris = Vec::new();
        let mut area = 0.0;
        for (fi, (mut p, n, a, m, _)) in polys.into_iter().enumerate() {
            let outward = if flip {
                p.reverse();
                -n
            } else {
                n
            };
            let normal = -outward;
            for k in 1..p.len() - 1 {
                if (p[k] - p[0]).cross(p[k + 1] - p[0]).norm() > 1e-12 * size * size {
                    tris.push(Tri::new(p[0], p[k], p[k + 1], fi));
                }
            }
            area += a;
            out_faces.push(Face { offset: normal.dot(p[0]), poly: p, normal, material: m, area: a });
        }
        Ok(Room {
            materials,
            faces: out_faces,
            bvh: Bvh::new(tris),
            volume: vol.abs(),
            area,
            lo,
            hi,
            air,
            source: None,
            receiver: None,
        })
    }

    /// True if `p` is inside the room (ray parity along a skewed direction).
    pub fn contains(&self, p: Vec3) -> bool {
        let d = Vec3::new(0.577_215_664_9, 0.618_033_988_7, 0.533_049_088_2).unit();
        self.bvh.crossings(p, d) % 2 == 1
    }

    /// Distance from `p` to the nearest point of any face polygon.
    pub fn clearance(&self, p: Vec3) -> f64 {
        self.faces.iter().map(|f| f.distance(p)).fold(f64::INFINITY, f64::min)
    }

    /// Checks a source and receiver pair: both usable, and at least 1 cm
    /// apart (the direct sound `1/d^2` is infinite when they coincide).
    pub fn check_endpoints(&self, src: Vec3, rcv: Vec3) -> Result<(), RoomError> {
        self.check_point(src, "source")?;
        self.check_point(rcv, "receiver")?;
        if (rcv - src).norm() < 0.01 {
            return err(0, "the source and receiver must be at least 1 cm apart");
        }
        Ok(())
    }

    /// Checks that a source or receiver position is usable.
    pub fn check_point(&self, p: Vec3, what: &str) -> Result<(), RoomError> {
        if !p.is_finite() || !self.contains(p) {
            return err(0, format!("the {what} at ({}, {}, {}) is not inside the room", p.x, p.y, p.z));
        }
        if self.clearance(p) < 0.01 {
            return err(0, format!("the {what} is closer than 1 cm to a surface"));
        }
        Ok(())
    }

    /// Area-weighted mean absorption per band.
    pub fn mean_absorption(&self) -> [f64; BANDS] {
        let mut a = [0.0; BANDS];
        for f in &self.faces {
            for (b, v) in a.iter_mut().enumerate() {
                *v += f.area * self.materials[f.material].absorption[b];
            }
        }
        a.map(|v| v / self.area)
    }

    pub fn centre(&self) -> Vec3 {
        (self.lo + self.hi) * 0.5
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const BOX: &str = "material m absorption 0.1\nshoebox 4 5 3 m\n";

    #[test]
    fn shoebox_volume_area_and_normals() {
        let r = Room::parse(BOX).unwrap();
        assert!((r.volume - 60.0).abs() < 1e-9);
        assert!((r.area - 2.0 * (20.0 + 12.0 + 15.0)).abs() < 1e-9);
        for f in &r.faces {
            // Inward normals point at the centre.
            assert!(f.height(r.centre()) > 0.0);
        }
        assert!(r.contains(Vec3::new(1.0, 1.0, 1.0)));
        assert!(!r.contains(Vec3::new(5.0, 1.0, 1.0)));
    }

    #[test]
    fn inside_out_mesh_is_flipped() {
        let mut m = shoebox_mesh(Vec3::new(2.0, 3.0, 4.0), [0; 6]);
        for f in &mut m.faces {
            f.1.reverse();
        }
        let r = Room::from_mesh(m, vec![Material::uniform("a", 0.1, 0.0)], Air::default()).unwrap();
        assert!((r.volume - 24.0).abs() < 1e-9);
        assert!(r.faces.iter().all(|f| f.height(Vec3::new(1.0, 1.5, 2.0)) > 0.0));
    }

    fn fails(text: &str, needle: &str) {
        match Room::parse(text) {
            Ok(_) => panic!("accepted: {text}"),
            Err(e) => assert!(e.to_string().contains(needle), "{e} lacks '{needle}'"),
        }
    }

    #[test]
    fn bad_rooms_are_rejected_with_clear_errors() {
        let tet = "material m absorption 0.2\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nvertex 0 0 1\n";
        assert!(Room::parse(&format!("{tet}face m 1 3 2\nface m 1 2 4\nface m 2 3 4\nface m 1 4 3\n")).is_ok());
        fails(&format!("{tet}face m 1 3 2\nface m 1 2 4\nface m 2 3 4\n"), "not closed");
        fails(&format!("{tet}face m 1 2 3\nface m 1 2 4\nface m 2 3 4\nface m 1 4 3\n"), "same direction");
        fails(&format!("{tet}face m 1 3 2\nface m 1 2 4\nface m 2 3 4\nface m 1 4 9\n"), "line 9");
        fails(&format!("{tet}face m 1 1 2\n"), "repeats");
        fails(
            "material m absorption 0.2\nvertex 0 0 0\nvertex 1 0 0\nvertex 2 0 0\nvertex 0 0 1\nface m 1 2 3\n",
            "degenerate",
        );
        fails("material m absorption 1.5\nshoebox 1 1 1 m\n", "between 0 and 1");
        fails("material m absorption 0.1 0.2\nshoebox 1 1 1 m\n", "1 or 6");
        fails("material m absorption 0.1\nshoebox 1 -1 1 m\n", "positive");
        fails("material m absorption 0.1\nshoebox 1 1 1 floor=m\n", "no material");
        fails("shoebox 1 1 1 q\n", "not defined");
        fails("material m absorption nan\nshoebox 1 1 1 m\n", "finite");
        fails("material m absorption 0.1\nshoebox 1 1 1 m\nsource 3 0.5 0.5\n", "not inside");
        fails("material m absorption 0.1\nshoebox 1 1 1 m\nreceiver 0.5 0.5 0.001\n", "1 cm");
        fails("bogus\n", "unknown keyword");
        fails("", "no faces");
        fails(
            "material m absorption 0.1\nvertex 0 0 0\nvertex 1 0 0\nvertex 1 1 0.5\nvertex 0 1 0\nface m 1 2 3 4\n",
            "planar",
        );
    }

    #[test]
    fn clearance_counts_edges_of_a_reentrant_corner() {
        // Next to the inner corner of the L-room (the vertical edge at
        // x = y = 4) the point projects outside both walls that meet there,
        // so only the edge distance shows it is 7 mm from a surface.
        let room = Room::parse(include_str!("../examples/l-room.txt")).unwrap();
        let p = Vec3::new(3.995, 3.995, 1.5);
        assert!(room.contains(p));
        assert!((room.clearance(p) - 0.005 * std::f64::consts::SQRT_2).abs() < 1e-9);
        assert!(room.check_point(p, "source").unwrap_err().msg.contains("1 cm"));
        assert!((room.clearance(Vec3::new(2.0, 8.5, 1.2)) - 1.2).abs() < 1e-12);
    }

    #[test]
    fn self_intersecting_room_is_rejected() {
        // Two closed boxes that overlap: every edge is shared correctly, but
        // the walls of one pass through the other.
        let mut m = shoebox_mesh(Vec3::new(4.0, 4.0, 3.0), [0; 6]);
        let other = shoebox_mesh(Vec3::new(4.0, 4.0, 3.0), [0; 6]);
        m.vertices.extend(other.vertices.iter().map(|&v| v + Vec3::new(2.0, 2.0, 1.0)));
        m.faces.extend(other.faces.into_iter().map(|(mi, idx, ln)| (mi, idx.iter().map(|i| i + 8).collect(), ln)));
        let mat = vec![Material::uniform("m", 0.1, 0.5)];
        let e = Room::from_mesh(m, mat.clone(), Air::default()).unwrap_err();
        assert!(e.msg.contains("intersects itself"), "{e}");
        // Two separate boxes do not cross, and the L-room's faces only touch.
        let mut m = shoebox_mesh(Vec3::new(4.0, 4.0, 3.0), [0; 6]);
        let other = shoebox_mesh(Vec3::new(4.0, 4.0, 3.0), [0; 6]);
        m.vertices.extend(other.vertices.iter().map(|&v| v + Vec3::new(5.0, 0.0, 0.0)));
        m.faces.extend(other.faces.into_iter().map(|(mi, idx, ln)| (mi, idx.iter().map(|i| i + 8).collect(), ln)));
        assert!(Room::from_mesh(m, mat, Air::default()).is_ok());
        assert!(Room::parse(include_str!("../examples/l-room.txt")).is_ok());
        assert!(Room::parse(include_str!("../examples/nave.txt")).is_ok());
    }

    #[test]
    fn coincident_source_and_receiver_are_rejected() {
        fails("material m absorption 0.1\nshoebox 4 4 3 m\nsource 1 2 1.5\nreceiver 1 2 1.5\n", "1 cm apart");
        let r = Room::parse(BOX).unwrap();
        let p = Vec3::new(1.0, 2.0, 1.5);
        assert!(r.check_endpoints(p, p).is_err());
        assert!(r.check_endpoints(p, Vec3::new(1.0, 2.0, 1.52)).is_ok());
    }

    #[test]
    fn non_convex_polygon_is_rejected() {
        let t = "material m absorption 0.1\nvertex 0 0 0\nvertex 2 0 0\nvertex 1 0.3 0\nvertex 2 2 0\nvertex 0 2 0\nface m 1 2 3 4 5\n";
        fails(t, "not convex");
    }
}
