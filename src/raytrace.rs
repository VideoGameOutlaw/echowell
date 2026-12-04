//! Stochastic ray tracing with diffuse rain, one octave band at a time.
//!
//! Each ray starts with energy `4 pi D(dir) / N` so that, like the image
//! method, a free-field source gives an energy of `1/d^2` at distance `d`.
//! At a wall the ray keeps `(1 - a)` of its energy; with probability `s`
//! it leaves in a Lambert (cosine) direction, otherwise specularly.
//!
//! The receiver is a sphere of radius `r`. A ray segment that crosses it
//! adds `E * chord / V_sphere` (an unbiased estimate of the time-integrated
//! intensity). With diffuse rain (Schröder 2011, after Heinz 1993) the
//! segment after a diffuse reflection is not tested against the sphere;
//! instead the reflection point sends the expected value straight to the
//! receiver, `E * cos(theta) / (pi d^2)` for a receiver at distance `d`, if
//! it is visible. This has the same mean and far less noise. It is exact for
//! any sphere that does not cut the wall: the expected track length is
//! `integral over the ball of cos(psi) / rho^2 dV` (Lambert density
//! `cos/pi` times the chord), and by Newton's shell theorem that integral is
//! `V_sphere / d^2`. The small-sphere form `cos/pi * Omega / (pi r^2)`
//! overestimates by about `(r/d)^2 / 4`: 7 % for a reflection point 2 radii
//! from the receiver centre.
//!
//! In hybrid mode, paths that are still purely specular and have at most
//! `skip_specular_order` reflections are not counted: the image method
//! already supplies them exactly.

use crate::BANDS;
use crate::detmath::{PI, exp};
use crate::ism::Directivity;
use crate::rng::Rng;
use crate::room::Room;
use crate::vec3::Vec3;

#[derive(Clone, Copy, Debug)]
pub struct TraceOptions {
    pub rays: usize,
    pub seed: u64,
    /// Length of the energy histogram, seconds.
    pub max_time: f64,
    /// Histogram bin width, seconds.
    pub bin: f64,
    pub receiver_radius: f64,
    pub speed_of_sound: f64,
    /// Energy attenuation of air per metre per band.
    pub air: [f64; BANDS],
    pub directivity: Directivity,
    pub diffuse_rain: bool,
    /// Hybrid mode: skip purely specular paths up to this order.
    pub skip_specular_order: Option<usize>,
    /// Record the paths of this many rays (band 0 only) for display.
    pub record_paths: usize,
    /// Keep (reflections, final energy) for every ray (tests).
    pub log_rays: bool,
}

impl Default for TraceOptions {
    fn default() -> Self {
        TraceOptions {
            rays: 4000,
            seed: 1,
            max_time: 2.0,
            bin: 1e-3,
            receiver_radius: 0.3,
            speed_of_sound: 343.0,
            air: [0.0; BANDS],
            directivity: Directivity::Omni,
            diffuse_rain: true,
            skip_specular_order: None,
            record_paths: 0,
            log_rays: false,
        }
    }
}

/// Energy bookkeeping for one band. `emitted = absorbed + remaining + lost`
/// up to rounding: walls are the only sink while a ray is traced.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct EnergyStats {
    pub emitted: f64,
    pub absorbed: f64,
    /// Energy still carried by rays when they stopped (time limit or
    /// 120 dB below their start).
    pub remaining: f64,
    /// Energy of rays that escaped through a gap (should be zero).
    pub lost: f64,
    pub lost_rays: usize,
    pub reflections: u64,
    pub path_length: f64,
    /// Sum and sum of squares of the free paths between two reflections
    /// (complete segments only): the mean free path and its relative
    /// variance `gamma^2` used in Kuttruff's correction to Eyring.
    pub free_paths: u64,
    pub free_path_sum: f64,
    pub free_path_sq: f64,
}

impl EnergyStats {
    pub fn mean_free_path(&self) -> f64 {
        self.free_path_sum / self.free_paths as f64
    }

    pub fn gamma2(&self) -> f64 {
        let n = self.free_paths as f64;
        let m = self.free_path_sum / n;
        (self.free_path_sq / n - m * m) / (m * m)
    }
}

#[derive(Clone, Debug, Default)]
pub struct BandTrace {
    /// Energy per histogram bin (air absorption applied).
    pub hist: Vec<f64>,
    pub stats: EnergyStats,
    pub ray_log: Vec<(u32, f64)>,
    pub paths: Vec<Vec<Vec3>>,
}

/// Length of the part of the segment `o + t d`, `0 <= t <= tmax`, inside
/// the sphere, and the parameter at its middle.
fn chord(o: Vec3, d: Vec3, tmax: f64, c: Vec3, r: f64) -> Option<(f64, f64)> {
    let m = o - c;
    let b = m.dot(d);
    let disc = b * b - (m.norm2() - r * r);
    if disc <= 0.0 {
        return None;
    }
    let sq = disc.sqrt();
    let t0 = (-b - sq).max(0.0);
    let t1 = (-b + sq).min(tmax);
    if t1 <= t0 { None } else { Some((t1 - t0, 0.5 * (t0 + t1))) }
}

fn deposit(hist: &mut [f64], bin: f64, t: f64, e: f64) {
    let i = (t / bin).floor();
    if i >= 0.0 && (i as usize) < hist.len() {
        hist[i as usize] += e;
    }
}

/// Traces `opt.rays` rays in band `band` from `src`, recording at `rcv`.
pub fn trace_band(room: &Room, src: Vec3, rcv: Vec3, band: usize, opt: &TraceOptions) -> BandTrace {
    let nbins = (opt.max_time / opt.bin).ceil() as usize;
    let mut out = BandTrace { hist: vec![0.0; nbins], ..Default::default() };
    let c = opt.speed_of_sound;
    let r = opt.receiver_radius;
    let v_rec = 4.0 / 3.0 * PI * r * r * r;
    let max_len = opt.max_time * c;
    let e0 = 4.0 * PI / opt.rays as f64;
    let floor = e0 * 1e-12;
    for ray in 0..opt.rays {
        let mut rng = Rng::stream(opt.seed, ((band as u64) << 40) | ray as u64);
        let mut dir = rng.sphere();
        let mut e = e0 * opt.directivity.gain(dir);
        out.stats.emitted += e;
        let mut pos = src;
        let mut length = 0.0;
        let mut specular: Option<usize> = Some(0);
        let mut after_diffuse = false;
        let mut skip_face = usize::MAX;
        let mut refl = 0u32;
        let record = band == 0 && ray < opt.record_paths;
        let mut path = if record { vec![src] } else { Vec::new() };
        loop {
            let hit = room.bvh.closest(pos, dir, f64::INFINITY, skip_face);
            let Some(hit) = hit.filter(|h| dir.dot(room.faces[h.face].normal) < 0.0) else {
                out.stats.lost += e;
                out.stats.lost_rays += 1;
                break;
            };
            let rained = opt.diffuse_rain && after_diffuse;
            let skipped = matches!((specular, opt.skip_specular_order), (Some(k), Some(skip)) if k <= skip);
            let counted = !rained && !skipped;
            if counted && let Some((len, mid)) = chord(pos, dir, hit.t, rcv, r) {
                deposit(&mut out.hist, opt.bin, (length + mid) / c, e * len / v_rec);
            }
            let seg = hit.t.min(max_len - length);
            length += seg;
            out.stats.path_length += seg;
            pos = pos + dir * hit.t;
            if record && path.len() < 40 {
                path.push(pos);
            }
            if length >= max_len {
                out.stats.remaining += e;
                break;
            }
            if refl > 0 {
                out.stats.free_paths += 1;
                out.stats.free_path_sum += hit.t;
                out.stats.free_path_sq += hit.t * hit.t;
            }
            let face = &room.faces[hit.face];
            let mat = &room.materials[face.material];
            let a = mat.absorption[band];
            out.stats.absorbed += e * a;
            e *= 1.0 - a;
            refl += 1;
            out.stats.reflections += 1;
            if e <= floor {
                out.stats.remaining += e;
                break;
            }
            let n = face.normal;
            let u = rng.uniform();
            if u < mat.scattering[band] {
                if opt.diffuse_rain {
                    let to = rcv - pos;
                    let d = to.norm().max(r * 1.000_001);
                    let cos = n.dot(to) / to.norm();
                    if cos > 0.0 && !room.bvh.occluded(pos, to * (1.0 / to.norm()), to.norm() - r, hit.face, usize::MAX)
                    {
                        deposit(&mut out.hist, opt.bin, (length + d) / c, e * cos / (PI * d * d));
                    }
                }
                dir = rng.lambert(n);
                specular = None;
                after_diffuse = true;
            } else {
                dir = dir - n * (2.0 * dir.dot(n));
                specular = specular.map(|k| k + 1);
                after_diffuse = false;
            }
            skip_face = hit.face;
        }
        if opt.log_rays {
            out.ray_log.push((refl, e));
        }
        if record {
            out.paths.push(path);
        }
    }
    // Air absorption depends only on the path length, which is c t.
    for (i, h) in out.hist.iter_mut().enumerate() {
        *h *= exp(-opt.air[band] * c * (i as f64 + 0.5) * opt.bin);
    }
    out
}

/// All six bands.
pub fn trace(room: &Room, src: Vec3, rcv: Vec3, opt: &TraceOptions) -> Vec<BandTrace> {
    (0..BANDS).map(|b| trace_band(room, src, rcv, b, opt)).collect()
}
