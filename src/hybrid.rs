//! The hybrid method (Vorländer 1989): exact image sources for the early
//! specular part, ray tracing for everything else, joined per band into an
//! energy histogram and synthesised into a broadband pressure impulse
//! response.
//!
//! Synthesis: in each band the early part is a Dirac per image source with
//! amplitude `sqrt(E)`, and the late part is one shared random-sign
//! (Rademacher) sequence scaled so its energy in each histogram bin equals
//! the ray-traced energy exactly. Each band signal is filtered with its
//! zero-phase synthesis filter and the six are summed; the synthesis bank
//! sums to a nearly flat response, so a direct sound of energy `1/d^2` in
//! every band becomes a band-limited pulse of height about `1/d`.

use crate::BANDS;
use crate::air;
use crate::analysis::{self, Params};
use crate::filters::OctaveFilter;
use crate::ism::{self, Directivity, IsmOptions, IsmResult};
use crate::raytrace::{self, BandTrace, TraceOptions};
use crate::rng::Rng;
use crate::room::Room;
use crate::vec3::Vec3;

#[derive(Clone, Copy, Debug)]
pub struct SimOptions {
    pub rays: usize,
    pub seed: u64,
    /// Image-source order; `None` picks the highest order whose candidate
    /// count fits `image_budget`. Either way it is capped at the highest
    /// order whose candidates all fit the image method's `max_images`.
    pub ism_order: Option<usize>,
    pub image_budget: f64,
    /// Histogram length; `None` uses twice the larger of the Sabine and
    /// Eyring estimates (at most 12 s), which leaves room for the simulated
    /// decay to be slower than predicted: decay times need 20 dB of decay
    /// after their fit range (see [`analysis::decay_time`]).
    pub max_time: Option<f64>,
    pub bin: f64,
    /// `None` picks `0.05 V^(1/3)`, clamped to 0.1..1 m and kept off walls.
    pub receiver_radius: Option<f64>,
    pub directivity: Directivity,
    pub air: bool,
    pub record_paths: usize,
}

impl Default for SimOptions {
    fn default() -> Self {
        SimOptions {
            rays: 4000,
            seed: 1,
            ism_order: None,
            image_budget: 2e5,
            max_time: None,
            bin: 1e-3,
            receiver_radius: None,
            directivity: Directivity::Omni,
            air: true,
            record_paths: 0,
        }
    }
}

/// Classical predictions per band.
#[derive(Clone, Debug)]
pub struct Predictions {
    pub mean_absorption: [f64; BANDS],
    pub air: [f64; BANDS],
    pub sabine: [f64; BANDS],
    pub eyring: [f64; BANDS],
    pub speed_of_sound: f64,
    /// `4V/S`.
    pub mean_free_path: f64,
}

pub fn predictions(room: &Room, with_air: bool) -> Predictions {
    let a = room.mean_absorption();
    let m = if with_air { air::band_coefficients(room.air) } else { [0.0; BANDS] };
    let c = air::speed_of_sound(room.air);
    Predictions {
        mean_absorption: a,
        air: m,
        sabine: std::array::from_fn(|b| analysis::sabine(room.volume, room.area, a[b], m[b], c)),
        eyring: std::array::from_fn(|b| analysis::eyring(room.volume, room.area, a[b], m[b], c)),
        speed_of_sound: c,
        mean_free_path: 4.0 * room.volume / room.area,
    }
}

#[derive(Clone, Debug)]
pub struct Simulation {
    pub ism: IsmResult,
    pub ism_order: usize,
    pub rays: Vec<BandTrace>,
    /// Image sources plus ray tracing, energy per bin, per band.
    pub hist: Vec<Vec<f64>>,
    pub bin: f64,
    pub max_time: f64,
    pub rays_per_band: usize,
    pub receiver_radius: f64,
    pub speed_of_sound: f64,
    pub predictions: Predictions,
}

pub fn simulate(room: &Room, src: Vec3, rcv: Vec3, opt: &SimOptions) -> Simulation {
    let pred = predictions(room, opt.air);
    let longest = (0..BANDS).map(|b| pred.sabine[b].max(pred.eyring[b])).fold(0.0, f64::max);
    let max_time = opt.max_time.unwrap_or((2.0 * longest).clamp(0.5, 12.0));
    // A truncated image search would miss specular paths that the ray tracer
    // also skips, so the order never exceeds what `max_images` can finish.
    let max_images = IsmOptions::default().max_images;
    let complete = ism::order_for_budget(room.faces.len(), max_images as f64, 30);
    let order =
        opt.ism_order.unwrap_or_else(|| ism::order_for_budget(room.faces.len(), opt.image_budget, 12)).min(complete);
    let c = pred.speed_of_sound;
    let auto_r = (0.05 * crate::detmath::cbrt(room.volume)).clamp(0.1, 1.0);
    let radius = opt.receiver_radius.unwrap_or_else(|| auto_r.min(0.9 * room.clearance(rcv)).max(0.02));
    let ism = ism::image_sources(
        room,
        src,
        rcv,
        &IsmOptions {
            max_order: order,
            specular_only: true,
            air: pred.air,
            directivity: opt.directivity,
            ..IsmOptions::default()
        },
    );
    let topt = TraceOptions {
        rays: opt.rays,
        seed: opt.seed,
        max_time,
        bin: opt.bin,
        receiver_radius: radius,
        speed_of_sound: c,
        air: pred.air,
        directivity: opt.directivity,
        diffuse_rain: true,
        skip_specular_order: Some(order),
        record_paths: opt.record_paths,
        log_rays: false,
    };
    let rays = raytrace::trace(room, src, rcv, &topt);
    let hist = (0..BANDS)
        .map(|b| {
            let mut h = rays[b].hist.clone();
            for r in &ism.reflections {
                let i = (r.distance / c / opt.bin).floor() as usize;
                if i < h.len() {
                    h[i] += r.energy[b];
                }
            }
            h
        })
        .collect();
    Simulation {
        ism,
        ism_order: order,
        rays,
        hist,
        bin: opt.bin,
        max_time,
        rays_per_band: opt.rays,
        receiver_radius: radius,
        speed_of_sound: c,
        predictions: pred,
    }
}

impl Simulation {
    /// ISO 3382-1 parameters per band from the energy histograms.
    pub fn parameters(&self) -> Vec<Params> {
        self.hist
            .iter()
            .map(|h| {
                let start = h.iter().position(|&e| e > 0.0).unwrap_or(0);
                analysis::parameters(&h[start..], self.bin)
            })
            .collect()
    }

    /// Broadband pressure impulse response at `fs` Hz (see module docs).
    pub fn impulse_response(&self, fs: f64, seed: u64) -> Vec<f64> {
        let n = (self.max_time * fs).ceil() as usize;
        let per_bin = self.bin * fs;
        // One random-sign sequence shared by all bands (Vorländer's method):
        // where the band envelopes agree, the bands sum back to a flat
        // spectrum, exactly as the image-source Diracs do.
        let mut rng = Rng::stream(seed ^ 0x6563_686f, 0);
        let signs: Vec<f64> = (0..n).map(|_| if rng.next_u64() >> 63 == 0 { 1.0 } else { -1.0 }).collect();
        let mut out = vec![0.0; n];
        for b in 0..BANDS {
            let mut s = vec![0.0; n];
            for r in &self.ism.reflections {
                let i = (r.distance / self.speed_of_sound * fs + 0.5).floor() as usize;
                if i < n {
                    s[i] += r.energy[b].sqrt();
                }
            }
            for (j, &e) in self.rays[b].hist.iter().enumerate() {
                let lo = ((j as f64 * per_bin + 0.5).floor() as usize).min(n);
                let hi = (((j + 1) as f64 * per_bin + 0.5).floor() as usize).min(n);
                if hi <= lo {
                    continue;
                }
                let amp = (e / (hi - lo) as f64).sqrt();
                for (v, sign) in s[lo..hi].iter_mut().zip(&signs[lo..hi]) {
                    *v += amp * sign;
                }
            }
            OctaveFilter::synthesis(b, fs).apply(&mut s);
            for (o, v) in out.iter_mut().zip(&s) {
                *o += v;
            }
        }
        out
    }
}

/// ISO 3382-1 parameters of a recorded or synthesised impulse response, per
/// octave band (after the zero-phase octave filters) and broadband.
pub fn analyse_ir(ir: &[f64], fs: f64) -> (Vec<Params>, Params) {
    let band = |x: &[f64]| {
        let e: Vec<f64> = x.iter().map(|v| v * v).collect();
        let start = analysis::onset(&e);
        analysis::parameters(&e[start..], 1.0 / fs)
    };
    let bands = (0..BANDS)
        .map(|b| {
            let mut x = ir.to_vec();
            OctaveFilter::new(b, fs).apply(&mut x);
            band(&x)
        })
        .collect();
    (bands, band(ir))
}
