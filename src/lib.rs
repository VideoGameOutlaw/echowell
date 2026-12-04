//! Echowell: geometric room acoustics.
//!
//! Rooms are closed polyhedra with frequency-dependent absorption and
//! scattering ([`room`]). Early reflections come from the image-source
//! method ([`ism`]), late reverberation from stochastic ray tracing with
//! diffuse rain ([`raytrace`]); [`hybrid`] joins them into energy
//! histograms and a 48 kHz impulse response, and [`analysis`] measures it
//! after ISO 3382-1. Everything that shapes an impulse response uses only
//! IEEE `+ - * / sqrt` ([`detmath`]), so a seed gives the same bytes on
//! every platform.

pub mod air;
pub mod analysis;
pub mod bvh;
pub mod detmath;
pub mod filters;
pub mod hybrid;
pub mod ism;
pub mod raytrace;
pub mod rng;
pub mod room;
pub mod vec3;
pub mod wav;

/// Octave bands from 125 Hz to 4 kHz.
pub const BANDS: usize = 6;
pub const BAND_LABELS: [&str; BANDS] = ["125", "250", "500", "1k", "2k", "4k"];

/// 64-bit FNV-1a, used to fingerprint impulse responses.
pub fn fnv1a(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    h
}
