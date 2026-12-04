//! Octave-band filters: an RBJ band-pass biquad applied twice forwards and
//! twice backwards (zero phase, 24 dB per octave skirts). Coefficients use the
//! crate's own sine and cosine so filtered output is identical everywhere.

use crate::BANDS;
use crate::detmath::{PI, sin_cos};

#[derive(Clone, Copy, Debug)]
pub struct Biquad {
    b0: f64,
    b2: f64,
    a1: f64,
    a2: f64,
}

/// Synthesis bank Q: each band's zero-phase response `1/(1 + Q^2 x^2)^2`
/// is about -6 dB at the octave edges, so the six bands sum to a nearly
/// flat response (within about +1.6/-1.2 dB from 177 Hz to 2.8 kHz)
/// and an impulse split into bands and summed is still an impulse.
pub const SYNTH_Q: f64 = 1.0;

/// Analysis Q chosen so the cascade (|H|^8 after two sections and two passes) is
/// 3 dB down at the octave edges `f0 / sqrt 2` and `f0 sqrt 2`:
/// `(1 + Q^2/2)^4 = 2`.
pub const OCTAVE_Q: f64 = 0.615_154;

impl Biquad {
    /// RBJ band-pass with 0 dB peak gain at `f0`.
    pub fn bandpass(f0: f64, q: f64, fs: f64) -> Biquad {
        let (s, c) = sin_cos(2.0 * PI * f0 / fs);
        let alpha = s / (2.0 * q);
        let a0 = 1.0 + alpha;
        Biquad { b0: alpha / a0, b2: -alpha / a0, a1: -2.0 * c / a0, a2: (1.0 - alpha) / a0 }
    }

    fn run(&self, x: &mut [f64]) {
        let (mut x1, mut x2, mut y1, mut y2) = (0.0, 0.0, 0.0, 0.0);
        for v in x.iter_mut() {
            let y = self.b0 * *v + self.b2 * x2 - self.a1 * y1 - self.a2 * y2;
            x2 = x1;
            x1 = *v;
            y2 = y1;
            y1 = y;
            *v = y;
        }
    }
}

/// Nominal octave centres used for filtering.
pub const NOMINAL_HZ: [f64; BANDS] = [125.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0];

#[derive(Clone, Debug)]
pub struct OctaveFilter {
    stage: Biquad,
}

impl OctaveFilter {
    /// Analysis filter, 3 dB down at the band edges.
    pub fn new(band: usize, fs: f64) -> OctaveFilter {
        OctaveFilter { stage: Biquad::bandpass(NOMINAL_HZ[band], OCTAVE_Q, fs) }
    }

    /// Synthesis filter, 6 dB down at the band edges (see [`SYNTH_Q`]).
    pub fn synthesis(band: usize, fs: f64) -> OctaveFilter {
        OctaveFilter { stage: Biquad::bandpass(NOMINAL_HZ[band], SYNTH_Q, fs) }
    }

    /// Zero-phase filtering in place: the biquad twice forwards and twice
    /// backwards, a magnitude response of `|H|^4` with no phase shift.
    pub fn apply(&self, x: &mut [f64]) {
        self.stage.run(x);
        self.stage.run(x);
        x.reverse();
        self.stage.run(x);
        self.stage.run(x);
        x.reverse();
    }

    /// Energy gain for white noise, `sum h^2` of the zero-phase response.
    pub fn noise_gain(&self, fs: f64) -> f64 {
        let n = (fs as usize).max(4096);
        let mut x = vec![0.0; n];
        x[n / 2] = 1.0;
        self.apply(&mut x);
        x.iter().map(|v| v * v).sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tone_gain(band: usize, f: f64, fs: f64) -> f64 {
        let n = (fs * 0.5) as usize;
        let mut x: Vec<f64> = (0..n).map(|i| sin_cos(2.0 * PI * f * i as f64 / fs).0).collect();
        OctaveFilter::new(band, fs).apply(&mut x);
        let mid = &x[n / 4..3 * n / 4];
        let p: f64 = mid.iter().map(|v| v * v).sum::<f64>() / mid.len() as f64;
        10.0 * crate::detmath::log10(p / 0.5)
    }

    #[test]
    fn passband_and_edges() {
        let fs = 48_000.0;
        for (b, &f0) in NOMINAL_HZ.iter().enumerate() {
            assert!(tone_gain(b, f0, fs).abs() < 0.1, "centre of band {b}");
            let edge = tone_gain(b, f0 * std::f64::consts::SQRT_2, fs);
            assert!((edge + 3.0).abs() < 0.8, "edge of band {b}: {edge}");
            assert!(tone_gain(b, f0 * 4.0, fs) < -20.0, "two octaves up, band {b}");
        }
    }

    #[test]
    fn synthesis_bank_sums_to_a_flat_response() {
        let fs = 48_000.0;
        for &f in &[180.0, 250.0, 420.0, 700.0, 1000.0, 1600.0, 2800.0] {
            let n = 24_000;
            let tone: Vec<f64> = (0..n).map(|i| sin_cos(2.0 * PI * f * i as f64 / fs).0).collect();
            let mut sum = vec![0.0; n];
            for b in 0..BANDS {
                let mut x = tone.clone();
                OctaveFilter::synthesis(b, fs).apply(&mut x);
                for (s, v) in sum.iter_mut().zip(&x) {
                    *s += v;
                }
            }
            let mid = &sum[n / 4..3 * n / 4];
            let p: f64 = mid.iter().map(|v| v * v).sum::<f64>() / mid.len() as f64;
            let db = 10.0 * crate::detmath::log10(p / 0.5);
            assert!(db > -1.5 && db < 2.0, "{f} Hz: {db} dB");
        }
    }

    #[test]
    fn noise_gain_is_roughly_the_bandwidth() {
        let fs = 48_000.0;
        let g = OctaveFilter::new(3, fs).noise_gain(fs);
        // An ideal octave is 707 Hz wide out of 24 kHz.
        let ideal = 707.0 / 24_000.0;
        assert!(g > 0.6 * ideal && g < 1.4 * ideal, "{g} vs {ideal}");
    }
}
