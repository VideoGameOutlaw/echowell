//! Room-acoustic parameters after ISO 3382-1: the energy decay curve by
//! Schroeder backward integration, reverberation times by least-squares
//! regression, clarity, definition and centre time, plus the classical
//! Sabine and Eyring predictions.

use crate::detmath::{LN10, ln, log10};

/// Schroeder backward integration (Schroeder 1965): `EDC(t) = sum over
/// tau >= t of e(tau)`, in dB relative to the total energy.
pub fn schroeder_db(energy: &[f64]) -> Vec<f64> {
    let mut acc = 0.0;
    let mut out = vec![0.0; energy.len()];
    for i in (0..energy.len()).rev() {
        acc += energy[i];
        out[i] = acc;
    }
    let total = out.first().copied().unwrap_or(0.0);
    out.iter().map(|&v| if total > 0.0 && v > 0.0 { 10.0 * log10(v / total) } else { f64::NEG_INFINITY }).collect()
}

/// Least-squares slope of the decay curve between `hi` and `lo` dB
/// (e.g. -5 and -35), extrapolated to 60 dB. `None` if the curve never
/// reaches `lo`, the fit has no downward slope, or the record ends less than
/// a third of the fitted decay time (20 dB of decay) after the fit range:
/// the backward integral of a truncated decay bends down towards its end,
/// so such a fit would be too short.
pub fn decay_time(edc_db: &[f64], dt: f64, hi: f64, lo: f64) -> Option<f64> {
    let start = edc_db.iter().position(|&v| v <= hi)?;
    let end = edc_db.iter().rposition(|&v| v >= lo)?;
    if end <= start || edc_db.get(end + 1).is_none_or(|&v| v > lo) {
        return None;
    }
    let n = (end - start + 1) as f64;
    let (mut sx, mut sy, mut sxx, mut sxy) = (0.0, 0.0, 0.0, 0.0);
    for (i, &y) in edc_db.iter().enumerate().take(end + 1).skip(start) {
        let x = i as f64 * dt;
        sx += x;
        sy += y;
        sxx += x * x;
        sxy += x * y;
    }
    let den = n * sxx - sx * sx;
    if den <= 0.0 {
        return None;
    }
    let slope = (n * sxy - sx * sy) / den;
    if slope >= 0.0 {
        return None;
    }
    let t = -60.0 / slope;
    let after = (edc_db.len() - 1 - end) as f64 * dt;
    if after < t / 3.0 { None } else { Some(t) }
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Params {
    /// Early decay time (0 to -10 dB), seconds.
    pub edt: Option<f64>,
    /// -5 to -25 dB, seconds.
    pub t20: Option<f64>,
    /// -5 to -35 dB, seconds.
    pub t30: Option<f64>,
    /// Clarity, dB.
    pub c50: f64,
    pub c80: f64,
    /// Definition, 0..1.
    pub d50: f64,
    /// Centre time, seconds.
    pub ts: f64,
}

/// Energy arriving in `[0, t)` where `energy[i]` covers `[i dt, (i+1) dt)`.
fn energy_before(energy: &[f64], dt: f64, t: f64) -> f64 {
    let full = (t / dt).floor() as usize;
    let mut e: f64 = energy.iter().take(full).sum();
    if let Some(&part) = energy.get(full) {
        e += part * (t / dt - full as f64);
    }
    e
}

/// All parameters from an energy sequence (squared pressure per sample, or a
/// histogram of energy per bin) whose first entry is the direct sound.
pub fn parameters(energy: &[f64], dt: f64) -> Params {
    let edc = schroeder_db(energy);
    let total: f64 = energy.iter().sum();
    let ratio = |t: f64| {
        let early = energy_before(energy, dt, t);
        10.0 * log10(early / (total - early))
    };
    let mut tsum = 0.0;
    for (i, &e) in energy.iter().enumerate() {
        tsum += (i as f64 + 0.5) * dt * e;
    }
    Params {
        edt: decay_time(&edc, dt, 0.0, -10.0),
        t20: decay_time(&edc, dt, -5.0, -25.0),
        t30: decay_time(&edc, dt, -5.0, -35.0),
        c50: ratio(0.05),
        c80: ratio(0.08),
        d50: energy_before(energy, dt, 0.05) / total,
        ts: tsum / total,
    }
}

/// The ISO 3382-1 onset: the first sample within 20 dB of the peak.
pub fn onset(energy: &[f64]) -> usize {
    let peak = energy.iter().fold(0.0f64, |a, &b| a.max(b));
    energy.iter().position(|&e| e >= peak * 0.01).unwrap_or(0)
}

/// `24 ln 10 V / c`, the numerator shared by Sabine and Eyring.
fn numerator(volume: f64, c: f64) -> f64 {
    24.0 * LN10 * volume / c
}

/// Sabine: `T = 24 ln10 V / (c (S a + 4 m V))`.
pub fn sabine(volume: f64, area: f64, alpha: f64, m: f64, c: f64) -> f64 {
    numerator(volume, c) / (area * alpha + 4.0 * m * volume)
}

/// Eyring: `T = 24 ln10 V / (c (-S ln(1 - a) + 4 m V))`.
pub fn eyring(volume: f64, area: f64, alpha: f64, m: f64, c: f64) -> f64 {
    numerator(volume, c) / (-area * ln(1.0 - alpha) + 4.0 * m * volume)
}

/// Eyring with Kuttruff's correction for the spread of free path lengths
/// (relative variance `gamma2`): the number of reflections in time `t` has
/// mean `ct/l` and variance `gamma2 ct/l`, so the mean of `(1-a)^n` decays
/// with exponent `ln(1-a) (1 + gamma2/2 ln(1-a))` per mean free path.
pub fn kuttruff(volume: f64, area: f64, alpha: f64, gamma2: f64, m: f64, c: f64) -> f64 {
    let l = ln(1.0 - alpha);
    numerator(volume, c) / (-area * l * (1.0 + 0.5 * gamma2 * l) + 4.0 * m * volume)
}

/// Schroeder frequency `2000 sqrt(T / V)` in Hz: below it, room modes are
/// too sparse for a geometric (statistical) description.
pub fn schroeder_frequency(t60: f64, volume: f64) -> f64 {
    2000.0 * (t60 / volume).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::detmath::exp;

    fn decay(t60: f64, fs: f64, secs: f64) -> Vec<f64> {
        let k = 6.0 * LN10 / t60;
        (0..(fs * secs) as usize).map(|i| exp(-k * i as f64 / fs)).collect()
    }

    #[test]
    fn exponential_decay_gives_its_t60() {
        for &t60 in &[0.35, 1.3, 4.0] {
            let e = decay(t60, 48_000.0, 2.0 * t60);
            let p = parameters(&e, 1.0 / 48_000.0);
            for (name, v) in [("edt", p.edt), ("t20", p.t20), ("t30", p.t30)] {
                let v = v.unwrap_or_else(|| panic!("{name} missing"));
                assert!((v - t60).abs() < 1e-3 * t60, "{name} {v} vs {t60}");
            }
        }
    }

    #[test]
    fn truncated_decay_gives_no_decay_time() {
        // T60 = 1 s recorded for 0.7 s: the -35 dB point is at 0.58 s, and
        // the truncated backward integral would give T30 about 0.8 s.
        let fs = 8000.0;
        let short = parameters(&decay(1.0, fs, 0.7), 1.0 / fs);
        assert_eq!(short.t30, None);
        assert!(short.edt.is_some_and(|t| (t - 1.0).abs() < 0.01));
        // 0.92 s leaves the required 20 dB after the fit range.
        let long = parameters(&decay(1.0, fs, 0.92), 1.0 / fs);
        assert!(long.t30.is_some_and(|t| (t - 1.0).abs() < 0.01), "{:?}", long.t30);
    }

    #[test]
    fn double_slope_separates_edt_from_t30() {
        // A fast early decay (T=0.5 s) for the first 10 dB, then a slow one
        // (T=2 s): EDT follows the first, T30 is dominated by the second.
        let fs = 8000.0;
        let a = decay(0.5, fs, 4.0);
        let b = decay(2.0, fs, 4.0);
        let e: Vec<f64> = a.iter().zip(&b).map(|(x, y)| x + 0.02 * y).collect();
        let p = parameters(&e, 1.0 / fs);
        assert!(p.edt.unwrap() < 0.8);
        assert!(p.t30.unwrap() > 1.5);
    }

    #[test]
    fn clarity_and_centre_time_of_known_decay() {
        // For e(t) = exp(-k t): C80 = 10 log10(e^{0.08k} - 1),
        // D50 = 1 - e^{-0.05k}, Ts = 1/k.
        let t60 = 1.2;
        let fs = 48_000.0;
        let k = 6.0 * LN10 / t60;
        let p = parameters(&decay(t60, fs, 6.0), 1.0 / fs);
        let c80 = 10.0 * log10(exp(0.08 * k) - 1.0);
        let c50 = 10.0 * log10(exp(0.05 * k) - 1.0);
        assert!((p.c80 - c80).abs() < 0.01, "{} {}", p.c80, c80);
        assert!((p.c50 - c50).abs() < 0.01);
        assert!((p.d50 - (1.0 - exp(-0.05 * k))).abs() < 1e-3);
        assert!((p.ts - 1.0 / k).abs() < 1e-3);
    }

    #[test]
    fn edc_starts_at_zero_and_falls() {
        let edc = schroeder_db(&decay(1.0, 1000.0, 2.0));
        assert_eq!(edc[0], 0.0);
        assert!(edc.windows(2).all(|w| w[1] <= w[0]));
        assert!((edc[500] + 30.0).abs() < 0.05);
    }

    #[test]
    fn sabine_and_eyring_formulas() {
        // 10 x 8 x 4 m, alpha 0.2: Sabine 55.26 V / (c S a).
        let (v, s, c) = (320.0, 304.0, 343.0);
        let ts = sabine(v, s, 0.2, 0.0, c);
        assert!((ts - 55.262_042 * 320.0 / (343.0 * 60.8)).abs() < 1e-4);
        let te = eyring(v, s, 0.2, 0.0, c);
        assert!((te - ts * 0.2 / -(0.8f64.ln())).abs() < 1e-9);
        assert!(te < ts);
        // They agree as absorption goes to zero.
        assert!((eyring(v, s, 1e-4, 0.0, c) / sabine(v, s, 1e-4, 0.0, c) - 1.0).abs() < 1e-4);
        assert!((schroeder_frequency(1.0, 400.0) - 100.0).abs() < 1e-12);
    }
}
