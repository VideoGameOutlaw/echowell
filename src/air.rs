//! Atmospheric absorption after ISO 9613-1:1993 and the speed of sound.

use crate::BANDS;
use crate::detmath::{LN10, exp, exp10, pow};
use crate::room::Air;

/// Exact base-10 octave midband frequencies, `1000 * 10^(3k/10)`, which
/// ISO 9613-1 uses for its tables (125.9, 251.2, 501.2, 1000, 1995, 3981 Hz).
pub fn midband(b: usize) -> f64 {
    1000.0 * exp10(0.3 * (b as f64 - 3.0))
}

/// Pure-tone attenuation coefficient in dB per metre (ISO 9613-1, eq. 5)
/// at standard pressure.
pub fn alpha_db_per_m(f: f64, air: Air) -> f64 {
    let t = air.celsius + 273.15;
    let t0 = 293.15;
    let t01 = 273.16;
    // Saturation vapour pressure ratio (ISO 9613-1 Annex B).
    let c = -6.8346 * pow(t01 / t, 1.261) + 4.6151;
    let h = air.humidity * exp10(c);
    let fr_o = 24.0 + 4.04e4 * h * (0.02 + h) / (0.391 + h);
    let tr = t / t0;
    let fr_n = (9.0 + 280.0 * h * exp(-4.170 * (pow(tr, -1.0 / 3.0) - 1.0))) / tr.sqrt();
    let f2 = f * f;
    8.686
        * f2
        * (1.84e-11 * tr.sqrt()
            + pow(tr, -2.5)
                * (0.01275 * exp(-2239.1 / t) / (fr_o + f2 / fr_o) + 0.1068 * exp(-3352.0 / t) / (fr_n + f2 / fr_n)))
}

/// Energy attenuation per metre `m`, so intensity falls as `exp(-m d)`.
/// A level drop of `a` dB is a factor `10^(-a/10) = exp(-a ln10 / 10)`.
pub fn energy_coefficient(f: f64, air: Air) -> f64 {
    alpha_db_per_m(f, air) * LN10 / 10.0
}

/// `m` for each octave band.
pub fn band_coefficients(air: Air) -> [f64; BANDS] {
    std::array::from_fn(|b| energy_coefficient(midband(b), air))
}

/// Speed of sound in m/s, `331.3 sqrt(1 + theta / 273.15)`.
pub fn speed_of_sound(air: Air) -> f64 {
    331.3 * (1.0 + air.celsius / 273.15).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_iso_9613_table_values() {
        // dB/km from the ISO 9613-2 table of ISO 9613-1 values, rounded to 0.1.
        let cases = [
            (20.0, 70.0, [0.3, 1.1, 2.8, 5.0, 9.0, 22.9]),
            (10.0, 70.0, [0.4, 1.0, 1.9, 3.7, 9.7, 32.8]),
            (15.0, 80.0, [0.3, 1.1, 2.4, 4.1, 8.3, 23.7]),
        ];
        for (c, h, table) in cases {
            for (b, &want) in table.iter().enumerate() {
                let got = alpha_db_per_m(midband(b), Air { celsius: c, humidity: h }) * 1000.0;
                assert!((got - want).abs() <= 0.06, "{c} C {h} %: band {b} got {got:.3} want {want}");
            }
        }
    }

    #[test]
    fn energy_coefficient_is_in_nepers_of_intensity() {
        let air = Air::default();
        let f = midband(5);
        // Over 100 m the level must drop by exactly alpha * 100 dB.
        let drop_db = -10.0 * crate::detmath::log10(exp(-energy_coefficient(f, air) * 100.0));
        assert!((drop_db - alpha_db_per_m(f, air) * 100.0).abs() < 1e-9);
        assert!((speed_of_sound(air) - 343.2).abs() < 0.1);
    }
}
