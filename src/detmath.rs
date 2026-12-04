//! Elementary functions written with IEEE-754 `+ - * /` and `sqrt` only.
//!
//! The platform `libm` (`exp`, `ln`, `sin`, ...) is not required to be
//! correctly rounded, so its last digits differ between glibc, Apple's libm
//! and the WebAssembly build. Everything that feeds an impulse response goes
//! through these functions instead, which makes a simulated IR a pure
//! function of its inputs on every platform. Accuracy is a few ulp, far below
//! anything acoustically meaningful.

pub const PI: f64 = std::f64::consts::PI;
pub const LN2: f64 = std::f64::consts::LN_2;
pub const LN10: f64 = std::f64::consts::LN_10;
const LN2_HI: f64 = f64::from_bits(0x3fe6_2e42_fee0_0000);
const LN2_LO: f64 = f64::from_bits(0x3dea_39ef_3579_3c76);
// Cody-Waite splits (fdlibm): the high parts have trailing zero bits so
// k * HI is exact.
const INV_LN2: f64 = std::f64::consts::LOG2_E;

/// `2^k` for an integer `k`, built from the exponent bits.
fn pow2i(k: i64) -> f64 {
    if k > 1023 {
        f64::INFINITY
    } else if k >= -1022 {
        f64::from_bits(((k + 1023) as u64) << 52)
    } else if k >= -1074 {
        f64::from_bits(1u64 << (k + 1074))
    } else {
        0.0
    }
}

/// Natural exponential.
pub fn exp(x: f64) -> f64 {
    if x.is_nan() {
        return x;
    }
    if x > 709.8 {
        return f64::INFINITY;
    }
    if x < -745.2 {
        return 0.0;
    }
    let k = (x * INV_LN2 + 0.5).floor();
    let r = (x - k * LN2_HI) - k * LN2_LO;
    // Taylor series of e^r for |r| <= ln2/2 in Horner form:
    // 1 + r(1 + r/2(1 + r/3(...))), 15 terms.
    let mut er = 1.0;
    let mut n = 15.0;
    while n >= 1.0 {
        er = 1.0 + er * r / n;
        n -= 1.0;
    }
    // Split the scaling so subnormal results stay accurate.
    let ki = k as i64;
    if ki < -1000 { er * pow2i(ki + 200) * pow2i(-200) } else { er * pow2i(ki) }
}

/// Natural logarithm. Returns NaN for negative input and -inf for zero.
pub fn ln(x: f64) -> f64 {
    if x.is_nan() || x < 0.0 {
        return f64::NAN;
    }
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    if x.is_infinite() {
        return x;
    }
    let mut bits = x.to_bits();
    let mut e: i64 = ((bits >> 52) & 0x7ff) as i64;
    if e == 0 {
        // Subnormal: normalise first.
        let y = x * pow2i(64);
        bits = y.to_bits();
        e = ((bits >> 52) & 0x7ff) as i64 - 64;
    }
    e -= 1023;
    let mut m = f64::from_bits((bits & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
    if m > std::f64::consts::SQRT_2 {
        m *= 0.5;
        e += 1;
    }
    let s = (m - 1.0) / (m + 1.0);
    let s2 = s * s;
    // atanh series: ln m = 2 (s + s^3/3 + s^5/5 + ...), |s| <= 0.1716.
    let mut sum = 0.0;
    let mut k = 25.0;
    while k >= 3.0 {
        sum = (sum + 1.0 / k) * s2;
        k -= 2.0;
    }
    let lnm = 2.0 * s * (1.0 + sum);
    let ef = e as f64;
    ef * LN2_HI + (ef * LN2_LO + lnm)
}

/// `x^y` for `x > 0`.
pub fn pow(x: f64, y: f64) -> f64 {
    if x == 1.0 || y == 0.0 {
        return 1.0;
    }
    exp(y * ln(x))
}

/// Cube root for `x >= 0`: `exp(ln(x)/3)` polished by two Newton steps.
/// Used instead of `f64::cbrt`, which comes from the platform `libm`.
pub fn cbrt(x: f64) -> f64 {
    if x == 0.0 || !x.is_finite() || x < 0.0 {
        return if x < 0.0 { -cbrt(-x) } else { x };
    }
    let mut y = exp(ln(x) / 3.0);
    for _ in 0..2 {
        y -= (y * y * y - x) / (3.0 * y * y);
    }
    y
}

pub fn log10(x: f64) -> f64 {
    ln(x) / LN10
}

/// `10^x`.
pub fn exp10(x: f64) -> f64 {
    exp(x * LN10)
}

/// Sine and cosine of `x`, reduced to `[-pi/4, pi/4]` by quadrant.
pub fn sin_cos(x: f64) -> (f64, f64) {
    const PIO2_HI: f64 = f64::from_bits(0x3ff9_21fb_5440_0000);
    const PIO2_LO: f64 = f64::from_bits(0x3dd0_b461_1a62_6331);
    let q = (x * (2.0 / PI) + 0.5).floor();
    let r = (x - q * PIO2_HI) - q * PIO2_LO;
    let r2 = r * r;
    // Taylor series to r^15 and r^14 (|r| <= 0.786, error below 1e-16).
    let s = r
        * (1.0
            - r2 / 6.0
                * (1.0
                    - r2 / 20.0
                        * (1.0
                            - r2 / 42.0
                                * (1.0 - r2 / 72.0 * (1.0 - r2 / 110.0 * (1.0 - r2 / 156.0 * (1.0 - r2 / 210.0)))))));
    let c = 1.0
        - r2 / 2.0
            * (1.0
                - r2 / 12.0
                    * (1.0
                        - r2 / 30.0
                            * (1.0
                                - r2 / 56.0
                                    * (1.0
                                        - r2 / 90.0 * (1.0 - r2 / 132.0 * (1.0 - r2 / 182.0 * (1.0 - r2 / 240.0)))))));
    let quad = (q as i64).rem_euclid(4);
    match quad {
        0 => (s, c),
        1 => (c, -s),
        2 => (-s, -c),
        _ => (-c, s),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rel(a: f64, b: f64) -> f64 {
        ((a - b) / b).abs()
    }

    #[test]
    fn exp_matches_std() {
        let mut x = -700.0;
        while x < 700.0 {
            assert!(rel(exp(x), x.exp()) < 4e-15, "exp({x})");
            x += 0.731;
        }
        for &x in &[0.0, 1e-12, -1e-12, 0.5, -0.5, 1.0, LN2] {
            assert!(rel(exp(x), x.exp()) < 4e-15);
        }
    }

    #[test]
    fn ln_matches_std() {
        let mut x = 1e-300;
        while x < 1e300 {
            assert!((ln(x) - x.ln()).abs() <= 4e-15 * x.ln().abs().max(1.0), "ln({x})");
            x *= 1.37;
        }
        assert_eq!(ln(1.0), 0.0);
        assert!(ln(-1.0).is_nan());
        assert!((ln(5e-320) - 5e-320f64.ln()).abs() < 1e-12);
    }

    #[test]
    fn sin_cos_match_std() {
        let mut x = -50.0;
        while x < 50.0 {
            let (s, c) = sin_cos(x);
            assert!((s - x.sin()).abs() < 2e-15, "sin({x})");
            assert!((c - x.cos()).abs() < 2e-15, "cos({x})");
            x += 0.0173;
        }
    }

    #[test]
    fn cbrt_matches_std() {
        let mut x = 1e-30;
        while x < 1e30 {
            assert!(rel(cbrt(x), x.cbrt()) < 4e-16, "cbrt({x})");
            x *= 1.731;
        }
        assert_eq!(cbrt(27.0), 3.0);
        assert_eq!(cbrt(-8.0), -2.0);
        assert_eq!(cbrt(0.0), 0.0);
    }

    #[test]
    fn pow_and_log10() {
        assert!(rel(pow(2.0, 10.0), 1024.0) < 1e-14);
        assert!(rel(pow(293.15 / 293.15, -2.5), 1.0) < 1e-15);
        assert!(rel(log10(1000.0), 3.0) < 1e-15);
        assert!(rel(exp10(-2.5), 10f64.powf(-2.5)) < 1e-14);
    }
}
