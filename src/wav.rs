//! WAV reading and writing (RIFF/WAVE): writes mono 32-bit float, reads
//! 16/24/32-bit PCM and 32/64-bit float, any channel count (first channel).

use std::fmt;

#[derive(Debug, Clone, PartialEq)]
pub struct WavError(pub String);

impl fmt::Display for WavError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "wav: {}", self.0)
    }
}

impl std::error::Error for WavError {}

/// Encodes mono samples as 32-bit IEEE float WAV bytes.
pub fn encode_f32(samples: &[f64], rate: u32) -> Vec<u8> {
    let data_len = samples.len() as u32 * 4;
    let mut v = Vec::with_capacity(44 + data_len as usize + 26);
    v.extend_from_slice(b"RIFF");
    v.extend_from_slice(&(4 + 26 + 12 + 8 + data_len).to_le_bytes());
    v.extend_from_slice(b"WAVE");
    v.extend_from_slice(b"fmt ");
    v.extend_from_slice(&18u32.to_le_bytes());
    v.extend_from_slice(&3u16.to_le_bytes()); // IEEE float
    v.extend_from_slice(&1u16.to_le_bytes());
    v.extend_from_slice(&rate.to_le_bytes());
    v.extend_from_slice(&(rate * 4).to_le_bytes());
    v.extend_from_slice(&4u16.to_le_bytes());
    v.extend_from_slice(&32u16.to_le_bytes());
    v.extend_from_slice(&0u16.to_le_bytes());
    v.extend_from_slice(b"fact");
    v.extend_from_slice(&4u32.to_le_bytes());
    v.extend_from_slice(&(samples.len() as u32).to_le_bytes());
    v.extend_from_slice(b"data");
    v.extend_from_slice(&data_len.to_le_bytes());
    for &s in samples {
        v.extend_from_slice(&(s as f32).to_le_bytes());
    }
    v
}

/// Decodes the first channel of a WAV file. Returns (samples, sample rate).
pub fn decode(bytes: &[u8]) -> Result<(Vec<f64>, u32), WavError> {
    let bad = |m: &str| Err(WavError(m.to_string()));
    if bytes.len() < 12 || &bytes[0..4] != b"RIFF" || &bytes[8..12] != b"WAVE" {
        return bad("not a RIFF/WAVE file");
    }
    let u16_at = |i: usize| u16::from_le_bytes([bytes[i], bytes[i + 1]]);
    let u32_at = |i: usize| u32::from_le_bytes([bytes[i], bytes[i + 1], bytes[i + 2], bytes[i + 3]]);
    let mut pos = 12;
    let mut fmt: Option<(u16, u16, u32, u16)> = None;
    while pos + 8 <= bytes.len() {
        let id = &bytes[pos..pos + 4];
        let len = u32_at(pos + 4) as usize;
        let body = pos + 8;
        let end = body.checked_add(len).filter(|&e| e <= bytes.len());
        match id {
            b"fmt " => {
                if len < 16 || end.is_none() {
                    return bad("fmt chunk is truncated");
                }
                let mut tag = u16_at(body);
                if tag == 0xfffe && len >= 40 {
                    tag = u16_at(body + 24); // WAVE_FORMAT_EXTENSIBLE sub-format
                }
                fmt = Some((tag, u16_at(body + 2), u32_at(body + 4), u16_at(body + 14)));
            }
            b"data" => {
                let Some((tag, channels, rate, bits)) = fmt else { return bad("data before fmt chunk") };
                if channels == 0 || rate == 0 {
                    return bad("zero channels or sample rate");
                }
                let end = end.unwrap_or(bytes.len());
                let data = &bytes[body..end];
                let width = bits as usize / 8;
                let frame = width * channels as usize;
                if frame == 0 {
                    return bad("zero-width samples");
                }
                let mut out = Vec::with_capacity(data.len() / frame);
                for f in data.chunks_exact(frame) {
                    let s = &f[..width];
                    let v = match (tag, bits) {
                        (1, 16) => i16::from_le_bytes([s[0], s[1]]) as f64 / 32768.0,
                        (1, 24) => (i32::from_le_bytes([0, s[0], s[1], s[2]]) >> 8) as f64 / 8_388_608.0,
                        (1, 32) => i32::from_le_bytes([s[0], s[1], s[2], s[3]]) as f64 / 2_147_483_648.0,
                        (3, 32) => f32::from_le_bytes([s[0], s[1], s[2], s[3]]) as f64,
                        (3, 64) => f64::from_le_bytes([s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7]]),
                        _ => return Err(WavError(format!("unsupported format {tag} with {bits} bits"))),
                    };
                    if !v.is_finite() {
                        return bad("non-finite sample");
                    }
                    out.push(v);
                }
                return Ok((out, rate));
            }
            _ => {}
        }
        pos = body.saturating_add(len).saturating_add(len & 1);
    }
    bad("no data chunk")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn float_round_trip() {
        let x = [0.0, 0.5, -0.25, 1.5, -1e-6];
        let (y, rate) = decode(&encode_f32(&x, 48_000)).unwrap();
        assert_eq!(rate, 48_000);
        assert_eq!(y, x.iter().map(|&v| v as f32 as f64).collect::<Vec<_>>());
    }

    #[test]
    fn pcm16_stereo_first_channel() {
        let mut b = Vec::new();
        b.extend_from_slice(b"RIFF\0\0\0\0WAVEfmt ");
        b.extend_from_slice(&16u32.to_le_bytes());
        for v in [1u16, 2] {
            b.extend_from_slice(&v.to_le_bytes());
        }
        b.extend_from_slice(&44_100u32.to_le_bytes());
        b.extend_from_slice(&(44_100u32 * 4).to_le_bytes());
        b.extend_from_slice(&4u16.to_le_bytes());
        b.extend_from_slice(&16u16.to_le_bytes());
        b.extend_from_slice(b"data");
        b.extend_from_slice(&8u32.to_le_bytes());
        for v in [16384i16, -1, -32768, 7] {
            b.extend_from_slice(&v.to_le_bytes());
        }
        let (y, r) = decode(&b).unwrap();
        assert_eq!(r, 44_100);
        assert_eq!(y, vec![0.5, -1.0]);
    }

    #[test]
    fn garbage_is_an_error_not_a_panic() {
        let good = encode_f32(&[0.1; 16], 8000);
        for cut in 0..good.len() {
            let _ = decode(&good[..cut]);
        }
        let mut bad = good.clone();
        bad[16] = 0xff; // huge fmt length
        assert!(decode(&bad).is_err());
        assert!(decode(b"hello").is_err());
    }
}
