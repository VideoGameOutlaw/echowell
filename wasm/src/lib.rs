//! The browser binding: plain C exports around one simulation.
//!
//! JavaScript writes a room file into the buffer from `input(len)`, calls
//! `simulate`, then reads a JSON summary through `out_ptr`/`out_len` and
//! the 48 kHz impulse response (f32) through `ir_ptr`/`ir_len`.

use echowell::hybrid::{self, SimOptions};
use echowell::room::Room;
use echowell::vec3::Vec3;
use echowell::{BANDS, analysis, fnv1a, wav};
use std::cell::RefCell;
use std::fmt::Write;

thread_local! {
    static INPUT: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
    static OUT: RefCell<String> = const { RefCell::new(String::new()) };
    static IR: RefCell<Vec<f32>> = const { RefCell::new(Vec::new()) };
}

/// Returns a buffer of `len` bytes for the room text.
#[unsafe(no_mangle)]
pub extern "C" fn input(len: usize) -> *mut u8 {
    INPUT.with(|b| {
        let mut b = b.borrow_mut();
        b.clear();
        b.resize(len, 0);
        b.as_mut_ptr()
    })
}

#[unsafe(no_mangle)]
pub extern "C" fn out_ptr() -> *const u8 {
    OUT.with(|o| o.borrow().as_ptr())
}

#[unsafe(no_mangle)]
pub extern "C" fn out_len() -> usize {
    OUT.with(|o| o.borrow().len())
}

#[unsafe(no_mangle)]
pub extern "C" fn ir_ptr() -> *const f32 {
    IR.with(|o| o.borrow().as_ptr())
}

#[unsafe(no_mangle)]
pub extern "C" fn ir_len() -> usize {
    IR.with(|o| o.borrow().len())
}

fn num(s: &mut String, v: f64) {
    if v.is_finite() {
        let _ = write!(s, "{}", (v * 1e4).round() / 1e4);
    } else {
        s.push_str("null");
    }
}

fn point(s: &mut String, p: Vec3) {
    s.push('[');
    num(s, p.x);
    s.push(',');
    num(s, p.y);
    s.push(',');
    num(s, p.z);
    s.push(']');
}

fn escape(s: &str) -> String {
    s.chars().map(|c| if c == '"' || c == '\\' || c.is_control() { ' ' } else { c }).collect()
}

/// Runs the hybrid simulation on the room text in the input buffer.
/// Returns 1 on success, 0 on error (the JSON then holds `error`).
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub extern "C" fn simulate(sx: f64, sy: f64, sz: f64, rx: f64, ry: f64, rz: f64, rays: u32, seed: u32) -> u32 {
    let text = INPUT.with(|b| String::from_utf8_lossy(&b.borrow()).into_owned());
    match run(&text, Vec3::new(sx, sy, sz), Vec3::new(rx, ry, rz), rays, seed) {
        Ok((json, ir)) => {
            OUT.with(|o| *o.borrow_mut() = json);
            IR.with(|o| *o.borrow_mut() = ir);
            1
        }
        Err(e) => {
            OUT.with(|o| *o.borrow_mut() = format!("{{\"error\":\"{}\"}}", escape(&e)));
            IR.with(|o| o.borrow_mut().clear());
            0
        }
    }
}

/// The simulation behind `simulate`: (JSON summary, normalised f32 IR).
pub fn run(text: &str, src: Vec3, rcv: Vec3, rays: u32, seed: u32) -> Result<(String, Vec<f32>), String> {
    let room = Room::parse(text).map_err(|e| e.to_string())?;
    room.check_endpoints(src, rcv).map_err(|e| e.to_string())?;
    let opt = SimOptions {
        rays: rays.clamp(50, 20_000) as usize,
        seed: seed as u64,
        image_budget: 2e4,
        record_paths: 24,
        ..SimOptions::default()
    };
    let sim = hybrid::simulate(&room, src, rcv, &opt);
    let params = sim.parameters();
    let raw = sim.impulse_response(48_000.0, opt.seed);
    let peak = raw.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let k = if peak > 0.0 { 0.9 / peak } else { 1.0 };
    let ir: Vec<f64> = raw.iter().map(|v| v * k).collect();
    let digest = fnv1a(&wav::encode_f32(&ir, 48_000));
    let mut s = String::with_capacity(64 * 1024);
    let _ = write!(
        s,
        "{{\"volume\":{:.2},\"area\":{:.2},\"order\":{},\"maxTime\":{},\"radius\":{:.3},\"reflections\":{},\"lost\":{},\"fnv\":\"{digest:016x}\",\"faces\":[",
        room.volume,
        room.area,
        sim.ism_order,
        sim.max_time,
        sim.receiver_radius,
        sim.ism.reflections.len(),
        sim.rays.iter().map(|b| b.stats.lost_rays).sum::<usize>()
    );
    for (i, f) in room.faces.iter().enumerate() {
        s.push_str(if i > 0 { ",[" } else { "[" });
        for (j, &p) in f.poly.iter().enumerate() {
            if j > 0 {
                s.push(',');
            }
            point(&mut s, p);
        }
        s.push(']');
    }
    s.push_str("],\"images\":[");
    for (i, r) in sim.ism.reflections.iter().filter(|r| !r.faces.is_empty() && r.faces.len() <= 3).take(400).enumerate()
    {
        let _ = write!(s, "{}{{\"o\":{},\"p\":", if i > 0 { "," } else { "" }, r.faces.len());
        point(&mut s, r.image);
        s.push('}');
    }
    s.push_str("],\"paths\":[");
    for (i, p) in sim.rays[0].paths.iter().enumerate() {
        s.push_str(if i > 0 { ",[" } else { "[" });
        for (j, &q) in p.iter().take(9).enumerate() {
            if j > 0 {
                s.push(',');
            }
            point(&mut s, q);
        }
        s.push(']');
    }
    s.push_str("],\"bands\":[");
    let pred = &sim.predictions;
    for (b, p) in params.iter().enumerate().take(BANDS) {
        s.push_str(if b > 0 { ",{\"t30\":" } else { "{\"t30\":" });
        num(&mut s, p.t30.unwrap_or(f64::NAN));
        s.push_str(",\"edt\":");
        num(&mut s, p.edt.unwrap_or(f64::NAN));
        s.push_str(",\"c80\":");
        num(&mut s, p.c80);
        s.push_str(",\"sabine\":");
        num(&mut s, pred.sabine[b]);
        s.push_str(",\"eyring\":");
        num(&mut s, pred.eyring[b]);
        s.push_str(",\"edc\":[");
        // The decay curve from the direct sound, 10 ms steps, down to -80 dB.
        let h = &sim.hist[b];
        let start = h.iter().position(|&e| e > 0.0).unwrap_or(0);
        let edc = analysis::schroeder_db(&h[start..]);
        let step = (0.01 / sim.bin).round().max(1.0) as usize;
        for (j, v) in edc.iter().step_by(step).take_while(|v| **v > -80.0).enumerate() {
            if j > 0 {
                s.push(',');
            }
            num(&mut s, *v);
        }
        s.push_str("]}");
    }
    let t_mid = 0.5 * (params[2].t30.unwrap_or(pred.eyring[2]) + params[3].t30.unwrap_or(pred.eyring[3]));
    let _ = write!(s, "],\"schroeder\":{:.1}}}", analysis::schroeder_frequency(t_mid, room.volume));
    Ok((s, ir.iter().map(|&v| v as f32).collect()))
}

#[cfg(test)]
mod tests {
    /// The page's default view (classroom, 1500 rays, seed 1). The browser
    /// test checks that WebAssembly in Chromium prints this same fingerprint.
    #[test]
    fn default_page_fingerprint() {
        let text = include_str!("../../examples/classroom.txt");
        let (json, _) =
            super::run(text, super::Vec3::new(1.5, 3.5, 1.6), super::Vec3::new(6.6, 2.4, 1.2), 1500, 1).unwrap();
        assert!(json.contains("\"fnv\":\"f18b20d7236624d3\""), "{}", &json[..200]);
    }

    #[test]
    fn json_and_errors() {
        let room = "material m absorption 0.2 scattering 0.5\nshoebox 6 5 3 m\n";
        let (json, ir) =
            super::run(room, super::Vec3::new(1.0, 1.0, 1.5), super::Vec3::new(4.0, 3.0, 1.2), 200, 1).unwrap();
        assert!(json.starts_with("{\"volume\":90.00"));
        assert!(json.contains("\"lost\":0,"));
        assert!(json.ends_with('}'));
        assert!(!ir.is_empty());
        let err =
            super::run(room, super::Vec3::new(9.0, 1.0, 1.5), super::Vec3::new(4.0, 3.0, 1.2), 200, 1).unwrap_err();
        assert!(err.contains("not inside"));
        let p = super::Vec3::new(4.0, 3.0, 1.2);
        assert!(super::run(room, p, p, 200, 1).unwrap_err().contains("1 cm apart"));
    }
}
