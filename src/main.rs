//! Command-line front end: `ir`, `analyse`, `compare` and `check`.

use echowell::analysis::{self, Params};
use echowell::hybrid::{self, SimOptions, Simulation};
use echowell::ism::Directivity;
use echowell::room::Room;
use echowell::vec3::Vec3;
use echowell::{BAND_LABELS, BANDS, fnv1a, wav};
use std::process::ExitCode;

const USAGE: &str = "echowell: geometric room acoustics

usage:
  echowell ir ROOM [--src x,y,z] [--rcv x,y,z] -o OUT.wav [options]
  echowell analyse IR.wav
  echowell compare ROOM [--src x,y,z] [--rcv x,y,z] [options]
  echowell check ROOM

options:
  --rays N         rays per octave band (default 4000)
  --seed N         random seed (default 1)
  --order N        image-source order (default: highest within 200k candidates;
                   at most the highest within 2 million)
  --length SECS    histogram and IR length (default 2 x the longest Sabine/Eyring time, at most 12 s)
  --radius M       receiver sphere radius (default 0.05 V^(1/3), 0.1..1 m)
  --cardioid x,y,z aim a cardioid source along this direction
  --no-air         ignore air absorption

ROOM is a text file (see examples/). Source and receiver default to the
'source' and 'receiver' lines of the room file.";

struct Args {
    pos: Vec<String>,
    src: Option<Vec3>,
    rcv: Option<Vec3>,
    out: Option<String>,
    opt: SimOptions,
}

fn vec3(s: &str, what: &str) -> Result<Vec3, String> {
    let v: Vec<f64> = s
        .split(',')
        .map(|t| t.trim().parse::<f64>())
        .collect::<Result<_, _>>()
        .map_err(|_| format!("{what}: expected x,y,z"))?;
    match v[..] {
        [x, y, z] if x.is_finite() && y.is_finite() && z.is_finite() => Ok(Vec3::new(x, y, z)),
        _ => Err(format!("{what}: expected three finite numbers x,y,z")),
    }
}

fn parse_args(argv: &[String]) -> Result<Args, String> {
    let mut a = Args { pos: Vec::new(), src: None, rcv: None, out: None, opt: SimOptions::default() };
    let mut i = 0;
    while i < argv.len() {
        let flag = argv[i].clone();
        let mut value = || {
            i += 1;
            argv.get(i).cloned().ok_or_else(|| format!("{flag} needs a value"))
        };
        let num = |s: String, lo: f64, hi: f64| -> Result<f64, String> {
            match s.parse::<f64>() {
                Ok(v) if (lo..=hi).contains(&v) => Ok(v),
                _ => Err(format!("{flag}: expected a number from {lo} to {hi}")),
            }
        };
        match flag.as_str() {
            "--src" => a.src = Some(vec3(&value()?, "--src")?),
            "--rcv" => a.rcv = Some(vec3(&value()?, "--rcv")?),
            "-o" | "--out" => a.out = Some(value()?),
            "--rays" => a.opt.rays = num(value()?, 1.0, 1e7)? as usize,
            "--seed" => a.opt.seed = value()?.parse().map_err(|_| "--seed: expected a whole number".to_string())?,
            "--order" => a.opt.ism_order = Some(num(value()?, 0.0, 30.0)? as usize),
            "--length" => a.opt.max_time = Some(num(value()?, 0.05, 30.0)?),
            "--radius" => a.opt.receiver_radius = Some(num(value()?, 0.01, 5.0)?),
            "--cardioid" => {
                let d = vec3(&value()?, "--cardioid")?;
                if d.norm() == 0.0 {
                    return Err("--cardioid: direction must not be zero".into());
                }
                a.opt.directivity = Directivity::Cardioid(d.unit());
            }
            "--no-air" => a.opt.air = false,
            "-h" | "--help" => return Err(String::new()),
            f if f.starts_with('-') && f.len() > 1 && f.parse::<f64>().is_err() => {
                return Err(format!("unknown option {f}"));
            }
            _ => a.pos.push(flag.clone()),
        }
        i += 1;
    }
    Ok(a)
}

fn load_room(path: &str) -> Result<Room, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    Room::parse(&text).map_err(|e| format!("{path}: {e}"))
}

fn endpoints(room: &Room, a: &Args) -> Result<(Vec3, Vec3), String> {
    let s = a.src.or(room.source).ok_or("no source: pass --src x,y,z or add a 'source' line")?;
    let r = a.rcv.or(room.receiver).ok_or("no receiver: pass --rcv x,y,z or add a 'receiver' line")?;
    room.check_endpoints(s, r).map_err(|e| e.to_string())?;
    Ok((s, r))
}

fn opt_s(v: Option<f64>) -> String {
    v.map(|x| format!("{x:6.2}")).unwrap_or_else(|| "     -".into())
}

/// Explains a missing decay time once, below a table.
fn decay_note(params: &[Params], fix: &str) {
    if params.iter().any(|p| p.edt.is_none() || p.t20.is_none() || p.t30.is_none()) {
        println!("'-': the decay curve did not reach the fit range, or ended less than 20 dB of decay after it; {fix}");
    }
}

fn print_params(rows: &[(String, Params)]) {
    println!("band      EDT    T20    T30    C50    C80   D50      Ts");
    for (label, p) in rows {
        println!(
            "{label:<6} {} {} {} {:6.1} {:6.1} {:5.2} {:5.0} ms",
            opt_s(p.edt),
            opt_s(p.t20),
            opt_s(p.t30),
            p.c50,
            p.c80,
            p.d50,
            p.ts * 1000.0
        );
    }
}

fn summary(room: &Room, sim: &Simulation) {
    let lost: usize = sim.rays.iter().map(|b| b.stats.lost_rays).sum();
    println!(
        "room: {:.1} m3, {:.1} m2, {} faces; image sources to order {}: {} valid of {} candidates{}",
        room.volume,
        room.area,
        room.faces.len(),
        sim.ism_order,
        sim.ism.reflections.len(),
        sim.ism.candidates,
        if sim.ism.truncated { " (truncated)" } else { "" },
    );
    println!(
        "rays: {} per band, receiver radius {:.2} m, {lost} lost, {:.2} s histograms",
        sim.rays_per_band, sim.receiver_radius, sim.max_time
    );
    if lost > 0 {
        println!("warning: {lost} rays left the room through a gap in its surface; the results are not reliable");
    }
}

fn cmd_ir(a: &Args) -> Result<(), String> {
    let [room_path] = &a.pos[..] else { return Err("ir needs one ROOM file".into()) };
    let out = a.out.as_deref().ok_or("ir needs -o OUT.wav")?;
    let room = load_room(room_path)?;
    let (s, r) = endpoints(&room, a)?;
    let sim = hybrid::simulate(&room, s, r, &a.opt);
    summary(&room, &sim);
    let mut ir = sim.impulse_response(48_000.0, a.opt.seed);
    let peak = ir.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let gain = if peak > 0.0 { 0.9 / peak } else { 1.0 };
    for v in &mut ir {
        *v *= gain;
    }
    let bytes = wav::encode_f32(&ir, 48_000);
    std::fs::write(out, &bytes).map_err(|e| format!("{out}: {e}"))?;
    println!(
        "wrote {out}: {:.2} s at 48 kHz, 32-bit float, scaled by {:+.1} dB to a 0.9 peak; fnv1a64 {:016x}",
        ir.len() as f64 / 48_000.0,
        20.0 * echowell::detmath::log10(gain),
        fnv1a(&bytes)
    );
    let rows: Vec<_> = sim.parameters().into_iter().enumerate().map(|(b, p)| (BAND_LABELS[b].to_string(), p)).collect();
    println!("parameters from the energy histograms:");
    print_params(&rows);
    decay_note(&rows.iter().map(|r| r.1).collect::<Vec<_>>(), "a longer --length may help");
    Ok(())
}

fn cmd_analyse(a: &Args) -> Result<(), String> {
    let [path] = &a.pos[..] else { return Err("analyse needs one WAV file".into()) };
    let bytes = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
    let (x, rate) = wav::decode(&bytes).map_err(|e| format!("{path}: {e}"))?;
    if x.len() < 64 || x.iter().all(|&v| v == 0.0) {
        return Err(format!("{path}: the file is empty or silent"));
    }
    if rate < 16_000 {
        return Err(format!("{path}: sample rate {rate} Hz is too low for the 4 kHz band"));
    }
    println!("{path}: {:.3} s at {rate} Hz", x.len() as f64 / rate as f64);
    let (bands, broad) = hybrid::analyse_ir(&x, rate as f64);
    let mut rows: Vec<_> = bands.into_iter().enumerate().map(|(b, p)| (BAND_LABELS[b].to_string(), p)).collect();
    rows.push(("broad".to_string(), broad));
    print_params(&rows);
    decay_note(&rows.iter().map(|r| r.1).collect::<Vec<_>>(), "the file may be too short");
    Ok(())
}

fn cmd_compare(a: &Args) -> Result<(), String> {
    let [room_path] = &a.pos[..] else { return Err("compare needs one ROOM file".into()) };
    let room = load_room(room_path)?;
    let (s, r) = endpoints(&room, a)?;
    let sim = hybrid::simulate(&room, s, r, &a.opt);
    summary(&room, &sim);
    let pred = &sim.predictions;
    let params = sim.parameters();
    println!("band   alpha  Sabine  Eyring  Kuttruff  T30 sim  vs Eyring    EDT    C80");
    for b in 0..BANDS {
        let st = &sim.rays[b].stats;
        let tk = analysis::kuttruff(
            room.volume,
            room.area,
            pred.mean_absorption[b],
            st.gamma2(),
            pred.air[b],
            pred.speed_of_sound,
        );
        let t30 = params[b].t30;
        let rel =
            t30.map(|t| format!("{:+6.1}%", 100.0 * (t / pred.eyring[b] - 1.0))).unwrap_or_else(|| "      -".into());
        println!(
            "{:<6} {:5.3} {:7.2} {:7.2} {:9.2}   {}    {} {} {:6.1}",
            BAND_LABELS[b],
            pred.mean_absorption[b],
            pred.sabine[b],
            pred.eyring[b],
            tk,
            opt_s(t30),
            rel,
            opt_s(params[b].edt),
            params[b].c80
        );
    }
    decay_note(&params, "a longer --length may help");
    let st = &sim.rays[3].stats;
    let t_mid = 0.5 * (params[2].t30.unwrap_or(pred.eyring[2]) + params[3].t30.unwrap_or(pred.eyring[3]));
    println!(
        "mean free path {:.2} m simulated vs 4V/S {:.2} m; gamma^2 {:.3}; Schroeder frequency {:.0} Hz (from the mean 500 Hz-1 kHz T30)",
        st.mean_free_path(),
        pred.mean_free_path,
        st.gamma2(),
        analysis::schroeder_frequency(t_mid, room.volume)
    );
    Ok(())
}

fn cmd_check(a: &Args) -> Result<(), String> {
    let [room_path] = &a.pos[..] else { return Err("check needs one ROOM file".into()) };
    let room = load_room(room_path)?;
    let pred = hybrid::predictions(&room, true);
    println!(
        "{room_path}: closed, {} faces, {} triangles, {:.2} m3, {:.2} m2, {} materials",
        room.faces.len(),
        room.bvh.tris.len(),
        room.volume,
        room.area,
        room.materials.len()
    );
    println!("band   alpha  Sabine  Eyring");
    for (b, label) in BAND_LABELS.iter().enumerate() {
        println!("{label:<6} {:5.3} {:7.2} {:7.2}", pred.mean_absorption[b], pred.sabine[b], pred.eyring[b]);
    }
    Ok(())
}

fn main() -> ExitCode {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let Some(cmd) = argv.first().cloned() else {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    };
    if matches!(cmd.as_str(), "help" | "-h" | "--help") {
        println!("{USAGE}");
        return ExitCode::SUCCESS;
    }
    let args = match parse_args(&argv[1..]) {
        Ok(a) => a,
        Err(e) if e.is_empty() => {
            println!("{USAGE}");
            return ExitCode::SUCCESS;
        }
        Err(e) => {
            eprintln!("error: {e}");
            return ExitCode::from(2);
        }
    };
    let result = match cmd.as_str() {
        "ir" => cmd_ir(&args),
        "analyse" | "analyze" => cmd_analyse(&args),
        "compare" => cmd_compare(&args),
        "check" => cmd_check(&args),
        other => Err(format!("unknown command '{other}'\n\n{USAGE}")),
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}
