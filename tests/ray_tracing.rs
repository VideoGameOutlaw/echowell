//! Ray tracing against conservation laws and the statistical theory of
//! diffuse rooms.

use echowell::analysis::{self, eyring, kuttruff, sabine};
use echowell::raytrace::{TraceOptions, trace_band};
use echowell::room::{Material, Room};
use echowell::vec3::Vec3;

fn shoebox(alpha: f64, s: f64) -> Room {
    Room::shoebox(Vec3::new(10.0, 8.0, 4.0), vec![Material::uniform("m", alpha, s)], [0; 6]).unwrap()
}

const SRC: Vec3 = Vec3::new(2.3, 3.1, 1.7);
const RCV: Vec3 = Vec3::new(7.4, 5.2, 1.3);

fn t30(room: &Room, rays: usize, seed: u64, max_time: f64, air: f64) -> (f64, f64) {
    let opt = TraceOptions { rays, seed, max_time, receiver_radius: 0.5, air: [air; 6], ..TraceOptions::default() };
    let bt = trace_band(room, SRC, RCV, 0, &opt);
    assert_eq!(bt.stats.lost_rays, 0);
    (analysis::parameters(&bt.hist, opt.bin).t30.expect("T30"), bt.stats.gamma2())
}

#[test]
fn energy_is_conserved_without_absorption() {
    let room = shoebox(0.0, 0.5);
    let opt = TraceOptions { rays: 400, max_time: 0.5, ..TraceOptions::default() };
    let bt = trace_band(&room, SRC, RCV, 2, &opt);
    assert_eq!(bt.stats.lost_rays, 0);
    assert_eq!(bt.stats.absorbed, 0.0);
    assert_eq!(bt.stats.remaining, bt.stats.emitted);
    assert!((bt.stats.emitted - 4.0 * std::f64::consts::PI).abs() < 1e-12);
    // Every ray travelled the full 0.5 s.
    assert!((bt.stats.path_length - 400.0 * 0.5 * 343.0).abs() < 1e-6);
}

#[test]
fn each_reflection_keeps_one_minus_alpha() {
    let room = shoebox(0.3, 0.7);
    let opt = TraceOptions { rays: 300, max_time: 0.4, log_rays: true, ..TraceOptions::default() };
    let bt = trace_band(&room, SRC, RCV, 0, &opt);
    let e0 = 4.0 * std::f64::consts::PI / 300.0;
    for &(n, e) in &bt.ray_log {
        let mut want = e0;
        for _ in 0..n {
            want *= 1.0 - 0.3;
        }
        assert_eq!(e, want, "{n} reflections");
    }
    let s = &bt.stats;
    assert!(((s.absorbed + s.remaining) - s.emitted).abs() < 1e-12 * s.emitted);
}

#[test]
fn mean_free_path_is_four_v_over_s() {
    for room in [shoebox(0.1, 1.0), Room::parse(include_str!("../examples/nave.txt")).unwrap()] {
        let src = room.source.unwrap_or(SRC);
        let rcv = room.receiver.unwrap_or(RCV);
        let mut m = Material::uniform("diffuse", 0.1, 1.0);
        let mut r = room.clone();
        for mat in &mut r.materials {
            m.name = mat.name.clone();
            *mat = m.clone();
        }
        let opt = TraceOptions { rays: 1000, max_time: 2.0, ..TraceOptions::default() };
        let bt = trace_band(&r, src, rcv, 0, &opt);
        let want = 4.0 * r.volume / r.area;
        let got = bt.stats.mean_free_path();
        assert!((got / want - 1.0).abs() < 0.01, "mean free path {got} vs 4V/S {want}");
    }
}

#[test]
fn diffuse_decay_follows_eyring_with_kuttruffs_correction() {
    let (alpha, c) = (0.2, 343.0);
    let room = shoebox(alpha, 1.0);
    let (v, s) = (room.volume, room.area);
    let (t, g2) = t30(&room, 8000, 1, 1.0, 0.0);
    let te = eyring(v, s, alpha, 0.0, c);
    let tk = kuttruff(v, s, alpha, g2, 0.0, c);
    assert!((t / te - 1.0).abs() < 0.06, "T30 {t} vs Eyring {te}");
    assert!((t / tk - 1.0).abs() < 0.01, "T30 {t} vs Kuttruff {tk} (gamma^2 {g2})");
    assert!(t < sabine(v, s, alpha, 0.0, c));
}

#[test]
fn low_absorption_approaches_sabine() {
    let (alpha, c) = (0.03, 343.0);
    let room = shoebox(alpha, 1.0);
    let ts = sabine(room.volume, room.area, alpha, 0.0, c);
    let (t, _) = t30(&room, 1500, 2, 1.5 * ts, 0.0);
    assert!((t / ts - 1.0).abs() < 0.02, "T30 {t} vs Sabine {ts}");
}

#[test]
fn monte_carlo_noise_shrinks_with_ray_count() {
    let room = shoebox(0.2, 1.0);
    let spread = |rays: usize| {
        let v: Vec<f64> = (0..5).map(|seed| t30(&room, rays, 100 + seed, 0.9, 0.0).0).collect();
        let m = v.iter().sum::<f64>() / v.len() as f64;
        (v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (v.len() - 1) as f64).sqrt()
    };
    let few = spread(250);
    let many = spread(4000);
    // Sixteen times the rays: the spread should fall about fourfold.
    assert!(many < few / 2.0, "spread {few} -> {many}");
}

#[test]
fn air_absorption_shortens_decay_as_predicted() {
    let (alpha, c) = (0.2, 343.0);
    let room = shoebox(alpha, 1.0);
    let m = echowell::air::energy_coefficient(4000.0, room.air);
    let (t0, g2) = t30(&room, 4000, 3, 1.0, 0.0);
    let (t1, _) = t30(&room, 4000, 3, 1.0, m);
    let want = kuttruff(room.volume, room.area, alpha, g2, m, c) / kuttruff(room.volume, room.area, alpha, g2, 0.0, c);
    assert!((t1 / t0 / want - 1.0).abs() < 0.015, "ratio {} vs {want}", t1 / t0);
}

#[test]
fn ray_tracing_is_reciprocal_within_noise() {
    let mut room = Room::parse(include_str!("../examples/l-room.txt")).unwrap();
    room.materials[0] = Material::uniform(&room.materials[0].name.clone(), 0.15, 0.5);
    let a = Vec3::new(8.5, 2.0, 1.5);
    let b = Vec3::new(2.0, 8.5, 1.2);
    // Average four independent runs each way; one run is noisy (about 5 %).
    let (mut ea, mut eb, mut ta, mut tb, mut ca, mut cb) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    for seed in 0..4 {
        let opt = TraceOptions { rays: 12_000, seed, max_time: 0.8, receiver_radius: 0.4, ..TraceOptions::default() };
        let ab = trace_band(&room, a, b, 0, &opt);
        let ba = trace_band(&room, b, a, 0, &opt);
        let pa = analysis::parameters(&ab.hist, opt.bin);
        let pb = analysis::parameters(&ba.hist, opt.bin);
        ea += ab.hist.iter().sum::<f64>();
        eb += ba.hist.iter().sum::<f64>();
        ta += pa.t30.unwrap();
        tb += pb.t30.unwrap();
        ca += pa.c80 / 4.0;
        cb += pb.c80 / 4.0;
    }
    assert!((ea / eb - 1.0).abs() < 0.04, "total energy {ea} vs {eb}");
    assert!((ta / tb - 1.0).abs() < 0.02, "T30 {ta} vs {tb}");
    assert!((ca - cb).abs() < 0.6, "C80 {ca} vs {cb}");
}

#[test]
fn diffuse_rain_agrees_with_the_sphere_near_a_diffuse_wall() {
    // A large receiver 0.55 m above a fully diffuse floor: reflection points
    // below it are within two radii of its centre, where the small-sphere
    // approximation of the rain term overestimates by 7 % or more. The rain
    // must match plain sphere detection, which is unbiased by construction.
    let room = Room::shoebox(Vec3::new(6.0, 5.0, 3.0), vec![Material::uniform("m", 0.3, 1.0)], [0; 6]).unwrap();
    let (src, rcv) = (Vec3::new(1.5, 1.5, 1.8), Vec3::new(3.6, 2.7, 0.55));
    let opt = TraceOptions { rays: 40_000, max_time: 0.25, receiver_radius: 0.5, ..TraceOptions::default() };
    let rain: f64 = trace_band(&room, src, rcv, 0, &opt).hist.iter().sum();
    let plain: f64 = trace_band(&room, src, rcv, 0, &TraceOptions { diffuse_rain: false, ..opt }).hist.iter().sum();
    assert!((rain / plain - 1.0).abs() < 0.02, "rain {rain} vs sphere {plain}");
}

#[test]
fn classroom_excess_over_eyring_comes_from_a_non_diffuse_field() {
    // The classroom (hard walls, absorbing ceiling) decays well above Eyring
    // at 1 kHz. Removing either cause of the non-diffuse field removes the
    // excess: with every surface fully diffuse the decay falls below Eyring,
    // and with the mean absorption spread evenly over all surfaces it lands
    // on Kuttruff's correction, like the diffuse shoebox above.
    let base = Room::parse(include_str!("../examples/classroom.txt")).unwrap();
    let (src, rcv) = (base.source.unwrap(), base.receiver.unwrap());
    let b = 3;
    let measure = |room: &Room, seed: u64| {
        let opt = TraceOptions { rays: 8000, seed, max_time: 2.5, receiver_radius: 0.3, ..TraceOptions::default() };
        let bt = trace_band(room, src, rcv, b, &opt);
        let a = room.mean_absorption()[b];
        let t = analysis::parameters(&bt.hist, opt.bin).t30.expect("T30");
        (
            t,
            eyring(room.volume, room.area, a, 0.0, 343.0),
            kuttruff(room.volume, room.area, a, bt.stats.gamma2(), 0.0, 343.0),
        )
    };
    let with = |f: &dyn Fn(&mut Material)| {
        let mut r = base.clone();
        r.materials.iter_mut().for_each(f);
        r
    };
    let mean = base.mean_absorption()[b];
    let diffuse = with(&|m| m.scattering = [1.0; 6]);
    let uniform = with(&|m| m.absorption = [mean; 6]);
    let both = with(&|m| {
        m.absorption = [mean; 6];
        m.scattering = [1.0; 6];
    });
    let (t1, te, _) = measure(&base, 1);
    let (t2, _, _) = measure(&base, 2);
    let original = 0.5 * (t1 + t2);
    assert!(original > 1.2 * te, "classroom T30 {original} vs Eyring {te}");
    let (t, te, _) = measure(&diffuse, 1);
    assert!(t < te, "all diffuse: T30 {t} vs Eyring {te}");
    assert!(original > 1.25 * t, "classroom {original} vs all diffuse {t}");
    let (t, _, tk) = measure(&uniform, 1);
    assert!((t / tk - 1.0).abs() < 0.04, "uniform absorption: T30 {t} vs Kuttruff {tk}");
    let (t, _, tk) = measure(&both, 1);
    assert!((t / tk - 1.0).abs() < 0.02, "uniform and diffuse: T30 {t} vs Kuttruff {tk}");
}
