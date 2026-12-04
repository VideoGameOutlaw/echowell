//! The hybrid simulation and impulse-response synthesis end to end.

use echowell::hybrid::{SimOptions, analyse_ir, simulate};
use echowell::ism::Directivity;
use echowell::room::Room;
use echowell::{BANDS, fnv1a, wav};

fn classroom() -> Room {
    Room::parse(include_str!("../examples/classroom.txt")).unwrap()
}

fn small() -> SimOptions {
    SimOptions { rays: 300, ism_order: Some(3), max_time: Some(0.4), ..SimOptions::default() }
}

fn ir_bytes(room: &Room, opt: &SimOptions) -> Vec<u8> {
    let sim = simulate(room, room.source.unwrap(), room.receiver.unwrap(), opt);
    wav::encode_f32(&sim.impulse_response(48_000.0, opt.seed), 48_000)
}

#[test]
fn same_seed_same_bytes() {
    let room = classroom();
    let a = ir_bytes(&room, &small());
    let b = ir_bytes(&room, &small());
    assert_eq!(a, b);
    let c = ir_bytes(&room, &SimOptions { seed: 2, ..small() });
    assert_ne!(a, c);
}

/// The IR is built from IEEE + - * / and sqrt only, so these bytes must be
/// identical on Linux, macOS (x86-64 and arm64) and in WebAssembly. CI runs
/// this test on Linux and macOS.
#[test]
fn impulse_response_bytes_are_pinned() {
    let bytes = ir_bytes(&classroom(), &small());
    assert_eq!(format!("{:016x}", fnv1a(&bytes)), "8c82c62c8c6f8df6");
}

#[test]
fn direct_sound_is_the_inverse_square_law_with_air() {
    let room = classroom();
    let (s, r) = (room.source.unwrap(), room.receiver.unwrap());
    let sim = simulate(&room, s, r, &small());
    let direct = &sim.ism.reflections[0];
    assert!(direct.faces.is_empty());
    let d = (r - s).norm();
    for b in 0..BANDS {
        let want = echowell::detmath::exp(-sim.predictions.air[b] * d) / (d * d);
        assert!((direct.energy[b] - want).abs() < 1e-15);
    }
}

#[test]
fn hybrid_does_not_count_early_reflections_twice() {
    // The ray tracer in hybrid mode skips purely specular paths of order <= 3.
    // With the same seed (the same rays), the energy it skips must equal what
    // the image method adds for those paths.
    use echowell::ism::{IsmOptions, image_sources};
    use echowell::raytrace::{TraceOptions, trace_band};
    let room = classroom();
    let (s, r) = (room.source.unwrap(), room.receiver.unwrap());
    let ism = image_sources(&room, s, r, &IsmOptions { max_order: 3, specular_only: true, ..IsmOptions::default() });
    for b in [0, 3, 5] {
        let opt = TraceOptions { rays: 60_000, max_time: 0.12, receiver_radius: 0.5, ..TraceOptions::default() };
        let all: f64 = trace_band(&room, s, r, b, &opt).hist.iter().sum();
        let rest: f64 =
            trace_band(&room, s, r, b, &TraceOptions { skip_specular_order: Some(3), ..opt }).hist.iter().sum();
        let skipped = all - rest;
        let exact: f64 = ism.reflections.iter().map(|x| x.energy[b]).sum();
        assert!((skipped / exact - 1.0).abs() < 0.05, "band {b}: rays skipped {skipped}, image sources give {exact}");
    }
}

#[test]
fn synthesised_ir_measures_like_its_histograms() {
    let room = Room::parse(include_str!("../examples/hall.txt")).unwrap();
    let sim = simulate(
        &room,
        room.source.unwrap(),
        room.receiver.unwrap(),
        &SimOptions { rays: 3000, ..SimOptions::default() },
    );
    let ir = sim.impulse_response(48_000.0, 1);
    let (bands, _) = analyse_ir(&ir, 48_000.0);
    let hist = sim.parameters();
    // T30 comes from the incoherent late field and must agree. Early
    // parameters differ more: in the pressure IR, close arrivals (the direct
    // sound and the floor reflection) interfere, which energy histograms
    // ignore, so C80 is only checked loosely and above 500 Hz.
    for b in 1..BANDS {
        let (a, h) = (bands[b].t30.unwrap(), hist[b].t30.unwrap());
        assert!((a / h - 1.0).abs() < 0.08, "band {b}: IR T30 {a} vs histogram {h}");
    }
    for b in 3..BANDS {
        assert!((bands[b].c80 - hist[b].c80).abs() < 2.0, "band {b}: C80 {} vs {}", bands[b].c80, hist[b].c80);
    }
}

#[test]
fn cardioid_doubles_the_direct_sound_on_axis() {
    let room = classroom();
    let (s, r) = (room.source.unwrap(), room.receiver.unwrap());
    let omni = simulate(&room, s, r, &small());
    let toward = simulate(&room, s, r, &SimOptions { directivity: Directivity::Cardioid((r - s).unit()), ..small() });
    let away = simulate(&room, s, r, &SimOptions { directivity: Directivity::Cardioid((s - r).unit()), ..small() });
    let d = |x: &echowell::hybrid::Simulation| x.ism.reflections[0].energy[3];
    assert!((d(&toward) / d(&omni) - 2.0).abs() < 1e-12);
    assert!(d(&away) < 1e-12 * d(&omni));
}

#[test]
fn no_ray_escapes_the_example_rooms() {
    for text in [
        include_str!("../examples/classroom.txt"),
        include_str!("../examples/hall.txt"),
        include_str!("../examples/l-room.txt"),
        include_str!("../examples/nave.txt"),
    ] {
        let room = Room::parse(text).unwrap();
        let opt = SimOptions { rays: 3000, max_time: Some(1.0), ..SimOptions::default() };
        let sim = simulate(&room, room.source.unwrap(), room.receiver.unwrap(), &opt);
        for b in &sim.rays {
            assert_eq!(b.stats.lost_rays, 0, "{}", text.lines().next().unwrap());
            assert!(b.stats.reflections > 3000);
        }
    }
}

#[test]
fn image_order_is_capped_so_the_search_is_never_truncated() {
    // Order 12 in a shoebox needs 2.9e8 candidates. A truncated search would
    // drop early specular paths that the ray tracer also skips; instead the
    // order is lowered to 8 (585,936 candidates) and every path is found.
    let room = classroom();
    let opt = SimOptions { rays: 50, ism_order: Some(12), max_time: Some(0.3), ..SimOptions::default() };
    let sim = simulate(&room, room.source.unwrap(), room.receiver.unwrap(), &opt);
    assert!(!sim.ism.truncated);
    assert_eq!(sim.ism_order, 8);
    // 1 + sum over k of (4k^2 + 2) images of order k, as in any shoebox.
    assert_eq!(sim.ism.reflections.len(), 1 + (1..=8).map(|k| 4 * k * k + 2).sum::<usize>());
}
