# Echowell

Echowell is a geometric room-acoustics simulator in Rust with no dependencies: it computes impulse responses of rooms with image sources and ray tracing, writes them as WAV files, and measures reverberation after ISO 3382-1.

**[Open the live demo](https://videogameoutlaw.github.io/echowell/)**: the simulator compiled to WebAssembly. Pick a classroom, a shoebox concert hall or a cathedral nave, drag the source and receiver, and see the rays, the image sources, the decay curves and T30 per band next to Sabine and Eyring. The Play button convolves a synthetic clap with the impulse response in your browser.

![The page: an isometric view of a classroom with rays and image sources, energy decay curves per octave band, and a table of T30, EDT and C80 against Sabine and Eyring](docs/screenshot.png)

> Built by Claude Opus 5.5, published as an experiment.

## Features

- **Rooms** are closed polyhedra read from a small text format (or a one-line `shoebox`), with absorption and scattering per surface in six octave bands (125 Hz to 4 kHz). Every room is validated first: faces must be planar, convex and non-degenerate, every edge must be shared by exactly two faces running it in opposite directions, and faces must not pass through each other. A room given inside out is flipped. Mistakes give an error with a line number, never a panic.
- **Image sources** (Allen & Berkley 1979, with Borish's visibility test for arbitrary polyhedra): images are mirrored only in planes they lie in front of, and each path is walked back from the receiver, checking that it crosses every face inside the polygon and that no other surface blocks any leg. This makes the method exact for convex rooms and correct for non-convex ones such as the L-shaped example.
- **Ray tracing** per octave band with a BVH (median split, Möller–Trumbore), specular or Lambert reflection by the scattering coefficient, a spherical receiver, and diffuse rain: each diffuse reflection sends its expected contribution straight to the receiver if it can see it.
- **The hybrid**: image sources supply the specular paths up to order N; the ray tracer skips exactly those paths and supplies everything else. The per-band energy histograms are turned into a 48 kHz pressure impulse response (Diracs for image sources, one shared random-sign sequence shaped to the ray-traced energy for the tail, filtered by a zero-phase octave bank that sums to a flat response).
- **Air absorption** after ISO 9613-1, checked against the standard's table values. An optional cardioid source.
- **Analysis** after ISO 3382-1: Schroeder backward integration, EDT, T20 and T30 by least-squares regression, C50, C80, D50 and centre time, per octave band and broadband, from WAV files or from the energy histograms. Sabine, Eyring, Eyring with Kuttruff's path-length correction, mean free path and the Schroeder frequency for comparison.
- **Determinism**: everything that shapes an impulse response uses only IEEE `+ - * /` and `sqrt` (the crate has its own `exp`, `ln`, `sin`/`cos` and cube root), seeded per-ray random streams and no hash-map iteration, so a seed gives the same WAV bytes on Linux, macOS and in WebAssembly. CI pins the bytes on Linux and macOS; the browser test checks that Chromium's WebAssembly prints the same fingerprint as the native build.

## Try it

```sh
cargo build --release
alias ew=target/release/echowell

ew check examples/nave.txt                         # validate a room, print Sabine and Eyring
ew ir examples/hall.txt -o hall.wav                # source and receiver from the room file
ew ir examples/classroom.txt --src 1.5,3.5,1.6 --rcv 6,2,1.2 --rays 8000 -o class.wav
ew analyse hall.wav                                # ISO 3382-1 parameters per band and broadband
ew compare examples/l-room.txt                     # simulated T30 per band vs Sabine/Eyring/Kuttruff
```

Options: `--rays N` (per band, default 4000), `--seed N`, `--order N` (image-source order; by default the highest whose candidate count stays under 200,000, and never above the highest under 2 million, so the search is never cut short), `--length SECS`, `--radius M` (receiver sphere), `--cardioid x,y,z`, `--no-air`. The WAV is mono 32-bit float, normalised to a 0.9 peak; `ir` prints the gain it applied and an FNV-1a fingerprint of the file.

A room file:

```text
material plaster absorption 0.02 0.02 0.03 0.04 0.05 0.05 scattering 0.3
material tiles   absorption 0.50 0.70 0.60 0.70 0.70 0.50 scattering 0.2
air 20 50                         # temperature (C) and relative humidity (%)
shoebox 9 7 3 walls=plaster ceiling=tiles floor=plaster
source 1.5 3.5 1.6
receiver 6.6 2.4 1.2
```

Arbitrary rooms use `vertex x y z` lines and `face MATERIAL i j k ...` lines (1-based, convex polygons, any consistent orientation); see `examples/nave.txt` and `examples/l-room.txt`.

Tests and checks:

```sh
cargo test --workspace --release        # about 15 s
sh scripts/planted-bugs.sh              # nine planted bugs, each must be caught
sh scripts/build-web.sh                 # builds web/dist (needs the wasm32-unknown-unknown target)
cd web && npm ci && npx playwright test # browser tests; Web Audio is stubbed, nothing plays
```

## How it works

**Image sources.** Mirroring the source in a wall gives a virtual source whose straight line to the receiver has the length and direction of the reflected path. Repeating this builds a tree of images; an image is only mirrored in a plane it lies in front of, and never twice in a row in the same plane. A candidate is valid if the path really exists: walking back from the receiver towards each image in turn, the segment must cross that image's face plane inside the polygon, and the BVH must find nothing in the way. A path that meets two walls exactly where they join counts once if they are perpendicular and form an inside corner, the limit of the paths on either side; at any other edge it is dropped. In a shoebox every image of the Allen & Berkley lattice passes and nothing else does, which is what the main tests check, including the classroom example, where several paths run exactly into a corner. Each valid path carries `D * prod(1 - a)(1 - s) * exp(-m d) / d^2` per band: directivity, the energy kept at each wall (minus the scattered part in hybrid mode), air absorption and spherical spreading.

**Ray tracing.** Each band traces N rays from the source with energy `4 pi D / N` each, the normalisation that makes a free-field source deliver `1/d^2` like the image method. At a wall a ray keeps `1 - a` of its energy and leaves specularly, or with probability `s` in a cosine-weighted direction. A ray segment that crosses the receiver sphere adds `E * chord / V_sphere` at the time it passes, which is an unbiased estimate of the time-integrated intensity. With diffuse rain, segments after a diffuse reflection are not tested against the sphere; the reflection instead adds its expected value `E cos(theta) / (pi d^2)` directly if the receiver is visible. That expectation is exact for any sphere that does not cut the wall (Newton's shell theorem turns the integral of `cos/pi` times the chord over the sphere into `V/d^2`); the common small-sphere form `E cos(theta)/pi * Omega/(pi r^2)` is about `(r/d)^2/4` too high, 7 % for a reflection point two radii from the receiver centre, and a test checks the rain against plain sphere detection in exactly that situation. Air absorption is applied per histogram bin as `exp(-m c t)`, since the path length is `c t`.

**The hybrid.** Rays remember whether their path so far has been purely specular and how many reflections it has had. In hybrid mode, purely specular paths of order up to N are not counted, because the image method already has them exactly; a test traces the same rays with and without the skip and checks that what was skipped equals what the image method adds.

**Synthesis.** For each band, the image sources become Diracs of height `sqrt(E)` at their arrival times, and the tail becomes a random-sign sequence whose energy in each 1 ms bin equals the ray-traced energy exactly. Every band uses the same sign sequence (Vorländer's approach), then a zero-phase octave filter whose six bands sum to a nearly flat response, so where the bands agree the result is broadband, and a direct sound of energy `1/d^2` becomes a pulse of height about `1/d`.

**Analysis.** The energy decay curve is Schroeder's backward integral `EDC(t) = sum over tau >= t of e(tau)` in dB. Decay times are the least-squares slope between the ISO limits (EDT 0 to -10 dB, T20 -5 to -25, T30 -5 to -35), extrapolated to 60 dB, and are only given if the record runs on for another 20 dB of decay after the fit range. Clarity and definition split the energy at 50 and 80 ms after the direct sound. WAV files are analysed after the ISO onset (the first sample within 20 dB of the peak) and octave filtering.

[docs/DESIGN.md](docs/DESIGN.md) has the maths, the derivation of Kuttruff's correction and the references.

## Measured validation

All numbers are from this repository's tests and commands on the build machine (x86-64 macOS); the tests assert them with the tolerances given.

**Image sources against Allen & Berkley.** In a 7.3 x 5.1 x 3.2 m room with a different absorption on every wall and band, the general method returns exactly the 377 images up to order 6 that the closed-form lattice gives, with distances equal to 1e-9 relative and energies to 1e-12. The number of images of order exactly k is `4k^2 + 2` for every k up to 8. Swapping source and receiver gives the same paths (same walls, reversed order) with the same lengths and energies.

**Diffuse decay against the statistical theory.** A 10 x 8 x 4 m room (V = 320 m3, S = 304 m2) with uniform absorption and fully diffuse walls, T30 from four seeds at each ray count:

| Rays | T30, a = 0.2 | T30, a = 0.03 |
| --- | --- | --- |
| 500 | 0.799 to 0.806 s | 5.605 to 5.626 s |
| 2,000 | 0.791 to 0.801 s | 5.607 to 5.620 s |
| 8,000 | 0.794 to 0.798 s | 5.608 to 5.612 s |
| 32,000 | 0.795 to 0.797 s | 5.604 to 5.608 s |
| Sabine | 0.848 s | 5.653 s |
| Eyring | 0.760 s | 5.568 s |
| Eyring with Kuttruff's correction (measured gamma^2 = 0.376) | 0.793 s | 5.600 s |

The spread shrinks with the ray count as Monte-Carlo noise should, but the result does not converge to Eyring: it converges to 4.7 % above it, and agrees with Kuttruff's correction for the spread of free path lengths to within 0.5 %. Eyring assumes every free path has the mean length 4V/S; in a real (or simulated) room they vary, and the varying number of reflections makes the mean energy decay more slowly. At low absorption the correction vanishes and the simulation sits between Eyring and Sabine (0.7 % and 0.8 % away). The tests assert T30 within 6 % of Eyring and 1 % of Kuttruff at a = 0.2, within 2 % of Sabine at a = 0.03, and that the spread across seeds falls at least twofold from 250 to 4,000 rays. The simulated mean free path is 4.19 to 4.21 m against 4V/S = 4.2105 m. The histograms run 1 s at a = 0.2 and 1.5 times the Sabine time at a = 0.03, receiver radius 0.5 m.

**Energy.** With no absorption no ray is lost and the energy at the end equals the energy emitted, bit for bit; with absorption every ray's final energy equals `E0 (1 - a)^n` for its n reflections, exactly, and emitted = absorbed + remaining to 1e-12.

**Reciprocity.** Exact for image sources (above). For ray tracing in the L-shaped room, one run of 12,000 rays per direction scatters by about 5 % in total energy; the mean of four runs each way agrees within 4 % in energy, 2 % in T30 and 0.6 dB in C80.

**Synthesis.** T30 measured from the synthesised WAV (after octave filtering) agrees with T30 from the energy histograms within 8 % from 250 Hz to 4 kHz in the hall example. Early parameters differ more (C80 by up to about 2 dB), because the pressure response contains interference between close arrivals, such as the direct sound and the floor reflection, which energy histograms do not.

**Rooms** (`ew compare`, 4,000 rays per band, defaults): in the hall, simulated T30 is between 8.5 % below and 3.6 % above Eyring across bands; in the nave, within 2.2 %; in the L-shaped room, 0.9 % to 7.2 % above. The classroom is the interesting case. With an absorbing ceiling and hard walls, T30 comes out well above Eyring at the bands where the ceiling absorbs most, because sound running horizontally between the walls rarely meets the ceiling: the field is not diffuse and the formulas do not apply. The excess is large and noisy: at 16,000 rays and seeds 1 to 4 it is +10 % to +49 % at 250 Hz and +11 % to +34 % at 1 kHz (seed 1: 0.84 s against Eyring 0.56 s, and 0.71 s against 0.53 s). A test removes each cause in turn at 1 kHz: with every surface fully diffuse, T30 drops below Eyring (by about 9 %); with the same mean absorption spread evenly over all surfaces, it lands within 4 % of Kuttruff's correction, and within 2 % when the surfaces are also fully diffuse, as in the diffuse shoebox. With the walls made nearly specular (scattering 0.1 instead of 0.3), T30 at 1 kHz rises to 1.25 to 1.39 s (16,000 rays, seeds 1 to 3). Schroeder frequencies: classroom about 130 Hz, L-room 168 Hz, nave 60 Hz, hall 22 Hz.

**Planted bugs.** `scripts/planted-bugs.sh` plants nine bugs one at a time and runs the tests: image sources mirrored with the wrong sign, a BVH leaf that skips a triangle, Schroeder integration run forwards, air absorption in dB used as nepers, Eyring with log10 instead of ln, reflections keeping `a` instead of `1 - a`, uniform instead of Lambert diffuse reflection, a hybrid that skips one order too few, and diffuse rain without its cosine. All nine are caught.

**Speed.** `ew compare` takes about 0.8 s for the hall and 4 s for the nave (12 s of histogram) at 4,000 rays per band on this machine, single-threaded.

## Limitations

- **Geometric acoustics ignores wave effects.** There is no diffraction (no sound bending around the L-room's corner, no edge diffraction from balcony fronts), no interference in the energy histograms, and no room modes. Results are not valid below the Schroeder frequency `2000 sqrt(T/V)`, which `compare` and the page report: about 130 Hz in the classroom, so its 125 Hz band is outside the method's range.
- **Surfaces are local reactors** with real, angle-independent absorption and scattering coefficients per octave band. The material values in the examples are typical textbook figures, not measurements.
- **Noise.** The late tail comes from a finite number of rays. In rooms whose field is not diffuse (the classroom), a few long-lived specular rays make the tail noisy, and band-to-band T30 differences of 30 % or more at 4,000 rays can be noise; use more rays.
- **No noise compensation** in `analyse`: the decay is integrated to the end of the file, without Lundeby's method or a noise-floor correction, so measured IRs with a noise floor will give long T30s. Truncation is detected instead of corrected: EDT, T20 and T30 are left out (`-`) unless the record continues for at least a third of the fitted decay time (20 dB of decay) after the fit range, because the backward integral of a cut-off decay bends down and would give too short a time. Simulated histograms are twice the longer of the Sabine and Eyring times by default, capped at 12 s, so very large or very live rooms need `--length`.
- **Synthesis** is approximate: the octave synthesis bank ripples by about +1.6/-1.2 dB, image-source arrivals are rounded to the nearest sample, and the analysis filters are simple 24 dB/octave zero-phase filters, not IEC 61260 class 1.
- **Geometry checks** reject faces that pass through each other only when the two faces share no vertex, and report a T-junction (an edge split on one side only) as an open edge. Faces must be convex. If rays do escape through a gap, `ir` and `compare` print a warning with the count, and the page reports it.
- **Directivity** is limited to an omni or cardioid source; the receiver is omnidirectional. There are no binaural or ambisonic outputs.
- The page runs the simulation on the main thread; the nave at 4,000 rays per band takes several seconds.

## Licence

MIT. See [LICENSE](LICENSE).
