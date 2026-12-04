# Echowell design notes

## Units and normalisation

Every energy in Echowell is relative to a point source that produces a squared pressure of `1/d^2` at distance `d` in free field. The image method gives a path of length `d` the energy `prod(...)/d^2`; the ray tracer starts N rays with `4 pi / N` each, so that the time-integrated intensity through a receiver of any size at distance `d` is again `1/d^2`. The two parts can therefore be added bin by bin. Reverberation times and clarity are ratios and do not depend on the scale.

Octave bands are 125, 250, 500, 1000, 2000 and 4000 Hz. Air absorption uses the exact base-10 midband frequencies `1000 * 10^(3k/10)` that ISO 9613-1 tabulates; filters use the nominal ones.

## Geometry

A room is a list of convex planar polygons. Validation (in `room.rs`) checks, in order: indices and repeated vertices, zero area (Newell normal), planarity (every vertex within `1e-6` of the room size from the plane), convexity, then the edge test: the directed edge `(a, b)` must occur exactly once and `(b, a)` exactly once. That proves the surface is closed and consistently oriented. Finally every pair of faces that share no vertex (and whose bounding boxes touch) is checked for an edge of one crossing the inside of the other, which catches surfaces that pass through themselves; pairs that share a vertex are not compared. The signed volume `sum over fan triangles of a.(b x c)/6` decides whether the polygons run counter-clockwise from outside; if not, they are all reversed. Inward normals then point into the room.

Points are inside if a ray in a fixed skewed direction crosses the surface an odd number of times (hits closer than 1 nm count once, for shared edges). Sources and receivers must also be at least 1 cm from every face (the true distance to each polygon, edges and corners included) and 1 cm from each other.

The BVH splits at the median centroid along the longest axis of the centroid bounds, with ties broken by triangle index so the tree is identical on every platform. Triangle tests are Möller–Trumbore with a `1e-10` tolerance on the barycentric limits so a ray through a shared edge cannot pass between two triangles; the "closest hit" query skips the face the ray is leaving, which removes self-intersection without an epsilon offset. Rays that find no surface, or hit a face from behind, are counted as lost; none are lost in the examples or tests.

## Image sources

Allen & Berkley (1979) give the images of a rectangular room in closed form: per axis, `x = (1 - 2u) x_s + 2 n L` for `u in {0, 1}` and integer `n`, with `|n - u|` reflections from the wall at 0 and `|n|` from the wall at `L`. For general polyhedra (Borish 1984) the images are built recursively:

- image `I_k` is the mirror of `I_{k-1}` in the plane of face `f_k`: `I_k = I_{k-1} - 2 h n`, with `h` the signed height above the plane and `n` the inward unit normal;
- a mirror is only taken if `I_{k-1}` lies strictly in front of `f_k` (`h > 0`) and `f_k != f_{k-1}`.

Validity is checked from the receiver backwards. Starting at `p = R`, for `j = k ... 1`: the segment from `p` to `I_j` must cross the plane of `f_j` (`h(p) > 0 > h(I_j)`) at `q = p + (I_j - p) h(p)/(h(p) - h(I_j))`; `q` must lie inside the polygon; and the segment `p q` must be free of other surfaces. Then `p = q`. If `p` is already on the plane of `f_j` (within 1 nm), the path meets the edge between `f_j` and `f_{j+1}`: when the two faces are perpendicular and form an inside corner the mirrors commute, both orders give the same image (the limit of the paths on either side), and the path is kept once, for the order with the lower face index first; otherwise it is dropped. Lattice positions such as the classroom example's put whole families of paths exactly into corners. Finally `p S` must be free. The occlusion test is what makes non-convex rooms work: without it the L-shaped room would get direct sound through its inner corner.

The number of candidates is `sum_k N (N-1)^(k-1)` for N faces; by default the order is the highest one that keeps this under 200,000 (20,000 in the browser), and a requested order is lowered to the highest that stays under the search's limit of 2 million, because a search cut short would lose specular paths that the ray tracer also skips.

## Ray tracing

Directions are sampled without trigonometry. Uniform directions use Marsaglia's method: `(u, v)` uniform in the unit disk, `s = u^2 + v^2`, direction `(2u sqrt(1-s), 2v sqrt(1-s), 1 - 2s)`. Lambert directions lift a uniform point of the unit disk onto the hemisphere (`w = sqrt(1 - s)`), which has density `cos(theta)/pi`. Each ray has its own xoshiro256** stream, seeded through SplitMix64 from (seed, band, ray index).

**Receiver.** For a sphere of radius `r` and a ray of energy `E` whose segment has a chord of length `l` inside it, the estimate of time-integrated intensity is `E l / V`, `V = 4/3 pi r^3`. Over a uniformly distributed ray position the mean chord is `4r/3 = V/(pi r^2)`, so the expectation is `E * P(hit) / (pi r^2)`, which for a point source of total energy `4 pi` at distance `d` is `1/d^2`.

**Diffuse rain.** After a diffuse reflection, the next segment's expected sphere contribution is `E/V` times the integral over directions of the Lambert density `cos(psi)/pi` times the chord, which is `(E/(pi V))` times the integral over the ball of `cos(psi)/rho^2 dV`, with `rho` and `psi` the distance and angle seen from the reflection point. When the sphere does not cut the wall, `cos(psi) = n . (x - p)/rho` and the integral is the component along `n` of the field of a uniform ball, which by Newton's shell theorem is `V cos(theta)/d^2`. So the contribution is exactly `E cos(theta)/(pi d^2)`, provided the receiver is visible. (The small-sphere form `E cos(theta)/pi * Omega/(pi r^2)` is about `(r/d)^2/4` too high, which matters for diffuse floors under a large receiver.) Echowell adds this expectation at time `(L + d)/c` and does not test that segment against the sphere. The energy of the ray itself continues unchanged, so later reflections are still traced (Heinz 1993; Schröder 2011).

**Energy accounting.** Each band records emitted, absorbed, remaining (at the time limit or 120 dB below the start) and lost energy. `emitted = absorbed + remaining + lost` holds to rounding, and the tests check that each ray's final energy is exactly `E0 (1-a)^n`.

## The hybrid and synthesis

Vorländer (1989) combined image sources for the early part with ray tracing for the late part. Echowell joins them without a crossover time: a ray carries "specular so far, n reflections" and, when `n <= N`, its sphere contributions are skipped. Image sources in hybrid mode are scaled by `(1 - s)` at each wall because the scattered share is the ray tracer's. Diffuse rain contributions are always kept since they are not specular paths.

Synthesis per band: Diracs `sqrt(E_i)` at the image arrivals (nearest sample), plus a Rademacher (random ±1) sequence scaled in each 1 ms bin by `sqrt(E_bin / samples_in_bin)` so that its energy in the bin equals the histogram exactly. One sign sequence is shared by all bands. Each band is then filtered with an RBJ band-pass biquad (Q = 1) run twice forwards and twice backwards, a zero-phase response `1/(1 + Q^2 x^2)^2`, `x = f/f0 - f0/f`, which is about -6 dB at the octave edges so that neighbouring bands sum to roughly one. The bands are summed.

## Analysis (ISO 3382-1)

- Energy decay curve (Schroeder 1965): `EDC(t) = integral from t to infinity of p^2(tau) d tau`, computed as a backward cumulative sum, in dB relative to its value at the start.
- Decay times by least squares on the EDC between the ISO limits, `T = -60 / slope`: EDT (0, -10 dB), T20 (-5, -25), T30 (-5, -35). A curve that does not reach the lower limit gives no value, and neither does one whose record ends less than `T/3` (20 dB of decay) after the fit range: the backward integral of a truncated decay falls to minus infinity at the cut, and the fit would be too short. Simulations default to histograms twice the longer of the Sabine and Eyring times (at most 12 s) so that this rarely bites.
- `C_te = 10 log10(E(0..te) / E(te..inf))` for 50 and 80 ms; `D50 = E(0..50 ms)/E_total`; centre time `Ts = sum t e(t) / sum e(t)`. Times are from the direct sound: the first non-empty histogram bin, or for WAV files the ISO onset (first sample within 20 dB of the peak).
- Analysis filters use Q = 0.615 so that `(1 + Q^2/2)^4 = 2` and the zero-phase `|H|^4` response is 3 dB down at the band edges.

The synthetic-decay tests check that an exact exponential with a known T60 gives EDT, T20 and T30 within 0.1 %, and that C50, C80, D50 and Ts match their closed forms for `e(t) = exp(-k t)`: `C = 10 log10(e^{k te} - 1)`, `D50 = 1 - e^{-0.05 k}`, `Ts = 1/k`.

## Statistical predictions

With `A = S a` and the energy attenuation of air `m` (per metre):

- Sabine: `T = 24 ln10 V / (c (S a + 4 m V))`
- Eyring: `T = 24 ln10 V / (c (-S ln(1 - a) + 4 m V))`
- Mean free path: `l = 4V/S` (Kuttruff, Room Acoustics, ch. 4–5).

**Kuttruff's correction.** Eyring assumes every free path equals `l`. If the free paths have relative variance `gamma^2`, the number of reflections `n(t)` in time `t` is, by renewal theory, approximately normal with mean `ct/l` and variance `gamma^2 ct/l`. The mean energy is then
`E[(1-a)^n] = exp(mu ln(1-a) + sigma^2 ln^2(1-a)/2) = exp((ct/l) ln(1-a) (1 + gamma^2/2 ln(1-a)))`,
so the decay rate is Eyring's multiplied by `1 + gamma^2/2 ln(1 - a)` (which is below 1). Echowell measures `gamma^2` from the simulated free paths (about 0.39 in the shoeboxes, close to Kuttruff's value of 0.4 for rooms of ordinary shape) and prints the corrected time in `compare`. The simulated diffuse shoebox matches it to 0.2 %.

**Schroeder frequency** `f_s = 2000 sqrt(T/V)` (T in s, V in m3): above it, modes overlap enough for a statistical, geometric description. Echowell reports it from the mean 500 Hz–1 kHz T30.

## Air absorption (ISO 9613-1)

`alpha = 8.686 f^2 [1.84e-11 (p_r/p_a) (T/T0)^(1/2) + (T/T0)^(-5/2) (0.01275 e^{-2239.1/T}/(f_rO + f^2/f_rO) + 0.1068 e^{-3352/T}/(f_rN + f^2/f_rN))]` dB/m, with the oxygen and nitrogen relaxation frequencies `f_rO`, `f_rN` and the molar concentration of water vapour from the standard's saturation-pressure formula. The energy attenuation used by the simulator is `m = alpha ln10 / 10` per metre, so that `exp(-m d)` is a drop of `alpha d` dB. The tests compare `alpha` with the standard's table at 10, 15 and 20 °C.

## Determinism

Rust does not contract `a*b + c` into fused multiply-adds unless `mul_add` is called, and Echowell never calls it. `sqrt` is correctly rounded by IEEE 754. The platform `exp`, `ln`, `sin`, `cos`, `powf` and `cbrt` are not, so `detmath.rs` implements them (the cube root as `exp(ln(x)/3)` plus two Newton steps) with Cody–Waite range reduction and fixed-degree polynomials in `+ - * /` only (errors below 4e-15 relative, tested against `std`). Collections that are iterated are vectors or `BTreeMap`s, and the simulator is single-threaded. The result: a seed gives the same impulse response bytes on every platform, which CI checks on Linux and macOS and the browser test checks against the WebAssembly build.

## References

- J. B. Allen and D. A. Berkley, "Image method for efficiently simulating small-room acoustics", J. Acoust. Soc. Am. 65(4), 943–950, 1979.
- J. Borish, "Extension of the image model to arbitrary polyhedra", J. Acoust. Soc. Am. 75(6), 1827–1836, 1984.
- H. Kuttruff, *Room Acoustics*, 5th ed., Spon Press, 2009 (mean free path, Eyring, the free-path variance correction, Schroeder frequency).
- M. R. Schroeder, "New method of measuring reverberation time", J. Acoust. Soc. Am. 37(3), 409–412, 1965.
- M. Vorländer, "Simulation of the transient and steady-state sound propagation in rooms using a new combined ray-tracing/image-source algorithm", J. Acoust. Soc. Am. 86(1), 172–178, 1989; and *Auralization*, Springer, 2008.
- G. Heinz, "Binaural room simulation based on an image source model with addition of statistical methods to include the diffuse sound scattering of walls and to predict the reverberant tail", Applied Acoustics 38, 145–159, 1993.
- D. Schröder, *Physically Based Real-Time Auralization of Interactive Virtual Environments*, PhD thesis, RWTH Aachen, 2011 (diffuse rain).
- ISO 3382-1:2009, Acoustics — Measurement of room acoustic parameters — Part 1: Performance spaces.
- ISO 9613-1:1993, Acoustics — Attenuation of sound during propagation outdoors — Part 1: Calculation of the absorption of sound by the atmosphere.
- G. Marsaglia, "Choosing a point from the surface of a sphere", Ann. Math. Statist. 43(2), 645–646, 1972.
- T. Möller and B. Trumbore, "Fast, minimum storage ray-triangle intersection", J. Graphics Tools 2(1), 21–28, 1997.
