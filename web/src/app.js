// Echowell page: builds a room file from the controls, runs the Rust
// simulator compiled to WebAssembly, and draws what comes back.
import { BAND_COLOURS, BAND_LABELS, drawDecay, drawScene } from './view.js';

const MATERIALS = {
  classroom: [
    'material plaster absorption 0.02 0.02 0.03 0.04 0.05 0.05 scattering 0.30',
    'material tiles absorption 0.50 0.70 0.60 0.70 0.70 0.50 scattering 0.20',
    'material linoleum absorption 0.02 0.03 0.03 0.03 0.03 0.02 scattering 0.70',
    'air 20 50',
  ],
  hall: [
    'material audience absorption 0.60 0.74 0.88 0.96 0.93 0.85 scattering 0.60',
    'material panels absorption 0.14 0.10 0.06 0.08 0.10 0.10 scattering 0.30',
    'material plaster absorption 0.10 0.08 0.05 0.04 0.04 0.04 scattering 0.30',
    'air 20 50',
  ],
  nave: [
    'material stone absorption 0.02 0.02 0.03 0.04 0.05 0.07 scattering 0.20',
    'material floor absorption 0.04 0.04 0.05 0.06 0.07 0.07 scattering 0.50',
    'material roof absorption 0.15 0.11 0.10 0.07 0.06 0.07 scattering 0.40',
    'air 15 60',
  ],
};

const PRESETS = {
  classroom: { dims: [9, 7, 3], src: [1.5, 3.5, 1.6], rcv: [6.6, 2.4, 1.2], wallsLine: 'walls=plaster ceiling=tiles floor=linoleum' },
  hall: { dims: [40, 22, 16], src: [6, 11, 1.8], rcv: [27, 7.5, 1.3], wallsLine: 'walls=panels ceiling=plaster floor=audience' },
  nave: { dims: [40, 12, 18], src: [4, 6, 1.8], rcv: [30, 4, 1.2] },
};

const $ = (id) => document.getElementById(id);
const state = { preset: 'classroom', dims: [9, 7, 3], src: [1.5, 3.5, 1.6], rcv: [6.6, 2.4, 1.2], result: null, preview: [], showRays: true, showImages: true, ir: null };
let wasm = null;
let timer = 0;
let running = false;
let again = false;

function roomText() {
  const [L, W, H] = state.dims;
  const lines = [`# ${$('preset').selectedOptions[0].textContent}, ${L} x ${W} x ${H} m`, ...MATERIALS[state.preset]];
  if (state.preset === 'nave') {
    const R = H + W / 2;
    const v = [[0, 0, 0], [L, 0, 0], [L, W, 0], [0, W, 0], [0, 0, H], [L, 0, H], [L, W, H], [0, W, H], [0, W / 2, R], [L, W / 2, R]];
    for (const p of v) lines.push(`vertex ${p.join(' ')}`);
    lines.push('face floor 1 4 3 2', 'face stone 1 2 6 5', 'face stone 3 4 8 7', 'face roof 5 6 10 9', 'face roof 7 8 9 10', 'face stone 1 5 9 8 4', 'face stone 2 3 7 10 6');
  } else {
    lines.push(`shoebox ${L} ${W} ${H} ${PRESETS[state.preset].wallsLine}`);
  }
  return lines.join('\n') + '\n';
}

// Outline of the room before the first result arrives (and while dragging).
function previewFaces() {
  const [L, W, H] = state.dims;
  const box = (z) => [[0, 0, z], [L, 0, z], [L, W, z], [0, W, z]];
  const f = [box(0), box(H)];
  for (let i = 0; i < 4; i++) {
    const a = box(0)[i], b = box(0)[(i + 1) % 4];
    f.push([a, b, [b[0], b[1], H], [a[0], a[1], H]]);
  }
  return f;
}

const clamp = (v, lo, hi) => Math.min(hi, Math.max(lo, v));

function clampPoints() {
  const [L, W, H] = state.dims;
  for (const p of [state.src, state.rcv]) {
    p[0] = +clamp(p[0], 0.3, L - 0.3).toFixed(2);
    p[1] = +clamp(p[1], 0.3, W - 0.3).toFixed(2);
    p[2] = +clamp(p[2], 0.3, H - 0.3).toFixed(2);
  }
}

function syncControls() {
  const [L, W, H] = state.dims;
  $('len').value = L; $('wid').value = W; $('hei').value = H;
  $('len-out').textContent = `${L} m`; $('wid-out').textContent = `${W} m`; $('hei-out').textContent = `${H} m`;
  ['x', 'y', 'z'].forEach((a, i) => {
    $(`s${a}`).value = state.src[i];
    $(`r${a}`).value = state.rcv[i];
  });
  $('room-text').textContent = roomText();
}

function setStatus(text, error = false) {
  $('status').textContent = text;
  $('status').classList.toggle('error', error);
}

function schedule(delay = 120) {
  clearTimeout(timer);
  timer = setTimeout(run, delay);
}

function run() {
  if (!wasm) return;
  if (running) { again = true; return; }
  running = true;
  setStatus('Tracing rays…');
  $('play').disabled = true;
  // Let the status paint before the simulation blocks the thread.
  setTimeout(() => {
    try {
      simulateNow();
    } finally {
      running = false;
      if (again) { again = false; schedule(0); }
    }
  }, 20);
}

function simulateNow() {
  const text = new TextEncoder().encode(roomText());
  const ptr = wasm.input(text.length);
  new Uint8Array(wasm.memory.buffer, ptr, text.length).set(text);
  const t0 = performance.now();
  const ok = wasm.simulate(...state.src, ...state.rcv, +$('rays').value, 1);
  const ms = performance.now() - t0;
  const json = new TextDecoder().decode(new Uint8Array(wasm.memory.buffer, wasm.out_ptr(), wasm.out_len()));
  const res = JSON.parse(json);
  if (!ok) {
    setStatus(res.error, true);
    state.result = null;
    state.ir = null;
    draw();
    return;
  }
  state.result = res;
  state.ir = new Float32Array(wasm.memory.buffer, wasm.ir_ptr(), wasm.ir_len()).slice();
  $('play').disabled = false;
  const lost = res.lost ? ` ${res.lost} rays escaped through a gap.` : '';
  setStatus(`${res.reflections} image-source paths to order ${res.order}, ${$('rays').value} rays per band, ${(ms / 1000).toFixed(1)} s.${lost} IR fingerprint ${res.fnv}.`);
  fillTable(res);
  draw();
}

const fmt = (v, d = 2) => (v == null ? '–' : v.toFixed(d));

function fillTable(res) {
  const body = $('results').tBodies[0];
  body.replaceChildren();
  res.bands.forEach((b, i) => {
    const tr = document.createElement('tr');
    const cells = [BAND_LABELS[i], `${fmt(b.t30)} s`, `${fmt(b.edt)} s`, `${fmt(b.c80, 1)} dB`, `${fmt(b.sabine)} s`, `${fmt(b.eyring)} s`];
    cells.forEach((c, j) => {
      const td = document.createElement(j ? 'td' : 'th');
      if (!j) {
        td.scope = 'row';
        td.className = 'band';
        td.style.color = BAND_COLOURS[i];
      }
      td.textContent = c;
      tr.append(td);
    });
    body.append(tr);
  });
  $('facts').textContent = `Volume ${res.volume.toFixed(0)} m³, surface ${res.area.toFixed(0)} m², receiver sphere ${res.radius.toFixed(2)} m. ` +
    `Schroeder frequency ${res.schroeder.toFixed(0)} Hz: below it the room behaves as separate modes and these geometric results do not apply.`;
}

function draw() {
  state.preview = previewFaces();
  state.showRays = $('show-rays').checked;
  state.showImages = $('show-images').checked;
  drawScene($('scene'), state);
  if (state.result) drawDecay($('edc'), state.result);
}

function loadPreset(name) {
  const p = PRESETS[name];
  state.preset = name;
  state.dims = [...p.dims];
  state.src = [...p.src];
  state.rcv = [...p.rcv];
  state.result = null;
  syncControls();
  draw();
  schedule(0);
}

function onDims() {
  state.dims = [+$('len').value, +$('wid').value, +$('hei').value];
  clampPoints();
  state.result = null;
  syncControls();
  draw();
  schedule(250);
}

function onPoints() {
  ['x', 'y', 'z'].forEach((a, i) => {
    const s = parseFloat($(`s${a}`).value), r = parseFloat($(`r${a}`).value);
    if (Number.isFinite(s)) state.src[i] = s;
    if (Number.isFinite(r)) state.rcv[i] = r;
  });
  clampPoints();
  syncControls();
  draw();
  schedule(150);
}

// Dragging the source or receiver across its horizontal plane.
function setupDrag() {
  const canvas = $('scene');
  let which = null;
  const pos = (e) => {
    const r = canvas.getBoundingClientRect();
    const k = canvas.width / r.width;
    return [(e.clientX - r.left) * k, (e.clientY - r.top) * k];
  };
  canvas.addEventListener('pointerdown', (e) => {
    if (!state.proj) return;
    const [x, y] = pos(e);
    const near = (p) => Math.hypot(...state.proj.project(p).map((v, i) => v - [x, y][i]));
    const ds = near(state.src), dr = near(state.rcv);
    const limit = 22 * (canvas.width / canvas.getBoundingClientRect().width);
    which = ds < dr ? (ds < limit ? state.src : null) : dr < limit ? state.rcv : null;
    if (which) canvas.setPointerCapture(e.pointerId);
  });
  canvas.addEventListener('pointermove', (e) => {
    if (!which) return;
    const [x, y] = pos(e);
    const [px, py] = state.proj.unproject(x, y, which[2]);
    which[0] = px;
    which[1] = py;
    clampPoints();
    syncControls();
    const saved = state.result;
    drawScene(canvas, { ...state, result: saved && { ...saved, paths: [], images: [] } });
  });
  const end = () => {
    if (!which) return;
    which = null;
    schedule(0);
  };
  canvas.addEventListener('pointerup', end);
  canvas.addEventListener('pointercancel', end);
}

// A synthetic hand clap: three short noise bursts, then a fast decay.
function clap(fs) {
  const n = Math.round(fs * 0.06);
  const out = new Float32Array(n);
  let seed = 12345;
  const rnd = () => ((seed = (seed * 1103515245 + 12345) >>> 0) / 4294967296) * 2 - 1;
  for (const [t0, g] of [[0, 0.7], [0.004, 0.9], [0.009, 1]]) {
    const i0 = Math.round(t0 * fs);
    for (let i = i0; i < n; i++) out[i] += g * rnd() * Math.exp(-(i - i0) / (fs * 0.006));
  }
  return out;
}

let audio = null;
function play() {
  if (!state.ir) return;
  const Ctx = window.AudioContext || window.webkitAudioContext;
  if (!Ctx) {
    setStatus('This browser has no Web Audio.', true);
    return;
  }
  audio = audio || new Ctx({ sampleRate: 48000 });
  const fs = 48000;
  const irBuf = audio.createBuffer(1, state.ir.length, fs);
  irBuf.copyToChannel(state.ir, 0);
  const dry = clap(fs);
  const clapBuf = audio.createBuffer(1, dry.length, fs);
  clapBuf.copyToChannel(dry, 0);
  const conv = audio.createConvolver();
  conv.buffer = irBuf;
  const gain = audio.createGain();
  gain.gain.value = 0.5;
  const src = audio.createBufferSource();
  src.buffer = clapBuf;
  src.connect(conv);
  conv.connect(gain);
  gain.connect(audio.destination);
  src.start();
  setStatus('Playing a clap through the simulated impulse response.');
}

async function main() {
  for (const id of ['len', 'wid', 'hei']) $(id).addEventListener('input', onDims);
  for (const id of ['sx', 'sy', 'sz', 'rx', 'ry', 'rz']) $(id).addEventListener('change', onPoints);
  $('preset').addEventListener('change', (e) => loadPreset(e.target.value));
  $('rays').addEventListener('change', () => schedule(0));
  $('show-rays').addEventListener('change', draw);
  $('show-images').addEventListener('change', draw);
  $('play').addEventListener('click', play);
  window.addEventListener('resize', draw);
  setupDrag();
  syncControls();
  draw();
  try {
    const { instance } = await WebAssembly.instantiateStreaming(fetch('echowell.wasm'), {});
    wasm = instance.exports;
  } catch (e) {
    setStatus(`Could not load the simulator: ${e}`, true);
    return;
  }
  schedule(0);
}

main();
