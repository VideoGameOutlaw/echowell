// Canvas drawing: an isometric view of the room and the decay curves.

export const BAND_COLOURS = ['#c98d5a', '#d8b46a', '#b9c97a', '#7fcfc4', '#79a8d8', '#a98ad6'];
export const BAND_LABELS = ['125 Hz', '250 Hz', '500 Hz', '1 kHz', '2 kHz', '4 kHz'];
const C30 = Math.cos(Math.PI / 6);
const S30 = 0.5;

export function fitCanvas(canvas) {
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const w = Math.max(1, Math.round(canvas.clientWidth * dpr));
  const h = Math.max(1, Math.round(canvas.clientHeight * dpr));
  if (canvas.width !== w || canvas.height !== h) {
    canvas.width = w;
    canvas.height = h;
  }
  return dpr;
}

// The projection maps room coordinates (x along the length, y across, z up)
// to canvas pixels; `unproject` inverts it on a horizontal plane.
export function makeProjection(points, w, h, pad) {
  let lo = [Infinity, Infinity], hi = [-Infinity, -Infinity];
  for (const [x, y, z] of points) {
    const u = (x - y) * C30, v = (x + y) * S30 - z;
    lo = [Math.min(lo[0], u), Math.min(lo[1], v)];
    hi = [Math.max(hi[0], u), Math.max(hi[1], v)];
  }
  const k = Math.min((w - 2 * pad) / Math.max(hi[0] - lo[0], 1e-6), (h - 2 * pad) / Math.max(hi[1] - lo[1], 1e-6));
  const cx = w / 2 - ((lo[0] + hi[0]) / 2) * k;
  const cy = h / 2 - ((lo[1] + hi[1]) / 2) * k;
  return {
    k,
    project: ([x, y, z]) => [cx + (x - y) * C30 * k, cy + ((x + y) * S30 - z) * k],
    unproject: (sx, sy, z) => {
      const a = (sx - cx) / (C30 * k);
      const b = (sy - cy) / k + z;
      const s = b / S30;
      return [(a + s) / 2, (s - a) / 2];
    },
  };
}

export function drawScene(canvas, state) {
  const dpr = fitCanvas(canvas);
  const ctx = canvas.getContext('2d');
  const { width: w, height: h } = canvas;
  ctx.clearRect(0, 0, w, h);
  const { faces, images, paths } = state.result || { faces: state.preview, images: [], paths: [] };
  const pts = faces.flat();
  const shown = state.showImages ? images.filter((m) => m.o <= 1).map((m) => m.p) : [];
  const proj = makeProjection(pts.concat(shown), w, h, 26 * dpr);
  state.proj = proj;
  const P = proj.project;
  // Faces, floor first, far faces darker: a stone chamber.
  const sorted = faces.map((f) => f).sort((a, b) => depth(a) - depth(b));
  for (const f of sorted) {
    const n = normal(f);
    ctx.beginPath();
    f.forEach((p, i) => (i ? ctx.lineTo(...P(p)) : ctx.moveTo(...P(p))));
    ctx.closePath();
    const floor = n[2] > 0.9;
    const light = floor ? 0.16 : 0.05 + 0.06 * Math.max(0, -n[0] * 0.5 + n[1] * 0.7);
    ctx.fillStyle = floor ? `rgba(217, 207, 184, ${light})` : `rgba(217, 207, 184, ${light})`;
    ctx.fill();
    ctx.strokeStyle = 'rgba(217, 207, 184, 0.55)';
    ctx.lineWidth = 1.2 * dpr;
    ctx.stroke();
  }
  if (state.showImages) {
    for (const m of images) {
      const [x, y] = P(m.p);
      if (x < -20 || y < -20 || x > w + 20 || y > h + 20) continue;
      ctx.beginPath();
      ctx.arc(x, y, (m.o === 1 ? 3.2 : 2) * dpr, 0, 2 * Math.PI);
      ctx.fillStyle = m.o === 1 ? 'rgba(240, 166, 74, 0.75)' : m.o === 2 ? 'rgba(240, 166, 74, 0.4)' : 'rgba(240, 166, 74, 0.2)';
      ctx.fill();
    }
  }
  if (state.showRays) {
    ctx.lineWidth = 1 * dpr;
    for (const path of paths) {
      for (let i = 1; i < path.length; i++) {
        ctx.strokeStyle = `rgba(127, 207, 196, ${0.55 * Math.pow(0.78, i - 1)})`;
        ctx.beginPath();
        ctx.moveTo(...P(path[i - 1]));
        ctx.lineTo(...P(path[i]));
        ctx.stroke();
      }
    }
  }
  marker(ctx, P, state.src, '#f0a64a', dpr);
  marker(ctx, P, state.rcv, '#ece6d8', dpr);
  // Marker positions in CSS pixels, for tests and assistive tooling.
  canvas.dataset.source = P(state.src).map((v) => (v / dpr).toFixed(1)).join(',');
  canvas.dataset.receiver = P(state.rcv).map((v) => (v / dpr).toFixed(1)).join(',');
}

function depth(f) {
  // Larger x + y is nearer the viewer; draw far faces first.
  return f.reduce((s, [x, y, z]) => s + x + y - 0.01 * z, 0) / f.length;
}

function normal(f) {
  let n = [0, 0, 0];
  for (let i = 0; i < f.length; i++) {
    const a = f[i], b = f[(i + 1) % f.length];
    n = [n[0] + a[1] * b[2] - a[2] * b[1], n[1] + a[2] * b[0] - a[0] * b[2], n[2] + a[0] * b[1] - a[1] * b[0]];
  }
  const l = Math.hypot(...n) || 1;
  // Polygons run counter-clockwise from outside: flip to point inwards.
  return n.map((v) => -v / l);
}

function marker(ctx, P, p, colour, dpr) {
  const [x, y] = P(p);
  const [fx, fy] = P([p[0], p[1], 0]);
  ctx.strokeStyle = colour;
  ctx.globalAlpha = 0.5;
  ctx.setLineDash([3 * dpr, 3 * dpr]);
  ctx.beginPath();
  ctx.moveTo(fx, fy);
  ctx.lineTo(x, y);
  ctx.stroke();
  ctx.setLineDash([]);
  ctx.globalAlpha = 1;
  ctx.beginPath();
  ctx.ellipse(fx, fy, 7 * dpr, 3.5 * dpr, 0, 0, 2 * Math.PI);
  ctx.stroke();
  ctx.beginPath();
  ctx.arc(x, y, 7 * dpr, 0, 2 * Math.PI);
  ctx.fillStyle = colour;
  ctx.fill();
  ctx.strokeStyle = '#111819';
  ctx.lineWidth = 2 * dpr;
  ctx.stroke();
}

export function drawDecay(canvas, result) {
  const dpr = fitCanvas(canvas);
  const ctx = canvas.getContext('2d');
  const { width: w, height: h } = canvas;
  ctx.clearRect(0, 0, w, h);
  const left = 44 * dpr, right = 12 * dpr, top = 12 * dpr, bottom = 30 * dpr;
  const tmax = Math.max(0.1, ...result.bands.map((b) => b.edc.length * 0.01));
  const X = (t) => left + (t / tmax) * (w - left - right);
  const Y = (db) => top + (-db / 60) * (h - top - bottom);
  ctx.font = `${11 * dpr}px Avenir Next, Segoe UI, system-ui, sans-serif`;
  ctx.fillStyle = '#a59c88';
  ctx.strokeStyle = 'rgba(217, 207, 184, 0.12)';
  ctx.lineWidth = 1 * dpr;
  for (let db = 0; db >= -60; db -= 10) {
    ctx.beginPath();
    ctx.moveTo(left, Y(db));
    ctx.lineTo(w - right, Y(db));
    ctx.stroke();
    ctx.fillText(`${db} dB`, 4 * dpr, Y(db) + 4 * dpr);
  }
  const step = niceStep(tmax);
  for (let t = 0; t <= tmax + 1e-9; t += step) {
    ctx.fillText(`${+t.toFixed(2)} s`, X(t) - 8 * dpr, h - 10 * dpr);
  }
  ctx.save();
  ctx.beginPath();
  ctx.rect(left, top, w - left - right, h - top - bottom);
  ctx.clip();
  result.bands.forEach((b, i) => {
    ctx.strokeStyle = BAND_COLOURS[i];
    ctx.lineWidth = 1.6 * dpr;
    ctx.beginPath();
    b.edc.forEach((v, j) => (j ? ctx.lineTo(X(j * 0.01), Y(v)) : ctx.moveTo(X(0), Y(v))));
    ctx.stroke();
  });
  ctx.restore();
}

function niceStep(t) {
  for (const s of [0.05, 0.1, 0.2, 0.5, 1, 2, 5]) if (t / s <= 6) return s;
  return 10;
}
