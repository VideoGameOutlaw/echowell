import { expect, test } from '@playwright/test';

// Never let a test make a sound: replace Web Audio with a recorder.
test.beforeEach(async ({ page }) => {
  await page.addInitScript(() => {
    window.__audio = { contexts: 0, started: 0, convolverLength: 0 };
    class Node { connect(n) { return n; } }
    class Stub {
      constructor() { window.__audio.contexts += 1; this.destination = new Node(); }
      createBuffer(ch, n, fs) { return { length: n, sampleRate: fs, copyToChannel() {} }; }
      createConvolver() { const n = new Node(); Object.defineProperty(n, 'buffer', { set(b) { window.__audio.convolverLength = b.length; } }); return n; }
      createGain() { const n = new Node(); n.gain = { value: 1 }; return n; }
      createBufferSource() { const n = new Node(); n.start = () => { window.__audio.started += 1; }; return n; }
    }
    window.AudioContext = Stub;
    window.webkitAudioContext = Stub;
  });
});

async function ready(page) {
  await expect(page.getByRole('status', { name: 'Simulation status' })).toContainText('IR fingerprint', { timeout: 60000 });
}

async function canvasInk(page, name) {
  return page.getByRole('img', { name }).evaluate((c) => {
    const d = c.getContext('2d').getImageData(0, 0, c.width, c.height).data;
    let n = 0;
    for (let i = 3; i < d.length; i += 4) if (d[i] > 0) n++;
    return n / (d.length / 4);
  });
}

test('simulates the default classroom and matches the native fingerprint', async ({ page }) => {
  await page.goto('./');
  await expect(page.getByRole('heading', { name: 'Echowell' })).toBeVisible();
  await ready(page);
  // Same bytes as the native build (wasm crate test default_page_fingerprint).
  await expect(page.getByRole('status', { name: 'Simulation status' })).toContainText('f18b20d7236624d3');
  const table = page.getByRole('table', { name: /reverberation per octave band/ });
  await expect(table.getByRole('row')).toHaveCount(7);
  const t30 = await table.getByRole('row', { name: /1 kHz/ }).getByRole('cell').first().textContent();
  expect(parseFloat(t30)).toBeGreaterThan(0.3);
  expect(parseFloat(t30)).toBeLessThan(3);
  expect(await canvasInk(page, /Isometric view/)).toBeGreaterThan(0.05);
  expect(await canvasInk(page, /Energy decay curves/)).toBeGreaterThan(0.005);
});

test('presets change the room', async ({ page }) => {
  await page.goto('./');
  await ready(page);
  await page.getByRole('combobox', { name: 'Rays per band' }).selectOption('500');
  await page.getByRole('combobox', { name: 'Preset' }).selectOption('nave');
  await expect(page.getByText(/Volume 10080 m/)).toBeVisible({ timeout: 60000 });
  await expect(page.getByText('face roof 5 6 10 9')).toBeAttached();
});

test('moving the receiver outside is clamped and still simulates', async ({ page }) => {
  await page.goto('./');
  await ready(page);
  const x = page.getByRole('spinbutton', { name: 'Receiver x' });
  await x.fill('50');
  await x.press('Enter');
  await expect(x).toHaveValue('8.7');
  await ready(page);
});

test('dragging the source moves it', async ({ page }) => {
  await page.goto('./');
  await ready(page);
  const before = await page.getByRole('spinbutton', { name: 'Source x' }).inputValue();
  const canvas = page.getByRole('img', { name: /Isometric view/ });
  const box = await canvas.boundingBox();
  const [sx, sy] = (await canvas.getAttribute('data-source')).split(',').map(Number);
  const at = [box.x + sx, box.y + sy];
  expect(at).not.toBeNull();
  await page.mouse.move(at[0] + 2, at[1] + 2);
  await page.mouse.down();
  await page.mouse.move(at[0] + 60, at[1] + 20, { steps: 5 });
  await page.mouse.up();
  await expect(page.getByRole('spinbutton', { name: 'Source x' })).not.toHaveValue(before);
  await ready(page);
});

test('play convolves a clap without real audio', async ({ page }) => {
  await page.goto('./');
  await ready(page);
  await page.getByRole('button', { name: 'Play a clap' }).click();
  const audio = await page.evaluate(() => window.__audio);
  expect(audio.started).toBe(1);
  expect(audio.convolverLength).toBeGreaterThan(48000 * 0.5);
});

for (const width of [375, 1024]) {
  test(`fits ${width}px with fallback fonts`, async ({ page }) => {
    await page.setViewportSize({ width, height: 900 });
    await page.goto('./');
    await page.addStyleTag({ content: '*{font-family: Verdana, sans-serif !important}' });
    await ready(page);
    const overflow = await page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth);
    expect(overflow).toBeLessThanOrEqual(0);
    for (const name of [/Isometric view/, /Energy decay curves/]) expect(await canvasInk(page, name)).toBeGreaterThan(0.005);
    for (const el of await page.locator('input, select').all()) {
      const box = await el.evaluate((e) => {
        const r = e.getBoundingClientRect(), p = e.parentElement.getBoundingClientRect();
        return r.right <= p.right + 1 && r.left >= p.left - 1;
      });
      expect(box).toBe(true);
    }
    await page.screenshot({ path: `test-results/page-${width}.png`, fullPage: true });
  });
}
