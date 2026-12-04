import { defineConfig } from '@playwright/test';

const port = Number(process.env.PORT ?? 4391);
export default defineConfig({
  testDir: 'tests',
  workers: 2,
  timeout: 90000,
  use: { baseURL: `http://127.0.0.1:${port}/echowell/`, launchOptions: { args: ['--disable-gpu'] } },
  webServer: { command: 'node serve.mjs', url: `http://127.0.0.1:${port}/echowell/`, env: { PORT: String(port) } },
});
