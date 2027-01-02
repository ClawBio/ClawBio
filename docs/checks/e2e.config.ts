import { defineConfig } from '@playwright/test'
import type { Project } from '@playwright/test'
import { launchOptions } from './lib.ts'

const port = Number(process.env['E2E_PORT'] ?? 4186)

const scheme = (name: 'dark' | 'light'): Project => ({
  name,
  use: {
    colorScheme: name,
    storageState: {
      cookies: [],
      origins: [{ origin: `http://127.0.0.1:${port}`, localStorage: [{ name: 'theme', value: name }] }],
    },
  },
})

export default defineConfig({
  testDir: 'e2e',
  testMatch: '*.spec.ts',
  outputDir: '../.cache/test-results/e2e',
  projects: [scheme('light'), scheme('dark')],
  fullyParallel: true,
  workers: Number(process.env['E2E_WORKERS'] ?? 2),
  retries: 0,
  forbidOnly: Boolean(process.env['CI']),
  reporter: [
    ['list'],
    ['json', { outputFile: '../.cache/test-results/e2e.json' }],
    ['html', { open: 'never', outputFolder: '../.cache/test-results/e2e-report' }],
  ],
  use: {
    baseURL: `http://127.0.0.1:${port}`,
    browserName: 'chromium',
    viewport: { width: 1280, height: 800 },
    deviceScaleFactor: 1,
    trace: 'retain-on-failure',
    screenshot: 'only-on-failure',
    launchOptions: launchOptions(),
  },
  webServer: {
    command: `node checks/serve.ts`,
    cwd: '..',
    env: { PORT: String(port) },
    url: `http://127.0.0.1:${port}${(process.env['SITE_BASE'] ?? '/').replace(/\/?$/u, '/')}`,
    reuseExistingServer: false,
  },
})
