// End-to-end accessibility tests in a real browser (Playwright): keyboard (tab order, visible focus,
// skip links, no traps, Escape, focus return), each interactive component against the WAI-ARIA
// Authoring Practices pattern it implements, with its accessibility tree locked by
// toMatchAriaSnapshot, reduced motion, 200% and 400% zoom reflow, a sideways-scroll sweep at every
// width from 320 to 1440 px, link purpose, forced-colors screenshots, and what the site's own
// interactions do (interactions.spec.ts). Every test runs in light and in dark.
//   npm run build && npm run test:e2e
import { defineConfig } from '@playwright/test'
import type { Project } from '@playwright/test'
import { launchOptions } from './lib.ts'

const port = Number(process.env['E2E_PORT'] ?? 4186)

/** Every test runs in light and in dark. The site opens in dark unless a visitor chose, so the choice is stored. */
const scheme = (name: 'dark' | 'light'): Project => ({
  name,
  use: {
    colorScheme: name,
    storageState: {
      cookies: [],
      origins: [
        { origin: `http://127.0.0.1:${port}`, localStorage: [{ name: 'vitepress-theme-appearance', value: name }] },
      ],
    },
  },
})

export default defineConfig({
  testDir: 'e2e',
  testMatch: '*.spec.ts',
  outputDir: '../.cache/test-results/e2e',
  snapshotPathTemplate: '{testDir}/__snapshots__/{testFilePath}/{arg}{ext}',
  projects: [scheme('light'), scheme('dark')],
  fullyParallel: true,
  workers: Number(process.env['E2E_WORKERS'] ?? 2),
  // No retries: a test that passes only on a retry is a bug, not flakiness to hide.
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
    url: `http://127.0.0.1:${port}${(process.env['DOCS_BASE'] ?? '/docs/').replace(/\/?$/u, '/')}`,
    // Never reuse: another checkout's server on the same port would be tested instead of this build.
    reuseExistingServer: false,
  },
})
