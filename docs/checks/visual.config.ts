// Visual regression of representative docs pages (home, skill catalog, one skill page, one guide
// page, related projects) and every root page of clawbio.ai at phone (390) and desktop (1280) width,
// light and dark (the two slide decks dark only), against baselines committed under checks/visual/__screenshots__/<project>-linux/. Baselines are Linux-only: fonts differ on macOS.
//   npm run build && npm run test:visual          (compare)
//   npm run test:visual:update                     (write new baselines after an intended change)
import { defineConfig } from '@playwright/test'
import { launchOptions } from './lib.ts'

const port = Number(process.env['VISUAL_PORT'] ?? 4174)
const viewports = { phone: { width: 390, height: 844 }, desktop: { width: 1280, height: 800 } }

export default defineConfig({
  testDir: 'visual',
  testMatch: '*.spec.ts',
  outputDir: '../.cache/test-results/visual',
  snapshotPathTemplate: '{testDir}/__screenshots__/{projectName}-{platform}/{arg}{ext}',
  fullyParallel: true,
  workers: Number(process.env['VISUAL_WORKERS'] ?? 2),
  retries: 0,
  forbidOnly: true,
  reporter: [
    ['list'],
    ['json', { outputFile: '../.cache/test-results/visual.json' }],
    ['html', { open: 'never', outputFolder: '../.cache/test-results/visual-report' }],
  ],
  expect: {
    toHaveScreenshot: { animations: 'disabled', caret: 'hide', scale: 'css', maxDiffPixelRatio: 0.001, threshold: 0.2 },
  },
  use: {
    baseURL: `http://127.0.0.1:${port}`,
    browserName: 'chromium',
    reducedMotion: 'reduce',
    deviceScaleFactor: 1,
    launchOptions: launchOptions(),
  },
  projects: (['phone', 'desktop'] as const).flatMap((size) =>
    (['light', 'dark'] as const).map((colorScheme) => ({
      name: `${size}-${colorScheme}`,
      use: { viewport: viewports[size], colorScheme, isMobile: size === 'phone', hasTouch: size === 'phone' },
    })),
  ),
  webServer: {
    command: `node checks/serve.ts`,
    cwd: '..',
    env: { PORT: String(port) },
    url: `http://127.0.0.1:${port}${(process.env['DOCS_BASE'] ?? '/docs/').replace(/\/?$/u, '/')}`,
    reuseExistingServer: !process.env['CI'],
  },
})
