import vue from '@vitejs/plugin-vue'
import { defineConfig } from 'vitest/config'

export default defineConfig({
  plugins: [vue()],
  test: {
    // A test without an assertion fails, a forgotten .only fails, and the tests run in a new order every
    // time, so that none can depend on the one before it.
    expect: { requireAssertions: true },
    allowOnly: false,
    sequence: { shuffle: true },
    // Without the cache on disk: after a change to a stylesheet that components share (skills/themes.css),
    // it serves the component from the cache and the Vue plugin then fails on the stylesheet.
    fsModuleCache: false,
    // Generator tests run in Node; component tests in happy-dom.
    projects: [
      { extends: true, test: { name: 'unit', include: ['tests/unit/**/*.test.ts'], environment: 'node' } },
      {
        extends: true,
        test: { name: 'components', include: ['tests/components/**/*.test.ts'], environment: 'happy-dom' },
      },
    ],
    coverage: {
      provider: 'v8',
      // All of the site's own code and its build steps, so a new file without tests lowers the figures.
      // The checks are programs that the whole build runs; the ones listed also have unit tests.
      include: ['.vitepress/**/*.{ts,mts,vue}', 'checks/{colour,html-findings,old-text,prose,tokens}.{ts,mts}'],
      // Run only inside VitePress: the loaders fetch live data (their functions are in the files beside
      // them), and the Layout and the theme's entry are checked in the built site (test:e2e).
      exclude: ['**/*.d.ts', '.vitepress/data/{*.data,home-facts}.ts', '.vitepress/theme/{Layout.vue,index.ts}'],
      reporter: ['text-summary', 'json-summary', 'json', 'html'],
      reportsDirectory: 'test-results/coverage',
      // Each floor is today's level, rounded down: raise it when the tests cover more, never lower it.
      thresholds: {
        // Whole run. The lowest parts are the diagram plugin and the build steps, which the build itself runs.
        statements: 94,
        branches: 86,
        functions: 95,
        lines: 93,
        '.vitepress/theme/components/**/*.vue': { statements: 98, branches: 90, functions: 97, lines: 98 },
        '.vitepress/theme/components/**/*.ts': { statements: 99, branches: 88, functions: 99, lines: 99 },
        '.vitepress/theme/*.ts': { statements: 90, branches: 90, functions: 75, lines: 90 },
        '.vitepress/data/*.ts': { statements: 100, branches: 96, functions: 100, lines: 100 },
        '.vitepress/scripts/generate.mts': { statements: 97, branches: 94, functions: 100, lines: 96 },
        'checks/*.{ts,mts}': { statements: 98, branches: 86, functions: 100, lines: 97 },
      },
    },
  },
})
