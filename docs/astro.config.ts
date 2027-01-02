import mdx from '@astrojs/mdx'
import vue from '@astrojs/vue'
import panda from '@pandacss/vite'
import { defineConfig } from 'astro/config'
import type { Plugin } from 'vite'
import { markdown } from './src/markdown/index.ts'
import { BASE, SITE } from './src/site.ts'

const vueForProduction: Plugin = {
  name: 'vue-for-production',
  apply: 'build',
  configResolved({ plugins }) {
    const vuePlugin: Plugin<{ options: { devServer?: unknown } }> | undefined = plugins.find(
      (p) => p.name === 'vite:vue',
    )
    delete vuePlugin?.api?.options.devServer
  },
}

export default defineConfig({
  site: SITE,
  base: BASE,
  outDir: './.output',
  cacheDir: './.astro',
  build: { format: 'preserve', assets: 'assets' },
  prefetch: { prefetchAll: true, defaultStrategy: 'hover' },
  scopedStyleStrategy: 'class',
  markdown,
  integrations: [mdx(), vue({ features: { optionsAPI: false } })],
  vite: {
    plugins: [panda({ transform: true }), vueForProduction],
    build: { assetsInlineLimit: (file) => (/\.woff2?$/u.test(file) ? false : undefined) },
  },
})
