// Serves the built site (.vitepress/dist) the way GitHub Pages does: the root pages at the root,
// beside the repository files the deploy stages, and the docs under DOCS_BASE (default /docs/),
// with clean URLs.
//   npm run serve:dist            (PORT=4173 by default)
import { BASE, HOME_BASE, serve } from './lib.ts'

const { origin } = await serve(Number(process.env['PORT'] ?? 4173))
console.log(`Serving the root pages at ${origin}${HOME_BASE} and the docs at ${origin}${BASE}`)
