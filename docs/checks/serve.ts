import { BASE, serve } from './lib.ts'

const { origin } = await serve(Number(process.env['PORT'] ?? 4173))
console.log(`Serving the site at ${origin}${BASE}`)
