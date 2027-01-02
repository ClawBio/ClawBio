import process from 'node:process'
import { getViteConfig } from 'astro/config'

process.env['SITE_LIVE_NUMBERS'] = '0'

export default getViteConfig({ test: { include: ['tests/**/*.test.ts'] } } as Parameters<typeof getViteConfig>[0])
