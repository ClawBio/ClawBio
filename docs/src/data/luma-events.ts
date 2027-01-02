import { lumaData, lumaEntries, lumaOrSaved } from './luma.ts'
import type { LumaEntry } from './luma.ts'
import saved from './luma-events.json' with { type: 'json' }

const PUBLIC_CALENDAR_FEED = 'https://api.luma.com/ics/get?entity=calendar&id=cal-xzk3ettCgNE2wvZ'

const entries: LumaEntry[] = saved.entries
const now = new Date()

async function live(): Promise<LumaEntry[]> {
  const res = await fetch(PUBLIC_CALENDAR_FEED, { signal: AbortSignal.timeout(15_000) })
  if (!res.ok) {
    throw new Error(`Luma feed answered ${String(res.status)}`)
  }
  return lumaEntries(await res.text())
}

function warnOnActionsRun(reason: string): void {
  console.warn(`::warning::[luma] ${reason}; using the saved events`)
}

export const luma =
  process.env['SITE_LIVE_NUMBERS'] === '0'
    ? lumaData(entries, now)
    : await lumaOrSaved(entries, live, now, warnOnActionsRun)
