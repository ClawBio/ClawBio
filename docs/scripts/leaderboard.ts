import { readFileSync, writeFileSync } from 'node:fs'
import path from 'node:path'
import process from 'node:process'
import { fromAggregate, totals } from '../src/data/leaderboard.ts'
import type { AggregateReport, BenchData } from '../src/data/leaderboard.ts'

const [aggregate, out] = process.argv.slice(2)
if (aggregate === undefined || out === undefined) {
  console.error('usage: node docs/scripts/leaderboard.ts <aggregate_report.json> <leaderboard.json>')
  process.exit(2)
}

const previous = JSON.parse(readFileSync(out, 'utf8')) as BenchData
const next = fromAggregate(JSON.parse(readFileSync(aggregate, 'utf8')) as AggregateReport, previous)
const text = `${JSON.stringify(next, null, 2)}\n`
if (text === readFileSync(out, 'utf8')) {
  process.stdout.write(`${path.basename(out)} unchanged\n`)
} else {
  writeFileSync(out, text)
  const sum = totals(next)
  process.stdout.write(`${path.basename(out)} written: ${String(sum.pass)}/${String(sum.total)} (${sum.rate}%)\n`)
}
