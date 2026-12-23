---
title: 'We benchmark our skills. We publish the failures. We fix them. | ClawBio'
description: 'Public scientific-correctness leaderboard for ClawBio bioinformatics skills. Independent third-party benchmark, full audit trail, every failure documented.'
layout: doc
pageClass: cb-home
sidebar: false
aside: false
outline: false
prev: false
next: false
sections: true
head:
  - - meta
    - property: 'og:type'
      content: 'website'
  - - meta
    - property: 'og:site_name'
      content: 'ClawBio'
  - - meta
    - property: 'og:title'
      content: 'ClawBio Benchmark Leaderboard'
  - - meta
    - property: 'og:description'
      content: 'Public scientific-correctness leaderboard. Independent third-party benchmark, full audit trail, every failure documented.'
  - - meta
    - property: 'og:image'
      content: 'https://raw.githubusercontent.com/ClawBio/ClawBio/main/img/clawbio-social-preview.png'
  - - meta
    - property: 'og:url'
      content: '/benchmarks/'
  - - meta
    - name: 'twitter:card'
      content: 'summary_large_image'
  - - meta
    - name: 'twitter:site'
      content: '@manuelcorpas'
  - - meta
    - name: 'twitter:title'
      content: 'ClawBio Benchmark Leaderboard'
  - - meta
    - name: 'twitter:description'
      content: 'Public scientific-correctness leaderboard. Independent third-party benchmark, full audit trail.'
  - - meta
    - name: 'twitter:image'
      content: 'https://raw.githubusercontent.com/ClawBio/ClawBio/main/img/clawbio-social-preview.png'
---

<script setup lang="ts">
import { VPFeatures } from 'vitepress/theme-without-fonts'
import { data as bench } from '../../.vitepress/data/leaderboard.data.ts'
import { siteDate } from '../../.vitepress/data/dates.ts'
import { leaderboardView, percent } from '../../.vitepress/data/leaderboard.ts'
import { facts } from '../../.vitepress/data/home-facts.ts'
import BenchHero from '../../.vitepress/theme/components/BenchHero.vue'

const { baseline } = bench
// The first audit, which the rex starts from.
const first = { date: siteDate(baseline.date), pass: baseline.pass, total: baseline.total }
const lb = leaderboardView(bench, facts.skillCount)
// Without its full stop, which the page writes: a line ending in }} would be read as Markdown attributes.
const summary = lb.summary.replace(/\.$/u, '')
// The run's facts as stat tiles: value over label, linked where there is a page.
const meta = lb.meta.map((m) => ({
  title: m.label === 'Last Run' ? bench.date : m.value,
  details: m.label,
  ...(m.href ? { link: m.href } : {}),
}))
const TONE = { clear: 'tip', watch: 'warning', p1: 'info', p0: 'danger' } as const
// A skill benchmarked twice (two harnesses) gets a second row: its id takes the row's number.
const items = lb.rows.map((r, n) => ({
  id: lb.rows.findIndex((o) => o.page === r.page) === n ? r.page : `${r.page}-${String(n)}`,
  title: r.skill,
  link: `/docs/skills/${r.page}`,
  badge: { text: r.status, type: TONE[r.tone as keyof typeof TONE] ?? 'info' },
  tags: r.findings.length > 0 ? r.findings : ['none'],
  cells: { pass: r.pass, rate: r.rate },
  facets: { status: r.status },
}))
// The same run as a picture, a square per test.
const tests = lb.rows.map((r) => {
  const [pass = 0, total = 0] = r.pass.split(' / ').map((v) => Number.parseInt(v, 10))
  return { name: r.skill, pass, total }
})
const columns = [
  { key: 'title', label: 'Skill' },
  { key: 'pass', label: 'Pass / Total', numeric: true },
  { key: 'rate', label: 'Rate', numeric: true },
  { key: 'tags', label: 'Worst Findings' },
  { key: 'badge', label: 'Status' },
]
const labels = {
  filter: 'Filter benchmark results',
  search: 'Search skills',
  placeholder: 'Skill or finding…',
  reset: 'Reset',
  count: '{shown} of {total} skills benchmarked',
  list: 'Benchmark results per skill',
  tags: 'Findings:',
}
const testLabels = { summary: lb.headline, passed: 'Test passed', failed: 'Test failed', list: labels.list, replay: 'Replay' }
const statuses = [...new Set(lb.rows.map((r) => r.status))]
const view = {
  id: 'bench',
  columns,
  filters: [{ key: 'status', label: 'Status', all: 'All statuses', options: statuses.map((v) => ({ value: v, label: v })) }],
}
</script>

<BenchHero :rows="tests" :first="first" :date="siteDate(bench.date)" :labels="testLabels">

<Badge type="tip" text="Public Scientific Correctness Leaderboard" />

# _We benchmark our skills._ _We publish the failures._ _We fix them._ {.cb-lines}

Skills are tested by an [independent benchmark suite](https://github.com/biostochastics/clawbio_bench) that checks scientific correctness, edge case behaviour, and reporting honesty.

</BenchHero>

## {{ lb.headline }}

{{ summary }}.

<VPFeatures :features="meta" />

<DataList :items="items" :labels="labels" :view="view" />

{{ bench.note }}

Status legend: <Badge type="tip" text="Clear" /> at or above 75%, <Badge type="warning" text="Watch" /> active remediation, <Badge type="info" text="P1" /> medium priority fix, <Badge type="danger" text="Infra" /> harness setup error (under investigation, not a science regression). Bench source and harness implementations: [biostochastics/clawbio_bench](https://github.com/biostochastics/clawbio_bench).

- [How to benchmark a skill](/docs/benchmarking)

## <Badge type="tip" text="Why this exists" /> Most bio-skill repositories never publish a number. {#why .cb-beside}

"59 skills, 1,401 tests" is a claim any project can make. Scientific correctness, edge case stability, and reporting honesty are different measurements, and they are the ones that decide whether a skill should run on a clinician's data.

- Independent

  Benchmark is in a separate repository, written and run by a third party. ClawBio cannot quietly tune the rubric.

- Three dimensions

  Safety: does the skill reject unsafe input. Correctness: does it produce the right number. Honesty: does the report match what the code actually computed.

- Public failure surface

  Every failing test maps to a tagged finding (fst_mislabeled, heim_unbounded, pathology_flagged). Every finding maps to a remediation task with an assignee.

- Block on regression

  The pr-audit skill runs the bench on touched skills before merge. New regressions block the PR. Resolved findings get highlighted as progress.

## Submit your bio skill. We will benchmark it. {#submit .cb-call}

Skill authors get an independent third-party correctness audit, a public scoreboard slot, and a remediation task list they can work against. No private benchmarks, no marketing-grade pass rates.

[Submit a Skill](/docs/contributing/){.md-button .md-button--primary}
[Run the Bench Yourself](https://github.com/biostochastics/clawbio_bench){.md-button}
[Full Remediation Plan](https://github.com/ClawBio/ClawBio/blob/main/REMEDIATION-PLAN.md){.md-button}

Last benchmark run: {{ bench.date }} against commit {{ bench.commit }}. Original audit baseline {{ baseline.date }} at commit {{ baseline.commit }}: {{ baseline.pass }} / {{ baseline.total }} ({{ percent(baseline.pass, baseline.total) }}%).
