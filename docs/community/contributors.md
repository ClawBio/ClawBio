---
title: Contributors
description: Everyone who has committed to ClawBio on GitHub, with their contribution counts.
herd:
  hint: 'Every rex is a contributor. Choose one to say hello, or tap the ground to feed them.'
  rex: '{name}, commits: {count}'
  profile: 'GitHub profile'
  eaten: 'Eaten by'
  meet: 'Meet a rex'
  feed: 'Drop a DNA snack'
  pause: 'Pause animations'
  play: 'Play animations'
  burst: 'Every rex ate a piece of a chromosome and grew. It wears off.'
race:
  again: 'Race again'
  commits: 'commits: {count}'
---

<script setup lang="ts">
import { data } from '../.vitepress/data/contributors.data.ts'
import { data as live } from '../.vitepress/data/site-facts.data.ts'
import { people } from '../.vitepress/data/people.ts'
import ContributorHerd from '../.vitepress/theme/components/ContributorHerd.vue'
import ContributorRace from '../.vitepress/theme/components/ContributorRace.vue'
import { VPFeatures } from 'vitepress/theme-without-fonts'

const total = data.contributors.reduce((sum, c) => sum + c.contributions, 0)
// Each contributor as a VitePress feature card: avatar, login, commit count, linked to GitHub.
const members = data.contributors.map((c) => ({
  icon: { src: `${c.avatar_url}?s=96`, alt: '', width: 48, height: 48, loading: 'lazy' },
  title: c.login,
  details: `${c.contributions.toLocaleString('en-GB')} ${c.contributions === 1 ? 'commit' : 'commits'}`,
  link: c.html_url,
}))
</script>

# Contributors

ClawBio is built by **{{ live.contributors }} people** with
**{{ total.toLocaleString('en-GB') }} commits** between them.

<ContributorHerd :people="people" :labels="$frontmatter.herd" />

## The commit race

The top ten contributors. Crowns mark the people who run the project.

<ContributorRace :people="people.slice(0, 10)" :labels="$frontmatter.race" />

## Everyone

Each card links to the contributor's GitHub profile; the count is commits on the default branch, as
GitHub counts them.

<VPFeatures :features="members" />

List from the GitHub REST API (`/repos/ClawBio/ClawBio/contributors`),
read when the site is built ({{ data.source }}). Bots are left out.
