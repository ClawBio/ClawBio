---
description: 'ClawBio is an open project. Start here to contribute, report a vulnerability or follow releases.'
title: Community
pageClass: cb-home
sidebar: false
aside: false
outline: false
prev: false
next: false
sections: true
herd:
  hint: 'Choose a rex to see who it is, or tap the ground to feed them.'
  rex: '{name}, commits: {count}'
  profile: 'GitHub profile'
  eaten: 'Eaten by'
  meet: 'Meet a rex'
  feed: 'Drop a DNA snack'
  pause: 'Pause animations'
  play: 'Play animations'
  burst: 'Every rex ate a piece of a chromosome and grew. It wears off.'
  guest: '{name} the {kind}, hatched by you'
---

<script setup lang="ts">
import { defineAsyncComponent, hydrateOnIdle, hydrateOnVisible, ref } from 'vue'
import ContributorHerd from '../.vitepress/theme/components/ContributorHerd.vue'
import { DINOS } from '../.vitepress/theme/components/community/dinos.ts'
import { n } from '../.vitepress/data/home-facts.ts'
import { people, source } from '../.vitepress/data/people.ts'

// The parts below the first screen take over their HTML as they come near it, so the herd starts sooner.
// The egg does so at once when it remembers a rex, which joins the herd.
const remembers = (): boolean => {
  try {
    return localStorage.getItem('cb-rex') !== null
  } catch {
    return false
  }
}
const hydrate = hydrateOnVisible({ rootMargin: '300px' })
const EventTrail = defineAsyncComponent({ loader: () => import('../.vitepress/theme/components/EventTrail.vue'), hydrate })
const PixelCards = defineAsyncComponent({ loader: () => import('../.vitepress/theme/components/PixelCards.vue'), hydrate })
const RexCrowd = defineAsyncComponent({ loader: () => import('../.vitepress/theme/components/RexCrowd.vue'), hydrate })
const HatchRex = defineAsyncComponent({ loader: () => import('../.vitepress/theme/components/HatchRex.vue'), hydrate: (start, each) => (remembers() ? hydrateOnIdle() : hydrate)(start, each) })

const guest = ref()
const deck = (name: string): string => `/docs/presentations/${name}/index.html`
const colab = (name: string): string => `https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/${name}.ipynb`
const photo = (name: string): string => `/docs/assets/images/community/${name}.webp`

const trail = {
  play: 'Play the year',
  pause: 'Pause',
  online: 'This one was online',
  map: 'Map of the five cities: London, Madrid, Berlin, Cambridge in Massachusetts, and Doha. In London it moves close to Imperial, Westminster, King\'s and UCL',
  list: 'Events in 2026',
}
const events = [
  {
    date: '19 Mar 2026', short: 'Imperial', place: 'London', spot: 'Imperial', title: 'ClawBio Hackathon #1', venue: 'Imperial College London', image: photo('opening'),
    text: 'The first one. People from genomics, AI engineering, proteomics, diagnostics and epidemiology built skills in a single afternoon.',
    figure: '70+ people, 8 skills submitted',
    links: [{ text: 'Recording', href: 'https://www.youtube.com/watch?v=HofzUH7pmQM' }],
  },
  {
    date: '22 Apr 2026', short: 'Workshop', title: 'Agentic Genomics workshop', venue: 'Online, with Prof Segun Fatumo (QMUL)', image: photo('online'),
    text: 'Two hands-on sessions: variant interpretation, then GWAS.',
    figure: '743 registered',
    links: [{ text: 'Slides', href: deck('agentic-genomics-apr-2026') }, { text: 'Luma page', href: 'https://luma.com/vc98zeik' }],
  },
  {
    date: '23 Apr 2026', short: 'Westminster', place: 'London', spot: 'Westminster', title: 'AI Agents for Health', venue: 'University of Westminster', image: photo('westminster'),
    text: 'Hackathon #2. Three tracks and a TuringDB graph challenge on top.',
    figure: '85 attendees',
    links: [{ text: 'Slides', href: deck('hackathon-apr-2026') }, { text: 'Luma page', href: 'https://luma.com/8qtu0xaz' }],
  },
  {
    date: '20 May 2026', short: 'Madrid', place: 'Madrid', title: 'Hackathon ClawBio Madrid', venue: 'Madrid, in Spanish', image: photo('madrid'),
    text: 'New skills, agent workflows and equity audits with HEIM, the day before the Spanish congress of genomic medicine.',
    links: [{ text: 'Slides', href: deck('hackathon-madrid-mayo-2026') }, { text: 'Luma page', href: 'https://luma.com/3nsrnnuk' }],
  },
  {
    date: '18 Jun 2026', short: "King's", place: 'London', spot: "King's", title: "ClawBio Hackathon at King's", venue: "SGDP Centre, King's College London", image: photo('kings'),
    text: 'An afternoon from zero to an open pull request, with a live demo on an openly published genome.',
    links: [{ text: 'Slides', href: deck('kcl-hackathon-agentic-genomics-2026') }, { text: 'Luma page', href: 'https://luma.com/xevi225p' }],
  },
  {
    date: '24 Jun 2026', short: 'Webinar', title: 'Agentic Genomics in Practice', venue: 'Zoom, with Genomic Intelligence', image: photo('webinar'),
    text: 'Where the field stands, followed by live model demos.',
    figure: '230+ registered',
    links: [{ text: 'Slides', href: deck('agentic-genomics-gi-webinar-2026') }, { text: 'Luma page', href: 'https://luma.com/6mov0cxa' }],
  },
  {
    date: '5 Aug 2026', short: 'Kendall', place: 'Cambridge', title: 'ClawBio @ Kendall', venue: 'Cambridge, Massachusetts',
    text: 'An agentic biology networking event.',
    links: [{ text: 'Luma page', href: 'https://luma.com/plvedw0h' }],
  },
  {
    date: '18 Aug 2026', short: 'Berlin', place: 'Berlin', title: 'ClawBio + Nebius Hackathon', venue: 'Impact Hub Berlin', image: photo('berlin'),
    text: 'Three challenges on real data: a diagnostic odyssey, a cancer target you would defend, and whose genome a risk score fails.',
    links: [{ text: 'Slides', href: deck('agentic-genomics-berlin-2026') }],
  },
  {
    date: '14 Sep 2026', short: 'Crick talk', title: 'Crick AI Club talk', venue: 'Zoom, with the Francis Crick Institute', image: photo('crick'),
    text: 'Why validated skills are necessary but not sufficient.',
    links: [{ text: 'Recording', href: 'https://www.youtube.com/watch?v=k-oJZjFLWuU' }, { text: 'Slides', href: '/docs/presentations/crick-science-after-pipelines-2026/Crick-Science-After-Pipelines-Slides.pdf' }],
  },
  {
    date: '21 Sep 2026', short: 'UK DRI', place: 'London', spot: 'UCL', title: 'AI Skills Hackathon, UK DRI', venue: 'UCL, London', image: photo('ucl'),
    text: 'Two practical exercises: a PubMed briefing, and reading a differential expression table without fooling yourself.',
    links: [{ text: 'Slides', href: deck('ucl-uk-dri-hackathon-2026') }],
  },
  {
    date: '25 Sep 2026', short: 'Broad', place: 'Cambridge', title: 'Build your own genomic agent', venue: 'Broad Institute, Cambridge, Massachusetts', image: photo('broad'),
    text: 'One day spent on real genomic questions. PRSGuard was one of the winning projects.',
    links: [{ text: 'Luma page', href: 'https://luma.com/clawbio-broad-2026' }, { text: 'PRSGuard, now a skill', href: '/docs/skills/prs-applicability-gate' }],
  },
  {
    date: '5 and 6 Dec 2026', short: 'Doha', place: 'Doha', title: 'Agents for Precision Health', venue: 'Sidra Medicine, Doha', image: photo('doha'),
    text: 'Two days, and the first ClawBio hackathon in the Middle East.',
    figure: '232 registered in person, 95 online',
    links: [{ text: 'Opening talk', href: deck('doha-hackathon-2026') }, { text: 'Luma page', href: 'https://luma.com/clawbio-mzh0' }],
  },
]
const crowd = [
  { label: 'Researchers', count: 89, ink: 'green' },
  { label: 'Students and trainees', count: 47, ink: 'blue' },
  { label: 'Clinicians and clinical staff', count: 37, ink: 'rose' },
  { label: 'Engineers and industry', count: 30, ink: 'orange' },
  { label: 'PIs and leaders', count: 15, ink: 'violet' },
  { label: 'Other or not stated', count: 14 },
]
const workshops = [
  { art: 'dna', title: 'Variant interpretation', note: '27 Mar 2026', text: 'Annotate a real human genome and read its pharmacogenomic findings.', links: [{ text: 'Open in Colab', href: colab('tutorial-variant-interpretation') }] },
  { art: 'peaks', title: 'GWAS', note: '2 Apr 2026, about 30 min', text: 'Look up a variant across 9 databases, score polygenic risk and fine-map a region.', links: [{ text: 'Open in Colab', href: colab('tutorial-gwas-workshop') }] },
  { art: 'crowd', title: 'Variant interpretation and GWAS, live', note: '22 Apr 2026, online', text: 'Both sessions back to back, with Prof Segun Fatumo. 743 people registered.', links: [{ text: 'Slides', href: deck('agentic-genomics-apr-2026') }] },
  { art: 'fold', title: 'Build your first skill', note: "18 Jun 2026, King's College London", text: 'From nothing to an open pull request in one afternoon, with Cameron Lloyd.', links: [{ text: 'Slides', href: deck('kcl-hackathon-build-your-first-skill-2026') }, { text: 'Tutorial', href: '/docs/tutorials/build-a-skill' }] },
  { art: 'grid', title: 'RNA-seq: one useful, verifiable skill', note: '26 Sep 2026, about 60 min', text: 'Run a differential expression skill, check the evidence, then make it fail on purpose.', links: [{ text: 'Slides', href: deck('rnaseq-de-workshop') }] },
  { art: 'flask', title: 'A personal genome at 30x', note: '2026', text: 'Explore 3.7 million SNPs and 8,925 structural variants from one real person.', links: [{ text: 'Open in Colab', href: colab('workshop-30x-wgs') }] },
]
const built = [
  { title: 'PRSGuard', link: '/docs/skills/prs-applicability-gate', text: 'Decides whether a polygenic score may be shown for one person, and says why. One of the winning projects.', note: 'Boston, Sep 2026, by Rinat Rizvanov' },
  { title: 'PRS Abstain', link: '/docs/skills/prs-abstain', text: 'Withholds a risk percentile when ancestry or trait makes it uninterpretable.', note: 'Berlin, Aug 2026, by the Berlin hackathon team' },
  { title: 'PubMed Summariser', link: '/docs/skills/pubmed-summariser', text: 'A research briefing from a gene or disease name.', note: 'London, Mar 2026, by @emanueleriontino' },
  { title: 'Variant Annotation', link: '/docs/skills/variant-annotation', text: 'Annotates variants with ClinVar and gnomAD.', note: 'London, Mar 2026, by @toby-clark4' },
  { title: 'Protocols.io Bridge', link: '/docs/skills/protocols-io', text: 'Searches and retrieves lab protocols.', note: 'London, Mar 2026, by @camlloyd' },
  { title: 'Bioconductor Bridge', link: '/docs/skills/bioconductor-bridge', text: 'Finds the right Bioconductor package, with its docs.', note: 'London, Mar 2026, by @HDash' },
  { title: 'Clinical Trial Finder', link: '/docs/skills/clinical-trial-finder', text: 'Finds clinical trials, in several output formats.', note: 'London, Mar 2026, by @Duvet05' },
  { title: 'Skill Builder', link: '/docs/skills/skill-builder', text: 'Scaffolds a new ClawBio skill from a spec.', note: 'London, Mar 2026, by @thepigdestroyer' },
].map((skill, i) => ({ ...skill, dino: DINOS[i] }))
const github = (login: string): { text: string; href: string } => ({ text: 'GitHub', href: `https://github.com/${login}` })
const faces = [
  { title: 'Manuel Corpas', crown: true, text: 'Lead maintainer', links: [{ text: 'LinkedIn', href: 'https://www.linkedin.com/in/manuelcorpas', main: true }, { text: 'ORCID', href: 'https://orcid.org/0000-0002-4417-1018' }, github('manuelcorpas')] },
  { title: 'Cameron Lloyd', crown: true, text: 'Second maintainer', links: [{ text: 'ORCID', href: 'https://orcid.org/0000-0003-1055-2282' }, github('camlloyd')] },
  { title: 'Jay Moore', crown: true, text: 'Repository admin. Co-organised the first hackathon at Imperial', links: [github('jaymoore-research')] },
  { title: 'David de Lorenzo', text: 'NutriGx Advisor, the first community contribution', links: [github('drdaviddelorenzo')] },
  { title: 'Aviv Madar', text: 'Region fetchers for GWAS, eQTL and LD data', links: [github('madaraviv')] },
  { title: 'Nikolai Hecker', text: 'Archive fetchers. UK Dementia Research Institute', links: [github('heckern')] },
  { title: 'Yonghao Zhao', text: 'Single-cell skills and Diff Visualizer', links: [github('YonghaoZhao722')] },
  { title: 'Sooraj', text: 'VCF Annotator and Lit Synthesizer', links: [github('sooraj-codes')] },
  { title: 'Babajan Banaganapalli', text: 'BioQC', links: [github('Babajan-B')] },
  { title: 'Victoria Begley', text: 'RNA structurome wrapper. RNAcentral, EMBL-EBI', links: [github('Vicbeg')] },
  { title: 'Rinat Rizvanov', text: 'PRSGuard, from the Boston hackathon', links: [github('rinatrizvanov')] },
]
const hatchery = {
  name: 'Your name',
  placeholder: 'Ada',
  species: 'Species',
  colour: 'Colour',
  colours: { green: 'Green', amber: 'Amber', rose: 'Rose', blue: 'Blue', violet: 'Violet', orange: 'Orange' },
  hatch: 'Hatch it',
  waiting: 'Something is moving in there.',
  cracking: 'Crack.',
  born: '{name} the {kind} is in your herd.',
  see: 'Go and see',
  herd: '#every-rex-here-is-a-person',
  someone: 'Your rex',
  egg: 'An egg',
  shell: 'A {kind} standing in its broken shell',
}
</script>

<ContributorHerd :people="people" :labels="$frontmatter.herd" :guest="guest">

# Every rex here is a person

Together they built ClawBio. Say hello on Slack, meet us at a hackathon, or hatch your own and commit to join them.

[Join the Slack](https://clawbio.ai/join/slack/){.md-button .md-button--primary}
[Hatch your rex](#hatch){.md-button}

</ContributorHerd>

- **12** events in 2026
- **8** of them hackathons
- **5** cities
- **{{ n.contributors }}** contributors
- **{{ n.skills }}** skills in the library
  {.cb-numbers}

## One year, twelve events, five cities {#events}

Follow the rex from the first hackathon in London to the latest in Doha.

<EventTrail :stops="events" :labels="trail" />

No event is listed right now. New ones appear on the Luma calendar first.

[Follow ClawBio on Luma](https://luma.com/clawbio){.md-button .md-button--primary}
[See all events](https://clawbio.ai/events/){.md-button}

## Who turns up {#crowd}

232 people registered to be in the room in Doha. Here they are, one small rex each, grouped by job title. You don't have to be a programmer.

<RexCrowd :groups="crowd" />

Doha hackathon registrations on Luma, 4 Dec 2026, from [the opening talk](/presentations/doha-hackathon-2026/index.html). Another 95 registered online.

**At the first hackathon, people came from** Imperial College London, King's College London, The Crick Institute, UCL, QMUL, University of Westminster, Brunel University, PUCP Peru, FinalDose.ai, Canos.ai, Vivid-Dx, Flow.bio, FLock.io, Valink Tx and Inforcer.

- ![A large group standing in front of a wall of screens at the Boston hackathon](/assets/images/community/boston.webp) Boston, September 2026
- ![A group photo in front of a wood-panelled wall, with one person lying across the floor](/assets/images/community/london.webp) London, 2026
- ![People with laptops by tall windows at sunset](/assets/images/community/breakout.webp) Breakout hacking over White City
- ![A circle of people working on laptops](/assets/images/community/build.webp) Build time at Imperial
  {.cb-photos}

## Previous workshops you can still take {#workshops}

The slides and notebooks stay up. The Colab ones run in your browser, with nothing to install.

<PixelCards :cards="workshops" layout="poster" />

## What people built {#work}

A hackathon project can end up in the library, where any agent can call it. These did.

<PixelCards :cards="built" layout="row" />

- **UK AI Agent Hackathon 2026** ClawBio won the biggest prize
- **AI London hackathon, March 2026** Genomebook took 3rd place
- **Cell Genomics, 2026** [Agentic genomics: from pipeline automation to autonomous validation](https://doi.org/10.1016/j.xgen.2026.101305)
  {.cb-wins}

## Meet the people {#people}

Crowns mark the three who run the project. The others here have a skill in the library with their name on it.

<PixelCards :cards="faces" layout="portrait" />

The herd at the top is GitHub's list of contributors ({{ source }}), with the AI accounts left out.

## Hatch your rex {#hatch}

Give it a name, pick a species and a colour, and it joins the herd in your browser.

<HatchRex :labels="hatchery" @hatched="guest = $event">

[Commit on GitHub to join for real](https://github.com/ClawBio/ClawBio){.md-button .md-button--primary}

</HatchRex>

To be part of it for everyone, make your first commit on GitHub: the [contributing guide](/contributing/) shows how. Once your pull request is merged, a rex with your GitHub name joins the herd.

The docs also cover how ClawBio is run: [governance](./governance), [maintainers](./maintainers), the [security policy](/reference/security) and the [changelog](https://github.com/ClawBio/ClawBio/blob/main/CHANGELOG.md).

## Come and say hello {#slack .cb-call}

Contributors, skill authors and the people running the hackathons are in one workspace. Ask a question, share a skill or find a team. Here is a first message, if you want one.

```text-vue
Hi all, I'm {{ guest ? guest.name : '...' }}.
{{ guest ? `I just hatched a ${guest.dino.name} on the community page.` : 'I found you on the community page.' }}
I'd like to work on ...
```

[Join the Slack](https://clawbio.ai/join/slack/){.md-button .md-button--primary}
