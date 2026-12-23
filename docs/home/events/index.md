---
title: Build agentic bioinformatics with us | ClawBio
description: Join ClawBio hackathons, workshops and meetups. Follow the Luma calendar to register, and see past events, photos and recordings.
sections: true
motion: { pause: Pause animations, play: Play animations }
photo:
  src: /events/hall.webp
  alt: A full room listening to the opening talk at a ClawBio hackathon
  width: 960
  height: 720
# The band under the first screen when no event is coming. The next event comes from Luma (.vitepress/data/luma.ts), and the
# band turns into its ticket.
next:
  title: No event is open for registration right now
  text: Follow the calendar on Luma to hear about the next one.
  links:
    - { text: Open the Luma calendar, href: 'https://luma.com/clawbio' }
ticket: { register: Register on Luma, details: See it on Luma, online: Online }
wall:
  show: Show
  all: All
  kinds: { hackathon: Hackathons, online: Online, meetup: Meetups }
  guests: '{count} guests on Luma'
  page: Event page
  online: Online
  more: { text: See the calendar on Luma, href: 'https://luma.com/clawbio' }
# What the page adds to past events. `luma` is the end of the event's Luma address: its title, date and place come from
# Luma, unless written here. An event on Luma that is not listed here gets a plain card. One that is not on Luma is
# written in full, with `starts` to place it. The newest is shown large.
events:
  - luma: clawbio-mzh0
    kind: hackathon
    place: Sidra Medicine, Education City, Doha
    guests: 240
    poster: { word: Doha, dino: rex, photo: /events/field.webp }
    links:
      - { text: Online stream page, href: 'https://luma.com/clawbio-doha-online' }
      - { text: Opening talk slides, href: /docs/presentations/doha-hackathon-2026/index.html }
      - { text: Keynote slides, href: /docs/presentations/doha-hackathon-keynote-2026/index.html }
  - luma: clawbio-broad-2026
    kind: hackathon
    place: Broad Institute, Cambridge MA
    poster: { photo: /events/boston.webp }
  - kind: hackathon
    starts: '2026-09-21'
    date: 21 Sep 2026
    title: 'ClawBio AI Skills Hackathon: UK DRI at UCL'
    place: UCL, London
    poster: { word: UCL, dino: trike29, ink: bright }
    links:
      - { text: Slides, href: /docs/presentations/ucl-uk-dri-hackathon-2026/index.html }
  - luma: clawbio-7ibq
    kind: online
    place: Crick AI Club, on Zoom
    guests: 109
    poster: { word: Crick, dino: para36, ink: pale }
    links:
      - { text: Video, href: 'https://www.youtube.com/watch?v=k-oJZjFLWuU' }
      - {
          text: Slides,
          href: /docs/presentations/crick-science-after-pipelines-2026/Crick-Science-After-Pipelines-Slides.pdf,
        }
  - luma: clawbio-q8pw
    kind: hackathon
    place: Impact Hub Berlin
    guests: 123
    poster: { photo: /docs/hackathon/berlin/img/berlin-cover.webp }
    links:
      - { text: Slides, href: /docs/presentations/agentic-genomics-berlin-2026/index.html }
  - luma: plvedw0h
    kind: meetup
    place: Catalyst Restaurant, Cambridge MA
    guests: 55
    poster: { word: Kendall, dino: carno24, ink: deep }
  - luma: 6mov0cxa
    kind: online
    place: On Zoom
    guests: 269
    poster: { word: Online, dino: anky39, ink: plain }
    links:
      - { text: Slides, href: /docs/presentations/agentic-genomics-gi-webinar-2026/index.html }
  - luma: xevi225p
    kind: hackathon
    place: SGDP Centre, King's College London
    guests: 148
    poster: { word: "King's", dino: spino26, ink: bright }
    links:
      - { text: Slides, href: /docs/presentations/kcl-hackathon-agentic-genomics-2026/index.html }
  - luma: 3nsrnnuk
    kind: hackathon
    title: 'Hackathon ClawBio Madrid: Agentes de IA para Salud y Genómica'
    lang: es
    place: C. de Asura, 90, Madrid
    guests: 54
    poster: { word: Madrid, dino: allo17, ink: pale }
    links:
      - { text: Slides, href: /docs/presentations/hackathon-madrid-mayo-2026/index.html }
  - luma: 8qtu0xaz
    kind: hackathon
    place: University of Westminster, London
    guests: 102
    poster: { word: London, dino: upright24, ink: deep }
    links:
      - { text: Slides, href: /docs/presentations/hackathon-apr-2026/index.html }
  - luma: vc98zeik
    kind: online
    place: On Microsoft Teams
    guests: 811
    poster: { word: Online, dino: raptor22 }
    links:
      - { text: Slides, href: /docs/presentations/agentic-genomics-apr-2026/index.html }
  - luma: kolhdoi9
    kind: hackathon
    place: Sir Michael Uren Hub, Imperial College London
    guests: 108
    poster: { photo: /events/cover.webp }
    links:
      - { text: Recording, href: 'https://www.youtube.com/watch?v=HofzUH7pmQM' }
      - { text: Photos, href: '#imperial' }
cards_steps:
  - title: Setup
    icon: 10 min
    details: Clone repo, install dependencies, run a demo.
    link: /docs/tutorials/build-a-skill#hackathon-setup
  - title: Your first skill
    icon: 20 min
    details: Scaffold a skill, write SKILL.md, add demo data.
    link: /docs/tutorials/build-a-skill
  - title: Add Python
    icon: 20 min
    details: Implement the skill logic with a CLI endpoint.
    link: /docs/tutorials/build-a-skill#add-python-implementation
  - title: Test and submit
    icon: 10 min
    details: Validate, test, open a PR.
    link: /docs/tutorials/build-a-skill#test-and-submit
---

<script setup lang="ts">
import { VPButton, VPFeatures } from 'vitepress/theme-without-fonts'
import EventHero from '../../.vitepress/theme/components/EventHero.vue'
import EventWall from '../../.vitepress/theme/components/EventWall.vue'
import { nextEvent, wallEvents } from '../../.vitepress/theme/components/events/from-luma.ts'
import { data as luma } from '../../.vitepress/data/luma-events.data.ts'
</script>

<EventHero :photo="$frontmatter.photo" :next="nextEvent(luma, $frontmatter.next, $frontmatter.ticket)" :labels="$frontmatter.motion">

# Build agentic bioinformatics with us

Follow the official calendar to join hackathons, workshops and meetups where the community builds, tests and extends the platform.

[Follow ClawBio on Luma](https://luma.com/clawbio){.md-button .md-button--primary}
[Join the Slack](https://clawbio.ai/join/slack/){.md-button}

</EventHero>

## Past events {#past}

<EventWall :events="wallEvents($frontmatter.events, luma, $frontmatter.wall)" :labels="$frontmatter.wall" />

## Hackathon #1: Imperial College London {#imperial .cb-reel}

Our first hackathon brought together 70+ participants from across genomics, AI engineering, proteomics, clinical diagnostics, and epidemiology.

[Watch the recording](https://www.youtube.com/watch?v=HofzUH7pmQM){.md-button}

- ![Manuel Corpas and Jay Moore presenting](/docs/hackathon/img/img2.jpg){ width="1200" height="900" loading="lazy" }

  **Manuel Corpas and Jay Moore** introduce ClawBio and the docs.clawbio.ai hackathon guide.

- ![The guided tutorial](/docs/hackathon/img/img4.jpg){ width="900" height="1200" loading="lazy" }

  **Guided tutorial.** Walking through agentic tools and skill building, step by step.

- ![People building skills on their laptops](/docs/hackathon/img/img7.jpg){ width="1200" height="900" loading="lazy" }

  **Build time.** Laptops open, skills taking shape across all five tracks.

- ![The breakout area](/docs/hackathon/img/img5.jpg){ width="900" height="1200" loading="lazy" }

  **Breakout hacking** with sunset views over White City.

- ![Jay Moore](/docs/hackathon/img/img6.jpg){ width="900" height="1200" loading="lazy" }

  **Jay Moore** (Imperial) between mentoring rounds.

- ![Group photo](/docs/hackathon/img/img3.jpg){ width="1200" height="900" loading="lazy" }

  **Group photo** at the end of the day.
  {tabindex="0" aria-label="Photos from the day"}

| Registrants | Attended | Skill PRs submitted | Tracks |
| ----------- | -------- | ------------------- | ------ |
| 99+         | 70+      | 8                   | 5      |

## Hackathon guide {#guide .cb-steps}

Most participants submit their first skill in 90 to 120 minutes. First-time Git or GitHub users should allow extra time; helpers will be available throughout.

<VPFeatures :features="$frontmatter.cards_steps" />

## Workshops {#workshops .cb-beside}

Run them in your own time.

- [Build one useful, verifiable skill](/docs/presentations/rnaseq-de-workshop/index.html)

  Slides. Intermediate, about 60 minutes.

- [Agentic variant interpretation](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/tutorial-variant-interpretation.ipynb)

  In Google Colab, no prior experience required.

- [GWAS workshop](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/tutorial-gwas-workshop.ipynb)

  Intermediate, about 30 minutes, in Google Colab.

- [Exploring a personal genome at 30x depth](https://colab.research.google.com/github/ClawBio/ClawBio/blob/main/docs/workshop-30x-wgs.ipynb)

  In Google Colab, no installation required.

## Recordings {#recordings .cb-beside}

Talks and hackathon sessions on YouTube.

- [El Laboratorio de Genómica Agéntica en Sidra](https://www.youtube.com/watch?v=tAQv1UeLslQ)

  14 Nov 2026, DNA Institute webinar, in Spanish. [Slides](/docs/presentations/latam-genomica-agentica-2026/Genomica-Agentica-Sidra-LatAm-2026.pdf)

- [Compounding Neglect: How AI Widens the Equity Gap in Psychiatric Genomics, and How We Close It](https://www.youtube.com/watch?v=Ua1cfKElPp8)

  1 Oct 2026, World Congress of Psychiatric Genetics, Glasgow. [Slides](/docs/presentations/wcpg-compounding-neglect-2026/WCPG-2026-Compounding-Neglect-Slides.pdf)

- [Validated skills are necessary but not sufficient for trustworthy agentic genomics](https://www.youtube.com/watch?v=k-oJZjFLWuU)

  14 Sep 2026, Crick AI Club. [Slides](/docs/presentations/crick-science-after-pipelines-2026/Crick-Science-After-Pipelines-Slides.pdf)

- [Agentic genomics: Your science, made executable](https://www.youtube.com/watch?v=ZFKgqE7Ku8Y)

  7 Sep 2026, University of Salerno. [Slides](/docs/presentations/salerno-agentic-genomics-2026/Salerno-Agentic-Genomics-Slides.pdf)

- [ClawBio Hackathon #1: Agentic Genomics](https://www.youtube.com/watch?v=HofzUH7pmQM)

  19 Mar 2026, Imperial College London.

## Want to host a ClawBio hackathon at your institution? {#host .cb-host .dark}

[Open an issue](https://github.com/ClawBio/ClawBio/issues){.md-button}
