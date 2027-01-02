# ClawBio docs site

This folder holds the source of [clawbio.ai](https://clawbio.ai), the website of ClawBio. ClawBio is an open-source
library of bioinformatics "skills": instructions and Python code that let an AI agent run a genomics analysis on your
own computer. The [README of the repository](../README.md) introduces the project itself. This one is for people who
want to change the website: fix a sentence, add a page, or work on its design or code.

The website has the home page, the documentation (under `/docs/`), a page for every skill, and pages for events,
benchmarks and the community. Most of it is written in Markdown. [Astro](https://astro.build), a website builder, turns
the Markdown into plain HTML pages.

## See the site on your computer

You need [Git](https://git-scm.com) and [Node.js](https://nodejs.org) 22.18 or newer, which includes the `npm` command.
In a terminal:

```sh
git clone https://github.com/ClawBio/ClawBio.git
cd ClawBio/docs
npm ci          # downloads the tools that the site uses
npm run dev     # starts the site on your computer
```

Open <http://localhost:4321>. When you save a file, the page in the browser changes with it. Stop the server with
<kbd>Ctrl</kbd>+<kbd>C</kbd>. The search box only finds pages in a finished build (see "Build the whole site").

All commands on this page run in the `docs` folder.

## Change or add a page

Find the file behind the address of the page:

| Address on clawbio.ai                                    | File to edit                                                                                     |
| -------------------------------------------------------- | ------------------------------------------------------------------------------------------------ |
| `/docs/usage` (and other pages under `/docs/`)           | `docs/usage.md`: the path is the same as the address. Some files end in `.mdx`                   |
| `/` (the home page), `/benchmarks/`, `/events/`          | `docs/home/index.mdx`, `docs/home/benchmarks/index.mdx`, `docs/home/events/index.mdx`            |
| `/docs/skills/<name>`                                    | `skills/<name>/SKILL.md`, and the guide in `docs/src/parts/skill-guides/<name>.md` if it has one |
| `/docs/contributing/`, the security and governance pages | `CONTRIBUTING.md`, `SECURITY.md`, `GOVERNANCE.md` and `MAINTAINERS.md`, next to `docs/`          |
| `/docs/assets/…`                                         | the file in `docs/public/docs/assets/`, which is published as it is                              |

An `.mdx` file is Markdown that can also hold components, such as a chart, or a number that is read when the site is
built, such as the count of skills.

**To add a page**, create a Markdown file here that starts with a heading, for example `my-page.md`:

```md
---
description: One sentence for search engines, of 20 to 200 characters.
---

# My page

The text of the page.
```

Then add its address, `/docs/my-page`, to the menu in `src/nav.ts`. The build stops if the menu names a
page that does not exist. The part between the `---` marks is optional. `src/front-matter.ts` lists what can be in it.

**To move or remove a page**, add its old address to `redirects.json`, so that old links still work.

**To link to another page**, write the path of its file, as you would for GitHub: `architecture.md` or
`../skills/gwas-prs/SKILL.md`. The build turns it into the address of the page, or into a link to GitHub if the site has
no page for that file.

**To add a past event**, write it in two places. A photo for it goes in `public/`.

1. The Events page: under `events:` at the top of `home/events/index.mdx`. If the event is on the ClawBio calendar on
   Luma, its `luma` value is the last part of its Luma address, and the date and title come from there. If it is not,
   write them here yourself.
2. The Community page: in the list `events` in `src/data/community.ts`, with `hackathon: true` if it was one. The page
   counts the events, the hackathons and the cities from this list. A new city also needs a place on the map, in
   `src/components/community/trail-map.ts`.

**To change the prompt that installs ClawBio**, edit `src/parts/install-prompt.txt`. The home page shows it in two places.

**To change a Mermaid diagram**, change its text and its picture in `src/diagrams/`. The site shows the picture, and the
text below it. You can draw the new picture on [mermaid.live](https://mermaid.live) and save it as SVG. Then use the
colour names of the old picture in it, so that it fits both themes.

**To change the invitation link of the Slack chat**, edit the `/join/slack/` line in `redirects.json`.

A few Markdown files here are notes for the people who work on the site, and are not published, like this one. `PAGES`
in `src/site.ts` lists them.

## Check your change

The browser tests need a copy of Chromium. Download it once:

```sh
npx playwright install chromium
```

| Command               | What it does                                                                                                                                                                                                                                                                                                                                                                                                                |
| --------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `npm run build:quick` | Builds the whole site, without testing it                                                                                                                                                                                                                                                                                                                                                                                   |
| `npm run preview`     | Serves the site that you built, at <http://127.0.0.1:4173>                                                                                                                                                                                                                                                                                                                                                                  |
| `npm run build`       | Builds the site, then checks its links, old addresses, file sizes, accessibility and controls                                                                                                                                                                                                                                                                                                                               |
| `npm run lint`        | Checks the layout of the code with [Prettier](https://prettier.io), and the code and the styles with ESLint and the rules of Panda: no broken rule is allowed, a comment cannot switch a rule off, and a colour or size that is not named in `tokens.ts` is an error. Then [Fallow](https://fallow.tools) looks for files, components, exports and packages that nothing uses, imports that go in a circle, and copied code |
| `npm run format`      | Lays the code out the way `npm run lint` wants it                                                                                                                                                                                                                                                                                                                                                                           |
| `npm run typecheck`   | Checks the types in the code, with `astro check` for `.astro` and `.ts` files and `vue-tsc` for `.vue` files, and that no style takes a value without a name                                                                                                                                                                                                                                                                |
| `npm test`            | Runs the unit tests: the GitHub numbers, the events, the benchmark results, the commands in the docs, that a `SKILL.md` cannot run a script on the site, that no template switches the type checker off, and that no token, condition or style of a component is left unused                                                                                                                                                |

An image can be at most 200 KB, and any other file 500 KB. GitHub runs these checks again on every pull request that changes
the site, with two slower ones described under [Accessibility](#accessibility).

## Where things are

| Folder or file              | What is in it                                                                                                                                                                                                        |
| --------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `*.md`, `*.mdx` and folders | The documentation: `tutorials/`, `reference/`, `community/`, `deployment/` and others                                                                                                                                |
| `home/`                     | The pages outside `/docs/`: the home page, benchmarks, events, releases and slides                                                                                                                                   |
| `public/`                   | Images, videos and other files that are published as they are                                                                                                                                                        |
| `redirects.json`            | Old addresses, and where each one leads now                                                                                                                                                                          |
| `src/nav.ts`                | The menus                                                                                                                                                                                                            |
| `src/components/`           | The building blocks of the pages, in the folders listed below                                                                                                                                                        |
| `src/layouts/`              | The frame around every page. `Page.astro` puts it together from the top bar, the sidebar, the phone menus, the list of headings, the links at the end of a page, the footer and the search box, each in its own file |
| `src/styles/`               | The styles that the whole site shares. `tokens.ts` holds every colour, size and space                                                                                                                                |
| `src/scripts/`              | The code that runs the menus, the search and the tabs in the browser                                                                                                                                                 |
| `src/data/`                 | The code that reads the skills, the GitHub numbers and the events. Also the longer lists of text for the pages: `home.ts`, `community.ts`, `benchmarks.ts` and the examples on the skill pages in `skill-demos.json` |
| `src/diagrams/`             | The pictures of the Mermaid diagrams in the documentation, one for each page that has one                                                                                                                            |
| `src/parts/`                | Pieces of text that a page puts between its own, such as the guide of a skill and the install prompt                                                                                                                 |
| `src/markdown/`             | What the site adds to Markdown: tabs, buttons, sections, links and the text of files from outside `docs/`                                                                                                            |
| `src/pages/`                | The addresses of the site. Almost every page is made by `[...page].astro` from a Markdown file, so there is one file here for many pages                                                                             |
| `src/icons/`                | The icons that are not from Phosphor                                                                                                                                                                                 |
| `tests/`, `checks/`         | Unit tests, and the checks that run on the built site                                                                                                                                                                |

The components are in one folder for each part of the site:

| Folder in `src/components/` | What it draws                                                                                                          |
| --------------------------- | ---------------------------------------------------------------------------------------------------------------------- |
| `home/`                     | The parts of the home page: the helix, the install command and the scrolling story                                     |
| `community/`                | The parts of the Community page, some of them also on the home page. `herd/` moves and feeds the dinosaurs in the herd |
| `events/`, `benchmarks/`    | The top of the Events and Benchmarks pages, and the wall of past events                                                |
| `skills/`                   | The map of the skills, and the demo on each skill page. `visuals/` draws the results in a demo                         |
| `list/`                     | The lists with filters on the Skills and Benchmarks pages                                                              |
| `tutorials/`                | The setup videos                                                                                                       |
| `deck/`                     | The workshop slides                                                                                                    |
| `shared/`                   | What more than one folder uses. `dinos.ts` has the drawings of the dinosaurs, and `PixelRex.vue` shows one             |

Imports go one way, so a change in one folder does not come back around. Pages use the layouts, and
both use the data and the components. A component says what shape its data has, and `src/data/` follows it.

## Work on the design

A part of a page that never changes is an Astro component (`.astro`), which becomes plain HTML. A part that reacts to
the reader, such as a list with filters, is a [Vue](https://vuejs.org) component (`.vue`). Its code is loaded only on
the pages that use it.

The site is dark by default and has a light theme. All its colours and sizes are in `src/styles/tokens.ts`.

### Where a style goes

The styles are written in TypeScript with [Panda CSS](https://panda-css.com). Panda reads them when the site is built
and turns them into one CSS file, so nothing of it runs in the browser.

Each component holds its own styles, in the object `styles` in its script. Every part of the component has a name there,
and the template uses that name as the class:

```vue
<script setup lang="ts">
import { css } from '../../../styled-system/css'

const styles = {
  card: css({ padding: '16', color: 'text', _hover: { color: 'link' }, _upToPhone: { padding: '8' } }),
}
</script>

<template>
  <div :class="styles.card"><slot /></div>
</template>
```

A name that starts with `_` is a condition: `_hover` is the mouse on the element, `_upToPhone` a narrow screen. Panda
brings the common ones, and `conditions` in `panda.config.ts` has the ones of this site. A component has no `<style>` block
and no CSS file of its own, and a style only reaches the element that has it.

Only what the whole site shares is somewhere else:

| File                              | What is in it                                                                                                                                                                    |
| --------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `src/styles/tokens.ts`            | The names of all colours, sizes, spaces, borders, shadows and icons. No other file can add one                                                                                   |
| `src/styles/base.ts`              | The links, the buttons, the icons, the focus ring, a clean start for every page, and no movement for a reader who asked for that                                                 |
| `src/styles/text.ts`              | The text that comes from Markdown: headings, lists, tables, code                                                                                                                 |
| `src/styles/sections.ts`          | The sections that a Markdown page can make, such as on the home page and Events                                                                                                  |
| `src/styles/component-content.ts` | The few styles for what a component gets from a page or a script, and so cannot name itself                                                                                      |
| `src/styles/deck.ts`              | The workshop slides                                                                                                                                                              |
| `src/styles/index.css`            | One line, the only CSS in the site: the order of the styles, later ones win. Panda puts the styles of the site here                                                              |
| `panda.config.ts`                 | The conditions, the animations, and the values that a property can have when they are not a token. Also `overrule`, for the few shared styles that must win from every component |

Panda writes the folder `styled-system/` from these files each time you run a command below. Git does not keep it, and a change
you make in it is gone the next time.

The frame and the text started as the default theme of [VitePress](https://vitepress.dev), another website builder, and the
icons are from [Phosphor](https://phosphoricons.com/). Both have an MIT licence, which has to be published with them. It
is in `public/licenses.txt`. `icons` in `tokens.ts` names each icon that the site shows.

### Colours, sizes and spaces

Each colour, size and space has a name, called a design token, such as `link` for the green of the links. They are all in
`src/styles/tokens.ts`, the one file where a colour is written as a value. Everywhere else, use the name:
`color: 'link'`. A number in a name is its size in pixels: `padding: '16'` is 16 pixels.

The file starts with `palette` (each colour once) and `lightAndDark` (what a colour is for, such as the background or a
warning, in the light and the dark theme). The spaces, font sizes, corners and animation times come after them.

**To change a colour**, change its value in `palette`, or the palette colour that its role points to in `lightAndDark`.

**To add a value**, first look for one that fits: your editor lists them as you type. If there is none, add a name to
`tokens.ts`. A value that is not a colour or a size, such as a `gridTemplateColumns`, goes in `panda.config.ts`.

The type checker and the linter refuse a value that has no name, a `<style>` block, a cast such as `as any`,
and a comment that switches a check off. The unit tests refuse the one comment that those two miss, `@vue-ignore` in a
template. The message says what to do instead.

### Accessibility

Everyone should be able to use the site, with a screen reader, with only a keyboard, or with colour blindness. It
follows WCAG, the international standard for this, at level AA, and at the stricter level AAA wherever the test tools
have a rule for it. The tests look at every page in both themes, on a phone and on a desktop:

- `npm run test:a11y` checks every page with axe, a tool that finds accessibility mistakes.
- `npm run test:a11y-ibm` does the same with IBM's tool, and draws each mistake on a picture of the page.
- `npm run test:contrast` measures whether text and focus outlines stand out enough from their background.

They read the site that you built last, so run `npm run build:quick` first. There is no list of exceptions: every
finding has to be fixed. To test only some pages, set `A11Y_ONLY` to a part of their address, for example
`A11Y_ONLY=usage npm run test:a11y`.

## Build the whole site

`npm run build` writes the finished site to the folder `.output/`. In order, it:

1. builds every page with Astro, and with them the site map for search engines, `llms.txt` (a list of the pages for AI
   tools) and a small page at each old address that sends the reader to the new one;
2. builds the search with [Pagefind](https://pagefind.app);
3. runs the checks, and fails if one of them fails.

You can change the build with these environment variables:

| Variable              | What it does                                                                                   |
| --------------------- | ---------------------------------------------------------------------------------------------- |
| `SITE_BASE=/folder/`  | Builds a site that is served from a folder instead of from the top of a domain                 |
| `SITE_LIVE_NUMBERS=0` | Uses the numbers and events saved in `src/data/`, and does not ask GitHub or Luma for new ones |

The Events page reads the public iCal feed of the ClawBio calendar on [Luma](https://luma.com/clawbio), an events
website. It needs no key. The past events are also saved in `src/data/luma-events.json`, because the feed leaves out
their time zones and cities. If Luma does not answer, the page shows only the saved ones.

### The numbers saved in the repository

The site shows some numbers that it can't work out from the skills. They are saved as files, and each has its own way to
be updated:

| File                                                   | What is in it                                       | How to update it                                                                                                                                                 |
| ------------------------------------------------------ | --------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `src/data/contributors.json`, `src/data/site-facts.ts` | The people and the counts from GitHub               | Nothing to do. The daily build asks GitHub, and these are shown only if GitHub does not answer                                                                   |
| `src/data/luma-events.json`                            | Past events                                         | Copy the event from the Luma calendar by hand once it is over, if its city or time zone is missing                                                               |
| `src/data/skill-graph.json`                            | The place and the labels of each skill in the graph | Add a new skill by hand. The build prints a warning with the names of the skills that are missing                                                                |
| `src/data/skill-demos.json`                            | The example run on each skill page                  | Add a new skill by hand. The build prints a warning with the names of the skills that are missing                                                                |
| `leaderboard.json` in `../bench_runs/`                 | The benchmark results                               | `bench-leaderboard.yml` writes it with `scripts/leaderboard.ts` after each weekly run. Add a run by hand only if the script cannot read it, and say so in `note` |

## How the site goes online

GitHub Actions, which runs jobs for a repository on GitHub's computers, does this by itself. The jobs of the site
are in `.github/workflows/`, at the top of the repository:

- `pages.yml` builds and checks the site. After each change to the `main` branch, and once a day, it publishes the site
  on clawbio.ai with GitHub Pages. If a check fails, the site that is online stays as it is. On a pull request it only
  checks.
- `bench-leaderboard.yml` runs the benchmark tests once a week and opens a pull request with the new results, which the
  benchmarks page shows.

To show a change to others before it is merged, publish it from your own copy (fork) of the repository. Build with the
name of your fork as the folder, `SITE_BASE=/ClawBio/ npm run build:quick`, put the contents of `.output/` on a branch
called `gh-pages`, and choose that branch in the fork's Settings, under Pages.
