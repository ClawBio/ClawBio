---
title: Kitchen sink
description: A test page that uses every Markdown feature and docs component once, for the accessibility, overflow and component tests.
search: false
head:
  - - meta
    - name: robots
      content: noindex
---

# Kitchen sink

This page exists for the end-to-end tests (`npm run test:e2e`): it uses every Markdown feature and
docs component the site renders, so the overflow sweep, the keyboard tests and the accessibility
scans see each of them on one page. It is not linked from the navigation.

## Text

Plain text with **bold**, _italic_, `inline code`, <kbd>Ctrl</kbd> + <kbd>K</kbd>, a
[relative link](./cli), an [external link](https://github.com/ClawBio/ClawBio) and an
[in-page link](#tables). A long unbroken word that must wrap rather than scroll the page sideways:
Pneumonoultramicroscopicsilicovolcanoconiosis_and_a_very_long_identifier_without_spaces_0123456789.
A long URL: <https://github.com/ClawBio/ClawBio/blob/main/skills/pharmgx-reporter/references/very/deep/path/to/a/file.md>.

> A blockquote, with a second sentence so that it wraps on a phone.

1. An ordered list
2. With a nested list:
   - nested item
   - another nested item

- [x] A task list item, done
- [ ] A task list item, not done

## Tables

| Skill            | Pass | Fail | Rate  | Note                                                        |
| ---------------- | ---- | ---- | ----- | ----------------------------------------------------------- |
| pharmgx-reporter | 41   | 13   | 75.9% | A long note that makes this table wider than a phone screen |
| equity-scorer    | 3    | 12   | 20.0% | Short                                                       |

|              | Phone | Desktop |
| ------------ | ----- | ------- |
| Sidebar      | Menu  | Always  |
| On this page | Menu  | Aside   |

## Code

```python
# A code block with a line longer than a phone screen is wide, so it scrolls inside its own box.
def very_long_function_name(argument_one, argument_two, argument_three, argument_four, argument_five):
    return argument_one + argument_two + argument_three + argument_four + argument_five
```

::: code-group

```sh [npm]
npm install
```

```sh [pnpm]
pnpm install
```

```sh [yarn]
yarn install
```

:::

:::tabs
== macOS
Install with Homebrew.
== Linux
Install with your package manager.
== Windows
Install with winget.
:::

## Containers

::: info
An info container.
:::

::: tip
A tip container.
:::

::: warning
A warning container.
:::

::: danger
A danger container.
:::

::: details A details container
Hidden content.
:::

## Components

Skill status badges: <Badge type="tip" text="Core" /> <Badge type="info" text="Extended" />

## Headings

### A third-level heading

#### A fourth-level heading
