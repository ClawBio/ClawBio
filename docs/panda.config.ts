import { defineConfig } from '@pandacss/dev'
import type { PropertyTransform, UtilityConfig } from '@pandacss/dev'
import { elements, helpers } from './src/styles/base.ts'
import { deck, deckInside, deckReset } from './src/styles/deck.ts'
import { componentContent } from './src/styles/component-content.ts'
import { sections } from './src/styles/sections.ts'
import { text } from './src/styles/text.ts'
import { semanticTokens, tokens } from './src/styles/tokens.ts'

const LOCAL_VARIABLES = [
  'var(--focus, {colors.focus})',
  'var(--frame)',
  'var(--frame, 0)',
  'var(--frame, {borders.line})',
  'var(--ink)',
  'var(--shiki-dark, inherit)',
  'var(--shiki-dark-font-weight, inherit)',
  'var(--shiki-dark-text-decoration, inherit)',
  'var(--shiki-light, inherit)',
  'var(--shiki-light-font-weight, inherit)',
  'var(--shiki-light-text-decoration, inherit)',
  'var(--theme)',
  'var(--theme, {colors.accent})',
]
const hole = (type: string): string => ['$', '{', type, '}'].join('')
const union = (values: readonly string[]): string => values.map((value) => `"${value}"`).join(' | ')

const ONLY_NAMED_VALUES: readonly (readonly [string, string])[] = [
  ['export type AnyString = string & {}', 'export type AnyString = never'],
  ['export type AnyNumber = number & {}', 'export type AnyNumber = never'],
  [' | (string & {}) | number', ''],
  [' | (string & {})', ''],
  [`export type CssVars = \`var(--${hole('string')})\``, `export type CssVars = ${union(LOCAL_VARIABLES)}`],
  [
    `export type WithEscapeHatch<T> = T | \`[${hole('string')}]\` | WithColorOpacityModifier<T> | WithImportant<T>`,
    'export type WithEscapeHatch<T> = T',
  ],
  [
    'export type CssVarValue = ConditionalValue<CssVars | AnyString | AnyNumber>',
    `export type CssVarValue = ConditionalValue<\`{${hole('Token')}}\`>`,
  ],
  ["import type { TokenValue } from './tokens'", "import type { Token, TokenValue } from './tokens'"],
  ['= string | number | CssVars | AnyString', '= CssGlobals | CssVars'],
]
function closeTypes(code: string): string {
  return ONLY_NAMED_VALUES.reduce((types, [open, closed]) => {
    if (!types.includes(open)) {
      throw new Error(`Panda no longer writes "${open}", so its types may allow raw values again`)
    }
    return types.replaceAll(open, closed)
  }, code)
}

const columns = (count: number): string => `repeat(${count}, minmax(0, 1fr))`
const withTokens =
  (named: Readonly<Record<string, string>>) =>
  (tokensIn: (category: string) => Readonly<Record<string, string>>): Record<string, string> =>
    Object.fromEntries(
      Object.entries(named).map(([name, value]) => [
        name,
        value.replaceAll(/\{(?<category>\w+)\.(?<token>[^}]+)\}/gu, (path, category: string, token: string) => {
          const variable = tokensIn(category)[token]
          if (variable === undefined) {
            throw new Error(`There is no token ${path}`)
          }
          return variable
        }),
      ]),
    )
const onlyNamed = (
  properties: Readonly<Record<string, readonly string[] | Readonly<Record<string, string>>>>,
): UtilityConfig =>
  Object.fromEntries(
    Object.entries(properties).map(([property, named]) => [
      property,
      { className: property, values: named instanceof Array ? [...named] : withTokens(named) },
    ]),
  )
const OVERRULES: Readonly<Record<string, ReturnType<PropertyTransform>>> = {
  hidden: { display: 'none !important' },
  still: {
    transitionDelay: '0s !important',
    transitionDuration: '0s !important',
    animationDuration: '10ms !important',
    animationDelay: '-10ms !important',
    animationIterationCount: '1 !important',
  },
}
const WAVE = 'calc(var(--at) * {durations.1000})'
const ICON = '100% 100% no-repeat'
const CAN_FOLLOW_SCROLL = '@media (scripting: enabled) and (prefers-reduced-motion: no-preference)'

export default defineConfig({
  presets: ['@pandacss/preset-base'],
  preflight: false,
  strictTokens: true,
  strictPropertyValues: true,
  validation: 'error',
  prefix: { cssVar: 'cb' },
  include: ['./src/**/*.{ts,vue,astro}'],
  outdir: 'styled-system',
  hash: { className: true, cssVar: false },
  optimize: { removeUnusedTokens: true, removeUnusedKeyframes: true },
  plugins: [
    {
      name: 'only-named-values',
      hooks: {
        'codegen:prepare': ({ artifacts }) =>
          artifacts.map((artifact) => ({
            ...artifact,
            files: artifact.files.map((file) =>
              file.path.endsWith('types/system.d.ts') ? { ...file, code: closeTypes(file.code) } : file,
            ),
          })),
      },
    },
  ],
  theme: {
    tokens,
    semanticTokens,
    keyframes: {
      bob: { '50%': { translate: '0 -5%' } },
      break: {
        '25%': { fill: 'danger', transform: 'translate(-15%, 0) scale(1.4)' },
        '50%': { fill: 'danger', transform: 'translate(15%, 0) scale(1.4)' },
      },
      caret: { '50%': { opacity: '0' } },
      drift: { to: { transform: 'translateX(-50%)' } },
      drop: { from: { translate: '0 calc(-1 * {sizes.32})' } },
      hop: { '50%': { transform: 'translateY(-35%)' } },
      lift: { '50%': { transform: 'translateY(-5%)' } },
      shake: { '25%': { transform: 'rotate(-7deg)' }, '75%': { transform: 'rotate(7deg)' } },
      step: { '50%': { transform: 'translateY(-7%)' } },
    },
  },
  conditions: {
    extend: {
      fromSm: '@media (min-width: 640px)',
      fromMd: '@media (min-width: 768px)',
      fromLg: '@media (min-width: 960px)',
      fromXl: '@media (min-width: 1280px)',
      from2xl: '@media (min-width: 1440px)',
      belowSm: '@media (max-width: 639.98px)',
      belowLg: '@media (max-width: 959.98px)',
      upToPhone: '@media (max-width: 680px)',
      upToMd: '@media (max-width: 768px)',
      upToLg: '@media (max-width: 960px)',
      upToWide: '@media (max-width: 1100px)',
      aboveMd: '@media (width > 768px)',
      aboveWide: '@media (width > 1100px)',
      trailFollowsScroll: `${CAN_FOLLOW_SCROLL} and ((height >= 640px) or ((height >= 560px) and (width > 768px)))`,
      trailInOneColumn: `${CAN_FOLLOW_SCROLL} and (height >= 640px) and (width < 960px)`,
      trailOnPhone: `${CAN_FOLLOW_SCROLL} and (height >= 640px) and (width <= 768px)`,
      light: ':root:not(.dark) &',
      mac: '.mac &',
      running: "[class~='running'] &",
      dimmed: '.dim &',
      inOpen: '.open > &',
      groupHasFocus: '.group:has(:focus-visible) &',
    },
  },
  utilities: {
    extend: {
      overrule: {
        className: 'overrule',
        values: ['hidden', 'still'],
        transform: (value: string) => OVERRULES[value],
      },
      pattern: {
        className: 'pattern',
        values: withTokens({
          dots: 'radial-gradient(circle, {colors.accent-line} 11%, transparent 15%) 0 0 / {sizes.12} {sizes.12}',
          'dotted-line':
            'radial-gradient(circle, {colors.accent-line} 14%, transparent 18%) 0 100% / {sizes.9-6} {sizes.9-6} repeat-x',
          icon: 'var(--icon) center / contain no-repeat',
          underline: 'linear-gradient({colors.border}, {colors.border}) bottom / 100% {borderWidths.2} no-repeat',
        }),
        transform: (value: string) => ({ background: value }),
      },
      ...onlyNamed({
        animationDirection: ['reverse'],
        animationFillMode: ['backwards'],
        animationPlayState: ['paused'],
        borderCollapse: ['collapse'],
        boxSizing: ['border-box'],
        contentVisibility: ['auto', 'hidden', 'visible'],
        flexGrow: ['0', '1'],
        flexShrink: ['0', '1'],
        isolation: ['isolate'],
        paintOrder: ['stroke'],
        placeItems: ['center', 'center start'],
        textAnchor: ['middle'],
        flexDirection: ['column', 'row'],
        listStyle: ['none', 'decimal', 'disc outside'],
        order: ['1'],
        overflowWrap: ['anywhere', 'break-word'],
        scrollBehavior: ['auto', 'smooth'],
        textDecoration: ['none', 'underline'],
        visibility: ['hidden', 'visible'],
        scale: ['2'],
        tabSize: ['4'],
        WebkitTapHighlightColor: ['transparent'],
        clipPath: ['inset(50%)', 'none'],
        flexWrap: ['wrap', 'wrap-reverse'],
        forcedColorAdjust: ['none'],
        quotes: ['none'],
        textSizeAdjust: ['100%'],
        textSpacingTrim: ['normal'],
        mask: {
          check: '{assets.check} center / contain no-repeat',
          copy: '{assets.copy} 50% / {sizes.20} no-repeat',
          external: `{assets.arrow-up-right} 50% / ${ICON}`,
          icon: `var(--icon) 0 0 / ${ICON}`,
          none: 'none',
          'fade-sides': 'linear-gradient(90deg, transparent, {colors.text} 9%, {colors.text} 91%, transparent)',
          'fade-top-20': 'linear-gradient(transparent 20%, {colors.text})',
          'fade-top-34': 'linear-gradient(transparent 34%, {colors.text} 80%)',
        },
        maskImage: {
          check: '{assets.check}',
          dots: '{assets.dots-three}',
          fade: 'linear-gradient({colors.bg}, transparent)',
        },
        content: {
          none: 'none',
          empty: "''",
          arrow: String.raw`'\2192' / ''`,
          command: "'⌘'",
          copied: "'Copied' / ''",
          ctrl: "'Ctrl'",
          'data-copied': "attr(data-copied) / ''",
          'data-name': "attr(data-name) / ''",
          'data-word': 'attr(data-word)',
          dot: "' · '",
          hash: "'#'",
          k: "'K'",
          prompt: "'$ ' / ''",
          'word-joiner': String.raw`'\2060'`,
        },
        containIntrinsicSize: { card: 'auto {sizes.card-estimate}', pen: 'auto {sizes.pen-tall}' },
        gridArea: { first: '1 / 1', 'second-3': '1 / 2 / span 3' },
        gridAutoRows: { tile: 'minmax({sizes.tile-height}, auto)' },
        gridColumn: { 1: '1', 2: '2', all: '1 / -1', auto: 'auto', 'span-2': 'span 2' },
        gridRow: {
          1: '1',
          2: '2',
          all: '1 / -1',
          auto: 'auto',
          'first-2': '1 / span 2',
          'first-3': '1 / span 3',
          'span-2': 'span 2',
        },
        gridTemplateColumns: {
          1: 'minmax(0, 1fr)',
          2: columns(2),
          3: columns(3),
          4: columns(4),
          5: columns(5),
          12: columns(12),
          '1-2': 'minmax(0, 1fr) minmax(0, 2fr)',
          '1-5': 'minmax(0, 1fr) minmax(0, 5fr)',
          '1-auto': 'minmax(0, 1fr) auto',
          '1-steps': 'minmax(0, 1fr) {sizes.steps-list}',
          '2-3': 'minmax(0, 2fr) minmax(0, 3fr)',
          '7-4': 'minmax(0, 7fr) minmax(0, 4fr)',
          '7-6': 'minmax(0, 7fr) minmax(0, 6fr)',
          'auto-1-1': 'auto minmax(0, 1fr) minmax(0, 1fr)',
          'auto-1-auto': 'auto minmax(0, 1fr) auto',
          content: '1fr',
          'content-2': 'repeat(2, 1fr)',
          'content-3': 'repeat(3, 1fr)',
          'content-auto': '1fr auto',
          fields: 'repeat(auto-fit, minmax(min(100%, {sizes.field-min}), 1fr))',
          'files-1': '{sizes.editor-files} minmax(0, 1fr)',
          lane: '{sizes.24} {sizes.lane-name} minmax(0, 1fr) {sizes.48}',
          'mark-1-auto': '{sizes.20} minmax(0, 1fr) auto',
        },
        gridTemplateRows: {
          none: 'none',
          'auto-1': 'auto minmax(0, 1fr)',
          'auto-rest': 'auto 1fr',
          'auto-auto-rest': 'auto auto 1fr',
          'auto-auto-three-lines': 'auto auto minmax(calc(3 * {sizes.20}), auto)',
        },
        objectPosition: { low: '50% 62%' },
        strokeDasharray: { dashes: '4 4', dots: '3 7', 'long-dashes': '5 4' },
        textDecorationThickness: { 2: '{borderWidths.2}' },
        textUnderlineOffset: { 6: '{sizes.6}', link: '{sizes.underline-offset}' },
        transform: {
          none: 'none',
          centre: 'translateX(-50%)',
          'down-16': 'translateY({sizes.16})',
          grow: 'scale(1.4)',
          mirror: 'scaleX(-1)',
          'out-left': 'translateX(-100%)',
          'switch-on': 'translateX({sizes.18})',
          'turn-left': 'rotate(-90deg)',
          'turn-right': 'rotate(90deg)',
          'turn-round': 'rotate(180deg)',
          'up-2': 'translateY(calc(-1 * {sizes.2}))',
        },
        transformOrigin: { bottom: '50% 100%', center: 'center' },
        animationDelay: { wave: WAVE },
        transitionDelay: { wave: WAVE },
        transition: {
          'content-visibility': 'content-visibility {durations.500} allow-discrete',
          drawer: 'opacity {durations.250}, transform {durations.500} {easings.drawer}',
          'drawer-closed': 'opacity {durations.400}, transform {durations.280} ease, visibility {durations.280}',
          marker: 'top {durations.250} {easings.marker}, opacity {durations.250}',
          slide: 'opacity {durations.400} {easings.standard}, visibility {durations.400}',
        },
        transitionProperty: {
          ...Object.fromEntries(
            ['all', 'none', 'background-color', 'border-color', 'color', 'fill', 'opacity', 'transform', 'width'].map(
              (name) => [name, name],
            ),
          ),
          button: 'color, border-color, background-color',
          drawing: 'fill, stroke',
          ground: 'background-color, color',
          'ground-opacity': 'background-color, opacity',
          line: 'border-color, color',
          reveal: 'opacity, translate, visibility',
        },
        translate: { 'down-8': '0 {sizes.8}', 'up-32': '0 calc(-1 * {sizes.32})', 'up-half': '0 -50%' },
      }),
    },
  },
  globalFontface: {
    'Geist Fallback': {
      src: "local('Arial'), local('Liberation Sans')",
      sizeAdjust: '105.33%',
      ascentOverride: '95.9%',
      descentOverride: '28.5%',
      lineGapOverride: '0%',
    },
    'Inter Fallback': {
      src: "local('Arial'), local('Liberation Sans')",
      sizeAdjust: '107.09%',
      ascentOverride: '90.6%',
      descentOverride: '22.4%',
      lineGapOverride: '0%',
    },
  },
  globalCss: {
    '@layer elements': elements,
    '@layer deck-reset': deckReset,
    '@layer helpers': helpers,
    '@layer deck': deck,
    '@layer text': text,
    '@layer sections': sections,
    '@layer inside': { ...componentContent, ...deckInside },
  },
})
