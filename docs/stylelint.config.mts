/** Stylelint for theme CSS and Vue SFC <style> blocks (`npm run lint:style`). */
import type { Config } from 'stylelint'

/**
 * Properties that must read a design token (var(--cb-*) or VitePress' var(--vp-*)). Raw values
 * live only in tokens.css (override below). Shorthands are expanded, so `margin: 1rem 0` and
 * `border-color` inside `border` are checked too; color-no-hex, color-named and
 * function-disallowed-list also catch raw colours anywhere else in a value.
 */
const tokenProps = [
  '/color$/',
  'fill',
  'stroke',
  '/^(margin|padding|inset|scroll-margin)(-|$)/',
  '/^(row-|column-)?gap$/',
  'font-family',
  'font-size',
  'line-height',
  'font-weight',
  'letter-spacing',
  '/^border(-[a-z]+)*-radius$/',
  'box-shadow',
  'z-index',
  'transition-duration',
  'transition-timing-function',
]

/** Values that are not design decisions: resets, keywords and whole-box percentages. */
const neutralValues = [
  '0',
  'auto',
  'none',
  'normal',
  'inherit',
  'initial',
  'unset',
  'transparent',
  'currentcolor',
  'currentColor',
  '100%',
  '50%',
]

const config: Config = {
  // Every stylelint-disable comment needs a `-- reason`, a valid rule and a finding to suppress.
  reportDescriptionlessDisables: true,
  reportInvalidScopeDisables: true,
  reportNeedlessDisables: true,
  reportUnscopedDisables: true,
  extends: ['stylelint-config-standard', 'stylelint-config-recommended-vue'],
  plugins: [
    'stylelint-declaration-strict-value',
    'stylelint-no-unsupported-browser-features',
    '@double-great/stylelint-a11y',
  ],
  rules: {
    // ---- Beyond the standard set: no !important, nesting at most one level deep, and no animation or
    // media query that is not defined. ----
    'declaration-no-important': true,
    'max-nesting-depth': 1,
    'no-unknown-animations': true,
    'no-unknown-custom-media': true,
    'no-descending-specificity': true,
    'selector-max-attribute': 2,
    'selector-max-id': 1,
    'selector-max-universal': 2,
    'font-weight-notation': 'numeric',
    'time-min-milliseconds': 10,
    // ---- Accessibility (@double-great/stylelint-a11y). On: ----
    'a11y/no-outline-none': true,
    'a11y/font-size-is-readable': true,
    'a11y/line-height-is-vertical-rhythmed': true,
    'a11y/no-obsolete-attribute': true,
    'a11y/no-obsolete-element': true,
    'a11y/no-spread-text': true,
    'a11y/no-text-align-justify': true,
    // Off, each with its reason:
    // - selector-pseudo-class-focus wants every :hover rule repeated for :focus. Focus has its own
    //   global ring (:focus-visible in styles.css), checked on every tab stop by checks/e2e/keyboard.spec.ts.
    // - media-prefers-reduced-motion flags every transition; hover and colour transitions are state
    //   changes, not motion. Animations are stopped under reduced motion (home/styles/base.css),
    //   checked by checks/e2e/layout.spec.ts.
    // - no-display-none flags every display: none, which is how closed menus and the phone layout hide.
    // - content-property-no-static-value: its one finding is the workshop slide number (attr(data-num)), meant to be read.
    // - media-prefers-color-scheme: crashes on the theme's .dark selectors (plugin bug, 3.8.4).
    'import-notation': 'string',
    // Brand palette uses VitePress' --vp-* naming next to our --cb-* tokens.
    'custom-property-pattern': null,
    // Exception: VitePress' own components are PascalCase (.VPNavBar, .VPFooter) and the
    // ported clawbio.ai cards use BEM (.hero__title, .difficulty-badge--advanced).
    'selector-class-pattern': [
      '^(VP[A-Za-z]+|[a-z][a-z0-9]*(-[a-z0-9]+)*(__[a-z0-9]+(-[a-z0-9]+)*)?(--[a-z0-9]+(-[a-z0-9]+)*)?)$',
      { message: 'Use kebab-case or BEM (block__element--modifier); VP* is reserved for VitePress.' },
    ],
    // `line-clamp` fallback needs the -webkit- box model.
    'property-no-vendor-prefix': [true, { ignoreProperties: ['box-orient', 'line-clamp'] }],
    'value-no-vendor-prefix': [true, { ignoreValues: ['box'] }],
    // Design tokens: raw colours live in tokens.css only (override below).
    'color-no-hex': true,
    'color-named': 'never',
    'function-disallowed-list': ['rgb', 'rgba', 'hsl', 'hsla', 'hwb', 'lab', 'lch', 'oklab', 'oklch'],
    'scale-unlimited/declaration-strict-value': [
      tokenProps,
      { ignoreValues: neutralValues, expandShorthand: true, recurseLonghand: true, disableFix: true },
    ],
    // Lengths: every length is a token (tokens.css, override below); a media query's width is one of
    // the breakpoints tokens.css lists, which check:tokens enforces.
    'unit-disallowed-list': [
      [
        'px',
        'rem',
        'em',
        'ch',
        'ex',
        'vh',
        'vw',
        'dvh',
        'svh',
        'lvh',
        'vmin',
        'vmax',
        'pt',
        'pc',
        'cm',
        'mm',
        'in',
        'q',
      ],
      { ignoreMediaFeatureNames: { px: ['min-width', 'max-width', 'width', 'height'] } },
    ],
    // Durations in the `transition` shorthand come from --cb-duration-*.
    'declaration-property-value-disallowed-list': { '/^(transition|animation)$/': [String.raw`/\b\d*\.?\d+m?s\b/`] },
    // Lengths in tokens.css: type in rem/em (scales with the reader's font size), tracking in em.
    'declaration-property-unit-allowed-list': {
      'font-size': ['rem', 'em', '%'],
      'letter-spacing': ['em'],
      'line-height': ['px'],
    },
    // Browser support: every feature must work in the browsers of `browserslist` (package.json).
    'plugin/no-unsupported-browser-features': [
      true,
      {
        severity: 'error',
        // Exception: content-visibility is a rendering optimisation for the catalog cards;
        // Safari 17 ignores it and simply renders every card.
        // touch-action: Safari has none and pinch-zoom only as `manipulation`; the browsers that do
        // not know it scroll while a dot of the skill graph is dragged, and nothing else changes.
        // The rest are supported everywhere in the way they are used here; caniuse counts them as
        // partial for a corner of the feature: text-decoration-skip and -style, clip-path on SVG,
        // display: contents on buttons, break-before in columns, and stretch as a width.
        ignore: [
          'css-content-visibility',
          'css-touch-action',
          'text-decoration',
          'css-clip-path',
          'css-display-contents',
          'multicolumn',
          'intrinsic-width',
        ],
        ignorePartialSupport: false,
      },
    ],
  },
  overrides: [
    {
      // A component's stylesheet in its own file (`<style scoped src>`) uses Vue's :deep() too.
      files: ['.vitepress/theme/components/**/*.css'],
      rules: { 'selector-pseudo-class-no-unknown': [true, { ignorePseudoClasses: ['deep'] }] },
    },
    {
      // The one file that defines the palette.
      files: ['.vitepress/theme/tokens.css'],
      rules: {
        'color-no-hex': null,
        'color-named': null,
        'function-disallowed-list': null,
        'scale-unlimited/declaration-strict-value': null,
        'declaration-property-value-disallowed-list': null,
        'unit-disallowed-list': null,
      },
    },
  ],
}

export default config
