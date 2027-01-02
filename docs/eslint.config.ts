import css from '@eslint/css'
import js from '@eslint/js'
import pandaPlugin from '@pandacss/eslint-plugin'
import astro from 'eslint-plugin-astro'
import vue from 'eslint-plugin-vue'
import vueA11y from 'eslint-plugin-vuejs-accessibility'
import { defineConfig } from 'eslint/config'
import type { Linter } from 'eslint'
import ts from 'typescript-eslint'

type Rules = Record<string, { meta?: { deprecated?: unknown; type?: string | undefined } }>

const everyRule = (prefix: string, rules: Rules): Record<string, 'error'> =>
  Object.fromEntries(
    Object.entries(rules)
      .filter(([, { meta }]) => meta?.deprecated === undefined && meta?.type !== 'layout')
      .map(([name]) => [`${prefix}/${name}`, 'error']),
  )
const off = (...names: string[]): Record<string, 'off'> => Object.fromEntries(names.map((name) => [name, 'off']))

const TOO_SMALL_A_LIMIT = ['@typescript-eslint/max-params', 'max-lines', 'max-lines-per-function', 'max-statements']
const ORDER_HAS_A_MEANING = ['no-await-in-loop', 'sort-imports', 'sort-keys']
const NAMES_COME_FROM_THE_DATA = ['@typescript-eslint/naming-convention', 'camelcase', 'id-length']
const AGAINST_THE_STYLE_OF_THE_CODE = [
  '@typescript-eslint/no-magic-numbers',
  '@typescript-eslint/no-unsafe-type-assertion',
  '@typescript-eslint/prefer-readonly-parameter-types',
  'no-ternary',
  'no-undefined',
  'prefer-named-capture-group',
  'vars-on-top',
]

const CODE = ['**/*.{ts,vue,astro}']
const STYLE_WITH_PANDA =
  'Write this style with css() in the component that uses it. Colors and sizes are named in src/styles/tokens.ts.'
const FIX_THE_TYPE = 'Change the type where it is declared. A cast hides mistakes from the type checker.'
const SHORTHANDS = {
  animation: 'animation[A-Z]',
  background: 'background[A-Z]',
  border: 'border(Block|Inline|Color|Style|Width)',
  borderBlock: 'borderBlock[A-Z]',
  borderInline: 'borderInline[A-Z]',
  borderRadius: 'border(Start|End).*Radius',
  flex: 'flex(Basis|Grow|Shrink)',
  font: 'font[A-Z]|lineHeight',
  gap: '(column|row)Gap',
  gridArea: 'grid(Column|Row)',
  gridColumn: 'gridColumn[A-Z]',
  gridRow: 'gridRow[A-Z]',
  inset: 'inset[A-Z]',
  insetBlock: 'insetBlock[A-Z]',
  insetInline: 'insetInline[A-Z]',
  margin: 'margin[A-Z]',
  marginBlock: 'marginBlock[A-Z]',
  marginInline: 'marginInline[A-Z]',
  outline: 'outline(Color|Style|Width)',
  overflow: 'overflow(Block|Inline|X|Y)',
  padding: 'padding[A-Z]',
  paddingBlock: 'paddingBlock[A-Z]',
  paddingInline: 'paddingInline[A-Z]',
  transition: 'transition[A-Z]',
}
const LOST_SHORTHANDS = Object.entries(SHORTHANDS).map(([short, long]) => ({
  selector: `ObjectExpression:has(> Property[key.name=/^(${long})/]) > Property[key.name=/^_(above|below|from|upTo|motion|print|trail)/] Property[key.name='${short}']`,
  message: `Panda applies ${short} before the longer property names next to this condition, so it has no effect here. Write the longer names in the condition too.`,
}))
const LOST_STYLES = {
  selector:
    "CallExpression[callee.object.name='css'][callee.property.name='raw']:not([arguments.length=1][arguments.0.type='ObjectExpression'])",
  message: 'Panda loses styles that css.raw() combines. Give css.raw() one object, and combine the pieces in css().',
}
const COLOR_OUTSIDE_TOKENS = {
  selector: 'Literal[value=/(^|[ (,])(#[0-9a-f]{3,8}\\b|(rgb|hsl|hwb|lab|lch|oklab|oklch)a?[(])/iu]',
  message: 'Name this color in src/styles/tokens.ts, and use the name here.',
}
const SETTINGS: Linter.RulesRecord = {
  '@typescript-eslint/ban-ts-comment': ['error', { 'ts-expect-error': true }],
  '@typescript-eslint/explicit-function-return-type': ['error', { allowExpressions: true }],
  '@typescript-eslint/no-unused-vars': ['error', { ignoreRestSiblings: true }],
  '@typescript-eslint/prefer-nullish-coalescing': ['error', { ignorePrimitives: { string: true } }],
  '@typescript-eslint/strict-boolean-expressions': ['error', { allowNullableBoolean: true, allowNullableString: true }],
  'func-style': ['error', 'declaration', { allowArrowFunctions: true }],
  'no-console': ['error', { allow: ['warn', 'error'] }],
  'no-duplicate-imports': ['error', { allowSeparateTypeImports: true }],
  'no-void': ['error', { allowAsStatement: true }],
  'one-var': ['error', 'never'],
  'no-restricted-syntax': ['error', ...LOST_SHORTHANDS, LOST_STYLES, COLOR_OUTSIDE_TOKENS],
}

const panda = await pandaPlugin.configs.recommended({
  configPath: 'panda.config.ts',
  files: CODE,
})
const pandaRules = Object.keys(panda.plugins['@pandacss']?.rules ?? {})

export default defineConfig(
  { ignores: ['.astro/', '.cache/', '.output/', 'public/', 'styled-system/', 'test-results/'] },
  { linterOptions: { noInlineConfig: true } },
  {
    files: ['**/*.css'],
    language: 'css/css',
    plugins: { css },
    rules: {
      ...Object.fromEntries(Object.keys(css.rules).map((name) => [`css/${name}`, 'error'])),
      'no-restricted-syntax': [
        'error',
        { selector: "Rule, Atrule[name!='layer'], Atrule > Block", message: STYLE_WITH_PANDA },
      ],
    },
  },
  {
    files: ['**/*.css'],
    ignores: ['src/styles/index.css'],
    rules: { 'no-restricted-syntax': ['error', { selector: 'StyleSheet', message: STYLE_WITH_PANDA }] },
  },
  {
    files: CODE,
    extends: [
      js.configs.all,
      ts.configs.all,
      vue.configs['flat/recommended-error'],
      vueA11y.configs['flat/recommended'],
      astro.configs['flat/jsx-a11y-strict'],
    ],
    languageOptions: {
      parserOptions: { extraFileExtensions: ['.vue', '.astro'], parser: ts.parser, projectService: true },
    },
    rules: {
      ...SETTINGS,
      ...off(
        ...TOO_SMALL_A_LIMIT,
        ...ORDER_HAS_A_MEANING,
        ...NAMES_COME_FROM_THE_DATA,
        ...AGAINST_THE_STYLE_OF_THE_CODE,
      ),
    },
  },
  {
    files: ['**/*.vue'],
    rules: {
      ...off(...Object.keys(vue.rules).map((name) => `vue/${name}`)),
      ...everyRule('vue', vue.rules),
      ...everyRule('vuejs-accessibility', vueA11y.rules),
      'vue/no-restricted-block': ['error', { element: 'style', message: STYLE_WITH_PANDA }],
      'vue/no-restricted-syntax': [
        'error',
        {
          selector: "VAttribute[directive=true][key.argument.name='style'] Property:not([key.value=/^--/u])",
          message: STYLE_WITH_PANDA,
        },
        { selector: 'TSAsExpression', message: FIX_THE_TYPE },
      ],
      'vue/block-lang': ['error', { script: { lang: 'ts' } }],
      'vue/no-template-target-blank': ['error', { allowReferrer: true }],
      'vue/quote-props': ['error', 'as-needed'],
      'vuejs-accessibility/label-has-for': ['error', { required: { some: ['nesting', 'id'] } }],
      ...off(
        'vue/no-multiple-template-root',
        'vue/require-prop-comment',
        'vue/restricted-component-names',
        'vue/sort-keys',
        'vue/v-on-handler-style',
      ),
    },
  },
  {
    files: ['**/*.astro'],
    languageOptions: { parserOptions: { project: true, projectService: false } },
    rules: {
      ...everyRule('astro', astro.rules),
      'no-restricted-syntax': [
        'error',
        ...LOST_SHORTHANDS,
        LOST_STYLES,
        COLOR_OUTSIDE_TOKENS,
        { selector: "JSXOpeningElement[name.name='style']", message: STYLE_WITH_PANDA },
        { selector: "JSXAttribute[name.name='style']", message: STYLE_WITH_PANDA },
      ],
      ...off(
        '@typescript-eslint/no-unsafe-assignment',
        '@typescript-eslint/no-unsafe-return',
        'astro/no-set-html-directive',
        'astro/no-unsafe-inline-scripts',
        'astro/no-unused-css-selector',
      ),
    },
  },
  {
    ...panda,
    rules: {
      ...Object.fromEntries(pandaRules.map((name) => [`@pandacss/${name}`, 'error'])),
      '@pandacss/no-primitive-token': ['error', { allow: ['colors.transparent'], categories: ['colors'] }],
      '@pandacss/prefer-token': ['error', { allow: ['break', 'fit-content', 'max-content'] }],
      ...off('@pandacss/no-margin-properties', '@pandacss/prefer-text-style'),
    },
  },
  {
    files: ['**/*.{vue,astro}', 'src/styles/*.ts', 'panda.config.ts'],
    rules: { '@typescript-eslint/consistent-type-assertions': ['error', { assertionStyle: 'never' }] },
  },
  {
    files: ['src/styles/tokens.ts', 'src/markdown/index.ts', '{checks,scripts,tests}/**/*.ts'],
    rules: { 'no-restricted-syntax': ['error', ...LOST_SHORTHANDS] },
  },
  { files: ['checks/**/*.ts'], rules: off('no-console') },
)
