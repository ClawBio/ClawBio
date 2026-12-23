// Design-token rules for the theme (`npm run lint:design`). Colours come from the tokens in
// .vitepress/theme/tokens.css (checked for CSS by stylelint.config.mts); components and
// scripts reference them by class or var(--cb-*), never by raw value or inline style.
import pluginVue from 'eslint-plugin-vue'
import { defineConfig } from 'eslint/config'
import tseslint from 'typescript-eslint'
import { ignores } from './eslint.config.ts'

/** A hex colour or a colour function in a string. */
const RAW_COLOUR = String.raw`/#[0-9a-fA-F]{3,8}\b|\b(rgba?|hsla?|hwb|oklch|oklab|lab|lch)\(/`
const message = 'Use a design token (a theme class or var(--cb-*)) instead of a raw colour.'

export default defineConfig(
  { ignores },
  {
    // Theme components and scripts. Not .vitepress/config.ts: its <meta name="theme-color"> is read
    // by the browser UI, which can't resolve CSS variables, so it repeats --cb-bg as a hex value.
    files: ['.vitepress/theme/**/*.{ts,vue}'],
    plugins: { vue: pluginVue },
    languageOptions: {
      parser: pluginVue.configs['flat/base'][1]?.languageOptions?.['parser'],
      parserOptions: { parser: tseslint.parser, extraFileExtensions: ['.vue'] },
    },
    rules: {
      // No inline styles: neither style="..." nor :style bindings.
      'vue/no-static-inline-styles': ['error', { allowBinding: false }],
      'vue/no-restricted-v-bind': ['error', { argument: 'style', message: 'No inline styles; add a class.' }],
      // No arbitrary-value utility classes such as w-[13px]: spacing and size come from the theme.
      'vue/no-restricted-class': ['error', String.raw`/\[.+\]/`],
      // No raw colours in template attributes (fill, stroke, color, ...).
      'vue/no-restricted-static-attribute': [
        'error',
        ...['fill', 'stroke', 'color', 'bgcolor', 'stop-color'].map((key) => ({ key, value: RAW_COLOUR, message })),
      ],
      // No raw colours in script strings or template expressions.
      'no-restricted-syntax': [
        'error',
        { selector: `Literal[value=${RAW_COLOUR}]`, message },
        { selector: `TemplateElement[value.raw=${RAW_COLOUR}]`, message },
      ],
      'vue/no-restricted-syntax': [
        'error',
        { selector: `Literal[value=${RAW_COLOUR}]`, message },
        { selector: `TemplateElement[value.raw=${RAW_COLOUR}]`, message },
      ],
    },
  },
)
