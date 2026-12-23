import type { Config } from 'prettier'

const config: Config = {
  singleQuote: true,
  semi: false,
  printWidth: 120,
  trailingComma: 'all',
  overrides: [{ files: '*.md', options: { proseWrap: 'preserve' } }],
}

export default config
