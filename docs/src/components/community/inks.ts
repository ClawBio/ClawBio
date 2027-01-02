import { css } from '../../../styled-system/css'
import type { INKS } from '../shared/dinos.ts'

export const INK_STYLES: Readonly<Record<(typeof INKS)[number], string>> = {
  green: css({ color: 'art' }),
  amber: css({ color: 'warn' }),
  rose: css({ color: 'danger' }),
  blue: css({ color: 'info' }),
  violet: css({ color: 'theme-lifestyle' }),
  orange: css({ color: 'theme-cancer' }),
}
