import { css } from '../../../styled-system/css'

export const THEME_STYLES: Readonly<Record<string, string>> = {
  medicines: css({ '--theme': '{colors.theme-medicines}' }),
  variants: css({ '--theme': '{colors.theme-variants}' }),
  risk: css({ '--theme': '{colors.theme-risk}' }),
  lifestyle: css({ '--theme': '{colors.theme-lifestyle}' }),
  trials: css({ '--theme': '{colors.theme-trials}' }),
  cancer: css({ '--theme': '{colors.theme-cancer}' }),
  evidence: css({ '--theme': '{colors.theme-evidence}' }),
  causes: css({ '--theme': '{colors.theme-causes}' }),
  activity: css({ '--theme': '{colors.theme-activity}' }),
  microbes: css({ '--theme': '{colors.theme-microbes}' }),
  sequence: css({ '--theme': '{colors.theme-sequence}' }),
  lab: css({ '--theme': '{colors.theme-lab}' }),
}
