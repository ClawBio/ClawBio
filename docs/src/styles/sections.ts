import type { GlobalStyleObject } from '../../styled-system/types'

export const sections = {
  '.cb-section': {
    marginBlockStart: '0',
    paddingBlock: 'section',
    paddingInline: 'band-edge',
    borderBlockStart: 'soft',
    background: 'bg',
  },
  '.bands .belts': {
    marginBlockEnd: '64',
  },
  ':nth-child(odd of .cb-section)': {
    background: 'bg-alt',
  },
  '.cb-section > h2': {
    marginBlockStart: '0',
    marginBlockEnd: '16',
    marginInline: '0',
    padding: '0',
    border: 'none',
    fontSize: 'fluid-32-4vw-40',
    lineHeight: 'tight',
  },
  '.cb-section > h2 + p': {
    maxWidth: 'measure-lead',
    fontSize: '17-6',
  },
  '.cb-lead > h2 + p': {
    maxWidth: 'none',
  },
  '.cb-section > :last-child': {
    marginBlockEnd: '0',
  },
  '.cb-section span.lang': {
    display: 'none',
  },
  '.cb-section > h2 > .cb-badge': {
    display: 'table',
    marginBlockStart: '0',
    marginBlockEnd: '16',
    marginInline: '0',
    letterSpacing: 'normal',
  },
  '.cb-centre': {
    display: 'flex',
    flexDirection: 'column',
    alignItems: 'center',
    textAlign: 'center',
  },
  '.cb-centre video': {
    width: 'full',
    maxWidth: 'measure-video',
    marginBlockStart: '20',
    border: 'line',
  },
  '.cb-centre video + p': {
    fontSize: '13',
    color: 'text-muted',
  },
  '.cb-beside': {
    _fromLg: {
      display: 'grid',
      gridTemplateColumns: '2-3',
      gridTemplateRows: 'auto-auto-rest',
      columnGap: '64',
    },
  },
  '.cb-beside > :is(table, ul)': {
    _fromLg: {
      gridRow: 'all',
      gridColumn: '2',
      alignSelf: 'start',
      margin: '0',
    },
  },
  '.cb-beside > table': {
    _fromLg: {
      display: 'table',
    },
  },
  '.cb-section .data-list > table': {
    _fromLg: {
      display: 'table',
      width: 'full',
    },
  },
  '.cb-section table': {
    fontVariantNumeric: 'tabular-nums',
  },
  '.hero h1': {
    maxWidth: 'measure-h1',
    margin: '0',
    fontSize: 'hero',
    lineHeight: 'hero',
  },
  'h1.cb-lines em': {
    display: 'block',
  },
  '.hero h1 em': {
    display: 'inline-block',
  },
  '.hero h1 + p': {
    maxWidth: 'measure-hero',
    marginBlockStart: '20',
    marginBlockEnd: '0',
    marginInline: '0',
    fontSize: '18',
  },
  '.hero .cb-actions': {
    margin: '0',
  },
  ':is(.cb-numbers, .cb-photos, .cb-wins), .step-video .steps ol': {
    display: 'grid',
    margin: '0',
    padding: '0',
    listStyle: 'none',
  },
  ':is(.cb-numbers, .cb-photos, .cb-wins) > li': {
    margin: '0',
  },
  '.cb-numbers': {
    gridTemplateColumns: '5',
    gap: '24',
    paddingBlock: '36',
    paddingInline: 'band-edge',
    color: 'text-muted',
  },
  '.cb-numbers > li > strong:first-child': {
    display: 'block',
    fontFamily: 'heading',
    fontSize: 'hero',
    fontWeight: 'title',
    lineHeight: 'hero',
    letterSpacing: 'heading',
  },
  '.cb-photos': {
    gridTemplateColumns: '4',
    gap: '6',
    marginBlockStart: '32',
  },
  '.cb-photos img': {
    width: 'full',
    aspectRatio: 'portrait',
    marginBlockEnd: '8',
    objectFit: 'cover',
  },
  '.cb-wins': {
    gridTemplateColumns: '3',
    gap: '16',
    marginBlockStart: '32',
    _upToMd: {
      gridTemplateColumns: '1',
    },
  },
  '.cb-wins > li': {
    padding: '16',
    border: 'strong',
    borderRadius: 'sm',
  },
  '.cb-wins > li > strong:first-child': {
    display: 'block',
    color: 'warn',
  },
  '.cb-section:is(.cb-call, .cb-proof)': {
    '--focus': '{colors.on-action}',
    color: 'on-action',
    background: 'action',
  },
  ':is(.cb-call, .cb-proof)': {
    '--frame': '{borders.on-action}',
  },
  ":is(.cb-call, .cb-proof) [class*='language-']": {
    border: 'var(--frame)',
  },
  '.cb-call > h2': {
    fontSize: 'hero',
    color: 'inherit',
  },
  ".cb-call [class*='language-']": {
    '--focus': '{colors.accent}',
  },
  '.cb-call .cb-button.brand': {
    color: 'svg-bg',
    background: 'on-action',
  },
  '.cb-call .cb-button.alt': {
    borderColor: 'on-action',
    color: 'on-action',
  },
  '.cb-proof :is(h2, a, a:hover)': {
    color: 'inherit',
  },
  '.cb-call': {
    _fromLg: {
      display: 'grid',
      gridTemplateColumns: '2',
      gridTemplateRows: 'auto-rest',
      columnGap: '64',
    },
  },
  '.cb-call > div': {
    _fromLg: {
      gridColumn: '2',
      alignContent: 'start',
    },
  },
  '.cb-call > h2 + p + div': {
    _fromLg: {
      gridRow: 'first-2',
      marginBlockStart: '0',
    },
  },
  '.cb-call .install': {
    _fromLg: {
      gridArea: 'second-3',
      alignContent: 'start',
      alignSelf: 'center',
    },
  },
  '.cb-call:has(.install) > .cb-actions': {
    _fromLg: {
      gridColumn: '1',
    },
  },
  ':is(.cb-numbers, .cb-photos)': {
    _upToMd: {
      gridTemplateColumns: '2',
    },
  },
  '.cb-numbers > li:first-child': {
    _upToMd: {
      gridColumn: 'all',
    },
  },
  '.cb-editor .code-group': {
    position: 'relative',
    overflow: 'hidden',
    marginBlockStart: '24',
    marginBlockEnd: '0',
    marginInline: '0',
    border: 'line',
    borderRadius: '2xl',
    background: 'bg-code',
  },
  '.cb-editor .code-group .tabs': {
    margin: '0',
    borderRadius: '0',
    boxShadow: 'bottom',
    background: 'bg-2',
  },
  '.cb-editor .code-group .tabs label': {
    paddingBlock: '0',
    paddingInline: '8',
  },
  ".cb-editor .code-group div[class*='language-']": {
    position: 'static',
    margin: '0',
    border: 'none',
  },
  '.cb-editor .code-group pre': {
    overflow: 'auto',
    height: 'editor-height',
  },
  '.cb-editor .code-group:has(+ p)': {
    paddingBlockEnd: '64',
  },
  '.cb-editor .code-group:has(+ p) button.copy': {
    insetBlockStart: 'auto',
    insetBlockEnd: '12',
    insetInline: '12',
    width: 'auto',
    height: 'control-height',
    paddingBlock: '0',
    paddingInline: '16',
    border: 'none',
    borderRadius: 'sm',
    fontSize: '14',
    fontWeight: 'title',
    color: 'on-action',
    opacity: '1',
    background: 'action',
  },
  '.cb-editor .code-group:has(+ p) button.copy:hover': {
    background: 'action-hover',
  },
  '.cb-editor .code-group:has(+ p) button.copy.copied::before, .cb-editor .code-group:has(+ p) button.copy::after': {
    content: 'none',
    position: 'static',
    mask: 'none',
    background: 'transparent',
  },
  '.cb-editor .code-group:has(+ p) button.copy .word': {
    display: 'inline',
  },
  '.cb-editor .code-group:has(+ p) button.copy.copied::after': {
    content: 'copied',
  },
  '.cb-editor .code-group:has(+ p) button.copy.copied .word': {
    display: 'none',
  },
  '.cb-editor .code-group:has(+ p) .blocks > :first-child code': {
    fontFamily: 'body',
    whiteSpace: 'pre-wrap',
  },
  '.cb-editor > div + p': {
    marginBlockStart: '12',
    marginBlockEnd: '0',
    marginInline: '0',
    fontSize: '14',
    color: 'text-muted',
    _fromLg: {
      alignSelf: 'end',
    },
  },
  '.cb-editor > h2 + p': {
    margin: '0',
    color: 'inherit',
  },
  '.cb-editor .code-group ~ .code-group': {
    marginBlockStart: '36',
    _fromMd: {
      display: 'grid',
      gridTemplateColumns: 'files-1',
    },
  },
  '.cb-editor > ul': {
    display: 'grid',
    gap: '24',
    marginBlock: '36',
    marginInline: '0',
    padding: '0',
    listStyle: 'none',
    _fromMd: {
      gridTemplateColumns: '2',
    },
    _fromLg: {
      gridTemplateColumns: '4',
    },
  },
  '.cb-editor > ul > li': {
    margin: '0',
    paddingBlockStart: '16',
    borderBlockStart: 'strong',
  },
  '.cb-editor .code-group ~ .code-group .tabs': {
    _fromMd: {
      flexDirection: 'column',
      paddingBlock: '12',
      paddingInline: '0',
      borderInlineEnd: 'line',
      boxShadow: 'none',
    },
  },
  '.cb-editor .code-group ~ .code-group .tabs label': {
    _fromMd: {
      paddingBlock: '0',
      paddingInline: '20',
      fontFamily: 'mono',
      fontSize: '13',
      fontWeight: 'regular',
      lineHeight: '36',
    },
  },
  '.cb-editor .code-group ~ .code-group .tabs input:checked + label': {
    _fromMd: {
      background: 'accent-soft',
    },
  },
  '.cb-editor .code-group ~ .code-group .tabs label::after': {
    _fromMd: {
      insetBlock: '0',
      insetInlineStart: '0',
      insetInlineEnd: 'auto',
      width: 'line-2',
      height: 'auto',
    },
  },
  '.cb-editor': {
    _fromLg: {
      display: 'grid',
      gridTemplateColumns: '2',
      gridTemplateRows: 'auto-auto-rest',
      columnGap: '64',
    },
  },
  '.cb-editor > *': {
    _fromLg: {
      gridColumn: 'all',
    },
  },
  '.cb-editor > :is(h2, h2 + p, div + p)': {
    _fromLg: {
      gridColumn: '1',
    },
  },
  '.cb-editor > .code-group:has(+ p)': {
    _fromLg: {
      gridRow: 'first-3',
      gridColumn: '2',
      marginBlockStart: '0',
    },
  },
  '.cb-beside > ul': {
    padding: '0',
    listStyle: 'none',
  },
  '.cb-beside > ul > li': {
    margin: '0',
    paddingBlock: '16',
    paddingInline: '0',
    borderBlockStart: 'line',
  },
  '.cb-beside > ul p': {
    margin: '0',
    fontSize: '14',
  },
  '.cb-reel': {
    paddingInline: '0',
  },
  '.cb-reel > :not(ul)': {
    marginInline: 'band-edge',
  },
  '.cb-reel > ul': {
    overflowX: 'auto',
    display: 'flex',
    gap: '16',
    marginBlock: '32',
    marginInline: '0',
    paddingBlockStart: '0',
    paddingBlockEnd: '16',
    paddingInline: 'band-edge',
    listStyle: 'none',
    scrollSnapType: 'x',
    scrollPaddingInline: 'band-edge',
  },
  '.cb-reel > ul > li': {
    flex: 'none',
    margin: '0',
    scrollSnapAlign: 'start',
  },
  '.cb-reel li img': {
    width: 'auto',
    maxWidth: 'none',
    height: 'reel-height',
    margin: '0',
    borderRadius: 'sm',
  },
  '.cb-reel li p': {
    marginBlockStart: '0',
    marginBlockEnd: '8',
    marginInline: '0',
    fontSize: '14',
  },
  '.bands .prose > p': {
    margin: '0',
    paddingBlockStart: '48',
    paddingBlockEnd: '32',
    paddingInline: 'gutter',
    borderBlockStart: 'soft',
    textAlign: 'center',
  },
  '.cb-beside > ul p:first-child': {
    fontFamily: 'heading',
    fontSize: '18',
    lineHeight: 'title',
    letterSpacing: 'heading',
  },
  '.cb-reel li p:last-child': {
    width: '0',
    minWidth: 'full',
  },
  '.cb-reel > table': {
    display: 'table',
    width: 'measure-page-fluid',
    tableLayout: 'fixed',
    border: 'none',
  },
  '.cb-reel :is(tr, th, td, tbody tr:hover td)': {
    paddingInline: '0',
    border: 'none',
    textAlign: 'start',
    background: 'transparent',
  },
  '.cb-reel thead tr': {
    borderBlockStart: 'strong',
  },
  '.cb-reel th': {
    paddingInlineEnd: '8',
    fontWeight: 'regular',
    verticalAlign: 'top',
    color: 'text-body',
  },
  '.cb-reel td': {
    paddingBlock: '0',
    fontFamily: 'heading',
    fontSize: 'fluid-32-5vw-51',
    lineHeight: 'tight',
    letterSpacing: 'heading',
    color: 'text',
  },
  '.cb-section.cb-host': {
    position: 'relative',
    background: 'accent',
    _upToMd: {
      paddingBlockEnd: '192',
    },
  },
  ".cb-host [src*='/brachio-ink']": {
    position: 'absolute',
    insetInlineEnd: '12%',
    insetBlockEnd: '0',
    width: 'auto',
    height: '88%',
    padding: '0',
    border: 'none',
    borderRadius: '0',
    background: 'transparent',
    _upToMd: {
      insetInlineEnd: 'gutter',
      height: '45%',
    },
  },
  ".cb-host > :not(p:has([src*='/brachio-ink']))": {
    position: 'relative',
    zIndex: '1',
  },
  '.cb-host > h2': {
    maxWidth: 'measure-hero',
    color: 'accent-soft',
  },
  '.cb-host .cb-button.alt': {
    borderColor: 'accent-soft',
    color: 'text',
    background: 'accent-soft',
  },
} satisfies GlobalStyleObject
