import type { GlobalStyleObject } from '../../styled-system/types'

export const deck = {
  ':root:has(.cb-deck), :root:has(.cb-deck) body, :root:has(.cb-deck) #app, :root:has(.cb-deck) .deck-page, .deck-page div:has(> .cb-deck), .deck-page div:has(> div > .cb-deck), .cb-deck':
    {
      height: 'full',
      overflow: 'hidden',
    },
  ':root:has(.cb-deck) body': {
    fontSize: '18-4',
  },
  '.cb-deck': {
    background: 'bg',
    color: 'text',
    fontFamily: 'body',
  },
  '.cb-deck .deck': {
    position: 'relative',
    width: 'full',
    height: 'full',
  },
  '.cb-deck .slide': {
    position: 'absolute',
    inset: '0',
    display: 'flex',
    flexDirection: 'column',
    justifyContent: 'safe center',
    alignItems: 'center',
    overflowX: 'hidden',
    overflowY: 'auto',
    paddingBlock: '64',
    paddingInline: '96',
    opacity: '0',
    pointerEvents: 'none',
    visibility: 'hidden',
    transition: 'slide',
    _upToMd: {
      insetBlockEnd: '80',
      paddingBlock: '32',
      paddingInline: '32',
    },
  },
  '.cb-deck .slide.active': {
    opacity: '1',
    pointerEvents: 'auto',
    visibility: 'visible',
  },
  '.cb-deck .slide-inner': {
    maxWidth: 'deck-max',
    width: 'full',
  },
  '.cb-deck :is(h1, .section-slide h2)': {
    color: 'text',
    fontSize: 'fluid-32-5vw-51',
    fontWeight: 'extrabold',
    lineHeight: 'tight',
    marginBlockEnd: '16',
    letterSpacing: 'heading',
  },
  '.cb-deck :is(h1, .section-slide h2) em': {
    fontStyle: 'normal',
    color: 'accent',
  },
  '.cb-deck h2': {
    fontSize: 'fluid-22-3vw-32',
    fontWeight: 'bold',
    marginBlockEnd: '16',
    color: 'accent',
  },
  '.cb-deck h3': {
    fontSize: '19-2',
    fontWeight: 'semibold',
    marginBlockEnd: '9-6',
    color: 'link',
  },
  '.cb-deck p': {
    fontSize: '18-4',
    lineHeight: 'relaxed',
    color: 'text-muted',
    marginBlockEnd: '12-8',
  },
  '.cb-deck .big': {
    fontSize: '21-6',
  },
  '.cb-deck :is(h1, .section-slide h2) .big': {
    display: 'block',
    marginBlockStart: '16',
    fontWeight: 'regular',
    lineHeight: 'relaxed',
    letterSpacing: 'normal',
    color: 'text-muted',
  },
  '.cb-deck .bright': {
    color: 'text',
  },
  '.cb-deck .green': {
    color: 'accent',
  },
  '.cb-deck .yellow': {
    color: 'warn',
  },
  '.cb-deck strong': {
    color: 'text',
  },
  '.cb-deck ul, .cb-deck ol': {
    paddingInlineStart: '24',
    marginBlockEnd: '16',
  },
  '.cb-deck li': {
    fontSize: '17-6',
    lineHeight: 'relaxed',
    color: 'text-muted',
    marginBlockEnd: '8',
  },
  '.cb-deck li strong': {
    color: 'text',
  },
  '.cb-deck .stats': {
    display: 'grid',
    gridTemplateColumns: '4',
    gap: '19-2',
    marginBlock: '24',
    marginInline: '0',
    _upToMd: {
      gridTemplateColumns: '2',
    },
  },
  '.cb-deck .stat': {
    textAlign: 'center',
    padding: '24',
    background: 'bg-2',
    border: 'line',
    borderRadius: '2xl',
    _upToMd: {
      paddingBlock: '16',
      paddingInline: '8',
    },
  },
  '.cb-deck .stat .num': {
    fontSize: '40',
    fontWeight: 'extrabold',
    color: 'accent',
    display: 'block',
    _upToMd: {
      fontSize: '24',
    },
  },
  '.cb-deck .stat .label': {
    fontSize: '13-6',
    color: 'text-muted',
    marginBlockStart: '4-8',
  },
  '.cb-deck .card-grid': {
    display: 'grid',
    gridTemplateColumns: 'content-2',
    gap: '16',
    marginBlock: '16',
    marginInline: '0',
    _upToMd: {
      gridTemplateColumns: 'content',
    },
  },
  '.cb-deck .card-grid.three': {
    gridTemplateColumns: 'content-3',
    _upToMd: {
      gridTemplateColumns: 'content',
    },
  },
  '.cb-deck .card': {
    background: 'bg-2',
    border: 'line',
    borderRadius: 'xl',
    paddingBlock: '19-2',
    paddingInline: '24',
  },
  '.cb-deck .card h3': {
    marginBlockEnd: '6-4',
  },
  '.cb-deck .card p': {
    fontSize: '15-2',
    marginBlockEnd: '0',
  },
  '.cb-deck table': {
    position: 'relative',
    display: 'block',
    width: 'full',
    overflowX: 'auto',
    borderCollapse: 'collapse',
    marginBlock: '16',
    marginInline: '0',
  },
  '.cb-deck th': {
    textAlign: 'left',
    paddingBlock: '11-2',
    paddingInline: '16',
    background: 'bg-2',
    color: 'text',
    fontSize: '13-6',
    textTransform: 'uppercase',
    letterSpacing: 'label',
    borderBlockEnd: 'line-2',
  },
  '.cb-deck td': {
    paddingBlock: '11-2',
    paddingInline: '16',
    borderBlockEnd: 'line',
    color: 'text-muted',
    fontSize: '16',
  },
  '.cb-deck .pipeline': {
    display: 'flex',
    alignItems: 'center',
    justifyContent: 'center',
    rowGap: '16',
    columnGap: '40',
    flexWrap: 'wrap',
    marginBlock: '32',
    marginInline: '0',
  },
  '.cb-deck .pipeline-step': {
    position: 'relative',
    background: 'bg-2',
    border: 'line',
    borderRadius: 'lg',
    paddingBlock: '12-8',
    paddingInline: '19-2',
    fontWeight: 'semibold',
    fontSize: '16',
    color: 'text',
  },
  '.cb-deck .pipeline-step.active-step': {
    borderColor: 'accent',
    color: 'accent',
    background: 'accent-tint-8',
  },
  '.cb-deck .pipeline-step + .pipeline-step::before': {
    position: 'absolute',
    insetBlockStart: '50%',
    insetInlineEnd: 'full-8',
    translate: 'up-half',
    color: 'text-muted',
    fontSize: '20-8',
    content: 'arrow',
  },
  '.cb-deck .callout': {
    borderInlineStart: 'accent-4',
    background: 'accent-tint-6',
    paddingBlock: '19-2',
    paddingInline: '24',
    borderStartStartRadius: '0',
    borderStartEndRadius: 'lg',
    borderEndEndRadius: 'lg',
    borderEndStartRadius: '0',
    marginBlock: '24',
    marginInline: '0',
  },
  '.cb-deck .callout.warn': {
    borderInlineStartColor: 'warn',
    background: 'warn-tint-6',
  },
  '.cb-deck .callout.danger': {
    borderInlineStartColor: 'danger',
    background: 'danger-tint-6',
  },
  '.cb-deck .callout p': {
    marginBlockEnd: '0',
  },
  '.cb-deck .badge': {
    display: 'inline-block',
    fontSize: '12',
    fontWeight: 'bold',
    paddingBlock: '3-2',
    paddingInline: '9-6',
    borderRadius: 'full',
    textTransform: 'uppercase',
    letterSpacing: 'step',
  },
  '.cb-deck .tier-1': {
    background: 'advanced-bg',
    color: 'danger',
  },
  '.cb-deck .tier-2': {
    background: 'intermediate-bg',
    color: 'warn',
  },
  '.cb-deck .tier-3': {
    background: 'accent-soft',
    color: 'tip',
  },
  '.cb-deck .compare': {
    display: 'grid',
    gridTemplateColumns: 'content-2',
    gap: '32',
    marginBlock: '16',
    marginInline: '0',
    _upToMd: {
      gridTemplateColumns: 'content',
    },
  },
  '.cb-deck .compare-col': {
    padding: '24',
    borderRadius: 'xl',
  },
  '.cb-deck .compare-col.old': {
    background: 'danger-soft',
    border: 'danger-tint',
  },
  '.cb-deck .compare-col.new': {
    background: 'accent-tint-6',
    border: 'accent-tint',
  },
  '.cb-deck code': {
    background: 'bg-2',
    border: 'line',
    borderRadius: 'sm',
    paddingBlock: '2-4',
    paddingInline: '6-4',
    fontFamily: 'mono-sf',
    fontSize: 'em-90',
    color: 'link',
  },
  '.cb-deck .center': {
    textAlign: 'center',
  },
  '.cb-deck .center h1, .cb-deck .center h2, .cb-deck .center p': {
    textAlign: 'center',
  },
  '.cb-deck .controls': {
    position: 'fixed',
    insetBlockEnd: '24',
    insetInlineEnd: '32',
    display: 'flex',
    gap: '8',
    zIndex: '100',
  },
  '.cb-deck .controls button': {
    background: 'bg-2',
    border: 'line',
    color: 'text',
    paddingBlock: '8',
    paddingInline: '16',
    borderRadius: 'md',
    cursor: 'pointer',
    fontSize: '14-4',
  },
  '.cb-deck .controls button:hover': {
    background: 'bg-3',
  },
  '.cb-deck .controls button:disabled': {
    opacity: 'disabled',
    cursor: 'default',
  },
  '.cb-deck .progress': {
    position: 'fixed',
    insetBlockStart: '0',
    insetInlineStart: '0',
    display: 'block',
    width: 'full',
    height: 'line-3',
    fill: 'accent',
    zIndex: '100',
    pointerEvents: 'none',
  },
  '.cb-deck .progress rect': {
    transitionProperty: 'width',
    transitionDuration: '300',
  },
  '.cb-deck .counter': {
    position: 'fixed',
    insetBlockEnd: 'deck-edge',
    insetInlineStart: '32',
    fontSize: '13-6',
    color: 'text-muted',
    zIndex: '100',
  },
  '.cb-deck .title-slide': {
    backgroundGradient: 'glow-accent',
  },
  '.cb-deck .title-badge': {
    display: 'inline-flex',
    alignItems: 'center',
    gap: '8',
    background: 'accent-soft',
    border: 'accent-line',
    color: 'accent',
    fontSize: '13-6',
    fontWeight: 'semibold',
    letterSpacing: 'meta',
    textTransform: 'uppercase',
    paddingBlock: '4-8',
    paddingInline: '16',
    borderRadius: 'full',
    marginBlockEnd: '24',
  },
  '.cb-deck .title-badge img': {
    height: 'deck-dot',
    width: 'deck-dot',
    borderRadius: 'half',
    objectFit: 'cover',
  },
  '.cb-deck .section-slide': {
    backgroundGradient: 'glow-middle',
  },
  '.cb-deck-gwas .title-slide': {
    backgroundGradient: 'glow-link',
  },
} satisfies GlobalStyleObject

export const deckInside = {
  '.cb-deck .blue, .cb-deck td a': {
    color: 'link',
  },
  '.cb-deck .red': {
    color: 'danger',
  },
  '.cb-deck .muted': {
    color: 'text',
    background: 'text-muted-tint-15',
  },
  '.cb-deck .tinted': {
    borderColor: 'link-tint-20',
    background: 'link-tint-6',
  },
  '.cb-deck .space-above-small': {
    marginBlockStart: '8',
  },
  '.cb-deck .space-above': {
    marginBlockStart: '16',
  },
  '.cb-deck .space-above-large': {
    marginBlockStart: '24',
  },
  '.deck-page .cb-deck .deck': {
    height: 'below-nav',
  },
  '.deck-page .cb-deck .progress': {
    insetBlockStart: 'nav-height',
  },
  '.deck-page .header-anchor': {
    display: 'none',
  },
  ':root:has(.deck-page)': {
    _motionReduce: {
      scrollBehavior: 'auto',
    },
  },
  '.deck-page *, .deck-page *::before, .deck-page *::after': {
    _motionReduce: {
      animationName: 'none',
    },
  },
} satisfies GlobalStyleObject

export const deckReset = {
  ':where(.deck-page) *, :where(.deck-page) ::before, :where(.deck-page) ::after': {
    all: 'revert',
  },
} satisfies GlobalStyleObject
