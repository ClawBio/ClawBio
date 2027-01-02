import type { GlobalStyleObject } from '../../styled-system/types'

export const componentContent = {
  '.bench-hero .words h1': {
    marginBlockStart: '16',
    marginBlockEnd: '0',
    marginInline: '0',
    fontSize: 'fluid-32-5vw-51',
    lineHeight: 'hero',
  },
  '.bench-hero .words p:last-child': {
    maxWidth: 'measure-hero',
    marginBlockStart: '24',
    marginBlockEnd: '0',
    marginInline: '0',
    fontSize: '17-6',
  },
  '.bench-hero .words h1 em': {
    color: 'text',
    _motionSafe: {
      transitionProperty: 'color',
      transitionDuration: '300',
    },
  },
  '.bench-hero .words h1 em:nth-child(2)': {
    color: 'danger',
  },
  '.bench-hero .words h1 em:nth-child(3)': {
    color: 'accent',
  },
  '.bench-hero.test .words h1 em:not(:nth-child(1))': {
    _motionSafe: {
      color: 'text-muted',
    },
  },
  '.bench-hero.publish .words h1 em:not(:nth-child(2))': {
    _motionSafe: {
      color: 'text-muted',
    },
  },
  '.herd .words > *': {
    pointerEvents: 'auto',
  },
  '.herd .words h1': {
    marginBlockEnd: '16',
    fontSize: 'hero',
    lineHeight: 'hero',
  },
  '.herd .words p': {
    maxWidth: 'measure-hero',
    fontSize: '18',
  },
  '.hatch .next .cb-actions': {
    justifyContent: 'center',
  },
  '.event-hero .words h1': {
    maxWidth: 'measure-hero',
    margin: '0',
    fontSize: 'hero',
    lineHeight: 'hero',
  },
  '.event-hero .words p': {
    maxWidth: 'measure-event',
    marginBlockStart: '20',
    marginBlockEnd: '32',
    marginInline: '0',
    fontSize: '18',
  },
  '.demo svg text': {
    stroke: 'bg-2',
    strokeWidth: '3',
    paintOrder: 'stroke',
    fontFamily: 'body',
  },
  '.demo svg :is(.on-accent, .on-paper, .on-paper-strong)': {
    stroke: 'none',
  },
  '.demo svg .ink': {
    fill: 'text',
  },
  '.demo svg .ink-strong': {
    fontWeight: 'bold',
    fill: 'text',
  },
  '.demo svg .ink-muted': {
    fill: 'text-muted',
  },
  '.demo svg .ink-accent': {
    fontWeight: 'bold',
    fill: 'accent-hover',
  },
  '.demo svg .ink-warn': {
    fontWeight: 'bold',
    fill: 'warn',
  },
  '.demo svg .ink-danger': {
    fontWeight: 'bold',
    fill: 'danger',
  },
  '.demo svg .on-accent': {
    fontWeight: 'bold',
    fill: 'on-accent',
  },
  '.demo svg .mono': {
    fontFamily: 'mono',
    fill: 'accent',
  },
  '.demo svg .on-paper': {
    fill: 'on-paper',
  },
  '.demo svg .on-paper-strong': {
    fontWeight: 'bold',
    fill: 'on-paper',
  },
  '.demo svg .accent': {
    fill: 'accent',
  },
  '.demo svg .accent-dim': {
    fill: 'accent-dim',
  },
  '.demo svg .warn': {
    fill: 'warn',
  },
  '.demo svg .danger': {
    fill: 'danger',
  },
  '.demo svg .info': {
    fill: 'info',
  },
  '.demo svg .muted': {
    fill: 'text-muted',
  },
  '.demo svg .faint': {
    fill: 'border-strong',
  },
  '.demo svg .surface': {
    fill: 'bg-3',
  },
  '.demo svg .raised': {
    fill: 'border',
  },
  '.demo svg .lead': {
    fill: 'text',
  },
  '.demo svg .paper': {
    fill: 'paper',
  },
  '.demo svg .paper-mark': {
    fill: 'paper-mark',
  },
  '.demo svg .stain': {
    fill: 'stain',
  },
  '.demo svg .nucleus': {
    fill: 'nucleus',
  },
  '.demo svg .line': {
    stroke: 'border',
  },
  '.demo svg .line-accent': {
    fill: 'none',
    stroke: 'accent',
  },
  '.demo svg .line-warn': {
    fill: 'none',
    stroke: 'warn',
  },
  '.demo svg .line-danger': {
    fill: 'none',
    stroke: 'danger',
  },
  '.demo svg .line-muted': {
    fill: 'none',
    stroke: 'text-muted',
  },
  '.demo svg .line-threshold': {
    stroke: 'warn',
    strokeDasharray: 'long-dashes',
  },
  '.demo svg .paper-line': {
    stroke: 'paper-mark',
  },
  '.demo svg .ring-accent': {
    fill: 'none',
    stroke: 'accent',
  },
  '.demo svg .group-0': {
    fill: 'accent',
  },
  '.demo svg .group-0-line': {
    stroke: 'accent',
  },
  '.demo svg .group-1': {
    fill: 'info',
  },
  '.demo svg .group-1-line': {
    stroke: 'info',
  },
  '.demo svg .group-2': {
    fill: 'warn',
  },
  '.demo svg .group-2-line': {
    stroke: 'warn',
  },
  '.demo svg .group-3': {
    fill: 'danger',
  },
  '.demo svg .group-3-line': {
    stroke: 'danger',
  },
  '.demo svg .group-4': {
    fill: 'theme-lifestyle',
  },
  '.demo svg .group-4-line': {
    stroke: 'theme-lifestyle',
  },
  '.demo svg .group-5': {
    fill: 'text-muted',
  },
  '.demo svg .group-5-line': {
    stroke: 'text-muted',
  },
  '.step-video .steps ol > li': {
    display: 'grid',
    visibility: 'hidden',
    gridArea: 'first',
    rowGap: '8',
    columnGap: '16',
    alignContent: 'start',
    minWidth: '0',
    margin: '0',
  },
  '.step-video .steps ol > li.on': {
    visibility: 'visible',
  },
  '.step-video .steps ol > li:first-child:not(:has(~ .on))': {
    visibility: 'visible',
  },
  '.step-video .steps p': {
    margin: '0',
    fontSize: '14',
    lineHeight: 'text',
  },
  ".step-video .steps div[class*='language-']": {
    margin: '0',
    borderRadius: 'sm',
  },
  '.step-video .steps pre': {
    maxHeight: 'steps-code',
    paddingBlock: '12',
    paddingInline: '0',
  },
  '.step-video .steps pre code': {
    width: 'auto',
    paddingInlineStart: '12',
    paddingInlineEnd: '48',
    fontSize: '13',
    whiteSpace: 'pre-wrap',
    overflowWrap: 'anywhere',
  },
  '.step-video .steps button.copy': {
    insetBlockStart: '4',
    insetInlineEnd: '4',
    opacity: '1',
  },
  '.step-video .steps span.lang': {
    display: 'none',
  },
  '.step-video .steps .cb-note': {
    gridColumn: 'all',
    margin: '0',
    paddingInlineStart: '12',
  },
  '.step-video .steps .cb-note p': {
    display: 'inline',
    fontSize: '13',
  },
  '.step-video .steps ol > li > p:first-child': {
    _aboveMd: {
      display: 'none',
    },
  },
  '.step-video .steps ol > li:has(> div)': {
    _aboveMd: {
      gridTemplateColumns: '2-3',
    },
  },
  '.search-dialog .search-results > .hit': {
    display: 'block',
    paddingBlock: '8',
    paddingInline: '12',
    border: 'line',
    borderRadius: 'md',
    scrollMargin: '16',
  },
  ".search-dialog .search-results > .hit[aria-selected='true']": {
    borderColor: 'accent',
  },
  '.search-dialog .search-results .title': {
    fontWeight: 'title',
  },
  '.search-dialog .search-results .excerpt': {
    marginBlockStart: '4',
    fontSize: '13',
    color: 'text-body',
  },
  '.search-dialog .search-results mark': {
    color: 'text',
    background: 'accent-soft',
  },
} satisfies GlobalStyleObject
