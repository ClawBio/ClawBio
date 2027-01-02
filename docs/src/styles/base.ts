import type { GlobalStyleObject } from '../../styled-system/types'

export const elements = {
  '*, ::before, ::after, ::backdrop': {
    boxSizing: 'border-box',
    margin: '0',
    padding: '0',
    border: 'none',
  },
  ':root': {
    colorScheme: 'light',
    textSizeAdjust: '100%',
    tabSize: '4',
    fontFamily: 'body',
    lineHeight: 'base',
    WebkitTapHighlightColor: 'transparent',
  },
  ':root.dark': {
    colorScheme: 'dark',
  },
  ':root:has(.menu-button.open, .page-menus .open, .search-dialog[open])': {
    overflow: 'hidden',
    scrollbarGutter: 'stable',
  },
  '::view-transition-group(*), ::view-transition-new(*)': {
    animationName: 'none',
  },
  '::view-transition-old(*)': {
    display: 'none',
  },
  '#app [hidden]': {
    overrule: 'hidden',
  },
  ':is(#app, dialog), :is(#app, dialog) *, :is(#app, dialog) ::before, :is(#app, dialog) ::after': {
    _motionReduce: { overrule: 'still' },
  },
  '[data-pause]': {
    _motionReduce: { overrule: 'hidden' },
  },
  body: {
    textRendering: 'optimizeLegibility',
    textAutospace: 'normal',
    textSpacingTrim: 'normal',
    color: 'text',
    backgroundColor: 'bg',
    fontSmoothing: 'antialiased',
  },
  a: {
    textDecoration: 'inherit',
    color: 'inherit',
  },
  'b, strong': {
    fontWeight: 'bold',
  },
  'code, kbd, pre': {
    fontFamily: 'mono',
    fontSize: 'glyph',
    textAutospace: 'no-autospace',
  },
  'ol, ul': {
    listStyle: 'none',
  },
  'img, svg, video, canvas': {
    display: 'block',
  },
  'img, video': {
    maxWidth: 'full',
    height: 'auto',
  },
  table: {
    borderColor: 'inherit',
    textIndent: '0',
  },
  'button, input, select': {
    borderRadius: '0',
    font: 'inherit',
    letterSpacing: 'inherit',
    color: 'inherit',
    backgroundColor: 'transparent',
  },
  'astro-island, astro-slot': {
    display: 'contents',
    background: 'inherit',
  },
  'button:enabled': {
    cursor: 'pointer',
  },
  'input::placeholder': {
    opacity: '1',
    color: 'text-muted',
  },
  'h1, h2, h3, h4, h5, h6, li, p': {
    overflowWrap: 'break-word',
  },
  'h1, h2, h3, h4, h5, h6': {
    fontSize: 'inherit',
    fontWeight: 'inherit',
  },
  q: {
    quotes: 'none',
  },
  '.cb-button': {
    display: 'inline-flex',
    alignItems: 'center',
    justifyContent: 'center',
    height: '40',
    paddingBlock: '0',
    paddingInline: '20',
    border: 'clear',
    borderRadius: 'sm',
    fontSize: '14',
    fontWeight: 'title',
    textAlign: 'center',
    textDecoration: 'none',
    whiteSpace: 'nowrap',
    transitionProperty: 'button',
    transitionDuration: '250',
  },
  '.cb-button.brand': {
    color: 'on-action',
    backgroundColor: 'action',
  },
  '.cb-button.brand:hover': {
    backgroundColor: 'action-hover',
  },
  '.cb-button.alt': {
    borderColor: 'border',
    color: 'text',
  },
  '.cb-button.alt:hover': {
    borderColor: 'border-strong',
  },
  '.cb-badge': {
    transform: 'up-2',
    display: 'inline-block',
    maxWidth: 'full',
    marginInlineStart: '2',
    paddingBlock: '0',
    paddingInline: '10',
    border: 'clear',
    borderRadius: 'sm',
    fontSize: '12',
    fontWeight: 'title',
    lineHeight: 'badge',
    whiteSpace: 'normal',
  },
  '.cb-badge.info': {
    color: 'text',
    backgroundColor: 'bg-3',
  },
  '.cb-badge.tip': {
    color: 'tip',
    backgroundColor: 'accent-soft',
  },
  '.cb-badge.warning': {
    color: 'warn',
    backgroundColor: 'warn-soft',
  },
  '.cb-badge.danger': {
    color: 'danger',
    backgroundColor: 'danger-soft',
  },
  '.cb-pause': {
    position: 'absolute',
    insetBlockStart: 'auto',
    insetBlockEnd: '12',
    insetInlineStart: 'auto',
    insetInlineEnd: '12',
    zIndex: '1',
    padding: '12',
    color: 'text-muted',
  },
  '.cb-tag': {
    display: 'inline-block',
    marginBlock: '2',
    marginInlineStart: '0',
    marginInlineEnd: '4',
    paddingBlock: '2',
    paddingInline: '8',
    borderRadius: 'sm',
    fontSize: '12',
    color: 'text-muted',
    background: 'bg-3',
  },
  '.small-line': {
    display: 'block',
    fontSize: '13',
    fontWeight: 'regular',
    color: 'text-muted',
  },
  '.small-control': {
    minHeight: '32',
    paddingBlock: '0',
    paddingInline: '12',
    border: 'line',
    borderRadius: 'sm',
    fontSize: '13',
    color: 'text',
  },
  '.small-control:hover': {
    borderColor: 'border-strong',
  },
  ':focus-visible': {
    outlineWidth: 'focus',
    outlineStyle: 'solid',
    outlineColor: 'var(--focus, {colors.focus})',
    outlineOffset: 'focus-offset',
  },
  ":is( .site-title, .bar-link, .search-button, .menu-button, .more-options > button, .page-menus a, .page-menus button, .backdrop > button, [role='tab'], .belt a, pre, table, ul ):focus-visible":
    {
      outlineOffset: '-line-4',
    },
} satisfies GlobalStyleObject

export const helpers = {
  '.visually-hidden': {
    position: 'absolute',
    overflow: 'hidden',
    width: 'line',
    height: 'line',
    whiteSpace: 'nowrap',
    clipPath: 'inset(50%)',
  },
  '.rex': {
    overflow: 'visible',
    display: 'block',
    width: 'full',
    height: 'auto',
    fill: 'currentColor',
  },
  '.beside': {
    position: 'absolute',
    insetInlineStart: 'off-screen',
  },
  "[class*='icon-']": {
    display: 'inline-block',
    width: 'glyph',
    height: 'glyph',
    backgroundColor: 'currentColor',
    mask: 'icon',
    _highContrast: {
      forcedColorAdjust: 'none',
      backgroundColor: 'canvas-text',
    },
  },
  '.icon-arrow-left, .icon-arrow-right': {
    '--icon': '{assets.arrow-right}',
  },
  '.icon-check': {
    '--icon': '{assets.check}',
  },
  '.icon-chevron-down, .icon-chevron-right, .icon-chevron-up': {
    '--icon': '{assets.caret-right}',
  },
  '.icon-ellipsis': {
    '--icon': '{assets.dots-three}',
  },
  '.icon-list': {
    '--icon': '{assets.list}',
  },
  '.icon-moon': {
    '--icon': '{assets.moon}',
  },
  '.icon-pause': {
    '--icon': '{assets.pause}',
  },
  '.icon-play': {
    '--icon': '{assets.play}',
  },
  '.icon-search': {
    '--icon': '{assets.magnifying-glass}',
  },
  '.icon-square-pen': {
    '--icon': '{assets.note-pencil}',
  },
  '.icon-star': {
    '--icon': '{assets.star}',
  },
  '.icon-sun': {
    '--icon': '{assets.sun}',
  },
  '.icon-text-align-start': {
    '--icon': '{assets.text-align-left}',
  },
  '.icon-x': {
    '--icon': '{assets.x}',
  },
  '.icon-simple-icons-github': {
    '--icon': '{assets.github}',
  },
  '.icon-arrow-left': {
    transform: 'turn-round',
  },
  '.icon-chevron-down': {
    transform: 'turn-right',
  },
  '.icon-chevron-up': {
    transform: 'turn-left',
  },
} satisfies GlobalStyleObject
