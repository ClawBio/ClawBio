<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { DINO_DRAWINGS } from '../shared/dinos.ts'
import { PauseButton, paused } from '../shared/motion.ts'
import { linkTo, newTab, withBase } from '../shared/links.ts'
import type { NextEvent, Photo } from './events.ts'

const { photo, next, labels } = defineProps<{
  photo: Photo
  next: NextEvent
  labels: { pause: string; play: string }
}>()
defineSlots<{ default: () => unknown }>()

const HERD = ['brachiosaurus', 'triceratops', 'raptor', 'spinosaurus', 'parasaurolophus', 'rex'] as const
const SCALE = 0.45

const styles = {
  hero: css({
    display: 'grid',
    position: 'relative',
    alignItems: 'center',
    minHeight: 'event-hero',
    paddingInline: 'band-edge',
    paddingBlockEnd: '96',
    paddingBlockStart: '64',
    color: 'text-body',
    background: 'bg',
    overflow: 'hidden',
    _after: {
      inset: '0',
      position: 'absolute',
      backgroundGradient: 'fade-corner',
      content: 'empty',
    },
    _upToLg: {
      display: 'block',
      minHeight: '0',
      paddingInline: 'gutter',
      paddingBlockEnd: '96',
      paddingBlockStart: '0',
      _after: {
        insetInline: '0',
        insetBlockEnd: 'auto',
        insetBlockStart: '0',
        height: 'reel-height',
        backgroundGradient: 'fade-up',
      },
    },
  }),
  photo: css({
    insetInlineEnd: '0',
    insetInlineStart: 'auto',
    insetBlockEnd: 'auto',
    insetBlockStart: '0',
    position: 'absolute',
    objectFit: 'cover',
    objectPosition: 'low',
    width: '62%',
    height: 'full',
    margin: '0',
    _upToLg: {
      position: 'static',
      maxWidth: 'none',
      width: 'bleed',
      height: 'reel-height',
      marginInline: '-gutter',
      marginBlock: '0',
    },
  }),
  words: css({
    zIndex: '1',
    position: 'relative',
  }),
  herd: css({
    display: 'flex',
    zIndex: '1',
    insetInline: 'gutter',
    insetBlockEnd: '0',
    insetBlockStart: 'auto',
    position: 'absolute',
    alignItems: 'flex-end',
    justifyContent: 'space-around',
    color: 'accent',
  }),
  rex: css({
    flex: 'none',
    fill: 'currentColor',
    _motionSafe: {
      '&.hopping': {
        animation: 'lift-on',
        '&:nth-child(2n)': {
          animationDirection: 'reverse',
        },
      },
    },
    _upToLg: {
      '&:nth-child(n + 3):nth-child(-n + 5)': {
        display: 'none',
      },
    },
  }),
  next: css({
    display: 'grid',
    alignItems: 'center',
    columnGap: '48',
    gridTemplateColumns: '1-auto',
    rowGap: '24',
    paddingInline: 'band-edge',
    paddingBlock: '36',
    background: 'accent-soft',
    '&.ticket': {
      gridTemplateColumns: 'auto-1-auto',
    },
    _upToLg: {
      gridTemplateColumns: '1',
      '&.ticket': {
        gridTemplateColumns: '1',
      },
    },
  }),
  date: css({
    maxWidth: 'measure-lead',
    margin: '0',
    color: 'accent',
    fontFamily: 'heading',
    fontSize: 'poster',
    letterSpacing: 'heading',
    lineHeight: 'hero',
  }),
  month: css({
    display: 'block',
    color: 'text',
    fontSize: '18',
    letterSpacing: 'normal',
    lineHeight: 'title',
  }),
  title: css({
    border: 'none',
    margin: '0',
    padding: '0',
    fontSize: 'fluid-22-3vw-32',
    lineHeight: 'tight',
  }),
  text: css({
    maxWidth: 'measure-lead',
    marginInline: '0',
    marginBlockEnd: '0',
    marginBlockStart: '12',
  }),
  facts: css({
    display: 'flex',
    columnGap: '24',
    rowGap: '4',
    marginInline: '0',
    marginBlockEnd: '0',
    marginBlockStart: '16',
    padding: '0',
    color: 'text',
    fontWeight: 'title',
    listStyle: 'none',
    flexWrap: 'wrap',
  }),
  fact: css({
    margin: '0',
  }),
}
</script>

<template>
  <div class="dark event-hero" :class="styles.hero">
    <img
      :class="styles.photo"
      :src="withBase(photo.src)"
      :alt="photo.alt"
      :width="photo.width"
      :height="photo.height"
      fetchpriority="high"
    />
    <div class="words" :class="styles.words"><slot /></div>
    <div class="herd" :class="styles.herd" aria-hidden="true">
      <svg
        v-for="id in HERD"
        :key="id"
        :class="[styles.rex, { hopping: !paused }]"
        :width="DINO_DRAWINGS[id].width * SCALE"
        :height="DINO_DRAWINGS[id].height * SCALE"
        :viewBox="`0 0 ${DINO_DRAWINGS[id].width} ${DINO_DRAWINGS[id].height}`"
      >
        <path :d="DINO_DRAWINGS[id].path" fill-rule="evenodd" />
      </svg>
    </div>
    <PauseButton class="cb-pause" :pause="labels.pause" :play="labels.play" />
  </div>
  <section class="next" :class="[styles.next, { ticket: next.date }]" aria-labelledby="next">
    <p v-if="next.date" :class="styles.date">
      {{ next.date.days }} <small :class="styles.month">{{ next.date.month }}</small>
      <small :class="styles.month">{{ next.date.weekdays }}</small>
    </p>
    <div>
      <h2 id="next" :class="styles.title">{{ next.title }}</h2>
      <p v-if="next.text" :class="styles.text">{{ next.text }}</p>
      <ul v-if="next.facts?.length" :class="styles.facts">
        <li v-for="f in next.facts" :key="f" :class="styles.fact">{{ f }}</li>
      </ul>
    </div>
    <div class="cb-actions">
      <a
        v-for="(l, i) in next.links"
        :key="l.href"
        class="cb-button no-icon"
        :class="i === 0 ? 'brand' : 'alt'"
        v-bind="linkTo(l.href)"
        >{{ l.text }}<span v-if="newTab(l.href)" class="visually-hidden">{{ newTab(l.href) }}</span></a
      >
    </div>
  </section>
</template>
