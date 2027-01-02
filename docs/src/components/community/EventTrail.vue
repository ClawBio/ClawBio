<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { computed, useTemplateRef } from 'vue'
import PixelRex from '../shared/PixelRex.vue'
import TrailMap from './TrailMap.vue'
import { linkTo, newTab, withBase } from '../shared/links.ts'
import type { Link } from '../shared/links.ts'
import type { CityName, SpotName } from './trail-map.ts'
import { useEventTrail } from './use-event-trail.ts'

interface Stop {
  date: string
  short: string
  title: string
  venue: string
  text: string
  place?: CityName
  spot?: SpotName
  figure?: string
  image?: string
  links: readonly Link[]
}

const { stops, labels } = defineProps<{
  stops: readonly [Stop, ...Stop[]]
  labels: { play: string; pause: string; online: string; map: string; list: string }
}>()

const route = computed(() => stops.flatMap((s) => (s.place ? [s.place] : [])))
const { at, playing, moving, scrolled, rex, passed, play, choose } = useEventTrail(() => stops, {
  trail: useTemplateRef<HTMLElement>('trail'),
  stage: useTemplateRef<HTMLElement>('stage'),
  buttons: useTemplateRef<HTMLElement[]>('buttons'),
})
const stop = computed(() => stops[at.value] ?? stops[0])
const where = computed(() => ({ city: stop.value.place, spot: stop.value.spot }))

const styles = {
  trail: css({
    marginBlockEnd: '24',
  }),
  stage: css({
    _trailFollowsScroll: {
      display: 'flex',
      insetBlockStart: 'nav-height',
      position: 'sticky',
      gap: '12',
      flexDirection: 'column',
      justifyContent: 'center',
      height: 'below-nav-min',
      paddingBlock: '12',
    },
    _trailOnPhone: {
      insetBlockStart: '0',
      height: 'viewport-min',
    },
  }),
  play: css({
    borderRadius: 'sm',
    minHeight: 'control-height',
    marginInline: '0',
    marginBlockEnd: '24',
    marginBlockStart: '8',
    paddingInline: '20',
    paddingBlock: '0',
    color: 'on-action',
    fontSize: '15',
    fontWeight: 'title',
    background: 'action',
    _hover: {
      background: 'action-hover',
    },
    _trailFollowsScroll: {
      flex: 'none',
      alignSelf: 'start',
      marginBlockEnd: '0',
      marginBlockStart: '0',
    },
  }),
  trip: css({
    display: 'grid',
    gap: '32',
    alignItems: 'center',
    gridTemplateColumns: '7-4',
    _belowLg: {
      gridTemplateColumns: '1',
    },
    _trailFollowsScroll: {
      flexBasis: 'stop-height',
      flexGrow: '0',
      flexShrink: '1',
      minHeight: '0',
      margin: '0',
    },
    _trailInOneColumn: {
      gap: '12',
      flexBasis: '0',
      flexGrow: '1',
      flexShrink: '1',
      gridTemplateRows: 'auto-1',
    },
  }),
  map: css({
    position: 'relative',
  }),
  online: css({
    insetInlineEnd: 'auto',
    insetInlineStart: 'south-atlantic',
    insetBlockEnd: '48',
    insetBlockStart: 'auto',
    position: 'absolute',
    borderRadius: 'sm',
    margin: '0',
    paddingInline: '12',
    paddingBlock: '4',
    color: 'bg',
    fontSize: '14',
    background: 'text',
  }),
  card: css({
    border: 'line',
    borderRadius: 'sm',
    minHeight: 'stop-height',
    background: 'bg',
    overflow: 'hidden',
    _trailFollowsScroll: {
      display: 'flex',
      flexDirection: 'column',
      height: 'full',
      minHeight: '0',
    },
  }),
  picture: css({
    display: 'grid',
    position: 'relative',
    aspectRatio: 'video',
    color: 'accent',
    background: 'bg-3',
    overflow: 'hidden',
    placeItems: 'center',
    _trailFollowsScroll: {
      flexBasis: '0',
      flexGrow: '1',
      flexShrink: '1',
      minHeight: '0',
    },
  }),
  photo: css({
    position: 'absolute',
    objectFit: 'cover',
    width: 'full',
    height: 'full',
    margin: '0',
  }),
  rex: css({
    width: '34%',
  }),
  words: css({
    paddingInline: '20',
    paddingBlockEnd: '20',
    paddingBlockStart: '16',
    _trailOnPhone: {
      paddingInline: '16',
      paddingBlockEnd: '12',
      paddingBlockStart: '12',
      fontSize: '15',
    },
  }),
  date: css({
    marginInline: '0',
    marginBlockEnd: '8',
    marginBlockStart: '0',
    color: 'text-muted',
    fontSize: '14',
    lineHeight: 'text',
  }),
  title: css({
    marginInline: '0',
    marginBlockEnd: '8',
    marginBlockStart: '0',
    fontSize: '21-6',
    lineHeight: 'title',
  }),
  about: css({
    marginInline: '0',
    marginBlockEnd: '8',
    marginBlockStart: '0',
    lineHeight: 'text',
  }),
  figure: css({
    marginInline: '0',
    marginBlockEnd: '8',
    marginBlockStart: '0',
    color: 'accent',
    fontWeight: 'title',
    lineHeight: 'text',
  }),
  links: css({
    display: 'flex',
    columnGap: '16',
    rowGap: '4',
    marginInline: '0',
    marginBlockEnd: '8',
    marginBlockStart: '0',
    lineHeight: 'text',
    flexWrap: 'wrap',
  }),
  stops: css({
    display: 'flex',
    position: 'relative',
    gap: '8',
    marginBlockStart: '24',
    paddingInline: '4',
    paddingBlockEnd: '12',
    paddingBlockStart: '4',
    overflowX: 'auto',
    _trailFollowsScroll: {
      flex: 'none',
      marginBlockStart: '0',
    },
  }),
  stop: css({
    flexBasis: 'auto',
    flexGrow: '1',
    flexShrink: '0',
    border: 'strong',
    borderRadius: 'sm',
    minWidth: 'stop-width',
    padding: '8',
    color: 'text',
    fontSize: '14',
    fontWeight: 'title',
    textAlign: 'start',
    background: 'bg',
    _hover: {
      borderColor: 'accent',
    },
    _pressed: {
      borderColor: 'on-action',
      borderBlockEndWidth: '3',
      paddingBlockEnd: '8-less-line-2',
      color: 'on-action',
      background: 'action',
      _hover: {
        borderColor: 'on-action',
      },
    },
  }),
  stopDate: css({
    '&.chosen': {
      color: 'inherit',
    },
  }),
  passed: css({
    display: 'block',
    width: 'full',
    height: '4',
    fill: 'art',
    background: 'border',
    _trailFollowsScroll: {
      flex: 'none',
      margin: '0',
    },
  }),
  share: css({
    display: 'none',
    _trailFollowsScroll: {
      display: 'block',
      height: 'story-step-phone',
    },
  }),
}
</script>

<template>
  <div ref="trail" class="trail" :class="styles.trail">
    <div ref="stage" class="stage" :class="styles.stage">
      <button type="button" class="play" :class="styles.play" @click="play">
        {{ playing ? labels.pause : labels.play }}
      </button>
      <div :class="styles.trip">
        <div class="map" :class="[styles.map, { running: moving }]">
          <TrailMap :rex="rex" :route="route" :at="where" :label="labels.map" />
          <p v-if="!stop.place" :class="styles.online">{{ labels.online }}</p>
        </div>
        <article :class="styles.card" :aria-live="scrolled ? 'off' : 'polite'">
          <div :class="styles.picture">
            <img
              v-if="stop.image"
              :class="styles.photo"
              :src="withBase(stop.image)"
              alt=""
              width="800"
              height="450"
              decoding="async"
            />
            <PixelRex v-else :class="styles.rex" />
          </div>
          <div class="words" :class="styles.words">
            <p :class="styles.date">{{ stop.date }}</p>
            <h3 :class="styles.title">{{ stop.title }}</h3>
            <p :class="styles.about">{{ stop.venue }}. {{ stop.text }}</p>
            <p v-if="stop.figure" :class="styles.figure">{{ stop.figure }}</p>
            <p :class="styles.links">
              <a
                v-for="l in stop.links"
                :key="l.href"
                v-bind="linkTo(l.href)"
                :aria-label="`${l.text}: ${stop.title}${newTab(l.href)}`"
                >{{ l.text }}</a
              >
            </p>
          </div>
        </article>
      </div>
      <div class="stops" :class="styles.stops" role="group" :aria-label="labels.list">
        <button
          v-for="(s, i) in stops"
          :key="s.short"
          ref="buttons"
          :class="styles.stop"
          type="button"
          :aria-pressed="i === at"
          @click="choose(i)"
        >
          <small class="small-line" :class="[styles.stopDate, { chosen: i === at }]">{{
            s.date.replace(/ \d{4}$/u, '')
          }}</small>
          {{ s.short }}
        </button>
      </div>
      <svg :class="styles.passed" viewBox="0 0 100 1" preserveAspectRatio="none" aria-hidden="true">
        <rect :width="passed * 100" height="1" />
      </svg>
    </div>
    <div v-for="s in stops" :key="s.short" :class="styles.share" aria-hidden="true" />
  </div>
</template>
