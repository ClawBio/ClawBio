<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { computed, onBeforeUnmount, onMounted, shallowRef, useTemplateRef, watch } from 'vue'
import { zeroToOne } from '../shared/numbers.ts'
import { calm } from '../../scripts/dom.ts'
import { withBase } from '../shared/links.ts'

const { name, starts } = defineProps<{
  name: string
  starts: number[]
  title: string
}>()
defineSlots<{ default: () => unknown }>()

const WORDS = {
  pause: 'Pause',
  play: 'Play',
  restart: 'Restart',
  full: 'Full screen',
  noVideo: 'The video did not play',
  noFull: 'Full screen is not available',
}
const SEEK_ERROR = 0.05

const video = useTemplateRef<HTMLVideoElement>('video')
const steps = useTemplateRef<HTMLElement>('steps')
const time = shallowRef(0)
const length = shallowRef(0)
const playing = shallowRef(false)
const headings = shallowRef<string[]>([])
const canFill = shallowRef(false)
const problem = shallowRef('')
let held = false
const isHeld = (): boolean => held
let seen: IntersectionObserver | undefined

const step = computed(() =>
  Math.max(
    0,
    starts.findLastIndex((s) => s <= time.value + SEEK_ERROR),
  ),
)
const played = (i: number): number => {
  const start = starts[i] ?? 0
  const end = starts[i + 1] ?? length.value
  return end > start ? zeroToOne((time.value - start) / (end - start)) : 0
}

async function play(): Promise<void> {
  try {
    await video.value?.play()
  } catch {
    const didStartAnyway = video.value?.paused === false
    playing.value = didStartAnyway
  }
}
async function playOnRequest(): Promise<void> {
  held = false
  await play()
  problem.value = !isHeld() && video.value?.paused === true ? WORDS.noVideo : ''
}
const hold = (): void => {
  held = true
  video.value?.pause()
}
async function toggle(): Promise<void> {
  if (playing.value) {
    hold()
  } else {
    await playOnRequest()
  }
}
function goTo(i: number): void {
  const start = starts[i]
  if (video.value && start !== undefined) {
    video.value.preload = 'auto'
    video.value.currentTime = start
    time.value = start
  }
}
function ready(): void {
  if (video.value) {
    length.value = video.value.duration
    video.value.currentTime = time.value
  }
}
async function fullScreen(): Promise<void> {
  try {
    await video.value?.requestFullscreen()
  } catch {
    problem.value = WORDS.noFull
  }
}
async function restart(): Promise<void> {
  goTo(0)
  await playOnRequest()
}
const items = (): Element[] => [...(steps.value?.querySelector('ol')?.children ?? [])]
function showStep(): void {
  for (const [i, li] of items().entries()) {
    li.classList.toggle('on', i === step.value)
  }
}

watch(step, showStep)
onMounted(() => {
  headings.value = items().map((li) => li.firstElementChild?.textContent ?? '')
  showStep()
  canFill.value = document.fullscreenEnabled
  held = calm()
  seen = new IntersectionObserver((entries) => {
    if (!entries.some((e) => e.isIntersecting)) {
      video.value?.pause()
    } else if (!held) {
      void play()
    }
  })
  if (video.value) {
    seen.observe(video.value)
  }
})
onBeforeUnmount(() => {
  seen?.disconnect()
})

const styles = {
  stepVideo: css({
    display: 'grid',
    columnGap: '16',
    rowGap: '12',
    _aboveMd: {
      gridTemplateColumns: '1-steps',
    },
  }),
  video: css({
    border: 'line',
    borderRadius: 'sm',
    width: 'full',
  }),
  side: css({
    display: 'grid',
    gap: '8',
    alignContent: 'space-between',
  }),
  list: css({
    margin: '0',
    padding: '0',
    listStyle: 'none',
    _upToMd: {
      display: 'flex',
    },
  }),
  part: css({
    margin: '0',
    _upToMd: {
      flex: '1',
    },
  }),
  step: css({
    position: 'relative',
    width: 'full',
    minHeight: 'target-min',
    paddingInline: '8',
    paddingBlock: '2',
    color: 'text-muted',
    fontSize: '13',
    textAlign: 'start',
    _hover: {
      color: 'text',
    },
    '&[aria-current]': {
      color: 'text',
      background: 'bg-3',
      _before: {
        insetBlock: '0',
        insetInlineEnd: 'auto',
        insetInlineStart: '0',
        position: 'absolute',
        width: 'line-2',
        background: 'accent',
        content: 'empty',
      },
    },
    _upToMd: {
      textAlign: 'center',
    },
  }),
  name: css({
    _upToMd: {
      display: 'none',
    },
  }),
  progress: css({
    insetInline: '0',
    insetBlockEnd: '0',
    insetBlockStart: 'auto',
    position: 'absolute',
    width: 'full',
    height: 'line-2',
    fill: 'accent',
  }),
  controls: css({
    display: 'flex',
    gap: '6',
  }),
  control: css({
    position: 'relative',
    border: 'line',
    borderRadius: 'sm',
    minHeight: 'target-min',
    paddingInline: '8',
    paddingBlock: '2',
    color: 'text-muted',
    fontSize: '13',
    textAlign: 'start',
    _hover: {
      color: 'text',
    },
  }),
  steps: css({
    gridColumn: 'all',
  }),
}
</script>

<template>
  <section class="step-video" :class="styles.stepVideo" :aria-label="title">
    <video
      ref="video"
      :class="styles.video"
      muted
      playsinline
      preload="none"
      width="1280"
      height="720"
      :poster="withBase(`/docs/assets/videos/${name}.webp`)"
      :src="withBase(`/docs/assets/videos/${name}.mp4`)"
      @loadedmetadata="ready"
      @timeupdate="time = video?.currentTime ?? 0"
      @play="playing = true"
      @pause="playing = false"
      @ended="held = true"
    >
      <track kind="captions" srclang="en" label="English" :src="withBase('/docs/assets/silent.vtt')" />
    </video>
    <div :class="styles.side">
      <ol class="list" :class="styles.list">
        <li v-for="(start, i) in starts" :key="start" :class="styles.part">
          <button
            :class="styles.step"
            type="button"
            :aria-label="`${i + 1}. ${headings[i] ?? ''}`"
            :aria-current="i === step ? 'step' : undefined"
            @click="goTo(i)"
          >
            {{ i + 1 }}<span :class="styles.name">{{ `. ${headings[i] ?? ''}` }}</span>
            <svg
              v-if="i === step"
              :class="styles.progress"
              viewBox="0 0 1 1"
              preserveAspectRatio="none"
              aria-hidden="true"
            >
              <rect :width="played(i)" height="1" />
            </svg>
          </button>
        </li>
      </ol>
      <div class="controls" :class="styles.controls">
        <button :class="styles.control" type="button" @click="toggle">{{ playing ? WORDS.pause : WORDS.play }}</button>
        <button :class="styles.control" type="button" @click="restart">{{ WORDS.restart }}</button>
        <button v-if="canFill" :class="styles.control" type="button" @click="fullScreen">{{ WORDS.full }}</button>
        <span role="status">{{ problem }}</span>
      </div>
    </div>
    <div
      ref="steps"
      class="steps"
      :class="styles.steps"
      :aria-live="playing ? 'off' : 'polite'"
      @pointerdown="hold"
      @focusin="hold"
    >
      <slot></slot>
    </div>
  </section>
</template>
