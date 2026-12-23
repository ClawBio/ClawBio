<script setup lang="ts">
// A tutorial video that fits on one laptop screen: its steps are beside it, to jump to, and the step that
// is playing is underneath, with what to copy. The steps are the numbered list in the slot (Markdown), so
// the words and the code blocks stay on the page; `starts` says when each one begins, in seconds.
import { computed, onBeforeUnmount, onMounted, ref, useTemplateRef, watch } from 'vue'
import { withBase } from 'vitepress'

const { name, starts } = defineProps<{
  /** The video's file name in public/assets/videos/, without its extension. */
  name: string
  starts: number[]
  /** What the video shows, for screen readers. */
  title: string
}>()
defineSlots<{ default: () => unknown }>()

const WORDS = { pause: 'Pause', play: 'Play', restart: 'Restart', full: 'Full screen' }
/** A browser may land this many seconds before the point it was sent to. */
const SEEK_ERROR = 0.05

const video = useTemplateRef<HTMLVideoElement>('video')
const steps = useTemplateRef<HTMLElement>('steps')
const time = ref(0)
const length = ref(0)
const playing = ref(false)
/** Each step's heading, read from the list, for the steps beside the video. */
const headings = ref<string[]>([])
/** An iPhone has no full screen for a page's own button. */
const canFill = ref(false)
/** Set when the reader pauses, so scrolling back to the video does not start it again. */
let held = false
let seen: IntersectionObserver | undefined

const step = computed(() =>
  Math.max(
    0,
    starts.findLastIndex((s) => s <= time.value + SEEK_ERROR),
  ),
)
/** How much of step `i` has played, from 0 to 1. */
const played = (i: number): number => {
  const start = starts[i] ?? 0
  const end = starts[i + 1] ?? length.value
  return end > start ? Math.min(1, Math.max(0, (time.value - start) / (end - start))) : 0
}

async function play(): Promise<void> {
  try {
    await video.value?.play()
  } catch {
    // The browser does not start videos by itself, or it was paused again before it began.
    playing.value = video.value?.paused === false
  }
}
const hold = (): void => {
  held = true
  video.value?.pause()
}
async function toggle(): Promise<void> {
  if (playing.value) {
    hold()
  } else {
    held = false
    await play()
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
/** The video has loaded: it starts from the step the reader picked before that, if they did. */
function ready(): void {
  if (video.value) {
    length.value = video.value.duration
    video.value.currentTime = time.value
  }
}
async function fullScreen(): Promise<void> {
  await video.value?.requestFullscreen()
}
async function restart(): Promise<void> {
  goTo(0)
  held = false
  await play()
}
const items = (): Element[] => [...(steps.value?.querySelectorAll(':scope > ol > li') ?? [])]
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
  held = matchMedia('(prefers-reduced-motion: reduce)').matches
  seen = new IntersectionObserver(async (entries) => {
    if (!entries.some((e) => e.isIntersecting)) {
      video.value?.pause()
    } else if (!held) {
      await play()
    }
  })
  if (video.value) {
    seen.observe(video.value)
  }
})
onBeforeUnmount(() => {
  seen?.disconnect()
})
</script>

<template>
  <section class="step-video" :aria-label="title">
    <video
      ref="video"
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
    ></video>
    <div class="side">
      <ol class="list">
        <li v-for="(start, i) in starts" :key="start">
          <button
            type="button"
            :aria-label="`${i + 1}. ${headings[i] ?? ''}`"
            :aria-current="i === step ? 'step' : undefined"
            @click="goTo(i)"
          >
            {{ i + 1 }}<span class="name">{{ `. ${headings[i] ?? ''}` }}</span>
            <svg viewBox="0 0 1 1" preserveAspectRatio="none" aria-hidden="true">
              <rect :width="played(i)" height="1" />
            </svg>
          </button>
        </li>
      </ol>
      <div class="controls">
        <button type="button" @click="toggle">{{ playing ? WORDS.pause : WORDS.play }}</button>
        <button type="button" @click="restart">{{ WORDS.restart }}</button>
        <button v-if="canFill" type="button" @click="fullScreen">{{ WORDS.full }}</button>
      </div>
    </div>
    <!-- Using a step (selecting its text, pressing its copy button) pauses the video on that step. -->
    <div ref="steps" class="steps" :aria-live="playing ? 'off' : 'polite'" @pointerdown="hold" @focusin="hold">
      <slot></slot>
    </div>
  </section>
</template>

<style scoped src="./step-video.css"></style>
