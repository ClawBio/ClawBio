<script setup lang="ts">
// A skill's example run as a chat with an agent: someone calls the skill, its steps run, and its
// result draws itself (skills/visuals/). It plays, pauses and moves to any point. The run comes from
// the page's front matter, its words from demo-words.json.
import { computed, useTemplateRef } from 'vue'
import type { VNode } from 'vue'
import { fill } from './data-list.ts'
import { HEIGHT, WIDTH } from './skills/draw.ts'
import { lengthOf, momentAt } from './skills/timeline.ts'
import type { Demo } from './skills/timeline.ts'
import { usePlayer } from './skills/use-player.ts'
import { drawVisual } from './skills/visuals/index.ts'

const { demo, name, words } = defineProps<{
  demo: Demo
  /** The skill's command, without its slash. */
  name: string
  words: Record<
    | 'agent'
    | 'load'
    | 'pause'
    | 'play'
    | 'ran'
    | 'read'
    | 'replay'
    | 'result'
    | 'runs'
    | 'scrub'
    | 'starting'
    | 'step'
    | 'title'
    | 'type',
    string
  >
}>()

const stage = useTemplateRef<HTMLElement>('stage')
const steps = computed(() => [`${words.load} ${name}`, `${words.read} ${demo.file}`, ...demo.steps])
const total = computed(() => lengthOf(steps.value.length))
const { time, playing, replay } = usePlayer(() => total.value, stage)
const now = computed(() => momentAt(time.value, `/${name}`, demo.ask, steps.value.length))
const command = computed(() => now.value.typed.split(' ')[0] ?? '')
const progress = computed(() => {
  const { answering, done, finished } = now.value
  const n = steps.value.length
  if (!answering) {
    return words.starting
  }
  return finished ? fill(words.ran, { total: n }) : fill(words.step, { n: Math.min(n, done + 1), total: n })
})
const stepClass = (i: number): string => {
  if (i < now.value.done) {
    return 'ok'
  }
  return i === now.value.done && now.value.answering ? 'going' : 'waiting'
}
const picture = (): VNode[] => drawVisual(demo.visual, now.value.drawn, demo.settings, name)
</script>

<template>
  <section class="home" :aria-label="words.title">
    <div ref="stage" class="demo">
      <div class="top">
        {{ words.title }}<span class="command">{{ `/${name}` }}</span>
      </div>
      <div class="log">
        <div class="user" :class="{ on: now.sent }">
          <span class="command">{{ `/${name}` }}</span> {{ demo.ask }}<span class="file">{{ demo.file }}</span>
        </div>
        <div class="bot" :class="{ on: now.answering }">
          <p class="who">{{ words.agent }}</p>
          <div class="runs" :class="{ finished: now.finished }">
            <p>
              {{ words.runs }}<span class="count">{{ progress }}</span>
            </p>
            <ol>
              <li v-for="(s, i) in steps" :key="s" :class="stepClass(i)">{{ s }}</li>
            </ol>
          </div>
          <svg
            v-show="now.drawn > 0"
            :viewBox="`0 0 ${WIDTH} ${HEIGHT}`"
            role="img"
            :aria-label="fill(words.result, { result: demo.result })"
          >
            <component :is="picture" />
          </svg>
          <p class="answer" :class="{ on: now.answered }">{{ demo.result }}</p>
        </div>
      </div>
      <div class="field" aria-hidden="true">
        <template v-if="now.typed">
          <span class="command">{{ command }}</span>{{ now.typed.slice(command.length) }}<span class="caret"></span>
        </template>
        <template v-else>{{ words.type }}</template>
      </div>
      <div class="controls">
        <button type="button" @click="playing = !playing">{{ playing ? words.pause : words.play }}</button>
        <input v-model.number="time" type="range" min="0" :max="total" step="0.1" :aria-label="words.scrub" />
        <button type="button" @click="replay">{{ words.replay }}</button>
        <span class="note">{{ demo.note }}</span>
      </div>
    </div>
  </section>
</template>

<style scoped src="./skills/demo.css"></style>

<style scoped src="./skills/visuals.css"></style>
