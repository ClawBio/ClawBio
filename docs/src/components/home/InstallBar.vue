<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { shallowRef } from 'vue'
import { useCopy } from '../shared/use-copy.ts'

const { prompt, ways, labels } = defineProps<{
  prompt: string
  ways: readonly { name: string; command?: string }[]
  labels: Record<'copied' | 'copy' | 'ways', string>
}>()

const at = shallowRef(0)
const { copied, copy: copyText, clear } = useCopy(4000)

function show(i: number): void {
  at.value = i
  clear()
}
async function copy(): Promise<void> {
  if (!(await copyText(ways[at.value]?.command ?? prompt.trim()))) {
    location.hash = 'mcp'
  }
}

const styles = {
  install: css({
    border: 'var(--frame, {borders.line})',
    maxWidth: 'measure-prompt',
    width: 'full',
    color: 'text',
    textAlign: 'start',
    background: 'bg-2',
    '--focus': '{colors.accent}',
  }),
  ways: css({
    display: 'flex',
    gap: '20',
    borderBlockEnd: 'line',
    paddingInline: '20',
    paddingBlock: '0',
  }),
  wayTab: css({
    borderBlockEnd: 'clear-2',
    paddingInline: '0',
    paddingBlock: '12',
    color: 'text-muted',
    fontSize: '13',
    _hover: {
      color: 'text',
    },
    _pressed: {
      borderBlockEndColor: 'accent',
      color: 'text',
    },
  }),
  line: css({
    display: 'flex',
    gap: '12',
    alignItems: 'center',
    paddingBlock: '12',
    paddingInlineEnd: '12',
    paddingInlineStart: '20',
  }),
  way: css({
    flex: '1',
    minWidth: '0',
    margin: '0',
    fontSize: '14',
    textOverflow: 'ellipsis',
    overflow: 'hidden',
    whiteSpace: 'nowrap',
    '&.command': {
      color: 'accent',
      fontFamily: 'mono',
      _before: {
        color: 'text-muted',
        content: 'prompt',
      },
    },
  }),
  code: css({
    border: 'none',
    padding: '0',
    color: 'inherit',
    background: 'transparent',
    font: 'inherit',
  }),
  copy: css({
    flex: 'none',
    paddingInline: '16',
    paddingBlock: '8',
    color: 'on-action',
    fontSize: '14',
    fontWeight: 'title',
    background: 'action',
    _hover: {
      background: 'action-hover',
    },
  }),
}
</script>

<template>
  <div class="install" :class="styles.install">
    <div :class="styles.ways" role="group" :aria-label="labels.ways">
      <button
        v-for="(w, i) in ways"
        :key="w.name"
        :class="styles.wayTab"
        type="button"
        :aria-pressed="i === at"
        @click="show(i)"
      >
        {{ w.name }}
      </button>
    </div>
    <div class="line" :class="styles.line">
      <p v-for="(w, i) in ways" :key="w.name" :hidden="i !== at" :class="[styles.way, { command: w.command }]">
        <code :class="styles.code">{{ w.command ?? prompt.trim() }}</code>
      </p>
      <button type="button" class="copy" :class="styles.copy" @click="copy">
        {{ copied ? labels.copied : labels.copy }}
      </button>
    </div>
    <span class="visually-hidden" role="status">{{ copied ? labels.copied : '' }}</span>
  </div>
</template>
