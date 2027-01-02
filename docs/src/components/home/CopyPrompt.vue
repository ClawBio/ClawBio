<script setup lang="ts">
import { css } from '../../../styled-system/css'
import { useCopy } from '../shared/use-copy.ts'

const { prompt } = defineProps<{ prompt: string; labels: Record<'copied' | 'prompt', string> }>()

const { copied, copy: copyText } = useCopy(4000)

async function copy(): Promise<void> {
  if (!(await copyText(prompt.trim()))) {
    location.hash = 'mcp'
  }
}

const styles = {
  button: css({
    display: 'grid',
    flex: 'none',
    borderRadius: 'sm',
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
  words: css({
    gridArea: 'first',
    '&.off': {
      visibility: 'hidden',
    },
  }),
}
</script>

<template>
  <div>
    <button type="button" class="copy" :class="styles.button" @click="copy">
      <span :class="[styles.words, { off: copied }]">{{ labels.prompt }}</span><span
        :class="[styles.words, { off: !copied }]"
        >{{ labels.copied }}</span
      >
    </button>
    <span class="visually-hidden" role="status">{{ copied ? labels.copied : '' }}</span>
  </div>
</template>
