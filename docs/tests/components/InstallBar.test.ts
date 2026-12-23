// Component test for InstallBar: each way to install, what it copies, and what it does when it may not copy.
import { flushPromises, mount } from '@vue/test-utils'
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest'
import InstallBar from '../../.vitepress/theme/components/InstallBar.vue'

const props = {
  ways: [{ name: 'pip', command: 'pip install clawbio' }, { name: 'AI agent' }],
  labels: { ways: 'Ways', copy: 'Copy', copied: 'Copied' },
}
const write = vi.fn<(text: string) => Promise<void>>()

describe('install bar', () => {
  beforeEach(() => {
    vi.useFakeTimers()
    vi.stubGlobal('navigator', { clipboard: { writeText: write } })
  })

  afterEach(() => {
    vi.useRealTimers()
    vi.unstubAllGlobals()
    write.mockReset()
    location.hash = ''
  })

  it('shows the first command and copies it as it is', async () => {
    expect.hasAssertions()

    write.mockResolvedValue()
    const w = mount(InstallBar, { props })

    expect(w.get('.line p').text()).toBe('pip install clawbio')

    await w.get('.copy').trigger('click')
    await flushPromises()

    expect(write).toHaveBeenCalledWith('pip install clawbio')

    w.unmount()
  })

  it('copies the whole prompt for an agent, says so, then offers it again', async () => {
    expect.hasAssertions()

    write.mockResolvedValue()
    const w = mount(InstallBar, { props })

    await w.findAll('.ways button')[1]?.trigger('click')

    expect(w.get('.copy').text()).toBe('Copy')

    await w.get('.copy').trigger('click')
    await flushPromises()

    expect(write).toHaveBeenCalledWith(expect.stringMatching(/^Download ClawBio,[\s\S]*a file of my own\.$/u))
    expect(w.get('.copy').text()).toContain('Copied')
    expect(w.get('[role=status]').text()).toContain('Copied')

    await vi.advanceTimersByTimeAsync(5000)

    expect(w.get('.copy').text()).toBe('Copy')

    w.unmount()
  })

  it('is only a button that copies the prompt when it has the button text', async () => {
    expect.hasAssertions()

    write.mockResolvedValue()
    const w = mount(InstallBar, { props: { ...props, ways: [{ name: 'AI agent' }], button: 'Copy setup prompt' } })

    expect(w.find('.ways').exists()).toBe(false)
    expect(w.get('button span:not(.off)').text()).toBe('Copy setup prompt')

    await w.get('button').trigger('click')
    await flushPromises()

    expect(write).toHaveBeenCalledWith(expect.stringMatching(/^Download ClawBio/u))
    expect(w.get('button span:not(.off)').text()).toBe('Copied')

    w.unmount()
  })

  it('goes to the prompt on the page when the browser refuses the clipboard', async () => {
    expect.hasAssertions()

    write.mockRejectedValue(new Error('refused'))
    const w = mount(InstallBar, { props })
    await w.get('.copy').trigger('click')
    await flushPromises()

    expect(location.hash).toBe('#mcp')
    expect(w.get('.copy').text()).toBe('Copy')

    w.unmount()
  })
})
