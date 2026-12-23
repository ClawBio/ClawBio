// Component test for EventHero: the Events page's first screen and its "next event" band.
import { mount } from '@vue/test-utils'
import { describe, expect, it, vi } from 'vitest'
import EventHero from '../../.vitepress/theme/components/EventHero.vue'

vi.mock('vitepress', () => ({ withBase: (p: string) => `/preview${p}` }))
vi.mock('vitepress/theme-without-fonts', () => ({
  VPButton: { props: ['text', 'theme'], template: '<a :class="theme">{{ text }}</a>' },
}))

const photo = { src: '/a.jpg', alt: 'A full room', width: 4, height: 3 }
const labels = { pause: 'Pause', play: 'Play' }
const calendar = { text: 'Open the calendar', href: 'https://luma.com/x' }

describe('event hero', () => {
  it('shows the page words, the photo and what to do while no event is open', () => {
    const next = { title: 'Nothing open', text: 'Follow the calendar.', links: [calendar] }
    const w = mount(EventHero, { props: { photo, next, labels }, slots: { default: '<h1>Join us</h1>' } })

    expect(w.get('h1').text()).toBe('Join us')
    expect(w.get('img').attributes()).toMatchObject({ src: '/preview/a.jpg', alt: 'A full room' })
    expect(w.get('h2').text()).toBe('Nothing open')
    expect(w.find('.date').exists()).toBe(false)
    expect(w.get('.next a').attributes()).toMatchObject({ href: 'https://luma.com/x', target: '_blank' })
  })

  it('stops the dinosaurs, and starts them again', async () => {
    expect.hasAssertions()

    const next = { title: 'Nothing open', links: [calendar] }
    const w = mount(EventHero, { props: { photo, next, labels } })

    expect(w.get('.herd').classes()).toContain('hopping')

    await w.get('.cb-pause').trigger('click')

    expect(w.get('.herd').classes()).not.toContain('hopping')
    expect(w.get('.cb-pause').attributes('aria-label')).toBe('Play')

    w.unmount()

    expect(mount(EventHero, { props: { photo, next, labels } }).get('.herd').classes()).toContain('hopping')
  })

  it('turns the band into a ticket once the next event has a date', () => {
    const next = {
      title: 'A hackathon',
      text: 'Two days.',
      links: [calendar, { text: 'Programme', href: '/docs/hackathon/' }],
      date: { days: '5–6', month: 'December 2026', weekdays: 'Saturday and Sunday' },
      facts: ['09:00 to 17:00', 'Free'],
    }
    const w = mount(EventHero, { props: { photo, next, labels } })

    expect(w.get('.ticket .date').text()).toBe('5–6 December 2026 Saturday and Sunday')
    expect(w.findAll('.next li').map((li) => li.text())).toStrictEqual(['09:00 to 17:00', 'Free'])
    expect(w.findAll('.next a').map((a) => a.classes()[0])).toStrictEqual(['brand', 'alt'])
    expect(w.findAll('.next a')[1]?.attributes('href')).toBe('/preview/docs/hackathon/')
  })
})
