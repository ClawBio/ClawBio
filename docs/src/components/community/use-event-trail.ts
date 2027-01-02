import { onBeforeUnmount, onMounted, shallowRef } from 'vue'
import type { Ref } from 'vue'
import { calm } from '../../scripts/dom.ts'
import { withBase } from '../shared/links.ts'
import { zeroToOne } from '../shared/numbers.ts'
import { pose } from './trail-map.ts'
import type { CityName, Place, Pose, SpotName } from './trail-map.ts'

export interface TrailStop {
  readonly place?: CityName
  readonly spot?: SpotName
  readonly image?: string
}

export interface Parts {
  readonly trail: Readonly<Ref<HTMLElement | null>>
  readonly stage: Readonly<Ref<HTMLElement | null>>
  readonly buttons: Readonly<Ref<HTMLElement[] | null>>
}

export interface EventTrail {
  at: Readonly<Ref<number>>
  playing: Readonly<Ref<boolean>>
  moving: Readonly<Ref<boolean>>
  scrolled: Readonly<Ref<boolean>>
  rex: Readonly<Ref<Pose>>
  passed: Readonly<Ref<number>>
  play: () => void
  choose: (index: number) => void
}

const WALK_MS = 1600
const STAY_MS = 3200
const STANDS_STILL_AFTER_MS = 180
const WALK_SHARE_OF_SCROLL = 0.7

interface Walk {
  rex: Ref<Pose>
  moving: Ref<boolean>
  walkTo: (place: Place) => void
  stop: () => void
  startNextWalkFrom: (place: Place) => void
}

function useWalk(start: Place): Walk {
  const rex = shallowRef(pose(start, start, 0))
  const moving = shallowRef(false)
  let from = start
  let frame = 0

  const stop = (): void => {
    cancelAnimationFrame(frame)
  }
  const startNextWalkFrom = (place: Place): void => {
    from = place
  }
  const walkTo = (to: Place): void => {
    stop()
    const left = from
    from = to
    if (calm()) {
      rex.value = pose(to, to, 0)
      return
    }
    moving.value = true
    const began = performance.now()
    const step = (now: number): void => {
      const part = zeroToOne((now - began) / WALK_MS)
      rex.value = pose(left, to, part)
      moving.value = part < 1
      if (part < 1) {
        frame = requestAnimationFrame(step)
      }
    }
    frame = requestAnimationFrame(step)
  }
  return { rex, moving, walkTo, stop, startNextWalkFrom }
}

export function useEventTrail(stops: () => readonly TrailStop[], { trail, stage, buttons }: Parts): EventTrail {
  const at = shallowRef(0)
  const playing = shallowRef(false)
  const scrolled = shallowRef(false)
  const passed = shallowRef(0)

  function placeOf(index: number): Place {
    const last = stops()
      .slice(0, index + 1)
      .findLast((s) => s.place)
    return { city: last?.place ?? 'London', spot: last?.spot }
  }
  const start: Place = { city: placeOf(0).city }
  const { rex, moving, walkTo, stop, startNextWalkFrom } = useWalk(start)
  let nextStop: ReturnType<typeof setTimeout> | undefined
  let standStill: ReturnType<typeof setTimeout> | undefined
  let scrollFrame = 0
  let lastScroll = 0

  const range = (): number => (trail.value?.offsetHeight ?? 0) - (stage.value?.offsetHeight ?? 0)

  function turnTo(index: number): void {
    at.value = index
    const button = buttons.value?.[index]
    const row = button?.parentElement
    row?.scrollTo({
      left: button ? button.offsetLeft - (row.clientWidth - button.offsetWidth) / 2 : 0,
      behavior: calm() ? 'auto' : 'smooth',
    })
    for (const near of [stops()[index - 1], stops()[index + 1]]) {
      if (near?.image) {
        new Image().src = withBase(near.image)
      }
    }
  }

  function show(index: number): void {
    scrolled.value = false
    turnTo(index)
    passed.value = (index + 1) / stops().length
    const length = range()
    if (length > 0 && trail.value && stage.value) {
      const top = trail.value.getBoundingClientRect().top - Number(getComputedStyle(stage.value).top.replace('px', ''))
      const share = (index + (1 + WALK_SHARE_OF_SCROLL) / 2) / stops().length
      scrollTo({ top: scrollY + top + length * share, behavior: 'instant' })
      lastScroll = scrollY
    }
    walkTo(placeOf(index))
  }
  function pause(): void {
    clearTimeout(nextStop)
    playing.value = false
  }
  function advance(): void {
    nextStop = setTimeout(() => {
      if (at.value < stops().length - 1) {
        show(at.value + 1)
        advance()
      } else {
        pause()
      }
    }, STAY_MS)
  }
  function play(): void {
    if (playing.value) {
      pause()
      return
    }
    playing.value = true
    show(0)
    advance()
  }
  function choose(index: number): void {
    pause()
    show(index)
  }

  function followScroll(isBack: boolean): void {
    if (!trail.value || !stage.value) {
      return
    }
    const scrolledBy = stage.value.getBoundingClientRect().top - trail.value.getBoundingClientRect().top
    passed.value = zeroToOne(scrolledBy / range())
    const stopsPassed = passed.value * stops().length
    const index = Math.min(stops().length - 1, Math.floor(stopsPassed))
    const part = Math.min(1, (stopsPassed - index) / WALK_SHARE_OF_SCROLL)
    const next = pose(index > 0 ? placeOf(index - 1) : start, placeOf(index), part)
    rex.value = { ...next, left: next.left !== isBack }
    const nearest = part < 0.5 ? Math.max(0, index - 1) : index
    startNextWalkFrom(placeOf(nearest))
    if (nearest !== at.value) {
      turnTo(nearest)
    }
  }

  function scroll(): void {
    const moved = scrollY - lastScroll
    if (Math.abs(moved) < 2 || range() <= 0) {
      return
    }
    lastScroll = scrollY
    pause()
    stop()
    scrolled.value = true
    moving.value = true
    clearTimeout(standStill)
    standStill = setTimeout(() => {
      moving.value = false
    }, STANDS_STILL_AFTER_MS)
    cancelAnimationFrame(scrollFrame)
    scrollFrame = requestAnimationFrame(() => {
      followScroll(moved < 0)
    })
  }

  onMounted(() => {
    lastScroll = scrollY
    if (range() > 0) {
      followScroll(false)
    }
    addEventListener('scroll', scroll, { passive: true })
  })
  onBeforeUnmount(() => {
    pause()
    clearTimeout(standStill)
    stop()
    cancelAnimationFrame(scrollFrame)
    removeEventListener('scroll', scroll)
  })

  return { at, playing, moving, scrolled, rex, passed, play, choose }
}
