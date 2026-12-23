// The skill graph's moving parts: where every dot is, dragging one, and playing the layout again.
import { onBeforeUnmount, onMounted, shallowRef, triggerRef, watch } from 'vue'
import type { Ref, ShallowRef } from 'vue'
import { bodyAt, step } from './force.ts'
import type { Body, Size } from './force.ts'
import type { Layout } from './graph-data.ts'

const COOL = 0.985
const SETTLED = 0.012

export interface Graph extends Pick<Layout, 'links' | 'near'> {
  bodies: ShallowRef<Body[]>
  replay: () => void
  /** Starts dragging dot `i`; `onTap` runs if it is let go without moving. */
  grab: (event: PointerEvent, i: number, onTap: () => void) => void
}

/** Every dot near the middle, a little apart (a sunflower's spiral). */
const start = (places: Layout['places'], { width, height }: Size): Body[] =>
  places.map(([x, y], i) => {
    const r = 3 * Math.sqrt(i)
    return bodyAt(width / 2 + r * Math.cos(i * 2.4), height / 2 + r * Math.sin(i * 2.4), x, y)
  })

/** Every dot where the layout comes to rest. */
function settle({ links, places }: Layout, size: Size): Body[] {
  const bodies = start(places, size)
  for (let heat = 1; heat > SETTLED; heat *= COOL) {
    step(bodies, links, heat, size)
  }
  return bodies
}

/** The skills are the page's own data, set at the build; the drawing's size changes with the room it has. */
export function useGraph(
  layout: (size: Size) => Layout,
  size: Readonly<Ref<Size>>,
  svg: Readonly<Ref<SVGSVGElement | null>>,
): Graph {
  const { links, near } = layout(size.value)
  const bodies = shallowRef(settle(layout(size.value), size.value))
  let heat = 0
  let held: Body | undefined
  let frame = 0
  let seen: IntersectionObserver | undefined

  const tick = (): void => {
    if (heat > SETTLED || held) {
      frame = requestAnimationFrame(tick)
      heat = Math.max(held ? 0.25 : 0, heat * COOL)
      step(bodies.value, links, heat, size.value, held)
      triggerRef(bodies)
    }
  }
  const warm = (to: number): void => {
    cancelAnimationFrame(frame)
    heat = Math.max(heat, to)
    frame = requestAnimationFrame(tick)
  }
  const replay = (): void => {
    if (!matchMedia('(prefers-reduced-motion: reduce)').matches) {
      bodies.value = start(layout(size.value).places, size.value)
      warm(1)
    }
  }
  const grab = (event: PointerEvent, i: number, onTap: () => void): void => {
    const drag = new AbortController()
    const { signal } = drag
    const from = { x: event.clientX, y: event.clientY }
    const move = (e: PointerEvent): void => {
      const box = svg.value?.getBoundingClientRect()
      const body = bodies.value[i]
      if (box && body && (held || Math.hypot(e.clientX - from.x, e.clientY - from.y) > 5)) {
        held = body
        body.x = ((e.clientX - box.left) / box.width) * size.value.width
        body.y = ((e.clientY - box.top) / box.height) * size.value.height
        warm(0.3)
      }
    }
    const drop = (): void => {
      drag.abort()
      if (held === undefined) {
        onTap()
      }
      held = undefined
    }
    event.preventDefault()
    addEventListener('pointermove', move, { signal })
    addEventListener('pointerup', drop, { signal })
    addEventListener('pointercancel', drop, { signal })
  }
  watch(size, (to) => {
    heat = 0
    bodies.value = settle(layout(to), to)
  })
  onMounted(() => {
    seen = new IntersectionObserver((entries) => {
      if (entries.some((e) => e.isIntersecting)) {
        seen?.disconnect()
        replay()
      }
    })
    if (svg.value) {
      seen.observe(svg.value)
    }
  })
  onBeforeUnmount(() => {
    cancelAnimationFrame(frame)
    seen?.disconnect()
  })
  return { links, near, bodies, replay, grab }
}
