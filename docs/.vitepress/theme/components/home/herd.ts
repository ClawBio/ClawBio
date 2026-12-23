// The herd's motion: every rex wanders its pen and goes to eat the snacks in it. A snack dropped
// from the sky lands in front of one of them. Dropping them fast builds a chromosome, which bursts
// into a piece for every rex, and a rex that eats one is big for a few seconds (power-up.ts). The component
// (ContributorHerd.vue) draws the rexes; this moves them.
import { FINALE, startChromosome } from './chromosome.ts'
import type { Stage } from './chromosome.ts'
import { paused } from './motion.ts'
import { GROWS, grow, shrink } from './power-up.ts'
import { arc, fall, fly, serve } from './snacks.ts'
import type { Point, Snack } from './snacks.ts'

export interface Rex {
  readonly element: HTMLElement
  /** Turns to face the way the rex walks. */
  readonly body: HTMLElement
}

interface Sized extends Rex {
  readonly width: number
  readonly height: number
}

interface Walker extends Sized {
  readonly speed: number
  x: number
  y: number
  toX: number
  toY: number
  /** Seconds left standing still. */
  wait: number
  /** The snack it is after. */
  snack: Snack | undefined
  /** Seconds left evolved. */
  evolved: number
}

export interface Herd {
  /** Drops a snack from the sky, in front of a rex. */
  drop: () => void
  /** One more rex, after the others in the list; a second call replaces it. */
  join: (rex: Rex) => void
  stop: () => void
}

interface Pen {
  readonly pen: HTMLElement
  /** The drawings to copy: the DNA snack, and a piece of the chromosome. */
  readonly snack: SVGElement
  readonly gene: SVGElement
  /** Laid over the pen. */
  readonly canvas: HTMLCanvasElement
  readonly rexes: readonly Rex[]
  /** Words laid over the pen's top left corner, which the herd keeps clear of. */
  readonly words?: HTMLElement | null
  /** A visitor pressed a rex. */
  readonly onChoose: (index: number) => void
  /** A rex ate a snack. */
  readonly onEat: (index: number) => void
  /** The chromosome burst. */
  readonly onBurst: () => void
  /** A rex ate a piece of the chromosome (`on`), or is itself again. */
  readonly onEvolve: (index: number, on: boolean) => void
}

/** Each drop from the sky adds 1 to the heat, which cools by this much a second. */
const COOLING = 1.5
/** The heat at which the helix begins to show, and at which it is whole. */
const WARM = 21
const HOT = 38
/** The rain gets heavier: one more snack a drop for each of this much heat, up to `POUR` at once. */
const HEAVIER = 6
const POUR = 6
/** The longest step in seconds. On a slow screen the herd skips ahead rather than slow down. */
const LONGEST = 0.25
/** How tall an evolved rex and its crown are, to its usual height. */
const GROWN = 2.5
/** Seconds a rex stays evolved. */
const EVOLVED = 7
/** Seconds a snack is there to see before it is eaten, for a visitor who prefers reduced motion. */
const GLIMPSE = 0.9
/** The pen's grass starts this far down; above it is sky (and room for names). */
const HORIZON = 0.34

/** The rex pointed at stands in front of the others (their z-index is how far down they are). */
const IN_FRONT = 9999

/** Small, repeatable random numbers: the herd starts the same way on every visit. */
function random(seed: number): () => number {
  let s = seed
  return () => {
    s = (s * 16_807) % 2_147_483_647
    return s / 2_147_483_647
  }
}

const measure = (rex: Rex): Sized => ({
  ...rex,
  width: rex.element.offsetWidth,
  height: rex.element.offsetHeight,
})

const nearest = (from: readonly Walker[], { x, y }: Point): Walker | undefined =>
  from.toSorted((a, b) => Math.hypot(a.x - x, a.y - y) - Math.hypot(b.x - x, b.y - y))[0]

/** The rex under the pointer, -1 for none. */
const under = (event: Event): number => {
  const rex = event.target instanceof Element ? event.target.closest<HTMLElement>('.walker') : null
  return Number(rex?.dataset['index'] ?? -1)
}

function place(w: Walker): void {
  const { style } = w.element
  style.transform = `translate(${(w.x - w.width / 2).toFixed(1)}px, ${(w.y - w.height).toFixed(1)}px)`
  style.zIndex = String(Math.round(w.y))
  w.body.classList.toggle('flip', w.toX < w.x - 2)
}

export function startHerd({ pen, snack, gene, canvas, rexes, words, onChoose, onEat, onBurst, onEvolve }: Pen): Herd {
  const rand = random(11)
  const still = matchMedia('(prefers-reduced-motion: reduce)')
  let width = pen.clientWidth
  let height = pen.clientHeight
  let held = -1
  const snacks = new Set<Snack>()
  const timers = new Set<ReturnType<typeof setTimeout>>()
  let heat = 0
  /** When the heat was last read. */
  let read = 0
  /** Seconds until the burst; 0 when none is coming. */
  let fuse = 0
  /** Without motion, whether a timer is cooling the heat. */
  let cooling = false
  let frame = 0
  let last = 0

  /** The words' right and bottom edges. Read here and on a resize only: a read after a rex has moved lays the page out again. */
  const edges = (): { right: number; bottom: number } | undefined =>
    words ? { right: words.offsetLeft + words.offsetWidth, bottom: words.offsetTop + words.offsetHeight } : undefined
  let clear = edges()
  /** The highest a rex may stand at `toX`: on the grass, below the words or beside them. */
  const highest = (w: Walker): number => {
    const tall = w.height * (w.evolved > 0 ? GROWN : 1)
    if (!clear) {
      return Math.min(Math.max(tall + 34, height * HORIZON), height - 30)
    }
    const beside = w.toX - w.width / 2 > clear.right
    return Math.min((beside ? height * 0.2 : clear.bottom + 16) + tall + 22, height - 30)
  }
  const spot = (w: Walker): void => {
    w.toX = w.width / 2 + rand() * (width - w.width)
    const top = highest(w)
    w.toY = top + rand() * (height - 14 - top)
  }
  const walker = (rex: Sized): Walker => {
    const w: Walker = {
      ...rex,
      speed: 22 + rand() * 20,
      x: 0,
      y: 0,
      toX: 0,
      toY: 0,
      wait: rand() * 5,
      snack: undefined,
      evolved: 0,
    }
    spot(w)
    w.x = w.toX
    w.y = w.toY
    place(w)
    return w
  }
  // All measured, then all placed: one layout, not one for each rex.
  const walkers = rexes.map((rex) => measure(rex)).map((rex) => walker(rex))

  const later = (seconds: number, run: () => void): void => {
    const timer = setTimeout(() => {
      timers.delete(timer)
      run()
    }, seconds * 1000)
    timers.add(timer)
  }
  const clearAway = (eaten: Snack): void => {
    snacks.delete(eaten)
    eaten.element.remove()
  }
  /** Turns a rex to its snack: it stops with its mouth over it. */
  const aim = (w: Walker, target: Snack): void => {
    w.snack = target
    w.toX = target.spot.x + (w.x < target.spot.x ? -1 : 1) * w.width * 0.42
    w.toY = Math.max(w.height * (w.evolved > 0 ? GROWN : 1), Math.min(height - 6, target.spot.y + 2))
    w.element.classList.remove('running')
    place(w)
    w.body.classList.toggle('flip', target.spot.x < w.x)
  }
  const eat = (w: Walker, index: number, eaten: Snack): void => {
    clearAway(eaten)
    w.snack = undefined
    w.wait = 0.8 + rand() * 2
    w.toX = w.x
    w.toY = w.y
    if (eaten.gene) {
      w.evolved = EVOLVED + rand() * 2
      w.wait += GROWS
      grow(w.body)
      onEvolve(index, true)
    } else {
      onEat(index)
    }
  }
  /** Sends the nearest rex without a snack to each snack no rex is after. */
  const call = (): void => {
    const wanted = new Set(walkers.map((w) => w.snack))
    for (const s of snacks) {
      const w = wanted.has(s)
        ? undefined
        : nearest(
            walkers.filter((o) => !o.snack),
            s.spot,
          )
      if (w) {
        w.wait = 0.2
        aim(w, s)
      }
    }
  }
  /** A place on the grass a few steps ahead of a rex, or behind it at the pen's edge or the words'. */
  const ahead = (w: Walker, side = w.body.classList.contains('flip') ? -1 : 1): Point => {
    const step = w.width * 0.42 + 40 + Math.random() * 50
    const open = (x: number): boolean =>
      x > 20 && x < width - 20 && !(clear && w.y < clear.bottom + 30 && x < clear.right)
    const x = w.x + side * step
    return { x: open(x) ? x : w.x - side * step, y: Math.min(height - 8, w.y - 2) }
  }
  /** Where the chromosome is: the middle of the grass, below the words. */
  const stage = (): Stage => {
    const top = clear?.bottom ?? 0
    return { width, height, middle: { x: width / 2, y: (top + height) / 2 }, tall: (height - top) * 0.9 }
  }
  canvas.style.zIndex = String(IN_FRONT + 1)
  const chromosome = startChromosome(canvas, stage)
  /** The heat now, after cooling. */
  const warmth = (): number => {
    const now = performance.now()
    heat = Math.max(0, heat - ((now - read) / 1000) * COOLING)
    read = now
    return heat
  }
  /** Shows how near the burst is, 0 to 1: the helix grows, and the ground shakes. */
  const show = (part: number): void => {
    chromosome.grow(part, still.matches)
    pen.style.translate =
      part > 0 && !still.matches ? `${(Math.sin(performance.now() / 22) * 3 * part).toFixed(1)}px 0` : ''
  }
  const evolveAll = (): void => {
    for (const s of snacks) {
      clearAway(s)
    }
    for (const [i] of walkers.entries()) {
      onEvolve(i, true)
    }
    later(EVOLVED, () => {
      for (const [i] of walkers.entries()) {
        onEvolve(i, false)
      }
    })
  }
  /** The helix is whole: it draws in every snack there is and coils up, and every rex looks at it. */
  const light = (): void => {
    heat = 0
    fuse = FINALE
    chromosome.coil(still.matches)
    if (still.matches) {
      later(GLIMPSE, () => {
        fuse = 0
        show(0)
        onBurst()
        evolveAll()
      })
      return
    }
    const to = stage().middle
    for (const s of snacks) {
      const from = s.flight ? s.flight.at(s.flight.part) : s.spot
      s.spot = to
      s.flight = { at: arc(from, to, 0), seconds: 0.6, part: 0 }
    }
    for (const w of walkers) {
      w.snack = undefined
      w.wait = FINALE * 2
      w.toX = to.x
      w.element.classList.remove('running')
      place(w)
    }
  }
  /** A piece of the chromosome flies to every rex, and the blast makes each one jump as it passes. */
  const burst = (): void => {
    show(0)
    chromosome.burst()
    for (const s of snacks) {
      clearAway(s)
    }
    const from = stage().middle
    for (const w of walkers) {
      // On its far side, so that the herd spreads out.
      const beside = ahead(w, w.x < from.x ? -1 : 1)
      // Low enough for the rex to grow there and stay in the pen.
      const to = { x: beside.x, y: Math.max(beside.y, Math.min(height - 8, w.height * GROWN)) }
      const flight = { at: arc(from, to, height * (0.2 + Math.random() * 0.4)), seconds: 0.8 + Math.random() * 0.9 }
      const piece = serve(pen, gene, to, { gene: true, flight })
      piece.element.style.zIndex = String(IN_FRONT + 2)
      snacks.add(piece)
      w.wait = 0
      aim(w, piece)
      w.body.animate([{ translate: 0 }, { translate: '0 -60%' }, { translate: 0 }], {
        duration: 420,
        delay: Math.hypot(w.x - from.x, w.y - from.y) * 0.8,
        easing: 'ease-out',
      })
    }
    onBurst()
  }
  /** The snacks' and the chromosome's step of `dt` seconds. */
  const rain = (dt: number): void => {
    chromosome.step(dt)
    for (const s of snacks) {
      if (fly(s, dt) && fuse > 0) {
        clearAway(s)
      }
    }
    if (fuse > 0) {
      fuse -= dt
      pen.style.translate = `${(Math.sin(performance.now() / 22) * 3).toFixed(1)}px 0`
      if (fuse <= 0) {
        fuse = 0
        burst()
      }
      return
    }
    if (heat > 0) {
      show((warmth() - WARM) / (HOT - WARM))
    }
    call()
  }
  /** One walker's step of `dt` seconds. */
  const move = (w: Walker, index: number, dt: number): void => {
    const dx = w.toX - w.x
    const dy = w.toY - w.y
    const left = Math.hypot(dx, dy)
    const step = (w.snack ? 130 + w.speed : w.speed) * dt
    const arrived = left <= step + 1
    w.element.classList.toggle('running', !arrived)
    if (!arrived) {
      place(w)
      w.x += (dx / left) * step
      w.y += (dy / left) * step
    } else if (w.snack) {
      eat(w, index, w.snack)
    } else {
      w.wait = 1 + rand() * 6
    }
  }
  const age = (w: Walker, index: number, dt: number): void => {
    if (w.evolved > 0) {
      w.evolved -= dt
      if (w.evolved <= 0) {
        shrink(w.body)
        onEvolve(index, false)
      }
    }
  }
  const tick = (now: number): void => {
    frame = requestAnimationFrame(tick)
    const dt = Math.min(LONGEST, (now - last) / 1000)
    last = now
    rain(dt)
    for (const [i, w] of walkers.entries()) {
      age(w, i, dt)
      if (w.snack?.flight) {
        // It watches its snack come down.
      } else if (paused.value && !w.snack) {
        w.element.classList.remove('running')
      } else if (w.wait > 0) {
        w.wait -= dt
        if (w.wait <= 0 && !w.snack) {
          spot(w)
        }
      } else if (i !== held || w.snack) {
        move(w, i, dt)
      }
    }
  }

  const resized = new ResizeObserver(() => {
    const scale = pen.clientWidth / (width || 1)
    width = pen.clientWidth
    height = pen.clientHeight
    clear = edges()
    for (const s of snacks) {
      s.spot = { x: s.spot.x * scale, y: Math.min(height - 8, s.spot.y) }
      s.flight ??= { at: () => s.spot, seconds: 0.05, part: 0 }
    }
    for (const w of walkers) {
      w.x *= scale
      w.toX *= scale
      if (clear) {
        spot(w)
        w.x = w.toX
        w.y = w.toY
      }
      place(w)
      if (w.snack) {
        aim(w, w.snack)
      }
    }
  })
  // The herd rests while it is off the screen.
  const shown = new IntersectionObserver((entries) => {
    cancelAnimationFrame(frame)
    if (entries.some((e) => e.isIntersecting) && !still.matches) {
      last = performance.now()
      frame = requestAnimationFrame(tick)
    }
  })
  resized.observe(pen)
  shown.observe(pen)

  /** Without motion a snack is there for a moment, and then `w` has eaten it. */
  const glimpse = (s: Snack, w: Walker | undefined): void => {
    later(GLIMPSE, () => {
      if (w && snacks.has(s)) {
        eat(w, walkers.indexOf(w), s)
      }
    })
  }
  const cool = (): void => {
    if (fuse === 0) {
      show((warmth() - WARM) / (HOT - WARM))
    }
    if (heat > 0 && !cooling) {
      cooling = true
      later(1, () => {
        cooling = false
        cool()
      })
    }
  }

  /** Lays a snack just where the visitor pressed the ground. */
  const lay = (point: Point): void => {
    const s = serve(pen, snack, point)
    snacks.add(s)
    if (still.matches) {
      glimpse(s, nearest(walkers, point))
    }
  }
  /** Sends one snack down from the sky, in front of a rex that has none if there is one. */
  const send = (): void => {
    const free = walkers.filter((o, i) => !o.snack && i !== held)
    const from = free.length > 0 ? free : walkers
    const w = from[Math.floor(Math.random() * from.length)]
    if (!w) {
      return
    }
    const to = ahead(w)
    const flight = { at: fall(to, 30 + Math.random() * 40 * Math.min(6, heat)), seconds: 0.8 + Math.random() * 0.4 }
    const s = serve(pen, snack, to, still.matches ? {} : { flight })
    snacks.add(s)
    if (still.matches) {
      glimpse(s, w)
    } else if (!w.snack) {
      w.wait = 0.1
      aim(w, s)
    }
  }
  /** The rex under the pointer stands still, in front of the others; -1 for none. */
  const hold = (index: number): void => {
    const before = walkers[held]
    if (before) {
      place(before)
    }
    held = index
    const w = walkers[index]
    if (w) {
      w.element.classList.remove('running')
      w.element.style.zIndex = String(IN_FRONT)
    }
  }
  pen.addEventListener('click', (event) => {
    const index = under(event)
    if (index === -1) {
      const box = pen.getBoundingClientRect()
      lay({ x: event.clientX - box.left, y: event.clientY - box.top })
    } else {
      onChoose(index)
    }
  })
  pen.addEventListener('pointerover', (event) => {
    hold(under(event))
  })
  pen.addEventListener('pointerleave', () => {
    hold(-1)
  })

  return {
    drop: () => {
      if (fuse > 0) {
        return
      }
      // A new build-up starts once the last chromosome is eaten.
      if (![...snacks].some((s) => s.gene)) {
        heat = warmth() + 1
        if (heat >= HOT) {
          light()
          return
        }
      }
      for (let i = Math.min(POUR, 1 + Math.floor(heat / HEAVIER)); i > 0; i -= 1) {
        send()
      }
      if (still.matches) {
        cool()
      }
    },
    join: (rex) => {
      walkers[rexes.length] = walker(measure(rex))
    },
    stop: () => {
      cancelAnimationFrame(frame)
      for (const timer of timers) {
        clearTimeout(timer)
      }
      resized.disconnect()
      shown.disconnect()
    },
  }
}
