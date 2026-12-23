// How a rex of the herd (herd.ts) grows after a piece of the chromosome, and shrinks back: in quick
// steps from one size to the other, as a hero does in an old video game. Once it is big it hops and
// lands with its weight. The size it stays at is in herd.css.

/** Seconds the growing takes, in which the rex stands still. */
export const GROWS = 1.25

/** Holds a size until the next one, with nothing between them. */
const held = (scale: number, offset: number): Keyframe => ({ scale, offset, easing: 'steps(1)' })

export function grow(body: HTMLElement): void {
  body.animate(
    [
      held(1, 0),
      held(1.5, 0.08),
      held(1, 0.17),
      held(1.5, 0.26),
      held(2, 0.36),
      held(1.5, 0.45),
      { scale: '2.1 1.7', translate: 0, offset: 0.54, easing: 'ease-out' },
      { scale: '1.85 2.25', translate: '0 -55%', offset: 0.7, easing: 'ease-in' },
      { scale: '1.95 2.1', translate: 0, offset: 0.82, easing: 'ease-out' },
      { scale: '2.4 1.55', translate: 0, offset: 0.88, easing: 'ease-in-out' },
      { scale: '1.9 2.12', translate: 0, offset: 0.95, easing: 'ease-in-out' },
      { scale: 2, translate: 0, offset: 1 },
    ],
    { duration: GROWS * 1000 },
  )
}

export function shrink(body: HTMLElement): void {
  body.animate([held(2, 0), held(1.5, 0.2), held(2, 0.4), held(1.5, 0.6), held(1, 0.8), held(1.5, 0.9), held(1, 1)], {
    duration: 600,
  })
}
