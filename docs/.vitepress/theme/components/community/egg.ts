// The egg a rex hatches from (HatchRex.vue), in pixels of 8 on a grid of 200 by 150.
/** Each row's half width, in pixels. */
const ROWS = [4, 6, 8, 10, 10, 12, 12, 14, 14, 14, 14, 14, 12, 12, 10, 8]

export const EGG = ROWS.map((half, y) => {
  const width = String(half * 8)
  return `M${String(100 - half * 4)} ${String(18 + y * 8)}h${width}v8h-${width}z`
}).join('')

export const SPOTS = 'M80 50h16v16h-16zM112 74h16v8h8v8h-24zM72 90h16v16h-16zM104 114h16v8h-16zM104 34h8v8h-8z'

/** What is left of it: a bowl with a jagged rim. */
export const SHELL = `M44 114${'h4v4h4v4h4v4h4v-4h4v-4h4v-4h4'.repeat(4)}v16h-8v8h-8v8h-80v-8h-8v-8h-8z`

/** The largest box a dino fits in as it stands in its shell. */
export function standing(width: number, height: number): { x: number; y: number; width: number; height: number } {
  const scale = Math.min(150 / width, 96 / height)
  const [w, h] = [width * scale, height * scale]
  return { x: 100 - w / 2, y: 128 - h, width: w, height: h }
}
