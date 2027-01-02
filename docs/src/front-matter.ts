import { z } from 'astro/zod'

const nonEmpty = z.string().min(1)
const textFields = (...names: string[]): z.ZodObject<Record<string, typeof nonEmpty>, z.core.$strict> =>
  z.strictObject(Object.fromEntries(names.map((name) => [name, nonEmpty])))
const listOf = <Item extends z.ZodType>(item: Item): z.ZodArray<Item> => z.array(item).min(1)

const links = listOf(textFields('text', 'href'))
const cards = listOf(
  z.strictObject({ title: nonEmpty, details: nonEmpty, link: nonEmpty.optional(), badge: nonEmpty.optional() }),
)
const steps = listOf(z.strictObject({ figure: nonEmpty, text: nonEmpty }))

const percent = z.int().min(0).max(100)
const person = z.strictObject({ gene: nonEmpty, result: nonEmpty, works: z.boolean() })
const installWay = z.strictObject({ name: nonEmpty, command: nonEmpty.optional() })

const eventBase = {
  kind: z.enum(['hackathon', 'online', 'meetup']),
  lang: z.literal('es').optional(),
  guests: z.int().min(1).optional(),
  poster: z.strictObject({
    word: nonEmpty.optional(),
    dino: z
      .enum([
        'rex',
        'triceratops',
        'parasaurolophus',
        'carnotaurus',
        'ankylosaurus',
        'spinosaurus',
        'allosaurus',
        'upright',
        'raptor',
        'dilophosaurus',
        'brachiosaurus',
      ])
      .optional(),
    photo: nonEmpty.optional(),
    ink: z.enum(['bright', 'pale', 'deep', 'plain']).optional(),
  }),
}
const eventFacts = { starts: z.iso.date(), date: nonEmpty, title: nonEmpty, place: nonEmpty, links }
const event = z.union([
  z.strictObject({ ...eventBase, ...eventFacts, luma: nonEmpty.optional() }),
  z.strictObject({ ...eventBase, ...z.object(eventFacts).partial().shape, luma: nonEmpty }),
])

const pageParts = z
  .strictObject({
    agents: listOf(nonEmpty),
    broken: z.strictObject({
      left: z.array(percent).min(2),
      steps,
      labels: textFields('going', 'lost'),
    }),
    basics: cards,
    cards,
    clawbio: cards,
    events: listOf(event),
    examples: listOf(textFields('ask', 'skill', 'result')),
    explore: cards,
    extras: cards,
    herd: textFields('hint').extend(
      z.strictObject({ guest: nonEmpty, pause: nonEmpty, play: nonEmpty }).partial().shape,
    ),
    install: z.strictObject({
      ways: listOf(installWay),
      labels: textFields('ways', 'copy', 'copied').extend({ prompt: nonEmpty.optional() }),
    }),
    motion: textFields('pause', 'play'),
    next: z.strictObject({ title: nonEmpty, text: nonEmpty, links }),
    numbers: cards,
    options: cards,
    photo: z.strictObject({ src: nonEmpty, alt: nonEmpty, width: z.int().min(1), height: z.int().min(1) }),
    prompt: textFields('where', 'ran', 'pause', 'play'),
    rule: z.strictObject({
      steps,
      medicine: nonEmpty,
      people: listOf(person),
      file: nonEmpty,
      code: listOf(nonEmpty),
      agents: listOf(nonEmpty),
      answer: nonEmpty,
    }),
    same: z.strictObject({
      labels: textFields('medicine', 'first', 'second', 'match', 'same', 'differs'),
      answers: textFields('avoid', 'caution', 'standard', 'indeterminate'),
    }),
    skyline: textFields('demo', 'none'),
    sources: listOf(textFields('name', 'text', 'art', 'link')),
    stats: cards,
    steps: cards,
    ticket: textFields('details', 'online'),
    wall: textFields('show', 'all', 'guests', 'page', 'online').extend({
      kinds: z.record(nonEmpty, nonEmpty),
      more: textFields('text', 'href'),
    }),
  })
  .partial()

export const frontMatter = pageParts.extend({
  title: nonEmpty.max(100).optional(),
  description: z.string().min(20).max(200).optional(),
  frame: z.enum(['doc', 'wide', 'bands', 'bare']).default('doc'),
  source: nonEmpty.optional(),
  social: z
    .strictObject({ type: nonEmpty, title: nonEmpty, description: nonEmpty, image: z.url() })
    .partial()
    .optional(),
  search: z.boolean().default(true),
  italic: z.boolean().default(false),
})
