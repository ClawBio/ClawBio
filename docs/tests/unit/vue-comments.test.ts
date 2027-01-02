import { globSync, readFileSync } from 'node:fs'
import { expect, test } from 'vitest'

test('no Vue template tells the type checker to skip a line', () => {
  const files = globSync('src/**/*.vue')
  const skipped = files.filter((file) => /@vue-(expect-error|ignore|nocheck|skip)/u.test(readFileSync(file, 'utf8')))

  expect(files.length).toBeGreaterThan(0)
  expect(skipped, 'Change the type where it is declared, and delete the @vue- comment').toEqual([])
})
