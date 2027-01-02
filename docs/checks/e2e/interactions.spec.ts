import { expect } from '@playwright/test'
import { DOCS, ROOT, settle, test } from './helpers.ts'

const COMMUNITY = `${DOCS}community/`

test.describe('install line (InstallBar)', () => {
  test.use({ permissions: ['clipboard-read', 'clipboard-write'] })

  test('copies the command of the chosen way, and says so', async ({ page }) => {
    await page.goto(ROOT)
    await settle(page)
    const bar = page.locator('.install').first()
    const read = async (): Promise<string> => {
      const text = await page.evaluate(async () => navigator.clipboard.readText())
      return text
    }
    await bar.getByRole('button', { name: 'Copy' }).focus()

    await expect(async () => {
      await page.keyboard.press('Enter')
      await expect(bar.getByRole('status')).toHaveText('Copied', { timeout: 500 })
    }).toPass()
    expect(await read()).toBe('pip install clawbio')

    await bar.getByRole('button', { name: 'AI agent' }).click()
    await bar.getByRole('button', { name: 'Copy' }).click()

    await expect(bar.getByRole('status')).toHaveText('Copied')
    expect(await read()).toContain('AGENTS.md')
  })

  test('copies the setup prompt from the box on the first screen, not the question typed in it', async ({ page }) => {
    await page.goto(ROOT)
    await settle(page)
    const box = page.locator('.hero .ask')
    await box.getByRole('button', { name: 'Copy setup prompt' }).focus()
    await page.keyboard.press('Enter')

    await expect(box.getByRole('status')).toHaveText('Copied')
    expect(await page.evaluate(async () => navigator.clipboard.readText())).toMatch(/^Download ClawBio/u)
  })
})

test.describe('code blocks', () => {
  test.use({ permissions: ['clipboard-read', 'clipboard-write'] })

  test('copy the code without the prompt, and say so beside the button', async ({ page }) => {
    await page.goto(`${DOCS}usage`)
    await settle(page)
    const block = page.locator('.prose div[class*="language-"]').first()
    const wordBesideButton = async (): Promise<string> => {
      const word = await block.locator('button.copy').evaluate((button) => getComputedStyle(button, '::before').content)
      return word
    }
    await block.hover()

    expect(await wordBesideButton()).not.toContain('Copied')

    await block.locator('button.copy').click()

    await expect.poll(wordBesideButton).toContain('Copied')
    const code = (await block.locator('code').textContent()) ?? ''
    expect(code.replaceAll(/^\$ /gmu, '').trim()).toBe(
      (await page.evaluate(async () => navigator.clipboard.readText())).trim(),
    )
  })
})

test.describe('pause button (HelixHero)', () => {
  test('stops everything that moves by itself, and starts it again', async ({ page }) => {
    await page.goto(ROOT)
    await settle(page)
    await page.waitForTimeout(500)
    const picture = async (): Promise<string> => {
      const { typed, helix } = await page.evaluate(() => ({
        typed: document.querySelector('.hero .typed')?.textContent ?? '',
        helix: document.querySelector<HTMLCanvasElement>('.hero canvas')?.toDataURL() ?? '',
      }))
      return typed + helix
    }
    await page.getByRole('button', { name: 'Pause animations' }).click()
    const before = await picture()
    await page.waitForTimeout(500)

    expect(await picture()).toBe(before)
    await expect(page.locator('.belt').first()).toHaveCSS('animation-play-state', 'paused')

    await page.getByRole('button', { name: 'Play animations' }).click()

    await expect.poll(picture).not.toBe(before)
    await expect(page.locator('.belt').first()).toHaveCSS('animation-play-state', 'running')
  })
})

test.describe('pause button (EventHero, ContributorHerd)', () => {
  test('stops the dinosaurs on the Events page', async ({ page }) => {
    await page.goto(`${ROOT}events/`)
    await settle(page)
    const dino = page.locator('.event-hero .herd svg').first()

    await expect(dino).toHaveCSS('animation-iteration-count', 'infinite')

    await page.getByRole('button', { name: 'Pause animations' }).click()

    await expect(dino).toHaveCSS('animation-name', 'none')
  })

  test('stops the herd on the community page', async ({ page }) => {
    await page.goto(COMMUNITY)
    await settle(page)
    await page.waitForTimeout(3000)
    await page.getByRole('button', { name: 'Pause animations' }).click()
    await page.waitForTimeout(200)
    const places = async (): Promise<string> => {
      const all = await page.locator('.walker').evaluateAll((w) => w.map((e) => e.getAttribute('style')).join('|'))
      return all
    }
    const before = await places()
    await page.waitForTimeout(3000)

    expect(await places()).toBe(before)

    await page.getByRole('button', { name: 'Play animations' }).click()

    await expect.poll(places, { timeout: 10_000 }).not.toBe(before)
  })
})

test.describe('buttons of the moving parts', () => {
  test('SkillDemo pauses, plays, and starts again', async ({ page }) => {
    await page.goto(`${DOCS}skills/gwas-prs`)
    await settle(page)
    const demo = page.locator('.demo')
    await demo.scrollIntoViewIfNeeded()
    const time = async (): Promise<number> => Number(await demo.getByRole('slider').inputValue())
    await demo.getByRole('button', { name: 'Pause' }).click()
    const paused = await time()
    await page.waitForTimeout(500)

    expect(await time()).toBe(paused)

    await demo.getByRole('button', { name: 'Play', exact: true }).click()

    await expect.poll(time).not.toBe(paused)

    await demo.getByRole('slider').press('End')
    await demo.getByRole('button', { name: 'Replay' }).click()

    await expect.poll(time).toBeLessThan(3)
  })

  test('StepVideo pauses, goes to a step, and restarts', async ({ page }) => {
    await page.goto(`${DOCS}tutorials/setup`)
    await settle(page)
    const player = page.locator('.step-video').first()
    await player.scrollIntoViewIfNeeded()
    const time = async (): Promise<number> => {
      const seconds = await player.locator('video').evaluate((v: HTMLVideoElement) => v.currentTime)
      return seconds
    }
    await expect.poll(time).toBeGreaterThan(0)
    await player.getByRole('button', { name: 'Pause' }).click()

    await expect(player.getByRole('button', { name: 'Play' })).toBeVisible()

    const second = player.getByRole('button', { name: /^2\./u })
    await second.click()

    await expect(second).toHaveAttribute('aria-current', 'step')

    const atSecondStep = await time()
    await player.getByRole('button', { name: 'Restart' }).click()

    await expect.poll(time).toBeLessThan(atSecondStep)
    await expect(second).not.toHaveAttribute('aria-current', 'step')
  })

  test('EventWall shows only the chosen kind of event', async ({ page }) => {
    await page.goto(`${ROOT}events/`)
    await settle(page)
    const wall = page.locator('.event-wall')
    const filter = wall.getByRole('group').getByRole('button').nth(1)
    await filter.scrollIntoViewIfNeeded()
    const number = Number(/\d+$/u.exec(((await filter.textContent()) ?? '').trim())?.[0])

    expect(await wall.locator('.cards > li').count()).toBeGreaterThan(number)

    await expect(async () => {
      await filter.click()
      await expect(wall.locator('.cards > li')).toHaveCount(number, { timeout: 500 })
    }).toPass()
    await expect(filter).toHaveAttribute('aria-pressed', 'true')
  })

  test('HatchRex hatches the chosen dinosaur under the typed name, and keeps it', async ({ page }) => {
    await page.goto(COMMUNITY)
    await settle(page)
    const hatch = page.locator('.hatch')
    await hatch.scrollIntoViewIfNeeded()
    await hatch.getByRole('textbox').fill('Ada')
    await hatch.locator('.species').last().click()
    await hatch.locator('.submit').click()

    await expect(hatch.locator('[aria-live]')).toContainText('Ada')

    await page.reload()
    await hatch.scrollIntoViewIfNeeded()

    await expect(hatch.locator('[aria-live]')).toContainText('Ada')
    await expect(hatch.locator('.species').last()).toHaveAttribute('aria-pressed', 'true')
  })

  test('EventTrail shows the chosen stop, and plays from stop to stop', async ({ page }) => {
    await page.goto(COMMUNITY)
    await settle(page)
    const trail = page.locator('.trail')
    await trail.scrollIntoViewIfNeeded()
    const stops = trail.locator('.stops button')
    const title = trail.getByRole('heading')
    const first = (await title.textContent()) ?? ''
    await stops.last().click()

    await expect(stops.last()).toHaveAttribute('aria-pressed', 'true')
    await expect(title).not.toHaveText(first)

    const button = trail.locator('.play')
    const word = (await button.textContent()) ?? ''
    await button.click()

    await expect(button).not.toHaveText(word)
  })

  test('ContributorRace runs again', async ({ page }) => {
    await page.goto(`${DOCS}community/contributors`)
    await settle(page)
    const race = page.locator('.race')
    await race.scrollIntoViewIfNeeded()

    await expect(race.locator('.running')).toHaveCount(0, { timeout: 10_000 })

    await race.getByRole('button').click()

    await expect(race.locator('.running').first()).toBeAttached()
  })

  test('BenchHero replays the run, and picks out the tests of one skill', async ({ page }) => {
    await page.goto(`${ROOT}benchmarks/`)
    await settle(page)
    const hero = page.locator('.bench-hero')

    await expect(hero).toHaveClass(/rest/u, { timeout: 10_000 })

    await hero.locator('.replay').click()

    await expect(hero).not.toHaveClass(/rest/u)

    const skill = page.locator('.skills button').first()
    await skill.click()

    await expect(skill).toHaveAttribute('aria-pressed', 'true')
    await expect(hero.locator('rect.faint').first()).toBeAttached()
  })
})
