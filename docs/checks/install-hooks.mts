#!/usr/bin/env node
// `npm install` runs this (the `prepare` script): point git at docs/.githooks so the
// pre-commit hook runs. Skipped in CI and outside a git checkout, and never fails the install.
import { execFileSync } from 'node:child_process'

if (process.env['CI']) {
  process.exit(0)
}
try {
  const top = execFileSync('git', ['rev-parse', '--show-toplevel'], { encoding: 'utf8' }).trim()
  const prefix = execFileSync('git', ['rev-parse', '--show-prefix'], { encoding: 'utf8' }).trim()
  execFileSync('git', ['config', 'core.hooksPath', `${prefix}.githooks`], { cwd: top })
  console.log(`git hooks: core.hooksPath = ${prefix}.githooks`)
} catch {
  // Not a git checkout (e.g. a tarball install): nothing to set up.
}
