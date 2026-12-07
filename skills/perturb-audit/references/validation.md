# Integration validation

Validated locally on Windows with Python 3.12.14. Python 3.13/3.14 and Linux/macOS
were not run in this integration session; CI should exercise that matrix.

- Supplied independent regression baseline: 32 passed before numerical changes.
- Supplied offline demo: completed, including all 19 PNGs; the inherited
  Matplotlib orientation deprecation was subsequently fixed.
- Test-first integration baseline: 14 failures and one setup error before the
  entrypoint/adapter existed. Generic pairing then exposed a pandas read-only
  mask, corrected by explicitly copying the eligibility mask.
- Completed skill suite: 58 passed, including deterministic demo snapshot,
  property tests, mathematical known answers, ten varied synthetic inputs,
  long/wide equivalence, legacy compatibility, interrupted/resumed checkpoints,
  changed-input cache invalidation, privacy and output ownership.
- Final combined skill/catalog/runner allowlist/license/directory/public-claim
  checks: 205 passed, one skipped, one expected failure. UTF-8 was enabled for
  this Windows run. This total includes the skill tests.
- Shared portable-path checks: three passed after fixing Windows separators in
  the shared replay writer. A generated-command regression failed before that fix.
- Agent Skills validation, CLI discovery, offline lockfile consistency and
  `git diff --check`: passed.
- Registered CLI demo and explicit resume: exit 0, all 19 figures present.
  Representative centered specificity and energy plots were visually inspected.

The broader `tests/` run reported 984 passed, 29 failed, six skipped and two
expected failures before the final targeted corrections. Many failures concerned
Windows path separators, Bash/WSL paths, executable permission bits and console
encoding in other components. One failure identified a skill-root README, whose
content was preserved in scientific-context.md. The user subsequently explicitly
requested a root README containing a worked usage example; that request takes
precedence over the repository's default no-root-README convention. A completely clean full-suite
run is not claimed; no clean-branch baseline comparison was performed. Logs are
under the local ignored output/perturb-audit-*.txt paths.

The current Bash bundle was generated and its path rendering tested; it was not
executed end to end under this Windows/WSL setup. The audit's explicit CLI resume
was exercised. External input files must remain available for replay.

Live GitHub searches found no open contribution matching perturbation. Related
open work reviewed by title included PRs 1054 (doublets), 1055 (annotation) and
1056 (pseudobulk); those tasks are upstream/separate from this response audit.
The originating implementation repository was never accessed.

## Remaining limitations and optional follow-up

Inherited reliability/decision thresholds remain uncalibrated heuristics. The
analysis fits descriptive means on supplied eligible rows, retains an in-memory
wide matrix, uses candidate-dependent gene axes for directed mismatches, and
does not harmonize identifiers or aggregate replicates.

Potential follow-ups, each requiring its own assumptions and tests: a training-only
fit/transform reference; genuine first-SVD residuals; compatible-SE noise correction;
independent-split magnitude structure; DE-frequency controls; biological uncertainty;
explicit direct-target masking; baseline-free analysis; fixed-common-axis and
bidirectional mismatch sensitivity. These capabilities are explicitly unavailable
in v0.1.0; none silently falls back to another method.
