# CI execution evidence

The existing `CI` workflow publishes structured receipts for commands it already
runs. `scripts/ci_execution_evidence.py` records the argument vector, process exit
code, tested commit and, for pytest suites, observed JUnit results. It does not
select extra tests, change required checks, execute instructions from a PR body,
or decide whether a PR may merge.

## Artifacts and identity

Each completed or interrupted job attempts to upload `execution.json` and its
available JUnit XML reports, using `if: always()` and 30-day retention. The files
live under `$RUNNER_TEMP/clawbio-execution-evidence` so benchmark checkout cleanup
does not erase them. If checkout itself fails, the recorder may be unavailable;
consumers must treat a missing artifact as missing evidence.

| Job | Artifact | Expected command IDs |
| --- | --- | --- |
| `test (3.12)`, `test (3.13)`, `test (3.14)` | `execution-evidence-test-<version>` | `cli-list`, `repo-tests`, `library-tests`, `demo-snapshots`, `affected-skills` |
| `skill-harness` | `execution-evidence-skill-harness` | `harness-selection`, then `shell:<skill>` for each selected harness |
| `benchmark` | `execution-evidence-benchmark` | `reference-benchmark` |
| `scientific-audit` | `execution-evidence-scientific-audit` | `scientific-smoke`, `scientific-baseline` |

Schema version 1 records `repository`, `event_name`, `run_id`, `run_attempt`,
`pr_number`, `head_sha`, `base_sha`, `tested_sha`, `workflow_ref`, `job` and
`job_name`. `tested_sha` comes from the actual checkout's `git rev-parse HEAD`;
the audited PR head and the tested synthetic merge commit may differ. Merge-group
receipts use the group's head and base. Push receipts have `pr_number: null`,
`head_sha == tested_sha`, and the event's `before` commit as `base_sha`.

`environment` includes the platform and `uv.lock` SHA-256. `python` is the actual
recorder interpreter only for commands wrapped with `--python-runtime`, where CI
invokes both recorder and command in the same uv environment. It is null for
shell or conda harnesses, whose runtime this recorder does not verify.
`recorder_python` separately identifies the recording interpreter.

## Command outcomes

Every command has `id`, `argv`, `status`, `exit_code`, `counts` and `reason`.
Executed commands also include start/end timestamps and a bounded `failures`
list. A planned step that was never reached still appears in the final manifest.

| Status | Meaning |
| --- | --- |
| `PASSED` | Process returned zero; if JUnit was requested, at least one test passed and no tests failed or errored. |
| `FAILED` | Process returned a nonzero code, or JUnit records failures or errors. |
| `SKIPPED` | All collected tests were skipped, or an explicit reason records an unexecuted skip. |
| `NOT_RUN` | No test cases were collected, the process could not start, setup failed, or the step was not reached. |
| `NOT_APPLICABLE` | Existing CI selection found no applicable work, or the record describes selection rather than test execution. |
| `NOT_VERIFIED` | The process returned zero but the requested JUnit report is missing or unusable, so test results cannot be verified. |

`exit_code` retains the actual process result when a process was attempted, even
for `NOT_RUN` or `NOT_VERIFIED`. It is null when no process was attempted. The
existing affected-skill pytest exit-code-5 allowance still returns success to CI,
but the receipt retains exit code 5 and `NOT_RUN`; it never claims tests passed.

JUnit `counts` contains `tests`, `passed`, `failed`, `errors` and `skipped`, derived
from actual testcase elements without double-counting suite summary attributes.
Zero collected tests and all-skipped suites are never `PASSED`. Reports over
4 MiB, malformed XML, entity declarations and non-JUnit roots are rejected.
Failure details contain at most 20 actual failing test identities, each limited
to 300 characters, and failure/error messages limited to 500 characters. Full
tracebacks are not copied into the JSON manifest.

For commands without JUnit, `counts` is null. A successful CLI or shell process
does not establish an assertion count. A successful `scientific-baseline` command
means the existing baseline comparison passed; it does not mean every scientific
case passed. Raw `scientific-smoke` and baseline results remain separate records.

## Consumers and limitations

Receipts are untrusted data produced by the code under test. A consumer must
verify the artifact's repository, workflow, run, attempt, job and commit identity
against GitHub metadata, including the relationship between tested merge commits
and the current PR head. It must reject stale, mismatched or incomplete evidence
and must never execute artifact contents. A receipt by itself does not prove the
workflow was trustworthy or that unselected tests passed.

The recorder preserves the wrapped command's exit semantics, with the one
existing explicit pytest no-tests allowance. Its own recording or upload errors
can fail a CI step because no trustworthy receipt was produced. Cancellation,
runner loss or checkout failure can prevent finalisation or upload entirely.
Missing evidence must remain visible to the reviewer.

## Local verification

Run `uv run pytest tests/test_ci_execution_evidence.py -q`. These tests execute
synthetic subprocesses and a real throwaway pytest suite, including a deliberate
failure and skip, and check JUnit parsing, retained exit codes, provenance,
unreached steps, shell runtime reporting and workflow upload conditions. They
are local synthetic verification of the recorder, not a live GitHub CI run or a
claim about scientific validity of a contributor's change.
