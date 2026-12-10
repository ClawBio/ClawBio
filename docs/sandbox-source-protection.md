# Source protection for sandboxed runs

`clawbio run <skill> --sandbox` keeps the source checkout read-only for the skill
subprocess. With an installed wheel, the protected root is the bundled ClawBio
package directory. SRT enforces the deny-write rule through the operating system;
this is not a PreToolUse hook. Literal path rules require SRT 0.0.83 or newer.

The runner refuses an output path that is the source root, lies inside it, or is
an ancestor containing it. It resolves symlinks before checking. This validation
happens before output-directory creation, and before profile creation for a
`full-profile` request with an unsafe output path.

The current checkout default, `output/`, is therefore refused with `--sandbox`.
Supply an output directory outside source:

```bash
# Disposable demo results
uv run python clawbio.py run pharmgx --demo --sandbox --output /tmp/clawbio/demo-run

# Retained results (replace the input path with your own)
uv run python clawbio.py run pharmgx --input /path/to/input.txt --sandbox --output ~/work/clawbio/my-run
```

Changing the defaults to `/tmp/clawbio/` for demos and `~/work/clawbio/` for real
runs is separate work. Unsandboxed runs retain their existing output behavior.

## Scope

This restricts skill subprocesses, not the coordinating agent's independent file
tools or the runner's own audit/profile writes. Existing network, read-access and
shared-temp policies are unchanged. Giving the coordinating agent read-only source
access requires configuration in the agent host.

## Verification

Synthetic checks cover output rejection (including symlinks and ancestors) and
real sandbox attempts to create, modify, delete, rename and write through a
symlink into source. Output and temporary-file writes must still succeed. Run:

```bash
uv run pytest clawbio/tests/test_sandbox_writes.py -v
CLAWBIO_TEST_SRT=1 uv run pytest clawbio/tests/test_sandbox_source_integration.py -v
```

The OS test is opt-in and requires SRT plus permission to launch its native sandbox.
A startup failure is a test failure, not evidence of source protection. It has
been run on macOS; Linux enforcement remains unverified here.
