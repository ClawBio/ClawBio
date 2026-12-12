"""Legacy ``core`` import path for the fine-mapping skill.

The package lives in ``fine_mapping_core``. The clawbio_bench finemapping
driver still imports ``core.abf``, ``core.susie`` and friends, so this package
points its search path at the real one. It replaces a tracked symlink, which
the claude.ai plugin uploader rejects (issue #1088). Remove it once
clawbio_bench imports ``fine_mapping_core``.
"""

from pathlib import Path

__path__ = [str(Path(__file__).resolve().parent.parent / "fine_mapping_core")]
