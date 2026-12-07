"""`clawbio observe`: a live, agent-independent view of what ClawBio runs.

Reading side (this package's ``model``, ``render``, ``web`` and ``cli``) needs
only the standard library; the recording side (``probe``) is imported on its
own and must never be pulled in from here.
"""
