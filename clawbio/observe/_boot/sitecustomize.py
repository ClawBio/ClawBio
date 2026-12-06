# Loaded by Python at start-up when `clawbio run` puts this folder on PYTHONPATH.
# Plain syntax on purpose: a foreign interpreter (an old Python inside a conda
# tool) may import this file too, and must fail quietly rather than crash.
import os
import sys

try:
    from clawbio.observe import probe

    probe.install()
except Exception:
    pass

# Python imports only one sitecustomize. Hand over to the one this folder hid.
_here = os.path.dirname(os.path.abspath(__file__))
_saved_path = list(sys.path)
try:
    sys.path[:] = [p for p in sys.path if os.path.abspath(p or os.curdir) != _here]
    _ours = sys.modules.pop("sitecustomize", None)
    try:
        import sitecustomize  # noqa: F401  (the next one on the path, if any)
    except ImportError:
        if _ours is not None:
            sys.modules["sitecustomize"] = _ours
    except Exception:
        pass
finally:
    sys.path[:] = _saved_path
