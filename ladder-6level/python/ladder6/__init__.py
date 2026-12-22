"""6-level ladder RAQR design study: 4-level (Harnessing-type) vs 5-level (MC-RAQR) vs 6-level ladders
on ONE physically consistent (ARC) parameter set, built on the shared N-level core.

The core lives ONLY in the shared-core worktree; it is imported by path (no copy):
    <...>/RydbergComms-wt/shared-core/python/utils/{nlevel.py, arc_cs.py}
Override with the environment variable RYDBERG_SHARED_CORE=<path to shared-core/python>.
"""
import os
import sys

_default = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "shared-core", "python")
_core = os.path.join(os.path.abspath(os.environ.get("RYDBERG_SHARED_CORE", _default)), "utils")
if not os.path.isfile(os.path.join(_core, "nlevel.py")):
    raise ImportError(f"shared-core not found at {_core}; set RYDBERG_SHARED_CORE")
if _core not in sys.path:
    sys.path.insert(0, _core)

import nlevel as nl  # noqa: E402,F401
