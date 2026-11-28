"""Put the shared modules on ``sys.path``.

The project uses flat, script-style imports (``import imf``, ``import pit_core``,
``import selection``) so that every entry point can be run directly. Those
modules now live in ``core/`` and the gate folders, so scripts in ``gate2/`` and
``gate3/`` start with::

    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import _paths  # noqa: F401,E402

This module then adds ``core/`` and ``coding/`` to the search path. Keeping the
logic here means the convention is documented once instead of in every script.

Run order is in ``coding/README.md``.
"""

from __future__ import annotations

import sys
from pathlib import Path

CODING = Path(__file__).resolve().parent
CORE = CODING / "core"


def setup() -> Path:
    """Insert the shared-module directories into ``sys.path``; return ``coding``."""
    for directory in (CORE, CODING):
        if str(directory) not in sys.path:
            sys.path.insert(0, str(directory))
    return CODING


setup()
