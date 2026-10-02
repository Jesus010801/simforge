"""Compatibility alias: the GROMACS runner now lives in ``core.gromacs.runner``.

This module *is* ``core.gromacs.runner`` (same module object), not a copy or
a re-export, so ``from analysis.campaign.gmx import run_gmx`` and
``monkeypatch.setattr(analysis.campaign.gmx, ...)`` behave exactly as before.
"""
import sys

from core.gromacs import runner as _runner

sys.modules[__name__] = _runner
