"""R-1 (real MEUG channel, simulation in progress): --execute plans nothing and writes nothing.

The directory is only read; an mdrun may be appending to its outputs while the
test runs, so the check is: no operation, no workspace, no new file from us.
"""
from __future__ import annotations

import os
from pathlib import Path

import pytest

from core.assembly_execution.executor import execute
from core.assembly_execution.models import StopReason

R1 = Path(os.environ.get("SIMFORGE_MEUG_DIR", "/home/jesusxd/Escritorio/Canal_MEUG_M2/R-1"))
pytestmark = pytest.mark.skipif(not (R1 / "R2_MEUG_intermediate_M2.gro").is_file()
                                or (R1 / ".simforge").exists(),
                                reason="real MEUG R-1 directory not available (or already has a workspace)")


def test_r1_simulation_started_zero_operations_zero_writes():
    names_before = set(os.listdir(R1))
    r = execute(R1)
    assert r.stop_reason == StopReason.NOTHING_TO_DO and r.final_progress == "simulation_started"
    assert r.operations_executed == 0 and not r.workspace_written
    assert not (R1 / ".simforge").exists()
    new = set(os.listdir(R1)) - names_before
    assert not [n for n in new if "simforge" in n or n.startswith(".")]
