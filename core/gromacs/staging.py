"""GROMACS side of the S2 transaction: re-exports ``core.transaction.files``
(generic staging/commit/provenance) and adds ``run_staged``.

The S2 API is unchanged.  ``commit`` here resolves ``_replace`` from *this*
module at call time, so ``monkeypatch.setattr(core.gromacs.staging,
"_replace", ...)`` keeps working exactly as before the extraction.
"""
from __future__ import annotations

import os
from typing import Optional

from core.transaction import files as _files
from core.transaction.files import (  # noqa: F401  (re-exported S2 API)
    PROVENANCE_SUFFIX, Staging, default_provenance_path, finish_failed, fingerprint, result_from_sidecar,
    target_violations, try_reuse, write_provenance,
)

_replace = os.replace


def commit(result, st, mapping, prov):
    return _files.commit(result, st, mapping, prov, replace=lambda a, b: _replace(a, b))


# ── execution inside the staging directory ─────────────────────────────────

def run_staged(args: list[str], staging: Staging, *, gmx: str, stdin: Optional[str] = None,
               timeout: float = 3600.0):
    """Run one gmx command in the staging dir via the shared runner; return a record."""
    from core.gromacs.models import GmxInvocation
    from core.gromacs.runner import gmx_error_summary, run_gmx
    r = run_gmx(args, stdin=stdin, gmx=gmx, cwd=staging.path, timeout=timeout)
    return r, GmxInvocation(argv=[gmx, *args], stdin=stdin, returncode=r.returncode,
                            duration_s=round(r.duration_s, 3), gmx_version=r.gmx_version,
                            stdout_tail=r.tail("stdout"), stderr_tail=r.tail("stderr"),
                            error_summary="" if r.ok else gmx_error_summary(r.stderr))


