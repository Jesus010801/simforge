"""Assembly manifest serialization.  Writing happens only on explicit request."""
from __future__ import annotations

import json
from pathlib import Path

from core.assembly.models import SCHEMA_VERSION, AssemblyManifest


class ManifestWriteRefused(RuntimeError):
    pass


def manifest_json(manifest: AssemblyManifest) -> str:
    return json.dumps(manifest.model_dump(mode="json"), indent=2, sort_keys=False, default=str)


def write_manifest(manifest: AssemblyManifest, path: Path) -> Path:
    """Write the manifest to ``path`` — the only file S1 may ever create.

    Refuses to overwrite anything that is not itself an assembly manifest, so
    a mistyped ``--manifest-out`` can never clobber a molecular artifact.
    """
    path = Path(path).resolve()
    if path.exists():
        try:
            existing = json.loads(path.read_text())
            ok = isinstance(existing, dict) and existing.get("schema_version") == SCHEMA_VERSION
        except (ValueError, OSError, UnicodeDecodeError):
            ok = False
        if not ok:
            raise ManifestWriteRefused(f"refusing to overwrite {path}: it is not a SimForge assembly manifest")
    if not path.parent.is_dir():
        raise ManifestWriteRefused(f"directory does not exist: {path.parent}")
    path.write_text(manifest_json(manifest) + "\n")
    return path
