"""Read-only format adapters: file contents -> canonical in-memory views.

Formats are an adapter concern only.  Everything downstream (classification,
resolution, planning) consumes ``StructureView`` / ``TopologyFile`` objects and
never branches on a file extension.
"""
