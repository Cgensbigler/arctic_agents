"""Narrow, auditable cleanup for enhancement-generated intermediates."""

from __future__ import annotations

from pathlib import Path

DEFAULT_LIMIT_BYTES = 100 * 1024 * 1024


def cleanup_large_intermediates(
    paths: list[Path], *, limit_bytes: int = DEFAULT_LIMIT_BYTES, dry_run: bool = True
) -> list[dict[str, object]]:
    """Remove only explicitly listed regular files exceeding ``limit_bytes``.

    Callers must pass files created for an enhancement run.  Directories,
    symlinks, and any path outside the supplied list are never traversed.
    ``dry_run`` defaults to true to prevent an analysis command from deleting
    caches, retained reference runs, or user input by accident.
    """
    actions: list[dict[str, object]] = []
    for path in paths:
        path = Path(path)
        if not path.exists() or not path.is_file() or path.is_symlink():
            continue
        size = path.stat().st_size
        if size <= limit_bytes:
            continue
        action = {"path": str(path), "bytes": size, "deleted": not dry_run}
        if not dry_run:
            path.unlink()
        actions.append(action)
    return actions

