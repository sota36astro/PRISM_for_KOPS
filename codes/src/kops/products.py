"""Publish a related set of reduction files after every new file is ready."""
from contextlib import contextmanager
import fcntl
import os
from pathlib import Path
from tempfile import TemporaryDirectory


def extraction_path(directory, source_stem, *, allow_legacy=False):
    """Use the canonical aperture FITS name; optionally read pre-rename extractions."""
    path = directory/f'{source_stem}_a.fits'
    if allow_legacy and not path.exists():
        legacy = directory/f'{source_stem}_1d.fits'
        if legacy.is_file():
            return legacy
    return path


def preprocess_index(directory):
    """Prefer the current preprocessing index, including when old products coexist."""
    current = directory/'records'/'01_preprocess'/'stage01_index.json'
    for path in (current, directory/'stage01_index.json', directory/'stage0_index.json'):
        if path.is_file():
            return path
    return current


@contextmanager
def product_update(directory, *, marker=None):
    """Serialize writers and restore the previous files if publishing fails."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    lock = os.open(directory, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX)
        with TemporaryDirectory(prefix='.kops-save-', dir=directory) as work:
            stage = Path(work)/'new'
            stage.mkdir()
            yield stage
            fresh = [p.relative_to(stage) for p in stage.rglob('*') if p.is_file()]
            # Consumers of stage 01 check the marker and then use the index.
            paths = sorted(fresh, key=lambda p: (p.name in ('stage01_index.json', 'master_archive_index.json'), p))
            backups = {}
            changed = []
            pending = directory/marker if marker else None
            interrupted = pending is not None and pending.exists()
            if pending:
                new_marker = Path(work)/'marker'
                new_marker.write_text('{"status": "publishing"}\n')
                new_marker.replace(pending)
            try:
                for i, relative in enumerate(paths):
                    dest = directory/relative
                    if not dest.parent.resolve().is_relative_to(directory.resolve()):
                        raise ValueError(f'Invalid product location: {dest}')
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    if dest.exists() or dest.is_symlink():
                        backup = Path(work)/f'previous-{i}'
                        os.link(dest, backup, follow_symlinks=False)
                        backups[dest] = backup
                    (stage/relative).replace(dest)
                    changed.append(dest)
            except BaseException:
                for dest in reversed(changed):
                    if dest in backups:
                        backups[dest].replace(dest)
                    else:
                        dest.unlink(missing_ok=True)
                if pending and not interrupted:
                    pending.unlink(missing_ok=True)
                raise
            if pending:
                if marker == '.stage01_in_progress.json':
                    # A complete new save also recovers an interrupted legacy publication.
                    (directory/'.stage0_in_progress.json').unlink(missing_ok=True)
                pending.unlink()
    finally:
        os.close(lock)
