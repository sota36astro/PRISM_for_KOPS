"""Keep independent nightly masters and publish exposure-matched archive masters."""
from collections import defaultdict
from decimal import Decimal
import hashlib
import json
from pathlib import Path
from shutil import copy2

from astropy.io import fits
import numpy as np

from .dark import _archive_epoch, _temperature, _validate_master_level, detector_settings, seconds_label
from .io import sha256
from .products import product_update

INDEX = 'master_archive_index.json'
GENERATED = {'inputs', 'combined'}


def fingerprint(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def archive_paths(root, *, include_combined=False):
    """Return active combined masters, with nightly members for dated fallback."""
    index = root/INDEX
    if not index.is_file():
        return {p for p in root.rglob('*') if p.is_file() and p.suffix.lower() in ('.fits', '.fit', '.fts')
                and p.relative_to(root).parts[0] not in GENERATED}
    catalog = json.loads(index.read_text())
    paths = {root/row['path'] for key in ('sources', 'manual') for row in catalog[key]}
    products = {root/row['path']: row for row in catalog.get('products', [])} if include_combined else {}
    if any(not path.resolve().is_relative_to(root.resolve()) for path in paths | products.keys()):
        raise ValueError('Archive index references a path outside master_dark')
    active = {row['sha256'] for row in catalog['sources']}
    for path, row in products.items():
        if not path.is_file():
            continue
        hashes = row.get('source_hashes')
        if hashes is None:
            try:
                hashes = fits.getdata(path, 'INPUTS')['SHA256'].astype(str).tolist()
            except (OSError, ValueError, KeyError, TypeError):
                continue
        if len(hashes) >= 2 and set(hashes) <= active:
            paths.add(path)
    return paths


def collect_manifest(path, root, stage):
    manifest = json.loads(path.read_text())
    night = manifest['date']
    members = []
    for row in manifest['masters']:
        if row['source_kind'] != 'local_group' or not row['usable'] or not row['quality_known']:
            continue
        source = Path(row['path'])
        header = fits.getheader(source)
        if (header.get('SPREDUCE') != 'DARKAVG' or header.get('FALLBACK')
                or header.get('QCSTATE') in ('HOLD', 'REJECTED', 'REVIEW_REQUIRED')):
            continue
        digest = sha256(source)
        if row.get('sha256', digest) != digest:
            raise ValueError(f'Saved master changed after the run: {source}')
        relative = Path('inputs')/night/f'{source.stem}_{digest[:16]}.fits'
        existing = root/relative
        if not existing.is_file():
            target = stage/relative
            target.parent.mkdir(parents=True, exist_ok=True)
            copy2(source, target)
            existing = target
        if sha256(existing) != digest:
            raise ValueError(f'Archived input failed checksum verification: {source}')
        frames = sorted(str(Path(item['path']).resolve()) for item in row['sources'])
        members.append(dict(path=str(relative), sha256=digest, night=night, frames=frames))
    return night, members


def merge_group(paths, destination, cfg, signature):
    """Merge disjoint samples already reduced to their per-pixel sufficient statistics."""
    sum_n = total = m2_about_zero = None
    input_table = []
    last_header = None
    temperatures = []
    for path, member in paths:
        if sha256(path) != member['sha256']:
            raise ValueError(f'Archive source changed: {path}')
        with fits.open(path, memmap=False) as hdus:
            h = hdus[0].header.copy()
            data = hdus[0].data.astype(np.float64)
            n = hdus['NVALID'].data.astype(np.int32)
            bpm = hdus['BPM'].data.astype(np.uint16)
            valid = np.isfinite(data) & (n > 0) & ((bpm & (2 | 4 | 8)) == 0)
            n = np.where(valid, n, 0)
            data = np.where(valid, data, 0.)
            if sum_n is None:
                sum_n = np.zeros_like(n)
                total = np.zeros_like(data)
                m2_about_zero = np.zeros_like(data)
                bits = np.zeros_like(bpm)
            var = hdus['VAR'].data if 'VAR' in hdus else np.full_like(data, np.nan)
            within = np.where(n > 1, var*n*(n-1), 0.)
            total += n*data
            m2_about_zero += within+n*data**2
            sum_n += n
            bits |= np.where(valid, bpm & (1 | 16), 0).astype(np.uint16)
            input_table.append(dict(name=Path(member['path']).name, night=member['night'],
                                    sha=member['sha256'], n=int(h.get('NCOMBINE', 0))))
            temp = _temperature(h, cfg)
            if temp is not None:
                temperatures.append(temp)
            last_header = h

    denom = np.where(sum_n > 0, sum_n, np.nan)
    mean = total/denom
    variance = np.maximum(m2_about_zero-total*mean, 0.)/(denom*np.where(sum_n > 1, sum_n-1, np.nan))
    bits[sum_n == 0] |= 2
    h = last_header
    for key in ('NQALEFT', 'HOTTEST', 'CLIPTEST', 'EFFMIN', 'NOISE1', 'ONESRC', 'REFMODEL',
                'STATMODE', 'SRCSHA'):
        h.pop(key, None)
    h['SPREDUCE'] = 'DARKAVG'
    h['DARKSRC'] = 'ARCHIVE_COADD'
    h['QCSTATE'] = 'APPROVED'
    h['FALLBACK'] = False
    h['OBSNIGHT'] = input_table[-1]['night']
    h['FIRSTNIT'] = input_table[0]['night']
    h['NMASTER'] = len(input_table)
    h['NCOMBINE'] = sum(row['n'] for row in input_table)
    h['NINPUT'] = h['NCOMBINE']
    h['NREJECT'] = 0
    if temperatures:
        h['MINTEMP'] = min(temperatures)
        h['MAXTEMP'] = max(temperatures)
    h['INPSHA'] = signature
    h.add_history('Archive master combined by NVALID; no exposure scaling or level matching.')
    h.add_history('VAR includes within-master and between-master sample scatter.')
    hdus = [
        fits.PrimaryHDU(mean.astype(np.float32), h),
        fits.ImageHDU(sum_n, name='NVALID'),
        fits.ImageHDU(bits, name='BPM'),
        fits.ImageHDU(variance.astype(np.float32), name='VAR'),
        fits.BinTableHDU.from_columns([
            fits.Column(name='FILENAME', format=f'{max(len(row["name"]) for row in input_table)}A',
                        array=[row['name'] for row in input_table]),
            fits.Column(name='OBSNIGHT', format='6A', array=[row['night'] for row in input_table]),
            fits.Column(name='SHA256', format='64A', array=[row['sha'] for row in input_table]),
            fits.Column(name='NCOMBINE', format='J', array=[row['n'] for row in input_table]),
        ], name='INPUTS'),
    ]
    for bit, text in {1: 'persistent high; retained', 2: 'no valid input', 16: 'hot test unavailable'}.items():
        hdus[2].header[f'BIT{bit}'] = text
    hdus[3].header['VARTYPE'] = 'MASTER_MEAN'
    destination.parent.mkdir(parents=True, exist_ok=True)
    fits.HDUList(hdus).writeto(destination, checksum=True)


def refresh_archive(run, manifests, *, combine=None):
    """Refresh the library from current nightly manifests and approved external files."""
    root, cfg = run.archive_dir, run.cfg
    combine = cfg.master_archive_combine if combine is None else combine
    temperature_unknown = 0
    with product_update(root) as stage:
        index = root/INDEX
        previous = json.loads(index.read_text()) if index.is_file() else {}
        nights = defaultdict(list)
        for member in previous.get('sources', []):
            nights[member['night']].append(member)
        revisions = previous.get('revisions', {}).copy()
        for manifest in manifests:
            night = json.loads(manifest.read_text())['date']
            revision = manifest.stat().st_mtime_ns
            if revision < revisions.get(night, 0):
                continue
            night, members = collect_manifest(manifest, root, stage)
            nights[night] = members
            revisions[night] = revision
        sources = [member for night in sorted(nights) for member in nights[night]]
        groups = defaultdict(list)
        manual = []
        ignored = []
        represented = {member['sha256'] for member in sources}
        for path in sorted(root.rglob('*')):
            if (path.relative_to(root).parts[0] in GENERATED or path.is_symlink()
                    or path.suffix.lower() not in ('.fits', '.fit', '.fts') or not path.is_file()):
                continue
            relative = str(path.relative_to(root))
            if relative.startswith('.kops-save-'):
                continue
            try:
                header = fits.getheader(path)
                if header.get('SPREDUCE') != 'DARKAVG' or header.get('QCSTATE') in ('HOLD', 'REJECTED'):
                    continue
                digest = sha256(path)
                if digest in represented:
                    continue
                night, _ = _archive_epoch(header, cfg)
            except (ValueError, OSError, KeyError, TypeError) as exc:
                ignored.append(dict(path=relative, reason=str(exc)))
                continue
            # Manually placed masters lack raw membership provenance. Keep them
            # as individually usable archive candidates.
            manual.append(dict(path=relative, sha256=digest, night=night))
            represented.add(digest)
        seen = set()
        for member in sources:
            frames = set(member['frames'])
            if frames & seen:
                raise ValueError(f'Overlapping raw inputs in archived masters: {member["path"]}')
            seen.update(frames)
            if not combine:
                continue
            path = stage/member['path']
            if not path.is_file():
                path = root/member['path']
            header = fits.getheader(path)
            temp = _temperature(header, cfg)
            if temp is None:
                temperature_unknown += 1
                continue
            seconds = Decimal(str(header[cfg.exptime_key]))
            if cfg.quality.max_dark_median is not None or cfg.quality.reference_enabled:
                try:
                    _validate_master_level(fits.getdata(path), seconds, cfg.quality)
                except (ValueError, OSError) as exc:
                    ignored.append(dict(path=member['path'], reason=str(exc)))
                    continue
            # Fixed intervals prevent mixing masters outside the tolerance.
            interval = int(np.floor(temp/cfg.temperature_tolerance)) if cfg.temperature_tolerance else temp
            key = (seconds_label(seconds), header['NAXIS2'], header['NAXIS1'],
                   detector_settings(header, cfg), interval)
            groups[key].append((path, member))
        products = [] if combine else previous.get('products', [])
        for key, members in sorted(groups.items(), key=lambda item: repr(item[0])):
            if len(members) < 2:
                continue
            hashes = [member['sha256'] for _, member in members]
            signature = fingerprint(dict(algorithm=1, members=hashes))
            relative = Path('combined')/f'dark{key[0]}s_{fingerprint(key)[:12]}.fits'
            existing = root/relative
            if not existing.is_file() or fits.getheader(existing).get('INPSHA') != signature:
                merge_group(members, stage/relative, cfg, signature)
            products.append(dict(path=str(relative), seconds=key[0], night=members[-1][1]['night'],
                                 masters=len(members), signature=signature, source_hashes=hashes))
        current = dict(schema_version=1, sources=sources, manual=manual, products=products,
                       revisions=revisions, ignored=ignored)
        if current != previous:
            (stage/INDEX).write_text(json.dumps(current, indent=2, ensure_ascii=False)+'\n')
    return dict(directory=str(root), masters=len(products) if combine else 0,
                sources=len(sources), external=len(manual), combine=combine, temperature_unknown=temperature_unknown)
