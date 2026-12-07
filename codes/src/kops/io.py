"""Read existing dark products and write self-contained extraction artifacts."""
from __future__ import annotations

from dataclasses import asdict
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re

import numpy as np
from astropy.io import fits

from . import __version__
from .products import extraction_path, product_update
from .extraction import DQ, Frame, Spectrum, Trace


def sha256(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def _read_reference(spec, parent):
    match = re.fullmatch(r'(.+?)(?:\[([^\[\]]+)\])?', str(spec).strip())
    if not match:
        raise ValueError(f"Unsupported FITS reference: {spec}")
    path = Path(match[1]).expanduser()
    if not path.is_absolute():
        path = parent/path
    path = path.resolve()
    ext = match[2] or 0
    if isinstance(ext, str) and ext.isdigit():
        ext = int(ext)
    with fits.open(path) as hdul:
        if hdul[ext].data is None:
            raise ValueError(f"No image in {path}[{ext}]")
        data = np.array(hdul[ext].data, copy=True)
    return data, dict(path=str(path), extension=ext, sha256=sha256(path))


def load_dark_subtracted(path, *, dispersion_axis=None, variance_reference=None,
                         require_darksub=True) -> Frame:
    """Read a primary image, resolving DQFILE/NVFILE relative to that image.

    Dark bits 2/4/8 invalidate pixels; bits 1/16/32 remain advisory. Input VAR
    or explicitly supplied variance must be in the square of the image unit.
    There is no inference of photon variance from a dark-subtracted signal.
    """
    path = Path(path).expanduser().resolve()
    with fits.open(path) as hdul:
        header = hdul[0].header.copy()
        if hdul[0].data is None or hdul[0].data.ndim != 2:
            raise ValueError("Input must have a 2D primary image")
        data = np.array(hdul[0].data, dtype=float, copy=True)
        variance = np.array(hdul['VAR'].data, dtype=float, copy=True) if 'VAR' in hdul else None
        embedded_dq = np.array(hdul['BPM'].data, copy=True) if 'BPM' in hdul else None
        embedded_nv = np.array(hdul['NVALID'].data, copy=True) if 'NVALID' in hdul else None
    if require_darksub and header.get('SPREDUCE', '').strip().upper() != 'DARKSUB':
        raise ValueError("Expected SPREDUCE=DARKSUB; dark subtraction is not performed by this program")
    axis = dispersion_axis if dispersion_axis is not None else header.get('DISPAXIS')
    if axis not in (1, 2):
        raise ValueError("Specify FITS dispersion_axis 1 or 2 (or provide DISPAXIS)")
    notes, refs = [], {}
    quality_known = True
    dark_dq, nvalid = embedded_dq, embedded_nv
    for keyword, existing in [('DQFILE', dark_dq), ('NVFILE', nvalid)]:
        if existing is not None:
            refs[keyword] = dict(path=str(path), embedded=True)
            continue
        if not header.get(keyword):
            quality_known = False
            notes.append(f'{keyword} is absent: dark quality is not fully known')
            continue
        try:
            image, info = _read_reference(header[keyword], path.parent)
        except (OSError, KeyError, IndexError, ValueError) as exc:
            quality_known = False
            notes.append(f'{keyword} could not be read: {exc}')
            continue
        if image.shape != data.shape:
            raise ValueError(f'{keyword} shape {image.shape} differs from image {data.shape}')
        refs[keyword] = info
        if keyword == 'DQFILE':
            dark_dq = image
        else:
            nvalid = image
    if dark_dq is not None:
        values = np.asarray(dark_dq)
        if not np.isfinite(values).all() or np.any(values < 0) or np.any(values != np.floor(values)):
            raise ValueError('BPM must contain nonnegative integer bit values')
        if np.any(values > np.iinfo(np.uint32).max):
            raise ValueError('BPM exceeds 32-bit storage')
        known = 1 | 2 | 4 | 8 | 16 | 32
        if np.any(np.asarray(values, dtype=np.uint32) & np.uint32(~known & 0xffffffff)):
            quality_known = False
            notes.append('BPM contains unrecognized bits; inspect its producer before adoption')
    if nvalid is not None and (not np.isfinite(nvalid).all() or np.any(nvalid < 0)
                              or np.any(nvalid != np.floor(nvalid))):
        raise ValueError('NVALID must contain finite nonnegative integer counts')
    if variance_reference:
        variance, refs['VAR'] = _read_reference(variance_reference, path.parent)
    elif variance is not None:
        refs['VAR'] = dict(path=str(path), extension='VAR', embedded=True)
    if variance is not None and variance.shape != data.shape:
        raise ValueError('Variance shape differs from the image')
    if not header.get('BUNIT'):
        notes.append('BUNIT is absent: detector counts retained without assuming electrons or ADU gain')
    original_shape = list(data.shape)
    if axis == 2:
        data = data.T
        variance = None if variance is None else variance.T
        dark_dq = None if dark_dq is None else dark_dq.T
        nvalid = None if nvalid is None else nvalid.T
    metadata = dict(source=str(path), source_sha256=sha256(path),
        dispersion_axis_fits=int(axis), original_shape=original_shape,
        object=header.get('OBJECT', path.stem), exptime=header.get('EXPTIME'),
        unit=header.get('BUNIT', 'count'), quality_references=refs,
        input_header=header.tostring(sep='\n', endcard=False, padding=False),
        dark_already_subtracted=header.get('SPREDUCE', '').strip().upper() == 'DARKSUB',
        dark_file=header.get('DARKFILE'))
    return Frame(data, variance=variance, dark_dq=dark_dq, nvalid=nvalid,
                 metadata=metadata, warnings=notes, quality_known=quality_known)


def load_trace(path, shape, *, dispersion_axis=None):
    path = Path(path).expanduser().resolve()
    value = json.loads(path.read_text())
    if dispersion_axis is not None and value.get('dispersion_axis_fits') != dispersion_axis:
        raise ValueError('Saved trace has a different FITS dispersion-axis convention')
    trace = Trace.from_dict(value['trace'], shape)
    trace.source = str(path)
    return trace


def write_products(spectrum: Spectrum, output_dir, *, trace_config=None,
                   configuration=None, make_plot=True, frame=None, nightly=False):
    """Save a native 1D FITS table plus reusable trace, provenance and diagnostic.

    Successful reruns replace the previous products. Metadata describes unknown
    variance and provisional quality; extracting alone never validates data.
    """
    output_dir = Path(output_dir).expanduser().resolve()
    protected = (configuration or {}).get('read_only_root')
    if protected:
        protected = Path(protected).expanduser().resolve()
        if output_dir == protected or protected in output_dir.parents:
            raise ValueError('Output directory lies inside the read-only test-data root')
    stem = Path(spectrum.metadata.get('source', 'spectrum')).stem
    spectra = output_dir/'02_extract' if nightly else output_dir
    records = output_dir/'records'/'02_extract' if nightly else output_dir
    figures = output_dir/'figures'/'02_extract' if nightly else output_dir
    paths = dict(spectrum=extraction_path(spectra, stem), trace=records/f'{stem}_trace.json',
                 qa=records/f'{stem}_qa.json')
    if make_plot:
        paths['diagnostic'] = figures/f'{stem}_diagnostics.png'
    unit = spectrum.metadata.get('unit', 'count')
    cols = [fits.Column(name='PIXEL', format='J', array=spectrum.pixel)]
    for name, value, tunit in [
        ('RAW_COUNTS', spectrum.raw_counts, unit), ('SKY_COUNTS', spectrum.sky_counts, unit),
        ('NET_COUNTS', spectrum.net_counts, unit), ('VAR', spectrum.variance, f'({unit})**2'),
        ('SKY_VAR', spectrum.sky_variance, f'({unit})**2'),
        ('COVERAGE', spectrum.coverage, None), ('TRACE_Y', spectrum.trace.centers, 'pixel'),
        ('BKG_LEVEL', spectrum.background_level, unit),
        ('BKG_SLOPE', spectrum.background_slope, f'{unit}/pixel')]:
        cols.append(fits.Column(name=name, format='D', unit=tunit, array=value))
    cols.append(fits.Column(name='DARK_DQ', format='K', array=spectrum.dark_dq.astype(np.int64)))
    for name, value in [('DQ', spectrum.dq), ('NBG', spectrum.n_background)]:
        cols.append(fits.Column(name=name, format='J', array=value.astype(np.int32)))
    table = fits.BinTableHDU.from_columns(cols, name='SPECTRUM')
    table.header['PIXORIG'] = (0, 'PIXEL and TRACE_Y are zero-based pixel centres')
    table.header['SIGNAL'] = 'NET_COUNTS'
    table.header['COUNTTYP'] = 'INTEGRATED'
    table.header['VARMODEL'] = spectrum.qa['variance_source']
    table.header['COVNOTE'] = 'No missing-aperture light correction'
    primary = fits.PrimaryHDU()
    primary.header['SPREDUCE'] = 'EXTRACT1D'
    primary.header['KOPSVER'] = __version__
    primary.header['DATE'] = datetime.now(timezone.utc).isoformat()
    primary.header['OBJECT'] = str(spectrum.metadata.get('object', ''))
    if spectrum.metadata.get('role'):
        role = spectrum.metadata['role']
        primary.header['KOPSROLE'] = 'lamp' if role == 'arc' else role
    primary.header['QCSTATE'] = spectrum.qa['state']
    primary.header['TRMETHOD'] = spectrum.trace.method
    primary.header['APWIDTH'] = spectrum.config.aperture_width
    primary.header['BKGSUB'] = spectrum.config.background_subtract
    primary.header['VARKNOWN'] = spectrum.qa['variance_source'] != 'unknown'
    primary.header['SRCFILE'] = str(spectrum.metadata.get('source', ''))
    primary.header['SRCSHA'] = str(spectrum.metadata.get('source_sha256', ''))
    if spectrum.metadata.get('exptime') is not None:
        primary.header['EXPTIME'] = spectrum.metadata['exptime']
    primary.header.add_history('Dark-subtracted input; native extraction, no wavelength or flux calibration.')
    definitions = fits.BinTableHDU.from_columns([
        fits.Column(name='VALUE', format='J', array=[int(flag) for flag in DQ]),
        fits.Column(name='NAME', format='32A', array=[flag.name for flag in DQ])], name='DQDEF')
    config = dict(configuration or {})
    report = dict(schema_version=1, software_version=__version__, qa=spectrum.qa,
        metadata=spectrum.metadata, extraction_config=asdict(spectrum.config),
        trace_config=asdict(trace_config) if trace_config else None,
        run_configuration=config,
        products={key: str(path) for key, path in paths.items()})
    from importlib.metadata import version
    report['package_versions'] = {name: version(name) for name in ['numpy', 'scipy', 'astropy', 'matplotlib', 'PyYAML', 'specreduce', 'specutils']}
    # Assemble the diagnostic before committing science products.
    fig = None
    if make_plot:
        from .diagnostics import extraction_figure
        fig = extraction_figure(spectrum, frame=frame)
    try:
        with product_update(output_dir) as stage:
            staged = {key: stage/path.relative_to(output_dir) for key, path in paths.items()}
            for path in staged.values():
                path.parent.mkdir(parents=True, exist_ok=True)
            fits.HDUList([primary, table, definitions]).writeto(staged['spectrum'], checksum=True)
            with staged['trace'].open('w') as stream:
                json.dump(dict(schema_version=1, trace=spectrum.trace.to_dict(),
                               source=spectrum.metadata.get('source'),
                               source_sha256=spectrum.metadata.get('source_sha256'),
                               dispersion_axis_fits=spectrum.metadata.get('dispersion_axis_fits')),
                          stream, indent=2, allow_nan=False)
            with staged['qa'].open('w') as stream:
                json.dump(report, stream, indent=2, allow_nan=False)
            if fig is not None:
                fig.savefig(staged['diagnostic'], dpi=150)
    finally:
        if fig is not None:
            import matplotlib.pyplot as plt
            plt.close(fig)
    return paths
