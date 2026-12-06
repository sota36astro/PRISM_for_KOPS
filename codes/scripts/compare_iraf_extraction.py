#!/usr/bin/env python3
"""Reproducible comparison of saved Python extraction products to IRAF.

Run the three extraction configs first. This script reads existing products;
it does not rerun dark processing or wavelength/flux calibration.
"""
import argparse
import json
import os
from pathlib import Path
import tempfile
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'src'))
from kops.io import sha256
from kops.products import extraction_path

import numpy as np
from astropy.io import fits


def main():
    project = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-root', type=Path, default=(project.parent/'archive/261130/before_raw_only/legacy_data'
                        if (project.parent/'archive/261130/before_raw_only/legacy_data').is_dir()
                        else project.parent/'data/261130'))
    parser.add_argument('--products', type=Path, default=project.parent/'workdir/261130')
    args = parser.parse_args()
    outputs = [args.products/'iraf_comparison.json', args.products/'iraf_comparison.png']
    if any(p.exists() for p in outputs):
        parser.error('Comparison outputs exist; choose a fresh product directory')
    os.environ.setdefault('MPLCONFIGDIR', str(Path(tempfile.gettempdir())/'kops-matplotlib'))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2,2,figsize=(13,7),constrained_layout=True)
    metrics = dict(comparison='engineering_comparison_not_scientific_ground_truth',
                   pixel_range_zero_based=[80,1000], iraf_minimum_counts=100, objects={})
    for j,name in enumerate(['J00191270','HR718']):
        new_path = extraction_path(args.products, f'{name}_d2', allow_legacy=True)
        old_path = args.data_root/f'{name}_a.fits'
        new = fits.getdata(new_path,'SPECTRUM')
        old = fits.getdata(old_path)[0,0]
        x = new['PIXEL']
        use = (x>=80)&(x<1000)&np.isfinite(new['NET_COUNTS'])&(old>100)
        ratio = new['NET_COUNTS'][use]/old[use]
        qa = json.loads((args.products/f'{name}_d2_qa.json').read_text())
        metrics['objects'][name] = dict(columns=int(use.sum()),
            median_ratio=float(np.median(ratio)),
            median_absolute_fractional_difference=float(np.median(abs(ratio-1))),
            p95_absolute_fractional_difference=float(np.percentile(abs(ratio-1),95)),
            trace_rms_pixel=qa['qa']['trace_rms_pixel'],
            background_failed=qa['qa']['flag_counts']['BACKGROUND_FAILED'],
            python_sha256=sha256(new_path),iraf_sha256=sha256(old_path))
        axes[0,j].plot(x,old,label='Existing IRAF extraction',lw=.8)
        axes[0,j].plot(x,new['NET_COUNTS'],label='Python fractional boxcar',lw=.8)
        axes[0,j].set(title=name,xlim=(80,1000),ylabel='Native integrated counts')
        axes[1,j].plot(x[use],ratio,lw=.8)
        axes[1,j].axhline(1,c='k',ls='--',lw=.7)
        axes[1,j].set(xlim=(80,1000),ylim=(.85,1.15),xlabel='Native pixel (zero-based)',ylabel='Python / IRAF')
    for ax in axes.flat:ax.grid(alpha=.25)
    for ax in axes[0]:ax.legend(fontsize=8)
    fig.savefig(outputs[1],dpi=150)
    plt.close(fig)
    outputs[0].write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
    print(json.dumps(metrics,indent=2))


if __name__=='__main__':main()
