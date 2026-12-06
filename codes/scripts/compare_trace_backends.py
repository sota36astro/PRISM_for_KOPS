#!/usr/bin/env python3
"""Compare saved pre-migration and FitTrace extractions on identical inputs.

This measures changes in saved results, not accuracy against a true trace.
The private baseline products are intentionally not distribution requirements.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from kops.io import sha256
from kops.products import extraction_path


def main():
    project = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', type=Path, default=project/'test_outputs/dedicated_env/261130')
    parser.add_argument('--products', type=Path, default=project.parent/'workdir/261130')
    args = parser.parse_args()
    json_path, plot_path = [args.products/f'trace_backend_comparison.{ext}' for ext in ['json', 'png']]
    if json_path.exists() or plot_path.exists():
        parser.error('Comparison outputs already exist; choose a fresh products directory')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(13, 7), constrained_layout=True)
    report = dict(comparison='saved_results_sensitivity_not_ground_truth',
        pixel_range_zero_based=[80, 1000], net_selection='both finite and > 100 counts', objects={})
    for column, name in enumerate(['J00191270_d2', 'HR718_d2']):
        old_path = extraction_path(args.baseline, name, allow_legacy=True)
        new_path = extraction_path(args.products, name, allow_legacy=True)
        old, new = [fits.getdata(p, 'SPECTRUM') for p in [old_path, new_path]]
        old_qa, new_qa = [json.loads((folder/f'{name}_qa.json').read_text())
                          for folder in [args.baseline, args.products]]
        if old_qa['metadata']['source_sha256'] != new_qa['metadata']['source_sha256']:
            raise ValueError(f'{name}: baseline and new extraction have different source images')
        np.testing.assert_array_equal(old['PIXEL'], new['PIXEL'])
        x = new['PIXEL']
        inside = (x >= 80) & (x < 1000)
        use = inside & np.isfinite(old['NET_COUNTS']) & np.isfinite(new['NET_COUNTS'])
        use &= (old['NET_COUNTS'] > 100) & (new['NET_COUNTS'] > 100)
        fraction = new['NET_COUNTS'][use]/old['NET_COUNTS'][use]-1
        report['objects'][name] = dict(
            baseline_sha256=sha256(old_path), new_sha256=sha256(new_path),
            source_sha256=new_qa['metadata']['source_sha256'],
            baseline_method=fits.getheader(old_path)['TRMETHOD'],
            new_method=fits.getheader(new_path)['TRMETHOD'],
            baseline_trace_rms_pixel=old_qa['qa']['trace_rms_pixel'],
            new_trace_rms_pixel=new_qa['qa']['trace_rms_pixel'],
            max_trace_difference_in_fit_range_pixel=float(np.max(abs(new['TRACE_Y'][inside]-old['TRACE_Y'][inside]))),
            compared_columns=int(use.sum()),
            median_abs_net_difference_percent=float(100*np.median(abs(fraction))),
            p95_abs_net_difference_percent=float(100*np.percentile(abs(fraction), 95)),
            median_net_difference_percent=float(100*np.median(fraction)))
        reference = np.median(old['TRACE_Y'][inside])
        axes[0, column].plot(x, old['TRACE_Y']-reference, label='Previous custom trace')
        axes[0, column].plot(x, new['TRACE_Y']-reference, label='specreduce.FitTrace')
        axes[0, column].set(title=name, ylabel='Trace - reference (spatial pixel)')
        axes[1, column].plot(x[use], fraction*100, lw=.8)
        axes[1, column].axhline(0, c='k', ls='--', lw=.7)
        axes[1, column].set(xlabel='Native dispersion pixel (zero-based)', ylabel='Net change (%)')
    for ax in axes.flat:
        ax.set_xlim(80, 1000)
        ax.grid(alpha=.25)
    for ax in axes[0]:
        ax.legend(fontsize=8)
    fig.savefig(plot_path, dpi=150)
    plt.close(fig)
    with json_path.open('x') as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write('\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
