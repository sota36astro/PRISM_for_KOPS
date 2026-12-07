"""Port of spectra_dark_quality.py with configurable references and slit-free statistics.

Source: iriki/kSIRIUS/data/code/spectra_dark_quality.py (2026-12-03).
Pixel clipping, noise estimation and BPM meanings follow the existing code.
"""
from dataclasses import dataclass
import warnings

import numpy as np
from astropy.io import fits


@dataclass
class QualityConfig:
    section: str = ''
    stat_mode: str = 'edges'
    spatial_axis: int = 0
    edge_rows: int = 64
    edge_trim: int = 8
    dispersion_trim: int = 8
    reference_enabled: bool = False
    reference_slope: float = 0.55
    reference_intercept: float = 200.0
    reference_tolerance: float = 0.3
    reference_min_exptime: float = 10.0
    sample_regions: list | None = None  # Lower, upper: [disp_first, disp_last, spatial_first, spatial_last]
    input_mask: str = ''
    max_dark_median: float | None = None
    image_sigma: float = 5.0
    image_floor: float = 10.0
    min_image_frames: int = 3
    pixel_sigma: float = 5.0
    clip_iterations: int = 3
    noise_floor: float = 1.0
    min_clip_frames: int = 3
    min_frames: int = 3
    min_pixel_samples: int = 3
    hot_sigma: float = 8.0
    hot_floor: float = 50.0
    hot_fraction: float = 0.8
    min_hot_frames: int = 3
    min_valid_fraction: float = 0.5

    def validate(self):
        if self.stat_mode not in ('edges', 'full') or self.spatial_axis not in (0, 1):
            raise ValueError('stat_mode must be edges/full; spatial_axis must be 0 or 1')
        if self.edge_rows < 1 or self.edge_trim < 0 or self.dispersion_trim < 0:
            raise ValueError('Invalid slit-free edge region dimensions')
        if self.max_dark_median is not None and (not np.isfinite(self.max_dark_median) or self.max_dark_median <= 0):
            raise ValueError('max_dark_median must be positive and finite, or null')
        if not (0 < self.reference_tolerance < 1) or self.reference_min_exptime < 0:
            raise ValueError('Invalid empirical reference range')
        if not all(np.isfinite(x) for x in (self.reference_slope, self.reference_intercept,
                                             self.reference_min_exptime, self.reference_tolerance)):
            raise ValueError('Reference model parameters must be finite')
        for name in ('image_sigma', 'image_floor', 'pixel_sigma', 'noise_floor',
                     'hot_sigma', 'hot_floor'):
            if not np.isfinite(getattr(self, name)) or getattr(self, name) <= 0:
                raise ValueError(f'{name}は正の有限値が必要です')
        for name in ('min_image_frames', 'clip_iterations', 'min_clip_frames',
                     'min_frames', 'min_pixel_samples', 'min_hot_frames'):
            if getattr(self, name) < 1:
                raise ValueError(f'{name}は1以上が必要です')
        if self.min_image_frames < 3 or self.min_clip_frames < 3 or self.min_hot_frames < 3:
            raise ValueError('画像判定・クリッピング・恒常高値判定の最低枚数は3以上にしてください')
        for name in ('hot_fraction', 'min_valid_fraction'):
            if not np.isfinite(getattr(self, name)) or not 0 < getattr(self, name) <= 1:
                raise ValueError(f'{name}は0より大きく1以下が必要です')


def median(values, axis=None):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return np.nanmedian(values, axis=axis)


def robust_sigma(values, axis=None):
    center = median(values, axis=axis)
    if axis is not None:
        center = np.expand_dims(center, axis)
    return 1.4826 * median(np.abs(values - center), axis=axis)


def region_masks(shape, cfg):
    valid = np.ones(shape, dtype=bool)
    if cfg.input_mask:
        mask = fits.getdata(cfg.input_mask)
        if mask.shape != shape:
            raise ValueError('入力不良画素マスクと画像のサイズが一致しません')
        valid &= np.isfinite(mask) & (mask == 0)
    region = valid.copy()
    if cfg.stat_mode == 'edges' and not cfg.section:
        lower, upper = edge_masks(shape, cfg)
        region = (lower | upper) & valid
    if cfg.section:
        import re
        match = re.fullmatch(r'\[?(\d+):(\d+),(\d+):(\d+)\]?', cfg.section)
        if not match:
            raise ValueError('--stat-sectionは x1:x2,y1:y2 (1始まり・両端含む)で指定してください')
        x1, x2, y1, y2 = map(int, match.groups())
        if not (1 <= x1 <= x2 <= shape[1] and 1 <= y1 <= y2 <= shape[0]):
            raise ValueError('--stat-sectionが画像の範囲外です')
        region[:] = False
        region[y1-1:y2, x1-1:x2] = True
        region &= valid
    if not region.any():
        raise ValueError('判定領域に有効画素がありません')
    return valid, region


def edge_masks(shape, cfg):
    """Two strips in spatial coordinates, excluding the detector's extreme rim."""
    oriented = shape if cfg.spatial_axis == 0 else shape[::-1]
    ny, nx = oriented
    if cfg.sample_regions is not None:
        rects = cfg.sample_regions
        if (not isinstance(rects, (list, tuple)) or len(rects) != 2 or
                any(not isinstance(r, (list, tuple)) or len(r) != 4 or
                    any(type(i) is not int for i in r) for r in rects)):
            raise ValueError('sample_regions requires two integer rectangles [x0, x1, y0, y1]')
        if cfg.stat_mode != 'edges' or cfg.section:
            raise ValueError('sample_regions requires edges mode with no section override')
        if rects[0][3] >= rects[1][2]:
            raise ValueError('Lower and upper sample_regions must be ordered and spatially disjoint')
    else:
        rows = min(cfg.edge_rows, (ny-2*cfg.edge_trim)//2)
        rects = [(cfg.dispersion_trim, nx-1-cfg.dispersion_trim, start, start+rows-1)
                 for start in (cfg.edge_trim, ny-cfg.edge_trim-rows)]
    masks = []
    for x0, x1, y0, y1 in rects:
        if not (0 <= x0 <= x1 < nx and 0 <= y0 <= y1 < ny):
            raise ValueError(f'Slit-free rectangle outside image: {(x0, x1, y0, y1)}, shape {oriented}')
        mask = np.zeros(oriented, dtype=bool)
        mask[y0:y1+1, x0:x1+1] = True
        masks.append(mask if cfg.spatial_axis == 0 else mask.T)
    return tuple(masks)


def assess_images(darks, cfg):
    """Apply optional absolute limits before comparing a pool by median/MAD."""
    pools = {}
    records = {}
    for items in darks.values():
        for item in items:
            data = np.asarray(fits.getdata(item.path), dtype=np.float64)
            _, region = region_masks(data.shape, cfg)
            finite = region & np.isfinite(data)
            fraction = finite.sum() / region.sum()
            value = float(median(data[finite])) if finite.any() else float('nan')
            theoretical = cfg.reference_slope * float(item.seconds) + cfg.reference_intercept
            lower, upper = (1-cfg.reference_tolerance)*theoretical, (1+cfg.reference_tolerance)*theoretical
            record = dict(filename=str(item.path), median=value, valid_fraction=fraction,
                          representative=float('nan'), robust_sigma=float('nan'),
                          tolerance=float('nan'), accepted=bool(fraction >= cfg.min_valid_fraction),
                          reason='pending' if fraction >= cfg.min_valid_fraction else 'too_few_finite_pixels')
            record.update(theoretical_dark=theoretical, theoretical_lower=lower,
                          theoretical_upper=upper)
            if record['accepted']:
                if cfg.max_dark_median is not None and value > cfg.max_dark_median:
                    record.update(accepted=False, reason='dark_median_above_limit')
                elif cfg.reference_enabled and float(item.seconds) > cfg.reference_min_exptime and not lower <= value <= upper:
                    record.update(accepted=False, reason='reference_level_outlier')
            records[item.path] = record
            pools.setdefault((item.seconds, item.settings, item.shape), []).append(item)
    for items in pools.values():
        usable = [item for item in items if records[item.path]['accepted']]
        levels = np.array([records[item.path]['median'] for item in usable])
        if not len(levels):
            continue
        center, sigma = float(median(levels)), float(robust_sigma(levels))
        tolerance = max(cfg.image_sigma * sigma, cfg.image_floor)
        for item in items:
            record = records[item.path]
            record.update(representative=center, robust_sigma=sigma, tolerance=tolerance)
            if not record['accepted']:
                continue
            if len(usable) < cfg.min_image_frames:
                record['reason'] = 'accepted_image_test_unchecked_too_few_frames'
            elif abs(record['median'] - center) > tolerance:
                record.update(accepted=False, reason='image_median_outlier')
            else:
                record['reason'] = 'accepted'
    return records


def pixel_quality(items, records, cfg):
    """Return original samples plus an acceptance mask; never shift backgrounds."""
    kept = [item for item in items if records[item.path]['accepted']]
    valid, region = region_masks(items[0].shape, cfg)
    shape = items[0].shape
    dq = np.zeros(shape, dtype=np.uint16)
    dq[~valid] |= 4
    if not kept:
        dq |= 2 | 8
        return kept, np.empty((0,) + shape), np.empty((0,) + shape, dtype=bool), np.zeros(shape, dtype=np.int32), dq, cfg.noise_floor
    stack = np.stack([np.asarray(fits.getdata(item.path), dtype=np.float64) for item in kept])
    finite = np.isfinite(stack) & valid[None, :, :]
    masked = np.where(finite, stack, np.nan)
    center = median(masked, axis=0)
    region_center = float(median(center[region]))
    spatial_sigma = float(robust_sigma(center[region]))
    ordinary = region & np.isfinite(center) & (np.abs(center - region_center) <= max(5 * spatial_sigma, cfg.hot_floor))
    # 通常画素の画像間差分は固定パターンを相殺。sqrt(2)で1枚分へ戻す。
    estimates = []
    if len(kept) >= 2:
        for i in range(len(kept)-1):
            pair = ordinary & finite[i] & finite[i+1]
            if pair.any():
                estimates.append(float(robust_sigma(stack[i+1][pair] - stack[i][pair])) / np.sqrt(2))
    else:
        # 1枚では時間差分を推定できないため、通常画素の隣接差分で代用。
        pair = ordinary[:, 1:] & ordinary[:, :-1]
        if pair.any():
            estimates.append(float(robust_sigma((stack[0, :, 1:] - stack[0, :, :-1])[pair])) / np.sqrt(2))
    estimates = [value for value in estimates if np.isfinite(value)]
    noise = max(cfg.noise_floor, float(median(estimates)) if estimates else cfg.noise_floor)
    # 恒常高値は時間中央値からの外れではない。各フレーム背景に対する高値の持続で判定。
    if len(kept) >= cfg.min_hot_frames:
        levels = np.array([median(frame[region & np.isfinite(frame)]) for frame in stack])
        scales = np.array([robust_sigma(frame[region & np.isfinite(frame)]) for frame in stack])
        threshold = np.maximum(cfg.hot_floor, cfg.hot_sigma * np.maximum(scales, noise))
        high = finite & (stack > levels[:, None, None] + threshold[:, None, None])
        denominator = finite.sum(axis=0)
        persistent = (denominator >= cfg.min_hot_frames) & (high.sum(axis=0) >= cfg.hot_fraction * denominator)
        dq[persistent] |= 1
    else:
        dq[valid] |= 16  # 恒常高値の判定未実施。無効画素という意味ではない。
    accept = finite.copy()
    if len(kept) >= cfg.min_clip_frames:
        for _ in range(cfg.clip_iterations):
            masked = np.where(accept, stack, np.nan)
            center = median(masked, axis=0)
            sigma = np.maximum(robust_sigma(masked, axis=0), noise)
            reject = accept & (np.abs(stack - center) > cfg.pixel_sigma * sigma)
            # 有限サンプルが少ない画素はクリップを行わず、採用枚数で無効判定する。
            reject &= (accept.sum(axis=0) >= cfg.min_clip_frames)[None, :, :]
            if not reject.any():
                break
            accept &= ~reject
    count = accept.sum(axis=0).astype(np.int32)
    dq[count < cfg.min_pixel_samples] |= 2
    if len(kept) < cfg.min_frames:
        dq |= 8
    return kept, stack, accept, count, dq, noise
