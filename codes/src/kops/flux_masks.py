"""Continuum masks and screening of narrow positive spikes for flux calibration."""
import numpy as np
from scipy.ndimage import median_filter
from scipy.signal import find_peaks, peak_widths

from .extraction import pixel_weights
from .io import load_dark_subtracted


# Air Å. PypeIt optical windows and conservative extensions at KOPS resolution.
TELLURIC = [(6255, 6295), (6835, 6975), (7140, 7360), (7530, 7800),
            (8100, 8390), (8900, 9060), (9250, 9650)]
SKY = [(5564, 5591), (5880, 5912), (6287, 6320), (6348, 6378)]
UNIDENTIFIED = [(5285, 5335)]  # Repeat near x=571 in standards and science.
# Standard-specific absorption windows in the observed spectra.
STELLAR = {
    'Feige34': [(4650, 4725), (4815, 4910), (5375, 5440), (6525, 6615)],
    'HR718': [(4790, 4935), (6490, 6640), (7740, 7825)],
    'bd174708': [(4828, 4893), (5149, 5197), (6535, 6592)],
    'bd254655': [(4457, 4490), (4670, 4726), (4842, 4878), (4903, 4943),
                 (5398, 5427), (5860, 5892), (6665, 6696)],
}


def inspect_spikes(exp):
    """Screen narrow 1D excesses, then measure their concentration in the 2D aperture."""
    t = exp['table']
    good = exp['good']
    if not good.any():
        return []
    x = np.arange(len(t))
    counts = np.interp(x, x[good], t['NET_COUNTS'][good])
    baseline = median_filter(counts, size=13, mode='nearest')
    highpass = counts-baseline
    deviations = abs(highpass-median_filter(highpass, 11))
    scale = np.maximum(1.4826*median_filter(deviations, 51), 5)
    peaks, _ = find_peaks(highpass)
    widths = peak_widths(highpass, peaks)[0]
    fr = load_dark_subtracted(exp['header']['SRCFILE'])
    pix = np.where(fr.mask, np.nan, fr.data)
    exp.update(frame=pix, baseline=baseline)
    candidates = []
    for p, width in zip(peaks, widths, strict=True):
        if not good[p] or not 8 <= p < len(x)-8 or highpass[p]<6*scale[p] or width>2.6:
            continue
        y = int(round(t['TRACE_Y'][p]))
        low, high = max(y-8, 0), min(y+9, pix.shape[0])
        cut = pix[low:high]
        compare = np.r_[p-7:p-2, p+3:p+8]
        prediction = np.nanmedian(cut[:, compare], axis=1)
        radius = exp['header']['APWIDTH']/2
        weights = pixel_weights(pix.shape[0], t['TRACE_Y'][p]-radius, t['TRACE_Y'][p]+radius)[low:high]
        excess = np.where(np.isfinite(cut[:,p]-prediction), np.maximum((cut[:,p]-prediction)*weights,0),0)
        j = int(excess.argmax())
        local = cut[j,compare]
        pixel_noise = max(1.4826*np.nanmedian(abs(local-prediction[j])), 5)
        z2d = (cut[j,p]-prediction[j])/pixel_noise
        fraction = excess[j]/highpass[p]
        concentration = excess[max(0,j-1):j+2].sum()/max(excess.sum(),1)
        compact = fraction >= .5 and concentration >= .65
        candidates.append(dict(date=exp['date'], object=exp['obj'], exposure=exp['stem'], pixel=int(p),
                               row=low+j, wave=float(t['WAVE'][p]), excess=float(highpass[p]),
                               baseline=float(baseline[p]), z1d=float(highpass[p]/scale[p]),
                               width=float(width), pixel_fraction=float(fraction), concentration=float(concentration),
                               z2d=float(z2d), dark_dq=int(fr.dark_dq[low+j,p]),
                               kind='compact uncertain' if compact else 'not compact'))
    return candidates


def classify(candidates):
    for c in candidates:
        if c['kind']=='not compact':
            continue
        repeat = any((r['date'],r['pixel'],r['row']) == (c['date'],c['pixel'],c['row'])
                     and r['exposure']!=c['exposure'] and r['pixel_fraction']>=.5 for r in candidates)
        if repeat or c['dark_dq'] & 1:
            c['kind']='fixed pixel'
        elif c['z2d']>=8 and c['excess']>=80:
            c['kind']='transient candidate'


def intersects(table, ranges):
    hit=np.zeros(len(table),bool)
    for lo,hi in ranges:
        hit |= (table['WAVE_LO'] < hi)&(table['WAVE_HI'] > lo)
    return hit


def spectral_masks(table, object_name):
    stellar = next((ranges for name, ranges in STELLAR.items()
                    if name.casefold() == object_name.casefold()), ())
    return dict(telluric=intersects(table, TELLURIC),
                stellar=intersects(table, stellar), sky=intersects(table, SKY),
                unidentified=intersects(table, UNIDENTIFIED))
