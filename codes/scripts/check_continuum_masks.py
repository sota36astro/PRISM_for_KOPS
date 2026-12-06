#!/usr/bin/env python3
"""Test continuum masks and inspect narrow positive outliers on KOPS 01/03 FITS."""
import argparse
import csv
from pathlib import Path

from astropy.io import fits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

from kops.extraction import DQ

from kops.flux_masks import (
    SKY, STELLAR, TELLURIC, UNIDENTIFIED, classify, inspect_spikes, spectral_masks,
)

SAMPLE = {'261017': ['Feige34', 'SN2026sqf'], '261130': ['HR718', 'J00191270']}
KIND = {'telluric': '#8273b5', 'stellar': '#dc9957', 'sky': '#548fc0', 'unidentified': '#a26075',
        'fixed pixel': '#cb4240', 'transient candidate': '#ad4f82',
        'compact uncertain': '#727678', 'not compact': '#9ba3a8'}


def read_sample(workdir):
    exposures = []
    for date, names in SAMPLE.items():
        for obj in names:
            for path in sorted((workdir/date/'wavelength').glob(f'{obj}*_a_w.fits')):
                primary = fits.getheader(path)
                t = fits.getdata(path, 'SPECTRUM')
                good = (np.isfinite(t['WAVE']) & np.isfinite(t['NET_COUNTS'])
                        & (t['COVERAGE'] >= .95)
                        & ((t['DQ'] & int(DQ.LOW_COVERAGE | DQ.BACKGROUND_FAILED)) == 0))
                exposures.append(dict(date=date, obj=obj, path=path, stem=Path(primary['SRCFILE']).stem,
                                      header=primary, table=t, good=good))
    return exposures


def continuum(exp, candidate):
    t=exp['table']
    good=exp['good']
    suspect=np.zeros(len(t),bool)
    for c in candidate:
        if c['kind'] in ('transient candidate','fixed pixel'):
            p=c['pixel']
            suspect[p]=True
    masks=spectral_masks(t, exp['obj'])
    external_mask=np.logical_or.reduce(list(masks.values()))
    kept=good & ~(external_mask|suspect)
    robust=kept & ((t['WAVE_DQ']&2)==0)
    bw=np.where(good,t['WAVE_HI']-t['WAVE_LO'],0.)
    count_density=t['NET_COUNTS']/(exp['header']['EXPTIME']*(t['WAVE_HI']-t['WAVE_LO']))
    keep_width=lambda v: round(float(bw[v].sum()),1)
    windows=[]
    for lo in range(4400, 9700,100):
        overlap=np.maximum(0,np.minimum(lo+100,t['WAVE_HI'])-np.maximum(lo,t['WAVE_LO']))
        windows.append((lo,int(np.nansum(overlap[kept])>=80),int(np.nansum(overlap[robust])>=80)))
    result=dict(exposure=exp['stem'], pixels=int(good.sum()), kept_pixels=int(kept.sum()),
                total_A=keep_width(good), spectral_masks_A=keep_width(good&external_mask),
                spike_only_A=keep_width(good & suspect & ~external_mask), kept_A=keep_width(kept),
                less_model_diff_A=keep_width(robust), windows=sum(w[1] for w in windows),
                less_model_diff_windows=sum(w[2] for w in windows))
    mask_rows = [dict(exposure=exp['stem'], pixel=int(t['PIXEL'][i]), wavelength_A=float(t['WAVE'][i]),
                      wave_dq=int(t['WAVE_DQ'][i]), kept=bool(kept[i]),
                      reasons='|'.join([name for name, mask in masks.items() if mask[i]]
                                       +(['spike'] if suspect[i] else [])))
                 for i in np.flatnonzero(good)]
    return suspect, kept, robust, count_density, result, mask_rows


def draw_continuum(standards, grouped, out):
    fig, axes=plt.subplots(4,1,figsize=(11,10),sharex=True,layout='constrained')
    results, mask_rows = [], []
    for exp,ax in zip(standards,axes,strict=True):
        t=exp['table']
        suspect,kept,robust,c,result,pixel_rows=continuum(exp,grouped[exp['stem']])
        mask_rows.extend(pixel_rows)
        results.append(result)
        w=t['WAVE']
        for kind,ranges in [('telluric',TELLURIC),('stellar',STELLAR[exp['obj']]),('sky',SKY),('unidentified',UNIDENTIFIED)]:
            for lo,hi in ranges:
                ax.axvspan(lo,hi,color=KIND[kind],alpha=.18,lw=0)
        ax.plot(w,np.where(exp['good'],c,np.nan),color='.62',lw=.9)
        ax.plot(w,np.where(kept,c,np.nan),color='#08857c',lw=1.1)
        ax.scatter(w[suspect],c[suspect],marker='x',color='#ac3659',s=40,zorder=4)
        ax.scatter(w[robust],np.full(robust.sum(),.04),transform=ax.get_xaxis_transform(),
                   color='#17719b',s=4,marker='|',linewidths=.45)
        ax.set_title(f"{exp['date']}  {exp['stem']}  |  {result['kept_A']/result['total_A']:.0%} of wavelength retained",loc='left',fontsize=10)
        ax.set_ylim(top=np.nanpercentile(c[exp['good']],99.7)*1.13)
        ax.set_xlim(4450,9670)
        ax.grid(axis='y',alpha=.16)
    fig.suptitle('KOPS standard stars   |   Continuum mask trial',fontsize=15)
    fig.supylabel('Net counts / s / Å')
    fig.supxlabel('Air wavelength (Å)')
    axes[0].legend(handles=[Patch(color=KIND[k],alpha=.3,label=k.title()) for k in ('telluric','stellar','sky','unidentified')]
                   +[plt.Line2D([0],[0],color='#08857c',label='Retained'),
                     plt.Line2D([0],[0],marker='|',ls='',color='#17719b',label='Retained without WAVE_DQ bit 2')],
                   fontsize=8,frameon=False,ncol=6,loc='upper center',bbox_to_anchor=(.5,1.44))
    fig.savefig(out/'continuum_masks.png',dpi=145)
    plt.close(fig)
    return results, mask_rows


def draw_spikes(exposures, grouped, out):
    fig, axes=plt.subplots(4,2,figsize=(12,9),sharex=True,layout='constrained')
    for exp,ax in zip(exposures,axes.flat,strict=True):
        c=grouped[exp['stem']]
        if c:
            for kind in KIND:
                which=[u for u in c if u['kind']==kind]
                if which:
                    ax.scatter([u['wave'] for u in which],[u['excess'] for u in which],s=21,c=KIND[kind],label=kind)
        ax.set_yscale('log')
        ax.set_ylim(20,8500)
        ax.set_title(exp['stem'],fontsize=10,loc='left')
        ax.grid(axis='y',alpha=.2)
    handles=[plt.Line2D([0],[0],marker='o',ls='',color=KIND[k],label=k.title())
             for k in ('fixed pixel','transient candidate','compact uncertain','not compact')]
    axes[0,0].legend(handles=handles,fontsize=7,loc='upper center',ncols=2)
    fig.suptitle('Narrow positive spikes in 03 spectra',fontsize=14)
    fig.supylabel('Excess over local baseline (counts / native pixel)')
    fig.supxlabel('Air wavelength (Å)')
    fig.savefig(out/'spike_screen.png',dpi=145)
    plt.close(fig)


def draw_cutouts(exposures, grouped, out):
    by_name={exp['stem']:exp for exp in exposures}
    examples=[('J00191270_d2',178),('J00191270_d3',178),('J00191270_d2',510),('J00191270_d3',510),
              ('SN2026sqf_d2',524),('HR718_d3',729)]
    fig, axes=plt.subplots(2,3,figsize=(12,6.8),layout='constrained')
    for ax,(stem,x) in zip(axes.flat,examples,strict=True):
        exp=by_name[stem]
        cand=next(c for c in grouped[stem] if c['pixel']==x)
        y=cand['row']
        data=exp['frame'][y-6:y+7]
        adj=np.r_[x-7:x-2,x+3:x+8]
        cut=data[:,x-6:x+7]-np.nanmedian(data[:,adj],axis=1)[:,None]
        lo=-max(10.,np.nanpercentile(abs(cut),75))
        hi=max(30.,np.nanmax(cut))
        im=ax.imshow(cut,origin='lower',extent=[x-6.5,x+6.5,y-6.5,y+6.5],aspect='auto',
                     cmap='magma',vmin=lo,vmax=hi)
        span=np.arange(x-6,x+7)
        ax.plot(span,exp['table']['TRACE_Y'][span],color='cyan',lw=.7,alpha=.85)
        ax.scatter(x,y,s=80,marker='s',facecolors='none',edgecolors='white',lw=1)
        ax.set_title(f"{stem}  |  {cand['wave']:.0f} Å\n{cand['kind'].title()}",fontsize=9)
        ax.ticklabel_format(useOffset=False)
        bar=fig.colorbar(im,ax=ax,fraction=.06,pad=.03)
        bar.set_label('counts',fontsize=8)
    fig.suptitle('2D checks of narrow spikes after subtracting local row baselines',fontsize=14)
    fig.supxlabel('Native dispersion pixel')
    fig.supylabel('Detector spatial row')
    fig.savefig(out/'spike_cutouts.png',dpi=145)
    plt.close(fig)


def write_csv(path,rows):
    with path.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workdir',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    exps=read_sample(args.workdir)
    grouped={exp['stem']:inspect_spikes(exp) for exp in exps}
    candidates=[c for group in grouped.values() for c in group]
    classify(candidates)
    std=[exp for exp in exps if exp['obj'] in STELLAR]
    summary, masks=draw_continuum(std,grouped,args.output)
    draw_spikes(exps,grouped,args.output)
    draw_cutouts(exps,grouped,args.output)
    write_csv(args.output/'continuum_metrics.csv',summary)
    write_csv(args.output/'spike_candidates.csv',candidates)
    write_csv(args.output/'continuum_pixel_masks.csv',masks)
    for row in summary: print(row)
    for c in candidates:
        if c['kind'] in ('fixed pixel','transient candidate'):
            print(c['exposure'],c['pixel'],c['row'],round(c['wave']),c['kind'],round(c['excess']),round(c['z2d'],1))


if __name__=='__main__':
    main()
