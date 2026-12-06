"""Interactive experiment with slit-free bands on a single night's images."""
from dataclasses import dataclass
from html import escape
from io import BytesIO
import warnings

import ipywidgets as w
import numpy as np
from astropy.io import fits
from astropy.visualization import AsinhStretch, ImageNormalize
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from scipy.special import ndtr

from .dark_quality import edge_masks, region_masks
from .diagnostics import ds9_bb_colormap


@dataclass
class RegionStats:
    median: float
    mad: float
    mean: float
    std: float
    valid: int
    total: int

    def table_values(self, bounds):
        (left, right), (bottom, top) = bounds
        numbers = [f'{value:,.2f}' if np.isfinite(value) else '—'
                   for value in (self.median, self.mad, self.mean, self.std)]
        return [f'{left}–{right}', f'{bottom}–{top}', f'{right-left+1} × {top-bottom+1}',
                *numbers, f'{self.valid:,} / {self.total:,}']


def comparison_figure(regions):
    """Compare count levels, scatter and coverage on separate scales."""
    fig = Figure(figsize=(max(4.8, len(regions)*0.67), 5.3), layout='constrained')
    level, scatter, coverage = fig.subplots(3, 1, sharex=True,
        gridspec_kw={'height_ratios': [1.35, 1.2, .85]})
    x = np.arange(len(regions))
    colors = [color for label, color, stats in regions]
    stats = [value for label, color, value in regions]
    for offset, key, marker, label in [(-.13, 'median', 'o', 'Median'), (.13, 'mean', 'x', 'Mean')]:
        level.scatter(x+offset, [getattr(r, key) for r in stats], c=colors, marker=marker,
                      s=38, label=label, zorder=3)
    scatter.bar(x-.18, [r.mad for r in stats], .36, color=colors, label='MAD')
    scatter.bar(x+.18, [r.std for r in stats], .36, edgecolor=colors, facecolor='none',
                hatch='///', label='Std. dev.')
    coverage.bar(x, [100*r.valid/r.total for r in stats], .55, color=colors)
    level.set_ylabel('Level [counts]')
    scatter.set_ylabel('Spread [counts]')
    coverage.set_ylabel('Valid [%]')
    coverage.set_ylim(0, 105)
    coverage.set_xticks(x, [label for label, _, _ in regions])
    coverage.set_xlim(-.6, len(x)-.4)
    for ax in (level, scatter, coverage):
        ax.grid(axis='y', alpha=.24)
        ax.set_axisbelow(True)
        for boundary in range(2, len(x), 2):
            ax.axvline(boundary-.5, color='.82', linewidth=.8)
    for ax in (level, scatter):
        handles, labels = ax.get_legend_handles_labels()
        ax.legend(handles, labels, loc='lower left', bbox_to_anchor=(0, 1.0),
                           ncol=2, frameon=False, fontsize=9)
    return fig


def histogram_figure(samples, *, full_range=False, log_y=False):
    """Shared bins; every region is normalized by its own full valid pixel count."""
    fig = Figure(figsize=(9, 3.3), layout='constrained')
    axes = fig.subplots(1, 2, sharex=True, sharey=True)
    limits = [np.percentile(v, (0, 100) if full_range else (.5, 99.5))
              for _, _, v, _ in samples if v.size]
    if limits:
        left, right = np.min(limits), np.max(limits)
        if left == right:
            left, right = left-.5, right+.5
        if all(np.all(v == np.floor(v)) for _, _, v, _ in samples):
            # Keep whole count levels together for digitized raw frames.
            width = max(1, int(np.ceil((right-left+1)/70)))
            edges = np.arange(np.floor(left)-.5, np.ceil(right)+.5+width, width)
        else:
            edges = np.linspace(left, right, 71)
        for i, (label, color, v, stats) in enumerate(samples):
            ax = axes[i % 2]
            if not v.size:
                ax.plot([], [], color=color, label=f'{label}: no valid pixels')
                continue
            counts, _ = np.histogram(v, bins=edges)
            outside = 100*(1-counts.sum()/v.size)
            ax.stairs(100*counts/v.size, edges, color=color,
                      label=f'{label} ({outside:.2f}% outside)')
            if stats.std > 0:
                # Integrate the reference normal over exactly the same bins.
                mass = np.diff(ndtr((edges-stats.mean)/stats.std))
                ax.plot((edges[1:]+edges[:-1])/2, np.where(mass>0, 100*mass, np.nan),
                        color=color, linestyle='--', linewidth=1)
        for ax in axes:
            ax.set_xlim(edges[0], edges[-1])
            ax.legend(fontsize=8)
            if log_y:
                ax.set_yscale('log')
                # Fractions below a single observed pixel are not measurable.
                ax.set_ylim(bottom=50/max(v.size for _, _, v, _ in samples))
    else:
        for ax in axes:
            ax.text(.5,.5,'No valid pixels',ha='center',transform=ax.transAxes)
    for ax, title in zip(axes, ('Lower band', 'Upper band')):
        ax.set(title=title, xlabel='Pixel value [counts]')
        ax.grid(axis='y', alpha=.24)
    axes[0].set_ylabel('Valid pixels per bin [%]')
    return fig


class BandInspector:
    """Explore raw or fixed-master residual counts without saving products."""

    def __init__(self, run):
        self.run = run
        self.quality = run.cfg.quality
        self.exposures = {e.path.name: e for e in run.exposures}
        self.results = {r['input']: r for r in run.results}
        self.busy = False
        self.shape = None
        self.candidates = {}  # Each detector shape has its own list of bounds.
        labels = [(f'{e.path.name}  {e.object}  ({e.seconds} s)', e.path.name)
                  for e in run.exposures]
        first = next((e.path.name for e in run.exposures if e.object.casefold() in ('he+ar', 'he')), labels[0][1])
        self.file = w.Dropdown(options=labels, value=first, description='画像')
        self.mode = w.ToggleButtons(options=['raw'], description='表示')
        self.mirror = w.Checkbox(value=True, description='上下を対称に連動')
        opts = dict(continuous_update=False, layout=w.Layout(width='min(640px, 98%)'))
        self.lower = w.IntRangeSlider(description='下側の帯', **opts)
        self.upper = w.IntRangeSlider(description='上側の帯', **opts)
        self.x_lower = w.IntRangeSlider(description='下側の横幅', **opts)
        self.x_upper = w.IntRangeSlider(description='上側の横幅', **opts)
        self.link_x = w.Checkbox(value=True, description='上下で横範囲を共有')
        self.pin = w.Button(description='比較に追加')
        self.undo = w.Button(description='最後の候補を外す')
        self.pin.on_click(self._pin)
        self.undo.on_click(self._undo)
        self.column = w.IntSlider(description='確認する列', **opts)
        self.info = w.HTML()
        self.plot = w.Image(format='png', layout=w.Layout(width='min(100%, 980px)'))
        self.stats = w.HTML(layout=w.Layout(flex='1 1 410px', min_width='0', overflow='auto'))
        self.plot.layout = w.Layout(flex='1 1 510px', min_width='0', max_width='980px', object_fit='contain')
        self.stats_plot = w.Image(format='png', layout=w.Layout(max_width='none'))
        chart_area = w.Box([self.stats_plot], layout=w.Layout(display='block', overflow='auto', width='100%'))
        details = w.Accordion(children=[self.stats], selected_index=None)
        details.set_title(0, '座標・統計値を表で確認')
        panel = w.VBox([w.HTML('<b>範囲別の統計</b>　Live＝編集中、L＝下側、U＝上側'), chart_area, details],
                       layout=w.Layout(flex='1 1 445px', min_width='0'))
        comparison = w.Box([self.plot, panel], layout=w.Layout(
            display='flex', flex_flow='row wrap', align_items='flex-start', width='100%'))
        self.hist_range = w.ToggleButtons(options=[('中心部', False), ('全範囲', True)], description='横軸')
        self.hist_log = w.Checkbox(value=False, description='縦軸を対数表示')
        self.hist_plot = w.Image(format='png', layout=w.Layout(width='min(100%, 980px)'))
        self.view = w.VBox([self.file, self.mode, self.mirror, self.lower, self.upper,
                            self.link_x, self.x_lower, self.x_upper, self.column,
                            w.HBox([self.pin, self.undo]), comparison,
                            w.HTML('<b>画素カウントの分布</b>　実線＝観測、破線＝同じ平均・標準偏差の正規分布'),
                            w.HBox([self.hist_range, self.hist_log]), self.hist_plot, self.info])
        self.file.observe(self._load, names='value')
        self.mode.observe(self._load, names='value')
        for control in (self.lower, self.upper, self.column, self.mirror, self.x_lower, self.x_upper, self.link_x):
            control.observe(self._change, names='value')
        self.hist_range.observe(self._draw_histogram, names='value')
        self.hist_log.observe(self._draw_histogram, names='value')
        self._load(None)

    def _load(self, change):
        if self.busy:
            return
        self.busy = True
        try:
            e = self.exposures[self.file.value]
            row = self.results.get(str(e.path), {})
            modes = ['raw', 'raw − master'] if 'data' in row else ['raw']
            current = self.mode.value
            self.mode.options = modes
            self.mode.value = current if current in modes else 'raw'
            raw = self.mode.value == 'raw'
            a = fits.getdata(e.path) if raw else row['data']
            valid, _ = region_masks(a.shape, self.quality)
            data = np.where(valid & np.isfinite(a), a, np.nan)
            self.data = data.T if self.quality.spatial_axis else data
            n, m = self.data.shape
            if self.shape != (n, m):
                for mask, sx, sy in zip(edge_masks(a.shape, self.quality),
                                        (self.x_lower, self.x_upper), (self.lower, self.upper)):
                    spatial, dispersion = np.nonzero(mask.T if self.quality.spatial_axis else mask)
                    sx.max = m-1
                    sy.max = n-1
                    sx.value = (int(dispersion.min()), int(dispersion.max()))
                    sy.value = (int(spatial.min()), int(spatial.max()))
                a0, b0 = self.lower.value
                self.mirror.value = self.upper.value == (n-1-b0, n-1-a0)
                self.link_x.value = self.x_lower.value == self.x_upper.value
                self.column.max = m-1
                self.column.value = m//2
                self.shape = (n, m)
            finite = self.data[np.isfinite(self.data)]
            vmin, vmax = np.percentile(finite, (3, 99.5)) if finite.size else (0., 1.)
            self.norm = ImageNormalize(vmin=vmin, vmax=max(vmax, vmin+1), stretch=AsinhStretch())
        finally:
            self.busy = False
        self._change(None)

    def _bounds(self):
        return ((self.x_lower.value, self.lower.value), (self.x_upper.value, self.upper.value))

    def _pin(self, button):
        if not self.pin.disabled:
            self.candidates[self.shape].append(self._bounds())
            self._change(None)

    def _undo(self, button):
        if self.candidates[self.shape]:
            self.candidates[self.shape].pop()
            self._change(None)

    def _sample(self, bounds):
        (left, right), (bottom, top) = bounds
        pixels = self.data[bottom:top+1, left:right+1]
        values = pixels[np.isfinite(pixels)]
        if not values.size:
            return values, RegionStats(np.nan, np.nan, np.nan, np.nan, 0, pixels.size)
        median = np.median(values)
        return values, RegionStats(median, np.median(np.abs(values-median)), np.mean(values, dtype=float),
                           np.std(values, dtype=float), values.size, pixels.size)

    def _draw_histogram(self, change=None):
        if not self.hist_samples:
            self.hist_plot.value = b''
            return
        fig = histogram_figure(self.hist_samples, full_range=self.hist_range.value,
                               log_y=self.hist_log.value)
        buf = BytesIO()
        fig.savefig(buf, format='png', dpi=100)
        self.hist_plot.value = buf.getvalue()

    def _table(self, columns):
        keys = ['分散範囲', '空間範囲', '幅 × 高さ', '中央値', 'MAD', '平均', '標準偏差', '有効 / 全画素']
        header = ''.join(f'<th style="border-top:3px {style} {color}">{name}</th>'
                         for name, color, style, _ in columns)
        rows = []
        for index, key in enumerate(keys):
            values = ''.join(f'<td>{stats[index]}</td>' for _, _, _, stats in columns)
            rows.append(f'<tr><th>{key}</th>{values}</tr>')
        return ('<b>範囲別の統計（count）</b><div style="overflow-x:auto">'
                '<table style="white-space:nowrap;text-align:right"><thead><tr><th></th>'
                +header+'</tr></thead><tbody>'+''.join(rows)+'</tbody></table></div>')

    def _change(self, change):
        if self.busy:
            return
        self.busy = True
        try:
            n, m = self.shape
            self.upper.disabled = self.mirror.value
            if self.mirror.value:
                limit = n//2-1
                self.lower.value = tuple(min(y, limit) for y in self.lower.value)
                a, b = self.lower.value
                self.upper.value = (n-1-b, n-1-a)
            self.x_upper.disabled = self.link_x.value
            if self.link_x.value:
                self.x_upper.value = self.x_lower.value
            saved = self.candidates.setdefault(self.shape, [])
            self.undo.disabled = not saved
            bounds = self._bounds()
            lo, hi = self.lower.value, self.upper.value
            self.pin.disabled = bounds in saved or lo[1] >= hi[0]
            if lo[1] >= hi[0]:
                self.plot.value = b''
                self.stats.value = ''
                self.stats_plot.value = b''
                self.hist_samples = []
                self._draw_histogram()
                self.info.value = '下側の終了行を上側の開始行より小さくしてください。'
                return
            fig = Figure(figsize=(10, 5.6), layout='constrained')
            ax, prof = fig.subplots(1, 2, sharey=True, gridspec_kw={'width_ratios': [1.5, 1]})
            ax.imshow(self.data, origin='lower', aspect='equal', cmap=ds9_bb_colormap(), norm=self.norm)
            x = self.column.value
            ax.axvline(x, color='white', alpha=.7, linestyle=':', linewidth=1)
            axes = ('y', 'x') if self.quality.spatial_axis else ('x', 'y')
            ax.set(xlabel=f'Dispersion {axes[0]} [pixel]', ylabel=f'Spatial {axes[1]} [pixel]')
            prof.plot(self.data[:, x], np.arange(n), color='.65', lw=.7, label=f'Column {x}')
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                for i, (left, right) in enumerate(dict.fromkeys((self.x_lower.value, self.x_upper.value))):
                    profile = np.nanmedian(self.data[:, left:right+1], axis=1)
                    prof.plot(profile, np.arange(n), color=('black', 'darkorange')[i], lw=1,
                              label=f'Median {left}:{right}')
            prof.set_xscale('symlog', linthresh=10)
            prof.set_xlabel('Native counts (symlog)')
            prof.legend(loc='upper right', fontsize=8)
            palette = ['#d04b80', '#008e65', '#8273dc', '#ba781c']
            columns = []
            regions = []
            self.hist_samples = []
            groups = [('編集中', bounds)] + [(f'候補{i}', pair) for i, pair in enumerate(saved, 1)]
            for i, (label, pair) in enumerate(groups):
                for side, (horizontal, vertical) in enumerate(pair):
                    left, right = horizontal
                    a, b = vertical
                    color = palette[(i-1) % len(palette)] if i else ('deepskyblue', 'darkorange')[side]
                    ax.add_patch(Rectangle((left-.5, a-.5), right-left+1, b-a+1, fill=False,
                                           color=color, lw=1.5, ls='--' if i else '-'))
                    if i:
                        ax.text(left, b, str(i), color=color, fontsize=8, va='top')
                    else:
                        prof.axhspan(a-.5,b+.5,color=color,alpha=.23)
                    name = label + ('・下', '・上')[side]
                    rect = (horizontal, vertical)
                    values, measured = self._sample(rect)
                    columns.append((name, color, 'dashed' if i else 'solid', measured.table_values(rect)))
                    group = str(i) if i else 'Live'
                    label_id = group + ('-L', '-U')[side]
                    regions.append((label_id, color, measured))
                    self.hist_samples.append((label_id, color, values, measured))
            self._draw_histogram()
            chart = comparison_figure(regions)
            chart_png = BytesIO()
            chart.savefig(chart_png, format='png', dpi=100)
            self.stats_plot.layout.width = f'{round(chart.get_figwidth()*100)}px'
            self.stats_plot.value = chart_png.getvalue()
            self.stats.value = self._table(columns)
            fig.suptitle(f'{self.file.value}   {self.mode.value}')
            buf = BytesIO()
            fig.savefig(buf,format='png',dpi=95)
            self.plot.value = buf.getvalue()
            rects = [list(horizontal + vertical) for horizontal, vertical in bounds]
            params = ("preprocessing:\n  quality:\n    stat_mode: edges\n    section: ''\n"
                      f"    sample_regions:\n      - {rects[0]}\n      - {rects[1]}")
            self.info.value = '編集中の00用設定候補（quality 内で編集）<pre>'+escape(params)+'</pre>'
        finally:
            self.busy = False
