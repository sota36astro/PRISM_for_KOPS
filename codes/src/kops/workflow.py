"""One extraction, with stages shared by CLI batches and notebooks."""
from __future__ import annotations

from copy import deepcopy
from dataclasses import asdict, dataclass, field
from pathlib import Path
from .products import product_update

from .extraction import ExtractionConfig, TraceAttempt, TraceConfig, extract_spectrum, fit_trace
from .io import load_dark_subtracted, load_trace, write_products


@dataclass
class ExtractionSession:
    configuration: dict
    config_parent: Path = field(default_factory=Path.cwd)
    frame: object = field(default=None, init=False, repr=False)
    trace: object = field(default=None, init=False, repr=False)
    spectrum: object = field(default=None, init=False, repr=False)
    nightly: bool = field(default=False, kw_only=True)
    trace_config: TraceConfig | None = field(default=None, init=False)
    attempt: TraceAttempt = field(default_factory=TraceAttempt, init=False, repr=False)
    paths: dict = field(default_factory=dict, init=False)

    def load_input(self):
        self.frame = self.trace = self.spectrum = None
        self.paths = {}
        self.trace_config = None
        cfg = deepcopy(self.configuration)
        allowed = {'input', 'output_dir', 'role', 'trace', 'trace_from', 'extraction',
                   'dispersion_axis', 'variance_reference', 'require_darksub', 'read_only_root'}
        if set(cfg)-allowed:
            raise ValueError(f'Unknown configuration keys: {sorted(set(cfg)-allowed)}')

        def resolve(value):
            path = Path(value).expanduser()
            return (path if path.is_absolute() else self.config_parent/path).resolve()

        source, out = resolve(cfg['input']), resolve(cfg['output_dir'])
        cfg.update(input=str(source), output_dir=str(out))
        if cfg.get('read_only_root'):
            protected = resolve(cfg['read_only_root'])
            cfg['read_only_root'] = str(protected)
            if out == protected or protected in out.parents:
                raise ValueError('Output directory lies inside the read-only test-data root')
        role = cfg.get('role', 'science')
        if role == 'lamp':
            role = 'arc'
        if role not in ('science', 'standard', 'arc'):
            raise ValueError('role must be science, standard or arc')
        cfg['role'] = role
        for key in ('variance_reference', 'trace_from'):
            if cfg.get(key):
                cfg[key] = str(resolve(cfg[key]))
        trace_config = TraceConfig(**cfg.get('trace', {}))
        frame = load_dark_subtracted(source, dispersion_axis=cfg.get('dispersion_axis'),
            variance_reference=cfg.get('variance_reference'),
            require_darksub=cfg.get('require_darksub', True))
        frame.metadata['role'] = role
        self.frame = frame
        self.configuration = cfg
        self.trace_config = trace_config
        return self.frame

    def fit_trace(self):
        self.trace = self.spectrum = None
        self.paths = {}
        self.attempt = TraceAttempt()
        if self.frame is None:
            raise ValueError('Load the input before tracing')
        cfg = self.configuration
        if cfg.get('trace_from'):
            if cfg.get('trace'):
                raise ValueError('Choose trace_from or trace settings, not both')
            self.trace = load_trace(cfg['trace_from'], self.frame.data.shape,
                dispersion_axis=self.frame.metadata['dispersion_axis_fits'])
        else:
            if cfg['role'] == 'arc':
                raise ValueError('Arc extraction requires trace_from (the corresponding science/standard trace)')
            self.trace = fit_trace(self.frame, self.trace_config, attempt=self.attempt)
            cfg['trace'] = asdict(self.trace_config)
        return self.trace

    def extract_spectrum(self):
        self.spectrum = None
        self.paths = {}
        if self.trace is None:
            raise ValueError('A successful trace is required before extraction')
        cfg = self.configuration
        options = dict(cfg.get('extraction', {}))
        if cfg['role'] == 'arc' and 'background_subtract' not in options:
            raise ValueError('For an arc explicitly set extraction.background_subtract (usually false)')
        extract_cfg = ExtractionConfig(**options)
        spectrum = extract_spectrum(self.frame, self.trace, extract_cfg)
        if not spectrum.qa['usable_columns']:
            raise ValueError('No usable extracted columns; revise trace, aperture, background or masks')
        cfg['extraction'] = asdict(extract_cfg)
        self.spectrum = spectrum
        return spectrum

    def trace_failure_figure(self, error):
        from .diagnostics import trace_failure_figure
        return trace_failure_figure(self.frame, self.attempt, self.trace_config, error)

    def save_trace_failure(self, error):
        import matplotlib.pyplot as plt
        directory = Path(self.configuration['output_dir'])
        stem = Path(self.configuration['input']).stem
        relative = Path('trace_failures')/(stem+'.png')
        if self.nightly:
            relative = Path('figures')/'02_extract'/relative
        with product_update(directory) as stage:
            (stage/relative.parent).mkdir(parents=True)
            figure = self.trace_failure_figure(error)
            try:
                figure.savefig(stage/relative, dpi=150)
            finally:
                plt.close(figure)
        self.paths['trace_failure'] = directory/relative
        return directory/relative

    def save(self, *, make_plot=True):
        if self.spectrum is None:
            raise ValueError('A successful extraction is required before saving')
        self.paths = write_products(self.spectrum, self.configuration['output_dir'],
            trace_config=None if self.configuration.get('trace_from') else self.trace_config,
            configuration=self.configuration, make_plot=make_plot, frame=self.frame, nightly=self.nightly)
        return self.paths


def run_extraction(configuration, *, config_parent=Path.cwd(), make_plot=True, nightly=False):
    session = ExtractionSession(configuration, config_parent, nightly=nightly)
    session.load_input()
    try:
        session.fit_trace()
    except (OSError, ValueError, TypeError, KeyError, RuntimeError) as exc:
        if make_plot:
            try:
                path = session.save_trace_failure(str(exc))
                exc.add_note(f'確認図: {path}')
            except (OSError, ValueError, TypeError, KeyError, RuntimeError) as plot_error:
                exc.add_note(f'確認図の保存失敗: {plot_error}')
        raise
    session.extract_spectrum()
    return session.spectrum, session.save(make_plot=make_plot)
