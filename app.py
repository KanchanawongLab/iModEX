"""iModEx simulation UI. Authors: LI HANGFENG, WANG WEI."""
from pathlib import Path
from dataclasses import asdict
import json
import queue
import threading
import tkinter as tk
from tkinter import ttk, messagebox, filedialog
import numpy as np
import matplotlib
matplotlib.use('TkAgg')
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from engine import Settings, Engine, merges, precision_scan, background_scan, Cancelled, PORT

ROOT = Path(__file__).resolve().parent
__author__ = 'LI HANGFENG, WANG WEI'   # kept in the source only; not shown in the UI

class App:
    def __init__(self, root):
        self.root = root
        root.title('iModEx Simulation')
        root.geometry('1420x920')
        root.minsize(1050, 740)
        self.queue = queue.Queue()
        self.cancel = threading.Event()
        self.busy = False
        self.results = {}
        self.fields = {}
        self.buttons = []
        ttk.Label(root, text='iModEx Simulation', font=('Segoe UI', 18, 'bold')).pack(anchor='w', padx=16, pady=(10, 0))
        self.book = ttk.Notebook(root)
        self.book.pack(fill='both', expand=True, padx=10)
        self.figures = {}; self.canvases = {}
        for key, title in [('precision', '3D Localization Precision'), ('psf', 'Vector PSF and Channel Sums')]:
            page = ttk.Frame(self.book)
            self.book.add(page, text=title)
            panel = ttk.Frame(page, padding=12, width=300)
            panel.pack(side='left', fill='y')
            plot = ttk.Frame(page); plot.pack(side='left', fill='both', expand=True)
            fig = Figure(figsize=(10, 7), dpi=100)
            canvas = FigureCanvasTkAgg(fig, plot)
            canvas.get_tk_widget().pack(fill='both', expand=True)
            NavigationToolbar2Tk(canvas, plot)
            self.figures[key] = fig; self.canvases[key] = canvas
            variables = {}; self.fields[key] = variables
            if key == 'precision':
                ttk.Label(panel, text='Precision settings', font=('Segoe UI', 12, 'bold')).pack(anchor='w')
                variables['model'] = tk.StringVar(value='scalar')
                ttk.Label(panel, text='Forward model').pack(anchor='w', pady=(10, 0))
                ttk.Combobox(panel, textvariable=variables['model'], values=['scalar', 'vector'], state='readonly', width=28).pack(fill='x')
                entries = [('photons', 'Detected signal photons / molecule', 1000), ('background', 'Total background / registered pixel', 50), ('z_min', 'Minimum z (nm)', -300), ('z_max', 'Maximum z (nm)', 300), ('z_step', 'Axial step (nm)', 20), ('pixel_nm', 'Pixel size in sample space (nm)', 71.11), ('index', 'Vector only: medium index n', 1.52), ('na', 'Vector only: NA (< n)', 1.33), ('trials', 'Monte Carlo trials / depth', 30), ('seed', 'Random seed', 20261207)]
            else:
                ttk.Label(panel, text='Vector PSF settings', font=('Segoe UI', 12, 'bold')).pack(anchor='w')
                entries = [('z', 'Emitter z (nm)', 0), ('photons', 'Detected signal photons / molecule', 1000), ('background', 'Total background / registered pixel', 50), ('pixel_nm', 'Pixel size in sample space (nm)', 71.11), ('index', 'Medium index n', 1.52), ('na', 'NA (< n)', 1.33), ('seed', 'Random seed', 20261207)]
            for name, label, default in entries:
                ttk.Label(panel, text=label).pack(anchor='w', pady=(8, 0))
                variables[name] = tk.StringVar(value=str(default))
                ttk.Entry(panel, textvariable=variables[name], width=30).pack(fill='x')
            variables['poisson'] = tk.BooleanVar(value=True)
            ttk.Checkbutton(panel, text='Add Poisson noise to simulated images', variable=variables['poisson']).pack(anchor='w', pady=10)
            if key == 'precision':
                variables['simulate'] = tk.BooleanVar(value=False)
                ttk.Checkbutton(panel, text='Also simulate and fit images (slower)', variable=variables['simulate']).pack(anchor='w')
                self.button(panel, 'Calculate Localization Precision', self.precision)
                self.button(panel, 'Precision vs Background', self.background)
                tip = ('Theoretical Poisson CRLB is always shown.\nEnable simulation for RMSE / sample SD.\n\nscalar: MATLAB-derived scalar pupil\n(kernel n = 1.52, NA 1.33), N/B as nuisance.\nvector: vector Debye, isotropic emitter;\nNA must be below n.\n\nB = 0 reports the regular zero-background\nlimit at exact interference nulls.')
            else:
                self.button(panel, 'Generate Vector PSF', self.psf)
                tip = ('12 raw images, plus X1-X3, Y1-Y3 and\n4 Z-phase sums, from the SAME data.\nNoisy images are summed after sampling.\n\nFixed x = 17 nm; y = 23 nm.\nDefault n = 1.52, NA = 1.33;\nwater: n = 1.33, NA <= 1.27.\nExcitation / emission: 640 / 670 nm.\nROI: 21 x 21; pixel size is a setting\n(default 71.11 nm).\nFast freely rotating isotropic emitter.')
            self.button(panel, 'Export This Result', lambda k=key: self.export(k))
            self.button(panel, 'Optical Model Assumptions', self.model_info)
            ttk.Label(panel, text=tip, wraplength=290, foreground='#475569').pack(anchor='w', pady=12)
        bottom = ttk.Frame(root, padding=10); bottom.pack(fill='x')
        self.status = tk.StringVar(value='Ready. Background means the sum over 12 channels at each registered pixel.')
        ttk.Label(bottom, textvariable=self.status, wraplength=1150).pack(side='left', fill='x', expand=True)
        ttk.Button(bottom, text='Cancel', command=self.cancel.set).pack(side='right')
        self.progress = ttk.Progressbar(root, maximum=1); self.progress.pack(fill='x', padx=12, pady=(0, 10))
        root.after(100, self.poll)

    def button(self, panel, label, command):
        b = ttk.Button(panel, text=label, command=command); b.pack(fill='x', pady=5); self.buttons.append(b)

    def model_info(self):
        messagebox.showinfo('Optical assumptions',
            'scalar: MATLAB-derived scalar pupil, propagation-kernel index 1.52, '
            'NA 1.33, perfect scalar interference, point sampling, per-position N '
            'normalization, N and B as nuisance parameters.\n\n'
            'vector: opposed aplanatic objectives, fast isotropic rotation, both '
            'camera polarizations summed, relative Jones matrix assumed identity, '
            'opposed pz pupil signs retained. NA must be below the medium index '
            '(NA = n means a 90 degree half-angle). The pz component lowers fringe '
            'visibility, so vector sigma_z exceeds the scalar value.\n\n'
            'Emitter at x = 17 nm, y = 23 nm. Precision varies by a few percent '
            'with the emitter position relative to the excitation fringes.\n\n'
            'B = 0 with an exactly dark channel is a nonregular point; both models '
            'report the regular zero-background limit (Fisher matrix averaged over '
            '+/-0.02 nm).')

    def settings(self, key):
        v = self.fields[key]
        kwargs = {k: x.get() if k in ('model', 'poisson') else int(x.get()) if k in ('trials', 'seed') else float(x.get()) for k, x in v.items() if k != 'simulate'}
        if key == 'psf': kwargs['model'] = 'vector'
        if kwargs.get('model') == 'scalar': kwargs.update(na=1.33, index=1.52)  # scalar pupil is fixed; n/NA fields apply to vector only
        s = Settings(**kwargs)
        if not all(np.isfinite(x) for x in asdict(s).values() if isinstance(x, (int, float))):
            raise ValueError('All numeric parameters must be finite.')
        if s.seed < 0: raise ValueError('Random seed must be nonnegative.')
        if (s.z_max-s.z_min)/s.z_step > 600: raise ValueError('Use at most 601 axial samples.')
        s.validate(); return s

    def launch(self, key, work):
        if self.busy: return
        try: s = self.settings(key)
        except Exception as ex: messagebox.showerror('Invalid parameters', str(ex)); return
        self.busy = True; self.cancel.clear(); self.progress['value'] = 0
        for b in self.buttons: b.state(['disabled'])
        self.status.set('Calculating. First vector use may compile the interpolation kernel; the UI remains responsive.')
        def worker():
            from threadpoolctl import threadpool_limits
            try:
                with threadpool_limits(limits=2): result = work(s)
                self.queue.put(('done', (key, s, result)))
            except Cancelled: self.queue.put(('cancel', None))
            except Exception:
                import traceback
                self.queue.put(('error', traceback.format_exc()))
        threading.Thread(target=worker, daemon=True).start()

    def precision(self):
        simulate = self.fields['precision']['simulate'].get()
        def work(s):
            cb = lambda p, t: self.queue.put(('progress', (p, t)))
            bound = precision_scan(s, progress=cb, cancel=self.cancel)
            empirical = precision_scan(s, monte_carlo=True, progress=cb, cancel=self.cancel) if simulate else None
            return {'bound': bound, 'empirical': empirical}
        self.launch('precision', work)

    def background(self):
        def work(s):
            cb = lambda p, t: self.queue.put(('progress', (p, t)))
            return {'scan': background_scan(s, progress=cb, cancel=self.cancel)}
        self.launch('precision', work)

    def psf(self):
        def work(s):
            e = Engine(s); expected = e.mean([s.x, s.y, s.z])
            raw = e.observation([s.x, s.y, s.z], np.random.default_rng(s.seed))
            six, four = merges(raw)
            return dict(expected12=expected, raw12=raw, xy6=six, z4=four,
                        optical_diagnostics=e.optical_diagnostics([s.x,s.y,s.z]))
        self.launch('psf', work)

    def poll(self):
        try:
            while True:
                event, payload = self.queue.get_nowait()
                if event == 'progress':
                    self.progress['value'], text = payload; self.status.set(text); continue
                self.busy = False
                for b in self.buttons: b.state(['!disabled'])
                if event == 'error': messagebox.showerror('Calculation failed', payload); self.status.set('Calculation failed. See the error details.')
                elif event == 'cancel': self.status.set('Cancelled. The previous complete result is retained.')
                else:
                    key, s, r = payload; self.results[key] = (s, r)
                    (self.draw_background(s, r) if 'scan' in r else self.draw_precision(s, r)) if key == 'precision' else self.draw_psf(s, r)
                    self.progress['value'] = 1
                    self.status.set('Complete. B = 0: the regular zero-background limit is shown at exact interference nulls.' if key == 'precision' and s.background == 0 else 'Complete. Use the plot toolbar or Export This Result to save the result.')
        except queue.Empty: pass
        self.root.after(100, self.poll)

    def draw_precision(self, s, r):
        fig = self.figures['precision']; fig.clear(); axes = fig.subplots(1, 3)
        for j, ax in enumerate(axes):
            ax.plot(r['bound']['z_nm'], r['bound']['values_nm'][:, j], color='#1686d9', label='iModEx Poisson CRLB')
            empirical = r['empirical']
            if empirical is not None:
                ax.plot(empirical['z_nm'], empirical['values_nm'][:, j], 'o-', ms=3, label=empirical['metric'])
                if s.poisson: ax.plot(empirical['z_nm'], empirical['sd_nm'][:, j], '--', label='Sample SD (all events)')
            ax.set(xlabel='z (nm)', ylabel='Localization uncertainty / error (nm)', title='xyz'[j])
            ax.grid(alpha=.2); ax.legend(fontsize=8)
        fig.suptitle(f'iModEx | {s.model} model | N = {s.photons:g} | total B = {s.background:g}')
        fig.tight_layout(rect=(0, 0, 1, .94)); self.canvases['precision'].draw_idle()

    def draw_background(self, s, r):
        d = r['scan']; fig = self.figures['precision']; fig.clear(); B = d['background']
        mean = d['imodex_nm'].mean(1)
        ax = fig.subplots(1, 1)
        for j, (name, style) in enumerate([('x', '-'), ('y', '-.'), ('z', '--')]):
            ax.plot(B, mean[:, j], style, marker='o', ms=3, label='iModEx ' + name)
        ax.set(xlabel='Total background / registered pixel', ylabel='CRLB averaged over z (nm)')
        ax.grid(alpha=.2); ax.legend(fontsize=9)
        fig.suptitle(f'iModEx precision vs background | {s.model} model | N = {s.photons:g} | z = {s.z_min:g}...{s.z_max:g} nm, step {s.z_step:g}')
        fig.tight_layout(rect=(0, 0, 1, .94)); self.canvases['precision'].draw_idle()

    def draw_psf(self, s, r):
        fig = self.figures['psf']; fig.clear()
        grid = fig.add_gridspec(4, 7, width_ratios=[1, 1, 1, 1, 1, 1, .12])
        sets = [(r['raw12'][:6], [f'X{i//2+1}, det {("0", "pi")[i%2]}' for i in range(6)]),
                (r['raw12'][6:], [f'Y{i//2+1}, det {("pi/2", "3pi/2")[i%2]}' for i in range(6)]),
                (r['xy6'], ['X1 sum', 'X2 sum', 'X3 sum', 'Y1 sum', 'Y2 sum', 'Y3 sum']),
                (r['z4'], ['Z: 0', 'Z: pi', 'Z: pi/2', 'Z: 3pi/2'])]
        for row, (images, titles) in enumerate(sets):
            # Common scale for ALL 12 raw images; separate shared scales for sums.
            vmax = r['raw12'].max() if row < 2 else images.max()
            for col, (image, title) in enumerate(zip(images, titles)):
                ax = fig.add_subplot(grid[row, col]); p = ax.imshow(image, cmap='magma', origin='lower', vmin=0, vmax=max(vmax, 1e-12))
                ax.set_title(title, fontsize=8); ax.set_xticks([]); ax.set_yticks([])
            bar = fig.add_subplot(grid[row, 6]); fig.colorbar(p, cax=bar); bar.tick_params(labelsize=7)
        diagnostics=r.get('optical_diagnostics',{})
        contrast=diagnostics.get('integrated_phase_scan_visibility',float('nan'))
        fig.suptitle(f'iModEx vector PSF | z = {s.z:g} nm | N = {s.photons:g} | total B = {s.background:g}\nPoisson noise: {s.poisson} | Counts per pixel; sums reuse the same observations\nIntegrated phase-scan visibility = {contrast:.3f}; relative Jones map assumed identity', fontsize=10)
        fig.subplots_adjust(left=.02, right=.94, bottom=.04, top=.86, wspace=.22, hspace=.48)
        self.canvases['psf'].draw_idle()

    def export(self, key):
        if key not in self.results: messagebox.showinfo('No result', 'Calculate a result first.'); return
        parent = filedialog.askdirectory(title='Select an export folder')
        if not parent: return
        from datetime import datetime
        out = Path(parent) / (key + '_' + datetime.now().strftime('%Y%m%d_%H%M%S_%f')); out.mkdir()
        s, r = self.results[key]
        for ext in ('png', 'svg', 'pdf'): self.figures[key].savefig(out / ('iModEx_' + key + '.' + ext), dpi=200, bbox_inches='tight')
        (out / 'settings.json').write_text(json.dumps(asdict(s), indent=2), encoding='utf-8')
        if key == 'psf':
            np.savez_compressed(out/'images.npz', **{k:v for k,v in r.items() if k!='optical_diagnostics'})
            (out/'optical_diagnostics.json').write_text(json.dumps(r['optical_diagnostics'],indent=2),encoding='utf-8')
        else:
            if 'scan' in r:
                d = r['scan']; np.savez_compressed(out/'background_scan.npz', **d)
                np.savetxt(out/'background_scan.csv', np.column_stack([d['background'], d['imodex_nm'].mean(1)]), delimiter=',', header='background,imodex_x_nm,imodex_y_nm,imodex_z_nm', comments='')
            for name in ('bound', 'empirical'):
                if name not in r:continue
                if r[name] is not None:
                    np.savez_compressed(out/(name+'.npz'), **r[name])
                    np.savetxt(out/(name+'.csv'), np.column_stack((r[name]['z_nm'], r[name]['values_nm'])), delimiter=',', header='z_nm,x_nm,y_nm,z_uncertainty_or_error_nm', comments='')
        self.status.set('Exported to ' + str(out))

if __name__ == '__main__':
    root = tk.Tk(); App(root); root.mainloop()
