# iModEx Simulation UI

Authors: **LI HANGFENG, WANG WEI**

This Python application calculates iModEx-only three-dimensional localization curves and displays vectorial PSF images with the channel sums used for lateral and axial processing. It builds on the existing iModEx simulation code and retains the original MATLAB source and calibration metadata for provenance. MATLAB is not needed to run the UI. 

## Windows quick start

1. Clone or download this repository into a writable folder.
2. Install 64-bit Python 3.11 or 3.12, including pip and Tcl/Tk. The standard python.org Windows installer includes Tcl/Tk. Enable the Python launcher or add Python to PATH.
3. Double-click `Run_iModEx.bat`.

The launcher creates a local `.venv`, installs missing packages from `requirements.txt`, and starts the UI. Internet access is needed for dependency installation on the first run. Later runs reuse that environment. Installation or startup errors remain visible in the command window. The launcher does not depend on a particular user's Python path.

If using an existing environment with the dependencies installed:

```powershell
python -m pip install -r requirements.txt
python app.py
```

The calibration tables are not stored in the repository. On first use the program builds them automatically (a few seconds) in `calibration/`; later runs reuse them. The rebuilt tables are numerically identical to those used for the manuscript.

Tkinter is a Python installation component; pip cannot install it. Conda users can install Tk through Conda if their environment lacks it. First vector-model use may take longer while Numba compiles the interpolation kernel. Calculations run on a worker thread; Cancel takes effect between scan points or fitting trials, after the current operation returns.

## 3D Localization Precision

Set detected signal photons, total background, axial minimum, maximum and step. Click **Calculate Localization Precision**. Three panels show only iModEx x, y and z uncertainty versus axial position. The default scan is -300 to +300 nm in 20 nm steps. A final endpoint is included only when the chosen step reaches it. Supported z values are limited by the supplied calibration; this version supports [-300, 300] nm.

The default **scalar** option uses the original MATLAB-derived Cartesian pupil (propagation-kernel index 1.52, NA 1.33) with per-position N normalization and N/B as nuisance parameters. **vector** is the vector Debye model also used on the PSF page, with user-set n and NA. For a freely rotating emitter the pz dipole interferes with opposite sign, which lowers fringe visibility, so vector sigma_z is larger than the scalar value (at B = 0 and n = 1.52, NA = 1.33: about 2.0-2.7 nm versus 1.43 nm). These are distinct optical models and their predictions need not coincide. The emitter is fixed at x = 17 nm, y = 23 nm; precision varies by a few percent with the emitter position relative to the excitation fringes.

The theoretical curve is the Poisson Cramer-Rao lower-bound standard deviation, computed from all 12 mean images, with finite-difference position derivatives and signal/background nuisance parameters. A bound is deterministic: drawing a Poisson sample does not change its definition. Consequently, **Add Poisson noise** does not modify the theoretical CRLB curve.

To make the noise switch affect the calculated result, enable **Also simulate and fit images (slower)**:

- Noise enabled: independent Poisson counts are generated for each trial, fitted, and displayed as Monte Carlo RMSE and sample SD alongside the bound. Trials per depth and random seed are configurable. The default 30 trials is a quick exploratory setting; use more trials for stable precision estimates.
- Noise disabled: the expected images are fitted once per depth. The displayed additional curve is deterministic absolute fitting error. It is not a stochastic localization precision, and zero fitting error does not imply infinite precision.

All fitted events are retained, including axial fringe errors. The estimator receives measured images and a fixed calibration/search interval, not the true z for branch selection. Grouped images initialize xy and a global axial search; up to three distinct axial candidates then initialize a final matched 12-channel joint MLE of xyz, signal and background. Gaussian-only shape bias is therefore not used as the final vector estimate. Finite-photon fitting and the limited candidate search are not guaranteed to attain the CRLB or resolve every fringe ambiguity. Monte Carlo computation may be slow, particularly for long scans.

The curves are based on the original forward-model code, with explicit per-position detected-photon normalization and joint nuisance treatment. The UI contains no curves for other microscopy methods.

### Low and exactly zero background

The CRLB solver equilibrates the noise-weighted derivative rows before SVD rank assessment. This fixes an earlier numerical failure that could report infinite axial uncertainty at B = 0 because the background derivative dominated the unbalanced Fisher matrix.

At small positive background, narrow peaks near destructive-interference positions can remain. A dark channel has little signal there, making even a small background significant. Use a finer axial scan step (for example 0.5 or 1 nm over a short range) to resolve these peaks. Changing the derivative step from 0.2 to 0.01 nm leaves the checked B = 0.1 curves effectively unchanged.

Exactly B = 0 with a perfectly dark channel is a nonregular boundary case: the usual score expression has a 0/0 contribution, and its value at the exact null need not equal its limit at neighboring positions. In the scalar model at z = 0 one detector port is dark over the whole ROI, which produced an isolated sigma_z of 2.02 nm while all neighbours were 1.43 nm. The scalar and vector models now report the regular zero-background limit: the Fisher matrix averaged over the eight points (+/-0.02, +/-0.02, +/-0.02) nm around the requested position. Away from nulls this equals the pointwise value to second order in the offset. B = 0 also puts the nonnegative fitted background at its parameter boundary. Use small positive, physically justified background for a regular model, and distinguish pointwise values from a specified ideal zero-background limiting convention.

## Vector PSF and Channel Sums

Set emitter z, detected signal photons, total background, random seed and the Poisson switch; then click **Generate Vector PSF**. This page always uses the vector model, independently of the precision-page model selection. It displays all 22 requested images in one plot:

1. Six raw X-state images: X1, X2 and X3, each at detector phases 0 and pi.
2. Six raw Y-state images: Y1, Y2 and Y3, each at detector phases pi/2 and 3pi/2.
3. Three X sums and three Y sums, summing complementary detector ports for each excitation state.
4. Four Z sums, summing the three excitation states at each detector phase: 0, pi, pi/2 and 3pi/2.

Poisson noise is drawn once for the 12 raw images. The grouped images are pixelwise sums of those same observations, so their counts are conserved exactly. They do not represent additional detected photons. Both grouped representations reuse the raw observations and must not be treated as independent observations in a joint likelihood.

All 12 raw images share a common color scale. The six lateral sums share another scale, and the four axial sums share another. Colorbars show counts per pixel. Expected images with noise disabled can contain fractional counts. Noise-enabled images have integer Poisson counts. The displayed images include background.

PSF exports also include `optical_diagnostics.json`, distinguishing integrated phase-scan visibility, intensity-weighted pixel visibility and the extra coherence multiplier. In the default isotropic vector model at focus, these first two contrast measures are about 0.607 and 0.675 respectively for n = 1.52, NA = 1.33 (0.512 and 0.611 for water, n = 1.33, NA = 1.27), even when the extra coherence multiplier is one. The relative Jones map is explicitly marked as assumed identity rather than instrument-calibrated.

## Photon and background conventions

- N is the total expected detected signal per molecule, summed over all 12 raw images and all 21 x 21 ROI pixels. It is normalized to the specified N at every candidate position. A noisy realization fluctuates around that expected count.
- B is the expected background per registered pixel summed over the 12 raw channels. Each raw channel pixel receives B/12. The background summed over the entire 12-image ROI is therefore 441 B, not B.
- An X or Y sum receives B/6 per pixel; a Z-phase sum receives B/4 per pixel.
- The signal budget is detected photons, not emitted photons or exposure dose. Throughput losses, detector read noise, motion, blinking and settling time are not modeled by this UI.

## Fixed optical assumptions

| Parameter | Value |
| --- | --- |
| Emitter x, y | 17 nm, 23 nm |
| Excitation wavelength | 640 nm |
| Emission wavelength | 670 nm |
| Pixel size (sample space) | 71.11 nm default (setting, 20-250 nm) |
| Numerical aperture | 1.33 (vector: setting, must be < n) |
| Vector-model refractive index | 1.52 default (setting; water 1.33 with NA <= 1.27) |
| Scalar propagation-kernel index | 1.52 |
| Camera ROI | 21 x 21 pixels |
| Object-space pixel size | 71.111111 nm |
| Excitation fringe period | 640 / (2 NA) nm (240.6 nm at NA 1.33) |
| Excitation modulation depth | 1 |
| Detection visibility | 1 |
| Excitation phases | -2pi/3, 0, 2pi/3 |
| Detector phases | 0, pi, pi/2, 3pi/2 |

The vector model describes a rapidly and freely rotating isotropic emitter, incoherently summing source-dipole intensities after coherent interference for each dipole. Both camera polarizations are summed. Pixel areas use 3 x 3 quadrature. It does not describe a single fixed dipole. The radial calibration table (built on first use) accelerates the vector Debye evaluation; `vector_psf.py` retains the full angular reference implementation.

## Export

Click **Export This Result** on either page after calculation. Choose a parent folder; a new timestamped subfolder contains PNG, SVG and PDF figures, the settings and numerical NPZ data. Precision results also include CSV files. Exported settings describe the completed result even if you subsequently change the input fields. Figures carry no author watermark, and the application window shows no author names; author attribution is in the source code and this README.

## Reproducing Fig. 2

Run `python make_fig2.py` in this folder. It writes `fig2.eps`, `fig2.png`, `fig2_data.csv` and `fig2_ratios.csv` to `figure2/`. Panels (a), (c) and (d) are computed by this package. Conditions, identical for all methods: scalar pupil (NA 1.33, propagation index 1.52, 640/670 nm), 21 x 21 pixels of 71.11 nm, emitter at x = y = 0, excitation and detection phases referenced to the focal plane, N_ph = 1000 and B = 50 photons per pixel summed over all channel images, N and B estimated together with the position. Panel (b), 3D astigmatism, is not computed by this package: it plots the values of the original Fig. 2(b), read from the original artwork and stored in `figure2/fig2b_astigmatism_original.csv`. The run takes about half a minute.

## Files

| File or folder | Purpose |
| --- | --- |
| `Run_iModEx.bat` | Windows launcher and first-run environment setup |
| `app.py` | English Tkinter UI, plots and export |
| `engine.py` | Signal/background normalization, channel sums, Fisher bound and grouped-image fitting |
| `scalar_source.py` | Original MATLAB-derived scalar complex-pupil renderer |
| `radial_vector.py` | Accelerated isotropic vector Debye evaluation |
| `vector_psf.py` | Full angular vector Debye reference renderer |
| `audit/audit_vector.py` | Independent ray-rotation integration and analytic-gradient verification |
| `audit/VECTOR_MODEL_AUDIT.md` | Findings, derivation and numerical controls |
| `calibration/` | Created on first run: scalar complex-field and vector radial interpolation tables (not in the repository) |
| `original_MATLAB/` | Original MATLAB source files and parameter record (provenance only; not used by the UI) |
| `make_fig2.py` | Regenerates manuscript Fig. 2 (EPS/PNG and CSV data) from the forward models in this package |
| `figure2/` | `fig2b_astigmatism_original.csv` holds the original Fig. 2(b) values; `make_fig2.py` writes its outputs here |
| `requirements.txt` | Python dependencies |

Keep the full folder intact. No external E: drive, MATLAB installation, manuscript PDF or network data source is required after Python dependencies are installed. The calibration tables are rebuilt automatically on first run.
