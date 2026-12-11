# iModEx Simulation UI

This Python application calculates iModEx-only three-dimensional localization curves and displays scalar-model PSF images with the channel sums used for lateral and axial processing. It builds on the existing iModEx simulation code and uses the original MATLAB-derived scalar pupil as its only forward model. The original MATLAB source and calibration metadata are retained for provenance. MATLAB is not needed to run the UI.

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

The calibration tables are not stored in the repository. On first use the program builds them automatically (a few seconds) in `calibration/`; later runs reuse them. A non-default pixel size builds its own table in a subfolder of `calibration/`. The rebuilt tables are numerically identical to those used for the manuscript.

Tkinter is a Python installation component; pip cannot install it. Conda users can install Tk through Conda if their environment lacks it. Calculations run on a worker thread; Cancel takes effect between scan points or fitting trials, after the current operation returns.

## Forward model

The program uses a single scalar model: the original MATLAB-derived Cartesian pupil (propagation-kernel index 1.52, NA 1.33) with perfect scalar interference, point sampling, per-position N normalization and N/B as nuisance parameters. Refractive index and NA are fixed by this pupil and are not user settings. The emitter is fixed at x = 17 nm, y = 23 nm; precision varies by a few percent with the emitter position relative to the excitation fringes.

## 3D Localization Precision

Set detected signal photons, total background, axial minimum, maximum and step, and pixel size. Click **Calculate Localization Precision**. Three panels show only iModEx x, y and z uncertainty versus axial position. The default scan is -300 to +300 nm in 20 nm steps. A final endpoint is included only when the chosen step reaches it. Supported z values are limited by the supplied calibration; this version supports [-300, 300] nm. At B = 0, z = 0 and N = 1000, sigma_z is about 1.43 nm.

The theoretical curve is the Poisson Cramer-Rao lower-bound standard deviation, computed from all 12 mean images, with finite-difference position derivatives and signal/background nuisance parameters.

**Precision vs Background** plots the CRLB averaged over the axial scan for a fixed set of background levels (0 to 100).

To make the noise switch affect the calculated result, enable **Also simulate and fit images (slower)**:

- Noise enabled: independent Poisson counts are generated for each trial, fitted, and displayed as Monte Carlo RMSE and sample SD alongside the bound. Trials per depth and random seed are configurable. The default 30 trials is a quick exploratory setting; use more trials for stable precision estimates.
- Noise disabled: the expected images are fitted once per depth. The displayed additional curve is deterministic absolute fitting error. It is not a stochastic localization precision, and zero fitting error does not imply infinite precision.

All fitted events are retained, including axial fringe errors. The estimator receives measured images and a fixed calibration/search interval, not the true z for branch selection. Grouped images initialize xy and a global axial search; up to three distinct axial candidates then initialize a final matched 12-channel joint MLE of xyz, signal and background. The Gaussian initializer is therefore not used as the final estimate. Finite-photon fitting and the limited candidate search are not guaranteed to attain the CRLB or resolve every fringe ambiguity. Monte Carlo computation may be slow, particularly for long scans.

The curves are based on the original forward-model code, with explicit per-position detected-photon normalization and joint nuisance treatment. The UI contains no curves for other microscopy methods.

## PSF and Channel Sums

Set emitter z, detected signal photons, total background, pixel size, random seed and the Poisson switch; then click **Generate PSF**. This page uses the same scalar model as the precision page. It displays all 22 requested images in one plot:

1. Six raw X-state images: X1, X2 and X3, each at detector phases 0 and pi.
2. Six raw Y-state images: Y1, Y2 and Y3, each at detector phases pi/2 and 3pi/2.
3. Three X sums and three Y sums, summing complementary detector ports for each excitation state.
4. Four Z sums, summing the three excitation states at each detector phase: 0, pi, pi/2 and 3pi/2.

Poisson noise is drawn once for the 12 raw images. The grouped images are pixelwise sums of those same observations, so their counts are conserved exactly. They do not represent additional detected photons. Both grouped representations reuse the raw observations and must not be treated as independent observations in a joint likelihood.

All 12 raw images share a common color scale. The six lateral sums share another scale, and the four axial sums share another. Colorbars show counts per pixel. Expected images with noise disabled can contain fractional counts. Noise-enabled images have integer Poisson counts. The displayed images include background.

PSF exports also include `optical_diagnostics.json`, distinguishing integrated phase-scan visibility, intensity-weighted pixel visibility and the extra coherence multiplier. With perfect scalar interference both contrast measures are 1 at focus; the integrated phase-scan visibility falls away from focus (about 0.93 at z = 100 nm and 0.74 at z = -200 nm), while the intensity-weighted pixel visibility stays 1.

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
| Numerical aperture | 1.33 |
| Scalar propagation-kernel index | 1.52 |
| Camera ROI | 21 x 21 pixels |
| Pixel sampling | Point sampling at pixel centers |
| Excitation fringe period | 640 / (2 NA) nm = 240.6 nm |
| Excitation modulation depth | 1 |
| Detection visibility | 1 |
| Excitation phases | -2pi/3, 0, 2pi/3 |
| Detector phases | 0, pi, pi/2, 3pi/2 |

## Export

Click **Export This Result** on either page after calculation. Choose a parent folder; a new timestamped subfolder contains PNG, SVG and PDF figures, the settings and numerical NPZ data. Precision results also include CSV files. Exported settings describe the completed result even if you subsequently change the input fields.

## Files

| File or folder | Purpose |
| --- | --- |
| `Run_iModEx.bat` | Windows launcher and first-run environment setup |
| `app.py` | English Tkinter UI, plots and export |
| `engine.py` | Signal/background normalization, channel sums, Fisher bound and grouped-image fitting |
| `scalar_source.py` | Original MATLAB-derived scalar complex-pupil renderer and calibration builder |
| `calibration/` | Created on first run: scalar complex-field interpolation tables (not in the repository) |
| `original_MATLAB/` | Original MATLAB source files and parameter record (provenance only; not used by the UI) |
| `make_fig2.py` | Regenerates manuscript Fig. 2 (EPS/PNG and CSV data) from the scalar forward model in this package |
| `figure2/` | `fig2b_astigmatism_original.csv` holds the original Fig. 2(b) values; `make_fig2.py` writes its outputs here |
| `requirements.txt` | Python dependencies |
| `LICENSE` | MIT License |

## License

Copyright (c) 2026 KanchanawongLab. Released under the MIT License; see `LICENSE` for details.
