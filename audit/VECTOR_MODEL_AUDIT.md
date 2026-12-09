# iModEx vector-field audit

Authors: **LI HANGFENG, WANG WEI**  
Date: 2026-12-07


> **Update 2026-12-08.** The production vector model now uses n = 1.52, NA = 1.33 by default; n and NA are settings, NA must be below n, and the excitation fringe period follows the NA (640 / (2 NA) nm). `audit_vector.py` was rerun with this default and all assertions pass: production pixels agree with the independent ray-rotation reference to 6e-12 (normalized), gradients to 1.5e-6 and CRLBs to 2e-6. Current results are in `vector_audit_results.json`. The text below was written for the earlier n = NA = 1.33 configuration; its derivations and sign conventions are unchanged, but its numerical values refer to that configuration, and the archived Fig. 2 overlay it mentions has been removed from the UI. The four JSON check files from that configuration are kept in `earlier_n1.33_NA1.33/` as a record.

## Findings

The confirmed NA and sample refractive index are both 1.33. The opposed-objective longitudinal source-dipole sign is correct for the coordinate/relay convention implemented here. An independent ray-radiation calculation reproduces the reduced axial information. There is also a genuine implementation error: the old radial table conjugated the complex interference term, reversing the two quadrature phase labels. That error has been corrected. It does not account for the large axial/lateral precision ratio because swapping the two complementary quadrature channels preserves their combined Fisher information in this balanced acquisition.

The available iModEx schematic and the supplied NA/index do not uniquely determine mirror Fresnel coefficients, pupil parity and relative Jones transport through the real relay. The package therefore explicitly states its ideal registered, identity-relative-Jones assumption. It is not described as a calibrated replica of the physical interferometer. The published TPSI design establishes two complementary outputs and asynchronous phase stepping, but it does not supply a complete complex vector pupil calibration for this iModEx implementation.

The archived Fig. 2 source is scalar and retains a propagation-kernel index of 1.52 despite the sample parameter n0 = 1.33. Replacing it with homogeneous n = 1.33 vector propagation changes the optical model. Matching the historical curve and validating that vector propagation are separate calculations. The UI now offers an explicitly labeled archived Fig. 2 scalar overlay, without changing the vector calculation to force agreement.

## Common coordinates and objective fields

All source dipoles are expressed in one laboratory basis, p = (px, py, pz). Both detector polarization components are expressed in one registered camera basis. Let u = cos(theta), s = sin(theta), c = cos(phi), and t = sin(phi). The implemented upper-objective pupil is

```text
Q_upper = [[u*c*c + t*t, (u-1)*c*t, -s*c],
           [(u-1)*c*t, u*t*t + c*c, -s*t]]

Q_lower = Q_upper @ diag(1, 1, -1)
```

The two pupils are derived independently in `audit_vector.py`: for each ray, start with transverse dipole radiation `(I - n*n.T) p`, rotate the ray onto its objective axis using a proper Rodrigues rotation, and project onto camera x/y components. This does not reuse the production pupil formulas. The numerical maximum pupil disagreement is 3.4e-16; the opposed-pupil sign identity agrees to machine precision.

This sign acts on a SOURCE dipole component, not on one detector polarization. Removing it is not equivalent to adding an unspecified half-wave plate. A complete alternative relay would have to transform pupil coordinates and camera polarizations consistently.

The Debye fields in the selected convention are

```text
E_upper(p) = integral sqrt(u) Q_upper p
                    exp(i*k*[transverse_image_phase + u*z]) du dphi
E_lower(p) = integral sqrt(u) Q_lower p
                    exp(i*k*[transverse_image_phase - u*z]) du dphi
```

The sqrt(u) weight is the image-formation angular measure for this aplanatic model. The independent reference uses the same stated measure. The audit does not establish that this pupil amplitude includes all transmission and interface effects of the real microscope.

For isotropic, rapidly rotating emission, the phase-port image is

```text
P_psi = (1/3) sum_over_source_dipoles sum_over_camera_polarizations
              |E_lower + exp(i*psi)*E_upper|^2
```

The two arms interfere coherently for the SAME source dipole and detector polarization. Different source dipoles are subsequently averaged in intensity. Orthogonal detector polarizations are summed in intensity. There are no artificial interference terms between different dipoles or orthogonal detector polarizations. Absorption/emission orientation decorrelation is assumed.

Any common lossless Jones matrix applied to both arms cancels from polarization-summed intensities; the independent audit checks this invariance. A relative Jones matrix between the arms does not cancel. In the absence of a measured relative matrix it remains identity in this package. A deliberately inserted relative half-wave matrix is retained only as an audit control, not as a proposed physical correction.

## Corrected interference term and phase ports

Define `I` as either arm's intensity after the isotropic sum, and `C = sum(conj(E_lower)*E_upper)/3`. Then

```text
P_0     = 2*(I + Re(C))
P_pi    = 2*(I - Re(C))
P_pi/2  = 2*(I - Im(C))
P_3pi/2 = 2*(I + Im(C))
```

With the real radial pupil functions integrated into complex amplitudes A, D and B, and upper defocus `exp(+i*k*u*z)`, the consistent reduced term is

```text
C = (A**2 + D**2 - B**2)/3
```

The former expression used the conjugates of A, D and B before squaring. That expression reverses Im(C), while leaving Re(C) unchanged. At focus, intensities look identical, but the quadrature axial gradients have the opposite sign. Away from focus, the two quadrature-port images are exchanged. This explains why earlier intensity-only checks at focus and CRLB checks failed to detect the phase-label error.

The correction keeps the minus sign of B**2. The minus sign follows from the opposed pz pupil and the azimuthal Fourier factor of the longitudinal field. It is reproduced by the independent direct ray integral.

Cache files now include a versioned field/phase-convention key and optical metadata. A stale or incompatible cache is rebuilt. Out-of-support z requests are rejected rather than silently extrapolated. Axial table interpolation now uses a local cubic interpolant instead of piecewise linear interpolation; this improves field-derived gradients and does not smooth the plotted precision curves.

The fitting path had a separate low-background model mismatch: its Gaussian/fringe xy approximation was previously returned as the final xy estimate. In noise-free vector images at B = 0.1 it left approximately 0.6–1.1 nm xy bias at the checked positions. Grouped fitting now provides initialization only, followed by joint matched 12-channel MLE of xyz/N/B from up to three distinct axial initializer candidates. Noise-free errors at z = -121.3, 0 and 37.4 nm are below 1e-7 nm after refinement. The low-count Poisson objective also now avoids evaluating log1p at a rounded value of -1 for strongly mismatched dark-channel predictions. These changes improve finite-image fitting; they do not change the optical CRLB or guarantee finite-photon global attainability. No truth-based event selection is used. The phase/fitting checks are saved in `earlier_n1.33_NA1.33/localizer_phase_check.json`.

## Why axial information is reduced

At focus, integrating the one-arm intensity over the specified 21 x 21 pixel ROI gives these source-dipole energy fractions:

| Source component | Fraction |
| --- | ---: |
| px | 0.355014 |
| py | 0.355014 |
| pz | 0.289973 |

At the focus, transverse source dipoles give the same-sign arm overlap, whereas the longitudinal source dipole gives opposite-sign overlap. Their integrated fringe contributions combine as approximately

```text
0.355013588 + 0.355013843 - 0.289972569 = 0.420054862
```

The independently integrated phase-scan visibility is 0.420055. This is the contrast of total counts while scanning the detection phase at the focal plane. The intensity-weighted mean of individual-pixel visibility magnitudes is a different quantity, approximately 0.546. The earlier explanation's value around 0.55 referred to that pixel statistic; it must not be substituted for the total-count contrast. Neither statistic alone determines the full spatial Fisher information.

The NA/n = 1 collection cone extends to the mathematical 90-degree limit, and therefore includes substantial longitudinal-dipole light and a broad distribution of axial wave vectors. The lateral excitation still has unit modulation depth. Reducing background exposes that information imbalance: lateral modulation becomes highly informative while the mixed vectorial detection pattern retains reduced axial sensitivity. The effect is not missing photons, accidental division of the axial budget by four, or the 12-to-6/4 grouping. CRLB evaluation uses all 12 raw images and independently verifies total expected signal N.

## Numerical controls

At N = 1000, z = 0, x = 17 nm, y = 23 nm, B = 0.1:

| Independent direct-integral control | sigma_x (nm) | sigma_y (nm) | sigma_z (nm) |
| --- | ---: | ---: | ---: |
| Full isotropic vector, n = NA = 1.33 | 1.62375 | 1.65390 | 4.30575 |
| Transverse source dipoles only, n = 1.33 | 1.56303 | 1.60002 | 2.70096 |
| Scalar pupil, n = 1.33, same integrator | 1.49614 | 1.52871 | 2.86514 |
| Scalar pupil, n = 1.52, same integrator | 1.50986 | 1.53820 | 2.04571 |

These controls keep the specified detected-photon budget and background. The scalar controls also use finite-pixel integration, so they isolate propagation-index and pupil changes without conflating them with point sampling. They are diagnostic models, not replacements for the confirmed n = 1.33 sample. Removing pz light changes the emitter ensemble; it is not a valid correction for freely rotating isotropic emission. Simply deleting the opposed-pz sign gives sigma_z = 2.92630 nm at B = 0.1 and is also not an accepted correction.

The propagation-index control and the dipole controls demonstrate two substantial contributions to the scalar/vector difference. They are not an additive decomposition, since Fisher information depends nonlinearly on the mean images and all gradients.

At B = 10, the independently calculated isotropic vector result is (2.44510, 2.70409, 4.95522) nm. The corrected accelerated model agrees within 0.01% at the checked points. At B = 0, its finite pointwise focal result remains approximately (1.56520, 1.57766, 4.28422) nm. Strictly zero background is a parameter-boundary case; the previously documented dark-channel/CRLB regularity caveat remains applicable. The earlier false infinity from unbalanced Fisher rank assessment has already been fixed by weighted-Jacobian equilibration and SVD.

## Independent verification and reproducibility

Run `python audit/audit_vector.py` from the package folder. It evaluates direct angular integrals using Rodrigues-rotated dipole radiation and ANALYTIC image-position gradients, independently of the production radial table and finite-difference gradients. It checks focus and z = 37.4 nm, the latter avoiding an axial calibration knot and exposing quadrature phase errors. The corrected probability-image discrepancies are below 1e-8 per normalized pixel, and relative gradient L2 discrepancies are below 1e-5 at these points. Assertions also check complementary-port conservation, all 12 channel photons, 6/4 sum conservation, a common unitary polarization transformation, and finite axial/lateral bounds at z = -300, 0 and 300 nm for B = 0, 0.1, 10 and 50. Results and ablations are in `vector_audit_results.json`.

The optional archived Fig. 2 overlay recomputes the known-N/B Fisher matrix from the archived MATLAB expected images and position derivatives. At N = 1000 and B = 50, the maximum relative discrepancy from its saved 61-point CRLB is 1.5e-15. It retains the original 10 nm z grid, x = y = 0, scalar n1 = 1.52 kernel, point sampling and focal normalization. It is labeled as a reference-data replay. Changing N or B rescales the archived mean and derivative arrays before recomputing Fisher information; this is not a new vector simulation. As recorded in the original-source metadata, a source curve labeled B = 0 uses total B = 1e-5. The overlay states that convention explicitly.

## Relationship to the actual iModEx optical path

The complementary phase pairs and asynchronous stepping are consistent with the TPSI-based acquisition structure. The independent calculation establishes internal correctness for a specified ideal relay. A full match to the real microscope additionally needs the complex, registered two-arm vector pupils or the mirror/beam-splitter polarization coefficients and pupil-coordinate transformations. The supplied schematic and NA/index do not contain those data. No measured Jones matrix, fitted visibility or artificial beta correction has been invented to force isotropy.

The observed vector result therefore does not demonstrate a fundamental limit for every possible iModEx relay. It also cannot honestly be made identical to the archived scalar Fig. 2 by correcting the quadrature-label bug alone. The UI separates the corrected physical-assumption model from the precisely reproducible historical scalar reference.

Sources inspected: supplied `iModEx_OE.pdf`, supplied `Supplementary.docx`, `original_MATLAB/lumenpsf.m`, `original_MATLAB/czt_getphasexyz.m`, `original_MATLAB/Fig2_used_parameters.json`, and the saved MATLAB arrays. The published TPSI description and optical schematic are available at [Huang et al., Laser & Photonics Reviews, DOI 10.1002/lpor.202500410](https://onlinelibrary.wiley.com/doi/full/10.1002/lpor.202500410). A primary example of calibrated interferometric PSF modeling is [Bates et al., Nature Methods 19, 603–612 (2022)](https://www.nature.com/articles/s41592-022-01465-8).
