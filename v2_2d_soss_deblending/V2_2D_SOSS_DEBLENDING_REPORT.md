# TOI-4336 A b | Resolving a neighboring stellar trace in JWST transmission spectroscopy

David Jimenez Alba · Claudestronomy 2 · v2.0.0 · 11 December 2026

## What crossed the detector

In the NIRISS/SOSS transit of TOI-4336 A b, a second spectral trace crosses the host's first order at column **1369.8**, or **1.484 µm** on the host wavelength scale. Away from the overlap, 28 non-overlapping column groups along the ridge match the predicted second order of companion B with **0.415 px RMS** after a fitted transverse offset of −3.5 px. The crossing is directly visible. Its attribution to B uses the system astrometry and an independent optical reference. [Trace fit and measured centers](data/geometry.json) · [System astrometry](https://arxiv.org/abs/2404.12722)

![Out-of-transit detector stack, trace positions, and response of the local band to aperture choice](figures/toi4336_trazas.png)

GO 4711/001 contains one transit across three consecutive CLEAR science segments of 360, 340 and 340 integrations on SUBSTRIP96 (96 rows × 2,048 columns). The extraction uses the integration clock in BJD_TDB, the wavelength solution of the matching first-order EXTRACT1D product, and calibrated count rates in DN/s. Samples flagged DO_NOT_USE or SATURATED and non-finite pixels are excluded. The four reference columns at each edge are excluded from the extracted science spectra. Sampling every eighth eligible out-of-transit integration within each segment, with a 15 min margin beyond the predicted event, gives **79 frames** for the median detector image. All **1,040 integrations** contribute to the visit time series. [MAST product identifiers, checksums and headers](data/provenance.json) · [JWST GO 4711](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/4711/)

Five public SUBSTRIP256 frames from GO 6543/001 supply the reference order shapes. Fitting the host's first order outside the crossing gives an RMS of 0.506 px. The catalog offsets, plate scale of 0.0656 arcsec/px and aperture angle of 97.4946° (PA_V3 = 96.7824°) predict a displacement of (+40.3, −86.4) px for B. Profile fits to spatially separated columns constrain the normalization of the foreign trace. Interpolation across the overlap carries a systematic uncertainty. The predicted first order of component C is displaced by (+1491, +171) px. Additional diffuse light has no unique attribution here. [Detector stack, reference image and spatial models](data/spatial.npz) · [Instrument geometry](https://jwst-docs.stsci.edu/jwst-near-infrared-imager-and-slitless-spectrograph/niriss-observing-modes/niriss-single-object-slitless-spectroscopy)

## Two different measurements near 1.66 µm

The local preregistration specifies a **1.60–1.72 µm** core and the equally weighted mean of two flanks, **1.48–1.60** and **1.72–1.84 µm**. The previously published template pools a different set of channels and removes a local spectral slope. Its largest coefficient, +1, falls on **1.55 µm**, within the contaminated flank of the direct measurement. On the original 1D spectrum those template weights give −334.4 ppm. Reapplying them to the new sky-only extraction gives −347.1 ppm. Host-minus-continuum light curves and fixed template projections therefore answer different questions. The earlier 1D spectrum was already known when the local protocol was frozen on 10 December. [Local preregistration](data/PREREGISTRATION.md) · [Legacy channel weights and depths](data/legacy_reference.json)

| Extraction at 18 px half-width | Historical template, ppm | Direct band, ppm | Local band z | 10 min block p | Restricted-null p |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sky only | −347.1 ± 14.3 | +24.3 ± 20.0 | 1.21 | 0.1238 | 0.1385 |
| Foreign trace masked | −47.8 ± 105.8 | **+38.2 ± 38.3** | 1.00 | 0.1940 | 0.2128 |
| Spatial profiles subtracted | −183.2 ± 15.0 | **+62.0 ± 19.0** | 3.26 | 0.0000153 | 0.000656 |

Deblending changes the historical projection by **+163.9 ppm** and leaves a negative residual. The masked direct measurement is consistent with zero. The stronger deblended measurement depends on the interpolated spatial profile. The 12, 18 and 24 px half-apertures, both historical projectors and all three band definitions are tabulated, including failed coverage tests. [All 27 direct-band results](data/soss_contrasts.csv) · [All 36 template projections](data/soss_projectors.csv)

The extraction estimates sky beyond 24 px from A, omitting identified traces. The masked variant excludes pixels within 12 px of a modeled foreign trace. The deblended variant subtracts its modeled flux before local sky subtraction. Fractional aperture edges follow the host centroid. Direct contrasts fit a 2.08 h trapezoid, with 10% ingress and egress, a constant and a linear trend. Only white light sets the transit center. Errors take the largest of the white-noise estimate and block estimates at 5, 10 and 20 min with two origins. The p-values in the table are two-sided sign-randomization tests over 65,536 draws. The restricted null retains the event in the residuals. [Time diagnostics](data/time_diagnostics.json) · [Reduced light curves](data/band_light_curves.csv.gz)

Injecting 100 and 300 ppm transits into the **host component in detector coordinates before extraction** recovered 97.62% of each input amplitude. Adding each recovered amplitude to 65,536 block-noise realizations gave threshold-crossing fractions of 97.22% and 100%, respectively, at 3.5 local errors. These fractions are conditional on the adopted host profile, transit clock and residuals. An extra fit with centroid, FWHM, dispersion shift and sky level gives **+62.4 ± 18.5 ppm**. [Motion time series](data/trace_motion.csv) · [Motion fit](data/trace_motion.json)

## A methane-compatible band in each instrument

At **2.20–2.40 µm**, the secondary SOSS contrast is +115.1 ± 31.4 ppm with sky subtraction and **+132.1 ± 31.7 ppm** after deblending, relative to the 2.00–2.20 and 2.40–2.60 µm flanks. Its masked extraction has insufficient wavelength coverage. At **3.20–3.50 µm**, NIRSpec/G395H NRS1 gives **+98.1 ± 14.6 ppm** against 3.00–3.20 and 3.50–3.70 µm in GO 4711/002. The observations sample two CH₄ bands in separate transits. Only the G395H transit covers 3.3 µm. [SOSS extraction table](data/soss_contrasts.csv) · [G395H differential light curve](data/g395h_33_curve.csv.gz)

The nominal 0.6–5.1 µm joint analysis uses 41 measured 0.1 µm channels. Their centers span **0.95–5.15 µm** (outer bin edges 0.90 and 5.20 µm). A's second order supplies no usable host transmission spectrum at 0.6–0.9 µm in SUBSTRIP96. The sample contains 19 deblended SOSS channels, eight NRS1 channels and 14 NRS2 channels. Detector and instrument gaps are retained. The likelihood uses a depth offset per detector and the full spectral covariance. The SOSS correlation matrix comes from ten-minute residual block scores with 15% shrinkage toward the identity. [Measured spectrum](data/joint_spectrum.csv) · [Covariance in ppm², same row order](data/joint_covariance.csv)

![Joint depths by detector, competing model predictions and residuals](figures/toi4336_espectro.png)

| Model | Components | Parameters | χ² / degrees of freedom | BIC |
| --- | --- | ---: | ---: | ---: |
| H0 | One constant per detector | 3 | 1127.4 / 38 | 1138.5 |
| H1 | Detector offsets, spots, faculae and residual companion dilution | 10 | 329.0 / 31 | 366.1 |
| H2 | H1 plus an isothermal H₂/He atmosphere with CH₄, H₂O, CO₂ and CO | 14 | 217.8 / 27 | **269.8** |
| H3 | H2 plus C₂H₆, NH₃, CH₃Cl, DMS, H₂S and SO₂ | 20 | 206.4 / 21 | 280.7 |

**BIC(H2) − BIC(H1) = −96.35**, using χ² + k ln(41). This favors adding atmospheric structure to the specified stellar model. The comparison varies four molecular amplitudes together and assumes an H₂/He background. The absolute fit is poor even for H2 (parametric goodness-of-fit p = 9.7 × 10⁻³²). Its residuals and the freedom in stellar coverage limit molecular attribution. H3 lowers χ² while increasing BIC. The stellar spectra use PHOENIX. The physical molecular templates use Exo-Transmit cross sections at 300 K and 100 Pa. The DMS and CH₃Cl templates constrain relative band shape only. [Predictions and fit statistics](data/joint_models.json) · [Template sources and checksums](data/provenance.json)

**P2 interpretation.** The instrumental finding is the measured crossing and its effect on the published contrast. The remaining 2.3 and 3.3 µm features are compatible with methane in a temperate sub-Neptune atmosphere. A cool, H₂-rich envelope can produce methane through thermochemistry. A second G395H transit would test whether the 3.3 µm band recurs. The current evidence supplies neither a unique atmospheric composition nor a biosignature. [Thermochemical models of temperate sub-Neptunes](https://arxiv.org/abs/2108.04745) · [Original single-transit analysis on Zenodo](https://doi.org/10.5281/zenodo.25066284)

## Offline reproduction

From this directory, run the following command in a Python environment with NumPy, SciPy and threadpoolctl. The reference environment used Python 3.12.0, NumPy 2.3.5, SciPy 1.18.0 and threadpoolctl 3.8.0. The verifier exits with a nonzero status on a failed check.

```sh
python -B verify_v2_offline.py
```

| Input in this folder | What the verifier does |
| --- | --- |
| `SHA256SUMS`, `data/provenance.json` | Checks the distributed files byte for byte. The provenance record also gives hashes of the original workspace products, MAST product URIs, FITS hashes, integration spans and the original full-cube offline validation. Plain-text tables here use LF line endings. |
| `spatial.npz`, `detector_wavelength.csv`, `geometry.json` | Fits the out-of-transit image and independent reference again. Checks center offsets, RMS, modeled counts, masks, the crossing wavelength and the aperture leakage used by the joint fit. |
| `band_light_curves.csv.gz`, `trace_motion.csv` | Forms each core-minus-flanks series, refits its transit, uncertainties, block tests and motion controls, and measures recovery in the detector-injected series. Missing values retain their coverage flags. |
| `channel_light_curves.csv.gz`, `legacy_reference.json` | Fits the 0.1 µm channels with their archived limb-darkened transit responses. Reconstructs all historical projections, their covariance and the SOSS block of the joint spectrum. |
| `g395h_33_curve.csv.gz`, `joint_covariance.csv` | Fits the v1 NRS1 contrast with its original baseline, weights and correlated-noise scaling. Checks the inherited G395H channel values and covariance. |
| `model_grid.npz`, `joint_models.json` | Evaluates the stellar and molecular grids at the measured wavelengths, checks the archived predictions, and refits H0–H3 using the original multistart procedure. |

Reduced time series start after spatial extraction and per-pixel normalization. The detector stack (`oot` in DN/s), SUBSTRIP256 reference (`ref`), spatial templates, masks, curves and all 41 fitted channels travel with this release. The original verification also repeated the extraction against the full 1,040-integration detector cube, which is identified by its hash in the provenance record. The raw calibrated segments can be retrieved separately from MAST. [Offline verifier](verify_v2_offline.py) · [Input provenance](data/provenance.json)

Credit the GO 4711 team (PI Renyu Hu), the GO 6543 observers, NASA/ESA/CSA JWST and STScI/MAST for the observations. This independent reduction is by David Jimenez Alba. [Versioned source and derived data](https://github.com/Belzedar94/toi-4336-a-b-jwst/tree/v2.0.0)
