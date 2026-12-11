# TOI-4336 A b | Resolving a neighboring star on JWST's detector

**v2.0.0 · JWST GO 4711 · 11 December 2026 · P2 instrumental result**

JWST recorded two stellar spectra crossing on the detector during a transit of this temperate sub-Neptune (equilibrium temperature 309 K). The extra trace matches the predicted **second order of TOI-4336 B to 0.41 detector pixels RMS across 28 isolated centers**. Where it crosses the first order of TOI-4336 A, the host wavelength is **1.484 µm**. The SOSS visit contains **1,040 CLEAR integrations** on SUBSTRIP96.

![Measured stellar traces on the NIRISS detector and the transmission spectrum from SOSS and G395H](media/card_v2_2d_soss_deblending.png)

| What the two transits measure | Result |
| --- | --- |
| Historical “1.66 µm” template, reapplied to the sky-only 2D extraction | **−347 ± 14 ppm**. Its largest weight falls on the contaminated **1.55 µm** channel. Applying the same weights after deblending gives −183 ± 15 ppm. |
| Preregistered 1.60–1.72 µm band, primary 18 px half-aperture | **+38 ± 38 ppm** with the foreign trace masked. Profile subtraction gives **+62 ± 19 ppm**. Adding 100 or 300 ppm to the host before extraction recovers **97.6% of the injected amplitude** in each case. |
| Two bands consistent with methane absorption | **+132 ± 32 ppm near 2.3 µm** from deblended SOSS. **+98 ± 15 ppm near 3.3 µm** from **one NIRSpec/G395H transit**. Each instrument samples a different band. |
| Joint model comparison | Stellar heterogeneity plus an H₂/He atmosphere with CH₄, H₂O, CO₂ and CO (H2) has **BIC 269.8**. Stellar heterogeneity and companion dilution alone (H1) has **BIC 366.1**. **ΔBIC (H2 − H1) = −96.3**. |

The nominal 0.6–5.1 µm comparison uses 41 measured channels centered at 0.95–5.15 µm, with gaps. The subarray provides no usable 0.6–0.9 µm host spectrum. The atmospheric model still leaves substantial residuals (χ² = 217.8 for 27 degrees of freedom). Methane is expected from thermochemistry in a cool, H₂-rich envelope. The observations provide no biosignature and the 3.3 µm feature still needs a second G395H transit. [Technical report and numerical results](v2_2d_soss_deblending/V2_2D_SOSS_DEBLENDING_REPORT.md) · [Thermochemical context](https://arxiv.org/abs/2108.04745)

Run the v2 verifier from a checkout with NumPy, SciPy and threadpoolctl installed. It fits the detector geometry and reduced light curves, checks the covariance, and evaluates the joint models offline.

```sh
python -B v2_2d_soss_deblending/verify_v2_offline.py
```

David Jimenez Alba, *TOI-4336 A b: Resolving a neighboring stellar trace in JWST transmission spectroscopy*, v2.0.0. The Zenodo DOI below identifies the **v1.0.0 archive**. [GitHub v2.0.0](https://github.com/Belzedar94/toi-4336-a-b-jwst/tree/v2.0.0) · [Zenodo v1.0.0](https://doi.org/10.5281/zenodo.25066284) · [Skydex finding](https://skydex.org/toi-4336-a-b-jwst)

## Version 1.0.0 | A single-transit feature at 3.3 µm

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25066284.svg)](https://doi.org/10.5281/zenodo.25066284) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
**Zenodo Archive (v1.0.0):** https://doi.org/10.5281/zenodo.25066284 (Concept DOI: https://doi.org/10.5281/zenodo.25066283)
**JWST GO 4711 · Mission BIO-3 · P2 candidate · v1.0.0**

During one G395H transit of this temperate sub-Neptune (2.14 Earth radii, equilibrium temperature 309 K), NRS1 measured a **+98 ± 15 ppm** excess depth between 3.2 and 3.5 µm relative to nearby continuum (6.72 local σ). A localized CH₄ template gives **+157 ± 23 ppm** (6.85 local σ). The second estimator uses the same transit. A repeat G395H transit is needed to establish repeatability.

| Test | Result |
| --- | --- |
| Simultaneous DMS, CH₃Cl and C₂H₆ templates | Methane-shaped peak +229 ± 55 ppm, 4.17 local σ |
| Broad C–H replacing DMS, with CH₃Cl and C₂H₆ | +236 ± 64 ppm, 3.66 local σ |
| Odd / even integrations, 3.3 µm | +119 / +194 ppm, two-sided p = 0.111 |
| Mock transit outside transit, 3.3 µm | −11.9 ppm, two-sided p = 0.694 |
| Paired blank trials | 0 / 65,536 triggered either band at a positive 3.5σ threshold |
| G395H-only ΔBIC, H2 / H3 | −1.82 / −6.41 against flat H0 and −8.91 / −13.50 against stellar H1 |
| CO₂ at 4.3 µm | +12 ± 18 ppm (template) and −7 ± 18 ppm (direct contrast) |

The G395H fits leave substantial residuals. The full-spectrum G395H parity test flags structure (empirical p = 0.00888). The separate slitless SOSS visit has no repeated G395H wavelength bins. Its v1 template projection was negative and vulnerable to wavelength-dependent dilution in the triple-star system. The v2 analysis above locates the contaminated channel and tests a distinct, preregistered band. The observations establish neither molecular identity nor CO₂–CH₄ disequilibrium or biological activity.

![TOI-4336 A b transit, noise, spectrum and controls](referee_bundle/ADVERSARIAL_REFEREE_TESTS.png)

### Reproduce the v1 numbers offline

From an extracted copy of this directory, run the command below with Python 3.10 or later. It uses only the standard library, reads the bundled data and exits with status 0 after every comparison passes.

~~~sh
python scripts/reproduce_all_numbers.py
~~~

The verifier checks SHA-256 receipts, refits the differential time series, applies the frozen template weights to the measured spectra, and recomputes uncertainties using their wavelength covariance. It counts blank trials, checks error inflation from white-light residuals, and evaluates all four model BICs for joint, individual-visit, leave-one-out and restricted-passband fits. The nonlinear atmospheric fits enter at their archived predictions. Re-extraction of the telescope products is a separate level of reproduction. Their MAST URIs, lengths and hashes are included for provenance.

### Observations and priority scope

Cycle 3 observation 04711/001 used NIRISS/SOSS in June 2025 and became public on 29 June 2026. Observation 04711/002 used G395H in July 2025 and became public on 31 July 2026. NRS1 and NRS2 observed the latter transit simultaneously. The 10 December 2026 literature check located no earlier public JWST transmission analysis of TOI-4336 A b. This is the first such analysis identified in that search. [GO 4711](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/4711/) · [Planet discovery](https://arxiv.org/abs/2404.12722) · [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-4336%20A%20b)

### Version 1 release contents

| File in data/ | Contents |
| --- | --- |
| transmission_spectra.csv | 41 measurements in original target-row order. Depths, parity, mock fits and errors are in ppm. H0–H3 columns are joint-fit predictions. |
| white_light.csv | Integration IDs, BJD_TDB, inclusion and out-of-transit flags, observed and fitted flux in ppm for three detector series. |
| differential_light_curves.csv.gz | Limb-darkening-corrected band minus continuum, transit response, per-integration error and baseline columns for the independent time-domain fits. |
| spectral_covariance.csv.gz | Nonzero entries of the depth, mock and odd-minus-even covariance matrices in ppm². Both triangles preserve original floating-point values. Indices start at zero in the spectral CSV. |
| blank_projections.csv.gz | One row per held-out noise trial. Paired CH₄ and CO₂ projections and the CH₄ parity and mock projections retain their signed amplitudes in ppm. |
| control_inputs.json | Row-indexed template weights, injected-signal responses and empirical control distributions. Histograms use 0.01-unit bins with full-precision samples in the measured threshold bin, so each reported tail count is exact. Per-visit injection masks store one bit per trial. |
| toi4336ab_summary.json | Complete, full-precision target record from the verified Mission BIO-3 summary. Includes parameters, fitted curves, control outcomes and small-sample nonlinear injection amplitudes. |
| archive_shortlist.csv, mast_manifest.json, SHA256SUMS | Target-only selection, archive receipts, catalog astrometry, dated literature query and file-integrity checks. |

Histogram counts are little-endian unsigned 32-bit integers. Trial masks pack the first trial in the most-significant bit. Both use zlib compression and base64 encoding inside the JSON.

The paper gives the methods and interpretation. The four-panel referee figure and Skydex thumbnail can be redrawn offline with the bundled D3 library and a local Chrome, Chromium or Edge browser. The HTML option also works with a local browser that supports SVG and Canvas. [Manuscript source](MANUSCRIPT_RNAAS_DRAFT.md) · [Paginated manuscript](MANUSCRIPT_RNAAS_DRAFT.pdf)

~~~sh
python scripts/render_figures.py
python scripts/render_figures.py --html figures.html
python scripts/render_manuscript.py
~~~

### Version 1 citation and credit

Credit the GO 4711 observers, NASA/ESA/CSA JWST and STScI/MAST for the observations. Cite David Jimenez Alba, *A single-visit 3.3 µm transmission feature in TOI-4336 A b*, v1.0.0, for the original analysis. The MIT license covers the author's release materials. The bundled plotting library carries its own license. [Version 1 citation metadata](https://github.com/Belzedar94/toi-4336-a-b-jwst/blob/v1.0.0/CITATION.cff) · [MIT license](LICENSE) · [D3 license](scripts/vendor/D3-LICENSE.txt)

The original repository state, archived package and catalog entry remain available. [GitHub v1.0.0](https://github.com/Belzedar94/toi-4336-a-b-jwst/tree/v1.0.0) · [Zenodo v1.0.0](https://doi.org/10.5281/zenodo.25066284) · [Skydex finding](https://skydex.org/toi-4336-a-b-jwst)
