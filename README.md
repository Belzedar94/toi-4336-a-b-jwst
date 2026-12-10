# TOI-4336 A b | A single-transit feature at 3.3 µm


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

The G395H fits leave substantial residuals. The full-spectrum G395H parity test flags structure (empirical p = 0.00888). The separate slitless SOSS visit has no repeated G395H wavelength bins, shows a negative 1.66 µm contrast and is vulnerable to wavelength-dependent dilution in the triple-star system. The observations establish neither molecular identity nor CO₂–CH₄ disequilibrium or biological activity.

![TOI-4336 A b transit, noise, spectrum and controls](referee_bundle/ADVERSARIAL_REFEREE_TESTS.png)

## Reproduce the numbers offline

From an extracted copy of this directory, run the command below with Python 3.10 or later. It uses only the standard library, reads the bundled data and exits with status 0 after every comparison passes.

~~~sh
python scripts/reproduce_all_numbers.py
~~~

The verifier checks SHA-256 receipts, refits the differential time series, applies the frozen template weights to the measured spectra, and recomputes uncertainties using their wavelength covariance. It counts blank trials, checks error inflation from white-light residuals, and evaluates all four model BICs for joint, individual-visit, leave-one-out and restricted-passband fits. The nonlinear atmospheric fits enter at their archived predictions. Re-extraction of the telescope products is a separate level of reproduction. Their MAST URIs, lengths and hashes are included for provenance.

## Observations and priority scope

Cycle 3 observation 04711/001 used NIRISS/SOSS in June 2025 and became public on 29 June 2026. Observation 04711/002 used G395H in July 2025 and became public on 31 July 2026. NRS1 and NRS2 observed the latter transit simultaneously. The 10 December 2026 literature check located no earlier public JWST transmission analysis of TOI-4336 A b. This is the first such analysis identified in that search. [GO 4711](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/4711/) · [Planet discovery](https://arxiv.org/abs/2404.12722) · [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-4336%20A%20b)

## Release contents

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

## Citation and credit

Credit the GO 4711 observers, NASA/ESA/CSA JWST and STScI/MAST for the observations. Cite David Jimenez Alba, *A single-visit 3.3 µm transmission feature in TOI-4336 A b*, v1.0.0, for this analysis. The MIT license covers the author's release materials. The bundled plotting library carries its own license. [Citation metadata](CITATION.cff) · [MIT license](LICENSE) · [D3 license](scripts/vendor/D3-LICENSE.txt)

The intended GitHub release is Belzedar94/toi-4336-a-b-jwst at tag v1.0.0. For the Skydex submission, the finding goes in findings/ and the accompanying thumbnail in findings/assets/toi-4336-a-b-jwst/. The local staging pair is distributed alongside the Zenodo ZIP.
