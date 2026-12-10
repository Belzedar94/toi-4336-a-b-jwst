# A single-visit 3.3 µm transmission feature in TOI-4336 A b

**David Jimenez Alba** · Independent Researcher, Spain  
Research Note draft · Mission BIO-3 · 10 December 2026 · v1.0.0

## Abstract

One JWST/NIRSpec G395H transit of TOI-4336 A b gives a 3.2–3.5 µm transit depth 98 ± 15 parts per million (ppm) greater than its local continuum. A localized methane-shaped template gives +157 ± 23 ppm. The two estimators use the same photons. The template retains positive amplitude when three competing absorbers enter the fit, while the 4.3 µm CO₂ band is consistent with zero. A separate NIRISS/SOSS transit samples different wavelengths and gives a negative 1.66 µm contrast. We report a P2 candidate for repeat observation. The identity of the absorber remains open.

## Target and observations

TOI-4336 A b orbits the A component of a nearby triple M-dwarf system. Its catalog radius of 2.137 Earth radii and equilibrium temperature of 309.4 K make the strength of any infrared transmission bands of interest. Equilibrium temperature is an irradiation-based estimate. A search of the indexed literature and program records on 10 December 2026 located no earlier public JWST transmission analysis of this planet. We describe this as the first such analysis we could identify. The planet and the observing program were previously reported. [Discovery and host multiplicity](https://arxiv.org/abs/2404.12722) · [Planetary mass and radius](https://arxiv.org/abs/2601.22115) · [JWST GO 4711, PI Renyu Hu](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/4711/)

| Cycle 3 visit | Transit month | MAST public date | Detector | Integrations used / total |
| --- | --- | --- | --- | --- |
| 04711/001 | June 2025 | 2026-06-29 | NIRISS/SOSS order 1 | 1,026 / 1,040 |
| 04711/002 | July 2025 | 2026-07-31 | NIRSpec/G395H NRS1 | 1,678 / 1,701 |
| 04711/002 | July 2025 | 2026-07-31 | NIRSpec/G395H NRS2 | 1,678 / 1,701 |

The two detectors in observation 002 record simultaneous integrations. The reduction of public per-integration spectra rejects flagged pixels and isolated excursions. It combines stable, median-normalized pixel light curves in 0.10 µm channels. Each detector’s white curve fixes the timing and geometry for its spectral fits. An exposure-integrated analytic transit uses wavelength-dependent quadratic limb darkening. A linear baseline can acquire a ramp or persistent step when out-of-transit data support it. Each visit and detector retains an independent wavelength-independent depth. [Transit light-curve model](https://doi.org/10.1086/683602) · [JWST spectral products](https://jwst-pipeline.readthedocs.io/en/stable/jwst/data_products/science_products.html)

<!-- page -->

## Two measurements of the same transit

The time-domain estimator removes the predicted wavelength-dependent transit shape, averages 3.2–3.5 µm on NRS1, and subtracts a linearly interpolated continuum from 2.9–3.2 and 3.5–3.7 µm. Fitting this differential time series gives +98 ± 15 ppm (6.72 local σ). The ingress-side and egress-side fits give +103 ± 19 and +93 ± 19 ppm. On NRS2, 4.2–4.5 µm gives −7 ± 18 ppm relative to 3.9–4.2 and 4.5–4.8 µm.

The second estimator fits a localized opacity template to the extracted spectrum after projecting out detector levels and stellar color terms. Its peak convention differs from a band-averaged excess. These estimators share noise and their significances cannot be combined. Molecular opacities come from Exo-Transmit. The DMS comparison uses a binned laboratory profile. [Exo-Transmit](https://doi.org/10.1088/1538-3873/aa61ef) · [Laboratory DMS spectrum](https://doi.org/10.1021/acs.jpca.6c03211)

| NIRSpec fit | Peak (ppm) | Local σ |
| --- | ---: | ---: |
| CH₄ template | +157 ± 23 | 6.85 |
| CH₄ with DMS, CH₃Cl and C₂H₆ | +229 ± 55 | 4.17 |
| CH₄ with broad C–H, CH₃Cl and C₂H₆ | +236 ± 64 | 3.66 |
| CO₂ template | +12 ± 18 | 0.66 |

The uncertainty increases when overlapping shapes enter the fit. Odd and even integrations give methane-template peaks of +119 and +194 ppm (two-sided p = 0.111). A signed mock transit in the observed baseline gives −11.9 ppm (p = 0.694). No realization triggered either pre-specified band in 65,536 held-out blanks at a positive 3.5σ threshold. The 95% Wilson upper false-positive rate is 0.0059% for this noise experiment. Eight-minute blocks preserve temporal and wavelength correlations, synchronously across detectors. A separate 2,048 draws estimate the covariance with 20% diagonal shrinkage.

| G395H only | χ² / dof | BIC | ΔBIC vs flat H0 | ΔBIC vs stellar H1 |
| --- | ---: | ---: | ---: | ---: |
| H0, free detector levels | 105.5 / 20 | 111.71 | 0.00 | −7.09 |
| H1, cool spots and hot faculae | 100.3 / 16 | 118.81 | +7.09 | 0.00 |
| H2, H1 plus seven gases | 66.6 / 8 | 109.90 | −1.82 | −8.91 |
| H3, H1 plus H₂O, CO₂ and CH₄ | 74.4 / 12 | 105.30 | −6.41 | −13.50 |

All four fits use the same 22 bins and covariance. Lower BIC favors the molecular fits relative to both references. Even H3 has χ² = 74.4 for 12 degrees of freedom. This poor absolute fit limits any interpretation of the model ranking as a molecular identification.

<!-- page -->

## Repeatability and interpretation

![White light, noise, G395H spectrum and control experiments](referee_bundle/ADVERSARIAL_REFEREE_TESTS.png)

*Figure 1.* A shows three-minute means with the fitted white transits. B uses adjacent non-overlapping means within each continuous baseline. The dashed line gives the white-noise prediction, and β in the legend is the separate maximum binned-RMS inflation used by the reduction. C shows marginal 1σ errors and the four G395H-only fits. The detector gap breaks each curve. D compares template fits and control trials. The p-values for parity and the mock transit refer to the localized band.

Across the full G395H spectrum, the odd/even shape control gives empirical p = 0.00888. A blue NRS1 excursion also warrants attention (trials-corrected p = 0.0341). Masking it leaves +104 ± 15 ppm in the direct 3.3 µm test. Blanks drawn outside transit have limited sensitivity to effects synchronized with transit. The empirical tests therefore constrain specific failure modes.

The 19 SOSS channels and 22 G395H channels have no repeated wavelength bin. With a local slope, the secondary methane bands give −334 ± 15 ppm at 1.66 µm and +6 ± 36 ppm at 2.30 µm. Allowing PHOENIX colors leaves the 1.66 µm result negative (−351 ± 16 ppm). Chromatic dilution by companions in the slitless aperture is a plausible contributor. Its magnitude remains unmeasured here. The red edge and order contamination also complicate a joint fit. [SOSS known issues](https://jwst-docs.stsci.edu/known-issues/niriss-known-issues/niriss-single-object-slitless-spectroscopy-known-issues)

A second G395H transit covering 3.3 and 4.3 µm is the decisive repeatability test. Both current CO₂ estimators are consistent with zero. This spectrum establishes neither a methane identification nor CO₂–CH₄ disequilibrium or biological activity.

## Data and reproduction

The release contains the spectra, white and differential light curves, covariance, control-trial projections, fitted predictions and MAST product hashes. Running the following command checks the measurements from the released derived products with standard Python. The underlying observations are credited to the GO 4711 team and the NASA/ESA/CSA JWST mission, archived at STScI. [MAST](https://mast.stsci.edu/) · [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-4336%20A%20b)

~~~text
python scripts/reproduce_all_numbers.py
~~~
