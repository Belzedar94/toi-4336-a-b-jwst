---
id: toi-4336-a-b-jwst
name: TOI-4336 A b | A neighboring stellar trace crosses the JWST spectrum
short_description: "A measured NIRISS trace crossing changes the 1.66 micron result. Two instruments show bands compatible with methane."
claim: "In the out-of-transit detector stack the extra trace matches order 2 of TOI-4336 B to 0.41 px RMS at 28 isolated centers. Across 1,040 integrations the 1.60–1.72 µm band gives +38 ± 38 ppm masked and +62 ± 19 ppm deblended."
claim_type: candidate
kind: exoplanet-transmission-spectroscopy
author: Belzedar94
discoverer: "David Jimenez Alba (@Belzedar94)"
discovered_date: "2026-12-10"
surveys: [JWST]
known_host: true
moving: false
viewer: figure
images:
  figure: findings/assets/toi-4336-a-b-jwst/toi-4336-a-b-jwst-thumb.png
  figure_caption: "Original G395H transit depths and same-detector contrasts. The v2 detector image and joint spectrum are linked in Evidence."
coords:
  ra_deg: 206.1061555322265
  dec_deg: -40.33764476944829
  frame: ICRS
  position_epoch: J2000.0
identifiers:
  - TOI-4336 A b
  - TOI-4336 A
  - TIC 166184428
  - Gaia DR4 6113245033656232448
summary_rows:
  - label: Companion trace
    value: "0.41 px RMS"
    dim: "28 isolated centers. A1/B2 crossing near 1.484 µm."
  - label: Preregistered 1.60–1.72 µm band
    value: "+38 ± 38 ppm masked"
    dim: "+62 ± 19 ppm deblended. Injection amplitude recovery 97.6%."
  - label: Methane-compatible bands
    value: "2.3 and 3.3 µm"
    dim: "SOSS +132 ± 32 ppm. One G395H transit +98 ± 15 ppm."
  - label: Relative model fit
    value: "ΔBIC = −96.3"
    dim: "H2 (stellar plus atmosphere) minus H1 (stellar only). Absolute fit remains poor."
reproduce:
  command: python -B v2_2d_soss_deblending/verify_v2_offline.py
  repo: https://github.com/Belzedar94/toi-4336-a-b-jwst/tree/v2.0.0
  data_inputs: "Public GO 4711/001 SOSS and GO 4711/002 G395H, plus an order reference from GO 6543/001. The release includes the stack, curves, covariance and archive receipts."
credit:
  observed_by: "JWST GO 4711 team, GO 6543 observers, NASA/ESA/CSA"
  measured_by: "David Jimenez Alba"
  found_by: "David Jimenez Alba (@Belzedar94)"
data:
  survey: JWST
  release: "GO 4711, public 2026-06-29 and 2026-07-31"
  usage_rules: "Credit the observing programs and the derived-data release."
known_check:
  date: "2026-12-10"
  sources:
    - https://exoplanetarchive.ipac.caltech.edu/overview/TOI-4336%20A%20b
    - https://arxiv.org/abs/2404.12722
    - https://arxiv.org/abs/2601.22115
    - https://www.stsci.edu/jwst-program-info/download/jwst/pdf/4711/
  result: "Known planet and program. The dated v1 literature search found no earlier public JWST transmission analysis of this planet."
reported_to: "Skydex v1 entry"
---

## Evidence

On 11 December 2026, the v2 analysis traced a crossing in the out-of-transit NIRISS/SOSS detector image. Its astrometric position and curvature match the second order of TOI-4336 B, with a transverse correction of −3.5 px. The 28 measured positions lie outside the overlap. The original G395H measurement at 3.3 µm comes from a second transit with a different instrument. [Detector image and joint spectrum](https://raw.githubusercontent.com/Belzedar94/toi-4336-a-b-jwst/v2.0.0/media/card_v2_2d_soss_deblending.png)

## Measured

The highest-weight channel of the historical “1.66 µm” template is centered at 1.55 µm. Applying those same weights to the sky-only and deblended 18 px extractions gives −347 ± 14 and −183 ± 15 ppm, respectively. The preregistered 1.60–1.72 µm core gives +38 ± 38 ppm with a trace mask and +62 ± 19 ppm after profile subtraction. Host injections recover 97.6% of the input amplitude. The deblended 2.3 µm contrast is +132 ± 32 ppm. The single-transit G395H contrast at 3.3 µm is +98 ± 15 ppm. [Tables, methods and checks](https://github.com/Belzedar94/toi-4336-a-b-jwst/blob/v2.0.0/v2_2d_soss_deblending/V2_2D_SOSS_DEBLENDING_REPORT.md)

## Inferred

A 41-channel fit favors the stellar plus H₂/He molecular model H2 (BIC 269.8) over stellar contamination alone, H1 (366.1). H2 still has χ² = 217.8 for 27 degrees of freedom. Methane is compatible with the features at 2.3 and 3.3 µm and is expected from thermochemistry in a cool H₂-rich atmosphere. The P2 result concerns the observed trace and its effect on the spectrum. These data provide no biosignature. [Thermochemical context](https://arxiv.org/abs/2108.04745)

## Open questions

How much profile uncertainty remains inside the SOSS crossing? Will an independent G395H transit reproduce the 3.3 µm contrast and constrain nearby absorbers? The original 4.3 µm CO₂ measurements were consistent with zero. [Zenodo v1 archive](https://doi.org/10.5281/zenodo.25066284) · [GitHub v2 release](https://github.com/Belzedar94/toi-4336-a-b-jwst/tree/v2.0.0)
