# TOI-4336 A b | X and Discord drafts

## X thread

**1/5 · Attach the card**

We caught a neighboring star photobombing JWST's detector. Follow the bright arc in the top panel. It crosses the host star's spectrum at 1.48 microns and spills light into the 1.55 micron channel that drove our old measurement.

**2/5**

The arc fits the predicted path of TOI-4336 B to 0.41 pixels across 28 points. With the old weights, a sky-only extraction gives −347 ppm. In the direct 1.66 micron band we get +38 ± 38 ppm by masking the trace, or +62 ± 19 ppm by modeling and subtracting it.

**3/5**

One band survived the photobomb. NIRISS gives +115 ± 31 ppm near 2.3 microns before subtracting the neighbor and +132 ± 32 ppm after. NIRSpec sees a separate feature at 3.3 microns. Two methane-compatible bands on a sub-Neptune with a 309 K equilibrium temperature.

**4/5**

Across 41 channels, adding an H₂-rich atmosphere to the stellar model improves the BIC by 96.3. The fit still leaves structure. Cool hydrogen-rich atmospheres can make methane through ordinary chemistry. And that 3.3 micron feature still has just one transit behind it.

**5/5**

Here are the detector pixels, the curves and the offline checks. The original measurements are on Zenodo. The catalog entry is on Skydex.

https://github.com/Belzedar94/toi-4336-a-b-jwst/tree/v2.0.0
https://doi.org/10.5281/zenodo.25066284
https://skydex.org/toi-4336-a-b-jwst

**Card alt text**

Top, a cropped JWST/NIRISS detector image shows the tilted second-order spectrum attributed to TOI-4336 B crossing the first order of TOI-4336 A near 1.48 microns. Below, measured transit depths show features near 2.3 and 3.3 microns in two instruments. The stellar plus atmospheric model has a BIC 96.3 lower than the stellar-only model. One G395H transit covers 3.3 microns.

## Discord

We caught a neighboring star photobombing JWST's detector during a transit of TOI-4336 A b. You can follow the arc across the host star's spectrum in the top panel. The predicted second order of companion B follows it to within 0.41 pixels RMS across 28 measured positions.

The crossing accounts for part of the negative signal we called “1.66 microns.” Its strongest weight was on the contaminated 1.55 micron channel. Keeping those weights and subtracting the neighbor moves the result from −347 to −183 ppm. The direct 1.60 to 1.72 micron band gives **+38 ± 38 ppm** with a mask or **+62 ± 19 ppm** after subtraction. We recovered 97.6% of the signal amplitude we injected into the host pixels.

After deblending, NIRISS shows **+132 ± 32 ppm near 2.3 microns**. A separate NIRSpec transit shows **+98 ± 15 ppm near 3.3 microns**. Both wavelengths fit methane absorption. An H₂-rich model with methane and three other gases improves the joint BIC by 96.3 over stellar contamination alone. It still leaves substantial residuals.

Methane is expected from thermochemistry in a cool hydrogen-rich envelope. This planet has an equilibrium temperature of 309 K. The 3.3 micron measurement comes from one G395H transit, and the data provide no biosignature.

[Detector products, curves and offline verifier](https://github.com/Belzedar94/toi-4336-a-b-jwst/tree/v2.0.0) · [Zenodo v1 archive](https://doi.org/10.5281/zenodo.25066284) · [Skydex finding](https://skydex.org/toi-4336-a-b-jwst)
