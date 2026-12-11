"""Reproduce the H0–H3 fits from the released spectrum and channel-integrated grids."""

import csv
import json

import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares
from scipy.stats import chi2


def verify_models(data, covariance, leakage):
    """Check the archived solutions and independently repeat the three original starts.

    The caller supplies the reconstructed covariance in ppm² and foreign/target flux
    ratio per channel. Fixed-parameter checks use 0.01 ppm for the spectrum and
    0.002 for chi-square and BIC. Refits must reach the published BIC (one decimal)
    or improve on it. The returned signed BIC differences record any improvements.
    """
    with (data / "joint_spectrum.csv").open(newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    archive = json.loads((data / "joint_models.json").read_text(encoding="utf-8"))
    planet = json.loads((data / "legacy_reference.json").read_text(encoding="utf-8"))[
        "planet"
    ]
    wave = np.array([float(row["wave"]) for row in rows])
    depth = np.array([float(row["ppm"]) for row in rows])
    errors = np.array([float(row["se_ppm"]) for row in rows])
    detectors = np.array([row["detector"] for row in rows])
    names, group = np.unique(detectors, return_inverse=True)
    visit = (detectors != "SOSS").astype(int)
    n = len(rows)
    covariance = np.asarray(covariance, dtype=float)
    leakage = np.asarray(leakage, dtype=float)
    if n != 41 or names.tolist() != ["NRS1", "NRS2", "SOSS"]:
        raise ValueError(
            "Expected 41 SOSS, NRS1 and NRS2 channels in joint_spectrum.csv"
        )
    if covariance.shape != (n, n) or leakage.shape != (n,):
        raise ValueError(f"Expected a {n} × {n} covariance and {n} leakage ratios")

    def close(label, actual, expected, atol, rtol=0):
        np.testing.assert_allclose(
            actual, expected, err_msg=label, atol=atol, rtol=rtol, equal_nan=False
        )

    close("Joint spectrum wavelengths (µm)", wave, archive["wave"], 1e-12)
    close("Covariance symmetry (ppm²)", covariance, covariance.T, 1e-7)
    close("Channel variances (ppm²)", covariance.diagonal(), errors**2, 1e-3, 1e-6)
    close(
        "Foreign/target flux ratio by channel",
        leakage,
        archive["foreign_to_A"],
        1e-7,
        1e-6,
    )
    try:
        lower = np.linalg.cholesky(covariance)
    except np.linalg.LinAlgError as error:
        raise ValueError("The joint covariance must be positive definite") from error
    whiten = solve_triangular(lower, np.eye(n), lower=True)
    detector_levels = np.eye(len(names))[group]
    profile_levels = np.linalg.pinv(whiten @ detector_levels) @ whiten

    with np.load(data / "model_grid.npz", allow_pickle=False) as grid:
        temperatures = grid["temperature_K"]
        star = grid["star"]
        opacity = grid["opacity"]
        gases = grid["gases"].tolist()
        subchannels = wave[:, None] + (np.arange(48) + 0.5) / 480 - 0.05
        close(
            "Opacity subchannel wavelengths (µm)",
            grid["wavelength_um"],
            subchannels,
            1e-12,
        )
    expected_gases = [
        "CH4",
        "H2O",
        "CO2",
        "CO",
        "C2H6",
        "NH3",
        "CH3Cl",
        "DMS",
        "H2S",
        "SO2",
    ]
    if gases != expected_gases or archive["gases"] != gases:
        raise ValueError("Gas order differs from the H2 and H3 parameter definitions")
    if star.shape != (len(temperatures), n) or opacity.shape != (len(gases), n, 48):
        raise ValueError("Unexpected stellar flux or gas opacity grid dimensions")
    if len(temperatures) < 2 or not np.all(np.diff(temperatures) > 0):
        raise ValueError("Stellar grid temperatures must increase")

    def flux(temperature):
        i = np.clip(
            temperatures.searchsorted(temperature) - 1, 0, len(temperatures) - 2
        )
        return star[i] + (star[i + 1] - star[i]) * (temperature - temperatures[i]) / (
            temperatures[i + 1] - temperatures[i]
        )

    teff = planet["st_teff"]
    photosphere = flux(teff)
    base_depth = planet["pl_ratror"] ** 2 * 1e6
    gravity = 9.80665 * planet["pl_bmasse"] / planet["pl_rade"] ** 2
    scale_height = 1.380649e-23 * planet["pl_eqt"] / (2.3 * 1.66054e-27 * gravity)
    height_ppm = (
        2e6
        * scale_height
        * (planet["pl_rade"] * 6378100)
        / (planet["st_rad"] * 6.957e8) ** 2
    )
    close(
        "Scale height in transit depth (ppm)",
        height_ppm,
        archive["scale_height_ppm"],
        1e-8,
    )

    def predict(x, n_gases):
        if len(x) == 0:
            signal = np.full(n, base_depth)
        else:
            stellar = (
                1
                - x[2:4][visit] * (1 - flux(x[0]) / photosphere)
                - x[4:6][visit] * (1 - flux(x[1]) / photosphere)
            )
            atmosphere = 0
            if n_gases:
                tau = np.tensordot(10.0 ** x[7:], opacity[:n_gases], axes=1)
                atmosphere = height_ppm * np.mean(np.log1p(tau), axis=1)
            signal = (base_depth + atmosphere) / stellar / (1 + x[6] * leakage)
        return signal + detector_levels @ (profile_levels @ (depth - signal))

    def residual(x, n_gases):
        return whiten @ (depth - predict(x, n_gases))

    results = {}
    for family, n_gases in (("H0", 0), ("H1", 0), ("H2", 4), ("H3", 10)):
        reference = archive["models"][family]
        n_physical = 0 if family == "H0" else 7 + n_gases
        k = len(names) + n_physical
        dof = n - k
        starts = 1 if family == "H0" else 3
        params = np.asarray(reference["params"], dtype=float)
        if (reference["n_params"], reference["dof"], reference["starts"]) != (
            k,
            dof,
            starts,
        ):
            raise ValueError(
                f"{family} archived parameter, degree-of-freedom or start count differs"
            )
        if params.shape != (n_physical,) or not np.isfinite(params).all():
            raise ValueError(
                f"{family} requires {n_physical} finite physical parameters"
            )
        if n_physical:
            bounds = (
                np.r_[2000, teff + 70, np.zeros(4), -0.5, np.full(n_gases, -10.0)],
                np.r_[teff - 70, 5500, np.full(4, 0.4), 1.5, np.zeros(n_gases)],
            )
            if np.any(params < bounds[0] - 1e-9) or np.any(params > bounds[1] + 1e-9):
                raise ValueError(
                    f"{family} archived physical parameters outside fit bounds"
                )

        fitted = predict(params, n_gases)
        r = whiten @ (depth - fitted)
        chisq = float(r @ r)
        penalty = k * np.log(n)
        bic = float(chisq + penalty)
        p_value = float(chi2.sf(chisq, dof))
        close(
            f"{family} archived fitted depths (ppm)",
            fitted,
            reference["fitted_ppm"],
            0.01,
        )
        close(f"{family} archived chi-square", chisq, reference["chi2"], 0.002)
        close(f"{family} archived BIC", bic, reference["bic"], 0.002)
        close(
            f"{family} archived upper-tail probability",
            p_value,
            reference["parametric_gof_p"],
            0,
            0.001,
        )

        if family == "H0":
            # Profiling the three detector levels is the complete H0 fit.
            refit_values = [chisq]
        else:
            refit_values = []
            for abundance in (-6.0, -3.0, -1.0):
                initial = np.r_[
                    teff - 400,
                    teff + 400,
                    np.full(4, 0.06),
                    0.0,
                    np.full(n_gases, abundance),
                ]
                fit = least_squares(
                    residual,
                    initial,
                    args=(n_gases,),
                    bounds=bounds,
                    max_nfev=1000,
                    x_scale="jac",
                )
                refit_values.append(float(fit.fun @ fit.fun))

        refit_chisq = min(refit_values)
        refit_bic = float(refit_chisq + penalty)
        if not np.isfinite(refit_values).all() or round(refit_bic, 1) > round(
            reference["bic"], 1
        ):
            raise ValueError(
                f"{family} best refit BIC {refit_bic:.5f} misses the published "
                f"{reference['bic']:.1f}. Chi-square values by start were {refit_values}"
            )
        results[family] = {
            "chi2": chisq,
            "dof": dof,
            "parametric_gof_p": p_value,
            "bic": bic,
            "refit_chi2": refit_chisq,
            "refit_bic": refit_bic,
            "starts": starts,
            "refit_minus_archived_bic": refit_bic - reference["bic"],
            "max_depth_difference_ppm": float(
                np.max(abs(fitted - reference["fitted_ppm"]))
            ),
            "chi2_by_start": refit_values,
        }
    return results
