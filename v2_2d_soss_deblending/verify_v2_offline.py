"""Reproduce the v2 measurements from portable reduced data. Run with Python -B."""

import csv
import gzip
import hashlib
import json
import sys
import warnings
from pathlib import Path


def offline(event, args):
    # NumPy's Windows platform probe reads the local computer name during import.
    if event.startswith("socket.") and event != "socket.gethostname":
        raise RuntimeError(f"Network disabled during verification ({event})")


sys.addaudithook(offline)

import numpy as np
from reproduction.joint_fits import verify_models
from reproduction.spatial_model import model as fit_spatial_model
from reproduction.time_fits import (
    block_scores,
    noise_curve,
    null_draws,
    oot_control,
    regress,
    trap,
)
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
DURATION_MIN = 2.08 * 60


def require(condition, label):
    if not condition:
        raise ValueError(label)


def match(actual, expected, label):
    np.testing.assert_allclose(
        actual, expected, rtol=2e-7, atol=2e-7, equal_nan=True, err_msg=label
    )


def record(name):
    return json.loads((DATA / name).read_text(encoding="utf-8"))


def rows(name):
    path = DATA / name
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def numeric_columns(name):
    table = rows(name)
    return {
        key: np.array([float(r[key]) if r[key] else np.nan for r in table])
        for key in table[0]
    }


def check_integrity():
    manifest = (HERE / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    files = set()
    for line in manifest:
        digest, name = line.split("  ", 1)
        path = (HERE / name).resolve()
        require(
            path.is_relative_to(HERE) and path not in files,
            f"Unexpected receipt path {name}",
        )
        require(
            hashlib.sha256(path.read_bytes()).hexdigest() == digest,
            f"SHA-256 mismatch for {name}",
        )
        files.add(path)
    require(Path(__file__).resolve() in files, "Verifier missing from SHA256SUMS")
    print(f"Integrity: {len(files)} verified files")


def check_geometry(provenance, joint):
    geometry = record("geometry.json")
    wave = numeric_columns("detector_wavelength.csv")
    match(wave["column"], np.arange(2048), "Native column numbering")
    wavelength = wave["order1_um"]
    slit_angle = provenance["segments"][1]["header"]["PA_APER"]
    with np.load(DATA / "spatial.npz") as images:
        require(
            images["oot"].shape == (96, 2048) and images["ref"].shape == (256, 2048),
            "Detector or order-reference dimensions",
        )
        traces, target, foreign, components, fit = fit_spatial_model(
            images["oot"], images["ref"], slit_angle
        )
        for key, value in fit.items():
            match(value, geometry[key], key)
        for key, value in (
            ("traces", traces),
            ("target", target),
            ("foreign", foreign),
            ("components", components),
        ):
            match(value, images[key], key)
        yy = np.arange(96)[:, None]
        foreign_mask = np.any(
            (np.abs(yy[None, :, :] - traces[1:, None, :]) <= 12)
            & (components[1:].max(axis=1)[:, None, :] > 1),
            axis=0,
        )
        require(np.array_equal(foreign_mask, images["mask"]), "Foreign-trace mask")
    offset = traces[3] - traces[0]
    cross = np.flatnonzero(
        (offset[1:] * offset[:-1] <= 0)
        & (wavelength[:-1] > 1.45)
        & (wavelength[:-1] < 1.55)
    )
    require(
        len(cross) == 1,
        "Expected a unique B2/A1 crossing between 1.45 and 1.55 microns",
    )
    left = cross.item()
    x_cross = left - offset[left] / (offset[left + 1] - offset[left])
    wave_cross = np.interp(x_cross, [left, left + 1], wavelength[left : left + 2])
    aperture = np.clip(18.5 - np.abs(yy - traces[0]), 0, 1)
    leakage = np.zeros(len(joint))
    for i, row in enumerate(joint):
        if row["detector"] == "SOSS":
            cols = abs(wavelength - float(row["wave"])) < 0.05
            leakage[i] = np.sum((aperture * foreign)[:, cols]) / max(
                1.0, np.sum((aperture * target)[:, cols])
            )
    print(
        f"Detector: {fit['B2_control_knots']} isolated centers, RMS {fit['B2_control_rms_px']:.3f} px. "
        f"B2/A1 crossing at column {x_cross:.1f}, {wave_cross:.4f} um on A1"
    )
    return leakage


def check_times(provenance, curves, channels, motion):
    n = 0
    sampled_frames = 0
    bjd = curves["bjd_tdb"]
    predicted_center = 2460887.525753083 - 2 * 16.33635
    for segment in provenance["segments"]:
        h = segment["header"]
        require(
            h["INTSTART"] == n + 1 and h["SUBARRAY"] == "SUBSTRIP96",
            "Segment order or subarray",
        )
        require(segment["shape"] == [h["INTEND"] - n, 96, 2048], "Segment dimensions")
        segment_bjd = bjd[n : h["INTEND"]]
        outside = np.flatnonzero(
            abs(segment_bjd - predicted_center) * 1440 > DURATION_MIN / 2 + 15
        )
        sampled_frames += len(outside[::8])
        n = h["INTEND"]
    require(n == 1040, "Integration count")
    require(
        sampled_frames == 79,
        "Sampled out-of-transit integrations used in the detector stack",
    )
    for table in (curves, channels):
        require(
            np.array_equal(table["integration"], np.arange(1, n + 1)),
            "Integration identifiers",
        )
        require(
            np.array_equal(table["bjd_tdb"], bjd), "Band/channel clock disagreement"
        )
    require(
        np.array_equal(bjd, motion["bjd"]) and np.all(np.diff(bjd) > 0),
        "Motion time stamps",
    )
    timing = record("time_diagnostics.json")
    match(n, timing["n"], "Timing count")
    match(
        np.percentile(motion["centroid_y_px"], [16, 50, 84]),
        timing["centroid_p16_p50_p84_px"],
        "Centroid",
    )
    match(
        np.percentile(curves["profile_width_rms_px"], [16, 50, 84]),
        timing["width_rms_p16_p50_p84_px"],
        "Profile width",
    )
    t = (bjd - timing["center_bjd"]) * 1440
    return t, np.column_stack([np.ones(n), t / np.ptp(t)])


def differential(curves, prefix, dtype=np.float32):
    blue, band, red = [
        curves[f"{prefix}_{s}"].astype(dtype) for s in ("blue", "band", "red")
    ]
    return band - 0.5 * (blue + red)


def check_metrics(measured, archived, label):
    for key, value in measured.items():
        expected = float(archived[key])
        if key.startswith(("p_", "power_")) or key in ("n", "exceedances10"):
            require(value == expected, f"{label} {key} ({value} versus {expected})")
        else:
            match(value, expected, f"{label} {key}")


def check_bands(t, baseline, curves, motion):
    aperture_motion = np.column_stack(
        [motion["centroid_y_px"], curves["profile_width_rms_px"]]
    )
    aperture_motion = (aperture_motion - np.median(aperture_motion, axis=0)) / np.std(
        aperture_motion, axis=0
    )
    auxiliary = np.column_stack([baseline, aperture_motion])
    shape = trap(t, DURATION_MIN)
    results = rows("soss_contrasts.csv")
    require(len(results) == 27, "Band table size")
    for row in results:
        prefix = row["method"] + row["halfwidth"] + "_" + row["band"]
        y = differential(curves, prefix)
        if not np.isfinite(y).any():
            require(
                row["status"] == "insufficient spectral coverage",
                f"Coverage flag {prefix}",
            )
            continue
        require(row["status"] == "measured", f"Unexpected coverage flag for {prefix}")
        fit, null = regress(t, baseline, shape, y)
        aux, _ = regress(t, auxiliary, shape, y, False)
        fit.update(motion_ppm=aux["ppm"], motion_se=aux["se_ppm"])
        match(
            oot_control(t, baseline, shape, DURATION_MIN, y),
            json.loads(row["oot_mock_z"]),
            prefix + " OOT",
        )
        if prefix == "deblend18_CH4_1.66":
            for amp in (100, 300):
                injected, _ = regress(
                    t, baseline, shape, differential(curves, f"inject{amp}"), False
                )
                recovered = injected["ppm"] - fit["ppm"]
                fit[f"gain_{amp}"] = recovered / amp
                fit[f"power_{amp}"] = np.mean(
                    null + recovered > 3.5 * injected["se_ppm"]
                )
        check_metrics(fit, row, prefix)
        if prefix in ("deblend18_CH4_1.66", "mask18_CH4_1.66", "deblend18_CH4_2.3"):
            print(f"{prefix}: {fit['ppm']:+.2f} +/- {fit['se_ppm']:.2f} ppm")
            if "gain_100" in fit:
                print(
                    f"  100 / 300 ppm amplitude recovery: {100 * fit['gain_100']:.2f}% / {100 * fit['gain_300']:.2f}%"
                )
    full_motion = np.column_stack(
        [
            motion[k]
            for k in ("centroid_y_px", "fwhm_px", "dispersion_shift_px", "sky_dn_s")
        ]
    )
    normalized = (full_motion - np.nanmedian(full_motion, axis=0)) / np.nanstd(
        full_motion, axis=0
    )
    # The published four-regressor control normalized the detector series in float64.
    adjusted, _ = regress(
        t,
        np.column_stack([baseline, normalized]),
        shape,
        differential(curves, "motion64", np.float64),
    )
    diagnostics = record("trace_motion.json")
    check_metrics(adjusted, diagnostics["window_166"], "Full motion control")
    for index, key in enumerate(
        ("centroid_p16_p84", "fwhm_p16_p50_p84", "dispersion_p16_p50_p84")
    ):
        percentiles = (16, 84) if index == 0 else (16, 50, 84)
        match(
            np.nanpercentile(full_motion[:, index], percentiles), diagnostics[key], key
        )


def refit_channels(t, baseline, curves, centers, prefix):
    depths, errors, scores = [], [], []
    for w in centers:
        label = f"{w:.2f}"
        y = curves[f"{prefix}_{label}"]
        valid = np.isfinite(y)
        score = np.zeros(len(t))
        if valid.any():
            shape = curves["response_" + label]
            fit, _ = regress(t, baseline, shape, y, False)
            design = np.column_stack([baseline, -shape])[valid]
            pinv = np.linalg.pinv(design)
            residual = y[valid] - design @ (pinv @ y[valid])
            score[valid] = pinv[-1] * residual
            depths.append(fit["ppm"])
            errors.append(fit["se_ppm"])
        else:
            depths.append(np.nan)
            errors.append(np.nan)
        scores.append(block_scores(t, np.ones(len(t)), score, 10))
    scores = np.array(scores)
    norm = np.linalg.norm(scores, axis=1)
    correlation = (scores @ scores.T) / np.maximum(np.outer(norm, norm), 1e-20)
    cov = (0.85 * correlation + 0.15 * np.eye(len(scores))) * np.outer(errors, errors)
    return np.array(depths), cov, scores


def check_projectors(t, baseline, curves, legacy, joint, full_cov):
    historical = np.array([r["depth_ppm"] for r in legacy["soss_channels"]])
    centers = np.array([r["wavelength_um"] for r in legacy["soss_channels"]])
    results = rows("soss_projectors.csv")
    lookup = {
        (r["method"], r["halfwidth"], r["band"], r["nuisance"]): r for r in results
    }
    require(len(results) == len(lookup) == 36, "Projector table")
    for method in ("sky", "mask", "deblend"):
        for half in ("12", "18", "24"):
            prefix = method + half
            depth, cov, scores = refit_channels(t, baseline, curves, centers, prefix)
            for projector in legacy["weights"]:
                row = lookup[(method, half, projector["band"], projector["nuisance"])]
                ix, weights = projector["row_indices"], np.array(projector["weights"])
                if not np.isfinite(depth[ix]).all():
                    require(row["status"] == "gap", prefix + " projector gap")
                    continue
                require(row["status"] == "measured", prefix + " projector status")
                estimate = weights @ depth[ix]
                se = np.sqrt(weights @ cov[np.ix_(ix, ix)] @ weights)
                simulated = null_draws(weights @ scores[ix])
                p = (1 + sum(abs(simulated) >= abs(estimate))) / (1 + len(simulated))
                check_metrics(
                    {
                        "historical_ppm": weights @ historical[ix],
                        "ppm": estimate,
                        "se_ppm": se,
                        "z_param": estimate / se,
                        "p_block10": p,
                    },
                    row,
                    prefix,
                )
                if (
                    projector["band"] == "1.66 µm"
                    and projector["nuisance"] == "local slope"
                ):
                    require(
                        centers[ix[np.argmax(abs(weights))]] == 1.55,
                        "Historical dominant weight",
                    )
                    if half == "18":
                        print(
                            f"{prefix}, historical weights: {estimate:+.2f} +/- {se:.2f} ppm"
                        )
            if prefix == "deblend18":
                valid = np.isfinite(depth)
                n = np.count_nonzero(valid)
                require(
                    n == 19 and all(r["detector"] == "SOSS" for r in joint[:n]),
                    "Joint SOSS order",
                )
                match(
                    centers[valid],
                    [float(r["wave"]) for r in joint[:n]],
                    "Joint SOSS wavelengths",
                )
                match(
                    depth[valid],
                    [float(r["ppm"]) for r in joint[:n]],
                    "Joint SOSS transmission depths",
                )
                match(
                    cov[np.ix_(valid, valid)], full_cov[:n, :n], "Joint SOSS covariance"
                )
    for row, old in zip(joint[n:], legacy["g395h_channels"], strict=True):
        require(row["detector"] == old["detector"], "G395H detector order")
        match(
            [float(row[k]) for k in ("wave", "ppm")],
            [old[k] for k in ("wave", "ppm")],
            "G395H channels",
        )
    match(full_cov[n:, n:], legacy["g395h_covariance_ppm2"], "G395H covariance")
    require(
        not full_cov[n:, :n].any() and not full_cov[:n, n:].any(),
        "Cross-visit covariance",
    )
    match(
        np.sqrt(np.diag(full_cov)),
        [float(r["se_ppm"]) for r in joint],
        "Marginal errors",
    )


def check_g395h(primary):
    table = rows("g395h_33_curve.csv.gz")
    require(
        all(
            (r["visit"], r["detector"], r["gas"]) == ("jw04711-o002", "NRS1", "CH4")
            for r in table
        ),
        "Expected one G395H NRS1 transit",
    )
    use = np.array([r["used"] == "1" for r in table])
    outside = np.array([r["oot"] == "1" for r in table])
    t = [float(r["relative_day"]) for r in table]
    y = np.array([float(r["differential_ppm"]) for r in table])
    sigma = np.array([float(r["error_ppm"]) for r in table])
    design = np.array(
        [
            [float(r["transit_response"])]
            + [float(v) for k, v in r.items() if k.startswith("baseline_") and v]
            for r in table
        ]
    )
    weighted = design[use] / sigma[use, None]
    coeff = np.linalg.lstsq(weighted, y[use] / sigma[use], rcond=None)[0]
    residual = y - design @ coeff
    scale = max(
        1, np.linalg.norm(residual[use] / sigma[use]) / np.sqrt(sum(use) - len(coeff))
    )
    beta, _ = noise_curve(residual.tolist(), t, (outside & use).tolist())
    se = np.sqrt(np.linalg.inv(weighted.T @ weighted)[0, 0]) * scale * beta
    match(
        [coeff[0], se],
        [primary["band_minus_local_continuum_ppm"], primary["sigma_ppm"]],
        "G395H primary",
    )
    print(f"NRS1, one G395H transit: {coeff[0]:+.2f} +/- {se:.2f} ppm")


def main():
    check_integrity()
    provenance = record("provenance.json")
    joint = rows("joint_spectrum.csv")
    cov = np.loadtxt(DATA / "joint_covariance.csv", delimiter=",", skiprows=1)
    require(len(joint) == 41 and cov.shape == (41, 41), "Joint spectrum dimensions")
    match(cov, cov.T, "Covariance symmetry")
    legacy = record("legacy_reference.json")
    leakage = check_geometry(provenance, joint)
    band_curves = numeric_columns("band_light_curves.csv.gz")
    channel_curves = numeric_columns("channel_light_curves.csv.gz")
    motion = numeric_columns("trace_motion.csv")
    t, baseline = check_times(provenance, band_curves, channel_curves, motion)
    check_bands(t, baseline, band_curves, motion)
    check_projectors(t, baseline, channel_curves, legacy, joint, cov)
    check_g395h(legacy["g395h_primary"])
    models = verify_models(DATA, cov, leakage)
    for name, result in models.items():
        print(
            f"{name}: chi2 {result['chi2']:.3f} for {result['dof']} dof, "
            f"BIC {result['bic']:.3f}, refit BIC {result['refit_bic']:.3f}"
        )
    print(f"BIC(H2) - BIC(H1) = {models['H2']['bic'] - models['H1']['bic']:+.3f}")
    print(
        "PASS: detector geometry, 27 band rows, 36 projectors, injection and motion controls, "
        "41 channels, G395H contrast and all four model families. Network disabled."
    )


if __name__ == "__main__":
    with threadpool_limits(1), warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="All-NaN slice encountered", category=RuntimeWarning
        )
        main()
