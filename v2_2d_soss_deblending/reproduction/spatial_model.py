"""Out-of-transit profile fit from the original GO 4711 reduction."""

import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.optimize import least_squares, nnls


def track(image, guide, width=15):
    yy = np.arange(image.shape[0])
    xs = np.arange(8, image.shape[1], 16)
    centers = []
    for x in xs:
        p = np.nanmedian(image[:, x - 8 : x + 8], axis=1)
        p = np.nan_to_num(p, nan=0.0)
        g = guide[x]
        clip = abs(yy - g) < width
        peak = yy[clip][np.argmax(gaussian_filter1d(p, 6)[clip])]
        inner = abs(yy - peak) <= 13
        weight = np.maximum(p - np.nanpercentile(p, 12), 0) * inner
        centers.append(yy @ weight / weight.sum() if weight.sum() > 0 else g)
    return np.interp(
        np.arange(image.shape[1]), xs, median_filter(centers, 3, mode="nearest")
    )


def shapes(ref, traces):
    x = np.arange(ref.shape[1])
    delta = np.arange(-22, 23.0)
    grids = []
    for j, c in enumerate(traces):
        samples = []
        for i in x:
            p = ref[:, i]
            v = np.interp(
                c[i] + delta, np.arange(len(p)), np.nan_to_num(p), left=0, right=0
            )
            v = np.maximum(v - np.mean(np.sort(v)[:5]), 0)
            samples.append(v / max(v.sum(), 1e-10))
        mat = gaussian_filter1d(np.array(samples), 12, axis=0)
        # A separated order-2 template from the reference is valid across its crossing in the science cube.
        if j > 0:
            clean = (x > 750) & (x < 1460) if j == 1 else (x > 30) & (x < 430)
            mat[~clean] = np.nanmedian(mat[clean], axis=0)
        grids.append(mat)
    return grids


def model(oot, ref, orientation):
    x = np.arange(2048, dtype=float)
    knots = [0, 250, 650, 1050, 1250, 1450, 1650, 1850, 2047]
    c1 = track(ref, np.interp(x, knots, [65, 55, 41, 31, 28, 29, 38, 61, 103]))
    c2 = track(ref, np.interp(x, knots, [77, 79, 88, 106, 130, 171, 228, 250, 254]), 12)
    c3 = track(
        ref, np.interp(x, knots, [132, 146, 180, 233, 251, 253, 253, 253, 253]), 12
    )
    a1 = track(oot, np.interp(x, knots, [78, 67, 48, 37, 32, 31, 33, 40, 67]))
    alignment_mask = (x > 90) & (x < 1940) & ~((x > 960) & (x < 1580))

    def align(v):
        xx = x[alignment_mask]
        return (
            np.interp(xx - v[0], x, c1)
            + v[1]
            + v[2] * (xx - 1000) / 1000
            - a1[alignment_mask]
        )

    fit = least_squares(
        align, [55, 0, 0], loss="soft_l1", bounds=([-230, -30, -7], [230, 30, 7])
    )
    dx, dy, shear = fit.x
    rawtr = [c1, c2, c3]
    temp = shapes(ref, rawtr)
    pa = np.deg2rad(orientation)
    # Tangent-plane offsets at J2000, from Timmermans et al. 2024 Table 1.
    # VPARITY=-1, +x is PA_APER-90 degrees, +y is PA_APER.
    offsets = []
    for east, north in [(-5.27444, 3.35985), (23.9069, 95.4968)]:
        offsets.append(
            (
                (east * np.sin(pa - np.pi / 2) + north * np.cos(pa - np.pi / 2))
                / 0.0656,
                (east * np.sin(pa) + north * np.cos(pa)) / 0.0656,
            )
        )
    bx, by = offsets[0]

    def trace(i, xpos):
        return (
            np.interp(xpos - dx, x, rawtr[i], left=np.nan, right=np.nan)
            + dy
            + shear * (xpos - 1000) / 1000
        )

    b2 = trace(1, x - bx) + by
    # Locate the isolated rising ridge directly before interpolating across the blend.
    exposed = (abs(b2 - a1) > 21) & (b2 > -5) & (b2 < 99) & (x > 700) & (x < 1690)
    pts = []
    for i in np.arange(8, 2048, 16):
        if not exposed[i]:
            continue
        p = np.nanmedian(oot[:, i - 8 : i + 8], axis=1)
        yy = np.arange(96)
        allowed = (abs(yy - b2[i]) < 29) & (abs(yy - a1[i]) > 21) & np.isfinite(p)
        if sum(allowed) < 10:
            continue
        # A SOSS spatial profile is double peaked. Fit its whole measured shape even at a crop edge.
        ry = int(np.clip(round(i - bx - dx), 0, 2047))
        y = yy[allowed]
        values = p[allowed]
        base = np.column_stack([np.ones(len(y)), (y - y.mean()) / 20])
        rem = values - base @ np.linalg.lstsq(base, values, rcond=None)[0]
        fits = []
        for dd in np.arange(-18, 18.01, 0.25):
            pp = np.interp(
                y - b2[i] - dd, np.arange(-22, 23), temp[1][ry], left=0, right=0
            )
            perp = pp - base @ np.linalg.lstsq(base, pp, rcond=None)[0]
            scale = max(0.0, perp @ rem / max(perp @ perp, 1e-14))
            fits.append(
                np.sum((rem - scale * perp) ** 2) if pp.sum() > 0.34 else np.inf
            )
        best = np.argmin(fits)
        if fits[best] < 0.45 * (rem @ rem) and 0 < best < len(fits) - 1:
            pts.append((i, -18 + best * 0.25))
    knots = np.array(pts)
    shift = float(np.median(knots[:, 1])) if pts else 0.0
    if len(pts) >= 4:
        keep = abs(knots[:, 1] - shift) < max(
            1.5, 3 * 1.4826 * np.median(abs(knots[:, 1] - shift))
        )
        knots = knots[keep]
        shift = float(np.median(knots[:, 1]))
    b2 += shift
    tr = np.stack(
        [a1, trace(1, x), trace(0, x - bx) + by, b2, trace(2, x - bx) + by + shift]
    )
    profiles = np.zeros((len(tr), 96, 2048), dtype="f4")
    yy = np.arange(96)
    for k, (order, offset) in enumerate([(0, 0), (1, 0), (0, bx), (1, bx), (2, bx)]):
        for i in range(2048):
            ref_x = int(np.clip(round(i - offset - dx), 0, 2047))
            if np.isfinite(tr[k, i]):
                profiles[k, :, i] = np.interp(
                    yy - tr[k, i],
                    np.arange(-22, 23),
                    temp[order][ref_x],
                    left=0,
                    right=0,
                )
    # Coefficients are learned in spatially independent strips of the OOT image.
    grid = np.arange(8, 2048, 16)
    amps = np.zeros((len(tr), len(grid)))
    for l, i in enumerate(grid):
        A = profiles[:, :, i - 8 : i + 8].mean(axis=2).T
        b = np.nanmedian(oot[:, i - 8 : i + 8], axis=1)
        good = np.isfinite(b)
        M = np.column_stack([A, np.ones(96)])
        amps[:, l] = nnls(M[good], b[good] - np.nanpercentile(b, 5), maxiter=100)[0][
            :-1
        ]
    interpolate = []
    for k in range(len(tr)):
        isolated = (abs(tr[k, grid] - a1[grid]) > 23) if k else np.ones(len(grid), bool)
        isolated &= (np.sum(profiles[k, :, grid], axis=1) > 0.38) & (amps[k] > 0)
        if k and np.count_nonzero(isolated) >= 3:
            smooth = np.interp(
                x, grid[isolated], median_filter(amps[k, isolated], 3, mode="nearest")
            )
        elif k:
            # An entirely unobserved trace has no data-derived amplitude.
            smooth = np.zeros(len(x))
        else:
            smooth = np.interp(x, grid, median_filter(amps[0], 3, mode="nearest"))
        interpolate.append(smooth)
    components = profiles * np.array(interpolate)[:, None, :]
    # Column-by-column target scale retains its spectral structure; the PSF shape stays fixed.
    foreign = components[1:].sum(axis=0)
    q = profiles[0]
    bg = np.nanmedian(
        np.where(abs(yy[:, None] - a1) > 24, oot - foreign, np.nan), axis=0
    )
    a = np.nansum(q * (oot - foreign - bg), axis=0) / np.maximum(
        np.sum(q * q, axis=0), 1e-12
    )
    target = q * np.maximum(a, 0)
    geo = {
        "reference_dx": dx,
        "reference_dy": dy,
        "shear_px_per_1000": shear,
        "reference_rms_px": float(np.sqrt(np.mean(align(fit.x) ** 2))),
        "B_dx": bx,
        "B_dy": by,
        "C_dx": offsets[1][0],
        "C_dy": offsets[1][1],
        "B2_residual_shift_px": shift,
        "B2_control_knots": len(knots),
        "B2_control_rms_px": float(np.sqrt(np.mean((knots[:, 1] - shift) ** 2)))
        if pts
        else None,
        "B2_matched_centers": knots.tolist(),
    }
    return tr, target, foreign, components, geo
