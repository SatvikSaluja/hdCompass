"""Finite-lag diagnostics. Estimates are conditional on a learned curve, not causal forces."""

import numpy as np
from scipy.special import logsumexp
from scipy.stats import kurtosis, skew

from .geometry import TAU, basis, transport, wrapdiff

LAGS = np.array([0.1, 0.2, 0.5, 1.0, 2.0])
KGRID = np.geomspace(0.02, 40, 160)


def ci(values):
    a = np.asarray(values)
    return np.nanquantile(a, [0.025, 0.975], axis=0).tolist()


def pairs(block, steps):
    if len(block["theta"]) <= steps:
        return None
    return slice(None, -steps), slice(steps, None)


def angular_fit(blocks, dt, lag=0.2):
    steps = max(2, int(round(lag / dt)))
    lag = steps * dt
    xx, yy = [], []
    for b in blocks:
        if pairs(b, steps) is None:
            continue
        xx.append(basis(b["theta"][:-steps], 2))
        yy.append(wrapdiff(b["theta"][steps:] - b["theta"][:-steps]) / lag)
    x, y = np.concatenate(xx), np.concatenate(yy)
    coef = np.linalg.solve(x.T @ x + 1e-6 * np.eye(5), x.T @ y)
    noise = (y - x @ coef) * lag
    return coef, max(float(np.mean(noise**2) / lag), 1e-8), lag


def _angular_stats(b, dt, coef):
    rows = []
    for lag in LAGS:
        steps = max(1, int(round(lag / dt)))
        p = pairs(b, steps)
        if p is None:
            rows.append([0, 0, 0, 0, 0, 0])
            continue
        a, z = p
        d = wrapdiff(b["theta"][z] - b["theta"][a])
        err = wrapdiff(d - (basis(b["theta"][a], 2) @ coef) * (steps * dt))
        rows.append(
            [
                len(d),
                np.sum(d),
                d @ d,
                err @ err,
                np.sum(2 * (1 - np.cos(d))),
                np.sum(np.abs(d) > np.pi / 2),
            ]
        )
    return np.array(rows)


def diffusion_from_stats(stats):
    total = np.sum(stats, axis=0)
    n = np.maximum(total[:, 0], 1)
    variance = total[:, 3] / n
    use = (LAGS >= 0.2) & (LAGS <= 1)
    intercept, slope = np.linalg.lstsq(
        np.column_stack([np.ones(use.sum()), LAGS[use]]), variance[use], rcond=None
    )[0]
    return np.sqrt(max(slope, 0)), intercept, slope


def wrapped_logpdf(d, mean, variance, laplace=False):
    err = d[:, None] - np.asarray(mean).reshape(-1, 1) + TAU * np.arange(-3, 4)
    if laplace:
        scale = np.sqrt(variance / 2)
        return logsumexp(-np.abs(err) / scale - np.log(2 * scale), axis=1)
    return logsumexp(-(err**2) / (2 * variance) - 0.5 * np.log(2 * np.pi * variance), axis=1)


def angular_analysis(fit_blocks, test_blocks, dt, bootstrap=200, seed=0):
    coef, var_rate, fit_lag = angular_fit(fit_blocks, dt)
    testcoef, _, _ = angular_fit(test_blocks, dt)
    stats = np.array([_angular_stats(b, dt, coef) for b in test_blocks])
    sigma, intercept, slope = diffusion_from_stats(stats)
    total = stats.sum(axis=0)
    rng = np.random.default_rng(seed)
    boot_sigma, boot_drift = [], []
    xx, xy = [], []
    h = round(fit_lag / dt)
    for block in test_blocks:
        t = block["theta"]
        x = basis(t[:-h], 2)
        xx.append(x.T @ x)
        xy.append(x.T @ wrapdiff(t[h:] - t[:-h]) / fit_lag)
    xx, xy = np.array(xx), np.array(xy)
    # Each resampled item is an entire contiguous block, not an individual time pair.
    for _ in range(bootstrap):
        idx = rng.integers(len(test_blocks), size=len(test_blocks))
        boot_sigma.append(diffusion_from_stats(stats[idx])[0])
        c = np.linalg.solve(xx[idx].sum(0) + 1e-6 * np.eye(5), xy[idx].sum(0))
        boot_drift.append(c)
    angles = np.linspace(0, TAU, 36, endpoint=False)
    field = basis(angles, 2) @ testcoef
    field_ci = ci(np.array(boot_drift) @ basis(angles, 2).T)
    ds, mus, starts = [], [], []
    step = max(2, round(0.2 / dt))
    for b in test_blocks:
        ds.append(wrapdiff(b["theta"][step:] - b["theta"][:-step]))
        starts.append(b["theta"][:-step])
        mus.append(basis(b["theta"][:-step], 2) @ coef * (step * dt))
    d, mu, theta = np.concatenate(ds), np.concatenate(mus), np.concatenate(starts)
    variance = var_rate * fit_lag
    rawfit = []
    for b in fit_blocks:
        rawfit.append(wrapdiff(b["theta"][step:] - b["theta"][:-step]))
    zero_var = max(np.mean(np.concatenate(rawfit) ** 2), 1e-8)
    normal_ll = wrapped_logpdf(d, mu, variance)
    scores = {
        "zero_drift_gaussian": float(wrapped_logpdf(d, np.zeros(len(d)), zero_var).mean()),
        "drift_gaussian": float(normal_ll.mean()),
        "drift_laplace": float(wrapped_logpdf(d, mu, variance, True).mean()),
    }
    # Fit Gaussian/uniform mixture weight on training increments only.
    fd, fm = [], []
    for b in fit_blocks:
        fd.append(wrapdiff(b["theta"][step:] - b["theta"][:-step]))
        fm.append(basis(b["theta"][:-step], 2) @ coef * (step * dt))
    flog = wrapped_logpdf(np.concatenate(fd), np.concatenate(fm), variance)
    eps_grid = np.array([0, 0.01, 0.05, 0.1, 0.2, 0.4])
    eps_ll = [
        np.logaddexp(np.log(max(1 - e, 1e-12)) + flog, np.log(max(e, 1e-300)) - np.log(TAU)).mean()
        for e in eps_grid
    ]
    eps = float(eps_grid[np.argmax(eps_ll)])
    scores["drift_gaussian_uniform"] = float(
        np.logaddexp(np.log(1 - eps) + normal_ll, np.log(max(eps, 1e-300)) - np.log(TAU)).mean()
    )
    sectors = []
    for lo in np.arange(12) * TAU / 12:
        mask = (theta >= lo) & (theta < lo + TAU / 12)
        err = wrapdiff(d[mask] - mu[mask])
        sectors.append(
            {
                "angle": lo + TAU / 24,
                "n": int(mask.sum()),
                "drift": float(np.mean(d[mask]) / (step * dt)) if mask.any() else None,
                "variance_rate": float(np.var(err) / (step * dt)) if mask.any() else None,
            }
        )
    err = wrapdiff(d - mu) / np.sqrt(variance)
    # Coarser cluster bootstrap merges adjacent evaluation blocks, preserving acquisition order.
    groups = [stats[i : i + 2].sum(axis=0) for i in range(0, len(stats), 2)]
    wide = [
        diffusion_from_stats(np.array(groups)[rng.integers(len(groups), size=len(groups))])[0]
        for _ in range(bootstrap)
    ]
    denom = np.maximum(total[:, 0], 1)
    return {
        "sigma": sigma,
        "sigma_ci": ci(boot_sigma),
        "sigma_merged_block_ci": ci(wide),
        "diffusion_D": slope / 2,
        "msd_noise_intercept": intercept,
        "negative_diffusion_slope": bool(slope < 0),
        "drift_coef": testcoef,
        "drift_coef_ci": ci(boot_drift),
        "fit_drift_coef": coef,
        "fit_variance_rate": var_rate,
        "drift_rms": float(np.sqrt(np.mean(field**2))),
        "angles": angles,
        "drift_field": field,
        "drift_field_ci": field_ci,
        "local_drift_derivative": basis(angles, 2, 1) @ testcoef,
        "lags": LAGS,
        "msd": total[:, 2] / denom,
        "centered_msd": total[:, 2] / denom - (total[:, 1] / denom) ** 2,
        "drift_removed_msd": total[:, 3] / denom,
        "circular_msd": total[:, 4] / denom,
        "large_step_fraction": total[:, 5] / denom,
        "pairs_per_lag": total[:, 0],
        "increment_skew": float(skew(err)),
        "increment_excess_kurtosis": float(kurtosis(err)),
        "gaussian_tail_fraction_over_3sd": float(np.mean(np.abs(err) > 3)),
        "heldout_angular_log_scores": scores,
        "mixture_uniform_probability": eps,
        "sectors": sectors,
        "n_test_blocks": len(test_blocks),
    }


def cov_stats(b, dt):
    e, tangent = b["residual"], b["tangent"]
    rows = [[len(e), np.sum(e * e)]]
    for lag in LAGS:
        step = max(1, int(round(lag / dt)))
        p = pairs(b, step)
        if p is None:
            rows.append([0, 0])
            continue
        a, z = p
        future, ok = transport(e[z], tangent[z], tangent[a])
        rows.append([int(ok.sum()), np.sum(e[a][ok] * future[ok])])
    return np.array(rows)


def fit_covariance(stats):
    """Trace covariance C(h)=A exp(-k h)+B, h>0; C(0) also includes white noise.

    Nonnegative A,B; profiling grid is deterministic. A finite optimum is NOT proof of
    an identifiable latent return rate. Memoryless null and boundary flags are essential.
    """
    totals = np.sum(stats, axis=0)
    cov = totals[:, 1] / np.maximum(totals[:, 0], 1)
    y = cov[1:]
    x = np.exp(-KGRID[:, None] * LAGS[None, :])
    n = len(y)
    sx, sxx = x.sum(axis=1), (x * x).sum(axis=1)
    sy, sxy = y.sum(), x @ y
    a = (n * sxy - sx * sy) / np.maximum(n * sxx - sx * sx, 1e-12)
    b = (sy - a * sx) / n
    bad = (a < 0) | (b < 0)
    aa = np.maximum(sxy / np.maximum(sxx, 1e-12), 0)
    bb = max(sy / n, 0)
    sse_a = np.sum((aa[:, None] * x - y) ** 2, axis=1)
    sse_b = np.sum((bb - y) ** 2)
    a = np.where(bad, np.where(sse_a < sse_b, aa, 0), a)
    b = np.where(bad, np.where(sse_a < sse_b, 0, bb), b)
    # Total persistent variance cannot exceed the observed zero-lag variance.
    scale = np.minimum(max(cov[0], 1e-12) / np.maximum(a + b, 1e-12), 1)
    a, b = a * scale, b * scale
    errors = np.sum((a[:, None] * x + b[:, None] - y) ** 2, axis=1)
    best = int(np.argmin(errors))
    amp, offset, k = a[best], b[best], KGRID[best]
    fraction = amp / max(cov[0], 1e-12)
    flags = []
    if best in (0, len(KGRID) - 1):
        flags.append("rate_at_search_boundary")
    if fraction < 0.05:
        flags.append("dynamic_covariance_below_5_percent")
    if cov[0] <= 0:
        flags.append("no_residual_variance")
    return {
        "kappa": float(k),
        "tau": float(1 / k),
        "dynamic_variance": float(amp),
        "persistent_offset": float(offset),
        "observation_variance": float(max(cov[0] - amp - offset, 0)),
        "transverse_noise_trace": float(2 * k * amp),
        "covariance": cov,
        "dynamic_fraction": float(fraction),
        "flags": flags,
        "sse_exponential": float(errors[best]),
        "sse_constant": float(np.sum((y - max(y.mean(), 0)) ** 2)),
        "sse_white": float(y @ y),
    }


def radial_ar(blocks, dt):
    x, y = [], []
    for b in blocks:
        r = np.linalg.norm(b["residual"], axis=1)
        x.extend(r[:-1])
        y.extend(r[1:])
    x, y = np.asarray(x), np.asarray(y)
    slope, intercept = np.linalg.lstsq(np.column_stack([x, np.ones(len(x))]), y, rcond=None)[0]
    return {
        "coefficient": float(slope),
        "kappa_naive": float(-np.log(slope) / dt) if 0 < slope < 1 else None,
        "r0": float(intercept / (1 - slope)) if abs(1 - slope) > 1e-8 else None,
    }


def permute_residuals(blocks, seed=0, reverse=False):
    rng = np.random.default_rng(seed)
    result = []
    for b in blocks:
        nb = dict(b)
        if reverse:
            for key in ("theta", "residual", "tangent", "distance", "x"):
                if key in b:
                    nb[key] = b[key][::-1].copy()
        else:
            e = b["residual"].copy()
            bins = np.floor(b["theta"] / TAU * 12).astype(int) % 12
            for sector in range(12):
                idx = np.flatnonzero(bins == sector)
                source = rng.permutation(idx)
                ee, _ = transport(b["residual"][source], b["tangent"][source], b["tangent"][idx])
                e[idx] = ee
            nb["residual"] = e
            nb["distance"] = np.linalg.norm(e, axis=1)
        result.append(nb)
    return result


def event_curves(fit_blocks, test_blocks, dt, bootstrap=200, seed=0):
    threshold = np.quantile(
        np.concatenate([np.linalg.norm(b["residual"], axis=1) for b in fit_blocks]), 0.9
    )
    span = int(round(2 / dt))
    traces = []
    directions = []
    event_blocks = []
    for ib, b in enumerate(test_blocks):
        r = np.linalg.norm(b["residual"], axis=1)
        last = -2 * span
        for i in range(span, len(r) - span):
            if r[i] > threshold and r[i - 1] <= threshold and i - last >= 2 * span:
                traces.append(r[i - span : i + span + 1])
                direction = b["residual"][i] / max(r[i], 1e-12)
                transported, _ = transport(
                    b["residual"][i - span : i + span + 1],
                    b["tangent"][i - span : i + span + 1],
                    np.broadcast_to(b["tangent"][i], (2 * span + 1, len(direction))),
                )
                directions.append(np.where(_, transported @ direction, np.nan))
                event_blocks.append(ib)
                last = i
    if not traces:
        return {"n_events": 0, "threshold": threshold}
    traces, directions, event_blocks = map(np.asarray, (traces, directions, event_blocks))
    rng = np.random.default_rng(seed)
    block_sums = np.zeros((len(test_blocks), 2 * span + 1))
    block_n = np.bincount(event_blocks, minlength=len(test_blocks))
    np.add.at(block_sums, event_blocks, traces)
    boot = []
    for _ in range(bootstrap):
        idx = rng.integers(len(test_blocks), size=len(test_blocks))
        if block_n[idx].sum():
            boot.append(block_sums[idx].sum(axis=0) / max(block_n[idx].sum(), 1))
    return {
        "n_events": len(traces),
        "threshold": threshold,
        "times": np.arange(-span, span + 1) * dt,
        "radius_mean": traces.mean(axis=0),
        "radius_ci": ci(boot),
        "signed_direction_mean": np.nanmean(directions, axis=0),
    }


def transverse_analysis(fit_blocks, test_blocks, dt, bootstrap=200, seed=0):
    stats = np.array([cov_stats(b, dt) for b in test_blocks])
    report = fit_covariance(stats)
    rng = np.random.default_rng(seed)
    reps = [
        fit_covariance(stats[rng.integers(len(stats), size=len(stats))]) for _ in range(bootstrap)
    ]
    report.update(
        {
            "kappa_ci": ci([r["kappa"] for r in reps]),
            "tau_ci": ci([r["tau"] for r in reps]),
            "covariance_ci": ci([r["covariance"] for r in reps]),
            "bootstrap_flag_fraction": np.mean([bool(r["flags"]) for r in reps]),
            "radial_ar": radial_ar(test_blocks, dt),
            "events": event_curves(fit_blocks, test_blocks, dt, bootstrap, seed),
        }
    )
    groups = np.array([stats[i : i + 2].sum(axis=0) for i in range(0, len(stats), 2)])
    report["kappa_merged_block_ci"] = ci(
        [
            fit_covariance(groups[rng.integers(len(groups), size=len(groups))])["kappa"]
            for _ in range(bootstrap)
        ]
    )
    for name, blocks in [
        ("phase_scramble", permute_residuals(test_blocks, seed)),
        ("time_reverse", permute_residuals(test_blocks, reverse=True)),
    ]:
        null = fit_covariance(np.array([cov_stats(b, dt) for b in blocks]))
        null["radial_ar"] = radial_ar(blocks, dt)
        if name == "phase_scramble":
            null["events"] = event_curves(fit_blocks, blocks, dt, 40, seed)
        report[name] = null
    return report
