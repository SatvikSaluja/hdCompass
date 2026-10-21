import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d

from hdcompass.benchmark import save_json
from hdcompass.datasets import load_dandi000939, load_mouse32
from hdcompass.decode import SIGMA_GRID, transition_kernel
from hdcompass.stability.data import Block, FeatureMap, make_blocks, thin_states
from hdcompass.stability.estimators import (
    angular_analysis,
    ci,
    cov_stats,
    fit_covariance,
    transverse_analysis,
)
from hdcompass.stability.geometry import TAU, ClosedCurve, basis, learn_geometry, wrapdiff

out = Path("experiments/stability")
cases = dict(
    ring=(2, 1, 0, 0, 0.5),
    slow=(0.5, 1, 0, 0, 0.25),
    fast=(6, 1, 0, 0, 0.86),
    free=(0, 1, 0, 0, 0.08),
    external=(None, 1, 0, 0, 0),
    drift=(2, 1, 0.7, 0, 0.5),
    pinned=(2, 1, 0, 2, 0.5),
    noise=(2, 2, 0, 0, 0.8),
    gain=(2, 1, 0, 0, 0.5),
    retuned=(2, 1, 0, 0, 0.5),
)


def simulate(case, seed):
    k, s, w, p, q = cases[case]
    rng = np.random.default_rng(seed)
    obs = np.random.default_rng(seed + 100)
    pref = np.arange(32) * TAU / 32
    blocks = []
    for i in range(50):
        role = ["manifold"] * 3 + ["fit", "test"]
        t = rng.uniform(0, TAU)
        z = np.zeros(2)
        path = []
        for _j in range(200):
            t = (t + 0.1 * (w - p * np.sin(4 * t)) + s * np.sqrt(0.1) * rng.normal()) % TAU
            a = np.exp(-0.1 * (k or 0))
            z = a * z + q * np.sqrt((1 - a * a) / (2 * k) if k else 0.1) * rng.normal(size=2)
            path.append([t, *z])
        t, u, v = np.array(path).T
        shift = 0.6 * np.sin(3 * pref) if case == "retuned" and i % 5 >= 3 else 0
        rate = (
            35
            + 22 * np.cos(t[:, None] - pref - shift)
            + 14 * (u[:, None] * np.cos(2 * pref) + v[:, None] * np.sin(2 * pref))
        )
        if case == "gain" and i % 5 >= 3:
            rate *= 0.45
        blocks.append(
            Block(
                np.arange(200) * 0.1 + i * 20,
                obs.poisson(0.1 * rate.clip(0.1)),
                "wake",
                role[i % 5],
                i,
                dict(theta=t, residual=np.c_[u, v]),
            )
        )
    return blocks


def forecast(fit, test, curve, tc, dt, angular):
    grid = (np.arange(60) + 0.5) * TAU / 60
    mats = np.array(
        [
            transition_kernel(60, dt, s)[(np.arange(60)[None, :] - np.arange(60)[:, None]) % 60]
            for s in SIGMA_GRID
        ]
    )

    def filt(b):
        ll = b["counts"] @ np.log(tc) - tc.sum(0)
        e = np.exp(ll - ll.max(1, keepdims=True))
        prior = np.full((12, 60), 1 / 60)
        score = np.zeros(12)
        pred = []
        for row in e:
            f = prior * row
            c = f.sum(1)
            score += np.log(c)
            prior = np.einsum("ij,ijk->ik", f / c[:, None], mats)
            pred.append(prior)
        return score, np.array(pred)

    ix = np.argmax(sum(filt(b)[0] for b in fit))
    tr = fit_covariance([cov_stats(b, dt) for b in fit])
    alpha = np.exp(-dt * tr["kappa"])
    shrink = alpha * tr["dynamic_fraction"]
    errors = []
    for b in test:
        theta = b["theta"][:-1]
        mu = theta + dt * basis(theta, 2) @ angular["fit_drift_coef"]
        weights = np.repeat(
            np.exp(
                -0.5 * np.arange(1, curve.harmonics + 1) ** 2 * dt * angular["fit_variance_rate"]
            ),
            2,
        )
        base = (basis(mu, curve.harmonics) * np.r_[1, weights]) @ curve.coef
        r = b["residual"][:-1]
        preds = [
            base + shrink * r,
            base + r,
            base,
            base + tr["dynamic_fraction"] * r,
            filt(b)[1][:-1, ix] @ curve.at(grid),
        ]
        errors.append([np.mean((b["x"][1:] - pred) ** 2) for pred in preds])
    errors = np.array(errors)
    boot = errors[np.random.default_rng(0).integers(len(test), size=(200, len(test)))].mean(1)
    return dict(
        hmm_sigma=SIGMA_GRID[ix],
        fit_k=tr["kappa"],
        shrink=shrink,
        mse=dict(
            zip(["joint", "walk", "white", "attenuated_walk", "hmm"], errors.mean(0), strict=True)
        ),
        mse_ci=ci(boot),
        joint_minus_white_ci=ci(boot[:, 0] - boot[:, 2]),
    )


def local(fit, test, dt):
    _, _, vt = np.linalg.svd(np.vstack([b["residual"] for b in fit]), full_matrices=False)
    y = np.vstack([np.c_[b["theta"], b["residual"] @ vt[:3].T][:-1] for b in test])
    d = np.vstack([np.diff(np.c_[b["theta"], b["residual"] @ vt[:3].T], axis=0) for b in test])
    d[:, 0] = wrapdiff(d[:, 0])
    rows = []
    for t in np.arange(12) * TAU / 12:
        x = y.copy()
        x[:, 0] = wrapdiff(x[:, 0] - t)
        m = abs(x[:, 0]) < np.pi / 6
        if m.sum() < 40:
            continue
        j = np.linalg.lstsq(np.c_[np.ones(m.sum()), x[m]], d[m] / dt, rcond=None)[0][1:].T
        rows.append(dict(theta=t, n=m.sum(), J=j, eigen_real=np.linalg.eigvals(j).real))
    return rows


def run(blocks, dt=0.1, smooth=0, pcs=10, harmonics=3, adapt=False, small=False):
    fm = FeatureMap.fit(blocks, dt, smooth)

    def select(state, role):
        return [b for b in blocks if b.state == state and b.role == role]

    train = select("wake", "manifold")
    x = np.vstack([fm.transform(b)[1] for b in train])
    pca, curves, info = learn_geometry(x, pcs, harmonics)
    info["units"] = fm.keep

    def counts(b):
        n = (len(b.t) - len(fm.raw(b)[0])) // 2
        return b.counts[n:-n, fm.keep]

    for name, curve in curves.items():
        if small and name == "pca":
            continue
        info[name] = {}
        theta = curve.project(x if name == "full" else pca.transform(x))["theta"]
        idx = (theta * 60 / TAU).astype(int) % 60
        sums = np.zeros((60, len(fm.keep)))
        np.add.at(sums, idx, np.vstack([counts(b) for b in train]))
        tc = (
            gaussian_filter1d(sums, 2, axis=0, mode="wrap")
            / gaussian_filter1d(np.bincount(idx, minlength=60).astype(float), 2, mode="wrap")[
                :, None
            ].clip(1e-9)
        ).T.clip(0.05 * dt)
        for st in ("wake", "rem", "sws"):
            if not select(st, "test") or not select(st, "fit"):
                continue

            def project(role, c, st=st, name=name):
                result = []
                for b in select(st, role):
                    xx = fm.transform(b)[1]
                    if name == "pca":
                        xx = pca.transform(xx)
                    result.append(dict(**c.project(xx), x=xx, counts=counts(b)))
                return result

            fit = project("fit", curve)
            c = curve
            if adapt:
                c = ClosedCurve.fit(
                    np.vstack([b["x"] for b in fit]),
                    np.concatenate([b["theta"] for b in fit]),
                    harmonics,
                )
                fit = project("fit", c)
            test = project("test", c)
            n = 40 if small else 200
            a = angular_analysis(fit, test, dt, n)
            tr = transverse_analysis(fit, test, dt, n)
            row = dict(
                angular=a,
                transverse=tr,
                local=local(fit, test, dt),
                projection_error=max(abs(b["along_error"]).max() for b in test),
            )
            if name == "full" and not small:
                row["forecast"] = forecast(fit, test, c, tc, dt, a)
            info[name][st] = row
    return info


def job(item):
    from hdcompass.stability import estimators

    estimators.LAGS = (
        np.array([0.2, 0.4, 0.6, 1.0, 2.0])
        if item[2] == "coarse"
        else np.array([0.1, 0.2, 0.5, 1.0, 2.0])
    )
    name, asset, mode = item
    path = out / mode / (name + ".json")
    if path.exists():
        return
    if mode == "synthetic":
        case, seed = name.split("_")
        blocks = simulate(case, int(seed))
        result = run(blocks)
        oracle = [
            dict(**b.truth, tangent=np.zeros_like(b.truth["residual"]))
            for b in blocks
            if b.role == "test"
        ]
        result["truth"] = cases[case]
        result["oracle"] = fit_covariance([cov_stats(b, 0.1) for b in oracle])
    else:
        s = load_mouse32() if not asset else load_dandi000939(asset)
        dt = {"fine": 0.05, "coarse": 0.2}.get(mode, 0.1)
        blocks = make_blocks(s, dt, 40 if mode == "long" else 20)
        if mode == "thin":
            blocks = thin_states(blocks, dt)[0]
        result = run(
            blocks,
            dt,
            {"smooth": 0.1, "wide": 0.2}.get(mode, 0),
            5 if mode == "pc5" else 10,
            {"h2": 2, "h5": 5}.get(mode, 3),
            mode == "adapt",
            mode not in ("primary", "pc5"),
        )
        result["asset"] = asset
    save_json(result, path)
    print(mode, name, flush=True)


if __name__ == "__main__":
    jobs = []
    for mode in sys.argv[1:]:
        if mode == "synthetic":
            jobs.extend((f"{c}_{i}", None, mode) for c in cases for i in range(4))
        else:
            jobs.append(("Mouse32", None, mode))
            if mode in ("primary", "smooth", "thin", "adapt"):
                rows = json.loads(Path("docs/results/dandi000939/summary.json").read_text())[
                    "sessions"
                ]
                for file in sorted(
                    Path("~/.cache/hdcompass/dandi000939").expanduser().glob("*.npz")
                ):
                    with np.load(file) as z:
                        match = [
                            r
                            for r in rows
                            if r["n_units_total"] == len(z["unit_ids"])
                            and abs(
                                r["durations_s"]["sws"]
                                - sum((z["state_stop"] - z["state_start"])[z["state"] == "nrem"])
                            )
                            < 0.01
                        ]
                    assert len(match) == 1, file
                    jobs.append((match[0]["session"], file.stem, mode))
    with ProcessPoolExecutor(5) as pool:
        list(pool.map(job, jobs, chunksize=1))
