"""Phase III. Run from repository root, limiting BLAS threads to one per worker."""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import lfilter
from sklearn.manifold import Isomap

from hdcompass.benchmark import save_json
from hdcompass.datasets import load_dandi000939, load_mouse32
from hdcompass.stability.data import Block, make_blocks
from hdcompass.stability.geometry import TAU, ClosedCurve, basis, wrapdiff

ROOT = Path("experiments/phase3")
CASES = [
    "external",
    "walk",
    "gain",
    "bursts",
    "retune",
    "pin",
    "ou30",
    "ou70",
    "ou150",
    "ou500",
    "replay150",
]
GRID = np.arange(120) * TAU / 120
H = np.array([0.2, 0.4, 0.6, 1.0])


def simulate(case, seed):
    rng = np.random.default_rng(seed)
    obs = np.random.default_rng(seed + 444)
    pref = np.arange(32) * TAU / 32
    blocks = []
    for i in range(30):
        role = ["manifold", "fit", "test"][i % 3]
        n = 2000
        theta = rng.uniform(0, TAU) + np.cumsum(0.1 * rng.normal(size=n))
        if case == "pin":
            inc = np.diff(theta)
            for j in range(1, n):
                theta[j] = theta[j - 1] + inc[j - 1] - 0.02 * np.sin(4 * theta[j - 1])
        dev = rng.normal(size=(n, 2))
        g = lfilter([0.3], [1, -0.95], rng.normal(size=n))
        rate = 18 + 13 * np.cos(theta[:, None] - pref)
        if case.startswith(("ou", "replay")):
            tau = float(case.lstrip("oureplay")) / 1000
            a = np.exp(-0.01 / tau)
            z = lfilter([np.sqrt(1 - a * a)], [1, -a], dev, axis=0)
            rate += 4 * z @ np.array([np.cos(2 * pref), np.sin(2 * pref)])
        if case == "walk":
            rate += 0.075 * dev.cumsum(0) @ np.array([np.cos(2 * pref), np.sin(2 * pref)])
        if case == "gain":
            rate *= np.exp(0.4 * g[:, None])
        if case == "bursts":
            rate *= np.where(g[:, None] < -0.6, 0.05, np.where(g[:, None] > 1, 2, 1))
        if case == "retune" and role != "manifold":
            rate = 12 + 9 * np.cos(theta[:, None] - pref - 0.7 * np.sin(3 * pref))
        blocks.append(
            Block(
                np.arange(n) * 0.01 + 0.005 + i * 20,
                obs.poisson(0.01 * rate.clip(0.1)),
                "wake",
                role,
                i,
                theta,
            )
        )
    return blocks


def gather(bs, m):
    def agg(b):
        x = b.counts[: len(b.t) // m * m]
        return x.reshape(-1, m, x.shape[1]).sum(1)

    return [agg(b) for b in bs]


def indices(x, points):
    return np.argmin(np.sum(points**2, 1) - 2 * x @ points.T, 1)


def moments(e, lags):
    return np.array(
        [[np.mean(b * b) if not h else np.mean(b[:-h] * b[h:]) for h in lags] for b in e]
    )


def models(c, lag):
    # Exact constrained profile over A>=0, B>=0, A+B<=C0.
    v = max(c[0], 1e-12)
    y = c[1:] / v
    k = np.geomspace(0.05, 100, 100)
    x = np.exp(-k[:, None] * lag)
    dx = x - x.mean(1, keepdims=True)
    a = (dx @ y) / (dx**2).sum(1).clip(1e-20)
    b = y.mean() - a * x.mean(1)
    edge = ((x - 1) @ (y - 1) / ((x - 1) ** 2).sum(1)).clip(0, 1)
    aa = np.stack([a, np.zeros_like(a), ((x @ y) / (x * x).sum(1).clip(1e-20)).clip(0, 1), edge])
    bb = np.stack([b, np.full_like(b, y.mean().clip(0, 1)), np.zeros_like(b), 1 - edge])
    loss = ((aa[:, :, None] * x + bb[:, :, None] - y) ** 2).sum(2)
    loss[(aa < 0) | (bb < 0) | (aa + bb > 1 + 1e-10)] = np.inf
    i, j = np.unravel_index(loss.argmin(), loss.shape)
    return k[j], aa[i, j], bb[i, j]


def compare(fit, test, dt):
    h = np.unique(np.rint(np.r_[dt, 2 * dt, H] / dt).astype(int))
    lag = h * dt
    c = moments(fit, [0, *h]).mean(0)
    k, a, b = models(c, lag)
    # Independently estimate observation variance of a free walk via adjacent increments.
    dif = [np.diff(x, axis=0) for x in fit]
    noise = -np.mean([np.mean(x[:-1] * x[1:]) for x in dif])
    walk = (1 - noise / max(c[0], 1e-12)).clip(0, 1)
    weights = np.array(
        [
            a * np.exp(-k * lag) + b,
            a * np.exp(-k * lag),
            np.zeros_like(lag),
            np.full_like(lag, (c[1:].mean() / max(c[0], 1e-12)).clip(0, 1)),
            np.full_like(lag, walk),
        ]
    )
    mse = []
    for x in test:
        mse.append(
            np.array(
                [
                    np.mean(x[step:] ** 2)
                    - 2 * w * np.mean(x[step:] * x[:-step])
                    + w * w * np.mean(x[:-step] ** 2)
                    for step, w in zip(h, weights.T, strict=True)
                ]
            )
        )
    mse = np.array(mse)
    rng = np.random.default_rng(42)
    boot = mse[rng.integers(len(test), size=(300, len(test)))].mean(1)
    stats = moments(test, [0, *h])
    pars = np.array(
        [models(row, lag) for row in stats[rng.integers(len(test), size=(100, len(test)))].mean(1)]
    )
    diff = boot[:, :, 0, None] - boot[:, :, 2:]
    return dict(
        lag=lag,
        train=[k, a, b],
        test=models(stats.mean(0), lag),
        ci=np.quantile(pars, [0.025, 0.975], axis=0),
        mse=mse.mean(0),
        delta_ci=np.quantile(diff, [0.025, 0.975], axis=0),
        wins=bool(len(test) >= 5 and np.all(np.quantile(diff.mean(1), 0.975, axis=0) < 0)),
    )


def split(fit, test, pref, points=None):
    # Learn the most shared shape direction exclusively on fit blocks.
    result = []
    for seed in range(3):
        rng = np.random.default_rng(seed)
        order = np.argsort(pref)
        for j in range(0, len(order) - 1, 2):
            if rng.random() < 0.5:
                order[j : j + 2] = order[j : j + 2][::-1]
        i, j = order[::2], order[1::2]
        if points is not None:
            converted = []
            for block in fit + test:
                e = np.zeros_like(block)
                for side in (i, j):
                    f = points[:, side]
                    f = f[indices(block[:, side], f)]
                    gain = ((block[:, side] * f).sum(1) / (f * f).sum(1).clip(1e-6)).clip(0, 4)
                    e[:, side] = block[:, side] - gain[:, None] * f
                converted.append(e)
            ft, tt = converted[: len(fit)], converted[len(fit) :]
        else:
            ft, tt = fit, test
        x = np.vstack(ft)
        mu = x.mean(0)
        x = x - mu
        u, _, v = np.linalg.svd(x[:, i].T @ x[:, j], full_matrices=False)
        for left, right, w, z in [(i, j, u[:, 0], v[0]), (j, i, v[0], u[:, 0])]:

            def scores(x, left=left, right=right, w=w, z=z, mu=mu):
                return (x[:, left] - mu[left]) @ w, (x[:, right] - mu[right]) @ z

            tr, _ = scores(x + mu)
            cutoff = np.quantile(abs(tr), 0.9)
            events = []
            for block in tt:
                a, b = scores(block)
                last = -40
                for h in range(20, len(a) - 20):
                    if h - last >= 40 and abs(a[h - 1]) <= cutoff < abs(a[h]):
                        events.append(np.sign(a[h]) * b[h - 20 : h + 21])
                        last = h
            if events:
                result.append(dict(n=len(events), trace=np.mean(events, 0)))
    return result


def flow(x, theta, blocks):
    # Train on geometry blocks only and average forward steps in occupied bins.
    iso = Isomap(n_components=3, n_neighbors=15).fit(x)
    y = iso.embedding_
    curve = ClosedCurve.fit(y, theta)
    out = {}
    for dim, n in [(2, 30), (3, 20)]:
        lo = y[:, :dim].min(0)
        scale = np.ptp(y[:, :dim], 0) / n
        points = curve.at(GRID)[:, :dim]
        count = np.zeros(n**dim)
        total = np.zeros((len(count), dim))
        for r in blocks:
            q = iso.transform(r)[:, :dim]
            idx = np.floor((q[:-1] - lo) / scale).astype(int)
            valid = ((idx >= 0) & (idx < n)).all(1)
            flat = np.ravel_multi_index(idx[valid].T, (n,) * dim)
            np.add.at(count, flat, 1)
            np.add.at(total, flat, np.diff(q, axis=0)[valid] * 10)
        ok = count >= 3
        centers = lo + (np.array(np.unravel_index(np.where(ok)[0], (n,) * dim)).T + 0.5) * scale
        vel = total[ok] / count[ok, None]
        direction = points[indices(centers, points)] - centers
        dist = np.linalg.norm(direction, axis=1)
        radial = np.sum(vel * direction, 1) / dist.clip(1e-10)
        out[dim] = dict(
            center=centers,
            velocity=vel,
            count=count[ok],
            distance=dist,
            inward=radial,
            other=np.sqrt((np.sum(vel**2, 1) - radial**2).clip(0) / (dim - 1)),
        )
    return out


def analyze(bs, angle=None, offset=0):
    def subset(state, role):
        group = [b for b in bs if b.state == state and b.role == role and len(b.t) >= 500]
        return [group[i] for i in np.linspace(0, len(group) - 1, min(20, len(group)), dtype=int)]

    train = subset("wake", "manifold")
    if offset:
        train = [
            train[i] for i in np.random.default_rng(offset).integers(len(train), size=len(train))
        ]
    counts = np.vstack(gather(train, 10))
    keep = counts.mean(0) >= 0.1
    sm = np.vstack([gaussian_filter1d(np.sqrt(b[:, keep]), 1, axis=0) for b in gather(train, 10)])
    sm_mu, sm_sd = sm.mean(0), sm.std(0).clip(0.01)
    sm = (sm - sm.mean(0)) / sm.std(0).clip(0.01)
    idx = np.random.default_rng(offset).choice(len(sm), min(550, len(sm)), replace=False)
    x = sm[idx]
    iso = Isomap(n_components=2, n_neighbors=15).fit(x)
    xy = iso.embedding_
    center = (
        -np.linalg.lstsq(np.c_[xy, np.ones(len(xy))], np.sum(xy * xy, 1), rcond=None)[0][:2] / 2
    )
    theta = np.mod(np.arctan2(*(xy - center).T[::-1]), TAU)
    result = {}
    for m in [10] if offset else [10, 2, 5, 20]:
        dt = m * 0.01
        xx = np.sqrt(np.vstack(gather(train, m))[:, keep])
        mu = xx.mean(0)
        sd = xx.std(0).clip(0.01)
        # Reassign training times across resolutions within each block.
        raw = []
        for t, b in zip(train, gather(train, m), strict=True):
            xx = np.sqrt(b[:, keep])
            raw.append(
                xx[
                    np.minimum(
                        ((np.arange(len(t.t) // 10) + 0.5) * 10 / m).astype(int), len(xx) - 1
                    )
                ]
            )
        curve = ClosedCurve.fit((np.vstack(raw)[idx] - mu) / sd, theta)
        points = curve.at(GRID)
        pref = np.argmax(points, 0)
        _, _, vt = np.linalg.svd((np.vstack(raw) - mu) / sd, full_matrices=False)
        for st in ("wake", "rem", "sws"):
            fit = subset(st, "fit")
            test = subset(st, "test")
            if not fit or not test:
                continue
            allb = fit + test
            n = len(fit)
            obs = [(np.sqrt(b[:, keep]) - mu) / sd for b in gather(allb, m)]
            ix = [indices(b, points) for b in obs]
            angles = [GRID[i] for i in ix]
            resid = [b - points[i] for b, i in zip(obs, ix, strict=True)]
            gains = [
                (np.sum(b * points[i], 1) / np.sum(points[i] ** 2, 1).clip(1e-6)).clip(0, 4)
                for b, i in zip(obs, ix, strict=True)
            ]
            shape = [b - g[:, None] * points[i] for b, g, i in zip(obs, gains, ix, strict=True)]
            record = dict(
                n=len(test),
                raw=compare(resid[:n], resid[n:], dt),
                shape=compare(shape[:n], shape[n:], dt),
            )
            if m == 10:
                if offset:
                    record["independent"] = split(obs[:n], obs[n:], pref, points)
                    result[st] = record
                    continue
                record["split"] = split(shape[:n], shape[n:], pref)
                for dim in [2, 10]:
                    pc = vt[:dim].T
                    pp = points @ pc
                    rs = [b @ pc - pp[indices(b @ pc, pp)] for b in obs]
                    record["pc" + str(dim)] = compare(rs[:n], rs[n:], dt)
                smtest = [
                    (gaussian_filter1d(np.sqrt(b[:, keep]), 1, axis=0) - sm_mu) / sm_sd
                    for b in gather(test, m)
                ]
                record["flow"] = flow(x, theta, smtest)
                if angle is not None and st == "wake":
                    turns = []
                    for b, a in zip(test, angles[n:], strict=True):
                        t = b.t[5::10][: len(a)]
                        j = np.searchsorted(angle[0], t).clip(1, len(angle[0]) - 1)
                        j -= abs(angle[0][j - 1] - t) < abs(angle[0][j] - t)
                        valid = abs(angle[0][j] - t) < 0.05
                        speed = abs(wrapdiff(np.diff(angle[1][j]))) / dt
                        turns.extend(np.c_[speed, wrapdiff(np.diff(a))][valid[:-1] & valid[1:]])
                    turns = np.array(turns)
                    record["turns"] = [
                        [int(mask.sum()), np.mean(turns[mask, 1] ** 2)]
                        for mask in [turns[:, 0] < 0.3, turns[:, 0] >= 0.3]
                    ]
            lags = np.unique(
                np.rint(np.r_[np.arange(1, round(0.2 / dt) + 1) * dt, H] / dt).astype(int)
            )

            def moments_angle(a, lags=lags):
                return [
                    [
                        np.mean(d * d),
                        np.cos(d).mean(),
                        np.sin(d).mean(),
                        np.cos(2 * d).mean(),
                        np.sin(2 * d).mean(),
                    ]
                    for h in lags
                    for d in [wrapdiff(a[h:] - a[:-h])]
                ]

            values = np.mean([moments_angle(a) for a in angles[n:]], 0)
            record.update(lags=lags * dt, angular=values)

            def design(arr):
                return np.vstack([basis(a[:-1], 4) for a in arr]), np.concatenate(
                    [wrapdiff(np.diff(a)) for a in arr]
                )

            u, d = design(angles[:n])
            v, e = design(angles[n:])
            record["drift_errors"] = [
                np.mean(wrapdiff(e - v[:, :j] @ np.linalg.lstsq(u[:, :j], d, rcond=None)[0]) ** 2)
                for j in [0, 1, 5, 9]
            ]
            result.setdefault(st, {})[m] = record
    return result


def job(name):
    repeat = name.startswith("repeat-")
    name = name.removeprefix("repeat-")
    file = (ROOT / "repeat" if repeat else ROOT) / (name + ".json")
    if file.exists():
        return
    if name.startswith("sim-"):
        _, case, seed = name.split("-")
        blocks = simulate(case, int(seed))
        r = analyze(blocks) if not repeat else None
    else:
        asset = json.loads((Path("experiments/stability/primary") / (name + ".json")).read_text())[
            "asset"
        ]
        s = load_dandi000939(asset) if asset else load_mouse32()
        blocks = make_blocks(s, 0.01)
        r = None if repeat else analyze(blocks, (np.asarray(s.angle.t), np.asarray(s.angle.values)))
    if repeat:
        r = [analyze(blocks, offset=i) for i in range(1, 4)]
    save_json(r, file)
    print(name, flush=True)


if __name__ == "__main__":
    names = (
        [f"sim-{c}-{i}" for i in range(6) for c in CASES]
        if sys.argv[1] == "sim"
        else sorted(p.stem for p in Path("experiments/stability/primary").glob("*.json"))
    )
    if sys.argv[1] == "repeat":
        names = ["repeat-" + p.stem for p in sorted(ROOT.glob("*.json"))]
    with ProcessPoolExecutor(5) as pool:
        list(pool.map(job, names))
