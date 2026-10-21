"""Condition on total spikes. Refit a state-specific profile on separate fit blocks."""

import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from phase3 import (
    GRID,
    ROOT,
    compare,
    gather,
    load_dandi000939,
    load_mouse32,
    make_blocks,
    simulate,
    wrapdiff,
)
from scipy.ndimage import gaussian_filter1d
from sklearn.manifold import Isomap

from hdcompass.benchmark import save_json
from hdcompass.stability.geometry import ClosedCurve


def profile(counts, theta):
    rates = ClosedCurve.fit(counts, theta).at(GRID).clip(0.005)
    return rates / rates.sum(1, keepdims=True)


def scores(seqs):
    def pairs(arr):
        steps = [wrapdiff(np.diff(x)) for x in arr]
        return np.concatenate([s[:-1] for s in steps]), np.concatenate([s[1:] for s in steps])

    a, b = pairs(seqs[0])
    c, d = pairs(seqs[1])

    def ll(x, mu, v):
        return np.log(
            np.sum(
                np.exp(-0.5 * (x[:, None] - mu[:, None] + 2 * np.pi * np.arange(-3, 4)) ** 2 / v), 1
            )
            / np.sqrt(2 * np.pi * v)
            + 1e-250
        )

    ans = {}
    for model in ["gaussian", "jump", "persistent"]:
        rho = (a @ b / max(a @ a, 1e-10)).clip(0, 1) if model == "persistent" else 0
        grid = []
        for var in np.geomspace(0.001, 10, 24):
            logs = ll(b, rho * a, var)
            for jump in [0, 0.05, 0.2, 0.5] if model == "jump" else [0]:
                grid.append(
                    (np.log((1 - jump) * np.exp(logs) + jump / (2 * np.pi)).mean(), var, jump)
                )
        _, var, jump = max(grid)
        ans[model] = [
            np.log((1 - jump) * np.exp(ll(d, rho * c, var)) + jump / (2 * np.pi)).mean(),
            var,
            jump,
            rho,
        ]
    return ans


def run(p):
    target = ROOT / "gain" / p.name
    if target.exists():
        return
    if p.stem.startswith("sim-"):
        _, case, seed = p.stem.split("-")
        bs = simulate(case, int(seed))
    else:
        asset = json.loads((ROOT.parent / "stability" / "primary" / p.name).read_text())["asset"]
        bs = make_blocks(load_dandi000939(asset) if asset else load_mouse32(), 0.01)

    def select(state, role):
        group = [b for b in bs if b.state == state and b.role == role and len(b.t) >= 500]
        return gather(
            [group[i] for i in np.linspace(0, len(group) - 1, min(20, len(group)), dtype=int)], 10
        )

    train = select("wake", "manifold")
    keep = np.vstack(train).mean(0) >= 0.1
    sm = np.vstack([gaussian_filter1d(np.sqrt(b[:, keep]), 1, axis=0) for b in train])
    x = (sm - sm.mean(0)) / sm.std(0).clip(0.01)
    idx = np.random.default_rng(0).choice(len(x), min(550, len(x)), replace=False)
    xy = Isomap(n_components=2, n_neighbors=15).fit_transform(x[idx])
    center = (
        -np.linalg.lstsq(np.c_[xy, np.ones(len(xy))], np.sum(xy * xy, 1), rcond=None)[0][:2] / 2
    )
    t = np.arctan2(*(xy - center).T[::-1])
    wake = profile(np.vstack(train)[idx][:, keep], t)
    result = {}
    for state in ["wake", "rem", "sws"]:
        fit = select(state, "fit")
        test = select(state, "test")
        if len(fit) < 2 or not test:
            continue
        calib = np.vstack(fit[::2])[:, keep]
        state_tc = profile(calib, GRID[(calib @ np.log(wake).T).argmax(1)])
        n = len(fit[1::2])
        result[state] = {}
        for key, tc in [("fixed", wake), ("adapt", state_tc)]:
            e = []
            angles = []
            for b in fit[1::2] + test:
                y = b[:, keep]
                total = y.sum(1, keepdims=True)
                ix = (y @ np.log(tc).T).argmax(1)
                e.append((y - total * tc[ix]) / np.sqrt(total.clip(1)))
                # Exclude silent windows and never bridge them.
                for a in np.split(
                    np.where(total[:, 0] > 0)[0],
                    np.where(np.diff(np.where(total[:, 0] > 0)[0]) > 1)[0] + 1,
                ):
                    if len(a) >= 4:
                        angles.append((len(e) <= n, GRID[ix[a]]))
            z = compare(e[:n], e[n:], 0.1)
            seq = [[x for flag, x in angles if flag == f] for f in [True, False]]
            if all(seq):
                z["angular"] = scores(seq)
            result[state][key] = z
    save_json(result, target)


if __name__ == "__main__":
    with ProcessPoolExecutor(5) as pool:
        list(pool.map(run, sorted(ROOT.glob("*.json"))))
