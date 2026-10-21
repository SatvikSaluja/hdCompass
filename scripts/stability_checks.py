"""Independent phase calibration and a fourth harmonic check of fourfold pinning."""

import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from run_stability import cases, out, simulate

from hdcompass.benchmark import save_json
from hdcompass.datasets import load_dandi000939, load_mouse32
from hdcompass.stability.data import FeatureMap, make_blocks
from hdcompass.stability.geometry import basis, learn_geometry, wrapdiff


def check(file):
    syn = file.parent.name == "synthetic"
    if syn:
        case, seed = file.stem.split("_")
        blocks = simulate(case, int(seed))
    else:
        asset = json.loads(file.read_text())["asset"]
        s = load_dandi000939(asset) if asset else load_mouse32()
        blocks = make_blocks(s)
    fm = FeatureMap.fit(blocks, 0.1)

    def part(role):
        xs = []
        ys = []
        for b in blocks:
            if b.role != role or b.state != "wake":
                continue
            t, x = fm.transform(b)
            if syn:
                y = b.truth["theta"][5:-5]
            else:
                i = np.searchsorted(np.asarray(s.angle.t), t).clip(1, len(s.angle) - 1)
                i -= abs(np.asarray(s.angle.t)[i - 1] - t) < abs(np.asarray(s.angle.t)[i] - t)
                y = np.where(
                    abs(np.asarray(s.angle.t)[i] - t) < 0.05, np.asarray(s.angle.values)[i], np.nan
                )
            xs.append(x)
            ys.append(y)
        return xs, ys

    xs, ys = part("manifold")
    x = np.vstack(xs)
    c = learn_geometry(x)[1]["full"]
    a = c.project(x)["theta"]
    y = np.concatenate(ys)
    z = [np.nanmean(np.exp(1j * (y - sign * a))) for sign in [1, -1]]
    j = np.argmax(np.abs(z))

    def aligned(x):
        return (1 - 2 * j) * c.project(x)["theta"] + np.angle(z[j])

    xs, ys = part("test")
    ts = [aligned(x) for x in xs]

    def fit(t):
        x = np.vstack([basis(v[:-1], 4) for v in t])
        d = np.concatenate([wrapdiff(v[1:] - v[:-1]) for v in t])
        return np.linalg.lstsq(x, d / 0.1, rcond=None)[0]

    r = dict(
        mae=np.nanmean(abs(wrapdiff(np.concatenate(ts) - np.concatenate(ys)))),
        matched=np.isfinite(np.concatenate(ys)).sum(),
        coef=fit(ts),
    )
    if syn:
        r.update(oracle=fit(ys), truth=cases[case])
    return file.stem, r


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as pool:
        save_json(
            dict(
                pool.map(
                    check,
                    sorted((out / "synthetic").glob("*.json"))
                    + sorted((out / "primary").glob("*.json")),
                )
            ),
            out / "calibration.json",
        )
