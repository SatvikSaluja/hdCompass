"""Mouse32 20 ms training-block likelihood with wake-only 100 ms curve."""

import numpy as np
from scipy.ndimage import gaussian_filter1d

from hdcompass.benchmark import save_json
from hdcompass.datasets import load_mouse32
from hdcompass.decode import SIGMA_GRID, forward_backward
from hdcompass.stability.data import FeatureMap, make_blocks
from hdcompass.stability.geometry import TAU, learn_geometry

s = load_mouse32()
blocks = make_blocks(s)
fm = FeatureMap.fit(blocks, 0.1)
train = [b for b in blocks if b.state == "wake" and b.role == "manifold"]
x = np.vstack([fm.transform(b)[1] for b in train])
curve = learn_geometry(x)[1]["full"]
i = (curve.project(x)["theta"] * 60 / TAU).astype(int) % 60
tc = np.zeros((60, len(fm.keep)))
np.add.at(tc, i, np.vstack([b.counts[5:-5, fm.keep] for b in train]))
tc = (
    10
    * gaussian_filter1d(tc, 2, axis=0, mode="wrap")
    / gaussian_filter1d(np.bincount(i, minlength=60).astype(float), 2, mode="wrap")[:, None].clip(
        1e-9
    )
).T.clip(0.05)
fine = make_blocks(s, 0.02)
result = {}
for state in ["wake", "rem", "sws"]:
    parts = [b.counts[25:-25, fm.keep] for b in fine if b.state == state and b.role == "fit"]
    reset = np.concatenate([np.arange(len(p)) == 0 for p in parts])
    ll = [forward_backward(np.vstack(parts), tc, 0.02, k, resets=reset)[1] for k in SIGMA_GRID]
    result[state] = dict(sigma=SIGMA_GRID[np.argmax(ll)], ll=ll)
save_json(result, "experiments/stability/mouse20.json")
