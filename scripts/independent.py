"""Run the locked Phase III function with substituted input blocks only."""

import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from unittest.mock import patch

import numpy as np
import phase3_gain as frozen
from phase3 import Block, simulate
from scipy.signal import lfilter

ROOT = Path("experiments/independent")
OLD = "external walk gain bursts retune pin ou30 ou70 ou150 ou500".split()
NEW = "quiet global differential switch ou70 ou150 ou500".split()


def generate(case, seed):
    r = np.random.default_rng(seed)
    pref = r.uniform(0, 2 * np.pi, 36)
    width = r.uniform(1, 3, 36)
    peak = r.uniform(16, 45, 36)
    loading = r.choice([-1, 1], 36)
    blocks = []
    for i in range(30):

        def process(tau):
            a = np.exp(-0.01 / tau)
            return lfilter([np.sqrt(1 - a * a)], [1, -a], r.normal(size=2000))

        theta = r.uniform(0, 2 * np.pi) + np.cumsum(0.025 * process(0.18))
        rate = 2 + peak * np.exp(width * (np.cos(theta[:, None] - pref) - 1))
        if case == "global":
            rate *= np.exp(0.45 * process(0.35)[:, None])
        if case == "differential":
            rate *= np.exp(0.35 * process(0.35)[:, None] * loading)
        if case == "switch":
            rate *= 1 + 0.35 * loading * np.where(process(0.6)[:, None] > 0, 1, -1)
        if case.startswith("ou"):
            tau = int(case[2:]) / 1000
            rate *= np.exp(
                0.32
                * (
                    process(tau)[:, None] * np.cos(2 * pref)
                    + process(tau)[:, None] * np.sin(2 * pref)
                )
            )
        counts = r.poisson(rate * 0.01 * r.gamma(2, 0.5, rate.shape))
        blocks.append(
            Block(
                np.arange(2000) * 0.01 + i * 20 + 0.005,
                counts,
                "wake",
                ["manifold", "fit", "test"][i % 3],
                i,
            )
        )
    return blocks


def job(task):
    family, case, seed = task
    if family == "real":
        asset = json.loads((Path("experiments/stability/primary") / (case + ".json")).read_text())[
            "asset"
        ]
        s = frozen.load_dandi000939(asset) if asset else frozen.load_mouse32()
        blocks = frozen.make_blocks(s, 0.01)
        rest = []
        for state in ["wake", "rem", "sws"]:
            for role in ["manifold", "fit", "test"]:
                g = [b for b in blocks if b.state == state and b.role == role and len(b.t) >= 500]
                used = set(np.linspace(0, len(g) - 1, min(20, len(g)), dtype=int))
                rest.extend(b for i, b in enumerate(g) if i not in used)
        blocks = rest
    else:
        blocks = (simulate if family == "old" else generate)(case, seed)
    path = Path(f"sim-{family}_{case.replace(chr(45), chr(95))}-{seed}.json")
    with patch.object(frozen, "ROOT", ROOT), patch.object(frozen, "simulate", lambda *_: blocks):
        frozen.run(path)
    print(path, flush=True)


if __name__ == "__main__":
    jobs = [
        ("real", p.stem, 0) for p in sorted(Path("experiments/stability/primary").glob("*.json"))
    ]
    jobs += [
        (family, c, 10000 + 1000 * j + 100 * i + s)
        for j, (family, cases) in enumerate([("new", NEW), ("old", OLD)])
        for i, c in enumerate(cases)
        for s in range(20)
    ]
    with ProcessPoolExecutor(6) as pool:
        list(pool.map(job, jobs))
