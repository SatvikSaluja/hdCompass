"""Reconstruct plot observations without rewriting experimental outputs."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

from hdcompass.benchmark import jsonable
from hdcompass.datasets import load_mouse32
from hdcompass.decode import forward_backward
from hdcompass.features import bin_counts, population_rates
from hdcompass.manifold import embed, ring_angle
from hdcompass.stability.data import FeatureMap, make_blocks
from hdcompass.stability.geometry import learn_geometry
from hdcompass.topology import FROZEN_DENSITY, density_filter, h1_persistence
from hdcompass.tuning import tuning_from_ring


def read(p):
    return json.loads(Path(p).read_text())


s = load_mouse32()
r = population_rates(s.spikes, s.wake)
sp = s.spikes[list(r.columns)]
report = read("docs/results/mouse32_frozen/report.json")
p = PCA(10, random_state=0)
x = p.fit_transform(r.values)
filtered = density_filter(x, 0.5)
top = h1_persistence(r, **FROZEN_DENSITY)
assert np.isclose(top["ring_score"], report["topology"]["ring_score"], rtol=0.001)
emb = embed(r)
a = ring_angle(emb)
tc = tuning_from_ring(sp, a, s.wake)
xy = emb.values
z = xy - xy.mean(0)
coef = np.linalg.lstsq(np.c_[z, np.ones(len(z))], -(z * z).sum(1), rcond=None)[0]
center = -coef[:2] / 2
idx = np.random.default_rng(3).choice(len(x), 2000, replace=False)


def sample(t):
    return np.asarray(s.angle.values)[np.searchsorted(s.angle.t, t).clip(0, len(s.angle) - 1)]


t, c = bin_counts(sp, s.wake, 0.1)[0]
start = t[0] - 0.05
data = dict(
    ids=list(r.columns),
    raster=[
        (sp[i].t[(sp[i].t >= start) & (sp[i].t < start + 4)] - start).round(4) for i in r.columns
    ],
    counts=c[:40].T,
    pca=x[idx, :3],
    dense=filtered[::5, :3],
    variance=p.explained_variance_ratio_,
    diagram=top["diagram"][:80],
    null=report["topology"]["null"],
    xy=z[idx] - center,
    radius=np.sqrt(center @ center - coef[2]),
    colors=sample(r.t[idx]),
    tc=tc,
    states={},
)
for state, metrics in report["dynamics"].items():
    times, counts = max(bin_counts(sp, getattr(s, state), 0.02), key=lambda b: len(b[0]))
    counts = counts[:2000]
    post, _ = forward_backward(counts, tc, 0.02, metrics["sigma"])
    grid = (np.arange(60) + 0.5) * np.pi / 30

    def decode(prob, grid=grid):
        return np.angle(prob @ np.exp(1j * grid)) % (2 * np.pi)

    cut = slice(100, 400)
    data["states"][state] = dict(
        post=post[cut],
        path=decode(post)[cut],
        counts=counts[cut].T,
        sigma=metrics["sigma"],
        start=times[100],
    )
    if state == "wake":
        ind, _ = forward_backward(counts, tc, 0.02, np.inf)
        tf = report["decode_wake_validation"]["align"]
        ref = sample(times[: len(counts)])
        estimates = [decode(post), decode(ind)]
        data.update(
            reference=ref[cut],
            ind=estimates[1][cut],
            tf=tf,
            errors=[
                np.histogram(
                    abs(np.angle(np.exp(1j * (v * tf["sign"] + tf["offset"] - ref)))),
                    bins=18,
                    range=(0, np.pi),
                )[0]
                for v in estimates
            ],
        )
blocks = make_blocks(s)
fm = FeatureMap.fit(blocks, 0.1)


def part(role):
    return np.vstack([fm.transform(b)[1] for b in blocks if b.state == "wake" and b.role == role])


pc, curves, _ = learn_geometry(part("manifold"))
curve = curves["full"]
test = part("test")[:600]
q = curve.project(test)
d = read("experiments/stability/primary/Mouse32.json")
assert list(fm.keep) == d["units"]
data.update(
    cloud=pc.transform(test)[:, :2],
    line=pc.transform(curve.at(np.linspace(0, np.pi * 2, 181)))[:, :2],
    nearest=pc.transform(curve.at(q["theta"]))[:, :2],
    distance=q["distance"],
    events={k: v["transverse"]["events"]["radius_mean"] for k, v in d["full"].items()},
)
cohort = read("docs/results/dandi000939/summary.json")["sessions"]
df = pd.read_csv("experiments/stability/estimates.csv")
df = df[(df["mode"] == "primary") & (df.space == "full")]
data["sessions"] = [
    dict(
        name=b["session"],
        ring=b["is_ring"],
        score=b["ring_score"],
        sigma=[
            b["sigma_" + k] if k != "rem" or b["rem_ok"] else None for k in ["wake", "rem", "sws"]
        ],
        rate=[
            df.loc[(df.session == b["session"]) & (df.state == k), "k"].mean()
            for k in ["wake", "rem", "sws"]
        ],
    )
    for b in cohort
]
data["checks"] = pd.read_csv("experiments/independent/summary.csv").to_dict("records")


def compact(o):
    if isinstance(o, list):
        return [compact(i) for i in o]
    if isinstance(o, dict):
        return {k: compact(i) for k, i in o.items()}
    return round(o, 5) if isinstance(o, float) else o


Path("docs/observations.js").write_text(
    "const D=" + json.dumps(compact(jsonable(data)), allow_nan=False, separators=(",", ":")) + ";"
)
