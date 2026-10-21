"""Training-only features and explicit, isolated temporal blocks."""

from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter1d


@dataclass
class Block:
    t: np.ndarray
    counts: np.ndarray
    state: str
    role: str
    id: int
    truth: dict | None = None


def make_blocks(session, dt=0.1, seconds=20.0):
    """Count within blocks; never bridge gaps or roles. No cell selection yet."""
    trains = [session.spikes[k].t for k in session.spikes.keys()]
    out = []
    for state in ("wake", "rem", "sws"):
        ep = getattr(session, state)
        j = 0
        for start, end in zip(ep.start, ep.end, strict=True):
            for s in np.arange(start, end, seconds):
                e = min(s + seconds, end)
                n = int(np.floor((e - s) / dt + 1e-7))
                if n * dt < 5:
                    continue
                edges = s + np.arange(n + 1) * dt
                c = np.stack([np.diff(np.searchsorted(st, edges)) for st in trains], axis=1)
                role = ("manifold", "manifold", "manifold", "fit", "test")[j % 5]
                out.append(Block(edges[:-1] + dt / 2, c, state, role, len(out)))
                j += 1
    return out


@dataclass
class FeatureMap:
    keep: np.ndarray
    mean: np.ndarray
    sd: np.ndarray
    dt: float
    smooth: float
    guard: float = 0.5

    @classmethod
    def fit(cls, blocks, dt, smooth=0.0, guard=0.5):
        train = [b for b in blocks if b.state == "wake" and b.role == "manifold"]
        if not train:
            raise ValueError("No wake manifold-training blocks")
        counts = np.concatenate([b.counts for b in train])
        keep = np.flatnonzero(counts.mean(axis=0) / dt >= 1.0)
        if len(keep) < 4:
            raise ValueError("Fewer than four training-selected neurons")
        obj = cls(keep, np.zeros(len(keep)), np.ones(len(keep)), dt, smooth, guard)
        vals = np.concatenate([obj.raw(b)[1] for b in train])
        obj.mean = vals.mean(axis=0)
        sd = vals.std(axis=0)
        obj.sd = np.where(sd > 1e-8, sd, 1.0)
        return obj

    def raw(self, block):
        x = np.sqrt(block.counts[:, self.keep].astype(float))
        if self.smooth > 0:
            x = gaussian_filter1d(x, self.smooth / self.dt, axis=0, mode="nearest", truncate=3)
        guard = max(self.guard, 3 * self.smooth)
        n = int(np.ceil(guard / self.dt))
        if len(x) <= 2 * n:
            raise ValueError("Block shorter than edge guard")
        return block.t[n:-n], x[n:-n]

    def transform(self, block):
        t, x = self.raw(block)
        return t, (x - self.mean) / self.sd


def thin_states(blocks, dt, seed=123):
    """Match mean per-cell rates by thinning to the minimum across states.

    Probabilities use manifold/fit blocks only, never test counts. This loses information
    and is a sensitivity check, not a correction proving equivalent observation noise.
    """
    rng = np.random.default_rng(seed)
    rates = {}
    for state in ("wake", "rem", "sws"):
        c = [b.counts for b in blocks if b.state == state and b.role != "test"]
        if c:
            rates[state] = np.concatenate(c).mean(axis=0) / dt
    target = np.min(list(rates.values()), axis=0)
    result = []
    for b in blocks:
        p = np.minimum(target / np.maximum(rates[b.state], 1e-9), 1)
        result.append(Block(b.t, rng.binomial(b.counts, p), b.state, b.role, b.id, b.truth))
    return result, rates
