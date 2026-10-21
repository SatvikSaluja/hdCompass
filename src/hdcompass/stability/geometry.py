"""Closed Fourier curves in population space, with continuous nearest-point projection."""

from dataclasses import dataclass

import numpy as np
from sklearn.decomposition import PCA
from sklearn.manifold import Isomap

TAU = 2 * np.pi


def wrapdiff(x):
    return np.angle(np.exp(1j * x))


def basis(theta, harmonics=3, derivative=0):
    theta = np.asarray(theta)
    cols = [np.ones_like(theta) if derivative == 0 else np.zeros_like(theta)]
    for j in range(1, harmonics + 1):
        cols += [
            j**derivative * np.cos(j * theta + derivative * np.pi / 2),
            j**derivative * np.sin(j * theta + derivative * np.pi / 2),
        ]
    return np.column_stack(cols)


@dataclass
class ClosedCurve:
    coef: np.ndarray
    harmonics: int

    @classmethod
    def fit(cls, x, theta, harmonics=3):
        b = basis(theta, harmonics)
        bins = np.floor(np.mod(theta, TAU) / TAU * 36).astype(int)
        occupancy = np.bincount(bins, minlength=36)
        weights = 1 / np.maximum(occupancy[bins], 1)
        weights /= weights.mean()
        ridge = np.diag(np.r_[0, np.repeat(np.arange(1, harmonics + 1) ** 4, 2)])
        coef = np.linalg.solve(
            b.T @ (weights[:, None] * b) + 0.01 * ridge, b.T @ (weights[:, None] * x)
        )
        return cls(coef, harmonics)

    def at(self, theta, derivative=0):
        return basis(theta, self.harmonics, derivative) @ self.coef

    def project(self, x, grid_size=360):
        """Global dense search then bounded Newton; reject refinements increasing distance."""
        grid = np.arange(grid_size) * TAU / grid_size
        points = self.at(grid)
        pnorm = (points**2).sum(axis=1)
        angles = []
        for start in range(0, len(x), 2048):
            xx = x[start : start + 2048]
            d = pnorm[None, :] - 2 * xx @ points.T
            angles.append(grid[np.argmin(d, axis=1)])
        theta = np.concatenate(angles)
        initial = theta.copy()
        initial_error = np.sum((x - self.at(theta)) ** 2, axis=1)
        for _ in range(5):
            f, d1, d2 = (self.at(theta, j) for j in range(3))
            g = np.sum((f - x) * d1, axis=1)
            h = np.sum(d1 * d1 + (f - x) * d2, axis=1)
            step = np.clip(g / np.where(h > 1e-8, h, np.inf), -TAU / grid_size, TAU / grid_size)
            theta = np.mod(theta - step, TAU)
        error = np.sum((x - self.at(theta)) ** 2, axis=1)
        theta = np.where(error <= initial_error, theta, initial)
        f, d1 = self.at(theta), self.at(theta, 1)
        tangent = d1 / np.maximum(np.linalg.norm(d1, axis=1, keepdims=True), 1e-12)
        residual = x - f
        along = np.sum(residual * tangent, axis=1)
        normal = residual - along[:, None] * tangent
        return {
            "theta": theta,
            "residual": normal,
            "tangent": tangent,
            "distance": np.linalg.norm(residual, axis=1),
            "along_error": along,
        }


def learn_geometry(train, pcs=10, harmonics=3, seed=0, max_points=1500):
    pca = PCA(min(pcs, train.shape[1]), svd_solver="full").fit(train)
    z = pca.transform(train)
    rng = np.random.default_rng(seed)
    idx = np.sort(rng.choice(len(z), min(max_points, len(z)), replace=False))
    iso = Isomap(n_neighbors=15, n_components=2).fit(z[idx])
    # Only training points participate in the Isomap fit or initialization.
    xy = iso.transform(z)
    xy -= xy.mean(axis=0)
    a = np.column_stack([xy, np.ones(len(xy))])
    center = -np.linalg.lstsq(a, -(xy**2).sum(axis=1), rcond=None)[0][:2] / 2
    theta = np.mod(np.arctan2(xy[:, 1] - center[1], xy[:, 0] - center[0]), TAU)
    curves = {}
    for name, x in [("full", train), ("pca", z)]:
        phase = theta.copy()
        for _ in range(3):
            curve = ClosedCurve.fit(x, phase, harmonics)
            phase = curve.project(x)["theta"]
        curves[name] = curve
    return (
        pca,
        curves,
        {
            "pca_variance_fraction": float(pca.explained_variance_ratio_.sum()),
            "isomap_fit_points": len(idx),
            "training_rows": len(train),
        },
    )


def transport(v, old_tangent, new_tangent):
    """Minimal rotation between tangent frames, applied to normal vectors.

    Near-antipodal frames are excluded rather than assigned arbitrary rotations.
    """
    dot = np.sum(old_tangent * new_tangent, axis=1)
    valid = dot > -0.95
    out = v - (np.sum(v * new_tangent, axis=1) / np.maximum(1 + dot, 0.05))[:, None] * (
        old_tangent + new_tangent
    )
    return out, valid
