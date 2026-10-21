import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from phase3 import models, simulate  # noqa: E402


def test_recover_offset_decay():
    h = np.array([0.1, 0.2, 0.4, 0.6, 1])
    k, a, b = models(np.r_[10, 4 + 2 * np.exp(-3 * h)], h)
    np.testing.assert_allclose([k, a, b], [3, 0.2, 0.4], rtol=0.06)


def test_replay_observational_equivalence():
    for a, b in zip(simulate("ou150", 0), simulate("replay150", 0), strict=True):
        np.testing.assert_array_equal(a.counts, b.counts)
