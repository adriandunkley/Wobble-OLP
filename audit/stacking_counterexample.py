"""Reproduce the within-star stacking leak using the frozen OLP implementation.

Run from a working copy of the original research archive:
    PYTHONPATH=code python audit/stacking_counterexample.py

This diagnostic is expected to demonstrate the defect in the frozen version;
a corrected version must instead keep the held-out prediction invariant.
"""
import numpy as np
from olp import stacked_smoother

S = np.array([[0., 0., 1., 0.], [0., 0., 0., 1.],
              [1., 0., 0., 0.], [0., 1., 0., 0.]])
groups = np.array([0, 0, 1, 1])
weights = np.ones(4)

def predict(r):
    fitted, _ = stacked_smoother(r, [S], weights, groups)
    return float((fitted @ r)[0]), float(fitted[0, 0])

if __name__ == "__main__":
    a, da = predict(np.array([1., 1., 1., 1.]))
    b, db = predict(np.array([3., 1., 1., 1.]))
    print(f"held-out prediction before={a:.6f}; after={b:.6f}")
    print(f"direct self-weights: {da:.6f}, {db:.6f}")
    assert np.isclose(da, 0.) and np.isclose(db, 0.)
    if not np.isclose(a, b):
        raise SystemExit("FAIL: held-out outcome changes its own prediction")
    print("PASS: held-out prediction invariant for this example")
