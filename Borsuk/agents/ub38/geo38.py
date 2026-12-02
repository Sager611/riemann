#!/usr/bin/env python3
"""geo38.py (agent ub38): contact configurations for four contacts (in H = e4-perp)."""
import numpy as np
def reg_tet(r):
    s = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
    return np.hstack([s * np.sqrt(r), np.zeros((4, 1))])
def short_vertex(r):
    h = np.sqrt(r - 1 / 3)
    t = np.array([[1, 0, 0], [-0.5, np.sqrt(3) / 2, 0], [-0.5, -np.sqrt(3) / 2, 0]]) / np.sqrt(3)
    q = t - np.array([0, 0, h])
    nrm = np.cross(q[0], q[1]); nrm /= np.linalg.norm(nrm)
    q4 = q[2] - 2 * (q[2] @ nrm) * nrm
    return np.hstack([np.vstack([q, q4]), np.zeros((4, 1))])
def weights(P):
    m = len(P); return np.linalg.lstsq(np.vstack([P.T, np.ones(m)]), np.r_[np.zeros(P.shape[1]), 1], rcond=None)[0]
def partner_sphere(P, a, r, NS, rng):
    R = np.sqrt(r); c = (2 * r - 1) / (2 * r); pa = P[a] / R
    W = rng.normal(size=(NS, P.shape[1])); W -= np.outer(W @ pa, pa); W /= np.linalg.norm(W, axis=1, keepdims=True)
    Y = R * (c * pa + np.sqrt(1 - c * c) * W)
    ok = np.all(((Y[:, None] - P[None]) ** 2).sum(-1) <= 1 + 1e-12, 1)
    return Y[ok]

