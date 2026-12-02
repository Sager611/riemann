"""misc1.py — (a) midpoint concavity of theta_max(a,b) = arccos((a^2+b^2-1)/(2ab)) on [rho0, R];
(b) P(cell of q has a chord of length >= 120 deg through q) = P(union over phi of R_phi).
"""
import numpy as np

from qphi import member, simplex4

R = 1.0 / np.sqrt(3.0)


def thmax(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.degrees(np.arccos(np.clip((a * a + b * b - 1.0) / (2 * a * b), -1, 1)))


def main() -> None:
    rho0 = np.sqrt(1 - 5 * R * R / 9) - 2 * R / 3
    g = np.linspace(rho0, R, 801)
    a, b = np.meshgrid(g, g)
    gap = (thmax(a, a) + thmax(b, b)) / 2 - thmax(a, b)
    print(f"rho0 = {rho0:.6f}; min over grid of [(th(a,a)+th(b,b))/2 - th(a,b)] = {gap.min():.3e} deg; max gap {gap.max():.3f} deg")
    rng = np.random.default_rng(5)
    v = simplex4()
    nu = v[0][None, :] - v[1:]
    nu /= np.linalg.norm(nu, axis=1, keepdims=True)
    q = rng.standard_normal((200000, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    aa = q @ nu.T
    aa = aa[np.all(aa > 0, axis=1)]
    union = np.zeros(aa.shape[0], dtype=bool)
    for phi in np.arange(0.0, 60.01, 1.0):
        union |= member(aa, float(phi))
    p = union.mean()
    print(f"P(union over phi in [0,60] step 1 of R_phi) = {p:.4f} +- {np.sqrt(p*(1-p)/aa.shape[0]):.4f} (n={aa.shape[0]})")


if __name__ == "__main__":
    main()
