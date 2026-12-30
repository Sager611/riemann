"""One panel of IID Haar draws reused across the archived sets."""

import hashlib
import subprocess as sp

import numpy as np

from cloud import FILES, ROOT, IntArray, read

L = 100000000
TRIALS = 1024
OUT = ROOT / "rotations"


def panel() -> IntArray:
    rng = np.random.default_rng(20261230)
    a = np.linalg.qr(np.eye(5)[:, :4] - 0.2)[0]
    q, r = np.linalg.qr(rng.normal(size=(TRIALS, 4, 4)))
    q *= np.sign(np.diagonal(r, axis1=1, axis2=2))[:, None, :]
    u = np.rint((a @ q) * L).astype(np.int64)
    assert u.min() >= -L and u.max() <= L
    g = u.transpose(0, 2, 1) @ u
    h = u.sum(1)
    assert np.abs(h).max() <= 10
    err = 5 * (g - L * L * np.eye(4, dtype=np.int64)) - h[:, :, None] * h[:, None, :]
    assert np.max(np.sum(abs(err), axis=2)) <= 5 * L * 10
    return u


def run() -> None:
    OUT.mkdir(exist_ok=True)
    u = panel()
    raw = " ".join(map(str, u.ravel())) + "\n"
    print("panel", hashlib.sha256(raw.encode()).hexdigest(), flush=True)
    for f in FILES:
        out = OUT / (f.stem + ".txt")
        x, w = read(f)
        prefix = f"{len(x)} {len(w)} {len(u)}\n" + " ".join(map(str, x.ravel())) + "\n"
        r = sp.run([ROOT / "rot"], input=prefix + raw, capture_output=True, text=True, check=True)
        a = list(map(int, r.stdout.split()))
        assert 0 <= a[1] <= a[2] <= a[3] <= len(u) and 0 <= a[4] <= a[5] <= a[6] <= len(u)
        if out.exists():
            assert out.read_text() == r.stdout
        else:
            out.write_text(r.stdout)
        print(f.stem, *a, flush=True)


if __name__ == "__main__":
    run()
