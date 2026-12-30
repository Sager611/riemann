from itertools import product

import numpy as np

from search import MODES, WORK, Attack


def run(tag: str, mode: int, seed: int) -> None:
    modes = MODES + [(-i, 0) for i in range(1, 5)]
    data = np.load(WORK / f"best-{tag}.npz")
    ids = data["ids"].tolist()
    n = len(data["x"]) // 2
    new = []
    for j in range(4):
        if mode == 0:
            row = [i for i in range(4) if i != j] + [4, 9]
        elif mode == 1:
            row = [i for i in range(4) if i != j] + [n, n + 1]
            new.extend([4, 9])
            n += 2
        else:
            row = list(range(n, n + 5))
            new.extend([i for i in range(4) if i != j] + [4, 9])
            n += 5
        ids.append(row)
    if new:
        x = np.vstack((data["x"], data["x"].reshape(-1, 2, 4)[new].reshape(-1, 4)))
    else:
        x = data["x"]
    body = Attack(modes, np.array(ids, int))
    body.margin = 3.0e-5
    body.low = 0.316751
    body.minweight = 0.0001
    init = body.encode(
        x + 0.02 * seed * np.random.default_rng(seed).normal(size=x.shape),
        np.vstack((data["w"], np.zeros((4, 5)))),
        data["p"],
    )
    top = 0
    for target in (0.95, 0.97, 0.98, 0.99, 0.995, 1.0):
        body.target = target
        f, z = body.fit(init, 2000)
        if f > 1e-14:
            break
        top = target
        init = z
    print(tag, mode, seed, top, f, flush=True)
    if top:
        x, w, p, r, _ = body.decode(init)
        np.savez(
            WORK / f"extended-{tag}-{mode}-{seed}.npz",
            x=x,
            p=p,
            w=w,
            ids=body.ids,
            modes=np.array(modes),
            r=r,
            q=top,
        )


if __name__ == "__main__":
    for tag in ("float-shared", "float-sep", "reg.3333333333-all"):
        for mode, seed in product(range(3), range(2)):
            run(tag, mode, seed)
