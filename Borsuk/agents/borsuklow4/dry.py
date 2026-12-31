"""Remove a known box as a negative control; the planner is never trusted for coverage."""

import time

import radial
from region import SLICES, blind, ck, exact, geometry, legacy, setup
from tiles import first, split


def dry() -> None:
    radial.check()
    original = legacy()
    for sid, (name, k, a, b) in enumerate(SLICES):
        t = time.process_time()
        todos = first(sid, original)
        full = original + [j.box for j in todos]
        for j in todos:
            geometry(j.box)
        print(name, len(todos), blind(sid, full), round(time.process_time() - t, 2), flush=True)
        for job in todos[:2]:
            c, d = split(job.box)
            assert ck.covered(exact(job.box), [exact(c), exact(d)])
    setup(5)
    assert not ck.covered(
        exact(
            (
                314000000,
                315000000,
                0,
                1000000000,
                120000000000,
                121000000000,
                240000000000,
                241000000000,
            )
        ),
        [],
    )
    print("negative control rejected", flush=True)


if __name__ == "__main__":
    dry()
