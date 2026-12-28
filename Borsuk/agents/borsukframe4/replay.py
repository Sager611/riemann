"""Replay stored UNSAT tests on integer point coordinates."""

import subprocess
import sys

from bound import colorable, distances, pointset, record, replay
from extras import sample_for


def verify(k: int, i: int) -> None:
    t, v = record("b", k, i)[-1]
    assert v == "U"
    assert colorable(distances(pointset(k, i, 1200)), t, 30000)[0] == "U"
    for name, val in record("a", k, i).items():
        assert colorable(distances(sample_for(k, i, name)), val, 30000)[0] == "U"
    print(k, i, t, "compressed checks passed", flush=True)
    replay(k, i)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        verify(int(sys.argv[1]), int(sys.argv[2]))
    else:
        for i in range(6):
            for k in (1, 2, 3):
                subprocess.run([sys.executable, "-B", __file__, str(k), str(i)], check=True)
