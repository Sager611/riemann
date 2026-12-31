"""One-row regeneration, retained-sample dual replay, or exact prefix coverage."""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

import region
from build import LIMIT, T, digest
from production import SAMPLE, paths
from runner import CHILD_ENV, SCRATCH, configure, run, start_lock, trial
from tiles import Job, Try


def named(name: str) -> int:
    return [s[0] for s in region.SLICES].index(name)


def main() -> None:
    if sys.argv[1] == "--coverage":
        for j in range(named(sys.argv[2]) + 1):
            print(region.check(j))
        return
    with start_lock():
        configure()
        SCRATCH.mkdir(parents=True, exist_ok=True)
        assert region.inputs() == region.UPSTREAM.read_text()
        seal = digest(region.MANIFEST)
        with tempfile.TemporaryDirectory(dir=SCRATCH) as tmp:
            d = Path(tmp)
            if sys.argv[1] == "--sample":
                sha = digest(SAMPLE)
                k = next(
                    (
                        v
                        for f in sorted(region.RECORDS.glob("*.jsonl"))
                        for v in region.load(f, seal)
                        if v[5] == sha
                    ),
                    None,
                )
                assert k is not None
                for name, target in (("check1", T), ("check2", LIMIT)):
                    out = run(name, [str(SAMPLE), target], d / "out", CHILD_ENV)
                    assert out.code == 0 and out.line.startswith("ACCEPTED ")
                    assert [out.line.split()[i] for i in (2, 3, 5, 6, 8, 9, 11, 12)] == region.show(
                        k[0]
                    )
                    print(out.line)
                assert digest(SAMPLE) == sha
                return
            j = named(sys.argv[1])
            i = int(sys.argv[2])
            assert i >= 0
            f = paths(j)[0]
            b, n, index, mode, cap, sha = list(region.load(f, seal))[i]
            _, log, _ = trial(Job(b), Try(n, index, mode), d, seal, False)
            assert log is not None
            print("regenerated", log[3], "both accepted", "raw match", sha == log[3])
            assert region.lift(b, log[6], log[8])[1] >= cap[1]
            if region.binaries() == region.MANIFEST.read_text():
                assert log[3] == sha


if __name__ == "__main__":
    main()
