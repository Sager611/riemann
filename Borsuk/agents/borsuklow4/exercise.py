"""Scratch-only controller test: launch slots, incomplete record, restart, exact coverage failure."""

from __future__ import annotations

import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest.mock import patch

import production as p
import region
import runner
from build import WORK
from region import MANIFEST, digest, integers
from tiles import Job, Try


def main() -> None:
    with runner.start_lock(), tempfile.TemporaryDirectory(dir=WORK) as td:
        seal = runner.prepare()
        root = Path(td)
        b = integers(["0.316", "0.317", "23.0949", "24.0949", "120", "122", "240", "242"])

        def invoke(i: int) -> runner.Result:
            d = root / str(i)
            d.mkdir()
            attempt = Try(8, 828, "g")
            report, log, _ = runner.trial(Job(b), attempt, d, seal, False)
            assert log, report
            return runner.Result(Job(b), [report], attempt, log, None)

        with ThreadPoolExecutor(max_workers=3) as pool:
            outcomes = list(pool.map(invoke, range(3)))
        assert len({z.log[3] for z in outcomes}) == 1
        with (
            patch.object(p, "RECORDS", root),
            patch.object(p, "WORK", root),
            patch.object(region, "RECORDS", root),
        ):
            path, events = p.paths(0)
            with path.open("w") as f:
                p.append(f, [b, *outcomes[0].pick, outcomes[0].log, "0" * 64])
                f.write("[123")
            p.clean_tail(path)
            assert len(list(region.load(path, seal))) == 1
            base, q = p.recover(0, seal)
            assert q and len(base) == 1234
            task = q[0]
            with events.open("w") as f:
                p.append(f, ["split", task.box, 0, 828, []])
            _, after = p.recover(0, seal)
            assert task not in after
            assert p.finish_slice(0)[1] is not None
            assert digest(MANIFEST) == seal
            print(
                "PASS 3 slots, 1 exact certificate hash, resumed split, uncovered interval rejected",
                flush=True,
            )


if __name__ == "__main__":
    main()
