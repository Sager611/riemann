"""One known winner, negative controls on receipt fields and exact replay."""

import tempfile
from copy import deepcopy
from pathlib import Path

from pilot import shape
from region import (
    WORK,
    integers,
    load,
    serial,
)
from runner import prepare, start_lock, total, trial
from tiles import Job, Try


def main() -> None:
    with start_lock():
        seal = prepare()
        b = integers(shape("O-31700"))
        candidate = Try(8, 828, "g")
        with tempfile.TemporaryDirectory(dir=WORK / "scratch") as d:
            details, log, sample = trial(Job(b), candidate, Path(d), seal, False)
            print(details, flush=True)
            assert log and sample is None
            assert not (Path(d) / "proof.bin").exists()
            f = Path(d) / "sample.jsonl"
            row = [b, *candidate, log, "0" * 64]
            f.write_text(serial(row) + "\n")
            assert len(list(load(f, seal))) == 1
            for key, bad in (
                (0, "0" * 64),
                (1, "0" * 64),
                (3, "bad"),
                (5, 1),
                (7, 1),
                (4, ["1", "3"]),
                (6, log[6].replace("0.317", "0.318")),
            ):
                c = deepcopy(row)
                c[4][key] = bad
                f.write_text(serial(c) + "\n")
                try:
                    list(load(f, seal))
                except AssertionError:
                    continue
                raise RuntimeError(f"missed corruption {key}")
        print("PASS 7 receipt corruptions", total(), flush=True)


if __name__ == "__main__":
    main()
