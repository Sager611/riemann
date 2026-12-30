"""Second graph checker: direct integer CNF plus first-principles colour verification."""

import gzip
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "borsukcell5"))
from independent import KISSAT, lower, upper
from solve import colorable, distances

from family import KINDS, ROOT, RS, check, family

OUT = ROOT / "results"


def verify(path: Path, full: bool = True) -> None:
    raw, name, basis, rows, t, lab, lo, hi, small, tests = json.loads(
        gzip.decompress(path.read_bytes())
    )
    assert path.stem == f"{RS.index(raw)}-{KINDS.index(name)}"
    x = np.array(rows, np.int64)
    assert x.shape == (8500, 4)
    check(raw, name, basis, x)
    assert any(v == lo and result == "U" for v, result, *_ in tests)
    assert lo < hi <= t
    upper(x, lab, t)
    upper(x[:1536], small, hi)
    if full:
        assert colorable(distances(x[:1536]), lo, 5000)[0] == "U"
        cnf = ROOT / "recheck.cnf"
        try:
            lower(x[:1536], lo, cnf)
            result = subprocess.run([KISSAT, "-q", cnf], capture_output=True, timeout=60)
            assert result.returncode == 20 and b"UNSATISFIABLE" in result.stdout
        finally:
            cnf.unlink(missing_ok=True)
    _, d, w = family(raw, name)
    print(
        f"| {raw} | {name} | {float(min(d)):.4f} | {float(min(w)):.4f} | {lo / 1000:.3f} | {hi / 1000:.3f} | {t / 1000:.3f} |",
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    if len(sys.argv) > 1:
        verify(OUT / sys.argv[1])
    else:
        for i in range(len(RS)):
            for k in range(len(KINDS)):
                subprocess.run([sys.executable, "-B", __file__, f"{i}-{k}.gz"], check=True)
