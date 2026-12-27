"""Negative controls. Run beside fans.txt after the positive checks."""
from pathlib import Path
from subprocess import run
from sys import executable
from tempfile import TemporaryDirectory


def reject(cmd: list[str], marker: str) -> None:
    result = run(cmd, capture_output=True, text=True, check=False)
    if result.returncode != 1 or marker not in result.stdout:
        raise RuntimeError(f"Expected {marker}: {cmd}: {result.stdout} {result.stderr}")


def main() -> None:
    cover = [executable, "../borsukband4/cover_check.py", "fans.txt", ".32", ".322"]
    reject([*cover, "b019"], "NOT COVERED")
    print("Omission of b019 rejected", flush=True)
    lines = Path("fans.txt").read_text(encoding="ascii").splitlines()
    pos = next(i for i, row in enumerate(lines) if row.startswith("b019 "))
    head = lines[pos].split()
    n = sum(map(int, head[1:3]))
    with TemporaryDirectory(dir=".") as scratch:
        path = Path(scratch) / "one.txt"
        for name, row, pair in (("cap 0", 0, '""'), ("cap 1", 2*n, '}"')):
            rows = lines[pos+1:pos+1+6*n]
            # Change one cell, (i,j)=(0,0), in the named cap.
            rows[row] = pair + rows[row][2:]
            path.write_text("\n".join(["1", lines[pos], *rows, ""]), encoding="ascii")
            for verifier in ("./cert", "./verify2"):
                reject([verifier, str(path), "2.9999"], "FAIL")
            print(f"{name} single-cell change rejected twice", flush=True)


if __name__ == "__main__":
    main()
