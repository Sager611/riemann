"""Verify source and generated-table SHA-256 digests before running the kernel."""
from hashlib import sha256
from pathlib import Path
import sys


def verify() -> None:
    mode, directory = sys.argv[1:]
    names = ("generate.py", "integral.cpp", "check.py", "verify_manifest.py")
    rows = [line.split() for line in Path("MANIFEST.sha256").read_text().splitlines()]
    expected = {name: digest for digest, name in rows}
    keys = {*names, "weak/tiles.txt", "sharp/tiles.txt"}
    if len(rows) != len(keys) or expected.keys() != keys:
        raise ValueError("invalid entries")
    for name in (*names, "replay.sh", "tiles.txt"):
        table = name == "tiles.txt"
        path = Path(directory, name) if table else Path(name)
        digest = sha256(path.read_bytes()).hexdigest()
        key = f"{mode}/{name}" if table else name
        if name != "replay.sh" and expected[key] != digest:
            raise ValueError(f"{key} SHA-256 mismatch (got {digest})")
        print(f"{digest}  {name}")


if __name__ == "__main__":
    try:
        verify()
    except (OSError, ValueError) as error:
        print(f"manifest rejected: {error}", file=sys.stderr)
        sys.exit(2)
