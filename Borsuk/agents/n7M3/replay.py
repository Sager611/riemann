"""Use the full reviewed separator, with its shared library built here."""

# ruff: noqa: INP001
import sys
from pathlib import Path
from typing import Final

HERE: Final = Path(__file__).resolve().parent
PREVIOUS: Final = HERE.parent / "n7M2"
sys.path.insert(0, str(PREVIOUS))

import verify_family as verifier  # noqa: E402


def use_local_library() -> None:
    """Keep the compiler output local without changing the reviewed verifier."""
    verifier.ROOT = HERE  # type: ignore[misc]


def main() -> None:
    """Run the reviewed command line with node-local compiled code."""
    use_local_library()
    verifier.main()


if __name__ == "__main__":
    main()
