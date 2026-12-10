"""The one-exchange orbit and its reflected radial companion triples."""

# ruff: noqa: INP001
import argparse
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from typing import Final

from cut_family import ALL, N, private_bits
from verify_family import Replay

Cap = tuple[str, int]
Triple = tuple[Cap, Cap, Cap]
TOTAL: Final = 735
ORBIT: Final = 420


def exchange() -> set[Triple]:
    """All 420 first-failure orbit cuts, plus three companions per root/pair."""
    out: set[Triple] = set()
    main: set[Triple] = set()
    for i in (1 << k for k in range(N)):
        for j, k in combinations((1 << x for x in range(N) if i != 1 << x), 2):
            a, b, t = i | j, i | k, ALL ^ (i | j | k)
            c, d = ALL ^ a, ALL ^ b
            main.update((("z", c), ("z", d), ("w", (t ^ (1 << x)) | i))
                        for x in range(N) if t & (1 << x))
            out.update({(("z", a), ("z", b), ("w", t)),
                        (("z", a), ("z", b), ("w", t | i)),
                        (("z", c), ("z", d), ("w", t | i))})
    out.update(main)
    if len(out) != TOTAL or len(main) != ORBIT:
        sys.exit("exchange orbit inventory mismatch")
    for (_, a), (_, b), (_, u) in out:
        private = private_bits([a, b, u])
        if a | b | u != ALL or not all(private & m for m in (a, b, u)):
            sys.exit("not a minimal cut")
    return out


def main() -> None:
    """Validate a proposed assignment on the enlarged and exchange scopes."""
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("path", type=Path)
    cli.add_argument("--c", type=Fraction, default=Fraction(433, 625))
    args = cli.parse_args()
    if not 0 < args.c < 1:
        sys.exit("need 0<c<1")
    replay = Replay(args.path, args.c, "five")
    key = {t: j for j, t in enumerate(replay.keys)}
    for c in sorted(exchange()):
        ids = tuple(sorted(key[t] for t in c))
        if not replay.prune(ids):
            replay.failure(ids)
    replay.verify()
    sys.stdout.write(f"exchange PASS: {TOTAL} extra triples\n")


if __name__ == "__main__":
    main()
