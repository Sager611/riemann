"""Verify the 88-degree bearing floor on the top loan-free slice."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from sys import stdout

from chain_check import Q, _small_angles


def main() -> None:
    """Use the reviewed saturation envelope on closed, outward intervals."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    floor = 89 if parser.parse_args().mutate else 88
    # cos(floor°) = sin((90-floor)π/180); 333/106 < π < 22/7.
    k = 90 - floor
    x = Q(22 * k, 7 * 180)
    cos_lower = Q(333 * k, 106 * 180) - x.sq() * x / Q(6)
    _small_angles(Q(3323, 10000), Q(226000, 679999), cos_lower)
    stdout.write(f"strict {floor}-degree far floor: OK\n")


if __name__ == "__main__":
    main()
