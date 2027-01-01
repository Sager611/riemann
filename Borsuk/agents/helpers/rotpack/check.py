"""Run the self-contained FORM I replay and its negative tests."""

from collections.abc import Callable
from fractions import Fraction
import sys
from time import perf_counter

from data import (
    EXPONENT, HERE, NROWS, RAW_SHA256, Inputs, Mid, Witness,
    check_inputs, check_midpoint, decode_raw, load, midpoint, require,
)
import dual
import geometry


Mutation = Callable[[], None | dict[str, int] | list[list[list[int]]]]


def reject(reason: str, mutation: Mutation) -> str:
    try:
        mutation()
    except ValueError as err:
        require(str(err).startswith(reason), f"expected {reason!r}; got {str(err)!r}")
        return reason
    raise ValueError(f"mutation accepted: {reason}")


def negatives(blob: bytes, meta: Inputs, raw0: list[list[int]],
              mid0: Mid, w: Witness, weights: list[Fraction]) -> None:
    degrees, counts, labels = meta["degrees"], meta["counts"], meta["labels"]
    count = counts[0]
    require(count >= 2, "mutation fixture needs two cells")
    bad_count: Inputs = {**meta, "counts": [count-1, *counts[1:]]}
    check_inputs(bad_count)  # Plausible metadata; the geometry must reject the mismatch.
    a = mid0[0]
    shift = (a[0]+1, a[1]-1, *a[2:])
    y, z = weights[:NROWS], weights[NROWS:]
    contacts, ends, cells = w["contacts"], w["ends"], w["cells"]
    sign_flip = [-t for t in contacts[0]]
    far = [10*t for t in ends[0]]
    cases: list[tuple[str, Mutation]] = [
        ("raw SHA-256", lambda: decode_raw(blob+b"\n")),
        ("contraction exponent", lambda: check_inputs({**meta, "exponent": EXPONENT+1})),
        ("degree parity", lambda: check_inputs({**meta, "degrees": [2, *degrees[1:]]})),
        ("degree cutoff", lambda: check_inputs({**meta, "degrees": [43, *degrees[1:]]})),
        ("direction labels/order", lambda: check_inputs(
            {**meta, "labels": [*labels[:5], labels[6], labels[5], *labels[7:]]})),
        ("midpoint contraction", lambda: check_midpoint(raw0, (shift, *mid0[1:]))),
        ("support pair mask", lambda: geometry.check_mask(geometry.MATES-{(0, 1)} | {(0, 2)})),
        ("joint count", lambda: geometry.verify_row(mid0, w, bad_count["counts"][0])),
        ("joint norms", lambda: geometry.verify_row(mid0, {**w, "ends": [far, *ends[1:]]}, count)),
        ("distinct cell labels", lambda: geometry.verify_row(
            mid0, {**w, "cells": [cells[1], *cells[1:]]}, count)),
        ("not in strict cell", lambda: geometry.verify_row(
            mid0, {**w, "ends": [[0]*5, *ends[1:]]}, count)),
        ("contact balance", lambda: geometry.verify_row(
            mid0, {**w, "contacts": [sign_flip, *contacts[1:]]}, count)),
        ("dual y sign", lambda: dual.check_weights([-y[0], *y[1:]], z)),
        ("dual z sign", lambda: dual.check_weights(y, [-z[0], *z[1:]])),
        ("r outside open interval", lambda: geometry.verify_row(
            mid0, {**w, "r": 314*geometry.RK//1000}, count)),
    ]
    rejected = [reject(reason, mutation) for reason, mutation in cases]
    print(f"Certified: {len(rejected)} negative mutations rejected for the expected reasons.")


def main() -> None:
    start = perf_counter()
    blob = (HERE/"raw.json").read_bytes()
    meta, raw, witnesses = load(blob)
    mid = [midpoint(row) for row in raw]
    print(f"raw SHA-256 {RAW_SHA256}; contraction exponent {EXPONENT}")
    geometry.certify(mid, witnesses, meta["counts"])
    weights = dual.certify(mid, meta["degrees"], meta["counts"])
    negatives(blob, meta, raw[0], mid[0], witnesses[0], weights)
    print(f"Elapsed: {perf_counter()-start:.3f} s")


if __name__ == "__main__":
    if not __debug__ or not sys.flags.dont_write_bytecode or len(sys.argv) != 1:
        raise SystemExit("Use python3 -B check.py with no -O or script arguments.")
    main()
