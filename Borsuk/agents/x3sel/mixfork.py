"""Exact lower-row union pilot: three opposing reserve forks."""

# ruff: noqa: INP001
from fractions import Fraction as Q
from sys import stdout

from adaptive import census, pure_axis
from fans import require
from skew import ZERO, Plane, Position, certify, orbit
from stars import PHI, R, X_B, X_U, Y_B, Y_U, spin

PHASES = (Q(0), Q(1, 10), Q(21, 100), Q(1, 3), Q(1))


def _scale(k: Q, p: Plane) -> Plane:
    return k*p[0], k*p[1]


def union(phase: Q, *, tight: bool) -> tuple[Position, ...]:
    """One fork centred opposite each of the equilateral contacts."""
    dirs = orbit((Q(1), ZERO))
    out = [(*_scale(R, p), ZERO, ZERO) for p in dirs]
    bearing = Q(1), ZERO
    phi, centre = (Q(1), Q(268, 1000)) if tight else (PHI, Y_U)
    shifts = (ZERO, ZERO, ZERO) if phase in (Q(0), Q(1)) else (
        Q(1, 80), ZERO, Q(-1, 80),
    )
    for w, shift in zip(dirs, shifts, strict=True):
        out.extend((*spin(_scale(-centre, w), t), *_scale(Y_B, bearing))
                   for t in (Q(1, 1000), Q(-1, 1000)))
        out.extend((*_scale(X_U, spin(w, shift)), *_scale(X_B, spin(bearing, t)))
                   for t in (-phi, phi))
        bearing = spin(bearing, phase)
    return tuple(out)


def _main() -> None:
    expected = {(i+j, i+k) for i in (0, 4, 8) for j in (0, 1) for k in (2, 3)}
    for tight in (False, True):
        for phase in PHASES:
            try:
                ins, r = certify(union(phase, tight=tight), gram_den=1)
            except ValueError as err:
                if str(err) != "diameter":
                    raise
                stdout.write(f"{tight=}, {phase}: diameter fails\n")
                continue
            require(len(ins.points) == 12, "entire patch")
            stats = census(ins)
            stdout.write(f"{tight=}, {phase}: r≈{float(r):.7f}; forks "
                         f"{len(expected & ins.edges)}/12, extra={len(ins.edges-expected)}, "
                         f"common={pure_axis(ins)}, {dict(stats)}\n")


if __name__ == "__main__":
    _main()
