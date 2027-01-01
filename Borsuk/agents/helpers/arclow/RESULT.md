# Low-pair gates at T=.9999

**Certified:** No common-owner long pair with even one endpoint at height ≤g, including zero heights, contacts, and ties. All radii are squared; all slab endpoints are included.

| r | certified g | visited boxes | exact higher-gate failure at right endpoint |
|---|---:|---:|---:|
| [.322, 1/3] | .270 | 363 | — |
| [.322, .3277] | .300 | 1165 | .301 |
| [.3277, .331] | .290 | 425 | .294 |
| [.331, 1/3] | .285 | 333 | .289 |

**Evidence:** [PROOF.md](PROOF.md) reduces all triangles to uniform wedge and opposite-contact bounds. [low.cpp](low.cpp) checks five variables, with outward integer rounding. All four searches returned EMPTY; strict warnings and UBSan replay passed.

**Certified failures:** The exact strict-owner equilateral examples in [PROOF.md](PROOF.md) have squared distances above .99980001 and at most 1. Their family gives upper obstructions ~.300812, ~.293573 and ~.288502 (rounded displays).

**Replay** from repo root:
```sh
d=Borsuk/agents/helpers/arclow
export TMPDIR="$PWD/$d" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1
c++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Wconversion -Wsign-conversion -Wshadow -Werror "$d/low.cpp" -o "$d/low"
"$d/low"
```

**Limit:** No claim that the certified gates are optimal; intermediate gates were not searched.
