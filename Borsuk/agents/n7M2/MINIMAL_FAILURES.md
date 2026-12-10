# Failed extensions at 23/25

Each listed cut has a private omitted label per cap; no proper subcut forbids all labels.

| Frozen input / rule | Exact failure | Scope left open |
|---|---|---|
| Strict 451-cut witness; allow radial union folds | `z3,z5,z81,w57` overlap. The checked fold used `z57`, not `w57`. | Other joint assignments. |
| Same witness; couple Boolean and radial cofaces of core 17 | `z19,z21,z25,w49,z81` overlap; all five outsiders hit. | Other joint assignments. |
| Same Boolean rays; release every axis and radial witness | `z3,z21,z57,z81` overlap independently of all radial data. | Free Boolean rays. |
| On the compact star, choose max or min of any seven distinct homogeneous linear scores per point | Nearby antipodal cross-pairs lock each unique-extrema region to one mode; one crossed split gives diameter at least `√(41/47)`. | Other nonlinear rules, affine scores, unrestricted colouring. |

The three overlaps persist for ray displacements ≤`1/1000`. See `REVIEW_REQUEST.md` and `check_cuts.py`. Minimality refers to the displayed cuts, not an infeasible subsystem with free geometry.
