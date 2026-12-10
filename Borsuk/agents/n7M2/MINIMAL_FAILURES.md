# Failed extensions at 23/25

Each listed cut has a private omitted label per cap; no proper subcut forbids all labels.

| Frozen input / rule | Exact failure | Scope left open |
|---|---|---|
| Strict 451-cut witness; allow radial union folds | `z3,z5,z81,w57` overlap. The checked fold used `z57`, not `w57`. | Other joint assignments. |
| Same witness; couple Boolean and radial cofaces of core 17 | `z19,z21,z25,w49,z81` overlap; all five outsiders hit. | Other joint assignments. |
| Same Boolean rays; release every axis and radial witness | `z3,z21,z57,z81` overlap independently of all radial data. | Free Boolean rays. |
| On the compact star, choose max or min of any seven distinct homogeneous linear scores per point | Nearby antipodal cross-pairs lock each unique-extrema region to one mode; one crossed split gives diameter at least `√(41/47)`. | Other nonlinear rules, affine scores, unrestricted colouring. |

The three original overlaps persist for ray displacements ≤`1/1000`. See `REVIEW_REQUEST.md` and `check_cuts.py`. Minimality refers to the displayed cuts, not an infeasible subsystem with free geometry.

## Batch separation follow-up

| Frozen input / rule | Exact failure | Scope left open |
|---|---|---|
| `five_6935.json` with all cuts at `1387/2000` | Mixed triple `z124,z122,w89`; private bits `4,2,1`. | Other joint assignments. |
| Same table lowered to `433/625` | `z126,z119` forbidden pair overlap. | Free variables at target. |
| `full_70775.json` lowered to `433/625` | `z126,z123` forbidden pair overlap. | Free variables at target. |
| Regular homogeneous order chambers, any label per strict order | Two cyclic 7-cliques; four chambers have at most three compatible chambers in the other clique. Diameter ≥`√((1+√(8/15))/2)`. | Rules splitting a chamber; sufficiently irregular frames. |

Exact probes and replay: [REVIEW_REQUEST2.md](REVIEW_REQUEST2.md).

## Target follow-up

`target6.json` passes all pairs, 451 and five/folds at `0.692798`, but at `433/625` has strict full cuts `z124,z122,w89` (private `4,2,1`) and `z47,z31,w79` (private `32,16,64`). These exclude the table only: the enlarged scope plus any two extra cuts has a strict relabelled witness. See [REVIEW_REQUEST3.md](REVIEW_REQUEST3.md); second probe via `check_exchange.py`.
