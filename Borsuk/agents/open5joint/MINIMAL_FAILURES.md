# Separate failures, one joint repair

Use exactly the seven generators and their convex hull from [the proof packet](REVIEW_REQUEST.md). At `r=311/1000`, the original fan captures *two distinct* unit edges at label 0, both with unique labels at their endpoints: `xy` is VF, `BC` balanced. At `r=(4−√6)/5` the former instead uses closed ties; strictly below it no rotation can capture VF. None of these controls changes the set or merely renames colours.

On the same input at or above the threshold, `T_B` removes `xy` but not `BC`, and `T_V` removes `BC` but not `xy`. Thus either separate exclusion alone is insufficient. Reversal removes both, with squared diameter `≤347/350` on the full hull for the entire parameter interval. There is no all-rotation obstruction here. The earlier Open3 witness is not used to assert anything about five-contact feasibility.

## Exact replay

Run from the repository root:

```sh
python -B -O Borsuk/agents/open5joint/check.py                       # exit 0
python -B -O Borsuk/agents/open5joint/check.py --mutant incompatible  # exit 1
python -B -O Borsuk/agents/open5joint/check.py --mutant identity      # exit 1
```

| Control | Required outcome |
|---|---|
| Unchanged | All 19 nonedges uniformly `≤97/100`; exact transverse weights/rank, interior chord equality, closed lists and score gaps on the below/equality/above branches. |
| `incompatible` | Change `κ₀` from `n` to `t` only; `incompatible z0--C: distance squared > 1`. The rational *lower* bound exceeds 1, not merely an inconclusive upper bound. |
| `identity` | Replace `−I` by `I` in the repair slot only; `reversal: balanced edge capture`. A false repair on the unchanged compatible body must fail. |

The checker encloses radicals outward using integer square roots. Score gaps are affine in the radius offset `u` at fixed `τ` and affine in `τ` at fixed `u`, so checking the box corners suffices; strict gaps at included endpoints and nonnegative gaps at excluded endpoints cover the open branches. Proof of the universal sign threshold, geometric identities and compact-hull transfer is in the proof packet, not assumed from a sampled replay.

Scope: one compact convex one-parameter family plus congruences; no assertion that the two-edge skeleton exhausts other inputs. A changed retry needs an additional compatible unit pair in a closed reversed cell, with strictly interior new endpoints. Only then test whether an adaptive orientation can repair the enlarged input; fixed-fan failure is not enough.
