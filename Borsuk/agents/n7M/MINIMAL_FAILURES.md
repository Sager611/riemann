# (M), c=433/625: minimal failed cuts, then release

Masks encode labels 1–7 as bits 0–6. Listed masks are **omitted** labels. Each multiway row below has union 127 and a private label for each member: deleting any cap makes its palette intersection nonempty. Minimal here is for the **frozen cut**, not for feasibility with free centres.

| Frozen data | Exact failure | What survives after release |
|---|---|---|
| `.badcut.json`: regular axes, triple witnesses fitted for the 21 fixed-pair five-coface cuts | All 21 coface cuts pass; negative face caps with omitted masks 14,21,44,76 overlap. | `trip_reg.json` passes all cuts on this family with triple weights free. |
| `frozen_completion.json`: exact simultaneous `tripfour_reg.json` plus n7cap's template 2-/5-face weights, w₆=−v | Mandatory shared-colour pair 7/121 fails (shared label 1); negative face caps with omitted masks 7,51,107 also overlap. | Release all axes and face weights: `faces_fixed6_free.json` passes **all** face cuts and pair constraints; `jointpairs_free.json` additionally includes all z₂/z₅. Separate fits were not composable. |
| `joint_free_rejected.json`: rounded full numerical iterate | Caps centred at −z₂₇,−z₂₉,−z₅₇,−z₈₉ overlap. Their allowed triples 100,98,70,38 are the facets of mask 102. | Release all geometry; retain these four triple antipodal pairs, **all** radial witnesses, z₁/z₆ and z₂/z₅: `joint_free_38-70-98-100.json` passes all 176-cap cuts (24,493 branches, 4,773 hull-prunes). Thus this tetrahedral cut alone cannot bar (M). |
| `jointpairs_free.json`: certified 168-cap base | Cannot add z₁₁ (mask 11) even at pair constraints, robustly under .001 perturbations. `extension_sos.json` uses 27 nonnegative products of affine slacks. | `joint_free_11-35-38-41-42-70-98-100_polished.json` releases the whole base and passes **all** 184-cap cuts, including z₁₁. The product support is not claimed minimal. |
| `joint_free_skeleton.json`: all pair constraints + 126 fixed cuts | Exact mixed triple (−z₃₉,−z₈₅,−w₄₅) and five-cut (−z₃,−z₅,−z₂₅,−z₈₁,−w₄₉). The five-cut also fails in `joint_free_skeleton_orbit.json`. | All free centres satisfy the entire 315-cut recurrent Boolean triple orbit (omits 11,46,90 up to relabel) jointly with the 126 fixed cuts; not all mixed triples or all five-cuts. |

`check_failures.py` emits exact integer probes: sum of coordinates zero, positive raw dots and `625²(q·r)²>433²‖q‖²‖r‖²` against each signed cap ray. No numerical solver trust. `check_restricted.py` verifies the positive releases; use `--faces 2345 --centres 23 --masks 38 70 98 100` for the 176-cap fit. All runs from root via the environment and resource wrapper in `REVIEW_REQUEST.md`.

Record sizes and exact failures only. No unrestricted infeasibility, star colouring, or Lean claim.
