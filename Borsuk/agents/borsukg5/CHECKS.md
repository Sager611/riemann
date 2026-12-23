# Checks

- Strict Lean: exit 0, warnings as errors. `guard_near_branch`, `guarded_of_uniform_branches`, `slab_escape` and `witness_pair_escape` print only `propext`, `Classical.choice`, `Quot.sound`. No formalization of the 3D input, parent upper collar or complete coordinate examples is claimed.
- Strict macro Lean: exit 0, warnings as errors. `simplex_score_margin`, `unit_dist_bound`, `extend_frame`, `centre_facing`, `numerical_margin`, `extend_enclosed`, `two_packet_arithmetic` print the same three axioms. The two-packet hull and variance transfer are paper arguments.
- Exact Python: 55 pairs, six unit edges, unique positive five-contact balance, cutoff/radius bounds; slab and tetrahedral-star controls; macro slack constants. Four mutations reject: weight, cutoff, thickness, signed contact balance. Strict typing and lint pass.
- Manual audit: contact affine balance, finite normalization and radius/diameter equalities; fixed-`δ` transfer, collision-safe critical graph limit, slab offsets, endpoint collar, weighted two-packet mean cancellation, positive variance, tetrahedral contact balance and added witness signs.

From repo root:

```sh
lake env lean --threads=1 -DwarningAsError=true Borsuk/agents/borsukg5/G5.lean
lake env lean --threads=1 -DwarningAsError=true Borsuk/agents/borsukg5/Macro.lean
python3 -B -O Borsuk/agents/borsukg5/check.py
shasum -a 256 -c Borsuk/agents/borsukg5/SHA256SUMS
```
