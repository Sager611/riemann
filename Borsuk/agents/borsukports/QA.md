# D7 port replay

From repository root:

```sh
a=Borsuk/agents/borsukports
shasum -a 256 -c "$a/SHA256SUMS"
lake env lean -j1 -o "$a/PrescribedJoin.olean" Borsuk/agents/borsukrealize/PrescribedJoin.lean
LEAN_PATH="$a" lake env lean -j1 "$a/LargePort.lean"
python3 -B -O "$a/check_control.py"  # Python >= 3.12
```

**Lean scope.** `affine_port_pairs` and `disjoint_affine_ports` check the coordinate Gram lift, normalization and one-slot contradiction. `no_positive_dual_pair` checks the two-slot Gram contradiction; the sign of the dual dot and the complete-join geometry are paper proofs. All three Lean checks returned only `propext`, `Classical.choice`, `Quot.sound`. The rational control replay and strict lint passed. No finite graph pool or colour solver was used.

**Sharpness check.** On a unit regular simplex of six positions in an affine 5-flat (squared radius 5/12), duplicate five positions and leave the sixth single. A label at the singleton has exactly one active exception. Two exterior labels at that position give overlapping singleton ports: disjointness matters. A label at a doubled position misses the coincident pair: the clique condition matters.

**Independent review requested.** Check the actual affine defect vector (including the exterior's orthogonal squared norm), the two-slot inverse-Gram sign, and the exact weighted-hexagon lift. The join theorem allows repeated positions and extra unit edges; the older A–D tests do not allow repeated positions.
