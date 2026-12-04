VERDICT: FAITHFUL

1. **Theorem B — no gap.** `RegSplit 8` has the stated compactness, diameter, and nine unit-distance vertex hypotheses. The sets `A i ∩ K` cover `K` and each has diameter `< 1`. Assigning each point to its least covering index gives disjoint parts without increasing diameter. All nine are nonempty: no part can contain two simplex vertices.

2. **Trust — correctly disclosed.** Both final theorems list exactly one nonstandard axiom, the same `bbo8._native.native_decide.ax_1_1`. It certifies the Boolean checker result; `bbo_sound` supplies its mathematical implication. `phi8_local` and `local_coords` list only standard axioms. This establishes one trusted evaluation dependency, not an independent count of visited boxes.

3. **Φ — nonvacuous.** Set both triples `(t, δ, W) = (1/4, 1/4, 1)`. Then `A = 1`, `k = 4` witnesses `WI`, and `Phi = 0`. The outside domain is inhabited too: `(1, 0, 0)` satisfies `Dom 8`. `phi8_star` correctly gives necessity; it does not assert equality for arbitrary `W,W'` at the center.

4. **Theorem A — equality matches in both directions.** `sum1` forces five positive coordinates in each critical vector. The two supports share precisely index `0`; the eight other coordinates differ by `±1/2`, giving squared distance sum `2`. Such vectors satisfy `InP`: their squared norm is `2/3`, the smallest ball-constraint right side. Geometrically, `X_mem_cell` and `dist_X` realize the converse to `thmA8_geo`.

5. **Lemma B and tie-break — no gap.** `tcomp j S` is exactly `{j} ∪ Sᶜ`. `local_coords` gives a negative linear term in displacement from that partner plus a quadratic remainder, the required local ingredient. `lemmaB_unif` chooses `κ > 0` **before** `S,j,z`. `runEnd_spec` guarantees a genuine cyclic run-end on every five-set. Choosing any run-end instead of the least preserves the rule: `j+1 ∉ S` forces `j+1 ∈ T`, so `j` cannot end a run of `T`.

6. **Frame corollary — endpoints match.** Rows `3..8` include both endpoints; row `9` includes `5/18` and excludes `4/9`. This checks the displayed specialization, not the omitted generic definitions of `BorsukN` and `RowOn`.