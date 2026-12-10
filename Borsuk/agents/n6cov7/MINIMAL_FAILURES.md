# Minimal failures — ℝ⁶ row 4

## The negative of a maximum-height direction is not a universal recycler axis

Retain the contacts and six-site chain. Add the exact diamond from [RR §1](REVIEW_REQUEST.md#1-two-failed-polar-axes-on-one-exact-diamond), with pole pair `A B`, lenders `L M`, and edges `AB AL AM BL BM` only. All four extras are strictly high with sole nearest contact 0. `A,B` are the only height maximizers.

- Recycler opposite `A`: `L` always recycles, forcing `C₀`. This deletes `C₀` at `A,B`. Every dedicated branch at `A` is present, so `A` uses `D₁,D₂,D₃`. If `B` recycles its sole label was deleted; otherwise every remaining label at `B` conflicts with `A`. For the opposite of `B`, swap `A,B` and use `M`.
- In the first obstruction one needs only `A,B,L`. Choose the roll with dedicated planar direction aligned with the planar projection of `B`, so `B` has one strict dedicated winner. Deleting `A`, `B`, or `L` from that triangle permits respectively `(D_j,C₀)`, `((D₁,D₂,D₃),C₀)`, or `(C₀,D_j)` on its surviving sites in their original order. The analogous deletion repairs work for `A,B,M`. This is minimal on each triangle at that test roll, not a claim about minimality of the ambient input.
- In the opposite-circle-axis roll zero, `A,B` use `D₂,D₁`, both lenders use `C₀`, and the retained chain uses the inherited repair including its tied site. Admissibility and all branch choices replay in `diamond.py`. The obstruction requires the specified polar axis and closed copies on its opposite pole; it does not bar unrestricted frames or favourable tie-breaking.

## Different axial ties prevent generic exclusion of every intrinsic triangle

The separate three-site fixture in [RR §3](REVIEW_REQUEST.md#3-every-compact-input-has-a-generic-frame-excluding-all-common-branch-unit-triangles) has nearest-label sets `01 | 023 | 123`, with common dedicated colour `D`. All pairs are unit and share some contact (labels 0, 1, or 2/3), but there is no contact common to all three. At most one point can use `D` on even one branch; each of the other two then uses every contact on its list, and they conflict. After any deletion, contact on all copies of one survivor and dedicate the other. The strict cone assignments make the obstruction persist on an open set of frames. Recycler along the first point and one planar dedicated site along the second's projected bearing repairs every branch. No chain is used in this separate limit on the generic-triangle theorem.
