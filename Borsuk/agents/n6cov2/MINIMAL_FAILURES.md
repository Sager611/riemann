# Minimal forks — ℝ⁶, squared radius 3/8

A core here is minimal on branch copies, not on the full ambient point set. No adaptive or endpoint counterexample.

## F4: inherited positive-deficit forks, compatible unions

Coordinates: [review §1](REVIEW_REQUEST.md#1-one-roll-for-all-compatible-anchor-permutations-with-squared-margin-2425), the six lifts in listed order. At the four aligned recycled choices 0–3 the borrower pairs are (5,6), (3,4), (1,4), (2,3) (one-based). At each pair the forced hub \(q_k\) deletes both borrowers’ nearest labels via its two matching contact branches. The borrowers are unit in one dedicated cone; both cannot use its colour. Deleting a borrower permits the other to dedicate; deleting either hub copy permits that borrower to contact and the other to dedicate. [Exact inherited tables](../n6cov/MINIMAL_FAILURES.md#f4--positive-deficits-four-simultaneous-strict-cone-forks).

**Permitted repair:** roll `(20,1,1,1)` at base \(q_0\); then contact for near-midpoint lifts on incident edges, distinct dedicated colours for the other edges. The same roll also routes the strongly biased block-swapped lifts to their large transverse coordinate. This works on the simultaneous union of all four compatible distinct anchor-permuting placements. It says nothing about higher-rank mixing.

## F5: actual nonpin loan in the repaired frame (11 points)

**Coordinates:** [review §3](REVIEW_REQUEST.md#3-four-branch-obstruction-involving-an-unpinned-borrower). In the rolled frame above with 0 recycled, the relevant copies of \(q_0,x,y,z\) have lists \(\{0\},\{0,5\},\{2,5\},\{2\}\). Unit pairs in this core are exactly \(q_0x,xy,yz\). Forced \(q_0{:}0\) deletes 0 at x; forced \(z{:}2\) deletes 2 at y, despite \(y\) not being pinned to \(q_0\). Then both borrowers demand 5. No same-nearest high unit pair lies in a common closed cone on this full input.

**Permitted repairs:** dropping either hub branch allows its borrower to contact; dropping either borrower lets the other dedicate. On the whole input, keep \(q_0\) recycled but remove the roll: x and y now dedicate to 1 and 2 respectively, z uses each of its contact branches. No other copies need recolouring. Fixed rolled frame only; the other seven proposed frames are not jointly obstructed by this test. Strictification within the deficit cap first moves z off its boundary; see `REVIEW_REQUEST2.md` §4.

## F6: six prescribed rolls fail on one pin star (14 points)

**Coordinates:** [review §3](REVIEW_REQUEST2.md#3-eight-frames-quantified-pin-strips-and-an-exact-covered-pool). Choose common i=1. For every j≠1 place both X and Y on the transverse support (1,j) with first weights 5/9 and 9/20, and the fixed axial supports 01 and 23, respectively, with weights as listed. Deficits are zero. For each k≠1 and each roll sign, take j,l to be the other two vertices distinct from i,k. Use X on the edge that demands a larger i-weight and Y on the other. These two pins are unit in dedicated cone i. The forced contact branches 0 and 2 of qₖ delete those labels respectively, leaving the same dedicated colour.

**Permitted repairs:** each borrower can contact if its corresponding hub branch is removed; deleting either borrower lets the other dedicate. On the whole star, either roll recycling q₁ works: all six lifts are nonpins to q₁ and use their nearest contacts; the two types have disjoint axial labels. Exact search proves some good frame among the eight for every admissible subset of the entire F6 pool, including unions; the extended F5/F6 test only excludes cover by individually designated forks, not cross-copy nonpin loan paths.
