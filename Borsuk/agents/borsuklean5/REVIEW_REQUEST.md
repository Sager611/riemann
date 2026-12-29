# Review request: balanced diameters and two squared-radius bounds

Scope: [Balanced](Balanced.lean), [Triple](Triple.lean), [Four](Four.lean), [Finish](Finish.lean) and [SmallFinish](SmallFinish.lean). The large-radius package replays independently of the small extension. Please independently replay and try to falsify the statements below against the intended geometric hypotheses, particularly closed hull versus actual contact points.

## Reproduction

From the repository root with its pinned Lean and Mathlib already available:

```sh
(cd Borsuk/agents/borsuklean5 && shasum -a 256 -c SHA256SUMS)
bash Borsuk/agents/borsuklean5/replay.sh
```

The script verifies the manifest, makes a fresh output directory under this folder and builds 175 modules serially with warnings fatal. It prints and keeps the final axiom lists in `axioms.txt` there. No earlier local oleans, generation scripts except [route.py](route.py), or network access required. The latter only refreshes deprecated APIs in [Route6](../lean6/Route6.lean): compare the generated source in `src/` with the original. It replaces the simplex helper by the same set and a direct compactness proof, and updates two tactic/lemma spellings.

Expected dependencies: propext, Classical.choice, Quot.sound; no sorry. Additionally 119 closed native decisions for the reduction: 51 geometric rows, 51 moment bills, one envelope batch, 15 upper batches, one interval grid. All geometric and analytic implications are kernel proofs. Please check that the compiled tests are only applied to the stated fixed data.

## Exact conclusions

**Balanced.balanced.** In any finite-dimensional real inner-product space, for compact X with diam X = D > 0, X ⊆ closedBall c R, D/2 ≤ R ≤ D, there exists **one** compact K ⊇ X in that ball with diam K = D, such that for every two-dimensional linear U there are a unit e ∈ U and m ⟂ e with ‖m‖² ≤ R²−D²/4 and c+m±(D/2)e ∈ K.

**Balanced.prescribed, Balanced.three_contacts.** In ℝ⁴ with centre o and the same X,D,R hypotheses, prescribe a two-plane W and isometric linear coordinates F on W. There are such K,e,m with e ∈ Wᗮ and coordinates G on Wᗮ giving m=(a,b,0,c), c≥0, a²+b²+c²≤R²−D²/4 and transverse endpoint coordinates (±D/2,c). For all p ∈ K with p−o ∈ W, ‖(a,b)−F(p−o)‖²+c²≤3D²/4. For three affinely independent points of X with affine combination o, take W their direction span. This needs neither positive weights nor contact with the circumsphere. See [BALANCED.md](BALANCED.md).

**Settle4.four_anchors.** X ⊆ ℝ⁴ is bounded, diam X = 1. For q : Fin 4 → ℝ⁴ in the closed convex hull of X, if a minimum enclosing ball of range q has squared radius S ≥ 36384/100000, there exist A : Fin 5 → Set ℝ⁴ with X ⊆ ⋃ i, A i and ∀i, diam (A i ∩ X) ≤ 99999/100000. No compactness of X, contact condition or requirement that q lie in X.

**Settle4.five_uniform.** X ⊆ ℝ⁴ compact, diam X = 1, (c,R) a minimum enclosing ball of X, r = R² ≥ 3659/10000. Assume ContactRep X c R 5: five affinely independent points in X at distance R from c with strictly positive barycentric weights summing to one and weighted mean c. Same five-set conclusion as above, including the uniform bound. No exclusion of smaller representations.

**Settle4.large_reduction.** Exactly
`Borsuk4 ↔ Open3 ∧ Open4 (36384/100000) ∧ Open5 (3659/10000)`.
Open3 covers 3/10 ≤ r ≤ 1/3; Open4 and Open5 have 3/10 ≤ r and strict upper endpoints as displayed. Open4 excludes ContactRep 3; Open5 excludes ContactRep 3 and 4. All three are implications for normalized compact sets. This does not settle Borsuk4.

**Settle4.small_radius.** For compact X ⊆ ℝ⁴ with diameter ≤ 1 and X ⊆ closedBall c R, if R² ≤ 30922/100000 then Splits X. No minimum-ball or contact assumption. The bound is strict per set, without a numerical margin.

**Settle4.middle_reduction.** Exactly `Borsuk4 ↔ Middle3 ∧ Middle4 ∧ Middle5`, as defined in [OpenRanges](OpenRanges.lean). Same hypotheses and upper endpoints as above but with **30922/100000 < r** throughout. The three-contact ceiling 1/3 is inclusive.

## Small extension

Pass the fresh directory printed by the first script as the argument of `bash Borsuk/agents/borsuklean5/small-replay.sh`. This checks `SMALL_SHA256SUMS`, builds the arithmetic plugin from the two Lean modules in the manifest, and checks the remaining proofs. Inspect `SmallFinish.log`: 38 closed native decisions (36 tree pieces, two-phase separation, trigonometric brackets) for small_radius; 157 total for middle_reduction. No external verifier or data download is used. See [proof map](SMALL.md). Audit the signed outer distance, common radial scale, transfer of the four blocks to the homogeneous form, stack boundaries, phase reversal, measure invariance and compactness argument. [BAND_PLAN](BAND_PLAN.md) is not part of the proof.

## Replay result

All 252 modules passed from an empty output directory; see [axiom lists](AXIOMS.txt). [Eleven negative controls](Reject.lean) also passed. Run instructions and the plugin's trust boundary are in [SMALL.md](SMALL.md). The proofs are the Lean declarations themselves, not the numerical source papers. Review remains independent.

## Audit targets

[Proof map](LARGE.md) and [geometric checker](GEOMETRY.md). Check signed-to-positive centre weights, the operator normalisation and fifth-weight estimate, rotation under sorting, all row sign conventions including ties, interval endpoints, box bounds and the cap perturbation when translating the vertical coordinate. Upper inputs derive from [Xiang](https://zenodo.org/records/25246007); the proof does not assume that result.
