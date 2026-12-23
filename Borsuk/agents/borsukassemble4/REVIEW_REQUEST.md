# ℝ⁴ · Closed branch-core extension

**Lean-checked; independent review requested.** For compact K ⊂ ℝ⁴ with all pair distances ≤ 1, let B be the closure of the sites x ∈ K with two distinct y,z ∈ K at distance 1 from x. If B has a five-colouring with common pair bound S < 1, then there are T < 1 and five compact subsets covering K, each with all pair distances ≤ T. The colours may be reselected. See [compact_core_extension and compact_five_cover](Assembly.lean).

## Exact input audit

| Source | Used as stated |
|---|---|
| [Guarded](../borsukbranch/Guarded.lean) | Branch witnesses belong to the same set. The extension hypothesis is for **every** member of the Hausdorff closure in nonempty compacts of a compact ambient space. |
| [Extension](../borsukextend4/Extension.lean) · [scope](../borsukextend4/REVIEW_REQUEST.md) | Ordered endpoint uniqueness uses both crossed distances ≤ 1. Subtraction preserves every maximizer for a nonnegative partner, with a positive coordinate and separated positives. Mean zero and nonvanishing disallow a common maximum at opposite directions. |
| [NullImage](../borsuknull4/NullImage.lean) · [scope](../borsuknull4/REVIEW_REQUEST.md) | Branch weights require Lipschitz scores on the closed core and one score **equal to 1** there; they give a single joint weight in the box. Relative cutoff requires compact directions on the unit sphere, a Lipschitz field and m > 0; it fixes the field wherever its norm is ≥ m/2. |

## Proof and replay targets

1. **Fibres.** Close each colour fibre in ambient space. The closed distance inequality on the product preserves S. With r = (1−S)/4, use hᵢ = max(1−dist(·, Aᵢ)/r, 0) on nonempty fibres and zero otherwise. The bumps are jointly Lipschitz in the product norm, nonnegative, and one equals 1 at each point of B. Two positive values for one label would bound the unit chord by less than S + 2r < 1.
2. **Field.** For weighted bumps f at a unit pair, let p = f(x), q = f(y). At a core endpoint x, a positive entry of p survives subtraction. A constant difference would be positive, forcing every entry of p positive, every entry of q zero, and p constant, contradicting the chosen weight. Subtraction and centering preserve every maximizing tie. Reversal negates the field, so it is nonzero on the compact symmetric incident set. Every maximizer of a nonzero mean-zero score is positive. Its norm has a positive minimum on the incident set; take m = 1 when that set is empty, in particular when B is empty.
3. **Readout.** The relative perturbation is continuous on the direction set, odd, nonvanishing and fixed on all incident directions. Images of compact maximizing direction sets supply compact label sites. At any one site, a label maximizes along every outgoing direction: on the core all ties are partner-independent; elsewhere there is at most one unit partner. Oddness and nonvanishing exclude unit pairs in every label. Compactness gives a common strict bound. Thicken each label slightly; the compact remainder has no unit endpoint, so its distances to all of K have a common strict bound. Assign the remainder one label. Close the resulting fibres for the compact five-cover.
4. **Transport.** [Transport.lean](Transport.lean) transports internal witnesses, closure, and colours through the closed isometric inclusion of the unit ball. Pairwise distances ≤ 1 persist under Hausdorff limits by simultaneous approximation of two endpoints. This proves the literal `Open5Extension.P6Extension` premise and discharges it in `Open5Guard.guarded_iff_uniform` for the actual row closure. Neither a guarded colouring nor a radius certificate is assumed in the extension.

**Negative control.** [coverage_only_triangle](Control.lean): a unit equilateral triangle has a strict core colouring and all vertices in the core. The five constant-one bumps satisfy the Lipschitz and coverage inputs and admit nonconstant weighted branch vectors, but the field is identically zero for every weight, including on an incident direction. Coverage cannot replace separation.

**Verification.** From the repository root, [combine.sh](combine.sh) checks [upstream SHA256s](UPSTREAM.sha256) and emits the pinned sources with only imports hoisted, followed by the new declarations. The strict single-thread payload is `lake env lean -j 1 -DwarningAsError=true FILE`. [Raw Lean output](lean.log): exit 0; printed axioms are limited to `propext`, `Classical.choice`, `Quot.sound`. [Artefact checksums](SHA256SUMS).

**Open:** G5 itself / the common strict cutoff on the actual row closure, and the other P6 rows; no claim that all compact sets have a strict five-cover without the core hypothesis.
