# Review request: direct three-contact band

**Scope.** No universal .9999 result is claimed. [TABLE.md](TABLE.md) compares the rules numerically; [PLAN.md](PLAN.md) is a conditional certificate plan. The new exact claims in [PROOF.md](PROOF.md) concern how phase obstructions for the E5 classifier can and cannot coexist.

Please test these claims independently:

1. At .322 extreme and the endpoint, a single fixed list blocks a continuous arc ≥20°. Different compatible lists can block a triple of equally spaced phases. At 1/3 even 0°,90°,180°,270° simultaneously fail in one discrete frame, **not** necessarily after reflection. Check the offset alternative, closed-cell sign convention, 1448 directed comparisons, contact enclosures and rational phase test. Recompute the witnesses from [blocks.tsv](blocks.tsv) and [multi.tsv](multi.tsv) without trusting numerical fits.
2. Uniformly on the full band, one fixed labelled list is confined to a phase interval <215°. For three phases 120° apart the specified four labelled pairs cannot all be matched to the first list within .005. Audit the contact enclosure over all intermediate triangles, matching quantifiers, two-cycle inequality, integer domains, endpoint symmetry, deletion soundness and overflow in [arcbox.cpp](arcbox.cpp).
3. Rebuild and replay the commands at the end of PROOF.md; compare [box.tsv](box.tsv). The nonempty and timeout rows are not evidence of feasibility. The eight-frame penalty search is not an interval certificate or a positive lower bound on the loss.

The intended implication for all sets requires excluding every full phase cover. The eight-frame test is sufficient if empty; a feasible eight-frame test alone would still not be a counterexample to E5.
