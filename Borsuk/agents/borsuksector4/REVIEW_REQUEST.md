# Open3: projection rules — review requested

**No five-part claim.** See [the complete proofs](PROOF.md). X is compact in ℝ⁴; diameter √3 and smallest squared radius ρ=3r≤1. For a fixed projection plane W, a rule with exceptions colours the points outside the exceptional classes by a function of their projection. Arbitrary ties are allowed off a dense subset of the projected image. The exception count concerns colours, not points.

## Main claims

1. **Sharp count with finitely many planar colours (§§1,4,6,8).** In general at least two exceptional colours are necessary, regardless of plane choice. Two suffice for any plane with a finite planar grid, squared diameter ≤2.9999. The lower bound uses a constant-width completion after adjoining the concentric ball of radius √3−√ρ. The support endpoints along a semicircle in the projection kernel exchange ends, forcing every one-exception rule to fail. The upper bound compares near-kernel pairs with the extremal transverse chord to place one endpoint in one of two explicit clipped quadrants.
2. **Obstruction at five colours (§9).** At every .322≤r<1/3 there is a compact example with exactly three sphere contacts for which two exceptions confined to transverse norm ≥.715 and three projection colours fail. A transverse pentagon forces an ordinary vertex; over three other projected sites, low lifts force a four-clique between fibres. Check especially the *two* lifts over each site and the perturbation to deterministic fibres. This is not a claim that the diameter graph itself contains a four-clique.
3. **Additional restrictions (§§2,3,5,7).** Three-variable cuts for one transverse chord and explicit complementary-chord bounds. One arbitrary exception plus four planar quadrants fails for every transverse chord of a single folded sphere. Even two exceptions, one confined to a diametral ball of a transverse chord, fail for another example with any finite planar palette. §7 is a simpler special case for clipped quadrants and sectors.

The lower examples have diameter √3 already before completion; completion preserves the supporting triangle but may introduce other contacts. Check the original compact examples separately from the completion.

## Checks and residual

Run `python3 check.py` in this directory for exact rational inequalities in §§3,5–9. It checks constants, not geometry. The [first-round table](TABLE.md) is numerical motivation only. No fixed fan extension or claim of a positive computer certificate.

Open: .322≤r<1/3 beyond the existing bands. For a positive proof using three projected colours, allow exceptions reaching low transverse heights or let ordinary colours vary within projection fibres. Nothing here rules out those possibilities.