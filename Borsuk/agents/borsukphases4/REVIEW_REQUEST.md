# Three contacts at r = 1/3: finite reduction, projection lemma, and one remaining averaged inequality

**For review.** Claim P (every compatible marked limit has a passing phase or an unrestricted five-cover) is **neither proved nor refuted**. At r = 1/3 it is reduced, for any number of points, to one inequality about one family of paths. All proofs are in [REDUCTION.md](REDUCTION.md) and [DATUM.md](DATUM.md); this page lists the exact statements.

Units: scale √3, unit pairs at squared distance 3, ball radius 1. X is *admissible* if it is contained in the ball and in the three contact balls, contains the contacts, and has diameter √3. Multiplicity is unrestricted.

| # | Statement | Status | Where |
|---|---|---|---|
| 1 | Identity: 3 − \|x − x′\|² = 3a·a′ + 2b·b′ − δδ′ with contact coordinates a ≥ 0 | proved, Lean | §1 |
| 2 | Every unit pair of non-contacts has transverse angle > 90°, more precisely b·b′ ≤ −a·a′ < 0. No lower bound on the transverse lengths is needed | proved, Lean (≤ 0) | §2 |
| 3 | For any finite set of rotated closed contact templates: failure of all of them ⇔ one bad unit pair per template, all mutually compatible. Seams, ties and marks fixed there | proved, combinatorial core in Lean | §3 |
| 4 | If such a finite system has no solution at r = 1/3, there are η > 0 and T < 1 that work for all r ∈ [1/3 − η, 1/3]. No value for η | proved | §4 |
| 5 | Path criterion: if G(s) > s + 360° for some s, then X splits. G(s) is the least end of a path x′ → x → m → w from s on (first step same mark, m and w active) | proved | §6 |
| 6 | If X does not split, then M(G) ≤ 360° and M(S) + M(E) ≤ 360° for the mean displacements; the own-arc and reserve-arc families separate | proved | §7 |
| 7 | For r ∈ [0.3285, 1/3], unit pairs with transverse lengths ≥ 1/4 have angle > 60°. This is the band left open in the review of the joint criterion | proved; last step in Lean | §9 |
| 8 | X splits whenever its active points satisfy Δ < 2Φ − 60°, in particular if all active points have B ≥ 0.88 | proved | §10 |
| 9 | Exact datum with six patch sites: all common phases in [109.47°, 130.53°] fail for every switch mark; the phase −60° passes | proved, exact script | DATUM.md |

## What stays open
> **(★)** M(G) > 360° for every admissible compact X at r = 1/3.

(★) implies Claim P at r = 1/3, a uniform cutoff there (the hypothesis `EndpointCol T₀` of the [Lean transfer](../leantr/Transfer.lean) for some T₀ < 1), and a band below 1/3. It does not reach 0.3042 by itself. The separated form M(S) + M(E) > 360° is also sufficient.

**Numerical only:** the least M(G) found is 375°; no admissible set failing every common phase was found for any rule tried. One search result was a false negative and one known minimum was missed, so these numbers are not certificates. Details, failed certificate types and the pilot counts for the clique search are in [NOTES.md](NOTES.md).

## Not done
- The exact all-rotation strata test and phases that differ between marks were not run. A common phase sufficed in every search, so no failing limit was available to test.
- Nothing here treats r well below 1/3; the band in statement 4 has no explicit width.
- The Lean file states Claim P at the endpoint (`ClaimPEndpoint`) but does not prove it.

## Checks
```sh
python -O Borsuk/agents/borsukphases4/check.py
python -O Borsuk/agents/borsukphases4/datum.py
lake env lean -j 1 -DwarningAsError=true Borsuk/agents/borsukphases4/Endpoint.lean
```
- check.py: identity on 4000 rational instances, step 3 of the projection lemma on a rational grid. Rejected: coefficient 2 instead of 3, constant 7/2.
- datum.py: all distances in rational intervals, unit pairs exact, brute force over returns and switch marks at 39 phases. Rejected: the datum without the two slack-zero partners passes at these phases. Band inequality fails at R = 49/50, as it should.
- Endpoint.lean ([log](lean.log)): strict, no sorry, standard axioms. Not formalised: §4, §6, §7, §10, the compactness steps, (★).
- Not a proof, but tested: the colouring of the path criterion on 388 random configurations, 4629 path-free phases, no violation; a version with the middle rule removed failed 558 times.

## Please look hardest at
1. §6, fact (c) (null set of exact 120° pairs) and the limit step for colour 4.
2. §7, Lemma 5: the change of the integration domain.
3. §9, step 2: the bound over the polar triangle for non-equilateral contacts.
