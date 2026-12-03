WORKING
2026-12-03 03:40 UTC (date -u)
Agent fanwit (n = 4, P12: finite witnesses for fully set-dependent fans, rotation Q and apex c chosen per K).

## Current claim (falsify first)
CLAIM NW (to be written up in NW.md, proof in progress): the KKM 10-point witness theorem does NOT extend to frames with
K-dependent rotation. The round sphere S of radius 1/2 in R^4 (diam 1) blocks every fan (Q, c) at level sqrt(5/6) = 0.91287
(KKM: some cell contains a central cell, whose sphere piece has two opposite-edge midpoints at distance sqrt(5/6)), but NO finite
subset of S does (a generic rotation with central apex avoids the 10 critical points). Hence for every N there are finite sets
(fine nets of S) that block at some level T while no subset of <= N points blocks at T: no witness bound N exists.
Admissible versions planned at the crux points (r = 1/3): three contacts + 3-sphere of radius 1 - 1/sqrt3 at the circumcentre
(level 0.7717), and the contact star X_0 = {p_0} U Sigma_0 (level 0.8881 if the 4-part partition bound for S^2 holds).
Positive by-product planned: robust witness lemma (finite witness with N = 10 x (delta-net of O(4)) when cells are enlarged by
sqrt(5/2) R delta), and its sharpness from NW.

## Predictions / decisions
- P-NW (03:40): NW holds exactly as stated (proof on paper + numerical sanity check sph_check.py). Decision: if it holds, item 1
  (bounded witness theorem) is false and item 2 (finite certification at crux points) is impossible as stated; the node's answer
  becomes the barrier of item 3. Stop trigger: an error in the KKM monotonicity step or in the uniqueness of the maximal chord.
- P-X0 (03:40): best fan on the contact star X_0 is the tetrahedral fan, value 0.8881 (+-0.002 numerically). Decision: whether the
  admissible non-attainment example can be stated at level 0.888 (X_0) or only at 0.772 (sphere at the circumcentre).

## Files
(none yet)

## Next
NW.md (statement + proof), sph_check.py (numerical check), X_0 optimisation, reviewer.
