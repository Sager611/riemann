WORKING
UTC: 2026-12-09 10:27
Claim under test: ℝ⁷ row 4, r ∈ [317/1000,3/8], via nearest-facet SNAP⁺ at λ=23/25 and a strict row-3 margin below 23/25.

- [x] @n7snap Falsification pilot complete; no witness.
- [ ] @n7snap If it survives, prove or falsify nearest-facet retention uniformly, including degenerations.
- [ ] @n7snap If retention passes, attack the margin constructively; hand off exact statement/proof and scoped TREE/NOGO lines.

Pilot prediction/decision: the entire contact star Σ₀ is admissible; p₀ consumes one colour, and seven classes must cover a radius-1/2 S⁵. The simplex-cone upper cap for the star is √(7/8)>23/25, so test the tight antipodal neighbourhoods and complementary simplex-face directions. Pilot the signed-coordinate and simplex-face orbits only (≤1,500 vertices per pilot, ≤120 seconds each); require checked UNSAT to stop the strict-margin route. SAT or timeout is not a row result. Do not increase the pool without a new forcing mechanism.

Result: both exact graphs are SAT (728 rays / 11,748 edges; 1,386 / 38,633); models checked. This finite search does not prove (B) or (A). Files: `star.py`, `pilot_*.log`. Next: derive an all-shape bound for the shift along the nearest facet normal, using opposing contact constraints for the mixed distances.
