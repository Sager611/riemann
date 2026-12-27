# Open3, .32 ≤ r ≤ .322 — review requested

**Claim.** Every compact diameter-one X ⊂ ℝ⁴ whose smallest enclosing sphere has squared radius r ∈ [.32,.322] and three contacts of X surrounding its centre admits a cover by five compact sets of diameter ≤ .999984. The cover works for the whole three-contact body. By scaling, a strict five-part split follows also for .322 < r < 9660/29999.

**Status:** certified twice under the rounding assumptions in the [previous review](../borsukband4/review/R2_2026-12-27.md); new interval awaiting independent review. Not Lean-checked.

**Proof and replay:** [PROOF.md](PROOF.md) in full, including its cited fan and derivative lemmas. Normalise to ρ = 3r. Order the contacts by a longest side. Their parameters lie in the closed triangle σ ≥ 235.77°, δ ≥ 0, 3σ+δ ≤ 720°. The 17 boxes in [fans.txt](fans.txt) cover this triangle and .96 ≤ ρ ≤ .966. Their bearing arcs cover every fibre. The radial corner bound reduces distances within a colour to max(ρ,D), and [both checks](CHECKS.txt) give D ≤ 2.9999 throughout every box. Divide by 3 and take square roots. The scaling corollary shrinks all three contact distances by √(.322/r) before applying the **body** cover.

Please check the enlarged angular box b035, doubled η counts in b033 and b035, use of the derivative bounds above .96, closed seams and absent colours, both exact coverage arguments and the mutations. Check the separate five-sector necessary condition at the end of the proof; it is not an input to the certificates.

**Open:** no certificate for the remaining gap from 9660/29999 to the unspecified endpoint band near 1/3. No assertion about sets requiring four or five supporting contacts.