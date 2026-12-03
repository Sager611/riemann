# Fresh review 2 of CAPTURE2.md — fix check (reviewer subagent, Thu Dec  3 19:24:13 UTC 2026)

The four VF ceilings stand. V1–V6 and Corollary R’s numerical targets check out. The fixed D4 witness is valid; the claim made *after* its proof is too broad.

| First-review fix | Verdict |
|---|---|
| 1. Theorem V numbers, targets, rounding | **APPLIED** to all four table rows and targets; the approximate radii are correctly labelled. **NOT APPLIED** to the requested display assertions: `vf_capture.py:222` still converts interval endpoints to nearest `float` without checking the displayed decimals first. |
| 2. Theorem V proof and radius scope | **APPLIED.** The proof fixes \(K\) before drawing \(Q\), includes mixed cells, uses the V1 inequality, justifies squaring in V3, and projects in V4. Four fixed vertex labels per cell give the V6 factor \(40\). The theorem states the row-wise radius scope. |
| 3. I8, rigid-chord notation, threshold gap | **APPLIED** to both positivity hypotheses and to \(\kappa_v\). **WRONG** as an exact gap: \(r_{\rm vf}-0.3101\approx2.0514433644\cdot10^{-6}\), not \(=2.0514\cdot10^{-6}\). |
| 4. Failed certificate, probe, SLSQP, sharpness, scaling | **APPLIED** to the failed-certificate inference, relaxed-domain probe, restricted hub model and rejection of a uniform scaling law. **NOT APPLIED** to the four-digit agreement claim. The ratio notation still identifies certificate values with actual event counts. |
| 5. Sufficiency, D4 scope, \(T<1\) | **APPLIED** in Corollary R: measurability, possible overlap, strict targets, compact-\(X\) scope and the explicit-margin caveat are correct. The two integer-coefficient sums are \(0.9999055\) and \(0.999945\). **NOT APPLIED** in §5, which still says “exactly reduced.” |

**New issue — D4 generalization.** At \(h=0.1\), both squared endpoint norms are \(0.31\), the chord is unit, and \(D\ne0\) gives the claimed strict inequality. Nesting proves the proposition for **every** \(r\ge0.31\) with that *same* witness. But varying \(h\) via \(h^2=r-0.3\) requires \(a-h\ge0\), equivalently \(h^2\le0.1\). Thus the additional claim at `CAPTURE2.md:167` works only for \(0.3<r\le0.4\).

**OVERALL: PASS WITH FIXES.** Remaining required fixes:

1. Restrict or delete the variable-\(h\) generalization; retain Proposition D4. Distinguish the actual-chord D4 supremum from Theorem L’s relaxed radius, which bounds it above. The witness makes the **cap factor** trivial, not necessarily the layer estimate.
2. Replace “exactly reduced” with “the balanced bound suffices through \(r=0.3121\).” Apply that radius limit to the headline “above \(r_{\rm vf}\)” as well.
3. Add the rational floor/ceiling checks before `float` conversion. No Theorem V table value needs changing. For the `.3043` certificate, write “upper estimate **approximately** \(1.0335\)” or retain the safe \(1.033507\); \(1.0335\) rounds downward.
4. Call C0 a **near-converse** and mark the gap approximate. In the rigid-chord description, it is \(As^v,At^v\) that have norm \(\rho\), and \(2\rho^2(1+\sqrt6/4)\) is their **squared** separation.
5. Replace “agree … to 4 digits” with the actual comparison: at `.3110`, the candidate is `.068700` versus the ceiling `.068935` (about \(0.34\%\) apart). Label the four ratios as ratios of **certificate ceilings**, not measured \(E_{\rm vf}(X)\); the saved ratios are approximately \(33314.3,38593.0,46071.3,66242.8\).