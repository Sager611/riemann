# Second review of LAYER.md (§10 E_T version, Corollary L2, DFS certifier) — fresh reviewer, 2026-12-03 ≈17:57 UTC (run f1a8b938)

**Overall: PASS WITH FIXES.** The short-chord argument, the δ² rescaling, and the DFS coverage argument are sound. The fixes concern
reported precision, not the five-part conclusion or the exponent.

**A — PASS WITH FIXES.** From p̄² = L/5 − a/4 + b + c and 4|m|² = p̄² + 5a/4, one gets |m|² = L/20 + (a + b + c)/4. Substituting into
|m|² + L/4 + |φ_u| ≤ 3/10 + δ gives (*) with coefficient 6/5. For (D1′), the support inequalities give |φ(d*) − ⟨m,d*⟩| ≤ (1 − ⟨u,d*⟩)/2,
exactly the stated bound. For (D4′), averaging the two squared cross-chord distances gives |m − m_K(d*)|² + |u + d*|²/4 ≤ 1, yielding the
claimed estimate. Squaring the resulting midpoint-norm lower bound is legitimate because the code checks mlow > eps. Sections 4–6 then
apply with the new constants: the random direction is still the unit d*, not the shorter u. If E_T < 1, some rotation has zero bad
cells. Compactness makes each nonempty closed-cell intersection attain its diameter, hence its diameter is strictly below T. Assign
boundary ties to one cell to obtain a disjoint partition. Write T = √0.999 ≈ 0.99950, not equality to the decimal. The last tabulated
row supports conservative floors 0.07248 and 0.31327, not 0.0725 and 0.3133.

**B — PASS WITH FIXES.** Writing d′ = (b′ + c′ − a′/4)/(p̄ + λ) gives p̄ − λ = δd′. Thus om1 and ta1 are Ω/√δ and τ/√δ; spp1 uses the
slack divided by δ, b1/pm2 for the bound on Σμ/δ, and √δ√(3a′/4) for the coordinate bound. eps1, r1, margin, and pm2 follow with the
stated powers. No division by δ remains; including zero in the certificate box is valid. The unscaled feasible domains are nested, so
the radius upper bound, gradient lower bound, and admissible tube radius certified at δ_max can simply be reused throughout. No
monotonicity of numerical optimizer outputs is needed. Rationalizing g gives the claimed inequality for 0 ≤ x ≤ x_max < 1. The scaled
margin output supports 0.0725, not 0.0726.

**C — PASS WITH FIXES.** Assuming the previously used I operations enclose their real results, successful DFS certifies every feasible
point. Children share their split endpoint; negative upper slack excludes the whole box; every other successful leaf passes the
requested one-sided comparison. Width and box limits return failure, never success. Sampling and float target adjustments select
propositions to test; they do not prove them. The final interval assembly is sound at the stated equal mp/iv precisions. The
approximate arctangent only proposes a radius; interval tangent checks it. The 10⁻¹² shrink more than covers binary64 conversion error
for the positive normal g1 and F here. E_lt_1=True directly certifies L3. One remaining certificate fix: _up(float(endpoint), n) is not
directed rounding: both conversion and multiplication before ceil can round down. Thus the printed strings are not, by themselves,
interval comparisons proving the exact decimal ceilings. Before conversion, assert E.b <= (iv.mpf(994218)/1000000).a and
C.b <= (iv.mpf(542467)/10).a for the named runs. This distinguishes the sharp reported decimals from the already robust conclusions
E_T < 1 and E_1 <= 54300 δ².

Fixes applied (chords4, 18:00 UTC): floors 0.07248 / 0.31327 / 0.0725; T ≈ 0.99950; nested-domain reuse stated; code asserts
E.b ≤ 0.994218 (run: claim_ok) and C.b ≤ 54,300 (delta2.out rerun); Corollary L2 stated as C ≤ 54,300.
