# Review request 3 (agent jointcap) — verdict per claim: PASS / PASS WITH FIXES / FAIL, exact flaw
Context: DERIV.md §12 (Theorem B, reviewed in review_2.md, fixes applied) and §13 (new, read lines 200–245 only).
K_★: h = ½ + P/16, P = Re z₁³ + Re z₂³; constant width 1, |m_★| ≤ 3/16 < √(1/20), E₁(X_★) = 0 (§8, review_1 PASS).

D1 (X_★ circumcentred). The rotations by 2π/3 in the (u₁,u₂)- and (u₃,u₄)-planes fix P, hence K_★ and X_★ = K_★ ∩ B̄(0,R); only 0 is fixed
by both, so the circumcentre of X_★ is 0. x_★(e₁) = (9/16)e₁, 81/256 > r, 0 ∈ int K_★ ⇒ X_★ meets ∂B(0,R) ⇒ circumradius² = r (r < 81/256).

D2 (jet realisability + forced agreement). For any constant-width-1 K′, direction d′, and w with a strict witness (x,y) on the orbit sphere of
(φ_{K′}(d′), |m_{K′}(d′)|): rotate K′ (d′ ↦ d_σ, m_{K′}(d′) ↦ w); Y := {x,y} ∪ (rotated ∂K′ near w ± d_σ/2) has diam ≤ 1; its completion has K′'s
chords near ±d_σ, hence the same local support function. On the open forced set D_★ = {|m_★|² + |φ_★| < r − ¼} all completions of X_★ have
K_★'s chords (K3). So every single-direction region rule's bound for X_★ is ≥ 15·(1/2π²)∫_{D_★} ψ_r(φ_★, |m_★|) (null-set caveat as §12).

D3 (cert_kstar.py soundness, ~150 lines, read it). z₁ = cos η e^{iξ₁}, z₂ = sin η e^{iξ₂}; dvol(S³) = sin η cos η dη dξ₁ dξ₂; data depend on
(η, cos3ξ₁, cos3ξ₂) so ξ₁, ξ₂ ∈ [0, π/3] carry 36 copies; weight per cell (sin²η_hi − sin²η_lo)/N_ξ² (total 1). φ = P/16,
|m|² = (9(cos⁴η + sin⁴η) − 8P²)/256. Interval images: endpoint cos/sin by mpmath intervals rounded outward; monotonicity on the cell
(cos η ↓, sin η ↑ on [0,π/2], cos3ξ ↓ on [0,π/3]); products by 4-corner min/max; pad 1e−12. Forced test on upper bounds. ψ lookup: min of the
certified ψ_low over every box the image (|φ|, |m|) meets; 0 if it leaves the grid. Uses ψ(−s,ℓ) = ψ(s,ℓ) (review_2 C4).

D4 (cert_verify2.py = cert_verify.py with |m| intervals: ρ = √(L² − S²), check s_hi < l_lo; output exact rational lower endpoints per box).

D5 (labels). Outputs: r = 0.315: 50151/50151 cells, charge ≥ 1.239811 (stated ≥ 1.2398); r = 0.3145: 44768/44768 cells, ≥ 1.016899
(stated ≥ 1.0168). Numerical crossing 0.3136 stays NUMERICAL. Claimed: r_𝓡 < 0.3145 for circumcentred sets (CERTIFIED).
Return verdicts only (the parent writes review_3.md).

