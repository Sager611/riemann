# INV.md — Theorem INV: Π-rotation-invariant crux bodies at r = 1/3 split (open3b, 2026-12-03 01:55 UTC; certificate status below)

**Statement.**  Let K be a crux body at r = 1/3 (constant width 1, K ⊂ B̄(0, R), R = 1/√3, contacts p_1, p_2, p_3 ∈ K forming a unit
equilateral triangle in the plane W) that is invariant under every rotation R_φ of Π = W^⊥.  Then for EVERY β every normal cone N(y)
(y ∈ ∂K) lies in one of normal4's open antipodal-free sets O_k(β) (Prop. NC: O_k = N°_ε*(T_k(β)) ∪ cap°(p̂_k, 65.9°) for k <= 3,
N°_ε*(T_k(β)) for k = 4, 5; ε* = arccos√(5/6)); hence K splits into five parts of diameter < 1 (Proposition N, fitting form).
(Π-invariant crux bodies are the rotation bodies of 3-dimensional profiles, e.g. normal4's K_E1, the body form of the contact star —
the extremal structure of the position-space union bound.  NC(β) itself is dead in general (NC_BARRIER.md); this is a side theorem.)

**Proof.**
1. *(F-inv, reviewed)* If b_y ≠ 0 and u ∈ N(y), z = y − u: the Π-orbits of y and z lie in K, so φ ↦ |y − R_φ z|² = const − 2⟨b_y, R_φ b_z⟩
   is maximal (= 1) at φ = 0; hence b_z = −λ b_y (λ >= 0) and u_Π = t b̂_y with t = |b_y| + |b_z|; |b_z| <= ½ (the orbit of z has
   diameter 2|b_z| <= 1).  So N(y) ⊂ S(y) := {u ∈ S³ : u_Π = t b̂_y, |b_y| <= t <= |b_y| + ½, y − u ∈ Ω₃}, and |b_y| <= ½.
2. *(F-shell, reviewed)* If |y| < t* = (√5 − 1)/√6, N(y) ⊂ cap(ŷ, θ(|y|)) with θ < ε*, so N(y) fits the cell T_j ∋ ŷ.
3. *(W-plane, reviewer's analytic proof)* If b_y = 0 and |y| >= t*, the nearest contact p̂_k is within 15° of ŷ (the farthest contact
   ball gives cos(120° + δ) >= (|y|² − 2/3)/(2|y|R) >= −1/√2), and N(y) ⊂ cap(ŷ, 30°) ⊂ cap(p̂_k, 45°) ⊂ O_k.
4. *(Certificate)* For b_y ≠ 0, |y| >= t*: after the symmetry reduction (contact 3-cycle and reflection of W, Π-rotation b̂ = e_3,
   Π-reflection: W-angle of w in [90°, 150°], s = |b| ∈ (0, ½], relative angle γ ∈ [0°, 180°]) a branch and bound (cert_inv5.py =
   cert_inv4.py with a patch-size floor and error-weighted bisection; reviewer verdict on cert_inv3 'GAPS' — patch radius, projection
   certification, box gaps — all fixed in cert_inv4) shows S(y) ⊂ O_k(γ) for one k on every box, with outward margins: patch radii
   (cos at the latitude nearest the equator), Lipschitz terms for y and γ, feasible-witness upper bounds on d(u, T_k), boxes enlarged by
   1e-9, slack margin 1e-6°.
5. Proposition N: every N(y) fits some O_k(β); K splits.  ∎
**Status (2026-12-03 02:06 UTC).**  γ ∈ [60°, 180°]: certified (cert_inv4, 0 failed boxes, floating point with outward margins).  γ ∈ [0°, 60°]: NOT
certified — cert_inv5 (depth-first, 9 chunks, 19 min each) stalled at 27 % of the volume with no failed box: the sampled minimum slack
is ≈ 1.4° (inv_corner.py), and the crude y-Lipschitz bound (≈ 188°·box width) needs boxes ~0.004 wide over a large region.  A tighter
bound (exact separable maximisation of the concave constraints over y-boxes) would be the next step.  Stopped: INV concerns a dead rule
and does not move Open3.  (Checked on the way: slice cells near the T_1/T_2 wall just above |y| = t* fit with slack >= 2.1°, inv_wall.py.)
