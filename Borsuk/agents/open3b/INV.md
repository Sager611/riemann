# INV.md — Theorem INV: Π-rotation-invariant crux bodies at r = 1/3 split — CERTIFIED (floating point) 2026-12-03 03:27 UTC (open3b, started 2026-12-03 01:55 UTC; certificate status below)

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

**Hard corner located (2026-12-03 02:31 UTC).**  The B&B stalls near y* = ((R/2) e(150°), ½, 0): a circumsphere point (|y*| = R) with the maximal Π-part
|b| = ½ on the bisector between contacts 1 and 2.  SLSQP (300 starts) over the slice cell gives min slack 0.5167° for k = 1 and k = 2
(minimiser u = (−0.35, −0.2598, 0.9, 0), d(u, T_k) = 23.578°, 105.06° from p̂_k; γ-independent), so the slice cell fits with a thin but
positive slack; earlier sampled minima (2.16°, 1.40°) over-estimated it.  cert_inv5's patch floor 0.6° (patch radius ≈ 0.42°) left no room;
cert_inv6 bounds the y-dependence exactly (separable concave maximisation), cert_inv7 lowers the floor to 0.2°.
PREDICTION P-INV2 (written 2026-12-03 02:31 UTC, before the remote runs ci8_0 … ci8_11, γ ∈ [0°, 60°] in 5° chunks, MAXD 60): every chunk finishes with
0 failed boxes within 3 h.  Stop trigger: the 3 h limit (TLIM) or a failed box at MAXD (then evaluate it exactly; a true misfit of a
slice cell would refute this proof of INV, not Π-invariant bodies' splitting).

**Update (2026-12-03 03:08 UTC).**  γ ∈ [45°, 60°]: certified (cert_inv7, ci8_9–11, 0 failed boxes).  γ ∈ [0°, 45°]: cert_inv7 too slow at the corner
(≈ 2 boxes/s); probe: boxes around y* certify at y-width 0.005 and γ-width 0.25° (cert_inv8: adaptive patch refinement, 2° coarse
patches split only where the slack margin is <= 0, floor max(0.1°, γ-error); bisection weights 40/unit (y) and 0.5/° (γ)).  Relaunched
as ci9_0 … ci9_8 (5° chunks, 4 h limit).  P-INV2 amended accordingly (same prediction: 0 failed boxes; stop at the time limit).

**RESULT (2026-12-03 03:27 UTC): all of γ ∈ [0°, 180°] certified with 0 failed boxes and an empty stack** (18 runs, none hit a time limit):
[0°, 45°] cert_inv8 (ci9_0 … ci9_8; 1,539–1,975 boxes per 5° chunk, <= 697 s), [45°, 60°] cert_inv7 (ci8_9 … ci8_11), [60°, 180°] cert_inv4
(ci4_3 … ci4_8).  Reviewer on cert_inv8 (2026-12-03 03:27 UTC): exclusion bound, patch radius, 'near' filter and the adaptive refinement (one colour,
children tile the parent, floor rejects) are sound in exact arithmetic; gaps: (i) a time-limited run must also show an empty stack —
checked: no run printed 'time limit reached', so each loop ended with an empty stack; (ii) floating point — acos(clip(dot)) + 1e-9° is not
an outward angle bound when the dot rounds to 1 (hidden angle of order 1e-6°), and NaN slacks would not fail closed — not shown to affect
any box (accepted boxes have slack margins far above 1e-6° except at the patch floor), but not excluded either.
**Label: CERTIFIED (floating-point branch and bound with outward Lipschitz margins; not interval arithmetic).**  Theorem INV is a side
result: Π-invariant crux bodies (rotation bodies of 3-dimensional profiles, e.g. K_E1, the body form of the contact star) split; it does
not touch C15*-type bodies and does not settle Open3.
