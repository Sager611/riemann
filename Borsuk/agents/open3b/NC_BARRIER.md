# NC_BARRIER.md — contact-anchored normal covers fail at the three-contact crux (open3b, 2026-12-03 01:22 UTC)

**Statement.**  Let R = 1/√3, contacts p_k = R p̂_k (k = 1, 2, 3; unit equilateral triangle in the plane W), Π = W^⊥.  For α ∈ [−30°, 30°]
and β ∈ S¹ let V(α, β) be the regular simplex with V_k = (√(5/6) R_α p̂_k, (cos β, sin β)/√6) (k <= 3) and V_4, V_5 ∈ Π (the anchored
family; α = 0 is normal4's Prop. NC frame), T_k its Voronoi cells, and for 0 <= ε <= ε* = arccos√(5/6) and 0 <= ρ <= 90° − ε (the
ANTIPODAL-FREE members: then every O_k below is antipodal-free), O_k = N°_ε(T_k) ∪ cap°(p̂_k, ρ) (k <= 3), O_k = N°_ε(T_k) (k = 4, 5).
Then every crux body K ⊇ C15* has, for every such (α, β, ε, ρ), a boundary point whose normal cone lies in no O_k.  In particular
normal4's NC(β) (α = 0, ε = ε*, ρ = 65.9°) fails for every β: Conjecture NC (open3b) is false and this anchored simplex family cannot
settle Open3.  (Not refuted: Proposition N, Open3, or covers of other shapes.  Without antipodal-freeness the statement is false, e.g.
ρ = 180°.)

**C15*** = contacts ∪ {poles y_i = (0, R e(120° i))} ∪ {crowns y_i − u_ik, u_ik = (−½ p̂_k, (√3/2) ŷ_i)}: 15 points of the circumsphere,
pairwise distances <= 1, 33 unit pairs (exact, ℚ(√3); BARRIERS.md, reviewer).  Crux bodies K ⊇ C15* exist: C15* ∪ B̄(0, 1 − R) has
diameter 1 and every constant-width completion lies in B̄(0, R).  In every such K, N(y_i) ⊇ {ŷ_i, u_i1, u_i2, u_i3, y_i − y_j (j != i)}.

**Proof for 60° < ρ <= 90° − ε (Lemma CAP60, PROVED; reviewer: sound; it needs only that all five O_k are antipodal-free).**  ∠(−u_ik, p̂_k) = 60°, so −u_ik ∈ O_k and, O_k being antipodal-free,
u_ik ∉ O_k: no pole fits O_1, O_2, O_3.  Two of the three mutually diametral poles would share O_4 or O_5, which would then contain
y_i − y_j and y_j − y_i.  ∎ (any antipodal-free O_4, O_5).

**Certificate for 0 <= ρ <= 90° − ε* (CERTIFIED; quantifiers: for every (α, β)-box, SOME pole i, and for EVERY colour k a witness
u_ik; c15_arcs.py, mpmath intervals, reviewer gaps fixed, remote run arcs30b).**  For each 1° × 1° box
of (α, β) and each k, a witness u ∈ N(y_0) and n = Σ_j λ_j (V_k − V_j), λ >= 0, with max_box ⟨n, u⟩ + |n|/√6 < 0 give d(u, T_k) > ε* >= ε;
⟨u, p̂_k⟩ <= ¼ < sin ε* keeps u outside every cap of radius <= 90° − ε*.  Pole 0 blocks 124 of 360 β-boxes for every α-box; the
120°-symmetry of C15* shifts this to poles 1, 2 and the three copies cover all 360.

**Row** (r = squared circumradius).  For r < 1/3 no three points are mutually at distance 1 (a unit triangle needs a ball of radius
1/√3), so the three-mutually-diametral-pole argument has no analogue (odd cycles of length >= 5 are not excluded).  The tested pole
blockers (three poles on the circumsphere at 120° with the largest admissible W- and Π-crowns) cover only 93 % / 86 % / 83 % of β at
r = 0.33 / 0.325 / 0.32 (NUMERICAL, nc_row_block.py; these configurations only); cex4's CAP-optimal pentagram configurations
(odd_cap.py) block no β at r = 0.30, 0.32, 1/3 (max depth −2.33°; cex4, PAIR.md); cex4 independently reproduced C15*'s +2.14° depth.  Not needed to refute the conjecture, since r = 1/3
belongs to the row.

**Correction.**  open3b's earlier numerical support for NC ('fits every hard set', NORMAL.md N2–N8) used random samples of cells and is
withdrawn: in the cases examined the misfits live in thin regions at the partner-direction vertices (NUMERICAL observation).
Files: NORMAL.md (N9, N10), c15_depth.py, c15_check.py, c15_depth2.py, c15_arcs.py, nc_row_block.py, crown_exact.py, BARRIERS.md.
