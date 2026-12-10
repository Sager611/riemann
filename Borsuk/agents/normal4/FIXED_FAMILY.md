# Fixed normal-space families at the crux (agent a research track)

Labels: PROVED (proof here), CERTIFIED (exact computation + script), NUMERICAL.

## Setting
r ∈ [1/4, 1/3], R = √r; contact configuration P = {p_1..p_m} ⊂ S(0, R) with 0 ∈ conv P and diam P ≤ 1 (crux: m = 3,
r = 1/3, unit equilateral triangle). Outer body Ω := B̄(0, R) ∩ ⋂_k B̄(p_k, 1). Admissible body: K of constant width 1 with
P ⊂ K ⊂ B̄(0, R) (then B̄(0, R) is its circumball). N_K(y) ⊂ S³: unit outer normals at y ∈ ∂K (FS_note.md K1–K4).
**Lens** of y ∈ Ω: L(y) := {u ∈ S³ : y − u ∈ Ω} (intersection of four caps, spherically convex); Ω′ := {y ∈ Ω : L(y) ≠ ∅}.
**Fixed family**: open O_1..O_5 ⊂ S³ with O_i ∩ (−O_i) = ∅ such that every normal cone of every admissible K lies in some O_i
(the "normal-space Lemma B" of open3/CRUX_AFTER_X.md §4 in fixed form; by Proposition N it would split every admissible K).

## Lemma 1 (lenses are normal cones) — PROVED
For y ∈ Ω′: L(y) ⊂ cap(ŷ, α(|y|)), cos α(s) = (s² + 1 − r)/(2s) (crux3 L8), α ≤ arccos(1/(2R)) ≤ 30°, so diam L(y) ≤ 60°;
and there is an admissible K with y ∈ ∂K and N_K(y) = L(y). Conversely N_K(y) ⊂ L(y) for every admissible K.
Proof. S := P ∪ {y} ∪ (y − L(y)) ∪ B̄(0, 1 − R). Pairs: P ≤ 1; y, y − u ∈ Ω are ≤ 1 from every p_k; |y − (y − u)| = 1;
|(y − u) − (y − u′)| = |u − u′| ≤ 1 (angle ≤ 60°); B̄(0, 1 − R) has diameter 2(1 − R) ≤ 1 (R ≥ ½) and is within
(1 − R) + R = 1 of B̄(0, R) ⊃ S. So diam S = 1; let K be a completion (constant width 1, K ⊃ S). For x ∈ K the point
−(1 − R)x̂ ∈ K gives |x| + 1 − R ≤ 1, so K ⊂ B̄(0, R): K is admissible. y, y − u ∈ K at distance 1 ⇒ u ∈ N_K(y) (K3), so
L(y) ⊂ N_K(y); and u ∈ N_K(y) ⇒ y − u = x(−u) ∈ K ⊂ Ω ⇒ u ∈ L(y). ∎

## Lemma 2 (fixed family ⟺ closed colouring of Ω′) — PROVED
Call y, y′ ∈ Ω′ **in conflict** if L(y) ∩ (−L(y′)) ≠ ∅. TFAE: (i) a fixed family exists; (ii) open antipodal-free O_1..O_5
with every L(y) (y ∈ Ω′) inside some O_i; (iii) closed F_1..F_5 covering Ω′, no F_i containing a conflicting pair.
Proof. (i)⇔(ii) by Lemma 1. (ii)⇒(iii): U_i := {y : L(y) ⊂ O_i} is open in Ω′ (L has closed graph in the compact Ω′ × S³),
the U_i cover the compact Ω′; shrink to closed F_i ⊂ U_i; y, y′ ∈ F_i ⇒ L(y) ∩ −L(y′) ⊂ O_i ∩ −O_i = ∅.
(iii)⇒(ii): G_i := ⋃_{y∈F_i} L(y) = {u : ∃y ∈ F_i, y − u ∈ Ω} is compact and G_i ∩ −G_i = ∅; take O_i := open
ε-neighbourhood of G_i with 2ε < dist(G_i, −G_i). ∎

## Lemma 3 (conflicts) — PROVED
For y, y′ ∈ Ω: conflict ⟺ ∃ z, z′ ∈ Ω with z + z′ = y + y′ and |y − z| = 1 (parallel unit chords y → z, z′ → y′)
⟺ max{|w| : w ∈ M} ≥ 1, M := (y − Ω) ∩ (Ω − y′). In particular (a) |y − y′| ≥ 1 ⇒ conflict; (b) conflict ⇒
|y − y′| ≥ 2 − diam Ω ≥ 2 − 2R (= 0.845 at the crux).
Proof. u ∈ L(y) ∩ −L(y′) ⟺ y − u ∈ Ω and y′ + u ∈ Ω (z = y − u, z′ = y′ + u). M is convex and contains 0 and y − y′,
hence [0, y − y′], and contains a unit vector iff max |w| ≥ 1. (b): |z − z′| = |2(z − y) + (y − y′)| ≥ 2 − |y − y′|. ∎
Computation: L(y) ∩ −L(y′) = {u ∈ S³ : Au ≥ b} for 8 linear constraints with b ≥ 0 (b > 0 for the ball constraint);
so conflict ⟺ min{|u| : Au ≥ b} ≤ 1 (scale a feasible u with |u| ≤ 1 up to the sphere). Exact certificate: one rational u
with Au ≥ b and |u|² ≤ 1.

## Corollary 4 — PROVED
A fixed family gives a cover of Ω′ by 5 closed sets of diameter < 1 (Lemma 3(a) + compactness), i.e. β₅(Ω′) < 1 with closed
parts. So, unlike contacts+frame rules in position space (crux PAIR.md F3: only the unit band [1 − ε, 1] matters), fixed
normal-space families ARE subject to the far-graph (β₅) barrier of the outer body, pairs at distance > 1 included, plus the
parallel-chord conflicts of Lemma 3 at distances in [2 − 2R, 1). The remark "not subject to the position-space band barrier"
(FS_note.md, CRUX_AFTER_X.md §4) holds only for K-adapted families.

## 5. Computation (falsification test of the fixed family) — NUMERICAL, prediction not confirmed
Prediction (written 10:05 UTC before any run): the conflict graph of ≤ 3,000 CEGAR points of Ω₃′ is not 5-colourable.
- Conflict test: lensconf.c (exact KKT enumeration, then Lawson–Hanson LDP; both agree edge-for-edge on 453 and 601 points;
  validate_conf.py agrees with scipy SLSQP on 102 random pairs in the critical distance range [0.845, 1)).
- CEGAR (cegar_fixed.py, 40k candidates per round, kill points = candidates conflicting with all five classes): 6 frame-free
  chains (a21–a26) and 6 frame chains (f31–f36: Ω₃ ∩ B̄(±e₃/2, 1) ∩ B̄(−e₄/2, 1), i.e. bodies containing ±e₃/2, −e₄/2 — the
  crux frame of PAIR.md) reached 2,800–4,000 points (0.6–1.4 M edges, ≈ 30 % of them parallel-chord, the rest far pairs): all
  5-colourable, kill rate steady at 0.3–1 % of candidates (no stall, no UNSAT). Kills sit on the circumsphere zone, the contact
  balls D_k = p_k − cap(p̂_k, 30°) and the outer shell |y|² ≥ 0.26.
- cex4's far-graph CEGAR sets at t = 1.0 (t3_1_s52, t3_1_s53: 6,000 points, 3.5 M far pairs): adding the parallel-chord conflicts
  adds only 0.5 % edges (18.7k, 19.1k) and both stay 5-colourable (kissat SAT in < 1 min; conf_sat.py); likewise cex4's
  far-UNSAT-at-0.99 set (2,298 points) is 5-colourable for the conflict graph (the 0.99–1 far pairs are not conflicts).
Reading: by Corollary 4 a fixed normal family needs β₅(Ω₃′) < 1; cex4 found β₅(Ω₃) ∈ [0.99, 1.01) numerically (UNSAT at 0.99,
undecided at 1.0 after 6,000 points, stall at 1.01). The parallel-chord conflicts are too sparse to decide the borderline case.
Status: budget-exhausted (evidence neither way); the fixed normal-space question is equivalent in difficulty to, and implies,
"β₅(Ω₃′) < 1" (a fixed position rule with parts of diameter < 1 for the exact crux), which is critical.

Correction (2026-12-02 15:40 UTC): fixed_test.py's FRAME=1 adds the balls B̄(±e₃/2, 1), B̄(−e₄/2, 1) ("K contains ±e₃/2, −e₄/2"), which is
not WLOG; crux's frame Ω₃^fr is the half-spaces |x₃| ≤ ½, x₄ ≤ ½. The fixF chains therefore tested a smaller region; no claim above depends on them
(the fixA chains, frame-free, carry the budget-exhausted verdict).
