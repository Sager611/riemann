WORKING
2026-12-02 10:05 UTC
ORCHESTRATOR (review 2026-12-02_0820): Open4 = X-dependent, NON-equivariant rules; test ONE partition lemma against exact compatible
adversaries (diameter-1 sets) before any sweep; state the compact bridge (crux SR/FS) of every finite-only result.

LEMMA UNDER TEST — SQ (sign-quotient colouring at the four-contact crux; non-equivariant, X-dependent):
Setting crux4: r = 1/3, contacts q_i = ⅓(±1,±1,±1) (even sign patterns), Ω = B̄(0,1/√3) ∩ ⋂B̄(q_i,1) ∩ {x4 ≤ ½}; admissible X:
finite, X ⊂ Ω, diam X ≤ 1, q_1..q_4 ∈ X. Closed classes: contact caps Z_i = Ω ∩ B̄(q_i, ρ0) (ρ0 = 0.05) and the 22 sign classes
S_σ = {x ∈ Ω \ ⋃B(q_j, ρ0) : σ_i μ_i(x) ≥ 0, σ_5 x4 ≥ 0} (μ = barycentric coordinates of the H-projection); every class has
diameter < 1 (S_σ ≤ √(8/9) by L11(d), Z_i ≤ 2ρ0). Quotient Q(X): classes a ≠ b adjacent iff X has a unit pair x ∈ a, x′ ∈ b.
CLAIM: Q(X) is 5-colourable for every admissible X (then colouring whole classes splits X; the colouring is chosen per X and breaks
the T_d symmetry). COMPACT BRIDGE: finite ⟹ compact admissible Y (a non-5-colourable Q(Y) is realised by finitely many pairs);
unions of closed classes with no unit pair are closed of diameter < 1; for K of constant width 1 with this circumball/contact
tetrahedron and max x4 ≤ ½, Y = V̄ ∪ {q_i} ⊂ K ⟹ V̄ is a union of 5 sets of diameter < 1 ⟹ (crux Lemma P + Theorem SR) K splits;
finite V: Theorem FS directly.
PREDICTION (before compute): SQ FAILS — the class-conflict graph is dense (upper edge-bulge classes pairwise > 1 apart = K6; cross-side
classes all conflict), so an exact compatible adversary (sqadv.py: grows admissible X by unit pairs between same-coloured classes,
re-colours Q by SAT) reaches χ(Q(X)) = 6 within 300 points in ≥ 2 of 3 seeds; G(X) itself stays 5-colourable.
STOP TRIGGER: (a) failure found ⇒ record the realised 6-chromatic class pattern as a barrier for sign-class rules, refine the classes
ONCE along that pattern (SQ′) and retest with the same adversary; if SQ′ fails too, stop the quotient route. (b) no failure in 3 seeds ×
300 points (STALL or cap) ⇒ SQ survives; attempt a proof via the 6-critical subgraphs of the 26-class conflict graph (finite
realisability), no parameter sweep.
RESULT (09:00 UTC, numerical, exact-compatible to 1e-12): SQ FAILS as predicted — 4/4 seeds UNSAT at N = 59–108 (sqadv.py), G(X)
5-colourable; minimal cores are K6's: a same-side triangle of bulge classes on each side + all nine cross edges (m4_structure.md §G).
SQ′ (the one refinement): bulge classes split by their largest non-negative barycentric coordinate (P_k, F_{i,j}, E_{ij,k}; 60 classes).
Same-side conflict table (pieces4b.py, AWS): 102 conflicts among 28 pieces per side, NOT bipartite (e.g. F0,1 ~ F1,2 ~ F2,0 ~ F0,1).
PREDICTION for SQ′: fails as well (same-side triangles survive the refinement). Trigger as above: if it fails, stop the quotient route.
RESULT (09:55 UTC): SQ′ FAILS — random growth STALLed (4/4, N 178–263; false signal), but the K6 pattern adversary (k6adv.py) realises
≈ 118 of 576 (triangle, triangle) K6 patterns by 34-point admissible sets (contacts + 30; edge pairs exactly 1, max distance 1 + 5e-14;
verified independently; G(X) 5-colourable). QUOTIENT ROUTE STOPPED (trigger). Barrier (numerical, exact-compatible): no rule that
colours fixed closed classes (sign classes or their nearest-vertex refinement) splits all admissible crux4 sets.
SCOPE (orchestrator, review 2026-12-02_0420): FOUR contacts (m = 4), r ∈ [0.3, 0.369) — extend crux's T4 (certified r ≥ 0.369) downward, or reduce m = 4 to the other types.

MAIN RESULTS THIS ROUND (details: m4_structure.md):
- CERTIFIED (kissat + drat-trim "s VERIFIED", independent Fraction re-check; reviewer: logic NO GAPS): at the regular four-contact
  configuration with r = 1/3 (contacts ⅓(±1,±1,±1)), every T_d-equivariant closed 5-cover of Ω₄ = B(0,1/√3) ∩ ⋂B(q_i,1) ∩ {x4 ≤ ½}
  (one invariant part, four parts permuted with the contacts) has a part of diameter ≥ 1.009. So every intrinsically defined
  contacts-only rule that treats the four contacts alike (T4's cap rule and all its symmetric deformations: top caps, axis cones, …)
  fails there; working rules must single out a face. Files: symcert.py, symcert_check.py, cert/sym_third_1009.*.
- numerical: sampled colourings restricted to C₃ symmetry (one distinguished contact) reach ≤ 0.98 (r 0.32), ≤ 0.99 (0.33, 1/3), like
  the unrestricted optimum, while S₄/A₄/V₄-equivariant ones are ≥ 1.01–1.02. The good C₃ partition is a FACE (type-3) partition:
  3 twisted contact sectors for the face + 2 b-caps (top/bottom) covering the distinguished contact's side.
- proved (reviewer NO GAPS): the short-edge family (crux's extremal T4 configurations) is the type-3 crux triangle lifted to height
  h = √(r − 1/3) with the fourth contact mirrored; h → 0 is the type-3 crux; |q3 − q4|² = 36h²/(1+12h²). Sampled β₅ decreases from
  ≈ 1.0 (h = 0) to [0.96, 0.97] (h = 0.178); T4 starts at h = 0.188.
- proved (reviewer NO GAPS): lens-vertex pairs (partners of two contacts) have ρ + ρ′ ≥ 55.9° > 48.19° at r = 0.33: Theorem L fails on
  the same sets as T4's cap rule.
- numerical: T4's rule family dies in the whole band (regular 1.002–1.037 for r 0.30–0.35, peak at 1/3; light-contact pyramids up to
  1.045; short-edge 1.030 at 0.36); top-cap, cone and slab (frame-dependent C) variants do not help.
- numerical: sampled β₅ (far graph): regular [0.94,0.96] (0.30), [0.96,0.98] (0.32), [0.98,1.0] (0.33); short-edge [0.98,0.99] (0.34–0.355),
  [0.97,0.98] (0.36), [0.96,0.97] (0.365). Fixed contacts-only rules have ≤ 1–2 % room near r = 1/3 for EVERY configuration type.

READING / RECOMMENDATIONS:
- m = 4 does not reduce to other types as a black box; it reduces at the level of rule shape: good m = 4 rules are face (type-3)
  rules, and the short-edge family is the h-deformation of the type-3 crux. Suggest: state crux's type-3 lemmas for a lifted
  triangle (centre at height h ≥ 0 over the contact plane, plus the extra contact's ball) so one lemma family covers m = 3 and m = 4.
- Near r = 1/3 fixed rules have ≤ 1–2 % room for all m = 4 configurations (regular included), so X-dependent arguments (crux's
  planned b-sector lemma) are needed there too; above ≈ 0.355 refined fixed rules may still extend T4 slightly (shaving; not pursued).
- Suggested NOGO lines: (1) symmetric (T_d-equivariant) contacts-only rules for m = 4 at r = 1/3 — certified ≥ 1.009; (2) T4's cap
  family below 0.355 (regular) / 0.3685 (short-edge) — numerical; (3) Theorem L on lens-vertex pairs — proved.

CURRENT STEP: band version of the symmetric test (crux's band principle: only distances in [1 − ε, 1] matter) at r = 1/3 and 0.32.
PREDICTION: symmetric band colourings are UNSAT for ε ≥ 0.01 at r = 1/3 (the symmetric NOGO survives the band principle).
STOP TRIGGER: if symmetric band colourings are COL at ε = 0.01, record that the NOGO is diameter-only and do not pursue band rules
further (that is crux's Lemma B line).

Earlier results (lemmas.md, anatomy.md): L1–L10 (Theorem T at r = 3/10, Theorem L, radial cap, normal-cone reformulation …).
Paused: lean/EndpointT.lean. Caveat for the Lean obligation Mid4: completion can raise r out of [3/10, 3/8].
