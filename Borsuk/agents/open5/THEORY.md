# Theory notes (agent a research track): blocking structures of fans near r = 3/10, apex shifts, a free-apex target

Labels as in NOTE.md. Fan: regular simplex directions v_0..v_4 (⟨v_s, v_t⟩ = −1/4), rotation Q, apex c; cells C_s(c) = c + Q·C_s,
C_s = {z : ⟨z, v_s⟩ ≥ ⟨z, v_t⟩ ∀t}. Edge midpoints of the cell tetrahedra (on S(0, R)): M_xy ∝ −(v_x + v_y), x < y (10 points, the
Petersen graph P on 2-subsets: M_xy, M_zw adjacent iff {x,y} ∩ {z,w} = ∅, angle arccos(−2/3) = 131.81°; otherwise 80.41°). The 15
critical chords of the fan (ub M1, Lemma C) are the Petersen edges; edge {xy, zw} is a chord of the cell s = [5] ∖ {x, y, z, w}.

## Lemma PB (Petersen blocking structures; proved by enumeration, petblock.py)
Choose one critical chord in each of the five cells (3⁵ = 243 choices). The 10 endpoints span an induced subgraph of P whose edges are
exactly the five chosen chords iff the choice is one of 27: 15 "double stars" (6 points, two adjacent hubs of degree 3: e.g. chords
12–34, 02–34, 01–34, 04–12, 03–12) or 12 induced 5-cycles (5 points). (Proof: exhaustive check of the 243 choices; the types are the
S₅-orbits.) At the exact critical geometry (apex 0, r ↓ 3/10, chords of length √(10r/3)) every other choice contains a Petersen-adjacent
non-chord pair, at distance √(10r/3) > 1. Petersen's K_c (low5) is the union of all 27 structures for the contact-aligned fan.
Caveat (why this does not give a proof by itself): near-critical chords may slide along the cell edges by O(√δ) (δ = r − 3/10) at a
second-order length cost, while the incompatibility margin of the other choices is only √(10r/3) − 1 ≈ (5/3)δ; with tolerances all 243
choices can be compatible.

## Lemma S (apex shift; first order, proved for the critical chords)
Write x = c + z (z in apex coordinates). |x|² ≤ R² becomes |z|² ≤ R² − 2⟨z, c⟩ − |c|². In ub's Lemma C (cell t, chord x, y with slack
identity 4|m|² − ℓ²/5 = a + b + c′) the two constraints |x|² ≤ R² + α_x, |y|² ≤ R² + α_y give a + b + c′ ≤ 4δ_eff + (6/5)(1 − ℓ²) with
δ_eff = δ + (α_x + α_y)/2. At the critical chord of cell t, α_x + α_y = −2⟨x + y, c⟩ − 2|c|² = −4 s₀⟨Qv_t, c⟩ − 2|c|² (s₀ = 1/√20), so
  δ_eff(t) = δ − 2 s₀ ⟨Q v_t, c⟩ − |c|²,   Σ_t δ_eff(t) = 5δ − 5|c|²   (Σ v_t = 0).
Consequences (first order in the tolerances): (i) moving the apex to c = κ Q v_s gives δ_eff(s) = δ − 2s₀κ − κ² and δ_eff(t) = δ + s₀κ/2 − κ²
(t ≠ s); κ = √5 δ (= δ/(2s₀)) empties cell s of far chords and leaves the other cells at δ_eff ≤ 1.25 δ; (ii) a common apex c* with all five cells holding far chords satisfies
⟨Q v_t, c*⟩ ≤ δ/(2s₀) for all t, i.e. c* lies in a simplex of size O(δ) around 0. So a KKM blocking set (KKM.md) at level T near
r = 3/10 consists of five near-critical chords, one per cell, at an apex O(δ) from the centre.
Second-moment use (numbers): with M1's per-event bound g the free-apex bound is ≈ 10·(3g)² + 20·(3g)²·1.25 = 270 g² vs M1's 15 g; it beats
M1 only where 15 g < 0.83, i.e. it extends M1's δ by a factor ≈ 1.5 at most. A real gain needs correlation (capacity) control.

## Conjecture F (free-apex union bound; numerical support in NOTE.md point 4)
For compact X, diam X ≤ 1, X ⊂ B(0, √(3/10 + δ)): P_Q(no apex c splits X with parts < T) = o(E_T(X)) and, at the worst X, much smaller
than the central-apex union bound (measured 3–7× on low5's worst UB sets at r = 0.36–0.372, T = 0.999 and 0.99).
Heuristic for small δ: Q fails only if X holds five near-critical chords aligned with Q's critical chords at a common apex; by Lemma PB
the exact-geometry structures are rigid (finitely many rotations align a rigid 5–6-point structure with a given set), so the failing
rotations of a generic X form a set of dimension < 6 and measure O(δ^k) with k > 1 (versus Θ(δ) for one capture). The tolerance caveat
of Lemma PB is the obstacle to making this rigorous. Trigger for a UB reopening (ub38's parking): a capacity bound for aligned
five-chord structures (not single chords).

## Template heuristic for Conjecture F (dimension count; not a proof)
By KKM and Lemma S, Q fails with a free apex only if X has five far chords, one per cell at a common apex c* = O(δ), each within the
Lemma-C tolerance (ω̂, τ̂ = O(√δ)) of a critical chord (Q d_{σ_s}, s₀ Q v_s + c*) of its cell. The five midpoints s₀ Q v_s form a regular
simplex of radius s₀ = 1/√20. Write f: D(X) → ℝ⁴ for X's chord-midpoint relation (1/2-Lipschitz in the chord vector, ub's Lemma M; a
gradient field, ub's Lemma G). A single capture is a 2-dimensional condition on Q (the midpoint must sit on X's midpoint for that direction:
probability ≍ τ̂²/s₀² ≍ δ, as in M1); a blocking set needs the rotated 5-pair template to match f — 10 conditions on the 6-dimensional
SO(4) (plus 4 for the apex). Generic X therefore have no failing rotation at small tolerance, and the failing set has measure O(δ^k), k > 1,
unless X's midpoint field has a continuous symmetry aligning the whole template along a family of rotations (then still O(δ^{k′}) with the
family's codimension k′/2). Measured (NOTE.md point 4): P(fail) / P(some bad cell at the centre) = 0.1–0.6 on the worst known sets of all rows,
smallest on the Open3 crux sets. The missing lemma: a quantitative transversality bound for 1/2-Lipschitz gradient midpoint fields against the
rotated template, with the tolerance of Lemma C (the same global input that blocks UB(1), but for five simultaneous chords).

## Test of Conjecture F against ub's barrier (numerical, hopf_free.py)
ub's Hopf chord field (chords (R/2)iu ± u/2, R² = 1/3; satisfies Lemma M and every single-chord constraint, not admissible; E₁ ≥ 4.98) with 3,000
chords as explicit far pairs: central apex bad for 100 % of 100 rotations (E = 3.84), free apex still bad for ≤ 93 %. So the free apex does
NOT escape the Lemma-M barrier: any proof of Conjecture F must, like UB(1), use global admissibility (Lemma G / diameter of the whole set), not
only single-chord (Lemma M) constraints. The 3–11× gain measured on admissible sets is therefore no reopening trigger by itself (review 0413,
STOP 2): the barrier hypothesis that would change is "Lemma-M-only inputs", and the Hopf field shows it does not change.
