# crux3 — structure of the four-contact regime below T4 (m = 4, r ∈ [0.3, 0.369))

Labels: **proved** (argument here), **numerical** (SLSQP / sampled CEGAR; UNSAT on a finite sample is an exact-able lower bound).
Notation: contacts q_1..q_4 on S(0, R), r = R², spanning H = e_4^⊥, 0 = Σ λ_i q_i (λ_i > 0); Ω₄ = B(0,R) ∩ ⋂ B(q_i,1) ∩ {x_4 ≤ ½}
(frame orientation as in T4). A *contacts-only rule* is a cover of Ω₄ by 5 closed parts of diameter < 1 (β₅(Ω₄) < 1).

## A. T4's rule family dies in the whole band (numerical; capscan4.py, conescan4.py)
Best cap height C for deep cap {x_4 ≤ C} + four Voronoi cylinders (T4's rule), max part diameter:

| configuration | 0.30 | 0.31 | 0.32 | 0.33 | 0.34 | 0.35 | 0.36 |
|---|---|---|---|---|---|---|---|
| regular tetrahedron (edges² = 8r/3) | 1.002 | 1.014 | 1.026 | 1.037 | 1.026 | 1.012 | 0.9945 |
| light-contact pyramid λ_4 = 0.05 | 1.016 | | 1.037 | 1.045 | | | |
| light-contact pyramid λ_4 = 0.15 | 1.007 | | 1.036 | 1.038 | | | |
| short-edge vertex (five unit edges) | | | | | | | 1.030 (crux) |

Variants at the regular r = 0.33 configuration: top cap + 4 lower sectors 1.039 (aligned) / 1.052 (anti-aligned); 5-cone partitions
from an apex on the e_4 axis (four orientations, tilt 0–30°) ≥ 1.042; constant-width slab {t − 1 ≤ x_4 ≤ t} gives 1.0245 at t = 1 − R
but nothing at t = ½ (the worst case), so a frame-dependent cap height does not rescue T4.
Bottleneck: rim points near the circumsphere at the six edge-midpoint directions ±m̂_ij (lens vertices: distance 1 from the two
opposite contacts). They carry both the cap's worst pair (antipodal rims, 1.037) and the cylinders' worst pair (rim to top, 1.034).

## B. Symmetric rules are dead; good rules single out one contact (numerical, beta5sym.py; AWS sym1, sym2)
Sampled β₅ restricted to colourings equivariant under a group G of symmetries of the regular configuration, natural action
(one invariant class, the other four permuted like the contacts), CEGAR + CaDiCaL, 7k representatives (orbit-closed):

| G (acting on the regular tetrahedron) | r = 0.32 | r = 0.33 | r = 1/3 |
|---|---|---|---|
| none (plain β₅, 9.4k samples) | [0.96, 0.98] | [0.98, 1.0] | ≥ 0.97 |
| S₄ = T_d (full symmetry) | [1.01, 1.02] | [1.02, 1.04] | [1.02, 1.03]; **≥ 1.009 certified** |
| A₄ (rotations only) | [1.01, 1.02] | ≥ 1.02 | |
| V₄ (three half-turns) | [1.01, 1.02] | ≥ 1.02 | |
| C₃ (rotations about one contact axis) | **[0.97, 0.98]** | **[0.98, 0.99]** | **[0.98, 0.99]** |

**Certificate C1 (certified: kissat UNSAT + drat-trim "s VERIFIED", independently re-checked).** r = 1/3, contacts
q_i = ⅓(±1, ±1, ±1) (even sign patterns), Ω₄ = B(0, 1/√3) ∩ ⋂ B(q_i, 1) ∩ {x_4 ≤ ½}, G = T_d (24 signed permutation matrices).
316 rational points of Ω₄ (exact integer membership check), orbit G·X of 7,584 points, 101,794 far triples |x_a − g x_b| ≥ 1.009,
CNF 1,580 variables / 181,648 clauses: no colouring with c_a ≠ σ_g(c_b) on far triples (σ_g fixes colour 0, permutes 1..4 like
the contacts). Hence **every closed cover C_0..C_4 of Ω₄ with gC_0 = C_0, gC_{1+i} = C_{1+π_g(i)} (g ∈ T_d) has a part of diameter
≥ 1.009.** Proof of the reduction: pick c_a with x_a ∈ C_{c_a}; then g x_a ∈ C_{σ_g(c_a)}, so a far pair in one part is excluded only
if c_a ≠ σ_g(c_b) for every far triple. Files: symcert.py, symcert_check.py, cert/sym_third_1009.{json,cnf,drat}
(core from beta5sym.py on AWS, aws/symcore_third_unsat_1.01.npy). Consequence: a contacts-only rule defined intrinsically (equivariant
under isometries AND relabelling of the contacts, like T4's deep cap + Voronoi cylinders) is T_d-equivariant at this configuration,
so it has a part of diameter > 1; a connected part then contains a unit pair x, y, and {q_1..q_4, x, y} is a diameter-1 set with
smallest enclosing ball B(0,R) (¼Σ|q_i − z|² = R² + |z|²) and max x_4 ≤ ½ on which the rule (applied with these contacts) fails.
Working rule families must break the contact symmetry (choose a face) near r = 1/3. Review (fresh reviewer, ≈07:05 UTC):
certificate logic NO GAPS (no stabiliser assumption needed; a ≤ b suffices; σ homomorphism); consequence needs spatial
equivariance (wording fixed); the count "orbit points = 24n" is bookkeeping only.

So every V₄-equivariant contacts-only partition (natural action; this contains T4's cap rule, top-cap rules, axis-apex cone
partitions and all their symmetric deformations) has a part of diameter ≥ 1.01 at r = 0.32 (UNSAT on a finite orbit-closed
sample; exact-able), while partitions with one distinguished contact reach ≤ 0.98 like the unrestricted optimum.
Shape of the C₃ colouring (col_c3map.py; cylindrical coordinates ρ along the face normal towards the distinguished contact q_s,
φ around it, z = x_4): two **b-caps** T (top) and B (bottom) cover the side of q_s, split at height ≈ 0.02; away from q_s the three
face contacts get **twisted sectors** in φ (boundaries ≈ 15° past each contact; each sector contains its contact and the rim of one
face edge), spanning heights −0.51..0.45; T, B keep only the extreme top/bottom there. This is a type-3 partition of the face
q_1q_2q_3 (3 contact sectors + b-sectors of its normal plane span(n, e_4)) with the fourth contact absorbed by the b-caps.
Planar version (facerule4.py: T, B = wedges with apex in the b-plane, three φ-sectors): best 1.030 at r = 0.32 (Nelder–Mead,
5 parameters, 3 starts); a 5-function linear (power-diagram) fit of the C₃ colouring reaches only 88.6 % accuracy (cells 1.054,
1.044, 1.0007): the good partitions have curved b-caps and twisted sectors; a certifiable face rule needs more pieces.
At the short-edge vertex r = 0.36 the planar face rule is worse than T4's cap rule (1.051–1.072 vs 1.030); there the sampled
colourings have a bottom class (cap-like), at 0.34–0.355 a top class.

## C. The short-edge family is the lifted type-3 crux (proved; reviewer ≈07:05 UTC: NO GAPS)
Short-edge vertex (five unit edges, short edge q_3q_4; the extremal configurations of crux's defect simplex). Faces q_1q_2q_3 and
q_1q_2q_4 are unit equilateral triangles (circumradius 1/√3); 0 is equidistant from their vertices, so it projects to the
circumcentre and lies at height h = √(r − 1/3) above the face plane; q_4 is the mirror image of q_3 in the plane span(0, q_1, q_2)
(both are the two points of S(0,R) ∩ H at distance 1 from q_1, q_2), and |q_3 − q_4|² = 1 − d₄(r) = 36h²/(1 + 12h²).
So the family is (unit triangle, centre lifted by h, mirrored fourth contact), h ∈ (0, 0.188) for r ∈ (1/3, 0.369); h = 0 is the
type-3 crux (crux/cex4). Sampled β₅ along the family: ≈ [0.99, 1.002] at h = 0 (cex4/crux), [0.98, 0.99] at h = 0.082–0.147
(r 0.34–0.355), [0.97, 0.98] at h = 0.163 (0.36), [0.96, 0.97] at h = 0.178 (0.365) — the crux is the hard end; difficulty decreases
smoothly with h, and T4 takes over at h = 0.188.
Every type-4 configuration is a lifted triangle in four ways (any face; h = λ_s · dist(q_s, face plane)); the regular one has h = R/3.

## D. Lens-vertex pairs defeat Theorem L as well (proved; reviewer ≈07:05 UTC: NO GAPS)
If x ∈ K (K of constant width 1) has |x − q_k| = |x − q_l| = 1, then x − q_k, x − q_l ∈ N(x), so diam N(x) ≥ 2 arcsin(|q_k − q_l|/2)
(55.9° at the regular r = 0.33). An antipodal pair of such lens vertices at unit distance has ρ(x) + ρ(x′) ≥ 55.9° > Θ = 48.19°:
Theorem L (L10) and T4's cap rule fail on the same sets. Exact picture at the regular r = 1/3: the lens vertices of (q_k, q_l) are the
circle ½m̂_ij + (1/(2√3))(cos ψ n̂_ij + sin ψ e_4); antipodal lens vertices are at distance 1 exactly at ψ = ±90° (heights ±1/(2√3)).

## E. The regular configuration at r = 1/3 is a second crux (exact instance)
Contacts q_i = ⅓ s_i, s_i ∈ {(1,1,1), (1,−1,−1), (−1,1,−1), (−1,−1,1)} (x_4 = 0), R = 1/√3, frame x_4 ≤ ½ (file out/inst4_reg_third.json).
**w-coordinates (proved, elementary):** for x = (y, z), w(x) = (w_1..w_4, z) with w_j = (1 + 3⟨y, s_j⟩)/6 = ⅔ μ_j (μ = barycentric coordinates
of y w.r.t. the q_j; Σ_j w_j = ⅔). Since Σ s_j = 0 and Σ s_j s_jᵀ = 4I:
|x − x′|² = |w − w′|², |x|² = |w|² − 1/9, |x − q_i|² = |w − ⅔e_i|², so
Ω₄ = {w : Σ_{j≤4} w_j = ⅔, |w|² ≤ 4/9, w_i ≥ ¾(|w|² − 5/9) (i ≤ 4), w_5 ≤ ½}, contacts w(q_i) = ⅔e_i.
- Diametral pairs subtend ≥ 120° at 0 (cos ≤ (2r − 1)/(2r) = −½), equality iff both lie on the circumsphere |w| = ⅔; there, unit
  pair ⟺ ⟨w, w′⟩ = −1/18. Sphere partners of q_i: S_i = {|w| = ⅔, w_i = −1/12}. Lens vertices of (q_k, q_l): the circle
  {|w| = ⅔, w_k = w_l = −1/12}; antipodal lens vertices are unit only at w_i = w_j = 5/12, z = ±1/(2√3) (same sign).
- numerical: sampled β₅ ∈ [0.98, 0.99] (UNSAT 0.98 with 2,705 points, COL 0.99): fixed contacts-only rules have ≤ 1–2 % room,
  comparable to the type-3 crux ([0.99, ≈1.002], cex4/crux). Certified lower bound: plaincert run (symcert.py, GROUP=trivial,
  T = 0.979) — see STATUS.
- certified: T_d-equivariant covers ≥ 1.009 (C1 above); numerical: C₃ face covers ≤ 0.99.
So m = 4 has its own near-critical point at r = 1/3, far from degeneracy: the band near 1/3 is hard for every contact type.
Sampled β₅ across the four-contact configurations at r = 1/3 exactly (mk_third.py; AWS b5third):

| configuration at r = 1/3 | β₅ (sampled) |
|---|---|
| regular (edges² 8/9) | [0.98, 0.99] |
| five edges² 0.99, sixth 0.115 (near the short-edge limit = type-3 crux) | [0.98, 0.99] |
| five edges² 0.97, sixth 0.320 | [0.98, 0.99] |
| five edges² 0.95 / 0.92, sixth 0.496 / 0.712 | ≥ 0.97 (running) |
| light-contact pyramids λ₄ = 0.04 / 0.08 / 0.15 | [0.97, 0.98] |
| limit: type-3 crux (cex4/crux) | [0.99, ≈1.002] |

No four-contact configuration tested exceeds 0.99: fixed partitions plausibly exist on the whole m = 4 slice r = 1/3, with
1–3 % room, shrinking to the type-3 crux at the degenerate boundary. Simple explicit families stay far above (planar face rules
with 3 upper sectors + split bottom: 1.042 at the regular r = 1/3, facerule4.py MODE=2), so the bottleneck is rule extraction
(and certification), not existence.

## F. Where the difficulty lives: the bulges (proved: lemmas.md L11)
Simplex-over identity |x − x′|² = 1 − δ − δ′ − Σ μ_iμ′_j s_ij − 2zz′ (μ = barycentric coordinates of the H-projection, δ = r − |x|²,
s_ij = 1 − |q_i − q_j|²). Over the contact tetrahedron T, diametral pairs straddle the contact hyperplane (zz′ ≤ 0) and the two
prism halves have diameter ≤ the longest contact edge — for EVERY four-contact configuration. So T4's difficulty and all of
m = 4's lives in the face and edge bulges beyond T (the lens vertices of section D sit in the edge bulges); the same identity with
⟨b, b′⟩ in place of zz′ is crux's Lemma Q for m = 3. At the regular r = 1/3 all 22 sign classes have diameter √(8/9), but their
conflict graph needs more than 5 colours (pieces4.py), and pinning the prism halves costs ≈ 1 % (template test).

## G. X-dependent test 1: Lemma SQ (sign-quotient colouring) FAILS (numerical, exact-compatible to 1e-12)
Lemma SQ (claim, prediction "fails" written first): at crux4, for every admissible finite X (X ⊂ Ω = B̄(0,1/√3) ∩ ⋂B̄(q_i,1) ∩ {x4 ≤ ½},
diam X ≤ 1, contacts ∈ X) the quotient Q(X) on the 26 closed classes (contact caps Z_i = B̄(q_i, 0.05) ∩ Ω and the 22 sign classes
S_σ of (μ, x4) outside the caps; each class has diameter < 1 by L11(d)) is 5-colourable — colour whole classes, choice per X,
non-equivariant. Compact bridge (if it had held): finite ⟹ compact admissible Y (a non-5-colourable Q(Y) is realised by finitely
many pairs) ⟹ 5 closed classes of diameter < 1 on Y = V̄ ∪ {q_i} ⟹ (crux Lemma P + Theorem SR) every constant-width body at crux4
splits; finite V: Theorem FS.
Adversary sqadv.py (grows admissible X by unit pairs between two classes of the current colour; one new point at distance exactly 1
from an existing point, or two new points; all other distances ≤ 1 − 10⁻⁷; re-colours Q by SAT): **UNSAT in 4/4 seeds** at
N = 59, 89, 100, 108 points (34–69 unit pairs, |d − 1| ≤ 10⁻⁹, max distance 1 + 4·10⁻¹⁵), while G(X) itself stays 5-colourable.
Minimal 6-chromatic cores: K6 = {F3+, E12+, E01+} ∪ {F2−, E13−, F0−} (seed 12) and {F1+, F2+, F3+} ∪ {E12−, E13−, E23−} (seed 14):
a same-side triangle of bulge classes on each side plus all nine cross edges (P± and caps not needed). Files aws/sq_s1{1..4}_{X.npy,Q.json}.
Barrier: rules that colour whole sign classes cannot split all admissible crux4 sets; same-side bulge triangles must be broken.
(Mechanism, from L11: a same-side edge between face bulges F_i, F_j needs ⟨μ, μ′⟩ ≤ −1/8, i.e. a deep point of one bulge with a
point of the other near the first one's contact.)

### G′. The one refinement SQ′ fails too (numerical, exact-compatible to 1e-13) — quotient route stopped
SQ′: bulge classes split by their largest non-negative barycentric coordinate (P_k, F_{i,j}, E_{ij,k} per side + 4 caps = 60 closed
classes, each of diameter ≤ 0.734). Same-side conflict graph (pieces4b.py, max distance > 1 between pieces): 102 edges among the 24
bulge pieces per side, 24 triangles, no K4 (P_k have no same-side conflicts). Random-growth adversary (sqadv.py, REFINED=1): STALL in
4/4 seeds at N = 178–263 (Q 5-colourable, no kill found) — a false signal. Pattern adversary k6adv.py (for every pair of same-side
triangles, one per side, realise all 15 K6 edges by an admissible set: contacts + 2 points per edge, edge pairs exactly 1, all other
distances ≤ 1, points strictly inside their pieces and Ω; multistart SLSQP): **≈ 118 of the 576 triangle pairs realised**, e.g.
K6 = (F0,1+, F1,2+, F2,0+) + (F1,3−, F2,1−, F3,2−) by 34 points (max distance 1 + 5·10⁻¹⁴, 19 unit pairs; refined quotient not
5-colourable; G(X) 5-colourable; independent re-check /tmp-free in k6_w*.json). So class-quotient rules (fixed closed classes,
X-dependent colouring) cannot split all admissible crux4 sets at either granularity: the colouring has to split classes point by
point. Methodological note: random growth stalls where the targeted pattern search succeeds — test a quotient lemma against
its critical patterns, not only by growth.
**CERTIFIED (exact rationals; reviewer 2026-12-02 ≈10:40 UTC: refutation valid, matching claim needed a check — added):**
cert/k6_exact.json (k6exact.py: strict-margin SLSQP solution, a′ = round(a, 10⁻¹²), b′ = a′ + exact rational unit vector by inverse
stereographic projection) checked by k6check.py (Fractions): 4 contacts + 30 points in Ω, all distances ≤ 1, the unit graph is
exactly 15 disjoint pairs (+ 4 isolated contacts), every point strictly inside exactly one class of both families (all μ_i ≠ 0, x4 ≠ 0,
no ties, outside the caps), the six classes pairwise joined ⇒ Q(X) ⊇ K6 for the coarse (26) and refined (60) families. ⇒ SQ, SQ′ false.

## H. Fixed rules = band colourings; UM test (2026-12-02 ≈10:20 UTC)
Convention: a rule has margin η on X if all monochromatic distances are < 1 − η (strict). Reviewer 2026-12-02 ≈12:10 UTC: A (certificate
logic) CORRECT WITH MINOR FIXES (endpoint convention — fixed here), B (anchors) GAP → repaired below, C (sphere reading) overclaimed →
restricted below, D (Lean finite form) CORRECT WITH MINOR FIXES (a stronger sufficient target, not an equivalent; full Borsuk(4) gives
a uniform margin by compactness; Open4 alone does not).
- Fact (proved; reviewer ≈10:40 UTC CORRECT): every pair x, y ∈ Ω₄ with |x − y| ≤ 1 lies in the admissible set {q₁..q₄, x, y}. So
  a FIXED map c : Ω₄ → {1..5} splits all admissible crux4 sets with margin η ⟺ c has no monochromatic pair at distance in
  [1 − η, 1]. Pairs > 1 are free: C1 (T_d covers have a part of diameter ≥ 1.009) does not exclude fixed band rules, even T_d ones.
  A finite S ⊂ Ω₄ whose band graph [T, 1] is not 5-colourable excludes every fixed rule with margin ≥ 1 − T.
- CERTIFIED (cert4.py + independent cert4_check.py, kissat + drat-trim VERIFIED twice): 492 exact points, band [0.8999, 1] ⇒ no
  fixed rule at crux4 has margin ≥ 10.01 %. Sharper band CEGAR running (AWS band4, T = 0.95–0.99).
- UM (uniform margin, the compact-bridge form; proved bridge, reviewer CORRECT): ∃ η > 0, every finite admissible crux4 set has a
  5-colouring with monochromatic distances ≤ 1 − η ⟹ every compact admissible set splits (ε-net, ε < η/2). numerical support:
  greedy near-complete bodies (≈ 34k points) 5-colourable at 0.95–0.995; diameter-constrained CEGAR STALLs at 0.99 (5/5).
- Relaxed covers (diameter form): b5dense UNSAT at 0.985 on 32,938 samples (core 4,639 points; certificate running), COL at 1.0.
- CERTIFIED (cert4_band_095: 1,200 exact points, band [0.94999, 1], kissat + drat-trim VERIFIED; cert4_check CERTIFIED): no fixed
  rule splits all admissible crux4 sets with margin ≥ 5.001 %. numerical: band UNSAT at 0.97 (2,200 points; certificate running) ⇒
  margin < 3 %; 0.98–0.99 undecided so far.
- The barrier lives at the circumsphere (numerical; certificate running): band CEGAR on sphere points only (S(0,R) ∩ Ω₄) UNSAT at
  0.97 (114.3°) with 2,482 points; the exact certificate uses points within 10⁻⁷ of the sphere (near-spherical: restoring the radii
  can push band edges above 1). Reading (reviewer-restricted): every finite Y ⊂ S(0,R) with diam Y = 1, q_i ∈ Y, Y ⊂ {x4 ≤ ½} is an
  admissible crux4 set in the Open4 regime at r = 1/3 (r₄ > 1/3; smallest ball B(0,R); 4-contact representation by the q_i) unless
  it contains a centred equilateral unit triangle (its only 3-contact representations); such Y have diametral angle 120°, inside
  sph's open window (117.25°, 131.81°). So a proof of Open4 must handle these spherical sets, and fixed rules fail near them.
- One-anchor X-dependence (rule: a = topmost point of X in a fixed total order refining x4, then a fixed colouring c_a of
  Ω_a = Ω₄ ∩ B̄(a,1) ∩ {x4 ≤ a4}; anchors must be feasible: a ∈ Ω₄, contacts precede a). Proved (reviewer-repaired): c_a has margin η
  on all admissible X with anchor a ⟺ no monochromatic pair at distance in [1 − η, 1] in {x ∈ Ω_a : x ⪯ a} (a included), by the
  admissible set {q₁..q₄, a, x, y}; a finite S ⊂ Ω_a ∩ {x4 < a4} with non-5-colourable band graph [T, 1] is an obstruction.
  numerical — a = (0,0,0,½) UNSAT at 0.95 and 0.97, a top-toward-face UNSAT at 0.95;
  lower anchors (x4 ≤ 0.3, or X below the contact hyperplane) COL at 0.95 and 0.97. ⇒ the topmost-anchor rule has margin < 5 %;
  the hard admissible sets reach the top cap.
- Sphere vs bulk across the band (band4 with SPHERE_ONLY=1): sphere-only band UNSAT at 0.97 at crux4 (r = 1/3, angle 120°;
  CERTIFIED: 2,482 sphere points, 185,019 edges, kissat + drat-trim VERIFIED twice, cert4_check edges match) but COL at 0.95 and 0.97 at the short-edge vertex r = 0.36 (angle 112.9°, where sph's B5 proves exact spherical sets split),
  while the full r = 0.36 body is UNSAT at 0.95 and 0.97. So the fixed-rule barrier is spherical at r = 1/3 and non-spherical
  (contact-sphere/lens region, where T4 also fails) at r = 0.36. Bulk-only (ball radius R − 0.02; numerical): r = 0.36 short-edge
  UNSAT at 0.95 (1,800 points) and 0.97 (4,078) — the r = 0.36 barrier lives in the bulk; crux4 bulk-only hit TIME at 8,500 points at
  0.97 (undecided). Both predictions (sphere-only COL at r = 1/3; bulk-only COL at r = 0.36) failed; line stopped.
- Obstruction anatomy (numerical): CaDiCaL cores of the band obstructions hardly shrink (1,200 → 1,144; 1,600 → 1,555): the fixed-rule
  obstruction is global, not a small gadget; it has more over-unit pairs than band edges (64,717 vs 54,515), and moving its points
  until it is admissible (repair.py, L-BFGS penalty) fails at T = 0.95 (min band edge collapses to 0.31).

## I. Uniform margins over the FULL Open4 parameter space (orchestrator review 1218)
Target (Lean, lean/FiniteMargin.lean): Open4 r₄ ⟸ Open4Fin r₄ η for any η > 0, where Open4Fin quantifies over finite sets in the Open4
regime (all configurations, degenerations and endpoints included). Upper bounds on a uniform margin are decided by ONE finite set in
the regime; lower bounds need the whole space.
- CERTIFIED ceiling (cert4u.py + cert4u_check.py; exact rationals; kissat + drat-trim VERIFIED twice):
  · crux4 (regular contacts, r = 1/3): 238 points, far graph at 0.849999 not 5-colourable;
  · near-degenerate configuration (crux triangle tilted 10⁻⁴°, fourth contact 10⁻²° from a vertex; weights 0.323/0.333/0.333/0.0099):
    160 points at 0.849999 and 312 points at 0.859999.
  Each set: R² = 1/3, four affinely independent contacts with positive weights, every other point strictly inside the ball (so no
  3-contact representation), diameter ≤ 1. ⇒ Open4Fin(r₄, η) is FALSE for every r₄ > 1/3 and η > 0.140001: a uniform-margin proof
  of Open4 must work with η ≤ 14 %. Found by cex4's diameter-constrained CEGAR (dcegar.py, X-dependent re-colouring) at t = 0.85, 0.86;
  the near-type-3 degeneration is the hardest place found (crux4 STALLs at 0.86–0.87, r = 0.36 at 0.88).
- Grow-and-lift (lift.py: UNSAT vertex core, maximise the minimum far-edge length keeping diam ≤ 1; growlift.py: reseed dcegar at
  t + 0.008, lift again): crux4 168 points at 0.875 (CERTIFIED); near-degenerate 385 points at 0.9029 (CERTIFIED) ⇒ Open4Fin(r₄, η)
  false for η > 0.0971 (r₄ > 1/3). Family version (slack σ = 1.2·10⁻⁴ on point–contact distances and contact edges; CERTIFIED,
  154 points at 0.8869; family lemma reviewed: CORRECT WITH MINOR FIXES): the obstruction persists for every configuration
  q₁₋₃ = crux triangle tilted by δ, q₄ = p₁ tilted by ε, 0 < δ ≤ 10⁻⁴°, 4.2δ < ε ≤ 10⁻²° (proof: contacts move by ≤ R·10⁻²° < σ;
  contacts pairwise ≤ 1 since δ < ε/4 − ε³/48; weights > 0 since 2c·sin δ < sin ε); its two limits are λ₄ → 0 (δ/ε → 0) and
  q₄ → q₁ (ε → 0).
- Best CERTIFIED ceilings (grow-and-lift with growlift2.py, then cert4u + cert4u_check, kissat + drat-trim VERIFIED twice): crux4 886
  points at 9006/10000 (115,363 edges); near-degenerate 1,206 points at 9094/10000 (191,689 edges) ⇒ Open4Fin(r₄, η) FALSE for every
  r₄ > 1/3 and η > 0.0906. Θ4 (8 %, t = 0.92): measured stall (best lift 0.90946; dcegar STALL at 0.9125 and 0.9175); Θ7 (r = 0.365
  at 0.88) DECIDED: 2,763 exact points at the short-edge vertex R² = 73/200, far graph at 8799/10⁴ (736,566 edges) not 5-colourable
  (kissat + drat-trim VERIFIED in 26 min with the four contacts as symmetry-breaking clique) ⇒ Open4Fin(r₄, η) false for η > 0.1201,
  r₄ > 73/200.
- Bottom endpoint (CERTIFIED; cert4u body:…:3/10 + independent cert4u_check with R2 read from the certificate): at the regular
  configuration r = 3/10, 407 points (far graph at 8499/10⁴) and 788 points (8599/10⁴, 58,138 edges) not 5-colourable ⇒ Open4Fin(r₄, η)
  false for every r₄ > 3/10 and η > 0.1401. With ub's Theorem M1-T (margin 1 − √0.999 for r ≤ 0.301, contact-free) the optimal
  uniform margin on the slice 3/10 ≤ r ≤ 0.301 lies in [5·10⁻⁴, 0.1201]: Θ6 (0.88 at r = 3/10) DECIDED — 3,977 points, far graph at
  8799/10⁴ (1,020,225 edges) not 5-colourable (kissat + drat-trim VERIFIED; 3-clique symmetry breaking; a 5-clique cannot exist since
  the regular simplex inscribed in B̄(0,√0.3) has edge 0.866 < 0.88). Ceilings: ≈ 12 % at both ends, 9.06 % next to the degeneration.
- Open3 by-product (DONE; cert3u.py + cert3u_check.py, exact Q(√3) sign tests; type-3 crux contacts): 153 points at 0.8869 and 418
  points at 9044/10000 (28,786 edges) CERTIFIED ⇒ Open3Fin(η) false for η > 0.0956 (cex4 had T* ≥ 0.902793).
- Contrast (numerical): random near-complete crux4 bodies (≈ 34k points) are 5-colourable at 0.85 and 0.90, and a rotated simplex
  fan from the centre already gives 0.834–0.848 on them (fanY.py): the ceiling is set by adversarial sets, not typical ones.
- Fixed rules (per-configuration maps), uniform: Θ1 DECIDED YES — crux's certified type-3 band obstruction (2,203 points, band
  [0.9799, 1], DRAT-verified, CNF sha256 matched by regeneration) shrunk by 999/1000 into an exact near-degenerate Open4 configuration
  (transport.py exact checks; transport_check.py: every crux edge lands in [0.9789, 1]) ⇒ uniform fixed-rule margin ≤ 1 − 0.999·0.9799
  = 2.108 % (reviewer: CORRECT WITH MINOR FIXES, applied).

## J. A set-dependent, symmetry-breaking rule across the row (review 1617): central fans with a set-dependent rotation
Rule CF0₄: central simplex fan at the circumcentre, rotation Q ∈ O(4) chosen per set (breaks the contact symmetry; the Lean low-regime
cone rule made set-dependent). Proof route UB₄(T): E_Q[#cells with a pair at distance ≥ T] < 1 (open3b's Lemma UB; general rigorous
version now owned by agent ub). Test (numerical; ub4.py greedy admissible adversaries, sets then made EXACT by exactify.py):
| configuration | r | max E₁ found (exact unit-pair sets, ub4x + LNS; fresh 20k-rotation sample) | E(0.99) / E(0.97) on the same set |
|---|---|---|---|
| regular | 0.30 | 0 (no unit pair can share a cell: θ_r = arccos(−2/3) = cell diameter) | — |
| regular | 5/16 / 0.32 | 0.015 / 0.050 | — |
| regular (crux4) / near-degenerate (λ₄ ≈ 0.01) | 1/3 | 0.210 / 0.204 | 0.336 / 0.819; 0.325 / 0.726 |
| regular | 0.36 | 0.573 | 0.766 / 1.167 |
| short-edge vertex | 0.365 / 0.368 / 0.3689 | 0.693 / 0.762 / 0.730 (long searches) | 0.819 / 1.173; 0.849 / 1.200; 0.865 / 1.217 |
(E(0.999) sets from ub4.py + exactify.py: max 0.671 at 0.365.) CF0₄ at 0.95 survives every certified obstruction (table below).
On the certified far-graph obstructions (exact, T* ≥ 0.875–0.909) the best central fan equals or nearly equals t(X) (0.875–0.924),
so CF0₄ at 0.95 is unrefuted on every exact adversary; UB₄(0.95) fails (E up to 2.8) while UB₄(0.999) has E ≤ 0.146 there.
At the bottom endpoint (certified 788-point set, r = 3/10, T* ≥ 0.8599): best central fan 0.879, E(0.95) = 0.175, E(0.99) = 10⁻⁴.
Negative (numerical, efree.py): the X-free union bound E_free = E_Q #{k : diam(C_k(Q) ∩ Ω) ≥ 1} (≥ sup_X E₁ at one configuration,
since C_k ∩ Ω is convex) is 3.1–4.7 at r ≥ 1/3 (regular 1/3, near-degenerate, regular 0.36, short-edge 0.365) and ≈ 0.95 (boundary-sample
lower estimate) at regular 0.32: any UB(1) proof must use diam X ≤ 1 across cells, not only cellwise. The contact-aligned central fan as
a FIXED rule (alignfan.py; Procrustes fit of four simplex directions to the contacts) has same-cell pairs in [0.999, 1] at short-edge
0.365 and near-degenerate (consistent with the fixed-rule barriers), none at regular 0.36 (max 0.9958; cap rule 0.9945 there).
Anatomy (anatomyE.py): E₁ comes from unit pairs at nearly the minimal angle θ_r (111.8–114° at 0.365), mostly through a contact
(172 of 192 at 0.365): partial contact stars; overlap Σp/E₁ ≈ 5.4. Lenz arcs (lenz.py: two arcs on orthogonal circles with
ρ₁² + ρ₂² = 1, complete bipartite unit graph, cut to the ball) give only E₁ ≤ 0.16 at r = 0.365: their pairs are mostly interior,
hence at large angles. Random four-contact shapes (shapescan.py, R² ∈ [0.362, 0.367]) give E₁ ≈ 0.58–0.70 (search sample), no more
than the short-edge vertex. Triangle moves (tri4.py: new points on S(a,1) ∩ S(b,1), two unit pairs at once) do not help: fresh E₁ 0.646
(triangle + single) vs 0.655 (single) at r = 0.368 from the contacts, below ub4x + LNS (0.715).
Contact-aligned measures are WORSE (numerical; tri4.py ALIGN, measureE.py ALIGN on fresh samples): rotating the fan to the Procrustes
fit of four simplex directions to the contacts and perturbing by ≤ α kills every contact-star capture (a contact near its cell centre
sees its cell within 75.5° + α < θ_r), but the adversary then blocks the small rotation set with non-contact unit pairs: at the
short-edge vertex r = 0.368, a 14-point set has E₁ = 1.03 for α = 10° (UB fails; Haar E₁ of the same set 0.055) and a 99-point set
0.86 for α = 25° (Haar 0.11; Haar's own maximum 0.72). As α → 0 this is the fixed-rule barrier. Use the full Haar measure.
Structured cross-check (capstar.py): four spherical cap stars on the star spheres S(0,R) ∩ S(q_k,1), 12 parameters, hill-climbing,
fresh E₁ 0.71 at r = 0.368 (cap radii 67–90°) vs the greedy's 0.72–0.76 (20,000-rotation search): sup E₁ at the top ≈ 0.75 ± 0.03.
Random apex shifts are worse too (apexE.py; apex uniform in B(0, ρ), Haar rotation): E₁ of the best adversaries rises with ρ even
before re-optimising (r = 0.368: 0.715 → 0.750 at ρ = 0.1; regular 0.36: 0.573 → 0.662; crux4: 0.210 → 0.406). The circumcentre apex,
which maximises the smallest angle of a unit pair, is the right apex.
Structural remark (proved, elementary): a unit equilateral triangle has circumradius 1/√3, so for R² < 1/3 no set in B̄(0,R) contains
one, and for R² = 1/3 its vertices lie on the sphere with 0 at their centroid — a three-contact representation. Hence the Open3 crux
structure X₀ (contact + full cap sphere ∂Cap(−p̂, 60°), E₁ ≈ 0.40 by open3b/cex4) is NOT in the Open4 regime (the cap-sphere pairs
form unit triangles with p); it lies in the Hausdorff closure of the regime (finite sets of unbounded size: replace p by p_ε =
c(p − εt) with a cap point t off the plane of p, q, s, so c⁻¹p_ε + q + s + εt = 0 has all weights positive and the fourth → 0;
adjoin an ε-net of X₀ shrunk by 1 − ε; rescale to diameter ≤ 1; reviewer ≈20:50 UTC: CORRECT WITH MINOR FIXES, applied). For the Dini step on the Open4 row the relevant supremum is therefore
max(≈ 0.40 at the Open3 boundary, ≈ 0.72 at the short-edge top), while inside the regime at r = 1/3 the best found is ≈ 0.21–0.24.
Contact-aware X-free bound for STAR pairs (starbound.py, numerical): F_k = P_Q(cell of q_k contains a point of S(q_k,1) ∩ Ω);
Σ_k F_k = 0.41 (regular 1/3 with the cut x4 ≤ 1/2; 0.46 without), 0.39 (near-degenerate 1/3), 0.71 / 0.87 / 1.04 / 1.17 (regular
0.34 / 0.345 / 0.35 / 0.355; short-edge family 0.79 / 0.88 / 1.01 / 1.16), 1.31 (regular 0.36), 1.38 (short-edge 0.365), 1.44 (0.368):
crossing 1 at r ≈ 0.348. For the
LISTED contacts the expected number of cells holding a unit pair through a contact is ≤ Σ_k F_k for every admissible X (rigorous;
reviewer CORRECT WITH MINOR FIXES); Monte Carlo estimates this upper bound at 0.41 at r = 1/3, suggesting a star contribution below 1
there (not certified; it does not bound unlisted sphere points or total E₁). At the top, Σ F_k > 1: the coupling between different
stars (diam X ≤ 1) is what keeps E₁ ≈ 0.72.
Reading: UB₄(1) holds on every adversary found, with room ×4.8 inside the regime for r ≤ 1/3 (×2.5 counting its closure, where
Open3's X₀ sits) shrinking to ×1.4 at the upper endpoint; for r > 1/3 no contact weight can tend to 0, so the row's degenerations are in [0.3, 1/3]. Exact adversaries for ub:
ub_exact/ (README.md).
CORRECTION (2026-12-03 ≈08:50 UTC, efree2.py): efree.py's boundary sampling (4,000 points, ≈10° spacing) UNDERESTIMATES cell diameters
badly near r = 0.3. Local maximisation of |x − y| over C_k ∩ Ω from the three Petersen pairs of each cell (SLSQP, exact constraints)
gives, in every one of 40 Haar rotations at r = 0.31, a cell of diameter 1.0165 = R√(10/3) (the full-ball value: some Petersen pair of
some cell lies entirely in Ω), for the regular four-contact body and for the three-contact equilateral body (no cut). So the X-free
(configuration-fixed fan) union bound fails already at r = 0.31 (efree.py's 0.17–0.35 there and ≈ 0.95 at 0.32 were sampling
artefacts). Every fixed central fan at those bodies is then blocked by an admissible six-point set (contacts + a unit pair on the
segment between the two Petersen points, which lies in C_k ∩ Ω by convexity) — numerical for the sampled rotations.

## K. Set-dependent rules after review 0012 (hybrid "pole fans first, union bound on the rest"; anchors) — numerical
- Pole fans P_± (ub38: v₀ = ±n, other axes the Procrustes-aligned tetrahedron tilted by ∓n/4). Exact witness quadruples defeating both
  (hybrid4b.py: SLSQP + exact unit pairs; a above a contact at x4 ≈ 0.3–0.36 with b near the south pole x4 ≈ −0.49 in one P₊ cell;
  mirror for P₋; cross distances² ≤ 0.94–0.97) are found in seconds at the short-edge vertex r = 0.365.
- Two anchors are not enough X-free (anchor2.py, SLSQP-polished cell diameters; sample-only estimates are badly low, 0.95 vs 1.0007):
  for a two-sided set with highest point p₊ (x4 ≈ 0.49) and lowest p₋ (x4 ≈ −0.49), every point lies in
  L = Ω ∩ B(p₊,1) ∩ B(p₋,1) ∩ {x4(p₋) ≤ x4 ≤ x4(p₊)}; on L the pole fans reach 1.0007 and the best of 300 random central fans 0.9999–1.005
  (two witness seeds): a fixed fan chosen from the two extreme points alone is at best marginal, so the two-sided case needs averaging
  (the union bound) or more anchors.
- Hybrid H (P₊, else P₋, else Haar central fan): the union bound is needed only on the REST (sets defeating both pole fans). 36 exact
  rest sets (6 configurations; exact witnesses + ub4x growth with the witnesses kept): fresh E₁ ≤ 0.601 (top of the row) vs ≈ 0.79 for
  polar stars: room ×1.66 instead of ×1.27 (ub_exact/hybrid_rest/). Proof obligation (compactness, as in ub38's Corollary O): E₁ < 1
  on the compact family of sets with a unit pair in a cell of P₊ and one in a cell of P₋; then H has a uniform margin.
- Finite families (famblock.py CEGAR): rule = first fan of a finite family F (starting with P₊, P₋) that splits X. By compactness, if
  no diameter-1 set has a unit pair in one cell of EVERY member, F splits every set with a uniform margin (no union bound at all).
  Adversary: SLSQP, one unit pair per member in a random cell choice, all points mutually ≤ 1; each blocking set is answered by its
  best central fan. Results (400 tries/round): blocking sets keep existing for |F| up to 7 (short-edge 0.365, crux4 1/3), 9 (regular
  0.36), 11 (near-degenerate 1/3); at the top r = 0.3689 the adversary's slack shrinks fastest (−0.063, −0.017, −0.011, −0.0005 at
  |F| = 4…7). The two chains that stopped ("no blocking set in 400 tries": crux4 |F| = 8, t = +0.0006; short-edge 0.365 |F| = 7,
  t = +0.0037) were search artefacts: 1,000-try re-searches block both (t = −0.025, −0.028). So small finite families do not give a
  rule without a union bound (as open3b found for Open3); each blocking set has 2|F| points and best-fan value 0.58–0.76, i.e. the
  adversary rebuilds a fresh blocking set every round.

## L. The regular configuration crux4: set-dependent rules (review 0413) — see REG.md
Fixed rules < 3.001 % (certified); any rule ≤ 9.94 % (certified); CF0₄ ≥ 7.9 % on every exact adversary (numerical; best fan 0.9205 on
the certified 886-point obstruction). The first-moment union bound cannot certify more than ≈ 1–2 % (E(0.97) = 1.26); pole fans fail
X-free at crux4 (north cell 1.035); finite families ≤ 8 are blockable.

## Reading
- "Reduce m = 4 to other types": true at the level of rule shape, not as a black-box reduction. Good m = 4 partitions are face
  (type-3) partitions; the short-edge family is the h-deformation of the type-3 crux. Recommendation: formulate the type-3 rules
  for a lifted triangle (centre at height h ≥ 0 over the contact plane, plus the extra contact's ball) — one lemma family for
  m = 3 and m = 4.
- NOGO (numerical, exact-able): symmetric contact rules for m = 4 (cap/top-cap/axis cones and any V₄-equivariant deformation) at
  r ∈ [0.32, 0.33]; T4's rule family below 0.355 (regular) / 0.3685 (short-edge).
- Room: contacts-only partitions exist on samples with 1–4 % room everywhere tested (β₅ ≤ 0.97–0.99), except at the type-3 crux limit.
