# crit5 — reducible configurations in far-pair graphs of the Open5 residual (n = 4)

Labels: **proved** (proof here + fresh reviewer), **certified** (exact rational computation; solver-free check, or SAT with DRAT),
**CaDiCaL-trusted** (UNSAT without DRAT), **reported** (certified by another agent, not re-checked here), **numerical** (search).
Window 2026-12-03 19:15–22:00 UTC. Brief: BRIEF.md (review 2026-12-03_1913, START 2). Reviews: round 1 GAPS → fixed; round 2 GAPS
(new Lemma C, scope, R5 definition, run_all.sh) → fixed in this version. Exact outputs: VERIFY_LOG.md.

## Answer: negative for every T ≤ 0.992008 (R1–R5) and every T < 1 (R1–R3); 0.992008 is a certified lower bound for the R5 obstruction, not its endpoint
No reducibility lemma built from the configurations R1–R5 below can be unavoidable at any T ≤ 0.992008, and R1–R3 at no T at all:
1. **Theorem NR (proved).** At the residual configuration c* (r = 17/50, five fixed rational contacts), for every T ∈ (0, 1) and k there
   are exact admissible X ⊇ Y (Open5Fin domain: diam X = 1, ContactRep 5, no ContactRep 3/4) with G_T(Y) of minimum degree ≥ k and no
   u ≠ v in Y with N_Y(u) ⊆ N_Y(v). So R1 (degree ≤ 4), R2 (nesting) and R3 (Gallai / Erdős–Rubin–Taylor configurations of degree-5
   vertices) are not unavoidable at any T. Y lies on the circumsphere and has points within any ε of the contact p1.
2. **Lemma C (proved; reviewer round 2).** Obstructions transfer downward: if an admissible F has an induced subset Y with a property of
   the graph G_{T0}(Y), then for every T < T0 the admissible F′ = F ∪ (o + (T/T0)(Y − o)) (same contacts, ball, no new contacts) has an
   induced subset Y′ with G_T(Y′) ≅ G_{T0}(Y).
3. **Theorem K (certified + Lemma C + dilation).** R1–R5 are not unavoidable at every T ∈ (0, 992008/10⁶]: low5's b0333_610 (exact five-contact
   set, 605 + 5 points, R² = 5592405/2²⁴) has, at T0 = 992/1000, a 225-point induced subset Y whose far graph has no nested pair, Gallai
   low part (25 degree-5 vertices), and for EVERY v a proper 5-colouring of G − v with five colours on N(v) and all ten colour pairs
   locked; the certificate holds for T² ∈ [L, H) with exact L ≈ 0.984026664, H ≈ 0.984076234 (tinterval.py --exact), (992006/10⁶)² < H
   exactly, and Lemma C extends it to every smaller T: obstruction for every 0 < T < √H, √H ≈ 0.992006 (approximate). Since b0333 has
   diam < 1 (max d² ≈ 0.9999942), the dilation x ↦ o + s(x − o) with s = 1000002/10⁶ keeps it in the Open5Fin domain (exact:
   s²·max d² < 1, s²R² ∈ (0.3042, r_B)) and maps G_T(Y) to G_{sT}(sY); with (992008/10⁶)² < s²H (exact, dilate_check.py) this gives
   every 0 < T ≤ 992008/10⁶. Also at T0 = 99/100: a 275-point certificate (T² ∈ [70623639167786433/2⁵⁶, 35311838784075465/2⁵⁵) ∋ 0.9801). Here R5 = "one colour pair {a,b}, swapping any number of its components" (§5). Checks need no solver (klock_check.py,
   verify.py --sub). Found by a bounded-length SAT search on AWS (klock_search.py, paths ≤ 12; prediction P2 confirmed). Smaller
   independent certificates on crux5_r333 at T = 0.905, 0.91, 0.92, 0.93, 0.94, 0.96, 0.97 (31–40 points).
4. **R4 (certified + Lemma C):** obstruction at every 0 < T ≤ 999/1000 (circle instance at T = 999/1000: whole X, every vertex has a
   5-colouring of G − v with all five colours on N(v); below 999/1000 the witness is the contracted induced subset of Lemma C). Literal
   forms at T = 19/20, 99/100, 999/1000: the WHOLE admissible X (38 / 74 / 218 points) has min far-degree 8 and no nested pair (brief
   examples (i), (ii) false); these four §3 instances are 4-colourable (verify.py).
5. **Search history (no claim about other induced subsets):** the starting graphs x_T95_M18 and x_T099_M36 (circle instances) are
   emptied by the recorded R1–R5 deletion orders (2 Kempe steps each, DRAT-verified); crux5's R1–R3 cores at T = 0.945, 0.95, 0.975 are
   emptied by recorded orders (CaDiCaL-trusted), and R1–R3 alone empty crux5 at 0.985, 0.99. An emptied order only shows how that
   starting graph reduces; it does not exclude a lock-everything subset skipped by the order (b0333 at 0.99 has one, §5).
6. **Open: how far the R5 obstruction extends.** 992008/10⁶ is a certified lower bound, not the endpoint: the dilated subset keeps its
   graph for s√L ≤ T < s√H (s√H ≈ 0.99200815, approximate), and Lemma C supplies contracted copies for smaller T. b0333's R1–R3 core
   is 120 points at T = 0.993 and empty at the tested thresholds 0.995, 0.997, 0.999 (cores.py; emptiness at one threshold need not
   persist). The bounded lock search found no certificate at 0.993 or 0.994 (search failure, no claim; aws/klock_b0333_99[34].out).
   A set of diameter < 1 has an empty far graph near T = 1 (a diameter-1 set keeps its unit-distance graph). The two circle starting
   graphs of item 5 admit the recorded deletion orders, which says nothing about their skipped subsets or the other two §3 instances.
7. **Lemma RD (proved, reviewer round 1):** radial domination; on the circumsphere it never applies.

## 1. Setting and the configurations tested
Open5Fin(3/8, η) (agents/crux3/lean/FiniteMargin.lean): finite F, diam F ≤ 1, IsMinBall F o R, 3/10 ≤ R² < 3/8, ContactRep 5,
¬ContactRep 3, ¬ContactRep 4 ⇒ a 5-colouring with monochromatic distances ≤ 1 − η. With T = 1 − η, far graph G_T(F): edges |x − y| > T.
A **reducibility lemma at T** (the induction hypothesis): every nonempty induced subset Y of every F in the residual domain has one of
the listed configurations in G_T(Y); induction on |Y| then gives Open5Fin(3/8, 1 − T) on the residual.
- (R1) a vertex of degree ≤ 4; (R2) non-adjacent u, v with N(u) ⊆ N(v);
- (R3) a vertex set S of degree-5 vertices whose INDUCED subgraph G[S] is connected and not a Gallai tree (blocks complete or odd
  cycles): each v ∈ S keeps ≥ deg_{G[S]}(v) colours after any 5-colouring of G − S, and G[S] is degree-choosable (ERT), so the colouring
  extends; Gallai: in a 6-critical graph the degree-5 vertices induce Gallai trees;
- (R4) a vertex v such that every proper 5-colouring of G − v leaves a colour free on N(v) (contains R1, R2);
- (R5) a vertex v such that every 5-colouring of G − v with five colours on N(v) has a pair {a, b} for which no (a,b)-component of
  G − v contains both an a- and a b-neighbour of v; swapping a ↔ b on ALL components containing a-neighbours frees colour a at v.
Not addressed: lemmas stated only for 6-critical far graphs (equivalent to Open5Fin itself).

## 2. Theorem NR — construction and proof
Coordinates (u, v, w, z), o = 0, r = 17/50. C = {c(a,b) = (a/2, b/2, 0, 3/10) : a² + b² = 1}. |c|² = 1/4 + 9/100 = r, so C lies on the
circumsphere S; |c(a,b) − c(a′,b′)| = sin(Δ/2), Δ = angle((a,b),(a′,b′)) ∈ [0, π]; diam C = 1, attained exactly at antipodes c(−a, −b).
**Fixed configuration c*** (exact rationals: points 0, 24, 48, 72, 73 of certs/x_T099_M36.json): p1 = c(1, 0); p2, p3 rational
points of C near angles 2π/3, 4π/3; hubs p4 = (α4, β4, w4, −h4), p5 = (α5, β5, w5, −h5) on S with w4 > 0 > w5, h4, h5 ≈ 0.504 > 0,
ρ4 = |(α4, β4)| ≈ 0.0124, ρ5 ≈ 0.0096. general_check.py verifies exactly: |p_i|² = r; ρ_i < 8/25 − (3/5)h_i; |p4 − p5| < 1;
λ ≈ (0.209, 0.208, 0.210, 0.187, 0.186) > 0 (exact rationals) with Σλ_i p_i = 0 and p1..p5 affinely independent (ContactRep 5); none of the four fixed
circle points F0 = {c(±1, 0), p2, p3} lies in span(p4, p5); det[x, y, p4, p5] ≠ 0 for all six pairs in F0; V := w5(α4, β4) − w4(α5, β5)
≠ 0 and V ∦ (1, 0).
For x = c(a,b) and p = (α, β, w, −h) ∈ S: |x − p|² = 2r − 2⟨x, p⟩ = 17/25 + (3/5)h − (aα + bβ) ≤ 17/25 + (3/5)h + ρ < 1 when
ρ < 8/25 − (3/5)h: every point of C is within distance < 1 of p4 and p5.

**Proof.** Fix T, k; ω := π − 2 arcsin T ∈ (0, π). Choose M non-resonant, Mω/π ∉ ℤ (if ω/π = p/q in lowest terms, any M with q ∤ M;
otherwise any M), with J := ⌊Mω/π⌋ ≥ (k − 1)/2; m := min_{j∈ℤ} |jπ/M − ω| > 0; ε := m/3.
Grid Y = {x_0, …, x_{2M−1}}: x_0 = c(1, 0) = p1; for 1 ≤ i < M, x_i = c(a_i, b_i) with (a_i, b_i) rational on the unit circle within
angle ε of iπ/M, and x_{i+M} = c(−a_i, −b_i) (exact antipode). X = Y ∪ {p2, p3, p4, p5}.
Avoidance. For a point y ∉ span(p4, p5), H_y = {q : det[y, q, p4, p5] = 0} is a hyperplane through o containing p4 (w4 ≠ 0), so
H_y ≠ {w = 0} = span C and H_y meets the plane of C (w = 0, z = 3/10) in a line or not at all: |H_y ∩ C| ≤ 2. Also span(p4, p5) ∩ {w = 0}
is a line through o, meeting C in ≤ 1 point. The pairs ±x_i are chosen for i = 1, …, M − 1 in turn, each time excluding finitely many
points of C for x_i: the points whose antipode or themselves lie in span(p4, p5), in H_y, or equal y, for every y already in
F0 ∪ {±x_1, …, ±x_{i−1}}, and the ≤ 2 points with (a_i, b_i) ∥ V. Rational points are dense on the circle (Pythagorean
parametrisation), so a choice within angle ε exists.
(a) Domain. All points lie on S. Distances on C are ≤ 1 with equality at antipodes, hub distances < 1, so diam X = 1. ContactRep 5 and
IsMinBall (FiniteMargin.isMinBall_of_contactRep, all points in the closed ball) hold for c* (exact). No ContactRep 3/4: let o = Σ_{q∈Q}
μ_q q with μ > 0, Q ⊆ X, |Q| ≤ 4. The z-coordinate is 3/10 > 0 on C and < 0 at p4, p5, so Q meets {p4, p5}; the w-coordinate is 0 on
C, w4 > 0 > w5, so Q ⊇ {p4, p5}. Thus Q = {p4, p5, x} or {p4, p5, x, y} with x ≠ y in C ∩ X = Y ∪ {p2, p3}; a positive affine
representation of o is a linear dependency of x, (y,) p4, p5, so det[x, y, p4, p5] = 0 (for |Q| = 3: with any other y ∈ C ∩ X). All
pairs avoid this: pairs within F0 by the exact check, (x, c(−a,−b)) because det[c(a,b), c(−a,−b), p4, p5] = (3/10)⟨V, (−b, a)⟩ ≠ 0
for (a, b) ∦ V, all other pairs by the avoidance. Radius: 3/10 ≤ 17/50 < 3/8, 0.3042 < 17/50 < r_B, 17/50 < 77/208, 17/50 < 0.369: no
proved rule (Theorem L, M1-T, SNAP strips, T4h′, band B, [3/8, 0.3795)) covers this radius — c* lies in the open residual.
(b) Far graph on Y. For exact angles, x_i and x_l are far ⟺ sin(Δ/2) > T ⟺ π − Δ < ω, and π − Δ = |j|π/M with l ≡ i + M + j (mod 2M).
The perturbation changes Δ by ≤ 2ε < m, so no comparison changes: N_Y(x_i) = {x_{i+M+j} : |j| ≤ J}, of size 2J + 1 ≥ k. As ω < π,
2J + 1 < 2M, so these index windows are distinct for distinct i; all have equal size, hence no N(u) ⊆ N(v) for u ≠ v. ∎
(c) For T ≥ √3/2 the sector colouring works (Open5Fin needs T ≥ 0.90277 anyway, by low5's reported ceiling): colour C ∩ X by the
half-open actual-angle sectors [0, 2π/3), [2π/3, 4π/3), [4π/3, 2π) (same
sector ⇒ Δ < 2π/3 ≤ 2 arcsin T ⇒ not far) and p4, p5 by two more colours: G_T(X) is 5-colourable, G_T(Y) 3-colourable. For small T
the family is dense (e.g. T = 1/10, M = 6 gives J = 5, G_T(Y) = K₁₂), irrelevant since Open5Fin needs T ≥ 0.90277 anyway.
**Consequence.** Far graphs of induced subsets of admissible sets at c* can have arbitrarily large minimum degree and no nested pair
(nesting tested inside Y), at every T. Hence an unavoidable set for the induction of §1 cannot consist only of configurations that
require a vertex of degree ≤ d (any fixed d ≥ 5) or a nested pair; R1–R3 are not unavoidable at any T. ∎ (R4/R5: §3, §5.)

## 3. Certified instances (verify.py exact, also under python -O; outputs: VERIFY_LOG.md)
| file | T | M | points | min / max far-degree | nested | R1–R3 core | R4 blocking colourings | colours |
|---|---|---|---|---|---|---|---|---|
| certs/x_T95_M18.json | 19/20 | 18 | 38 | 8 / 21 | 0 | 38 | 38/38 | 4 |
| certs/x_T099_M36.json | 99/100 | 36 | 74 | 8 / 42 | 0 | 74 | 74/74 | 4 |
| certs/x_T999_M108.json | 999/1000 | 108 | 218 | 8 / 126 | 0 | 218 | 218/218 | 4 |
| certs/y_T099_M36_K10.json (+10 interior hubs) | 99/100 | 36 | 84 | 13 / 43 | 0 | 84 | 84/84 | 4 |
These instances are self-contained (not the c* family of §2): hubs p4, p5 tuned per T by build.py to be far from complementary arcs of
≈ 200°, contacts = grid points 0, 2M/3, 4M/3 and the hubs. verify.py checks: all points in the closed ball (all on S except the ten
interior hubs of the 84-point example); ContactRep 5 (λ > 0, recomputed); no
ContactRep 3/4 by exhaustion over all 3-/4-subsets of sphere points (sign-pruned survivors 36/630, 72/2556, 216/23220 solved
exactly); diam = 1; no pair at distance exactly T; far graph, nesting, peeling, Gallai; the colouring certificates. The colouring
files also record vertices where the stored colouring locks all ten pairs (search history; not used). certs/x_T9_M12.json (T = 9/10,
below the reported ceiling 0.90277) has nested pairs: unused.

## 4. R1–R3 cores of low5's genuinely four-dimensional sets (cores.py; verify.py --sub)
| set | T | induced subset surviving R1–R3 | min degree | far triangles | DSATUR colours | status |
|---|---|---|---|---|---|---|
| b0333_610 (605 + 5 contacts, R² = 5592405/2²⁴) | 99/100 | 286 (certs/b0333_610_core099.json) | 5 | 77 | 4 | certified |
| b0333_610 | 19/20 | 486 (certs/b0333_610_core095.json) | 17 | 30,167 | 5 | certified |
| crux5_r333 | 0.99 / 0.95 / 0.91 | 0 / 34 / 42 | — / 5 / 8 | — | — | computed (cores.py) |
| star2_nr0333 / star2_fa0345 | 0.99 | 0 / 0 | — | — | — | computed (cores.py) |
b0333_610: diam < 1 (max d² ≈ 0.999994; Open5Fin allows diam ≤ 1), only its five contacts on the sphere, λ > 0, no ContactRep 3/4
(verify.py part A, --diam-le-1). Reported (low5, DRAT, not re-verified here): b0333 β₅ ≥ 0.87; crux5_r333: every 5-partition has a
part ≥ 0.90277, so Open5Fin fails there for T < 0.90277.

## 5. R5 (one colour pair, any number of its components): exact test and results
**Reduction.** As in §1 (R5): if every proper 5-colouring of G − v either misses a colour on N(v) or has an unlocked pair {a, b}, then
G − v 5-colourable ⇒ G 5-colourable. (A single component swap need not suffice: all components through a-neighbours are swapped.)
**SAT test (kpeel.py, function locked).** Variables col(x, c), x ∈ Y − v; exactly one colour per vertex; proper on G − v; each colour on
N(v). For each pair {a,b}: layers R_t(x), t = 0..|Y| − 2, R_0(x) → [x ∈ N(v) ∧ col(x) = a], R_t(x) → col(x) ∈ {a, b},
R_t(x) → R_{t−1}(x) ∨ ⋁_{y ~ x, y ≠ v} R_{t−1}(y); lock clause ⋁_{y ∈ N(v)} [col(y) = b ∧ R_last(y)]. A true R_t(x) traces back to an
a-neighbour of v through (a,b)-coloured vertices; a lock gives a simple path of length ≤ |Y| − 2 satisfying the layers. Hence
SAT ⟺ v is not R5-reducible; UNSAT ⟺ v is R5-reducible (reviewer round 2: both directions sound). Cross-checks: a second encoding
(kempe_sat.py) agrees on 4 vertices; K₆ SAT, a degree-4 vertex UNSAT.
**Certificates vs search history.** Terminal lock-everything certificates are checked without any solver (klock_check.py re-checks
every stored colouring; verify.py --sub checks the domain of the full set and R1–R3 on the subset). Kempe removal steps are UNSAT
answers: DRAT-verified for the two circle instances (drat/x95, drat/x099: kissat + drat-trim "s VERIFIED"), CaDiCaL-trusted elsewhere.
Intermediate SAT models are discarded (not needed).
**Lock-everything certificates (crux5_r333: certs/kpeel_crux5_<T>.json + crux5_full_<T>.json; b0333_610: certs/klock_b0333_099.json +
b0333_610_full.json; validity intervals by tinterval.py, exact endpoints, decimals approximate).**
| T | |Y| | far edges | min / max degree | G_T(Y) unchanged for T in |
|---|---|---|---|---|
| 905/1000 | 31 | 181 | 7 / 15 | [0.903709, 0.905028) |
| 91/100 | 39 | 265 | 8 / 18 | [0.909238, 0.910464) |
| 92/100 | 38 | 236 | 7 / 15 | [0.919104, 0.920005) |
| 93/100 | 40 | 240 | 6 / 16 | [0.928680, 0.931062) |
| 94/100 | 37 | 201 | 5 / 14 | [0.939556, 0.940403) |
| 96/100 | 35 | 158 | 5 / 14 | [0.957723, 0.960993) |
| 97/100 | 32 | 122 | 5 / 10 | [0.969509, 0.970150); (970149/10⁶)² < upper end (exact) |
| 99/100 (b0333_610; certs/klock_b0333_099.json) | 275 | 1618 | 5 / 35 | [0.98999994, 0.99000021) ∋ 0.99 |
| 992/1000 (b0333_610; certs/klock_b0333_992.json, set b0333_full_992.json = same points) | 225 | 1108 | 5 / 32 | [0.991981, 0.992006) |
**Search history (peels, kpeel.py).** circle x_T95_M18 (19/20): 38 → ∅, 2 Kempe steps (DRAT); circle x_T099_M36 (99/100): 74 → ∅,
2 steps (DRAT); crux5 at 0.945 / 0.95 / 0.975: 35 / 34 / 34 → ∅ with 10 / 12 / 7 steps (CaDiCaL); star2_nr0333 at 0.93 / 0.95: → ∅
(CaDiCaL); crux5 at 0.98: 5 Kempe steps, then killed by the 290 MB cap (unfinished).
Circle family, heuristic (walks on the circle C only; no conclusion for walks through off-circle hubs): a closed walk has total
angular displacement 0 (mod 2π); for an odd closed walk through v the deviations from
the nominal π-steps sum to π (mod 2π), so the chain between opposite-coloured neighbours of v must wind around C; the colour classes
do not support this, and the Kempe steps succeed there. crux5's far graphs at T ≤ 0.97 have far triangles and short locks.
S² pilot: at r = 5/16 (< 1/3) the configuration of build_s2.py (radius-½ two-sphere on the circumsphere, centre offset 1/4, one hub
below with 2r + 2·(1/4)·h + |P| < 1) passes verify.py part A (ContactRep 5, no ContactRep 3/4); with 76 Fibonacci points at
T = 0.95 the R1–R2 peel empties it (irregular sampling nests caps). Denser samples (≳ 300 points) need AWS-sized exact SAT. At r = 1/3
the construction degenerates (only the axial pole works as hub, which creates ContactRep 3).

## 6. Lemma C (contraction) and Lemma RD — proved
**Lemma C.** Let F be in the Open5Fin domain with centre o and contacts p1..p5, Y ⊆ F, 0 < T < T0. Put s = T/T0 and
Y′ = o + s(Y − o), F′ = F ∪ Y′. Then F′ is in the Open5Fin domain with the same o, R and contacts, and y ↦ o + s(y − o) is an
isomorphism G_{T0}(Y) → G_T(Y′). Proof (reviewer round 2): o = Σλ_a p_a with λ > 0, so o ∈ conv F and Y′ ⊆ conv F; hence
diam F′ = diam F ≤ 1 and F′ ⊆ B̄(o, R); the contacts still give ContactRep 5 and IsMinBall; every point of Y′ has |y′ − o| ≤ sR < R,
so the sphere points of F′ are those of F and no ContactRep 3/4 appears; |y′₁ − y′₂| = s|y₁ − y₂| > T ⟺ |y₁ − y₂| > T0. ∎
Consequence: for any graph property (no R1–R5 configuration, no R4, …) the set of T at which some admissible induced subset has it is
downward closed. Dilation (round 4): if diam F < 1 and R² lies strictly inside the row, F ↦ o + s(F − o) with 1 < s ≤ 1/diam F (and
s²R² still inside) stays admissible and maps G_T(Y) to G_{sT}(sY), so a witness also covers slightly larger T.
**Lemma RD (radial domination).** Let F ⊂ B̄(o, √r), diam F ≤ 1, T² > 2r (true for T > √(3/4) on all of Open5). If x, v ∈ F with
x − o = s(v − o), 0 ≤ s < 1, then x ≁ v and N_T(x) ⊆ N_T(v). Proof (o = 0): |x − v| = (1 − s)|v| ≤ √r < T. If s = 0, N(x) = ∅ since
|y| ≤ √r < T. If s > 0 and |y − x| > T: ⟨y, x⟩ = (|y|² + |x|² − |y − x|²)/2 < (2r − T²)/2 < 0, and
|y − v|² − |y − x|² = (1/s² − 1)|x|² − 2(1/s − 1)⟨y, x⟩ > 0, so |y − v| > |y − x| > T and y ∈ N(v) (|y − v| ≤ 1). ∎
Points with |x − o| < T − √r have degree 0 (R1). A minimal counterexample therefore has no two points on a ray from o; Theorem NR puts
all points on the circumsphere, where RD never applies.

## 7. Decision, scope, reopen triggers
- **Dead (proved):** reducibility lemmas (induced-subset form, §1) whose configurations each need a vertex of far-degree ≤ d (fixed
  d ≥ 5) or a nested pair (R1–R3), at every T ∈ (0, 1), already at the single configuration c*.
- **Dead (certified + Lemma C):** R4 at every 0 < T ≤ 999/1000; R1–R5 together at every 0 < T ≤ 992008/10⁶ (b0333's configuration,
  with the admissible dilation s = 1000002/10⁶; crux5's configuration for T < 0.9701499, approximate). Prediction P2 (written before the run: b0333's T = 0.99 core contains a lock-everything subset) CONFIRMED.
  A one-colour-pair Kempe reducibility proof of Open5Fin would need T > 0.992008; the node is PARKED. Reopen trigger: a reduction beyond one colour pair (Kempe sequences, multi-vertex reducible sets) with a
  proved geometric reason to be unavoidable, or an argument that lock-everything subsets cannot exist for T close to 1.
- **Open:** how far the R1–R5 obstruction extends above the certified lower bound 0.992008 (bounded searches at 0.993, 0.994 found
  no certificate; no claim).
- Compact bridge: not applicable (barriers for a finite-set proof method). Not a counterexample: the four §3 instances are
  4-colourable at their T (verify.py); lock certificates give 5-colourings of Y − v only; no colourability claim for the general NR
  family (it contains K₁₂ at T = 1/10) or for the crux5 / b0333 subsets beyond DSATUR searches.

## Files (Borsuk/agents/crit5/)
build.py (tuned instances: T, M → JSON), build2.py (+ K interior hubs), verify.py (independent exact verifier: domain, ContactRep 3/4
exhaustive, far graph, nesting, peeling, Gallai, colouring certificates; --sub, --diam-le-1), general_check.py (every exact property
of c* used in §2), colour.py (certificate search), cores.py (R1–R3 cores), convert_core.py, kpeel.py (exact R1–R5 peeling by SAT;
--dump writes the CNFs of Kempe steps), kempe_sat.py (second encoding), ksat_check.py / klock_check.py (solver-free lock checks),
tinterval.py (validity intervals), klock_search.py (bounded-length lock search), kempe_core.py (heuristic, superseded), build_s2.py
(S² pilot), run_all.sh (reproduces every check; output VERIFY_LOG.md), drat/ (CNF + DRAT outputs of the four circle Kempe steps;
.cnf/.drat gitignored, regenerate with kpeel.py --dump and kissat --no-binary), certs/, logs/, tests/, aws/.
