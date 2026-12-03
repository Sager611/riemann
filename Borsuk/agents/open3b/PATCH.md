# PATCH.md — integral patch-extension lemma at r = 1/3 (open3b; orchestrator review 2026-12-03_0413 START 1)

**RESULT (2026-12-03 07:35 UTC).** Tested as asked: the extension claim (quarter colouring of the far points {|b| >= β}, extended to the
forced near-W patch) holds on C15*, open3's 435-point set and all certified T* sets (T = 0.999, β = 0.22; §§3–5), and the SAT
extension exists on dense contact stars, where every canonical patch colouring tried fails (§5).  Generalisation FAILS with a
CERTIFIED barrier (§6, exact ℚ(√3), reviewer: lemma and certificate SOUND): open3's Lemma X levels construction rescaled to ρ ≈ 1
(X96′, 1731 points, every non-contact |b| >= 0.3005) blocks every quarter rule — for every T <= 1 and β <= 0.3005 no 5-colouring
of G_T(X96′) colours the points with |b| >= β by half-open b-quarters plus one extra colour, whatever the patch does.  Robust Lemma Q
(NUMERICAL, tight) makes β >= (1 − T²)^{1/4} necessary, so the minimal patch fails for every T >= 0.995; thicker patches contain the
Lemma X mechanism itself.  Theorem R with a margin does not give the integral lemma.  X96′ is easy for central fans and F23 (§7).

Task: a geometrically forced patch whose deletion lets a 5-colouring of the near-diameter graph G_T(X) (pairs at distance >= T,
T < 1 explicit) extend to X; test on C15*, the 435-point Lemma X set, cex4's certified T* sets, then generalise.
Coordinates (crux): w = (μ, ν), ν = √2 b, |x − y|² = 1 − δ_x − δ_y − ⟨μ_x, μ_y⟩ − 2⟨b_x, b_y⟩, |x − p_k|² = 1 − δ − μ_k, η := 1 − T².
Bridge: a rule valid for every finite admissible X with one T < 1 gives compact Open3 at r = 1/3 (compactness principle, BRIEF).

## 1. First patches tested (2026-12-03 05:04 UTC; NUMERICAL unless marked)
| patch P | claim | C15* | 435 set | tstar15 | tstar_s10 | tstar_r333 |
|---|---|---|---|---|---|---|
| contacts | every 5-col. of G_0.95(X \ P) extends | 54.5 % of 200 | 100 % | 100 % | 50 % | 69 % |
| contacts ∪ B(p_k, 0.31) | same | 100 % | 0 % | 100 % | 47.5 % | 29 % |
| contacts ∪ B(p_k, 0.45) | same | 100 % | 0 % | 100 % | 99 % | 83.5 % |
'Every colouring extends' fails for every natural patch (patch_ext.py); 'some colouring extends' is χ ≤ 5 itself.
- Colour freedom (patch_struct.py, T = 0.92, 0.95, all six sets): with the contacts fixed, every point can take every colour except
  those of the contacts it is T-far from — no hidden single-point forcing.  All certified T* sets are vertex-critical just below t(X).
- **Zone precolouring is circular** (PROVED, 2 lines): points within ρ of p_k may take p_k's colour whenever X \ zones has a
  colouring of margin T − ρ; so a zone precolouring is Open3 with margin loss ρ.
- **Barrier C15*(T)** (PROVED; patch_pre.py / BARRIERS (B) argument): for T ∈ [√(2/3), 1] put crowns at angle φ_T from p̂_k toward
  −ŷ_i, sin φ_T = 3T²/2 − 1.  C15*(T) is admissible, |crown − own pole| = T, crowns pairwise 1 or 1/2 or cos φ_T.  If every crown had
  its contact's colour, each pole would be adjacent to colours 1, 2, 3 and the three mutually diametral poles would share two colours.
  So every 5-colouring of G_T separates some contact from one of its crowns at distance ρ*(T) = 2R sin(φ_T/2) (0.2076 at T = 0.95).

## 2. Forced patch Z2 (points T-far from two contacts)
Z2_k(T) := X ∩ {|x − p_j| >= T, |x − p_l| >= T} ({j, l} = the other contacts); palette of x ∈ Z2_k: {k, 4, 5}.
- Z2_k ∪ {p_k} is T-independent for T >= 0.93 (z2_geom.py: max distance 0.928 at T = 0.93, 0.816 at 0.95, 0.393 at 0.99; heuristic
  bound 8η − 8η² < 1 − η ⇔ η < 1/8).  Canonical colouring CX0: Z2_k ↦ k.
- CX0 extends (cx0_test.py) on the 435 set, tstar15/s10/r333, cb_r333_d/e/f, blk36/48 at T = 0.95, 0.97, 0.985, 0.99, 0.995; C15*
  needs exactly 1 deviation at T <= 0.97 (Barrier C15*(T)).  The C15* mechanism needs a point T-far from Z2-points of all three
  contacts: possible iff T <= T1 = √((10 + 2√5)/15) = 0.98225 (closed form from C15*(T): cos φ_T = 3T² − 2; SLSQP agrees: 0.9832 at
  T = 0.982, 0.9820 at 0.9823).  Above T1, Z2 is nearly empty on all test sets: CX0 is then close to Open3 itself (no gain).

## 3. Theorem R with margin: far quarters + near Voronoi patch (main candidate)
Split X \ contacts by |b|: far F_β = {|b| >= β}, near patch N_β = {|b| < β} ∪ contacts ('forced': it contains the contacts and is
exactly where Lemma Q's quarter separation loses its margin).
- **Robust Lemma Q** (rq_geom.py, SLSQP 150 starts, NUMERICAL): max |x − y| over x, y ∈ Ω₃ with |b_x|, |b_y| >= β, ⟨b_x, b_y⟩ >= 0:
  0.99913 (β 0.20), 0.99870 (0.22), 0.99775 (0.25), 0.99499 (0.30), 0.98973 (0.35), 0.97980 (0.40); heuristic 1 − β⁴.  So for
  T = 0.999 and β >= 0.22 every CLOSED quarter of F_β has diameter < T.
- **Near patch**: W-projections lie in the Reuleaux triangle; the nearest-contact (Voronoi) parts have W-diameter (1 − R)√3 = 0.732,
  so a part of N_β has diameter < √(0.536 + 4β²) (0.887 at β = 0.25).
- **Rule A** (labelling p, q, r; rotation φ; quarter colours j ≠ j′): far points ↦ their closed quarter; near part p ↦ j, part q ↦ j′,
  part r ↦ 5; far points of colour j (j′) T-far from a near point of part p (q) move to 5.  **Rule B**: parts get three distinct
  quarter colours, conflicting far points move to 5.  Only class 5 can contain an edge (quarters: robust Q; parts: diameter), and
  adding points only enlarges class 5, so validity is monotone (blocking sets are adversary-friendly).
- Tests (rqv_test.py, φ step 3°, all 6 labellings and colour choices):
  | T, β | C15* | 435 set | tstar15 | tstar_s10 | tstar_r333 | cb_r333_d/e/f | blk36/48 |
  |---|---|---|---|---|---|---|---|
  | 0.999, 0.22 | all | all | all | 72 % / 71 % (A / B) | 85 % / 67 % | 97 / 56 / 89 % (A) | 94 / 97 % (A) |
  | 0.999, 0.30 | **none** (1 bad edge) | all | all | 60 % | 66 % | 94 / 69 / 72 % | 94 / 97 % |
  | 0.99, 0.36 | **none** | all | all | 45 % | 33 % | 55 / 41 / 36 % | 45 / 32 % |
  C15* fails exactly when its crowns (|b| = R(3T²/2 − 1) = 0.287 at T = 0.999) fall into the near patch (Barrier C15*(T)), so
  β < 0.287 is forced at T = 0.999: window β ∈ [0.22, 0.287).  The 435 set lies entirely in the patch (|b| <= 0.063) and is
  3-coloured by the Voronoi parts: the Lemma X mechanism needs small |b| and is absorbed by the patch.
- Relaxed form QR (rq_test.py: far points keep their quarter colour or move to colour 5, the patch takes any colour, SAT): works for
  every rotation on every test set at (0.999, 0.22), (0.999, 0.3), (0.99, 0.36).

**Claim ILQ(0.999, β)** (candidate integral lemma, β ∈ [0.22, 0.287)): every finite admissible X at r = 1/3 has a labelling, a
rotation and colours for which Rule A or B is a 5-colouring of G_0.999(X).  Proof plan: (i) robust Lemma Q (exact bound g(β) with
bulges), (ii) Voronoi patch diameter, (iii) a robust Lemma X for FAR contact-star points (|b| >= β) — the only open step; the exact
Lemma X failed only through small-|b| points.
**Prediction P-ILQ:** a greedy adversary (rq_adv.py) adding admissible points to block all choices of Rules A ∪ B at T = 0.999,
β = 0.25 stalls with >= 1 % of choices valid on every run.  **Stop trigger:** a blocking set (all choices invalid) with G_T(X)
5-colourable → record it, test QR on it, then stop ILQ if QR also fails.

## 4. Generalisation tests (2026-12-03 05:50 UTC; NUMERICAL)
**Rules A/B fail on dense single contact stars** (rqv_fast.py, φ step 3°): densestar_r0333 (6061 pts) 0/2160 A, 0/4320 B at
(T, β) = (0.999, 0.25) and (0.999, 0.215); star_exact_4000 (contacts + 4000 antipodal pairs on Σ_0) 0/0 at (0.999, 0.215) and
(0.9999, 0.125); starplus 0 A / 6 B at (0.999, 0.25).  Other large sets pass (star0 8/900, adv740 1038/1278, adv1281 1024/1248,
ubincr s206 996/846 at (0.999, 0.25); densestar 600/1440 at (0.9999, 0.125)).
Diagnosis (rqv_diag.py): the conflicts are antipodal pairs of Σ_0 straddling |b| = β — Σ_0 points near p1, p2 with small b fall in
the Voronoi parts of p1, p2 and get their colours, so far points T-far from them are moved to class 5, where moved points from both
sides meet at distance 1.  **The Voronoi colouring of the near patch is the failing step, not the quarters:** the far-only Theorem R
(M_v = far points T-far from the contact v itself) is valid for 4320/4320 choices on densestar and starplus.
**Relaxed extension QR passes everywhere**: far points keep their quarter colour or move to colour 5, the near patch is coloured by SAT —
works for every rotation (30/30) on densestar, starplus, star0, star_exact_4000 at (0.999, 0.25), (0.999, 0.215), (0.9999, 0.125),
on the 3,000-point rq_adv outputs, and on all §3 sets.  So the extension exists on every set tested; what is missing is a canonical
(provable) colouring of the near patch.
**Robust D3 fails for far points** (d3_adv.py, SLSQP): 21 admissible points (contacts + 6 deep far points per contact, δ 0.045–0.083,
|b| 0.35–0.42, each T-far from its contact) make all three far shadows 90°-dense (max gaps 61.2°, 60.4°, 60.9°) at T = 0.999,
β = 0.22 (out/d3adv_T0.999_b0.22_K6_s1.npy).  Lemma D3's shortcut (some shadow misses a quarter) is therefore unavailable; the far-only
rule still has 5580/6480 (A) valid choices there.  Next: CEGAR adversary lx_adv.py adding cross-edge pairs y ∈ S_p ∩ Q_j,
z ∈ S_q ∩ Q_j′ for unblocked choices (first 20 pairs block 64 % of 1080 choices).
**Prediction P-LX** (written at launch): lx_adv stalls (>= 5 % of choices unblockable: every pair solve fails) on all 4 runs.  **Stop trigger:** all choices
blocked → robust Lemma X (far) is false at (0.999, 0.22); record it and test QR on the blocking set.

**P-LX HOLDS** (2026-12-03 06:18 UTC): after fixing a bug (pairs were not required to be within distance 1 of each other; the first four runs were
void, diameter 1.043), lx_adv stalls at 71 %, 79 %, 72 %, 70 % blocked (lxb1–4; 400 consecutive failed pair solves; final sets
admissible, diameter 1.0).  All OPPOSITE choices (j′ = j + 2) get blocked; 25–37 % of the LAG and LEAD choices stay open for every
ordered pair — the determinant-lemma pattern of the exact case (blocking both twists needs two depth levels), now with far points
(depth <= 0.124, |b| >= 0.22).  Evidence only (greedy CEGAR).

## 5. Canonical near-patch colourings (2026-12-03 06:18 UTC; NUMERICAL, φ step 3–6°, all contact-colour maps)
| rule (patch → colour) | 435 set | C15*, T* sets, cb, blk, d3adv, lxadv | dense single stars (densestar 6061, star_exact_4000, starplus) |
|---|---|---|---|
| A/B: near slab |b| < β → Voronoi contact colour | pass | pass | **fail** (0 valid; moves from the near slab meet in class 5) |
| C: only Z2 → contact colour, rest quarters | **fail** (374 bad edges at best: the Lemma X mechanism) | pass | **fail** (11–213; near-duplicates of contacts) |
| E: C + deep near points → Voronoi | **fail** (189) | pass | — |
| F: contact balls B(p_k, ρ0) ∪ Z2 → contact colour, rest quarters | **pass** (all choices, ρ0 = 0.06–0.15) | pass | starplus, star0 pass; densestar, star_exact_4000 **fail** (33, 152) |
| G: near slab → shifted quarters q + s | **fail** (374) | pass | **fail** (11–215) |
| QR: far quarters fixed (or colour 5), near slab free (SAT) | pass | pass | **pass**, every rotation |
Reading: the 435 set needs the points near the contacts in the contacts' colours; dense single stars Σ_0 (p0 at distance 1 from a whole
2-sphere, which alone needs 4 colours) need the polar caps around p1, p2 coloured by a twisted pattern (QR solutions mix colours by
b-sector and distance; no clean rule found).  Robust Lemma Q excludes same-lune conflicts away from Z2 except within ~4.6° (the
T-band on Σ_0) of the poles.  **No canonical rule passes every test set; QR (extension exists) does.**

## 6. BARRIER: Theorem R with margin fails — the Lemma X mechanism survives among FAR points (2026-12-03 06:27 UTC; NUMERICAL, certification running)
**Lemma (blocking ⇒ no quarter extension; PROVED, 4 lines; reviewer SOUND).** Quarters are HALF-OPEN [φ + 90°i, φ + 90°(i+1)).  Fix T <= 1, β, a rotation φ and put S_v := {far x ∈ X (|b| >= β, non-contact) :
|x − p_v| >= T}.  If for every ordered pair of distinct contacts (p, q) and all quarter indices j ≠ j′ some edge (|y − z| >= T) joins
S_p ∩ Q_j(φ) and S_q ∩ Q_j′(φ), then NO 5-colouring of G_T(X) gives every far point its closed φ-quarter colour or a fifth colour,
whatever the colours of the other points (this rules out the quarter rule, not 5-colourability).  Proof: the three contacts are pairwise at distance 1, so two of them, p and q, get quarter
colours c_p ≠ c_q.  Take the edge (y, z) for (p, q, c_p, c_q): y lies in quarter c_p and is T-far from p, so y gets colour 5; likewise
z; but |y − z| >= T.  ∎  (Near points, the patch, play no role: no patch colouring can repair it.)
**Construction** (levels_far.py, lv_build.py): open3's Lemma X falsifier (LEMMA_X_FALSE.md: three interleaved depth levels per contact
pair, T-points on circles |g| = ρ_ℓ, A-points at the polar vertices) with θ-levels chosen small by levels.py (n = 48: θ_T = 11.03°,
13.08°, 15.43°, θ_A = 1.78°, 7.99°, 15.83°, slack 0.0018) and the scale reduced from ρ ≈ 10 to ρ ≈ 2: then most points are far.
- n = 48, ρ = 1.9–2.0 × (1, 1.0334, 1.0610), offsets 0°/17°/41°: 867 points, admissible (max distance 1.000000, |x| <= R),
  576 points with |b| >= 0.22 (min |b| 0.173–0.179); the far points alone block all far-only rule-A choices (3° grid).
- n = 96 (θ_T = 10.95°, 13.45°, 14.72°, θ_A = 1.67°, 5.42°, 14.46°), ρ = 2 × (1, 1.0423, 1.0582): 1731 points, admissible; far-only
  rule A blocked for every choice on a 0.25° grid (grid evidence, NUMERICAL) at β = 0.22, 0.24, 0.25 (1152 / 864 / 864 far points); QR (rq_test.py) fails for
  all 30 rotations; G_0.999(X) is 5-colourable (SAT).  ρ = 1.6 is not admissible (max distance 1.017): decoupling needs ρ ≳ 1.9.
**Consequence:** at T = 0.999 every rule that colours the points with |b| >= β (β <= 0.22 certified below; 0.25 grid evidence) by half-open b-quarters, moving exceptions to
one extra colour, fails on an admissible set — however the near-W patch is coloured.  The patch would have to be thicker
(NUMERICAL guess: β >= ~0.25–0.3, not a proved threshold) and then contains the whole Lemma X mechanism, the dense-star caps and the
C15* crowns: no simplification of Open3.  Changed hypothesis vs R085–R089: none of the anchored/union-bound barriers; this is the
quarter (Theorem R) family with a margin and an arbitrary patch.
**Prediction P-CERT:** the exact ℚ(√3) version (lvfar_exact.py, n = 48, ρ = 1.95 × ratios, rationalised angles and g) is admissible
and blocks all 18 (ordered pair, j′ − j) circles exactly at T² = 0.998001, β² = 0.0484.  **Stop trigger:** an exact check fails →
re-tune (scale 2.0, n = 96) once, then report the float result as NUMERICAL only.

**P-CERT HOLDS — CERTIFIED (2026-12-03 06:50 UTC; lvfar_exact.py, exact ℚ(√3) arithmetic of open3's reviewed exact_cex.py, copied as
exact_q3_open3.py; points in out/lvfar_exact_n48.txt, aws/lvfar_exact_n96.txt).**  X48: n = 48, 867 points, rational half-angle
tangents m_T = 47/487, 220/1919, 73/539, m_A = 22/1413, 73/1045, 83/597, ρ = 1.95 × (1, 1.03338, 1.06096), g rounded to 1/10⁴.
Exact checks: all 375,411 pairs at distance <= 1, all points in B̄(0, 1/√3); min |b| over non-contacts 0.1762 (float).
| (T², β²) | far points | blocked circles (ordered pair × j′ − j) | verdict |
|---|---|---|---|
| (1, 0) — unit edges only, all points far | 864 | 18/18 | CERTIFIED |
| (0.99980001, 0.014161) — T = 0.9999, β = 0.119 | 864 | 18/18 | CERTIFIED |
| (0.99900025, 0.030619) — T = 0.9995, β ≈ 0.17498 | 864 | 18/18 | CERTIFIED |
| (0.998001, 0.0484) — T = 0.999, β = 0.22 | 576 | 18/18 | CERTIFIED (also X96: 1731 points, 1,497,315 pairs, 1152 far) |
| (0.9995, 0.04) — T ≈ 0.99975, β = 0.2 | 576 | 6/18 | sufficient test fails (no extension claimed) |
| (1, 0.0484) | 576 | 6/18 | sufficient test fails (the β = 0.22 blocking at T = 0.999 uses near-unit edges) |
By monotonicity (smaller T adds edges, smaller β adds far points; the (1, 0) witnesses all stay far while β <= m48 := min |b| over
the non-contacts of X48) the (1, 0) certificate gives: **for every T <= 1 and every β <= m48, no 5-colouring of G_T(X48) colours
the points with |b| >= β by half-open b-quarters plus one extra colour.**  m48 < 0.1762 (reviewer: an A-point has |b|² < 0.031033);
the exact run lvc5 (T² = 1, β² = 0.030976): all 864 non-contacts far, so m48 >= 0.176 EXACTLY, and 18/18 blocked (CERTIFIED).
Hence: for every T <= 1 and every β <= 0.176, no such colouring of G_T(X48) exists.  Robust Lemma Q (NUMERICAL) needs β >= β_Q(T) with
c0(β_Q)² = 1 − T²; β_Q(T) <= 0.176 for T >= 0.9995 (numerically), so for such T the minimal-patch quarter rule fails on X48; at
T = 0.999 every β in [β_Q(0.999), 0.22] ≈ [0.2115, 0.22] fails (certificate (0.998001, 0.0484)).  Thicker patches escape these two
certificates; they contain the near part of the Lemma X mechanism.

**Escape region (2026-12-03 07:20 UTC).**  lv_opt.py searches offsets, scale and the θ-levels (kept feasible by levels.py) for admissible blocking
constructions whose non-contacts ALL have |b| >= m, m maximal; non-designed pairs must stay <= 1 − 2·10⁻⁵ so that rationalisation
keeps admissibility.  Best so far, CERTIFIED (lvx48m, exact; aws/lvfar_exact_n48_m264.txt): X48′ = 867 points, ρ = 1.065–1.120,
offsets 98.57°/337.99°/110.39°, every non-contact |b|² >= 0.06943225 (|b| >= 0.2635), 18/18 circles blocked by unit edges.  Hence
**for every T <= 1 and β <= 0.2635 no 5-colouring of G_T(X48′) colours the points with |b| >= β by half-open b-quarters plus one
extra colour.**  With β_Q(T) (robust Lemma Q, NUMERICAL) this covers the minimal patch for every T >= 0.9972.  Float search without the
margin reached m = 0.306 (n = 96, on the admissibility boundary, not certified).  The barrier is limited by |b| <= cos(60° + θ)·2ρ/(1+ρ²)
on the deepest level (θ ≈ 11–15° for n <= 192), so constructions of this type stop near m ≈ 0.3–0.33.

**Best certificate (2026-12-03 07:30 UTC; lvx96m, exact; aws/lvfar_exact_n96_m300.txt, parameters out/lvx96m_args.txt): X96′ = 1731 points**
(n = 96; θ_T = 10.90°, 11.70°, 12.47°; θ_A = 4.85°, 8.12°, 11.84°; ρ = 1.0017, 1.0143, 1.0250; offsets 209.62°/300.74°/31.84°;
rationalised: LIMDEN 10⁵, g to 10⁻⁶).  Exact: all 1,497,315 pairs <= 1, all points in the ball, all 1728 non-contacts have
|b|² >= 0.09030025 (|b| >= 0.3005), 18/18 circles blocked by unit edges.  **For every T <= 1 and β <= 0.3005 no 5-colouring of
G_T(X96′) colours the points with |b| >= β by half-open b-quarters plus one extra colour.**  With robust Lemma Q (NUMERICAL:
β_Q(0.995) ≈ 0.2998) the minimal patch is blocked for every T >= 0.995.  Construction limit: |b| <= 2ρcos(60° + θ)/(1 + ρ²) on the
deepest level (θ ≈ 12°: <= 0.31 at ρ = 1).

## 7. The barrier sets are easy for the other families (2026-12-03 07:35 UTC; NUMERICAL)
X48, X48′ (float) and X96′: central simplex fans (eval_central.py / rot_measure.py, 4000 Haar rotations) have P_good(0.999) =
0.97–0.99, E_0.999 = 5·P(C₀ bad) = 0.016–0.029; F23 (f23_X.py on the exact witnessed cells: unit-partner directions, plus ŷ on the
sphere) fits every φ for every k0 with slack 14.9° (X48) and 17.7° (X48′).  The barrier is specific to quarter (Theorem R) rules.

## 8. Voronoi + pole patch (review 0813: keep going; no new frames) (2026-12-03 08:45 UTC; NUMERICAL)
**Canonical part (W-Voronoi):** every point gets the colour of its nearest contact in the contact plane W (= largest barycentric
coordinate μ_k), contacts their own index.  Same-part T-far pairs need ⟨b_x, b_y⟩ <= (η − 1/9)/2 (PROVED: Φ = ⟨μ̃_x, μ̃_y⟩ − 3δ_xδ_y
>= (1/3 + δ_x)(1/3 + δ_y) − 3δ_xδ_y >= 1/9), so only large opposite b's conflict.  (U1, vor_geom.py, SLSQP, NUMERICAL): the largest
same-part distance with |b| <= β is 0.886 / 0.937 / 0.9925 / 1.016 at β = 0.30 / 0.35 / 0.40 / 0.42 (extremal pairs: bulge points on
the two Voronoi boundaries of a part).  So at T = 0.999 the Voronoi colouring of {|b| < 0.4} is proper.
- It handles the Lemma X mechanism completely: the 435 set, X48, X48′, X96′ are properly Voronoi-coloured (ve_test.py).
- C15* forces the patch: Voronoi on |b| < β fails for β > 0.287 (Barrier C15*(T)); the conflict patch (larger-|b| endpoints of
  same-part T-far pairs, vp_patch.py) is the three poles, an odd cycle.  Dense single stars give another odd patch: the star's
  equator (|b| = 1/2) on a Voronoi tie line is a near-antipodal 'Borsuk circle' (χ = 3).
**Rule U″ (ru2_test.py), T = 0.999, β_P = 0.4.** Patch P = {non-contacts with |b| >= 0.4}.  Choice: rotation α of the half-open
b-quarters and an injective map quarters → {3, 4, k1, k2} (two free colours, two borrowed contact colours; k3 = the third contact).
Initial colouring: Voronoi off the patch, quarter colour on the patch.  Repairs in order: R1 patch points of colour k ∈ {k1, k2}
T-far from the contact p_k → k3, else 3, else 4; R2 Voronoi points of a borrowed colour T-far from a patch point of that colour →
3, 4 or k3, else the conflicting patch points → k3/3/4; R3 remaining patch conflicts → k3/3/4.  Valid iff no monochromatic T-far pair.
Robust Lemma Q keeps each patch quarter proper (|b| >= 0.4 ⇒ distance <= 0.980).
| set | valid choices (α step 10°, 36 maps) |
|---|---|
| C15*, the 435 set, X96′ (quarter barrier, exact), X48′, cb_r333_f | 1296/1296 |
| tstar_r333, f23adv, isoB_r033, eq_r033 | 1296, 1296, 1266, 1248 /1296 |
| (older R2: dense stars 390–692, star0 1246, adv740/1281 908/850, ubincr 834–850, rqadv 1192–1212, row eq/iso r 0.30–0.33 744–1296) | all > 0 |
**Claim U″(T = 0.999):** every finite admissible X at r = 1/3 (and on the row 0.301 < r <= 1/3, with W = span of the three
contacts) has a choice for which Rule U″ is a proper 5-colouring of G_T(X).  Proof plan: (U1) Voronoi margin; (U2) robust Lemma Q
on the patch; (U3) a valid choice exists — the only failures seen are R2 failures (a Voronoi point with |b| ≈ 0.32–0.36 T-far from
patch points in three quarters).
**Prediction P-U (2026-12-03 08:46 UTC, before the runs):** the greedy adversary ru_adv.py (R2 gadgets + random admissible points, α step 15°,
864 choices) ends with >= 10 % of the choices valid on all six runs (200 steps).  **Stop trigger:** a run reaches 0 valid choices →
re-check on the 5° grid and with SAT; if Rule U″ is blocked, isolate the mechanism and certify it exactly.
**Outcome P-U (2026-12-03 08:51 UTC):** holds trivially — the greedy ru_adv runs (6 × <= 200 steps) never invalidated a single choice (864/864):
too weak.  **Prediction P-UC (2026-12-03 08:51 UTC, before the runs):** the CEGAR adversary ru_cegar.py (R1 gadget = shadow point of a borrowed
contact in its quarter + two patch points in the free quarters and one Voronoi-k3 point, all T-far from it; SLSQP) stalls with >= 5 %
of the choices valid on all runs (β_P = 0.35 and 0.4; 300 iterations).  **Stop trigger:** 0 valid → 5° grid + SAT + mechanism.
**Outcome P-UC part 1 (2026-12-03 09:00 UTC): HOLDS.**  R1-gadget CEGAR (ru_cegar.py, 300 iterations, stop after 150 failed gadget solves):
final valid choices 444, 492 (β_P 0.35), 432 (β_P 0.4), 666 (from tstar_r333) of 864; from C15* no gadget fits (864).  Big sets at
β_P = 0.35 (rw1–rw5): densestar 684, star_exact_4000 858, starplus 1146, star0 1248, adv740 1282, adv1281 1274, ubincr 1126,
rqadv 1296/1292, stars3 572–1132 of 1296.  Part 2 running: CEGAR with R1 and R2 gadgets (8-point R2 gadget: a Voronoi point of a
borrowed colour T-far from patch points in its own and both free quarters and from a k3 point, plus the fallback blockers).
**Row safety:** the Voronoi margin U1 degrades as r decreases (β = 0.4: 0.9925 at 1/3, 1.005 at 0.32, 1.022 at 0.302 — fails); with
β = 0.35 it is <= 0.9694 on the whole row (eq r = 0.302–1/3, iso r 0.30, 0.32) — so **β_P = 0.35** is the row parameter.
**Reduction for certification:** with u, v the W-projections and s = |b|, s_max(u) := min(β, √(r − |u|²), min_k √(1 − |u − p_k|²)):
(U1) max_{x,y same part, |b| <= β} |x − y|² = max_{u,v ∈ Vor_k} |u − v|² + (s_max(u) + s_max(v))² (opposite b's are extremal);
(U2) max_{|b| >= β, ⟨b,b′⟩ >= 0} |x − y|² <= max_{u,v} |u − v|² + s̄(u)² + s̄(v)² with s̄ the unclipped bound (orthogonal b's
extremal).  Both are 4-variable problems for a fixed contact triangle: interval branch-and-bound next.
**Outcome P-UC part 2 (2026-12-03 09:45 UTC): HOLDS.**  CEGAR with R1 and R2 gadgets (5 runs, 400 iterations, 3 restarted from stalled sets):
final valid 592, 488, 426, 488, 406 of 864 (47–69 %); restarts add almost nothing (444 → 426, 492 → 488, 432 → 406).
**CERTIFIED margins at r = 1/3 (cert_u12.py, outward mpmath intervals, 4-variable reduction above):**
| claim | statement | boxes | verdict |
|---|---|---|---|
| U1(0.35), T² = 0.9 | same Voronoi part, |b| <= 0.35 ⇒ |x − y| < 0.9487 | 3,083 | CERTIFIED |
| U2(0.35), T² = 0.99 | |b| >= 0.35, b-angle <= 90° ⇒ |x − y| < 0.995 | 299,155 | CERTIFIED |
| U2(0.4), T² = 0.998001 | |b| >= 0.4, b-angle <= 90° ⇒ |x − y| < 0.999 | 54,947 | CERTIFIED |
Reviewer (2026-12-03 09:48 UTC): U1 and U2 SOUND (reductions, enclosures, pruning, termination); an independent outward fixed-point B&B
reproduced all three (3,307 / 293,483 / 50,823 boxes).
So at r = 1/3 with β_P = 0.35 the canonical Voronoi classes and the patch quarter classes are proper with margin 0.995.
**Row windows (row_scan.py, W-grid 70², NUMERICAL):** β must satisfy U2(β) < T² <= ... i.e. β ∈ [β2, β1]; per contact triangle the
window is non-empty (narrowest found ≈ 0.029: r 0.315, central angles 126°/108°/126°: [0.357, 0.386]; r 0.305: [0.331, 0.362];
r 0.3015: [0.309, 0.348]; r = 1/3: [≈0.30, 0.40]) but no single β fits the whole row: **β_P must depend on (r, contact triangle)**
(e.g. the window midpoint).  Scan stopped at r = 0.325 by the time cap (r 0.325–1/3 equilateral-like: windows wider).

### §9 Strict patch extension PE(β) (2026-12-03 10:07 UTC)
**PE(β, T):** near points (|b| < β) keep their W-Voronoi colour (contacts their index); the patch P = {non-contacts, |b| >= β} is
list-coloured with L(x) = {3, 4} ∪ {k : x not T-far from any near point of colour k}.  Deletion of P leaves a canonical colouring that
is proper with margin (U1); PE asks whether it extends.
- **C15* kills PE(β) for β > (√3/2)(T² − 2/3)** (= 0.2869 at T = 0.999; PROVED, 3 lines: the poles (u = 0, |b| = R) are at distance
  >= T from the crowns of all three colours iff the crowns have |b| >= that bound, then the three poles have L = {3, 4} and form a triangle).
  lx_ext.py confirms: β = 0.35 → C15* fails (pole triangle, L = {3, 4}).
- **Lemma TF (NUMERICAL, tf_geom.py, SLSQP 60 starts):** a patch point can be forbidden for all three contact colours only if
  β >= 0.28694 (T = 0.999), 0.27144 (T = 0.99); the minimiser is the C15* pole/crown configuration.  So for β < 0.2869 every
  patch point keeps >= 1 contact colour (|L| >= 3).
- **Tests (lx_ext.py, T = 0.999, β = 0.22 / 0.25 / 0.28):** PE holds on C15*, the 435 set (empty patch), tstar_r333, tstar15,
  cb_r333_d/e/f, X96′, rucegar s11–s15, blk36, blk48, f23adv_s2, d3adv, lxadv_s1.
- Window at r = 1/3, T = 0.999: PE needs β < 0.2869 (C15*), and U2 (patch quarters proper) needs β >= ≈ 0.215 → β_PE = 0.25.
**Prediction P-PE (before the runs):** the CEGAR adversary pe_adv.py (moves: near point T-far from a patch point of its colour; patch
point blocking 1–5 colour classes) stalls with PE SAT on all runs (β = 0.25, T = 0.999; 400 iterations, 6 seeds, starts: none,
tstar_r333, cb_r333_f, C15*, rucegar s13, blk48).  **Stop trigger:** PE UNSAT → minimise, exact check, record as barrier to PE.
**Outcome P-PE (2026-12-03 10:17 UTC): HOLDS.**  pe_adv.py, 6 runs (400 iterations or 300 failed moves): final n 57–326, PE SAT on all.  Big sets
(lx_ext.py, β = 0.25, AWS lxe1–4): PE holds on densestar, star_exact_4000, starplus, star0, adv740, adv1281, ubincr, rqadv s4/s5,
stars3 s1–s4, lxadv_s2.  Row sets (β = 0.25 / 0.30 / 0.35): PE holds on eq r 0.31 / 0.325 / 0.33, iso r 0.32, isoA 0.325, isoB 0.33,
cb_r030eq, cb_r030iso, cb_r032iso (near conflicts 0 everywhere).
**CERTIFIED (cert_u12.py mode U1P, 2026-12-03 10:17 UTC):** at r = 1/3, any point x ∈ Ω₃ and any point z with |b_z| <= β in the same closed
W-Voronoi part satisfy |x − z| < 0.999 for β = 0.25 (2,983 boxes, max 0.99766) and β = 0.28 (6,843 boxes, max 0.99798); fails at 0.30.
**Consequence (PROVED from U1(0.35), U1P(0.28)):** in the pure W-Voronoi colouring of an admissible X at r = 1/3, every
monochromatic pair at distance >= 0.999 ("bad pair") has both |b| > 0.28.  So PE reduces to repairing bad pairs.
**Rule W (β = 0.28):** Voronoi colours everywhere, except points with |b| >= 0.28 and b-angle in the half-open semicircle
[α, α + 180) get 3 / 4 by quarters.  Proper iff (U2(0.28): quarters proper — certification running) and
**Claim H:** some α has no bad pair with both b-angles in [α + 180, α + 360).  Claim H ⇒ Open3 at r = 1/3 with T = 0.999.
Rule W valid rotations (1° grid): >= 176/360 on all 25 test sets (C15* 179, blk36 176, blk48 181, 435 set 360).
**Prediction P-CW (2026-12-03 10:17 UTC, before the runs):** the Claim-H adversary cw_adv.py (moves: a new point T-far from an existing point of its
part, or a new bad pair, inside a still-valid semicircle) stalls with >= 5 % valid rotations on 6 runs × 400 iterations.
**Stop trigger:** 0/360 → recheck on the exact arc union, minimise, certify exactly (barrier to Rule W, not to PE).
**Outcome P-CW (2026-12-03 10:30 UTC): HOLDS as stated, but the trend is down.**  cw_adv runs: 52, 121, 180 (from C15*), 164, 131, 165 /360;
fresh longer runs 45 and 32 /360 (8.9 %); restarts from stalled sets add nothing (SLSQP finds no feasible move).  Same-part points
can carry b-angles all round the circle (cwadv_s15: part 1 points at b-angles 26°–314°, |b| 0.32–0.57, |u| <= 0.37), so the
"pole triple" picture (valid >= 50 %) is not the mechanism.  Claim H is doubtful; Rule W is a test rule, not the lemma.
**U2(0.28) CERTIFIED** (cert_u12.py, T² = 0.998001, 1,364,091 boxes): patch quarters at |b| >= 0.28 are proper at T = 0.999.
**Row (grid 60², NUMERICAL):** Rule W's window [U2 lower end, U1P threshold] is non-empty for equilateral triangles on the whole row
but EMPTY for some isosceles ones (r 0.315, central angles 126/108/126: [0.333, 0.324]; r 0.305, 130/100/130: [0.327, 0.305]).
**Claim V2 (the clean patch-extension statement):** G_T(X) has a proper colouring c(x) ∈ {vor(x), 3, 4} (Voronoi colour or one of two
extra colours).  Equivalently: the bad-pair graph has a vertex cover C with G_T[C] bipartite (C = the patch, X  C keeps the canonical
Voronoi colouring, proper by U1/U1P).  **Tests (v2_test.py, T = 0.999): HOLDS on all 41 sets** — C15* (C = two poles + one crown),
the 435 set (no bad pairs), cex4 sets, X96′, all adversary outputs (rucegar, peadv, cwadv incl. s14/s15 with 68/95 bad pairs),
blk36/48 (158/375 bad pairs, |C| 30/46) and the row sets r = 0.30–0.33 (eq, iso, isoA, isoB, cb_r030/r032).
**Prediction P-V2 (2026-12-03 10:30 UTC, before the runs):** the V2 adversary v2_adv.py (new point blocking all three options: T-far from a kept
point of its part, a colour-3 point and a colour-4 point) stalls with V2 SAT on 6 runs × 600 iterations (starts C15*, blk48,
cwadv_s15, tstar_r333, peadv_s6, cb_r333_f).  **Stop trigger:** V2 UNSAT → check PE (full lists) on it, minimise, exact check.
**Outcome P-V2 (2026-12-03 10:35 UTC): HOLDS** (v2_adv.py, 6 runs; final n 17–230, V2 SAT on all; the move "block all three options" is rarely
feasible, so this adversary is weak).  **V2 with the patch fixed to P = {|b| > 0.28}** (BFIX = 0.28, points with |b| <= 0.28 keep
Voronoi): HOLDS on every set — all 28 small/adversarial sets at r = 1/3 and the big ones (densestar 765 bad pairs, star_exact_4000,
starplus, star0, adv740, adv1281, ubincr 1260 bad pairs, rqadv s4/s5, stars3 s1–s4, lxadv_s2, X48′).
**Rule S3 (three 120° b-sectors, rotation γ):** points with |b| > 0.28 in [γ, γ+120) keep Voronoi, [γ+120, γ+240) → 3,
[γ+240, γ+360) → 4.  Fails only on (i) cross-part T-far pairs with b-angle in (90°, 120°) inside one 3/4 sector, (ii) same-part
pairs with b-angle in [119.8°, 120°).  Valid rotations: >= 149/360 on all tested sets, 360/360 on the Rule-W adversary outputs
(cwadv s1, s14, s15) — W and S3 fail on complementary edge types (W: same-part, b-angle >= 119.8°; S3: mostly cross-part, < 120°).
SAT solutions of V2 use colour classes spanning 120°–180° of b-angle (W-structure exploited), so no b-angle-only rule is the
extension in general.

#### §9 summary (2026-12-03 10:35 UTC) — the patch-extension lemma at r = 1/3, T = 0.999
| Item | Statement | Status |
|---|---|---|
| canonical part | W-Voronoi colouring of {|b| <= 0.35} is proper in G_0.999 (same-part pairs < 0.9487) | CERTIFIED, reviewed |
| forced patch | every monochromatic edge of the full W-Voronoi colouring of X has both ends in P = {|b| > 0.28} | CERTIFIED (U1P), reviewer pending |
| patch quarters | points with |b| >= 0.28 at b-angle <= 90° are < 0.999 apart | CERTIFIED (U2(0.28)) |
| patch cannot shrink | fixed-Voronoi extension fails for patch {|b| >= β}: on C15* if β > 1/√12 = 0.2887 (crowns near); on C15*(T) (§1: spherical crowns at height t* = (√3/2)(T² − 2/3) = 0.28694, admissible) if β > t* — the poles are T-far from crowns of all 3 colours, so lists {3, 4} on a triangle | PROVED (C15*(T) admissibility from §1, unreviewed) |
| extension V2 | P can be coloured from {Voronoi colour, 3, 4} | NUMERICAL: 49 sets + 4 adversaries; OPEN |
| canonical extension | Rule W / Rule S3 (one rotation) | NUMERICAL; W pushed to 9 % by its adversary |
| row | V2 holds on the row sets r 0.30–0.33; ingredients certified only at 1/3 | NUMERICAL |
Reviewer (2026-12-03 10:36 UTC): U1P SOUND, forced-patch corollary SOUND (ties harmless: same colour ⇒ same closed cell), reduction SOUND as
an implication (universal V2 OPEN); "patch cannot shrink" wording fixed as above.
Reduction (PROVED): V2 for every finite admissible X at r = 1/3 ⇒ Open3 at r = 1/3 with uniform T = 0.999 ⇒ compact Open3 at 1/3
(compactness principle).  V2 is Open3 restricted to colourings of the form "Voronoi + two free colours" — a strengthening, not a proof.

**V2 margin = free margin on the hard sets (v2_margin.py, 2026-12-03 10:39 UTC, exact binary search over distances + SAT):**
| set | t_V2 (Voronoi + {3, 4}) | t* (free 5-colouring, contacts fixed) |
|---|---|---|
| C15* | 0.81650 | 0.81650 |
| tstar_r333 (cex4 certified record set) | 0.90279 | 0.90279 |
| cb_r333_f | 0.90357 | 0.90357 |
| blk48 | 0.79688 | 0.79688 |
| 435 set | 0.68760 (pure Voronoi, no recolouring) | 0.68760 |
| cwadv_s15 / peadv_s6 / rucegar_s13 / f23adv_s2 | 0.7635 / 0.8379 / 0.8170 / 0.7576 | 0.7432 / 0.7973 / 0.7653 / 0.7509 |
On cex4's hardest sets the optimal colouring IS of V2 type (3 and 10–12 recoloured points at T ≈ 0.903).
**Prediction P-V2T (2026-12-03 10:39 UTC, before the runs):** v2_adv.py at T = 0.95 stalls with V2 SAT on 4 runs; at T = 0.92 it may reach
V2 UNSAT — every such set is checked for free 5-colourability at 0.92 (expected SAT: cex4's record is 0.9028).
**Stop trigger:** free 5-colouring UNSAT at T >= 0.92 → new record for Open3 at 1/3: certify exactly (DRAT) at once.

**Row (2026-12-03 10:57 UTC).**  (1) V2 margins on the row sets equal the free 5-colouring margins on 7 of 9 (v2_margin.py):
eq r 0.31 0.81026, eq 0.325 0.71533, eq 0.33 0.83523, isoB 0.33 0.76727, cex4 row sets cb_r030eq 0.87801, cb_r030iso 0.87073,
cb_r032iso 0.89037 (= free); iso r 0.32 0.74723 (free 0.74210), isoA 0.325 0.83329 (free 0.80488).
(2) **Forced patch on the whole row — cert_u1p_row.py** (nested interval B&B: outer boxes in (r, A, B) = squared circumradius and two
central angles of the contact triangle, all three angles <= 2 asin(1/(2√r)); inner boxes (u, v) for each of the three closed W-Voronoi
cells): U1P(0.25) at T² = 0.998001, i.e. a point of Ω₃(r) is never 0.999-far from a same-part point with |b| <= 0.25.  Slices
r ∈ [0.309, 1/3] CERTIFIED (outer 79 + 51 + 35 + 17 + 7 + 1 boxes); [0.301, 0.309] running.  (True maximum at r = 1/3 is
2R² + 2Rβ = 0.9553 — pole at u = 0 against a crown-type point; the "largest closed upper bound" printed by cert_u12 is not the maximum.)
Single-configuration certificates U1P(0.28) also at eq r 0.31 / 0.33 and iso r 0.315 (125.9°/108.2°), 0.305 (129.7°/100.6°),
0.3015 (131°/98°).

### §10 Patch LIST extension PLE (review 1113 START 1, 2026-12-03 11:22 UTC)
**Statement PLE(β, T).**  Admissible X at squared circumradius r ∈ [0.301, 1/3] (three contacts).  Exterior E = contacts ∪
{non-contacts with |b| <= β}, frozen with the W-Voronoi colouring (contacts their own index; ties: smallest index).  Patch
P = {non-contacts with |b| > β}.  List L(x) = {0, …, 4} minus every colour of an exterior z with |x − z| >= T (conservative: this
also covers the convention "> T").  PLE: G_T[P] has a proper L-colouring.  (PLE ⇒ a proper 5-colouring of G_T(X), so PLE(β, 0.999)
for all finite admissible X ⇒ Open3 on the row with T = 0.999.)
**Exact tests (ple_exact.py, Q(√3) arithmetic, T² = 0.998001):**
| set | β | exterior | patch | lists | result |
|---|---|---|---|---|---|
| C15* | 1/4 | 3 contacts (proper) | 3 poles + 9 crowns | all {0..4} | list-colourable |
| C15* | 1/√12, 0.29, 0.35 | contacts + crowns (proper) | 3 poles | {3, 4} each | **NOT list-colourable** |
| 435 set | 1/4, 1/5, 1/10 | all 435 points, Voronoi colouring proper | empty (max |b| = 0.0627) | — | extends (trivially) |
| 435 set | 0 | contacts | 432 points | sizes 3–4 | list-colourable |
C15* minimal obstruction (β >= 1/√12): the three poles, lists {3, 4}, pairwise distance 1 (a triangle); pole k loses 0, 1, 2 to the
crowns (0,k), (1,k), (2,k) at distance exactly 1.  With C15*(T) (§1: crowns at height t* = (√3/2)(T² − 2/3) = 0.28694, admissible) the
same obstruction holds for every β ∈ (t*, 1/√12].  **Label: FAMILY member PLE(β), β > t*, fails (exact obstruction).**
**Certified list facts for β = 1/4, T = 0.999:**
(L1) {3, 4} ⊆ L(x) — the exterior uses colours 0–2 only.
(L2) vor(x) ∈ L(x) — U1P(0.25): no point of Ω₃(r) is 0.999-far from an exterior point of its own closed Voronoi part.  CERTIFIED for
every r ∈ [0.301, 1/3] and every admissible contact triangle (cert_u1p_row.py, ten slices, directed endpoints; **directed-endpoint
audit: reviewer SOUND**, 2026-12-03 11:22 UTC); at r = 1/3 also U1P(0.28).
(L3) at r = 1/3, patch edges join b-angles more than 90° apart — U2(0.25), CERTIFIED (4,301,143 boxes).  Not certified on the row
(numerically U2(0.25) fails for some r < 1/3 triangles).
So |L(x)| >= 3 with L(x) ⊇ {vor(x), 3, 4}; V2 (§9) is PLE with the smaller lists {vor(x), 3, 4} (label: stronger CANDIDATE).
**Status of PLE(1/4, 0.999): CANDIDATE, unproved.**  List-colourable on all 49 float test sets (lx_ext.py, β = 0.22–0.28) and on
6 pe_adv adversary runs (no obstruction observed); margin on the hardest sets ≈ 0.90 (V2 margin = free margin, §9), far below 0.999.
**Why no proof yet:** with only (L1)–(L3) the statement is false combinatorially — dense patches on the b-circle with all three
parts present cannot be coloured from {vor, 3, 4} (3 and 4 each fit in a 90° arc, each part keeps < 120°).  Admissibility (diameter
<= 1) must exclude such patches; no lemma doing so is proved.
**Prediction P-PLE (2026-12-03 11:24 UTC, before the runs):** the pool-based CEGAR ple_dcegar.py (cex4 dcegar adapted: kill point = admissible z
that is T-far from some point of every colour it may take; exterior z only its Voronoi colour) STALLS without an obstruction to
PLE(1/4, 0.999) on 5 runs (starts: none, C15*, blk48, cwadv_s15, peadv_s6; up to 400 points), and in V2 mode at T = 0.91 / 0.92
(above the free record 0.9036) it stalls too (V2 margin stays below 0.91 on the grown sets).  **Stop trigger:** PLE UNSAT at 0.999 →
exact recheck (ple_exact-style), minimise, report as exact obstruction to the CANDIDATE PLE(1/4); V2 UNSAT at 0.91 → free 5-colouring
check at 0.91 (if UNSAT too: new record for Open3 at 1/3 → exact certification at once).
**P-PLE first round (2026-12-03 11:30 UTC):** PLE(1/4, 0.999) mode: from contacts only no kill point (score 0.63); from C15* stall at n 20 (best
kill score 0.976), blk48 stall at n 102 (0.982), peadv_s6 stall at n 228 (0.994); from cwadv_s15 the run reached the 400-point cap
with PLE still SAT (kill points kept existing, recolouring absorbed each) — to be continued.  V2 mode at T = 0.91 reported UNSAT at
n 81 / 89 (from tstar_r333 / cb_r333_f): **stop trigger checked — artefact of Voronoi ties**: 8 / 13 added points lie within 1e-6
of a cell boundary (SLSQP drives them there) and float argmin broke the ties badly; with closed-cell lists (a tie point may take
either part's colour) V2 is SAT at 0.91 on both, and the free 5-colouring margins stay 0.90279 / 0.90357 (no record).
Fix: candidates must be 1e-6 inside a cell; existing tie points get closed-cell lists in V2 mode.  Rerun below.
**Local structure of the patch graph (2026-12-03 11:33 UTC; from U2(0.25), CERTIFIED at r = 1/3):** for every patch vertex x with b-angle φ,
all its G_0.999[P]-neighbours lie in the open semicircle (φ + 90°, φ + 270°), which splits at φ + 180° into two arcs of width 90°,
each independent (U2).  Hence **every neighbourhood in G_0.999[P] is bipartite** (no odd wheels; triangles only with all three
b-angles pairwise > 90°).  Small consequence (PROVED): G_0.999 is K4-free in Ω₃ (four points pairwise >= s need radius >= s√(3/8) > R), every K4-free graph on
<= 5 vertices is 3-choosable (the only one of minimum degree 3 is W4 = K1 + C4: colour the centre, the rim C4 is 2-choosable), so with
|L| >= 3 an obstruction to PLE needs >= 6 patch points; the 6-vertex candidate W5 = K1 + C5 is excluded by local bipartiteness.
**Data on lists (β = 1/4):** points with |L| = 3 (both other contact colours deleted) are rare (0–58 per set) and lie on the rim
of the patch region (|u| 0.39–0.52, |b| 0.25–0.40); among them no same-part 0.999-edge occurs on any test set.
**P-PLE second round (2026-12-03 11:37 UTC) — V2 mode, ties fixed (candidates 1e-6 inside a cell): V2 UNSAT at T = 0.91 / 0.91 / 0.905**
(pv5/pv6/pv7, n 74 / 90 / 70, from tstar_r333 / cb_r333_f), while the free 5-colouring margins stay 0.90279 / 0.90357 / 0.90279
(no record).  Mechanism: 5–9 added points sit exactly 1e-6 inside the "wrong" Voronoi cell; letting points within 2e-6 of a
boundary use either neighbouring cell makes V2 SAT on all three (tolerances 2e-6, 1e-4, 1e-2).  So **the rigid Voronoi frame costs
margin: candidate V2 at T = 0.91 is refuted (float; no exact certificate made — it is not the claimed T)**, and the failure mode is
boundary points, not patch geometry.  Relevant fix for any frame-based extension: thickened cells (points within δ of a boundary
may take either part's colour; U1P has room: its maximum at β = 1/4 is 0.9553 < 0.998).
PLE at 0.999 (pd6/pd8) keeps finding kill points (scores 0.9994–1.0000) and stays SAT at n 720 / 580; pd7 stalled at n 63.
**Thick cells (2026-12-03 11:46 UTC):** U1P(0.25) also holds when x lies in the δ-THICKENED cell (|u − p_k|² <= |u − p_j|² + δ, δ = 1/20) and z in
the closed cell: CERTIFIED at r = 1/3 (cert_u12.py THICK=1/20, 4,483 boxes; also δ = 1/100) and r ∈ [1/3, 1/3] by cert_u1p_row.py
(12,969 inner boxes); row slices running (ctk1–6).  So **(L2′) L(x) ⊇ {k : x in the 1/20-thickened cell k} ∪ {3, 4}**: patch points near
a cell boundary keep both neighbouring contact colours — the boundary mechanism that refutes V2 at 0.91 cannot delete them in PLE.
V2 adversary at T = 0.95 / 0.97 / 0.999 (pv9–pv12): stalls, V2 SAT (the boundary mechanism needs T <= ≈ 0.91 here).
**pd6/pd8 outcome (2026-12-03 11:58 UTC):** both reached the 1,500-point cap with PLE SAT, but the growth was degenerate: 1,431 / 1,439 points have a
partner within 1e-3 (exact duplicates present) — the SLSQP polish kept returning the same constrained optimum.  Read as: no
obstruction observed, NOT as evidence of hardness.  Fix: candidates within 1e-3 of an existing point are rejected; rerun pe1–pe6
(starts: cex4 row sets cb_r030eq, cb_r032iso, iso_r032 at r = 0.30–0.32, and cwadv_s15, cwadv_s1, cb_r333_f at 1/3).
Row PLE runs before the fix: cb_r030iso stalled at n 50; others killed for the rerun.
**Outcome P-PLE (2026-12-03 12:05 UTC): HOLDS.**  Dedup-fixed pool CEGAR at T = 0.999 (pe1–pe6): every run STALLS with PLE(1/4) SAT — row
starts cb_r030eq (r 0.30) n 46, cb_r032iso (r 0.32) n 45, iso_r032 n 602; r = 1/3 starts cwadv_s15 n 73, cwadv_s1 n 62, cb_r333_f n 49
(no admissible kill point reaches 0.999; best scores 0.976–0.994).  No obstruction observed; PLE(1/4, 0.999) remains a CANDIDATE.
**Thick-cell U1P(0.25), δ = 1/20, on the row:** slices [0.301, 0.302], [0.302, 0.303], [0.303, 0.305], [0.313, 0.321], [0.321, 1/3]
CERTIFIED (same directed code as the audited version, plus the THICK test on x); [0.305, 0.313] running.

**Goal review (2026-12-03 12:08 UTC): INCOMPLETE** — gaps: (1) a proof that every patch extends at β = 1/4, T = 0.999 (needs a lemma that uses
admissibility to exclude bad list configurations); (2) an exact admissible X with non-5-colourable near-diameter graph.  List-extension
task: tests, audit, labels done; proof/obstruction not done.
**Gap 1 step — candidate admissibility lemmas (r34_geom.py, SLSQP, 2026-12-03 12:08 UTC): both REFUTED (float configurations).**
- R4 ("deletions only on the rim |u| >= 0.38") FALSE: an admissible pair x (|u| = 0.042, |b| = 0.576) and exterior z (cell 2, |b| 0.25)
  at distance in [0.999, 1] — a near-pole patch point can lose a contact colour.
- R3 ("two same-cell patch points that both lost both other colours are never 0.999-far") FALSE: x = (0.015, 0.417 | 0.397, −0.031),
  y = (0.018, 0.134 | −0.559, 0.044), four exterior deleters, all pairwise <= 1, slack 0.001.  (Harmless by itself: x, y take two of
  {0, 3, 4}.)  The "rim" pattern in the test sets was a property of the sets, not of Ω₃.  Label: CANDIDATE lemmas R3, R4 — refuted.
**Gap 2 (no-mechanism status):** OBSTRUCTION.md (reviewed) stands; the PLE/V2 searches here found no obstruction at 0.999 and the only
failures (V2 at 0.905–0.91) come from the rigid frame (points 1e-6 inside the wrong cell) with the free 5-colouring margin unchanged
(0.9028/0.9036), i.e. no new forcing mechanism for Open3.  No sweep started.
**Where the proof gap sits:** every canonical extension tested is a one-parameter rotation rule (W, S3, U″, quarter-list) whose
failure set is a union of arcs over bad pairs; existence of a good rotation needs a global covering/capacity inequality of the same kind
cap2 now owns for crux3's PCF.  PLE itself is not rotation-based; no admissibility lemma that would make it provable is known.

#### §10b Constructive extension: greedy and Kempe (2026-12-03 12:18 UTC)
**Rule G (greedy-|b|, kempe_ext.py):** exterior frozen; patch points in decreasing |b| take the first free colour of
[own cell, 3, 4, other list colours].  On all 17 tested sets (C15*, cex4 sets, X96′, blk36/48, rucegar, peadv, cwadv, pe CEGAR
outputs, row sets iso_r032/isoB_r033) Rule G succeeds with NO Kempe swap (also in b-angle order); at most 2 of {own, 3, 4} are ever
blocked; 52–100 % of patch points keep their own cell colour.
**Necessary witness for the first failure of Rule G (gw_geom.py):** x stuck ⇒ earlier (larger |b|) points y1 (same cell, far),
y2 coloured 3 (own colour blocked by a same-cell z2), y3 coloured 4 (blocked by same-cell z3 and a colour-3 w3, itself blocked by
same-cell v3), and x's two other contact colours deleted (exterior) or used (earlier).  This 10-point witness is REALISABLE in every
cell/branch case (SLSQP slack 0.001 = the maximum possible), so no local-witness proof of Rule G exists.  Running Rule G on the 80
witness sets: **Rule G gets stuck on 48 of 80 (RULE refuted, float)**; one Kempe swap fixes all 48 (**Kempe-greedy: 80/80**), and
PLE (SAT) holds on all 80.
**Candidate next:** Kempe-greedy as the constructive extension (critical-graph colour extension, review 0413) — falsify first.
**Prediction P-KG (2026-12-03 12:19 UTC, before the runs):** the Kempe-greedy adversary kg_adv.py (hill climbing on (failure, #Kempe swaps,
#tight points) over pool + SLSQP candidates) makes Kempe-greedy fail on >= 1 of 8 runs within 300 iterations (it is a single-pass
rule with one swap per point); PLE (SAT) stays satisfiable on every failure set.  **Stop trigger:** PLE UNSAT on a failure set →
exact recheck (rationalise, ple_exact-style), minimise → exact obstruction to the CANDIDATE PLE(1/4).
**Outcome P-KG (2026-12-03 12:25 UTC): FAILED as a prediction — Kempe-greedy survived all 8 runs** (starts: 6 witness sets, tstar_r333,
cwadv_s15; final n 19–171; at most ONE Kempe swap ever needed; every run ended when no admissible point 0.999-far from two others
remained ("empty pool") — a saturation stop, which excludes nothing beyond the sets reached).  Label: RULE Kempe-greedy — not refuted.
**Thick-cell U1P(0.25), δ = 1/20 — CERTIFIED on the whole row** (ctk1–ctk6: [0.301, 0.302], [0.302, 0.303], [0.303, 0.305],
[0.305, 0.313], [0.313, 0.321], [0.321, 1/3]; same directed-endpoint code as the audited version plus the thickening test).
So **(L2′) holds row-wide: L(x) ⊇ {k : x in the 1/20-thickened cell k} ∪ {3, 4}.**
**Kempe-greedy on the big sets (kgb1–4, 2026-12-03 12:30 UTC):** proper colourings of G_0.999 (0 monochromatic edges, exterior frozen) on densestar
(5,245 patch points, 5 Kempe swaps), star_exact_4000 (0), starplus, star0, adv740, adv1281, ubincr (0 each), stars3 s1–s4 (6/6/6/2),
rqadv_s4, lxadv_s2, row sets eq_r031, isoA_r0325, cb_r030eq/iso, cb_r032iso (0), pe/kg adversary outputs (0–1).  Plain greedy would
be stuck on the dense stars (3 of {own, 3, 4} blocked at 35–151 points each).  (L2′) row-wide: reviewer SOUND (2026-12-03 12:30 UTC).
**State of the list extension (2026-12-03 12:30 UTC):** PLE(1/4, 0.999) — CANDIDATE, list-colourable on every set; a constructive extension
(Kempe-greedy: decreasing |b|, preference own cell > 3 > 4, one Kempe swap per stuck point) never failed (≈ 45 sets, 80 witness sets,









[Showing lines 1-463 of 467 (50.0KB limit). Use offset=464 to continue.]












[Showing lines 1-476 of 477 (50.0KB limit). Use offset=477 to continue.]
**Witness-augmented SDP (sdp_wit.py, 2026-12-03 18:44 UTC): no effect.**  A patch point with list {cell, 3, 4} must be T-far from an exterior point of
each other contact colour (|b_z| <= 1/4, z in the closed cell of that colour, z in Ω3, diameter <= 1 to all); adding one witness variable
per lost colour leaves the SDP slack unchanged on all 18 relaxation-feasible candidates tested (the high-rank relaxation absorbs them).

**Lemma SEP (CERTIFIED, cert_sep.py: outward mpmath intervals, 4-D branch and bound over (u, v), D3 symmetry).**  At r = 1/3,
T² = 0.998001: if two patch points (|b| >= 1/4) are T-far, the angle between their b's exceeds 119.5° when their u's lie in the same closed
W-Voronoi cell (490,363 boxes; also 119°: 102,895 boxes) and exceeds 91° when in different cells (sp3, see below).  Reduction:
|x − y|² <= |u − v|² + s(u)² + s(v)² + 2|cos θ0| s(u)s(v) for b-angle <= θ0 (increasing in the angle and in |b|).  Numerical optima:
119.74° (G1) and 91.14° (rim points, |b| = 1/4).

**Circular embedding (the first 2-dimensional ingredient).**  By Lemma SEP the b-angles φ_i of a realised residual configuration form a
circular embedding: every edge at circular distance > 91° (different cells) or > 119.5° (same cell).  circ_cp.py (CP-SAT, integer grid
0.01°, required distance ceil(θ/0.01) − 1 so that the grid problem relaxes the real one; INFEASIBLE is exact integer reasoning) and
circ_embed.py (HiGHS MILP) agree: **142 of the 183 relaxation-feasible candidates admit no such embedding** (with 91°/119°: 114; with
90.5°/119.5°: 114; with only U2's 90°/90°: 0).  So these 142 are excluded on every admissible set: CERTIFIED separations + solver outcome.
41 candidates embed (35 even at the numerical optima 91.14°/119.73°): all G1-generated ones and 28 of the s10x series.
Position-dependent separations (zone_cp.py: each point picks a zone of its cell; separation = minimum over the zone pair, grid estimate):
3×3 zones do not exclude s207 #2; 6×6 zones: CP-SAT time limit (solver limit).  Without the diameter constraints (real_nodiam.py, local
SLSQP) the tested candidates still show edge slack <= −0.057, so the edge constraints in true geometry alone are presumably infeasible.
**Realisation attempts: all 183 relaxation-feasible candidates tried (rb1–rb8, rg2, rg6, homotopy, real_nodiam): no realisation found,
best slack −0.0457.  Prediction P-SDP HELD.**

**Tally of the outer-body search (lists {cell, 3, 4}, edges at b-angle > 90°):** 888 edge-critical uncolourable configurations found
(s24, s36, s101–s108, s202–s206 with G1 imposed in the generator, s207).  702 + Π7 excluded by EXACT rational SDP certificates (Lemma VC
type, dimension-free); 3 more SDP-excluded (cg207 certification running); 142 excluded by the circular embedding (Lemma SEP + solver);
41 remain, excluded by nothing but failed realisation (solver limit).
