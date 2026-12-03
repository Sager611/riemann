# PATCH.md — integral patch-extension lemma at r = 1/3 (open3b; orchestrator review 2026-12-03_0413 START 1)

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
**Lemma (blocking ⇒ no quarter extension; PROVED, 4 lines).** Fix T, β, a rotation φ and put S_v := {far x ∈ X (|b| >= β, non-contact) :
|x − p_v| >= T}.  If for every ordered pair of contacts (p, q) and all quarter colours j ≠ j′ some edge (|y − z| >= T) joins
S_p ∩ Q_j(φ) and S_q ∩ Q_j′(φ), then NO 5-colouring of G_T(X) gives every far point its closed φ-quarter colour or a fifth colour,
whatever the colours of the other points.  Proof: the three contacts are pairwise at distance 1, so two of them, p and q, get quarter
colours c_p ≠ c_q.  Take the edge (y, z) for (p, q, c_p, c_q): y lies in quarter c_p and is T-far from p, so y gets colour 5; likewise
z; but |y − z| >= T.  ∎  (Near points, the patch, play no role: no patch colouring can repair it.)
**Construction** (levels_far.py, lv_build.py): open3's Lemma X falsifier (LEMMA_X_FALSE.md: three interleaved depth levels per contact
pair, T-points on circles |g| = ρ_ℓ, A-points at the polar vertices) with θ-levels chosen small by levels.py (n = 48: θ_T = 11.03°,
13.08°, 15.43°, θ_A = 1.78°, 7.99°, 15.83°, slack 0.0018) and the scale reduced from ρ ≈ 10 to ρ ≈ 2: then most points are far.
- n = 48, ρ = 1.9–2.0 × (1, 1.0334, 1.0610), offsets 0°/17°/41°: 867 points, admissible (max distance 1.000000, |x| <= R),
  576 points with |b| >= 0.22 (min |b| 0.173–0.179); the far points alone block all far-only rule-A choices (3° grid).
- n = 96 (θ_T = 10.95°, 13.45°, 14.72°, θ_A = 1.67°, 5.42°, 14.46°), ρ = 2 × (1, 1.0423, 1.0582): 1731 points, admissible; far-only
  rule A blocked for every choice on a 0.25° grid at β = 0.22, 0.24, 0.25 (1152 / 864 / 864 far points); QR (rq_test.py) fails for
  all 30 rotations; G_0.999(X) is 5-colourable (SAT).  ρ = 1.6 is not admissible (max distance 1.017): decoupling needs ρ ≳ 1.9.
**Consequence:** at T = 0.999 every rule that colours the points with |b| >= β (β <= 0.25) by closed b-quarters, moving exceptions to
one extra colour, fails on an admissible set — however the near-W patch is coloured.  The patch would have to be thick (β >= ~0.3,
beyond the construction's max |b| at admissible scales) and then contains the whole Lemma X mechanism, the dense-star caps and the
C15* crowns: no simplification of Open3.  Changed hypothesis vs R085–R089: none of the anchored/union-bound barriers; this is the
quarter (Theorem R) family with a margin and an arbitrary patch.
**Prediction P-CERT:** the exact ℚ(√3) version (lvfar_exact.py, n = 48, ρ = 1.95 × ratios, rationalised angles and g) is admissible
and blocks all 18 (ordered pair, j′ − j) circles exactly at T² = 0.998001, β² = 0.0484.  **Stop trigger:** an exact check fails →
re-tune (scale 2.0, n = 96) once, then report the float result as NUMERICAL only.
