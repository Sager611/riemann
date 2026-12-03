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
