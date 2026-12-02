# Open5 bottom — five contacts, 3/10 ≤ r ≤ 3/8: structural reduction and rule obstructions (agent low5)

Labels: PROVED (proof here or in the cited note, reviewer verdict stated), CERTIFIED (exact computation + independent exact
verifier), NUMERICAL. Notation: K compact, diam K = 1, smallest ball B̄(o, √r), contacts p_1..p_5 with o = Σ λ_a p_a (λ > 0),
Δ = conv{p_a}, d = dist(o, ∂Δ) = min_m λ_m h_m (h_m = height of Δ at p_m), Ω₅ = B̄(o, √r) ∩ ⋂ B̄(p_a, 1).

## Short answer
1. **The light-contact boundary is not a new obligation (PROVED, SNAP.md) — but SNAP is only a PARTIAL reduction.** A homothety of ratio 1 − ε* with
   ε* = (d + R − √(r − d²))/(R + d + √(1 − r + d²)) ≈ 0.72 d maps K into a 3-/4-contact set. So K splits whenever
   ε* < 1 − 𝒯, 𝒯 = best-cover margin of 3-/4-contact sets; d ≤ √r λ_min/(1 − λ_min) ≤ √r/4. A complete reduction would need
   𝒯 ≤ 0.887–0.899, but cex4's certified crux set (t ≥ 0.902793, r = 1/3) gives 𝒯(ρ) ≥ 0.9028 for ρ ≤ 1/3: **unreachable**.
   SNAP covers only the light-contact boundary d < δ₀(𝒯) (≤ 0.132–0.136 even if 𝒯 = 0.9028; 0.068 at 𝒯 = 0.95); the fat
   bulk d ≥ δ₀ (near-regular simplices up to √r/4) is an independent obligation.
2. **Below r ≈ 0.37 no contact-determined convex rule splits the five-contact bodies, not even near-regular ones.**
   CERTIFIED: at six rational configurations (r = 3/10⁺, 1/3 twice incl. near-regular λ ∈ [0.196, 0.202], 0.355, 0.36, 0.37) every
   weight vector w leaves a unit pair of an admissible 7-point set in one closed power cell of the contacts (POWCERT.md): the
   ExPow/ExPowDR rule type (weights from the configuration) is dead there. Exact falsifiers for contact cells and powd:β in the deep
   bulk. NUMERICAL: fixed contact rules fail on every d-level for r ≤ 0.345; best power diagrams > 1 up to r = 0.37; aligned and
   optimised central fans fail beyond r ≈ 0.302 even at the regular configuration.
3. **So Open5 on [0.3, ≈0.37] is crux-type:** it needs X-dependent rules, or the SNAP route through Open3/Open4 margins. Even
   X-dependent closed-cell power diagrams fail on an explicit 15-point set (PROVED, petersen15.py). The mechanism is a Petersen
   pattern of far pairs between ten "lens points" of Ω₅ (as the critical pairs of the central fan at r = 3/10).

## 1. Lemma SNAP and Corollary SNAP5 (PROVED; reviewer: no gap in the proof, presentation fixed) — SNAP.md
- Lemma: F ⊂ contacts, k = |F| ∈ {3, 4}, o_F = projection of o on aff F ∈ conv F, d = |o − o_F|, r − d² > 1/4. With
  z = o − (d + √(1 − r + d²)) e (e = (o − o_F)/d) and σ(x) = z + (1 − ε*)(x − z): K′ = σ(K) ∪ F has diam ≤ 1 (|p − z| = 1 for p ∈ F),
  smallest ball B̄(o_F, √(r − d²)) with a 3- or 4-contact representation. Hence t(K) ≤ 𝒯(r − d²)/(1 − ε*).
- Corollary: the nearest boundary point of Δ is the foot on the nearest facet hyperplane, d = min λ_m h_m ≤ √r λ_min/(1 − λ_min) ≤ √r/4.
- Compact bridge: none needed (a statement about compact K). 𝒯(ρ) < 1 follows by compactness from Open3 ∧ Open4 ∧ T4Rule ∧ low
  regime ∧ Theorem T; the present Lean rules do NOT supply the needed margin (T4's certified cells ≈ 0.993).

## 2. Obstructions for contact-determined rules
- **PowAll (CERTIFIED, POWCERT.md; reviewer: mathematics sound, verifier structural checks added).** Box certificates over the
  weight box [−5/4, 5/4]⁴ + an exact normalisation lemma (dead cells) for all w ∈ ℝ⁵; witness K_w = contacts + unit pair (Open5
  regime: only these five contacts, o interior). Files cert/powall_*.json, powcert5.py, powverify5.py.
- **Fixed rules (CERTIFIED falsifiers, falsify5.py + verify5.py):** contact cells and powd:β (β = 0.15, 0.25, 0.35) at
  R = 5592405/2²⁴: bulk (λ_min 0.174, d = 0.116 of max 0.144): outer cells 1.047–1.058; near-regular (λ ∈ [0.1956, 0.2015],
  d = 0.1403): 1.078–1.081. fals/*.json.
- **Petersen 15-point set (PROVED + exact check, petersen15.py).** In {Σ = 0} ⊂ ℚ⁵ ≅ ℝ⁴: p_a = c(e_a − ⅕·1), z_jk = −½(e_j + e_k − ⅖·1),
  r = 4c²/5 ∈ (3/10, 0.3204] (e.g. c = 5/8, r = 5/16): diam 1, the ten z's carry the Petersen graph at distance exactly 1, |z|² = 3/10.
  z_jk is equidistant from the three contacts p_c (c ∉ {j,k}) and farther from p_j, p_k, so for EVERY w the closed cell of a
  max-weight contact s contains the six z_jk with s ∉ {j,k}, among them three Petersen pairs. No closed-cell power diagram of the
  contacts (weights chosen after seeing K) splits K. Not robust: contact cells with a list-colouring tie-break split it (4368 list
  colourings of the Petersen graph with lists T_jk exist); MILP t* = 0; random perturbations t* ≈ +0.001…0.005 (NUMERICAL).
- **Regular contacts (NUMERICAL).** Contact cells = √(10r/3) on (0.3, 0.310], fail up to 0.3204, then 0.979 (1/3), 0.913 (3/8).
  Central fans with optimised rotation and apex: ≈ 0.997 at r = 0.3, ≥ 1.004 at 0.305 (the spherical vertex-cover criterion has
  margin ≈ 0.05–0.09 in cos units, but the L2 slack grows like √(r − 3/10)).
- **Frontier (NUMERICAL, aws/frontier1.jsonl, 911 runs).** Max of the best fixed rule over {d ≥ d0}: r ≤ 0.345 fails for every d0 up
  to √r/4 − 0.004 (near-regular: d is quadratic, cell diameters linear in the deviation from the regular simplex); r = 0.36 passes only
  for d0 ≥ 0.142; r = 0.37 for d0 ≥ 0.08 (≤ 0.989); r = 0.375 for d0 ≥ 0.06 (0.953).
- **Best power diagram (NUMERICAL, aws/powopt1.jsonl, powadv1.jsonl):** > 1 at all 76 frontier configurations with r ≤ 0.345, at most
  of them at 0.36, at r = 0.37 for d ≈ 0.06 (1.012); ≤ 0.972 at all tested r = 0.375 configurations. ExPow threshold ≈ 0.37–0.375.
- **Anatomy (NUMERICAL, farpairs.py, lensblock.py).** Far pairs of the optimal power diagram join lens points L_ab ∈ Ω₅
  (|L − p_a| = |L − p_b| = 1, barycentric coordinates negative exactly at a, b) along Petersen edges ({a,b} ∩ {c,d} = ∅). The ten
  support points in directions −(p̂_a + p̂_b) with the 15 Petersen pairs give MILP t* = −0.027 … −0.043 (no weights split them), but
  their Petersen distances (0.91–1.03) cannot all be made exactly 1 near them inside Ω₅ (SLSQP realisations move ≈ 0.26, t* > 0).
- **K-dependent weights (open, NUMERICAL):** CEGAR (powblock2.py) STUCK at 89 points; pool+SAT (powblock3.py) UNSAT on a random pool.
- **Lens-cap recolouring (NUMERICAL, lcr.py):** contact cells with the ten halfspace lens caps recoloured by a Petersen list colouring:
  1.105–1.109 at the bulk configuration — caps sharing an index are far apart too.

## 3. Cover map for r ∈ [3/10, 3/8] (style of Corollary M5)
A five-contact K splits if
- (a) r > 77/208 and λ_min ≤ λ*(r) (T4h′ via Lemma R′, p7cert, PROVED), or Lemma P with instances (a)/(b) (η_m small, PROVED); or
- (b) d = dist(o, ∂Δ) < δ₀(T₀) and every 3-/4-contact set has a closed 5-cover with parts ≤ T₀ (SNAP, PROVED; conditional).
**Residual (open):** the fat family d ≥ δ₀(T₀) (empty if T₀ ≤ 0.887). On it, for r ≤ 0.37, convex contact-determined rules
(contact/power cells with any configuration-dependent weights) are excluded by certificates at sample configurations and numerically
throughout; X-dependent rules are needed, as for Open3. For r ∈ [0.375, 3/8] power diagrams are numerically viable on the tested fat
configurations (≤ 0.972), so an ExPow-type certification (like dr5's DR* above 3/8) may close that sliver.

## 4. Not pursued (with reason)
- Quantitative Theorem T near 3/10 (K-dependent rotations): a union bound over a covering of the unit-pair family gives
  ε₀ ~ 10⁻⁵ — a sliver, not worth a formal proof now.
- Fans as a certified NOGO: SO(4) boxes need ≈ (π/δ)⁶ cells — not feasible; numerical only.

## Suggested lines
- LEDGER row "m = 5, r ∈ [0.3, 3/8], all other cases": split into (i) boundary d < δ₀(T₀): reduces to Open3/Open4 with margin T₀
  (Lemma SNAP, proved, low5/SNAP.md); all of Open5 follows from a 3-/4-contact margin 0.887; (ii) fat residual d ≥ δ₀: OPEN;
  ExPow is false there for r ≤ 0.37 (certified at six configurations, low5/POWCERT.md).
- NOGO (proved): Configuration-dependent power diagrams of the five contacts (ExPow) — false at r = 3/10⁺, 1/3 (bulk and
  near-regular), 0.355, 0.36, 0.37: every weight vector leaves a unit pair of an admissible 7-point set in one closed cell (exact box
  certificates, low5/POWCERT.md).
- NOGO (proved): contact cells and powd:β in the five-contact bulk below 0.37 — exact falsifiers at λ_min 0.174 and at near-regular
  contacts (low5/fals/).
- NOGO (proved): closed-cell power diagrams with K-dependent weights — explicit 15-point set (regular contacts + Petersen graph),
  low5/petersen15.py; tie-breaking escapes (not robust).
- TREE (P6/P7): Open5 bottom ⇐ Open3/Open4 with margin 0.887 (SNAP); below 0.37 convex contact rules die (Petersen lens pattern).

## Files (Borsuk/agents/low5/)
SNAP.md, snapnum.py, snapnum2.py, snaptest.py; POWCERT.md, powcert5.py, powverify5.py, cert/powall_*.json, conf_*.json;
falsify5.py, verify5.py, fals/*.json; petersen15.py; geom5.py, fastdiam.c, fd.py (numerical toolkit); bulkmap.py, frontier.py,
powopt5.py, powadv.py, bestrule.py, fantest.py, farpairs.py, lensblock.py, petblock.py, petsym.py, lcr.py, lcr_test.py,
powblock.py, powblock2.py, powblock3.py; run_jobs.sh, jobs_*.txt, aws/*.jsonl (numerics).
