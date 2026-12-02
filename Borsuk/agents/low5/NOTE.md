# Open5 bottom — five contacts, 3/10 ≤ r ≤ 3/8: structural reduction, rule obstructions, rule thresholds (agent low5)

Labels: PROVED (proof here or in the cited note; reviewer verdict stated), CERTIFIED (exact computation + independent exact
verifier), MEASURED (counts from runs), NUMERICAL. Notation: K compact, diam K = 1, smallest ball B̄(o, √r), contacts p_1..p_5,
o = Σ λ_a p_a (λ > 0), Δ = conv{p_a}, d = dist(o, ∂Δ) = min_m λ_m h_m (h_m = height of Δ at p_m), Ω₅ = B̄(o, √r) ∩ ⋂ B̄(p_a, 1).
"Contact-determined rule": the partition depends only on the five contacts (not on the rest of K).

## Short answer
1. **Boundary — partial reduction (PROVED, SNAP.md; counted only with PROVED margins, SHAPEMAP.md).** A homothety of ratio 1 − ε*,
   ε* ≈ 0.72 d, maps K to a four-contact set J with r_J in the window [r − d², (r − d²)/(1 − ε*)²]; K splits if J's class has a PROVED
   margin η > ε*. Proved today: T4's cap rule with explicit margins 1/256 (r_J ≥ 0.369) and 1/100 (r_J ≥ 0.37), CERTIFIED by rerunning
   crux's certificate with N → (1 − η)N (t4eta.c, reviewer NO GAPS). So SNAP removes only {r − d² ≥ 0.369, d < 0.0054} ∪ {r − d² ≥
   0.37, d < 0.0139} (sufficient, conservative cutoffs; reviewer ≈17:25 UTC); nothing else below r = 0.369 except the non-explicit strip
   [3/10, 3/10 + δ] (item 5). The complete reduction is dead (cex4: crux margin ≥ 0.902793 at r = 1/3).
2. **Power diagrams of the contacts (ExPow) are dead on [3/10, 0.3705] (CERTIFIED, POWCERT.md).** At twelve rational configurations
   (r = 3/10⁺, 0.305, 0.31, 0.32, 1/3 ×2, 0.345, 0.355, 0.36, 0.37, 0.3705 ×2; five near-regular, two in the deep rest below 3/8
   outside every T4h′/Lemma P cover) EVERY weight vector leaves a unit pair of an admissible 7-point set in one closed cell.
   Fixed rules (contact cells, powd:β) fail even at near-regular contacts (exact falsifiers). NUMERICAL: ExPow works on the deep rest
   from r ≈ 0.372 (≤ 0.9995 at 0.372, ≤ 0.987 from 0.373).
3. **Central simplex fans with contact-determined rotation/apex (the brief's candidate 1) — NUMERICAL thresholds.** They work on
   [3/10, ≈ 0.303] (regular contacts 0.9946 at r = 0.3001, 0.9979 at 0.302; adversarial configurations 0.992–0.994 at 0.30) and fail
   from ≈ 0.304 (regular 1.0005 at 0.305; adversarial 1.003 at 0.305 and 0.31, 1.011 at 0.315, 1.016 at 0.32, 1.019 at 0.345, 1.001–1.013
   at 1/3); they work again from r ≈ 0.36–0.37 (0.948–0.974, one 0.999 at 0.36). Why 3/10: in the ball B̄(o, √r) the simplex cones have
   diameter exactly √(10r/3) (opposite edge midpoints of a facet, 131.8° apart: the 15 Petersen pairs), so near 3/10 only the cuts by
   the unit balls around the contacts help. MEASURED: an exact fan NOGO is out of reach — box tree over O(4) at r = 0.345 needs ≈ 2.4·10¹¹
   leaves (fanpilot.py); pairs rotating with the fan avoid the cone-boundary margin but a grid of 165 directions per cone already loses
   2.5 % (min over Q 0.997 < 1, petfan2.py) and the margin (≈ 2 %) forces ≈ 10¹² boxes of radius 0.01. Fans are refuted numerically only.
4. **Hard core ≈ [0.304, 0.36]: every contact-determined CONVEX rule tested fails (power diagrams certified, fans numerical).**
   Non-convex contact-determined cone partitions: undecided (colcegar: no convergence at 23,000 samples, test values 1.000–1.030).
   Room of X-dependent families on adversarial finite sets (NUMERICAL): simplex fans chosen per K ≈ 8 % (one 610-point set blocks all
   fans at 0.92, its own optimum t ∈ [0.85, 0.88)); power diagrams with K-dependent weights < 5 % (nearly blocked at 0.95); two or three
   fixed fans are jointly blocked (τ up to 1.047); closed-cell power diagrams with K-dependent weights fail on an explicit 15-point set
   (PROVED). Mechanism: ten "lens regions" S(p_a, 1) ∩ S(p_b, 1) ∩ Ω₅ whose far pairs follow the Petersen graph.

5. **Set-dependent rules (review 1617).** (a) UB5.md: open3b's union-bound target UB(1) (a Haar-random central fan has on average
   < 1 bad cell ⇒ some fan splits X) survives every five-contact adversary up to r = 0.3795: worst E[#bad cells] at T = 0.999 grows from
   0.004 (r = 0.31) and 0.29 (1/3) to 0.93 near r = 0.372 (dr5's Band D), NUMERICAL (ubinc5.py). Exact admissible adversaries for
   agent ub (exact/README.md): E_0.999 up to 0.911 and E_0.99 up to 1.237 (UB(0.99) false at r = 0.36–0.3727); exact-unit-pair (E_1)
   sets built from contact stars and trees: E_1 = 0.805 ± 0.006 at r = 0.372 (exact/tree2_drq0372.json), 0.66 at 0.36–0.3727,
   0.37 at 0.345, 0.17 at 1/3, 0.02 at 0.32, ≈ 0 at 0.31 — lower bounds any UB(1) proof must respect. Its contact-free form would serve
   Open3, Open4 and Open5 at once; near 3/10 it is a theorem (open3b's Theorem E, contact-free; transfer reviewed ≈17:25 UTC): Open5
   holds on [3/10, 3/10 + δ] for some non-explicit δ > 0. (b) Exact admissible adversary (CERTIFIED, reviewer NO GAPS): exact/b0333_610.json
   (exactify5.py, exactverify5.py VERIFIED) has no 5-colouring with all parts < 0.87 (betacert5.py: kissat UNSAT, drat-trim VERIFIED) — any rule needs
   ≥ 0.87 there; numerically β₅ ≤ 0.874 on all five-contact adversaries (crux: ≥ 0.9028). (c) Fans chosen per K were not blocked at
   0.95 (fanW, ≤ 2,100 rounds) and have best fans 0.74–0.82 on the UB-adversarial sets (UB is lossy: ≈ 25 % of margin); finite atlases of 4–16 contact-determined fans were not blocked at 0.99 by the greedy attacker (weak).

## 1. Lemma SNAP and Corollary SNAP5 — SNAP.md (PROVED; reviewer: no gap in the proof; presentation fixed)
Lemma: F ⊂ contacts, k = |F| ∈ {3, 4}, o_F = projection of o on aff F ∈ conv F, d = |o − o_F|, r − d² > 1/4. With
z = o − (d + √(1 − r + d²)) e (e = (o − o_F)/d), σ(x) = z + (1 − ε*)(x − z): K′ = σ(K) ∪ F has diam ≤ 1 and smallest ball B̄(o_F, √(r − d²))
with a 3-/4-contact representation; t(K) ≤ 𝒯(r − d²)/(1 − ε*). Corollary: the nearest boundary point of Δ is the foot on the nearest
facet hyperplane. Degeneration test (orchestrator 12:18): complete reduction unreachable (𝒯 ≥ 0.902793, cex4). SNAP transfers every rule
family closed under homotheties (fans, power diagrams of free sites). Compact bridge: none needed.

## 2. Obstructions (CERTIFIED / PROVED)
- **PowAll** (POWCERT.md; reviewer 12:10: mathematics sound, verifier hardened; extended since to twelve configurations, all VERIFIED
  with powverify5.py under python -O). Exact box certificates over the weight box [−5/4, 5/4]⁴ + normalisation lemma for all w;
  witnesses K_w = contacts + unit pair (only these five contacts, o interior: Open5 regime).
- **Fixed rules**: contact cells and powd:β (β = 0.15, 0.25, 0.35) — exact falsifiers at R = 5592405/2²⁴: bulk (λ_min 0.174,
  d = 0.116): 1.047–1.058; near-regular (λ ∈ [0.1956, 0.2015], d = 0.1403 of max 0.1443): 1.078–1.081. fals/, verify5.py.
- **Petersen 15-point set** (petersen15.py, exact; reviewer 14:20 UTC GAPS — range and sign — fixed): in {Σ = 0} ⊂ ℝ⁵ ≅ ℝ⁴ (rational
  points): p_a = c(e_a − ⅕·1), z_jk = −½(e_j + e_k − ⅖·1), 0 < c ≤ (√65 − 3)/8, r = 4c²/5 ∈ (3/10, (37 − 3√65)/40 = 0.32033…]
  (c = 5/8: r = 5/16; c < 0 fails: closed contact cells then split K). Overlapping pairs at squared distance exactly ½. diam 1, Petersen graph on the z's at distance exactly 1, |z|² = 3/10; z_jk equidistant
  from p_c (c ∉ {j,k}), farther from p_j, p_k. For every w the closed cell of a max-weight contact s contains the six z_jk with
  s ∉ {j,k}, among them three Petersen pairs. Not robust under tie-breaking (contact cells + a Petersen list colouring split K).

## 3. Thresholds and measurements (NUMERICAL / MEASURED)
| family (contact-determined unless stated) | works (outer body < 1) | fails | source |
|---|---|---|---|
| contact cells, powd:β | fat bulk from r ≈ 0.37 (d ≥ 0.08) | every d-level for r ≤ 0.345 | aws/frontier1.jsonl |
| power diagrams, weights from the configuration | deep rest from r ≈ 0.372 | ≤ 0.3705 (certified ×12) | powopt1/3, POWCERT.md |
| central simplex fans (rotation + apex) | [3/10, ≈0.303] (≥ 0.6 % margin); r ≥ 0.36–0.37 (≤ 0.974) | from ≈ 0.304 (1.003–1.019 on [0.305, 0.345]; 1/3: 1.001–1.013) | fanopt*.jsonl, fanadv*.jsonl |
| non-convex cone partitions (colour of x/|x|) | undecided | — (no convergence at 23,000 samples) | colcegar.log, beta5.jsonl |
| 2–3 fixed fans, use whichever works | — | jointly blocked at 0.345 and 1/3 | multifan.jsonl |
| X-dependent fans (per finite K) | room ≈ 8–12 % (best fans 0.866–0.902 at 1,250–1,450 points) | blocked at 0.92 (610 points, r ≈ 1/3) | fc5L_*.jsonl |
| X-dependent power weights | — | nearly blocked at 0.95 (t* = 9·10⁻⁵) | pbT.done |
Fan NOGO certificate (apex o, r = 0.345): MEASURED 2.4·10¹¹ leaves (fanpilot.py, 100 samples, median depth 31); rotating-pair
variant (petfan.py, petfan2.py): 15 Petersen midpoint pairs give only min_Q 0.907 (r = 0.345) / 0.924 (r = 0.32), a 165-point grid
0.997 — the far pairs of cut cones are not at fixed directions. Not feasible.
Regular contacts: contact cells = √(10r/3) on (0.3, 0.310], fail to 0.3204, then 0.979 (1/3), 0.913 (3/8).
Tried and failed: lens-cap recolouring (lcr.py, lcr2.py: 1.06–1.11), deep-cap case split (casesplit.py: invalid, lens supports of
Petersen-adjacent regions only 0.91–1.03 apart).

## 4. Cover map and explicit residual (r ∈ [3/10, 3/8]; PROVED covers only)
A five-contact K splits if (a) T4h′ via Lemma R′ / Lemma P (a)–(d) / the direct T4h′ cover applies (p7cert, PROVED; only r > 77/208),
or (b) SNAP with a PROVED four-contact margin: r − d² ≥ 0.369 and d < 0.0054, or r − d² ≥ 0.37 and d < 0.0139 (SHAPEMAP.md), or
(c) 3/10 ≤ r ≤ 3/10 + δ (non-explicit δ > 0; open3b's Theorem E, contact-free, reviewed).
**Residual family R₅ (OPEN):** all configurations p_1..p_5 ∈ S(o, √r), |p_a − p_b| ≤ 1, o = Σ λ_a p_a, λ > 0, with either
r ∈ (3/10 + δ, 77/208], or r ∈ (77/208, 0.374495) in DRq (λ_min > λ*(r), η_m > max(H_a..H_d), no Lemma P (c)/(d) or direct-cover instance;
frontier.py in_DRp) outside (b). dr5 closed the upper band 3/8 ≤ r < 0.3795 and owns band B (50351/135868 + 1/256 ≈ 0.374495 ≤ r ≤ 3/8); low5's
scope is [3/10, 0.374495) (Bands C, D and below). By the compactness principle
each part needs a T < 1 for all finite admissible K. Conditional (not counted): with a margin η on SNAP's window, d < ≈ 1.39 η also goes.
Status of candidate rules on R₅ (NUMERICAL unless marked):
| r | contact-determined: power diagrams of the contacts | regular simplex fans | general 5-cell power diagrams | X-dependent fans |
|---|---|---|---|---|
| [3/10, ≈0.303] | fail (CERTIFIED at 3/10⁺, 0.305) | work, margin ≥ 0.6 % | ≤ fans | room ≈ 8–10 % |
| [≈0.304, ≈0.36] | fail (CERTIFIED at 0.31, 0.32, 1/3 ×2, 0.345, 0.355, 0.36) | fail (≤ 1.019) | fail (1.005–1.008 at 1/3, 0.345) | room ≈ 8 %; one set blocks at 0.92 |
| [≈0.36, 0.372] | fail (CERTIFIED at 0.37, 0.3705 ×2) | work (0.967–0.974; one 0.999 at 0.36) | ≤ fans | — |
| [0.372, 3/8] | work (≤ 0.9995 at 0.372, ≤ 0.987 from 0.373) | work | ≤ both | — |
dr5 (Bands B, C) certifies power-diagram rules on parts of (0.3727, 3/8]. Its parked Band D (77/208, 0.3727) splits (NUMERICAL):
- light part (small d): power diagrams CERTIFIED false (r = 0.3705, d = 0.024 and 0.025) and contact-determined fans fail too (1.031 at
  d = 0.024, DRq-constrained adversary + strong recheck) — SNAP's side: it closes given a four-contact margin 𝒯 ≤ 1 − ε*(d) at
  r′ = r − d² ≈ 0.37 (𝒯 ≤ 0.97 suffices for d < 0.0412); T4's cap rule (0.988–0.990) is too weak there;
- fat part: contact-determined central fans 0.938–0.974 on d ≥ 0.0412 (adversary, rechecks, 500-sample Metropolis scan); the EXPLICIT
  fan F_al (regular simplex, apex o, Procrustes-aligned to the contact directions) ≤ 0.983 on d ≥ 0.0412 and ≤ 0.989 on d ≥ 0.03 (hill
  climbs; alignscan.py). F_al is nonlinear in the contacts (polar factor): certifying it needs interval rotations, not dr5's linear LPs.
  Band D would close given F_al (or another fan rule) certified on d ≥ d0 and a four-contact margin 𝒯₄ ≤ 1 − ε*(d0) at r′ ≈ 0.37
  (0.9785 for d0 = 0.03, 0.9705 for d0 = 0.0412).
- set-dependent fans (union bound, UB5.md): worst E[#bad cells] 0.89–0.90 at r = 0.372 (warm chains, still rising slowly); on the exact
  admissible set exact/ub_drq0372.json UB(0.99) fails (E = 1.17) while 31 % of rotations still split it. Every rule family tried has
  ≤ 1 % margin somewhere in Band D (ExPow 0.9995 at 0.372, F_al 0.989, UB < 1 % in T): Band D is the tightest part of Open5 below 3/8.

## Next steps for this node (ranked by settlement value)
1. Set-dependent fans are the only family with room everywhere in R₅ (≥ 8 % on every adversary, numerical). Proof targets, in order of
   sharpness: CF-type statement "every admissible K has a fan with parts ≤ T₀" (open3b's Lemma FF/FF*: a finite fan family with no
   blocking configuration), then UB(1) (contact-free, lossy, nearly exhausted near r = 0.372).
2. Band D (77/208, 0.3727): all contact-determined rules and UB have ≤ 1 % margin; a proof needs either fans per K or a PROVED
   four-contact margin ≥ 0.0215 on [0.369, 3/8] (SNAP then removes d < 0.03) plus a certified contact-determined fan on the fat part.
3. An explicit δ in Theorem E would make the strip [3/10, 3/10 + δ] usable by other covers (non-explicit today).

## Suggested lines
- LEDGER row "m = 5, r ∈ [0.3, 0.3795), dist(o, ∂Δ) < δ₀(𝒯)": PROVED part only — r − d² ≥ 0.369 and d < 0.0054, or r − d² ≥ 0.37 and
  d < 0.0139 (SNAP + T4 with certified explicit margins 1/256 and 1/100; low5/SHAPEMAP.md, t4eta.c); the rest of the row is conditional.
- LEDGER row "m = 5, r ∈ [0.3, 3/8], all other cases": OPEN; contact-determined convex rules fail on [≈0.304, ≈0.36] (power diagrams
  CERTIFIED ×12, fans and general power diagrams numerical); set-dependent rules needed there; Band D (77/208, 0.3727): fat part
  numerically by contact-determined fans (≤ 0.974; explicit aligned fan ≤ 0.989 for d ≥ 0.03), light part needs a four-contact margin
  ≥ 0.0215 on [0.369, 3/8] (cap rule: ≤ 0.012).
- NOGO (proved): ExPow at r = 3/10⁺ … 0.3705 (twelve exact box certificates, low5/POWCERT.md); contact cells and powd:β in the bulk below
  0.37, even near-regular (low5/fals/); closed-cell power diagrams with K-dependent weights — 15-point Petersen set (low5/petersen15.py,
  reviewer: valid for 0 < c ≤ (√65 − 3)/8).
- Shared with crux3: SNAP's reach is capped by the weakest PROVED four-contact margin on its window; windows reach 3/8 for d ≥ 0.03 at
  r ≥ 0.36, so a proved four-contact rule better than the cap rule on [0.369, 3/8] is needed as much as an Open4 margin below 0.369.

## Files (Borsuk/agents/low5/)
SHAPEMAP.md, shapemap.py, shapemap2.py, t4eta.c, t4eta_jobs*.sh, t4eta_check.py, jobs_t4eta*.txt, aws/t4eta_*.out; SNAP.md, snapnum*.py, snaptest.py; POWCERT.md, powcert5.py, powverify5.py, cert/powall_*.json, conf_*.json; falsify5.py, verify5.py,
fals/*.json; petersen15.py; geom5.py, fastdiam.c, fd.py; bulkmap.py, frontier.py, powopt5.py, powadv.py, fanopt5.py, fanadv.py,
fan_cegar5.py, multifan.py, fancert5.py, fanpilot.py, fanverify5.py (unused), petfan.py, petfan2.py, colcegar.py, beta5.py,
midrad.py, colanat.py, tfar.py, bestrule.py, fantest.py, farpairs.py,
lensblock.py, petblock.py, petsym.py, lcr.py, lcr2.py, lcr_test.py, casesplit.py, powblock*.py, powblockT.py; run_jobs.sh, jobs_*.txt,
aws/*.jsonl (numerics), confs/.
