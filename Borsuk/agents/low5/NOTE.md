# a research track bottom — five contacts, 3/10 ≤ r < 3/8 (agent a research track)

Labels (one per claim): PROVED (proof + reviewer cited), CERTIFIED (exact computation + named verifier), MEASURED (counts from runs),
NUMERICAL (floating-point search; Monte Carlo values are ESTIMATES with standard errors). Notation: K compact, diam K = 1, smallest ball
B̄(o, √r), contacts p_1..p_5, o = Σ λ_a p_a (all λ_a > 0), Δ = conv{p_a}, d = dist(o, ∂Δ) = min_m λ_m h_m, Ω₅ = B̄(o, √r) ∩ ⋂ B̄(p_a, 1).
Scope: low5 owns [3/10, 3/8) (review 2013); dr5 closed [3/8, 0.3795) (R084); its band B work below 3/8 was stopped unfinished and is
not counted here; the general union-bound (UB) machinery belongs to agent ub — a research track supplies five-contact tests.

## Short answer
1. Covered today (PROVED): (a) r ≤ 0.301 — ub's Theorem M1-T (contact-free; agents/ub/M1.md, reviewer PASS WITH FIXES ≈19:50 UTC):
   one central fan, parts < √0.999; (b) SNAP + T4 with certified explicit margins: r − d² ≥ 0.369 and d < 0.0054, or r − d² ≥ 0.37
   and d < 0.0139 (sufficient conditions; SHAPEMAP.md, reviewer ≈17:25 UTC); (c) p7cert's T4h′ covers (Lemma R′, Lemma P, direct
   cover; only r > 77/208). Everything else in (0.301, 3/8) is open: the residual R₅ (§4).
2. Contact-determined rules: power diagrams of the contacts fail at twelve specified configurations r = 3/10 + 1/83886080, 0.305, 0.31,
   0.32, 1/3 (×2), 0.345, 0.355, 0.36, 0.37, 0.3705 (×2) (CERTIFIED, POWCERT.md, powverify5.py; reviewer 12:10 UTC); contact cells and
   powd:β fail at two r ≈ 1/3 configurations (CERTIFIED, fals/, verify5.py). Central simplex fans (rotation + apex from the contacts):
   best values found 0.9946 (r = 0.3001), 0.9979 (0.302), 0.992–0.994 (adversarial, 0.30); 1.0005 (0.305), 1.003–1.019 (0.305–0.345),
   1.001–1.013 (1/3); 0.948–0.999 on [0.36, 0.375] (NUMERICAL). General 5-cell power diagrams: 0.998–1.016 on the fan-adversarial
   configurations (NUMERICAL). Non-convex contact-determined cone partitions: undecided (NUMERICAL, colcegar/bandsat inconclusive).
3. Set-dependent rules (NUMERICAL): fans chosen per K were not blocked at 0.95 on any five-contact adversary (fanW, fanD: best fans
   0.85–0.91 after ≤ 2,100 rounds); one 605-point set blocks every fan found at 0.92 (fan_cegar5). Union bound (UB5.md, open3b's UB):
   estimated E_0.999 ≤ 0.93 on all tested adversaries, rising with r (0.004 at 0.31, 0.29 at 1/3, 0.93 at 0.372 — float chain).
4. Exact adversaries (CERTIFIED geometry; exactverify5.py / exactstar5.py, reviewer NO GAPS / gaps fixed): exact/README.md.
   (a) exact/crux5_r333.json — cex4's certified crux set transported to an exact five-contact set (two contacts of weight ≈ 10⁻⁶):
   betacert5.py (kissat UNSAT, drat-trim VERIFIED) — every 5-partition has a part ≥ 0.90277, so Open5Fin(r, η) is false for
   η > 9.723 % at r = 5592405/2²⁴. (b) exact/b0333_610.json (5 contacts + 605 points, r = 5592405/2²⁴): β₅ ≥ 0.87 (DRAT).
   (c) Sets for ub, with Monte Carlo ESTIMATES: E_0.999 up to 0.911 and E_0.99 > 1 on six exact sets (r = 0.36–0.3727, up to 1.237);
   exact-unit-pair sets: E_1 ≈ 0.782 ± 0.005 (contact stars only), 0.805 ± 0.006 (stars + eight point–point pairs), 0.806 ± 0.004
   (polished) at r = 0.372; ≈ 0.66–0.69 at 0.36–0.3727; 0.37 at 0.345; 0.17 at 1/3.

## 1. SNAP (PROVED; SNAP.md, reviewer ≈11:10 UTC; window remark reviewer ≈17:25 UTC)
Homothety of ratio 1 − ε*(r, d) (ε* ≈ 0.72 d) maps K to a set J with a 3-/4-contact representation and r_J ∈ W(r, d) =
[r − d², min(3/8, (r − d²)/(1 − ε*)²)]; K splits if every such J has parts ≤ 1 − η with η > ε*. Only proved margins are counted
(SHAPEMAP.md). Shapes with ε*(r, d) ≥ 1 − 0.902793 = 0.0972 whose window contains 1/3 (e.g. r = 0.3, d ∈ [0.1323, √0.3/4 = 0.1369]) cannot
be removed by SNAP with any margin: cex4's certified crux set (three contacts, r_J = 1/3) has parts ≥ 0.902793 under every partition.
Hence the complete reduction (all d ≤ √r/4) is impossible; all other shapes are merely "not removed by current proved margins".

## 2. Obstructions
- PowAll (CERTIFIED, twelve configurations above): for every weight vector some closed power cell contains a unit pair of an admissible
  7-point five-contact set. Fixed rules (CERTIFIED): contact cells and powd:β (β = 0.15, 0.25, 0.35) at R = 5592405/2²⁴.
- Petersen 15-point set (PROVED; petersen15.py, reviewer 14:20 UTC after fixes): algebraically valid for 0 < c ≤ (√65 − 3)/8; inside
  the five-contact row when 4c²/5 > 3/10, i.e. r ∈ (3/10, (37 − 3√65)/40 = 0.32033…]: closed-cell power diagrams of the contacts with
  ANY weights (chosen after seeing K) fail; not robust under tie-breaking.
- Fan certification (MEASURED/ESTIMATED): an O(4) box tree for "no central fan works" at r = 0.345 is estimated at ≈ 2.4·10¹¹ leaves
  (unbiased estimator, 100 samples, fanpilot.py) — not run; fans are refuted numerically only.

## 3. Map (best values found; NUMERICAL unless marked)
| family | r ≤ 0.303 | [0.304, 0.36) | [0.36, 0.3727) | [0.3727, 3/8) |
|---|---|---|---|---|
| power diagrams of the contacts | fail at 3/10⁺ (CERTIFIED) | fail at 6 radii (CERTIFIED) | fail at 0.36, 0.37, 0.3705 (CERTIFIED); ≤ 0.9995 from 0.372 | ≤ 0.987 |
| central fans from the contacts | 0.9946–0.9979 | 1.0005–1.019 | 0.948–0.999 (fat DRq ≤ 0.974; 1.031 at a light DRq shape) | ≤ 0.974 |
| fans chosen per K (best fan on CEGAR sets) | 0.898 | 0.85–0.92 | 0.85–0.89 | — |
Band D (77/208, 0.3727): power diagrams CERTIFIED false at two light shapes (r = 0.3705, d ≈ 0.024); the explicit aligned fan F_al
gives ≤ 0.989 on DRq with d ≥ 0.03 (hill climbs); CONDITIONAL: SNAP would remove d < 0.03 given a PROVED four-contact margin
η > ε* (≥ 0.0215) throughout W(r, d) ⊂ [0.369, 3/8] (the cap rule's best found is ≈ 0.988–0.990).

## 4. Residual family R₅ (OPEN)
R₅ = {five-contact configurations with 3/10 ≤ r < 3/8} minus the union of: M1-T (r ≤ 0.301), the two proved SNAP strips, and p7cert's
T4h′ covers (r > 77/208: Lemma R′ for λ_min ≤ λ*(r), Lemma P (a)–(d), direct cover; the remaining part is DRq, frontier.py in_DRp).
By the compactness principle a proof needs one T < 1 for all finite admissible K over R₅; CERTIFIED ceiling: T ≥ 0.90277 (§short 4a).

Structural (NUMERICAL, lensco.py): an admissible set can meet all ten lens circles S(p_a,1) ∩ S(p_b,1) ∩ Ω₅ at once for r ≥ 1/3
(tested at 1/3, 0.345, 0.36; not at regular 0.31): case splits by lens occupancy cannot shrink the body for every K there.

## Next steps (ranked)
1. Fans chosen per K have room on every tested adversary; proof targets: a finite fan family without blocking configurations (open3b's
   Lemma FF) or UB(1) (ub; estimated E_1 ≤ 0.81 on five-contact tests).
2. Band D needs either fans per K or a proved four-contact margin > 0.0215 on [0.369, 3/8] plus a certified contact-determined fan.

## Suggested lines
- LEDGER "m = 5, r ≤ 0.301": PROVED (ub M1-T). "m = 5, SNAP": PROVED only r − d² ≥ 0.369, d < 0.0054 / r − d² ≥ 0.37, d < 0.0139.
- LEDGER "m = 5, 0.301 < r < 3/8, rest": OPEN; CERTIFIED ceiling Open5Fin(5592405/2²⁴, η) false for η > 9.723 % (crux5_r333.json).
- NOGO: ExPow at the twelve configurations (POWCERT.md); contact cells / powd:β (fals/); closed-cell power diagrams with any weights
  for r ∈ (3/10, 0.32033] (petersen15.py).

## Files
SNAP.md, SHAPEMAP.md, UB5.md, POWCERT.md, exact/README.md; scripts: see each note (snapnum*, t4eta.c, powcert5/powverify5, falsify5/
verify5, petersen15, exactify5/exactverify5/betacert5, exactstar5/e1measure, crux5ext, ubinc5/starub5/treeub5/starpolish, rotmeasure5,
fan_cegar5, fanopt5, fanadv, alignscan, genpow*); runs in aws/ (jsonl/log), configurations in confs/ and conf_*.json.
