WORKING
2026-12-02 13:49 UTC (date -u)
Node (orchestrator, after review 2026-12-02_1218): P2 — infinite singular closures of constant-width bodies in the Open3–Open5 regimes
(structure of V̄; goal: a uniform-margin theorem or a reduction of infinite closures to finite ones, with crux SR/FS).
Results (SINGULAR.md; PROVED = proof written + fresh reviewer; reviews review_singular_1.md, review_singular_2.md: all proofs stand):
- Theorem NM (uniform normal margin): ε(K) := best angular separation of a closed 5-tuple fitting the cells of K. ε(K) > 0 ⟺ K splits;
  ε is lower semicontinuous; on a compact class (a row): all bodies split ⟺ inf ε > 0 (attained). ε(K) ≥ α − 2ρ_max(K), α = arccos(2/3) =
  48.19°. So a per-body, margin-free argument settles a row; infinite singular closures obstruct only the transfer of finite-set results.
- Theorem NFR (reduction of infinite closures to finite sets, normal margin): if for some ε, η > 0 every η-saturated finite crux set has a
  5-colouring whose classes have ε-separated pessimistic cells L_X(y), every crux body splits. (Equivalent to the row on extendible sets.)
- Proposition QN (δ-cell fitting ⟹ position margin; position margin ⟹ δ-cell fitting at a smaller scale), Corollary UM-NC (uniform
  position margin unless fat δ-cells lie outside the contact caps), Corollary SR-E (FS for infinite V̄ with finite diametral core),
  Remark E1 (rotated Reuleaux triangle: a crux body with V̄ = {p₁} ∪ S²(½); finite subsets 3-colourable, V̄ needs 5 → no margin-free transfer).
- NUMERICAL: P-NM (13:17) HOLDS — normal margins of the hard finite crux sets (pessimistic cells, SLSQP angles): tstar_r333 50.8°,
  tstar_s10 49.7°, tstar15 44.6°, C15* 53.6°, d3b_sub200 56.9°, o3b_fanadv2 56.8° (position margins of the T* sets ≤ 0.097). The normal
  formulation has far more room; Conjecture NM3(ε₀) (every finite crux set has a colouring with ε₀-separated pessimistic cells) ⟹ Open3.
- U_RULE.md: U parked (overlap with open3b's CF); paragraph "U versus CF" + correction (per-body proof would settle; finite successes need NFR).
  E1 is fitted by the U-rule (rotation with −Qv₅ = e₁): no kill of U from E1.
P2 VERDICT (2026-12-02 14:13 UTC): infinite singular closures are not an independent obligation for n = 4. Any proof of a row — finite sets with a
uniform position margin (compactness principle), finite saturated sets with a uniform normal margin (NFR), or a per-body margin-free
splitting (NM) — covers bodies with arbitrary singular closures; SR/FS are needed only for margin-free finite results, which cannot transfer
by colour count (E1: 3 vs 5). Suggested TREE P2 status: "reduced to the uniform margin of each row (normal4 SINGULAR.md NM/NFR)".
P-NM2 (13:38) HOLDS, barely: adversary minimum 30.79° (6-point K6 sets: 3 contacts + 3 points, pessimistic cells of a tiny set); chains
from T* sets / large sets stay at 41.7–46.8°. PROVED (reviewer 3): for ε < 19.47° every ε-conflict graph of a finite crux set has
clique number ≤ 5, so 19.47° ≤ ε_K6 ≤ 30.8°.
Saturation (AWS sat1): completing every adversarial or hard set to η = 0.25 / 0.18 (80–266 points) gives margins 45.2–54.1° (K6 lows +18–22°);
a 163-point net of K_E1 55.8°; E1 fitted by the U-rule for 84 % of rotations (one explicit-body check). → Conjecture NM3_sat(ε₀, η₀)
(every η₀-saturated finite crux set has a colouring with ε₀-separated pessimistic cells; ⟹ Open3 by NFR) is consistent with ε₀ ≈ 45° at
η₀ = 0.25–0.18 — but these coarse sets leave most of S³ uncovered by cells; the dense limit (η → 0, margin → ε(body)) is still untested.
For the orchestrator: on all tested finite sets the normal formulation has ≈ 45° of room where position margins have ≤ 0.097 (dense limit pending); a rule achieving a uniform normal
margin on saturated sets (e.g. a per-set rotated simplex = the parked U-rule with margin, or open3b's fans read in normal space) would
settle Open3 via NFR. Reopening U is the orchestrator's call (directive 12:18). Handoff suggestion for open3b: CF0 (central fans)
colours a circumsphere point by the simplex cell of ŷ, i.e. it is also a normal-space rule; its NORMAL margin (xconf_lib.py / xang.py:
pessimistic cells, SLSQP angles) is a second success criterion — a uniform normal margin of CF0 on saturated sets would prove Open3 via
NFR even if the 0.95 position margin fails. Not run here (U/CF overlap directive).
lemmaX435: margin ≥ 60° (largest tested). Reviews: review_singular_{1,2,3}.md — all SINGULAR.md proofs stand.
Running (AWS): xsat s41–s44 (P-NM3), xadv s33, dense saturations (η = 0.09) + 160-per-family E1 net, Open4 hard sets of crux3
(lift_neardeg_0903: position T ≥ 0.90297 certified; crux4_k6seed; ballseeds) — normal margins for the 4-contact row.
Prediction P-NM3 (written 2026-12-02 14:16 UTC, before the runs): the saturated adversary (xadv.py with SAT = 0.25: every evaluated set is completed
to 0.25-saturation) cannot push the normal margin below 40° — 4 AWS chains × 2 h measured (starts: K6 s32, tstar15, contact triangle,
s23). Falsifier: a 0.25-saturated crux set with SLSQP-verified margin < 40°. Stop trigger: 2 h wall per chain or 80 non-improving rounds.
NEW (2026-12-02 14:34 UTC): fixed POSITION rules with a NORMAL margin (SINGULAR.md §8, Theorem FPN): if some 5-colouring of Ω₃ (any function)
makes every pair y, y′ with |y − y′| ≤ 1 and ε-conflicting pair-lenses L_{y′}(y) = {u : y − u ∈ Ω₃ ∩ B̄(y′, 1)}, L_y(y′) bichromatic, then
every crux body splits; by de Bruijn–Erdős this is a finite-subset property, and an explicit rule could be certified by interval arithmetic.
Not dominated by the band barrier: cex4's CERTIFIED band set (band graph [0.95, 1] not 5-colourable, 392 points, frame) has G_ε
5-colourable at ε = 0, 1, 2, 4° (superset test), and bandfr_0.96 (655 points) too; UNSAT under the loose superset test at 8°.
Prediction P-FPN (written 2026-12-02 14:34 UTC, before the CEGAR runs): cegar_fixed.py with the pair-lens binary lensconf_p (no frame, crux Ω₃) finds
NO UNSAT at ε = 1° and 2° within 2 h / 6,000 points per chain (2 chains each), and finds UNSAT at ε = 4° (2 chains). Falsifier of the route:
UNSAT at ε = 1° (margin < 1°: useless for certification); UNSAT at ε = 0 would kill FPN. Stop trigger: 2 h wall or MAXN (measured).
P-FPN so far (15:15 UTC): 4° superset-UNSAT fast (as predicted) but NOT confirmed by SLSQP angles (843-point set 5-colourable at 4°);
1°: 4,983 points, kill rate ≈ 1 %, no UNSAT at 37 min; 2°: superset-UNSAT at 2,103 / 2,163 points, but SLSQP-verified angles make
both 5-colourable at 2° → no verified obstruction at 1°, 2°, 4° (the 4° 'UNSAT' prediction is NOT confirmed; relaxation artifacts). PROVED: on the circumsphere G_ε is the thin band
[2R sin(60° − ε/2), 1] → FPN's spherical part is a fixed-rule band problem at the 120° diametral angle (open even adapted, agent sph):
FPN is a sharper fixed-rule criterion, not an easy route. Review 4 (FPN): NO GAPS + one repaired remark.
Open4 (crux3's hard 4-contact sets, r = 1/3 and ballseeds r = 0.3–0.365): normal margins 50.8–58.0° (lift_neardeg_0903, position
T ≥ 0.90297 certified: 52.9°). Saturated adversary: s42 final 44.50° (P-NM3 ≥ 40° holds so far), s44 46.7°.
